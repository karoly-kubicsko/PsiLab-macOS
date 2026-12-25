// The orbital Hessian of Hartree-Fock determinants (orbital_hessian.h); until 28.0 part of scf_stability.cpp.
#include "psilab/orbital_hessian.h"

#include <algorithm>
#include <cmath>

namespace psilab {

namespace {
using Vec = std::vector<double>;
using Block = TrialVectors;
using Kind = OrbitalRotations;
using Entry = OrbitalRotations::Entry;
using Space = OrbitalSpace;

// All vir-occ elements of one spin as single parameters.
void add_spin_params(Kind& k, int spin, const Space& S) {
    for (std::size_t a = 0; a < S.nv; ++a)
        for (std::size_t i = 0; i < S.no; ++i) k.params.push_back({Entry{spin, a * S.no + i, 1.0}});
}

}  // namespace

Matrix mul(const Matrix& a, bool ta, const Matrix& b, bool tb, int threads) {
    const std::size_t m = ta ? a.cols() : a.rows(), k = ta ? a.rows() : a.cols();
    const std::size_t n = tb ? b.rows() : b.cols();
    Matrix c(m, n);
    if (m && n && k) gemm(ta, tb, m, n, k, 1.0, a.data(), a.cols(), b.data(), b.cols(), 0.0, c.data(), n, threads);
    return c;
}

Matrix columns(const Matrix& C, std::size_t first, std::size_t count) {
    Matrix r(C.rows(), count);
    for (std::size_t i = 0; i < C.rows(); ++i)
        for (std::size_t k = 0; k < count; ++k) r(i, k) = C(i, first + k);
    return r;
}

OrbitalSpace orbital_space(const Matrix& C, std::size_t nocc, const Matrix& F_ao, int threads) {
    Space s;
    s.no = nocc;
    s.nv = C.cols() - nocc;
    s.Co = columns(C, 0, s.no);
    s.Cv = columns(C, s.no, s.nv);
    s.Foo = mul(s.Co, true, mul(F_ao, false, s.Co, false, threads), false, threads);
    s.Fvv = mul(s.Cv, true, mul(F_ao, false, s.Cv, false, threads), false, threads);
    s.F = mul(C, true, mul(F_ao, false, C, false, threads), false, threads);
    return s;
}

Matrix shared_kappa(const Kind& k, const Vec& x, std::size_t nmo) {
    Matrix K(nmo, nmo);
    for (std::size_t p = 0; p < k.pairs.size(); ++p) {
        K(k.pairs[p].first, k.pairs[p].second) += x[p];
        K(k.pairs[p].second, k.pairs[p].first) -= x[p];
    }
    return K;
}

std::vector<Block> OrbitalHessian::apply_many(const std::vector<const Kind*>& kinds, const std::vector<Block>& X) {
    std::vector<Matrix> D, J, K;
    std::vector<std::vector<std::array<Matrix, 2>>> x(kinds.size());
    std::vector<std::size_t> first(kinds.size());
    for (std::size_t k = 0; k < kinds.size(); ++k) {
        first[k] = D.size();
        x[k] = densities(*kinds[k], X[k], D);
    }
    if (!D.empty()) fock_.build_jk(D, J, K);
    std::vector<Block> Y(kinds.size());
    for (std::size_t k = 0; k < kinds.size(); ++k) {
        if (X[k].empty()) continue;
        Y[k] = finish(*kinds[k], X[k], x[k], J, K, first[k]);
        products_ += static_cast<int>(X[k].size());
    }
    return Y;
}

// the transition densities D_s = C_v x_s C_o' + transpose of the trial vectors (appended to D)
std::vector<std::array<Matrix, 2>> OrbitalHessian::densities(const Kind& kind, const Block& X, std::vector<Matrix>& D) const {
    const std::size_t nt = X.size();
    std::vector<std::array<Matrix, 2>> x(nt);
    for (std::size_t t = 0; t < nt; ++t) {
        for (int s = 0; s < 2; ++s) x[t][s] = Matrix(sp_[s]->nv, sp_[s]->no);
        for (std::size_t p = 0; p < kind.params.size(); ++p)
            for (const Entry& e : kind.params[p]) {
                const Space& S = *sp_[e.spin];
                x[t][e.spin](e.index / S.no, e.index % S.no) += e.sign * X[t][p];
            }
        for (int s = 0; s < 2; ++s) {
            if (s == 1 && kind.restricted_sign) break;
            const Space& S = *sp_[s];
            Matrix d = S.no && S.nv ? mul(S.Cv, false, mul(x[t][s], false, S.Co, true, threads_), false, threads_)
                                    : Matrix(S.Co.rows(), S.Co.rows());
            Matrix ds(d.rows(), d.cols());
            for (std::size_t i = 0; i < d.rows(); ++i)
                for (std::size_t j = 0; j < d.cols(); ++j) ds(i, j) = d(i, j) + d(j, i);
            D.push_back(std::move(ds));
        }
    }
    return x;
}

Block OrbitalHessian::finish(const Kind& kind, const Block& X, const std::vector<std::array<Matrix, 2>>& x, const std::vector<Matrix>& J,
             const std::vector<Matrix>& K, std::size_t first) const {
    const std::size_t nt = X.size();
    Block Y(nt, Vec(kind.params.size(), 0.0));
    const std::size_t per = kind.restricted_sign ? 1 : 2;
    for (std::size_t t = 0; t < nt; ++t) {
        const double rs = kind.restricted_sign;
        const Matrix& Ja = J[first + t * per];
        const Matrix& Ka = K[first + t * per];
        std::array<Matrix, 2> y;
        for (int s = 0; s < 2; ++s) {
            const Space& S = *sp_[s];
            y[s] = Matrix(S.nv, S.no);
            if (!S.no || !S.nv) continue;
            Matrix V(Ja.rows(), Ja.cols());
            for (std::size_t i = 0; i < V.rows(); ++i)
                for (std::size_t j = 0; j < V.cols(); ++j) {
                    const double jb = kind.restricted_sign ? rs * Ja(i, j) : J[first + t * per + 1](i, j);
                    const double ks = s == 0 ? Ka(i, j) : (kind.restricted_sign ? rs * Ka(i, j) : K[first + t * per + 1](i, j));
                    V(i, j) = Ja(i, j) + jb - ks;
                }
            const Matrix two = mul(S.Cv, true, mul(V, false, S.Co, false, threads_), false, threads_);
            const Matrix fx = mul(S.Fvv, false, x[t][s], false, threads_);
            const Matrix xf = mul(x[t][s], false, S.Foo, false, threads_);
            for (std::size_t a = 0; a < S.nv; ++a)
                for (std::size_t i = 0; i < S.no; ++i) y[s](a, i) = 2.0 * (fx(a, i) - xf(a, i) + two(a, i));
        }
        if (kind.shared) {
            // replace F_vv x - x F_oo by the vir-occ block of the commutator [F_s, kappa] of the whole kappa
            const std::size_t nmo = sp_[0]->F.rows();
            const Matrix Kp = shared_kappa(kind, X[t], nmo);
            Matrix full(nmo, nmo);
            for (int s = 0; s < 2; ++s) {
                const Space& S = *sp_[s];
                const Matrix FK = mul(S.F, false, Kp, false, threads_), KF = mul(Kp, false, S.F, false, threads_);
                const Matrix fx = mul(S.Fvv, false, x[t][s], false, threads_);
                const Matrix xf = mul(x[t][s], false, S.Foo, false, threads_);
                for (std::size_t a = 0; a < S.nv; ++a)
                    for (std::size_t i = 0; i < S.no; ++i)
                        full(S.no + a, i) += y[s](a, i) + 2.0 * ((FK(S.no + a, i) - KF(S.no + a, i)) - (fx(a, i) - xf(a, i)));
            }
            const Matrix KG = mul(Kp, false, kind.gradient, false, threads_), GK = mul(kind.gradient, false, Kp, false, threads_);
            for (std::size_t p = 0; p < kind.pairs.size(); ++p) {
                const std::size_t r = kind.pairs[p].first, c = kind.pairs[p].second;
                Y[t][p] = full(r, c) + (KG(r, c) - GK(r, c));
            }
            continue;
        }
        for (std::size_t p = 0; p < kind.params.size(); ++p)
            for (const Entry& e : kind.params[p]) {
                const Space& S = *sp_[e.spin];
                Y[t][p] += e.sign * y[e.spin](e.index / S.no, e.index % S.no);
            }
    }
    return Y;
}

Vec OrbitalHessian::diagonal(const Kind& kind) const {
    Vec d(kind.params.size(), 0.0);
    for (std::size_t p = 0; p < kind.params.size(); ++p)
        for (const Entry& e : kind.params[p]) {
            const Space& S = *sp_[e.spin];
            const std::size_t a = e.index / S.no, i = e.index % S.no;
            d[p] += 2.0 * e.sign * e.sign * (S.Fvv(a, a) - S.Foo(i, i));
        }
    return d;
}

OrbitalRotations rhf_rotations(const OrbitalSpace& a, int sign) {
    Kind k;
    k.name = sign > 0 ? "RHF -> RHF" : "RHF -> UHF";
    k.internal = sign > 0;
    k.restricted_sign = sign;
    k.rotate_beta = sign > 0;
    for (std::size_t v = 0; v < a.nv; ++v)
        for (std::size_t i = 0; i < a.no; ++i)
            k.params.push_back({Entry{0, v * a.no + i, 1.0}, Entry{1, v * a.no + i, static_cast<double>(sign)}});
    return k;
}

OrbitalRotations uhf_rotations(const OrbitalSpace& a, const OrbitalSpace& b) {
    Kind k;
    k.name = "UHF -> UHF";
    add_spin_params(k, 0, a);
    add_spin_params(k, 1, b);
    return k;
}

OrbitalRotations rohf_rotations(const OrbitalSpace& a, const OrbitalSpace& b) {
    const std::size_t na = a.no, nb = b.no, nmo = a.no + a.nv;
    Kind k;
    k.name = "ROHF -> ROHF";
    // closed -> virtual (both spins), open -> virtual (alpha), closed -> open (beta)
    k.shared = true;
    for (std::size_t v = na; v < nmo; ++v)
        for (std::size_t c = 0; c < nb; ++c) {
            k.params.push_back({Entry{0, (v - na) * na + c, 1.0}, Entry{1, (v - nb) * nb + c, 1.0}});
            k.pairs.emplace_back(v, c);
        }
    for (std::size_t v = na; v < nmo; ++v)
        for (std::size_t o = nb; o < na; ++o) {
            k.params.push_back({Entry{0, (v - na) * na + o, 1.0}});
            k.pairs.emplace_back(v, o);
        }
    for (std::size_t o = nb; o < na; ++o)
        for (std::size_t c = 0; c < nb; ++c) {
            k.params.push_back({Entry{1, (o - nb) * nb + c, 1.0}});
            k.pairs.emplace_back(o, c);
        }
    // g(p, q) = F_a(p, q) [p alpha-virtual, q alpha-occupied] + F_b(p, q) [beta], antisymmetric
    k.gradient = Matrix(nmo, nmo);
    for (std::size_t p = 0; p < nmo; ++p)
        for (std::size_t q = 0; q < p; ++q) {
            double g = 0.0;
            if (p >= na && q < na) g += a.F(p, q);
            if (p >= nb && q < nb) g += b.F(p, q);
            k.gradient(p, q) = g;
            k.gradient(q, p) = -g;
        }
    return k;
}

Matrix exp_antisymmetric(const Matrix& K) {
    const std::size_t n = K.rows();
    Matrix M(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < n; ++k) s += K(k, i) * K(k, j);
            M(i, j) = s;
        }
    const EigenResult e = symmetric_eigen(M);
    Matrix A(n, n), B(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            double a = 0.0, b = 0.0;
            for (std::size_t k = 0; k < n; ++k) {
                const double t = std::sqrt(std::max(0.0, e.values[k]));
                const double sinc = t < 1.0e-8 ? 1.0 - t * t / 6.0 : std::sin(t) / t;
                a += e.vectors(i, k) * std::cos(t) * e.vectors(j, k);
                b += e.vectors(i, k) * sinc * e.vectors(j, k);
            }
            A(i, j) = a;
            B(i, j) = b;
        }
    Matrix U = A;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            double s = 0.0;
            for (std::size_t k = 0; k < n; ++k) s += B(i, k) * K(k, j);
            U(i, j) += s;
        }
    return U;
}

}  // namespace psilab
