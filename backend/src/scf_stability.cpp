// 28.0: stability analysis of converged SCF solutions (review of 27.0, R-16); see scf_stability.h.
#include "psilab/scf_stability.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <stdexcept>

#include "psilab/helpers.h"
#include "psilab/linalg.h"

namespace psilab {

namespace {

using Clock = std::chrono::steady_clock;

using Vec = std::vector<double>;
using Block = std::vector<Vec>;

// op(A) op(B) through the blocked GEMM.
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

double dotv(const Vec& a, const Vec& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

// One spin block of the orbital rotations: occupied and virtual orbitals, MO Fock blocks. A trial
// vector of the block is a vir x occ matrix stored row by row, x[a * no + i].
struct Space {
    Matrix Co, Cv, Foo, Fvv;
    Matrix F;  // the whole MO Fock matrix (ROHF -> ROHF)
    std::size_t no = 0, nv = 0;
};

Space make_space(const Matrix& C, std::size_t nocc, const Matrix& F_ao, int threads) {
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

// A rotation parameter of a kind is a combination of alpha (spin 0) and beta (spin 1) vir-occ elements.
struct Entry {
    int spin = 0;
    std::size_t index = 0;
    double sign = 1.0;
};

struct Kind {
    std::string name;
    bool internal = true;
    // RHF kinds: the beta trial density is restricted_sign times the alpha one (+1 singlet, -1
    // triplet), so that only the alpha density is built.
    int restricted_sign = 0;
    bool rotate_beta = true;  // following: also rotate the beta orbitals (RHF -> UHF: alpha only, as PySCF)
    std::vector<std::vector<Entry>> params;
    // ROHF -> ROHF: one rotation kappa of the one set of orbitals for both spins. Parameter p is the
    // element pairs[p] = (row, column) of kappa (row > column). The Hessian contains the Fock
    // commutators [F_s, kappa] of the whole kappa (its closed-open part is an occupied-occupied
    // rotation for alpha, its open-virtual part a virtual-virtual one for beta, and both couple to
    // the nonzero alpha and beta gradients) and the transport term (kappa g - g kappa)/2 of the
    // ROHF gradient g (zero at convergence), as in PySCF 2.15 (newton_ah.gen_g_hop_rohf).
    bool shared = false;
    std::vector<std::pair<std::size_t, std::size_t>> pairs;
    Matrix gradient;  // antisymmetric ROHF gradient matrix g
};

Matrix shared_kappa(const Kind& k, const Vec& x, std::size_t nmo) {
    Matrix K(nmo, nmo);
    for (std::size_t p = 0; p < k.pairs.size(); ++p) {
        K(k.pairs[p].first, k.pairs[p].second) += x[p];
        K(k.pairs[p].second, k.pairs[p].first) -= x[p];
    }
    return K;
}

// The Hessian-vector products of the two-spin (UHF) form,
//   y_s = 2 [F_vv x_s - x_s F_oo + C_v' (J(D_a) + J(D_b) - K(D_s)) C_o],  D_s = C_v x_s C_o' + transpose,
// for a block of trial vectors at once (one pass over the integrals).
class HessianOperator {
public:
    HessianOperator(const FockBuilder& fock, const Space& a, const Space& b, int threads)
        : fock_(fock), sp_{&a, &b}, threads_(threads) {}

    // Products for several kinds at once: one integral pass (build_jk) for all their trial vectors.
    std::vector<Block> apply_many(const std::vector<const Kind*>& kinds, const std::vector<Block>& X) {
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

    Block apply(const Kind& kind, const Block& X) { return apply_many({&kind}, {X})[0]; }

private:
    // the transition densities D_s = C_v x_s C_o' + transpose of the trial vectors (appended to D)
    std::vector<std::array<Matrix, 2>> densities(const Kind& kind, const Block& X, std::vector<Matrix>& D) const {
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

    Block finish(const Kind& kind, const Block& X, const std::vector<std::array<Matrix, 2>>& x, const std::vector<Matrix>& J,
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

public:
    Vec diagonal(const Kind& kind) const {
        Vec d(kind.params.size(), 0.0);
        for (std::size_t p = 0; p < kind.params.size(); ++p)
            for (const Entry& e : kind.params[p]) {
                const Space& S = *sp_[e.spin];
                const std::size_t a = e.index / S.no, i = e.index % S.no;
                d[p] += 2.0 * e.sign * e.sign * (S.Fvv(a, a) - S.Foo(i, i));
            }
        return d;
    }

    int products() const { return products_; }

private:
    const FockBuilder& fock_;
    std::array<const Space*, 2> sp_;
    int threads_ = 1;
    int products_ = 0;
};

struct DavidsonResult {
    double value = std::numeric_limits<double>::infinity();
    Vec vector;
    bool converged = true;
    int iterations = 0;
};

// Lowest eigenpair of a symmetric operator (Davidson with the diagonal preconditioner), as a state that is
// advanced step by step, so that the problems of several kinds share the integral pass of their products.
// Three Ritz vectors are kept (and survive a restart); only the lowest is corrected. The start vectors are the
// unit vectors of the lowest diagonal elements with deterministic pseudo-random elements of total norm about
// 0.3 added: every Ritz vector then has components in every irreducible representation, so that the
// corrections reach the lowest root even when the lowest diagonal elements all belong to other symmetries
// (a pure unit-vector start can miss a symmetry-breaking instability, e.g. ROHF -> ROHF of O2).
class Davidson {
public:
    Davidson(const Vec& diag, double tol, int max_iter) : diag_(diag), n_(diag.size()), tol_(tol), max_iter_(max_iter) {
        if (n_ == 0) {
            done_ = true;
            return;
        }
        std::vector<std::size_t> order(n_);
        for (std::size_t i = 0; i < n_; ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return diag_[a] < diag_[b]; });
        std::uint64_t seed = 0x9E3779B97F4A7C15ull;
        auto rnd = [&seed]() {
            seed = seed * 6364136223846793005ull + 1442695040888963407ull;
            return static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53) * 2.0 - 1.0;
        };
        const double noise = 0.3 / std::sqrt(static_cast<double>(n_));
        Block guess;
        for (std::size_t k = 0; k < std::min<std::size_t>(n_, 8); ++k) {
            Vec v(n_, 0.0);
            for (auto& x : v) x = noise * rnd();
            v[order[k]] = 1.0;
            guess.push_back(v);
        }
        pending_ = orthonormalise(std::move(guess));
        if (pending_.empty()) done_ = true;
    }

    bool done() const { return done_; }
    // the trial vectors whose products are needed next (empty when done)
    const Block& pending() const { return pending_; }

    // takes the products of pending(), performs the Rayleigh-Ritz step, and sets the next trial vectors
    void advance(const Block& products) {
        for (std::size_t k = 0; k < pending_.size(); ++k) {
            V_.push_back(std::move(pending_[k]));
            AV_.push_back(products[k]);
        }
        pending_.clear();
        res_.iterations = ++iterations_;
        const std::size_t m = V_.size();
        Matrix G(m, m);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j <= i; ++j) G(i, j) = G(j, i) = 0.5 * (dotv(V_[i], AV_[j]) + dotv(V_[j], AV_[i]));
        const EigenResult e = symmetric_eigen(G);
        const std::size_t nr = std::min<std::size_t>(std::min<std::size_t>(3, n_), m);
        Block ritz(nr, Vec(n_, 0.0)), aritz(nr, Vec(n_, 0.0));
        for (std::size_t r = 0; r < nr; ++r)
            for (std::size_t k = 0; k < m; ++k) {
                const double c = e.vectors(k, r);
                for (std::size_t i = 0; i < n_; ++i) {
                    ritz[r][i] += c * V_[k][i];
                    aritz[r][i] += c * AV_[k][i];
                }
            }
        Vec res_v(n_);
        for (std::size_t i = 0; i < n_; ++i) res_v[i] = aritz[0][i] - e.values[0] * ritz[0][i];
        const double rn = std::sqrt(dotv(res_v, res_v));
        res_.value = e.values[0];
        res_.vector = ritz[0];
        if (rn <= tol_ || m >= n_) {
            finish(true);
            return;
        }
        if (iterations_ >= max_iter_) {
            finish(false);
            return;
        }
        for (std::size_t i = 0; i < n_; ++i) {
            double d = diag_[i] - e.values[0];
            if (std::fabs(d) < 1.0e-4) d = d < 0.0 ? -1.0e-4 : 1.0e-4;
            res_v[i] /= d;
        }
        if (m + 1 > kMaxSubspace) {  // restart from the Ritz vectors
            V_ = std::move(ritz);
            AV_ = std::move(aritz);
        }
        pending_ = orthonormalise({res_v});
        if (pending_.empty()) finish(rn <= 10.0 * tol_);
    }

    DavidsonResult result() const { return res_; }

private:
    static constexpr std::size_t kMaxSubspace = 40;

    Block orthonormalise(Block cand) const {
        Block added;
        for (auto& v : cand) {
            for (int pass = 0; pass < 2; ++pass) {
                for (const auto& u : V_) {
                    const double c = dotv(u, v);
                    for (std::size_t i = 0; i < n_; ++i) v[i] -= c * u[i];
                }
                for (const auto& u : added) {
                    const double c = dotv(u, v);
                    for (std::size_t i = 0; i < n_; ++i) v[i] -= c * u[i];
                }
            }
            const double nv = std::sqrt(dotv(v, v));
            if (nv < 1.0e-8) continue;
            for (auto& x : v) x /= nv;
            added.push_back(std::move(v));
            if (V_.size() + added.size() >= n_) break;
        }
        return added;
    }

    void finish(bool converged) {
        done_ = true;
        res_.converged = converged;
        // deterministic sign: the largest element positive
        std::size_t imax = 0;
        for (std::size_t i = 1; i < res_.vector.size(); ++i)
            if (std::fabs(res_.vector[i]) > std::fabs(res_.vector[imax])) imax = i;
        if (!res_.vector.empty() && res_.vector[imax] < 0.0)
            for (auto& x : res_.vector) x = -x;
    }

    Vec diag_;
    std::size_t n_;
    double tol_;
    int max_iter_;
    int iterations_ = 0;
    bool done_ = false;
    Block V_, AV_, pending_;
    DavidsonResult res_;
};

// All vir-occ elements of one spin as single parameters.
void add_spin_params(Kind& k, int spin, const Space& S) {
    for (std::size_t a = 0; a < S.nv; ++a)
        for (std::size_t i = 0; i < S.no; ++i) k.params.push_back({Entry{spin, a * S.no + i, 1.0}});
}

// exp(K) of an antisymmetric matrix: with K'K = V diag(t^2) V', exp(K) = V cos(t) V' + V (sin t / t) V' K.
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

// The antisymmetric MO rotation of one spin from its vir-occ trial matrix.
Matrix kappa_of(const Matrix& x, std::size_t nmo, std::size_t no) {
    Matrix k(nmo, nmo);
    for (std::size_t a = 0; a < x.rows(); ++a)
        for (std::size_t i = 0; i < no; ++i) {
            k(no + a, i) = x(a, i);
            k(i, no + a) = -x(a, i);
        }
    return k;
}

std::string eigen_list(const StabilityAnalysis& a, bool unstable_only) {
    std::string s;
    for (const auto& e : a.eigenvalues) {
        if (unstable_only && !e.unstable) continue;
        s += (s.empty() ? "" : "; ") + e.kind + strprintf_cut(2048, ": %.6f E_h", e.eigenvalue);
    }
    return s;
}

}  // namespace

std::string canonical_stability_mode(const std::string& text) {
    std::string t;
    for (char c : text)
        if (c != ' ' && c != '-' && c != '_') t += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (t == "check" || t == "yes" || t == "on" || t == "true" || t == "1") return "check";
    if (t == "follow") return "follow";
    if (t == "off" || t == "no" || t == "false" || t == "0" || t == "none") return "off";
    return "";
}

StabilityAnalysis analyze_scf_stability(const Molecule& mol, const BasisSet& basis, const RHFResult& scf,
                                        const RHFOptions& options, const FockBuilder* given) {
    (void)mol;
    const auto t0 = Clock::now();
    StabilityAnalysis out;
    out.reference = scf.reference;
    out.energy = scf.total_energy;
    // 28.0 (batch B7, OI-31): the given builder (that of the SCF), else one of its own (until 28.0 always)
    FockSlot local;
    bool built = false;
    const FockBuilder& fock = scf_fock_builder(basis, options, nullptr, given, local, &built);
    out.reused_builder = !built;
    out.integral_seconds = built ? fock.setup_seconds() : 0.0;
    const int threads = fock.threads();
    const std::size_t nmo = scf.C.cols();
    Space a, b;
    std::vector<Kind> kinds;
    if (scf.reference == "RHF") {
        // the Fock matrix of the converged density: F = H + G(P)
        Matrix F = fock.build(scf.P);
        for (std::size_t i = 0; i < F.rows(); ++i)
            for (std::size_t j = 0; j < F.cols(); ++j) F(i, j) += scf.H(i, j);
        a = make_space(scf.C, static_cast<std::size_t>(scf.n_occupied), F, threads);
        b = a;
        for (int sign : {1, -1}) {
            Kind k;
            k.name = sign > 0 ? "RHF -> RHF" : "RHF -> UHF";
            k.internal = sign > 0;
            k.restricted_sign = sign;
            k.rotate_beta = sign > 0;
            for (std::size_t v = 0; v < a.nv; ++v)
                for (std::size_t i = 0; i < a.no; ++i)
                    k.params.push_back({Entry{0, v * a.no + i, 1.0}, Entry{1, v * a.no + i, static_cast<double>(sign)}});
            kinds.push_back(std::move(k));
        }
    } else if (scf.reference == "UHF") {
        a = make_space(scf.C, static_cast<std::size_t>(scf.n_alpha), scf.Fa, threads);
        b = make_space(scf.Cb, static_cast<std::size_t>(scf.n_beta), scf.Fb, threads);
        Kind k;
        k.name = "UHF -> UHF";
        add_spin_params(k, 0, a);
        add_spin_params(k, 1, b);
        kinds.push_back(std::move(k));
    } else if (scf.reference == "ROHF") {
        const std::size_t na = static_cast<std::size_t>(scf.n_alpha), nb = static_cast<std::size_t>(scf.n_beta);
        a = make_space(scf.C, na, scf.Fa, threads);
        b = make_space(scf.C, nb, scf.Fb, threads);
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
        kinds.push_back(std::move(k));
        Kind u;
        u.name = "ROHF -> UHF";
        u.internal = false;
        add_spin_params(u, 0, a);
        add_spin_params(u, 1, b);
        kinds.push_back(std::move(u));
    } else {
        throw std::runtime_error("stability analysis: unknown reference " + scf.reference);
    }
    HessianOperator H(fock, a, b, threads);
    // the kinds advance together: one integral pass per iteration for all of them
    std::vector<Davidson> dav;
    for (const Kind& k : kinds) dav.emplace_back(H.diagonal(k), 1.0e-5, 100);
    for (;;) {
        std::vector<const Kind*> active;
        std::vector<Block> X;
        std::vector<std::size_t> which;
        for (std::size_t k = 0; k < kinds.size(); ++k)
            if (!dav[k].done()) {
                active.push_back(&kinds[k]);
                X.push_back(dav[k].pending());
                which.push_back(k);
            }
        if (active.empty()) break;
        const std::vector<Block> Y = H.apply_many(active, X);
        for (std::size_t q = 0; q < which.size(); ++q) dav[which[q]].advance(Y[q]);
    }
    for (std::size_t kk = 0; kk < kinds.size(); ++kk) {
        const Kind& k = kinds[kk];
        StabilityEigenvalue ev;
        ev.kind = k.name;
        ev.internal = k.internal;
        ev.parameters = static_cast<int>(k.params.size());
        const DavidsonResult d = dav[kk].result();
        ev.eigenvalue = d.value;
        ev.converged = d.converged;
        ev.iterations = d.iterations;
        ev.unstable = std::isfinite(d.value) && d.value < kStabilityThreshold;
        if (!d.vector.empty()) {
            std::array<Matrix, 2> x{Matrix(a.nv, a.no), Matrix(b.nv, b.no)};
            for (std::size_t p = 0; p < k.params.size(); ++p)
                for (const Entry& e : k.params[p]) {
                    const Space& S = e.spin == 0 ? a : b;
                    x[e.spin](e.index / S.no, e.index % S.no) += e.sign * d.vector[p];
                }
            ev.kappa_a = k.shared ? shared_kappa(k, d.vector, nmo) : kappa_of(x[0], nmo, a.no);
            ev.kappa_b = k.shared ? ev.kappa_a : k.rotate_beta ? kappa_of(x[1], nmo, b.no) : Matrix(nmo, nmo);
        }
        out.eigenvalues.push_back(std::move(ev));
    }
    out.hessian_products = H.products();
    out.seconds = seconds_since(t0);
    return out;
}

SCFStability scf_stability(const Molecule& mol, const BasisSet& basis, RHFResult& scf, const RHFOptions& options,
                           const std::string& mode, int max_steps, const FockBuilder* given) {
    const auto t0 = Clock::now();
    SCFStability st;
    st.mode = mode;
    // 28.0 (batch B7, OI-31): one builder for every analysis and every SCF of the steps: the given one (that of the SCF of
    // `scf`), else one built here and freed on return. At most one copy of the stored integrals exists at a time, as
    // before (until 28.0 each analysis and each SCF of a step built its own, after the previous one was freed).
    FockSlot own;
    bool built = false;
    const FockBuilder& fock = scf_fock_builder(basis, options, nullptr, given, own, &built);
    if (built) st.fock_builds = 1;
    st.initial_reference = st.lowest_reference = scf.reference;
    st.initial_energy = st.lowest_energy = scf.total_energy;
    RHFResult current = scf;
    for (int step = 0;; ++step) {
        StabilityAnalysis an = analyze_scf_stability(mol, basis, current, options, &fock);
        st.hessian_products += an.hessian_products;
        if (!an.reused_builder) ++st.fock_builds;
        st.analyses.push_back(an);
        if (step == 0) st.stable = an.stable();
        st.final_stable = an.stable();
        if (an.stable() || step >= max_steps) break;
        // internal instabilities first, then the change of the kind of determinant
        const StabilityEigenvalue* pick = nullptr;
        for (const auto& e : an.eigenvalues)
            if (e.unstable && e.internal && (!pick || e.eigenvalue < pick->eigenvalue)) pick = &e;
        if (!pick)
            for (const auto& e : an.eigenvalues)
                if (e.unstable && (!pick || e.eigenvalue < pick->eigenvalue)) pick = &e;
        StabilityStep s;
        s.kind = pick->kind;
        s.eigenvalue = pick->eigenvalue;
        s.reference_before = current.reference;
        s.reference_after = pick->internal ? current.reference : "UHF";
        s.energy_before = current.total_energy;
        // 28.0 (batch B2): the SCF is converged from C exp(+kappa) and from C exp(-kappa), and the lower solution
        // is kept. The sign of an eigenvector is arbitrary (finish() of the Davidson makes its largest element
        // positive), and the two signs can lead to different solutions: NO2 ROHF/STO-3G at its ROMP2/STO-3G
        // minimum reaches UHF -201.3360269152 or -201.3302909584 E_h, and with one sign ΨLab took either path from
        // run to run. A tie (within 1e-8 E_h) keeps +kappa.
        const Matrix Ea = exp_antisymmetric(pick->kappa_a), Eb = exp_antisymmetric(pick->kappa_b);
        const Matrix& Cb0 = current.reference == "UHF" ? current.Cb : current.C;
        RHFResult tried[2];
        bool ok[2] = {false, false};
        for (int k = 0; k < 2; ++k) {
            const bool minus = k == 1;  // exp(-kappa) = exp(kappa)^T
            const Matrix Ca = mul(current.C, false, Ea, minus, 1);
            const Matrix Cb = mul(Cb0, false, Eb, minus, 1);
            RHFOptions o = options;
            o.reference = s.reference_after;
            o.guess_orbitals = &Ca;
            o.guess_orbitals_b = s.reference_after == "UHF" ? &Cb : nullptr;
            try {
                tried[k] = run_scf(mol, basis, o, RHFProgress(), nullptr, &fock);
                ok[k] = true;
                s.iterations += tried[k].iterations;
            } catch (const std::exception&) {
            }
        }
        st.scf_iterations += s.iterations;
        auto lower = [&](int k) { return ok[k] && tried[k].converged && tried[k].total_energy < current.total_energy - 1.0e-8; };
        auto conv = [&](int k) { return ok[k] && tried[k].converged; };
        // the lower of two lower solutions (+kappa in a tie), else the one that lowers the energy, else a converged
        // one, else one that ran
        int keep = 0;
        if (lower(0) && lower(1)) keep = tried[1].total_energy < tried[0].total_energy - 1.0e-8 ? 1 : 0;
        else if (lower(0) || lower(1)) keep = lower(1) ? 1 : 0;
        else if (conv(0) || conv(1)) keep = conv(0) ? 0 : 1;
        else keep = ok[0] ? 0 : 1;
        if (!ok[keep]) {  // no SCF ran (both threw)
            st.steps.push_back(s);
            break;
        }
        s.lowered = lower(keep);
        RHFResult next = std::move(tried[keep]);
        s.sign = keep == 0 ? 1 : -1;
        s.other_ran = ok[1 - keep];
        if (s.other_ran) {
            s.energy_other = tried[1 - keep].total_energy;
            s.converged_other = tried[1 - keep].converged;
        }
        s.converged = next.converged;
        s.energy_after = next.total_energy;
        st.steps.push_back(s);
        if (!s.lowered) break;
        current = std::move(next);
        st.lower_found = true;
        st.lowest_reference = current.reference;
        st.lowest_energy = current.total_energy;
    }
    if (mode == "follow" && st.lower_found) {
        scf = current;
        st.followed = true;
    }
    st.seconds = seconds_since(t0);

    // warnings and the block of the output file
    const StabilityAnalysis& first = st.analyses.front();
    const double lowering_meh = (st.initial_energy - st.lowest_energy) * 1.0e3;
    if (!st.stable) {
        std::string w = strprintf_cut(2048, "SCF stability: the %s solution (E = %.10f E_h) is unstable (", st.initial_reference.c_str(),
                               st.initial_energy) +
                         eigen_list(first, true) + "; lowest eigenvalues of the orbital Hessian). ";
        if (!st.lower_found) {
            w += "Following the instability did not give a lower converged solution.";
        } else if (st.followed) {
            w += strprintf_cut(2048, "It was followed (scf_stability = follow): the calculation continues with the %s solution, "
                        "E = %.10f E_h, %.3f mE_h lower.",
                        st.lowest_reference.c_str(), st.lowest_energy, lowering_meh);
            if (st.lowest_reference != st.initial_reference)
                w += " The reference changed from " + st.initial_reference + " to " + st.lowest_reference + ".";
        } else {
            w += strprintf_cut(2048, "A lower solution exists: %s, E = %.10f E_h, %.3f mE_h below the reported energy. The reported "
                        "results refer to the higher solution; scf_stability = follow continues from the lower one.",
                        st.lowest_reference.c_str(), st.lowest_energy, lowering_meh);
        }
        // e.g. RHF -> RHF, then RHF -> UHF: the lowest solution of the original kind as well
        if (st.lower_found && st.lowest_reference != st.initial_reference) {
            double best = st.initial_energy;
            for (const auto& x : st.steps)
                if (x.lowered && x.reference_after == st.initial_reference) best = std::min(best, x.energy_after);
            if (best < st.initial_energy)
                w += strprintf_cut(2048, " The lowest %s solution found has E = %.10f E_h (%.3f mE_h below).", st.initial_reference.c_str(),
                            best, (st.initial_energy - best) * 1.0e3);
        }
        if (st.lower_found && !st.final_stable)
            w += " The lowest solution found is still unstable (" + eigen_list(st.analyses.back(), true) + ").";
        st.warnings.push_back(w);
    }
    std::string& t = st.text;
    t += "\n    SCF stability analysis (" + mode +
         "): lowest eigenvalues of the orbital Hessian, E_h (negative: a lower solution exists)\n";
    auto table = [&](const StabilityAnalysis& an, const std::string& indent) {
        for (const auto& e : an.eigenvalues) {
            const std::string state = !std::isfinite(e.eigenvalue) ? "no rotations"
                                      : e.unstable                  ? "UNSTABLE"
                                                                    : "stable";
            t += indent + strprintf_cut(2048, "%-13s %14.6f   %s%s\n", e.kind.c_str(), std::isfinite(e.eigenvalue) ? e.eigenvalue : 0.0,
                                 state.c_str(), e.converged ? "" : " (Davidson not converged)");
        }
    };
    table(first, "      ");
    for (std::size_t k = 0; k < st.steps.size(); ++k) {
        const StabilityStep& s = st.steps[k];
        t += strprintf_cut(2048, "      step %zu: along the %s eigenvector (%s sign), %s %.10f E_h -> %s %.10f E_h%s\n", k + 1,
                    s.kind.c_str(), s.sign > 0 ? "+" : "-", s.reference_before.c_str(), s.energy_before, s.reference_after.c_str(),
                    s.energy_after, !s.converged ? " (SCF not converged)" : s.lowered ? "" : " (not lower; stopped)");
        if (s.other_ran)
            t += strprintf_cut(2048, "        the other sign: %s %.10f E_h%s\n", s.reference_after.c_str(), s.energy_other,
                        s.converged_other ? "" : " (SCF not converged)");
        if (s.lowered && k + 1 < st.analyses.size()) table(st.analyses[k + 1], "        ");
    }
    if (st.stable) {
        t += "      The SCF solution is stable: no lower solution of these kinds.\n";
    } else if (st.lower_found) {
        t += strprintf_cut(2048, "      Lowest solution found: %s, E = %.10f E_h, %.6f mE_h below the SCF solution (%s)%s\n",
                    st.lowest_reference.c_str(), st.lowest_energy, lowering_meh,
                    st.followed ? "followed: the results below refer to it" : "not followed: the results refer to the SCF solution",
                    st.final_stable ? "" : "; still unstable");
    }
    t += strprintf_cut(2048, "      Time %.2f s (%d Hessian-vector products, %d SCF iterations)\n", st.seconds, st.hessian_products,
                st.scf_iterations);
    return st;
}

}  // namespace psilab
