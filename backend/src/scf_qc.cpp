// 29.0: the quadratically convergent SCF (scf_qc.h).
#include "psilab/scf_qc.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include "psilab/job.h"
#include "psilab/orbital_hessian.h"

namespace psilab {

namespace {

using Vec = std::vector<double>;

double dotv(const Vec& a, const Vec& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

double max_element_abs(const Vec& a) {
    double m = 0.0;
    for (double x : a) m = std::max(m, std::fabs(x));
    return m;
}

double max_element_abs(const Matrix& a) {
    double m = 0.0;
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) m = std::max(m, std::fabs(a(i, j)));
    return m;
}

// Orbitals with their densities, Fock matrices and energy.
struct State {
    std::array<Matrix, 2> C;     // RHF, ROHF: C[1] empty
    std::array<Matrix, 2> P, F;  // AO, one electron per orbital; RHF: P[1], F[1] empty
    double energy = 0.0;         // electronic
};

class OrbitalOptimiser {
public:
    explicit OrbitalOptimiser(const QCProblem& p)
        : p_(p), closed_(p.reference == "RHF"), uhf_(p.reference == "UHF"), threads_(p.fock->threads()),
          na_(static_cast<std::size_t>(p.n_alpha)), nb_(static_cast<std::size_t>(p.n_beta)), nmo_(p.X->cols()) {
        if (!closed_ && !uhf_ && p.reference != "ROHF") throw std::invalid_argument("unknown reference " + p.reference);
        if (closed_ && na_ != nb_) throw std::invalid_argument("RHF needs equal numbers of alpha and beta electrons");
    }

    QCResult run(const Matrix& a, const Matrix& b, const RHFProgress& progress);
    void start(const Matrix& a, const Matrix& b) {
        State s;
        s.C[0] = complete(a, na_);
        if (uhf_) s.C[1] = complete(b, nb_);
        evaluate(s);
        accept(std::move(s));
    }
    const State& state() const { return s_; }
    const Vec& gradient() const { return g_; }
    Vec hessian_times(const Vec& x) {
        ++builds_;
        OrbitalHessian h(*p_.fock, a_, closed_ ? a_ : b_, threads_);
        return h.apply(kind_, {x})[0];
    }
    State rotated(const Vec& x, double t) {
        State n;
        if (uhf_) {
            const std::size_t first = a_.no * a_.nv;
            n.C[0] = mul(s_.C[0], false, exp_antisymmetric(kappa(x, t, 0, a_)), false, threads_);
            n.C[1] = mul(s_.C[1], false, exp_antisymmetric(kappa(x, t, first, b_)), false, threads_);
        } else if (closed_) {
            n.C[0] = mul(s_.C[0], false, exp_antisymmetric(kappa(x, t, 0, a_)), false, threads_);
        } else {
            Vec y = x;
            for (double& v : y) v *= t;
            n.C[0] = mul(s_.C[0], false, exp_antisymmetric(shared_kappa(kind_, y, nmo_)), false, threads_);
        }
        evaluate(n);
        return n;
    }

private:
    // vir x occ elements x[first + a * no + i] times t as an antisymmetric matrix
    Matrix kappa(const Vec& x, double t, std::size_t first, const OrbitalSpace& s) const {
        Matrix k(nmo_, nmo_);
        for (std::size_t a = 0; a < s.nv; ++a)
            for (std::size_t i = 0; i < s.no; ++i) {
                const double v = t * x[first + a * s.no + i];
                k(s.no + a, i) = v;
                k(i, s.no + a) = -v;
            }
        return k;
    }

    // The given occupied orbitals, orthonormalised (Loewdin) in the space of X, and an orthonormal basis of its complement.
    Matrix complete(const Matrix& occupied, std::size_t no) const {
        if (occupied.rows() != p_.S->rows() || occupied.cols() < no) throw std::invalid_argument("QC: wrong starting orbitals");
        Matrix T = no ? mul(*p_.X, true, mul(*p_.S, false, columns(occupied, 0, no), false, threads_), false, threads_) : Matrix(nmo_, 0);
        Matrix U(nmo_, nmo_);
        if (no) {
            const EigenResult e = symmetric_eigen(mul(T, true, T, false, threads_));
            if (e.values.front() < 1.0e-6) throw std::runtime_error("QC: linearly dependent starting orbitals");
            Matrix h(no, no);
            for (std::size_t a = 0; a < no; ++a)
                for (std::size_t b = 0; b < no; ++b)
                    for (std::size_t k = 0; k < no; ++k) h(a, b) += e.vectors(a, k) * e.vectors(b, k) / std::sqrt(e.values[k]);
            T = mul(T, false, h, false, threads_);
        }
        const EigenResult v = symmetric_eigen(no ? mul(T, false, T, true, threads_) : Matrix(nmo_, nmo_));
        for (std::size_t i = 0; i < nmo_; ++i) {
            for (std::size_t k = 0; k < no; ++k) U(i, k) = T(i, k);
            for (std::size_t k = no; k < nmo_; ++k) U(i, k) = v.vectors(i, k - no);  // eigenvalue 0
        }
        return mul(*p_.X, false, U, false, threads_);
    }

    Matrix density(const Matrix& C, std::size_t no) const {
        const Matrix o = columns(C, 0, no);
        return no ? mul(o, false, o, true, threads_) : Matrix(C.rows(), C.rows());
    }

    void evaluate(State& s) {
        ++builds_;
        const std::size_t n = p_.H->rows();
        const Matrix& H = *p_.H;
        s.energy = 0.0;
        if (closed_) {
            s.P[0] = density(s.C[0], na_);
            Matrix P(n, n);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) P(i, j) = 2.0 * s.P[0](i, j);
            s.F[0] = p_.fock->build(P);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) {
                    s.F[0](i, j) += H(i, j);
                    s.energy += s.P[0](i, j) * (H(i, j) + s.F[0](i, j));
                }
            return;
        }
        s.P[0] = density(s.C[0], na_);
        s.P[1] = density(uhf_ ? s.C[1] : s.C[0], nb_);
        std::vector<Matrix> J, K;
        p_.fock->build_jk({s.P[0], s.P[1]}, J, K);
        for (std::size_t q = 0; q < 2; ++q) {
            s.F[q] = Matrix(n, n);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) {
                    s.F[q](i, j) = H(i, j) + J[0](i, j) + J[1](i, j) - K[q](i, j);
                    s.energy += 0.5 * s.P[q](i, j) * (H(i, j) + s.F[q](i, j));
                }
        }
    }

    // E(n) - E(s_), or E(n) - E(from), without the difference of two large numbers
    double change(const State& n) const { return change(n, s_); }
    double change(const State& n, const State& from) const {
        double e = 0.0;
        for (std::size_t q = 0; q < (closed_ ? 1u : 2u); ++q)
            for (std::size_t i = 0; i < n.P[q].rows(); ++i)
                for (std::size_t j = 0; j < n.P[q].cols(); ++j)
                    e += (n.P[q](i, j) - from.P[q](i, j)) * (n.F[q](i, j) + from.F[q](i, j));
        return closed_ ? e : 0.5 * e;
    }

    // The derivative of the energy with respect to the parameters at orbitals and Fock matrices.
    static Vec energy_gradient(const OrbitalRotations& kind, const OrbitalSpace& a, const OrbitalSpace& b) {
        Vec g(kind.params.size(), 0.0);
        for (std::size_t p = 0; p < g.size(); ++p)
            for (const OrbitalRotations::Entry& e : kind.params[p]) {
                const OrbitalSpace& S = e.spin == 0 ? a : b;
                g[p] += 2.0 * e.sign * S.F(S.no + e.index / S.no, e.index % S.no);
            }
        return g;
    }
    Vec gradient_at(const State& n) const {
        const OrbitalSpace a = orbital_space(n.C[0], na_, n.F[0], threads_);
        if (closed_) return energy_gradient(kind_, a, a);
        return energy_gradient(kind_, a, orbital_space(uhf_ ? n.C[1] : n.C[0], nb_, n.F[1], threads_));
    }

    // C with the columns first ... last - 1 replaced by the eigenvectors of the Fock matrix F in their space
    void canonicalise(Matrix& C, const Matrix& F, std::size_t first, std::size_t last) const {
        if (last <= first) return;
        const Matrix c = columns(C, first, last - first);
        const EigenResult e = symmetric_eigen(mul(c, true, mul(F, false, c, false, threads_), false, threads_));
        const Matrix r = mul(c, false, e.vectors, false, threads_);
        for (std::size_t i = 0; i < C.rows(); ++i)
            for (std::size_t k = first; k < last; ++k) C(i, k) = r(i, k - first);
    }

    // Takes the state n: orbitals canonical within the blocks, spaces, gradient, diagonal.
    void accept(State n) {
        s_ = std::move(n);
        if (closed_) {
            canonicalise(s_.C[0], s_.F[0], 0, na_);
            canonicalise(s_.C[0], s_.F[0], na_, nmo_);
        } else if (uhf_) {
            canonicalise(s_.C[0], s_.F[0], 0, na_);
            canonicalise(s_.C[0], s_.F[0], na_, nmo_);
            canonicalise(s_.C[1], s_.F[1], 0, nb_);
            canonicalise(s_.C[1], s_.F[1], nb_, nmo_);
        } else {
            Matrix F(s_.F[0].rows(), s_.F[0].cols());
            for (std::size_t i = 0; i < F.rows(); ++i)
                for (std::size_t j = 0; j < F.cols(); ++j) F(i, j) = 0.5 * (s_.F[0](i, j) + s_.F[1](i, j));
            canonicalise(s_.C[0], F, 0, nb_);
            canonicalise(s_.C[0], F, nb_, na_);
            canonicalise(s_.C[0], F, na_, nmo_);
        }
        a_ = orbital_space(s_.C[0], na_, s_.F[0], threads_);
        if (closed_) {
            kind_ = rhf_rotations(a_, 1);
            g_ = energy_gradient(kind_, a_, a_);
            d_ = OrbitalHessian(*p_.fock, a_, a_, threads_).diagonal(kind_);
        } else {
            b_ = orbital_space(uhf_ ? s_.C[1] : s_.C[0], nb_, s_.F[1], threads_);
            kind_ = uhf_ ? uhf_rotations(a_, b_) : rohf_rotations(a_, b_);
            g_ = energy_gradient(kind_, a_, b_);
            d_ = OrbitalHessian(*p_.fock, a_, b_, threads_).diagonal(kind_);
        }
        largest_ = printed_gradient();
    }

    // The effective Fock matrix of ROHF in the MO basis (scf_open.cpp), RHF and UHF: the Fock matrix of a spin.
    Matrix effective() const {
        Matrix F(nmo_, nmo_);
        auto occupation = [&](std::size_t p) { return p < nb_ ? 2 : (p < na_ ? 1 : 0); };
        for (std::size_t p = 0; p < nmo_; ++p)
            for (std::size_t q = 0; q < nmo_; ++q) {
                const int np = occupation(p), nq = occupation(q);
                F(p, q) = np + nq == 3                             ? b_.F(p, q)
                          : np != nq && (np == 1 || nq == 1)       ? a_.F(p, q)
                                                                   : 0.5 * (a_.F(p, q) + b_.F(p, q));
            }
        return F;
    }

    // The largest element of X'(FPS - SPF)X as the ordinary SCF prints it: with U = X'SC and the MO Fock matrix F, it is
    // U (F n - n F) U' (n: the occupation numbers; RHF: 2 and 0).
    double printed_gradient() const {
        auto largest = [&](const Matrix& F, const Matrix& C, std::size_t full, std::size_t single, double occupation) {
            Matrix M(nmo_, nmo_);
            auto n = [&](std::size_t p) { return p < full ? occupation : (p < single ? 1.0 : 0.0); };
            for (std::size_t p = 0; p < nmo_; ++p)
                for (std::size_t q = 0; q < nmo_; ++q) M(p, q) = F(p, q) * (n(q) - n(p));
            const Matrix U = mul(*p_.X, true, mul(*p_.S, false, C, false, threads_), false, threads_);
            return max_element_abs(mul(U, false, mul(M, false, U, true, threads_), false, threads_));
        };
        if (closed_) return largest(a_.F, s_.C[0], na_, na_, 2.0);
        if (uhf_) return std::max(largest(a_.F, s_.C[0], na_, na_, 1.0), largest(b_.F, s_.C[1], nb_, nb_, 1.0));
        return largest(effective(), s_.C[0], nb_, na_, 2.0);
    }

    bool same_spins() const {
        if (!uhf_ || na_ != nb_) return false;
        double m = 0.0;
        for (std::size_t p = 0; p < nmo_; ++p) m = std::max(m, std::fabs(a_.F(p, p) - b_.F(p, p)));
        for (std::size_t i = 0; i < s_.P[0].rows() && m < 1.0e-6; ++i)
            for (std::size_t j = 0; j < s_.P[0].cols(); ++j) m = std::max(m, std::fabs(s_.P[0](i, j) - s_.P[1](i, j)));
        return m < 1.0e-6;
    }

    bool exchange(bool converged);
    bool linear_search(double* change_of_energy);
    // The step of the Newton-Raphson equations: H x = -g by conjugate gradients within the limit of the rotations.
    struct Newton {
        Vec x;
        bool at_limit = false;
        double slope = 0.0, predicted = 0.0;  // g.x and the energy change of the quadratic model
    };
    Newton solve();
    void remember(const Vec& x);
    Vec recall() const;
    bool newton_step(double* change_of_energy);
    bool relaxed_step(const Newton& step, State first, double* change_of_energy);
    double rounding() const { return 1.0e-14 * std::fabs(s_.energy + p_.nuclear_repulsion); }

    const QCProblem& p_;
    bool closed_, uhf_;
    int threads_;
    std::size_t na_, nb_, nmo_;
    State s_;
    OrbitalSpace a_, b_;
    OrbitalRotations kind_;
    Vec g_, d_;
    double largest_ = 0.0;     // the printed gradient
    double step_ = 1.0;        // of the last linear search
    double limit_ = 0.5;       // largest rotation of a Newton step
    int inner_ = 0;            // Hessian products of the last solve()
    std::array<Matrix, 2> soft_;  // the last Newton step in the AO basis (C kappa C'), if it needed many products; else empty
    int builds_ = 0;
};

// Exchanges the highest occupied with the lowest empty orbital of a pair of blocks if the empty one is lower and the energy
// falls. The pairs are tried in the order of the orbital-energy difference. `converged`: a UHF singlet with equal alpha and beta
// orbitals tries both spins first and then one of them, which lowers the energy of every UHF solution with such a pair (Bach et
// al. 1994) but gives up the equal orbitals.
bool OrbitalOptimiser::exchange(bool converged) {
    struct Pair {
        double difference;
        int spins;  // 0: alpha, 1: beta, 2: both (one set of orbitals, or equal alpha and beta orbitals)
        std::size_t i, a;
    };
    std::vector<Pair> pairs;
    auto look = [&](int spins, std::size_t i0, std::size_t i1, std::size_t a0, std::size_t a1, auto energy) {
        if (i1 <= i0 || a1 <= a0) return;
        std::size_t i = i0, a = a0;
        for (std::size_t k = i0; k < i1; ++k)
            if (energy(k) > energy(i)) i = k;
        for (std::size_t k = a0; k < a1; ++k)
            if (energy(k) < energy(a)) a = k;
        if (energy(a) < energy(i) - 1.0e-6) pairs.push_back({energy(a) - energy(i), spins, i, a});
    };
    auto alpha = [&](std::size_t k) { return a_.F(k, k); };
    auto beta = [&](std::size_t k) { return b_.F(k, k); };
    auto mean = [&](std::size_t k) { return 0.5 * (a_.F(k, k) + b_.F(k, k)); };
    if (closed_ || same_spins()) {
        look(2, 0, na_, na_, nmo_, alpha);
        if (uhf_ && converged) look(0, 0, na_, na_, nmo_, alpha);
    } else if (uhf_) {
        look(0, 0, na_, na_, nmo_, alpha);
        look(1, 0, nb_, nb_, nmo_, beta);
    } else {
        look(2, 0, nb_, nb_, na_, beta);    // closed and open: a beta electron moves
        look(2, 0, nb_, na_, nmo_, mean);   // closed and empty: both
        look(2, nb_, na_, na_, nmo_, alpha);  // open and empty: an alpha electron
    }
    std::stable_sort(pairs.begin(), pairs.end(), [](const Pair& x, const Pair& y) { return x.difference < y.difference; });
    for (const Pair& p : pairs) {
        State n;
        n.C = s_.C;
        for (int q = 0; q < 2; ++q) {
            if (n.C[static_cast<std::size_t>(q)].rows() == 0 || (p.spins != 2 && p.spins != q)) continue;
            Matrix& C = n.C[static_cast<std::size_t>(q)];
            for (std::size_t m = 0; m < C.rows(); ++m) std::swap(C(m, p.i), C(m, p.a));
        }
        evaluate(n);
        if (change(n) < -1.0e-8) {
            accept(std::move(n));
            return true;
        }
    }
    return false;
}

// A linear search along the gradient divided by the orbital-energy differences. The energy and the slope at the start and at
// one point give a cubic, whose minimum is the second point if it is far enough from the first.
bool OrbitalOptimiser::linear_search(double* change_of_energy) {
    Vec x(g_.size());
    const double least = largest_ > 1.0e-2 ? 0.2 : 0.05;
    for (std::size_t p = 0; p < x.size(); ++p) x[p] = -g_[p] / std::max(std::fabs(d_[p]), least);
    const double largest = max_element_abs(x);
    if (largest > 1.2)
        for (double& v : x) v *= 1.2 / largest;
    const double slope = dotv(g_, x);  // < 0
    struct Point {
        double t = 0.0, energy = 0.0, slope = 0.0;
        State state;
    };
    auto at = [&](double t) {
        Point q;
        q.t = t;
        q.state = rotated(x, t);
        q.energy = change(q.state);
        q.slope = dotv(gradient_at(q.state), x);
        return q;
    };
    Point first = at(step_), best;
    if (first.energy < 0.0) best = first;
    // the minimum of the cubic
    const double t = first.t, z = slope + first.slope - 3.0 * first.energy / t, r = z * z - slope * first.slope;
    double next = -1.0;
    if (r > 0.0) {
        const double w = std::sqrt(r), q = first.slope - slope + 2.0 * w;
        if (std::fabs(q) > 1.0e-14) next = t * (1.0 - (first.slope + w - z) / q);
    }
    if (!std::isfinite(next) || next <= 0.0) next = first.energy < 0.0 ? 2.5 * t : 0.25 * t;
    next = std::min(std::max(next, 0.1 * t), 2.5 * t);
    if (best.t == 0.0 || next > 1.5 * t || next < 0.6 * t) {
        Point second = at(next);
        if (second.energy < 0.0 && (best.t == 0.0 || second.energy < best.energy)) best = std::move(second);
    }
    double shorter = std::min(t, next);
    for (int k = 0; k < 12 && best.t == 0.0; ++k) {
        shorter *= 0.25;
        Point q = at(shorter);
        if (q.energy < 0.0) best = std::move(q);
    }
    if (best.t == 0.0) return false;
    step_ = std::min(std::max(best.t, 0.1), 4.0);
    *change_of_energy = best.energy;
    accept(std::move(best.state));
    return true;
}

// The rotation x of the present orbitals in the AO basis, for the next step.
void OrbitalOptimiser::remember(const Vec& x) {
    auto ao = [&](const Matrix& C, const Matrix& k) { return mul(C, false, mul(k, false, C, true, threads_), false, threads_); };
    soft_ = {};
    if (kind_.shared) {
        soft_[0] = ao(s_.C[0], shared_kappa(kind_, x, nmo_));
        return;
    }
    soft_[0] = ao(s_.C[0], kappa(x, 1.0, 0, a_));
    if (uhf_) soft_[1] = ao(s_.C[1], kappa(x, 1.0, a_.no * a_.nv, b_));
}

// The remembered rotation in the parameters of the present orbitals; empty if there is none.
Vec OrbitalOptimiser::recall() const {
    if (soft_[0].rows() == 0) return Vec();
    auto mo = [&](const Matrix& C, const Matrix& k) {
        const Matrix SC = mul(*p_.S, false, C, false, threads_);
        return mul(SC, true, mul(k, false, SC, false, threads_), false, threads_);
    };
    Vec x(g_.size(), 0.0);
    const Matrix a = mo(s_.C[0], soft_[0]);
    if (kind_.shared) {
        for (std::size_t p = 0; p < x.size(); ++p) x[p] = a(kind_.pairs[p].first, kind_.pairs[p].second);
        return x;
    }
    auto fill = [&](const Matrix& k, std::size_t first, const OrbitalSpace& s) {
        for (std::size_t v = 0; v < s.nv; ++v)
            for (std::size_t i = 0; i < s.no; ++i) x[first + v * s.no + i] = k(s.no + v, i);
    };
    fill(a, 0, a_);
    if (uhf_) fill(mo(s_.C[1], soft_[1]), a_.no * a_.nv, b_);
    return x;
}

// Where an eigenvalue of the Hessian is close to zero, step after step goes mainly along the same soft direction, which the
// conjugate gradients find only after many products. So the last step is remembered if it needed many: the next one starts with
// the minimum along it and keeps the other directions conjugate to it.
OrbitalOptimiser::Newton OrbitalOptimiser::solve() {
    const std::size_t n = g_.size();
    const double least = largest_ > 1.0e-2 ? 0.2 : 0.05;
    Vec M(n), x(n, 0.0), Hx(n, 0.0), r(n), z(n), p(n);
    for (std::size_t i = 0; i < n; ++i) {
        M[i] = std::max(std::fabs(d_[i]), least);
        r[i] = -g_[i];
        z[i] = r[i] / M[i];
    }
    double rz = dotv(r, z);
    const double r0 = std::sqrt(rz), stop = std::min(0.1, std::sqrt(r0)) * r0;
    bool at_limit = false;
    inner_ = 0;
    Vec w = recall(), Hw;
    double ww = 0.0;  // w.H w
    if (!w.empty()) {
        Hw = hessian_times(w);
        ++inner_;
        ww = dotv(w, Hw);
        const double t = ww > 1.0e-12 * dotv(w, w) ? dotv(r, w) / ww : std::numeric_limits<double>::infinity();
        if (std::fabs(t) * max_element_abs(w) < limit_) {
            for (std::size_t i = 0; i < n; ++i) {
                x[i] = t * w[i];
                Hx[i] = t * Hw[i];
                r[i] -= t * Hw[i];
                z[i] = r[i] / M[i];
            }
            rz = dotv(r, z);
        } else {
            w.clear();
        }
    }
    // z without its part along w: conjugate to w
    auto conjugate = [&]() {
        if (w.empty()) return;
        const double c = dotv(z, Hw) / ww;
        for (std::size_t i = 0; i < n; ++i) z[i] -= c * w[i];
    };
    conjugate();
    p = z;
    // the largest t with |x + t p| <= limit in every element
    auto to_limit = [&]() {
        double t = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < n; ++i) {
            if (p[i] > 0.0) t = std::min(t, (limit_ - x[i]) / p[i]);
            else if (p[i] < 0.0) t = std::min(t, (-limit_ - x[i]) / p[i]);
        }
        return std::isfinite(t) ? std::max(t, 0.0) : 0.0;
    };
    for (int k = 0; k < 25 && rz > 0.0; ++k) {
        const Vec Hp = hessian_times(p);
        ++inner_;
        const double curvature = dotv(p, Hp);
        double alpha = curvature > 1.0e-12 * dotv(p, p) ? rz / curvature : std::numeric_limits<double>::infinity();
        const double limit = to_limit();
        if (alpha >= limit) {
            alpha = limit;
            at_limit = true;
        }
        for (std::size_t i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            Hx[i] += alpha * Hp[i];
            r[i] -= alpha * Hp[i];
        }
        if (at_limit) break;
        for (std::size_t i = 0; i < n; ++i) z[i] = r[i] / M[i];
        const double next = dotv(r, z);
        // small enough for the next step, or for the end of the iterations
        if (std::sqrt(next) <= stop || max_element_abs(r) <= 0.1 * p_.gradient_tol) break;
        conjugate();
        for (std::size_t i = 0; i < n; ++i) p[i] = z[i] + next / rz * p[i];
        rz = next;
    }
    Newton s;
    s.at_limit = at_limit;
    s.slope = dotv(g_, x);
    s.predicted = s.slope + 0.5 * dotv(x, Hx);
    s.x = std::move(x);
    return s;
}

// A step along a flat, curved valley of the energy. Example: a linear molecule with a hole in a pair of pi orbitals, slightly bent;
// the hole turns about the axis almost without a change of the energy, and the other orbitals must follow it. A straight step of
// useful length raises the energy, because they do not follow. So they are relaxed by up to three Newton steps from its end `first`,
// and the whole counts as one step if the energy is lower than at the start. Otherwise nothing is changed.
bool OrbitalOptimiser::relaxed_step(const Newton& step, State first, double* change_of_energy) {
    const State s = s_;
    const OrbitalSpace a = a_, b = b_;
    const OrbitalRotations kind = kind_;
    const Vec g = g_, d = d_;
    const double largest = largest_, limit = limit_;
    accept(std::move(first));
    for (int k = 0; k < 3; ++k) {
        const double before = largest_;
        const Newton relax = solve();
        State q = rotated(relax.x, 1.0);
        const double e = change(q, s);
        accept(std::move(q));
        if (e < 0.0 && e <= 0.1 * step.predicted) {
            limit_ = step.at_limit ? std::min(2.0 * std::max(limit, max_element_abs(step.x)), 1.5) : limit;
            *change_of_energy = e;
            return true;
        }
        if (largest_ > 0.5 * before) break;
    }
    s_ = s;
    a_ = a;
    b_ = b;
    kind_ = kind;
    g_ = g;
    d_ = d;
    largest_ = largest;
    limit_ = limit;
    return false;
}

// A Newton-Raphson step, shortened until the energy does not rise.
bool OrbitalOptimiser::newton_step(double* change_of_energy) {
    const Newton step = solve();
    if (inner_ >= 10 || soft_[0].rows()) remember(step.x);
    const Vec& x = step.x;
    const bool at_limit = step.at_limit;
    const double slope = step.slope, predicted = step.predicted, noise = rounding();
    double t = 1.0;
    for (int k = 0; k < 12; ++k) {
        State q = rotated(x, t);
        const double e = change(q);
        if (e <= noise) {
            const double largest = max_element_abs(x);
            if (t < 1.0) limit_ = std::max(t * largest, 1.0e-3);
            else if (predicted < -100.0 * noise && e > 0.25 * predicted) limit_ = std::max(0.5 * largest, 1.0e-3);
            else if (at_limit && e <= 0.75 * predicted) limit_ = std::min(2.0 * limit_, 1.5);
            *change_of_energy = e;
            accept(std::move(q));
            return true;
        }
        if (k == 0 && largest_ < kQCValley && relaxed_step(step, std::move(q), change_of_energy)) return true;
        const double curved = e - slope * t;
        const double shorter = curved > 0.0 ? -slope * t * t / (2.0 * curved) : 0.25 * t;
        t = std::min(std::max(shorter, 0.1 * t), 0.5 * t);
    }
    return false;
}

QCResult OrbitalOptimiser::run(const Matrix& a, const Matrix& b, const RHFProgress& progress) {
    QCResult r;
    int listed = 0;
    auto record = [&](const char* step, double change_of_energy) {
        RHFIteration it;
        it.iteration = p_.first_iteration + static_cast<int>(r.history.size());
        it.energy = s_.energy + p_.nuclear_repulsion;
        it.delta_e = change_of_energy;
        it.gradient = largest_;
        it.step = step;
        it.fock_builds = builds_ - listed;
        listed = builds_;
        if (r.history.empty()) it.note = p_.note;
        r.history.push_back(it);
        report_progress(JobStage::SCF, it.iteration, it.energy, it.gradient);
        if (progress) progress(it);
    };
    start(a, b);
    if (p_.list_start) record("QC, start", 0.0);
    double last = 0.0;
    bool have_change = false, only_exchanges = true;
    int exchanges = 0;
    const int most_exchanges = 12;
    for (;;) {
        check_cancelled();
        if (largest_ < p_.gradient_tol && (!have_change || std::fabs(last) < p_.energy_tol)) {
            const double before = s_.energy;
            if (exchanges < most_exchanges && r.steps < p_.max_steps && exchange(true)) {
                ++exchanges;
                ++r.steps;
                record("QC, exchange of orbitals", s_.energy - before);
                have_change = false;
                continue;
            }
            r.converged = true;
            if (r.history.empty()) record("QC, start", 0.0);
            break;
        }
        if (r.steps >= p_.max_steps) {
            r.failure = "not converged after " + std::to_string(p_.max_steps) + " steps";
            break;
        }
        if (p_.exchange_at_start && only_exchanges && exchanges < most_exchanges) {
            const double before = s_.energy;
            if (exchange(false)) {
                ++exchanges;
                ++r.steps;
                record("QC, exchange of orbitals", s_.energy - before);
                continue;
            }
        }
        only_exchanges = false;
        const bool far = largest_ > kQCFar;
        if (!(far ? linear_search(&last) : newton_step(&last))) {
            // no shorter step lowers the energy: converged if the gradient says so, else given up
            if (largest_ < p_.gradient_tol) {
                r.converged = true;
                if (r.history.empty()) record("QC, start", 0.0);
            } else {
                r.failure = "no step lowers the energy";
            }
            break;
        }
        have_change = true;
        ++r.steps;
        record(far ? "QC, linear search" : "QC, Newton", last);
    }
    r.fock_builds = builds_;
    r.electronic_energy = s_.energy;
    r.C = s_.C[0];
    r.Cb = s_.C[1];
    auto energies = [&](const OrbitalSpace& s) {
        std::vector<double> e(nmo_);
        for (std::size_t k = 0; k < nmo_; ++k) e[k] = closed_ || uhf_ ? s.F(k, k) : 0.5 * (a_.F(k, k) + b_.F(k, k));
        return e;
    };
    r.orbital_energies = energies(a_);
    if (uhf_) r.orbital_energies_b = energies(b_);
    auto ordered = [&](const std::vector<double>& e, std::size_t first, std::size_t second) {
        for (std::size_t limit : {first, second})
            for (std::size_t i = 0; i < limit; ++i)
                for (std::size_t k = limit; k < nmo_; ++k)
                    if (e[k] < e[i] - 1.0e-6) return false;
        return true;
    };
    r.aufbau = uhf_ ? ordered(r.orbital_energies, na_, na_) && ordered(r.orbital_energies_b, nb_, nb_)
                    : ordered(r.orbital_energies, nb_, na_);
    r.Pa = s_.P[0];
    r.Pb = closed_ ? s_.P[0] : s_.P[1];
    r.Fa = s_.F[0];
    r.Fb = closed_ ? s_.F[0] : s_.F[1];
    return r;
}

}  // namespace

QCResult minimise_orbitals(const QCProblem& problem, const Matrix& a, const Matrix& b, const RHFProgress& progress) {
    return OrbitalOptimiser(problem).run(a, b, progress);
}

QCDerivatives qc_derivatives(const QCProblem& problem, const Matrix& a, const Matrix& b, const std::vector<double>& x,
                             const std::vector<double>& t) {
    OrbitalOptimiser o(problem);
    o.start(a, b);
    QCDerivatives d;
    d.energy = o.state().energy;
    d.gradient = o.gradient();
    if (x.size() != d.gradient.size()) return d;
    d.hessian_times_x = o.hessian_times(x);
    for (double s : t) d.energies_along_x.push_back(o.rotated(x, s).energy);
    return d;
}

}  // namespace psilab
