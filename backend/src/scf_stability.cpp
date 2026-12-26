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
#include "psilab/orbital_hessian.h"

namespace psilab {

namespace {

using Clock = std::chrono::steady_clock;

using Vec = std::vector<double>;
using Block = TrialVectors;

double dotv(const Vec& a, const Vec& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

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
        s += (s.empty() ? "" : "; ") + e.kind + strprintf(": %.6f E_h", e.eigenvalue);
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
    OrbitalSpace a, b;
    std::vector<OrbitalRotations> kinds;
    if (scf.reference == "RHF") {
        // the Fock matrix of the converged density: F = H + G(P)
        Matrix F = fock.build(scf.P);
        for (std::size_t i = 0; i < F.rows(); ++i)
            for (std::size_t j = 0; j < F.cols(); ++j) F(i, j) += scf.H(i, j);
        a = orbital_space(scf.C, static_cast<std::size_t>(scf.n_occupied), F, threads);
        b = a;
        kinds.push_back(rhf_rotations(a, 1));
        kinds.push_back(rhf_rotations(a, -1));
    } else if (scf.reference == "UHF") {
        a = orbital_space(scf.C, static_cast<std::size_t>(scf.n_alpha), scf.Fa, threads);
        b = orbital_space(scf.Cb, static_cast<std::size_t>(scf.n_beta), scf.Fb, threads);
        kinds.push_back(uhf_rotations(a, b));
    } else if (scf.reference == "ROHF") {
        const std::size_t na = static_cast<std::size_t>(scf.n_alpha), nb = static_cast<std::size_t>(scf.n_beta);
        a = orbital_space(scf.C, na, scf.Fa, threads);
        b = orbital_space(scf.C, nb, scf.Fb, threads);
        kinds.push_back(rohf_rotations(a, b));
        OrbitalRotations u = uhf_rotations(a, b);
        u.name = "ROHF -> UHF";
        u.internal = false;
        kinds.push_back(std::move(u));
    } else {
        throw std::runtime_error("stability analysis: unknown reference " + scf.reference);
    }
    OrbitalHessian H(fock, a, b, threads);
    // the kinds advance together: one integral pass per iteration for all of them
    std::vector<Davidson> dav;
    for (const OrbitalRotations& k : kinds) dav.emplace_back(H.diagonal(k), 1.0e-5, 100);
    for (;;) {
        std::vector<const OrbitalRotations*> active;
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
        const OrbitalRotations& k = kinds[kk];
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
                for (const OrbitalRotations::Entry& e : k.params[p]) {
                    const OrbitalSpace& S = e.spin == 0 ? a : b;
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
            s.switch_iteration_other = tried[1 - keep].switch_iteration;
            s.converged_other = tried[1 - keep].converged;
        }
        s.converged = next.converged;
        s.energy_after = next.total_energy;
        s.switch_iteration = next.switch_iteration;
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
        std::string w = strprintf("SCF stability: the %s solution (E = %.10f E_h) is unstable (", st.initial_reference.c_str(),
                               st.initial_energy) +
                         eigen_list(first, true) + "; lowest eigenvalues of the orbital Hessian). ";
        if (!st.lower_found) {
            w += "Following the instability did not give a lower converged solution.";
        } else if (st.followed) {
            w += strprintf("It was followed (scf_stability = follow): the calculation continues with the %s solution, "
                        "E = %.10f E_h, %.3f mE_h lower.",
                        st.lowest_reference.c_str(), st.lowest_energy, lowering_meh);
            if (st.lowest_reference != st.initial_reference)
                w += " The reference changed from " + st.initial_reference + " to " + st.lowest_reference + ".";
        } else {
            w += strprintf("A lower solution exists: %s, E = %.10f E_h, %.3f mE_h below the reported energy. The reported "
                        "results refer to the higher solution; scf_stability = follow continues from the lower one.",
                        st.lowest_reference.c_str(), st.lowest_energy, lowering_meh);
        }
        // e.g. RHF -> RHF, then RHF -> UHF: the lowest solution of the original kind as well
        if (st.lower_found && st.lowest_reference != st.initial_reference) {
            double best = st.initial_energy;
            for (const auto& x : st.steps)
                if (x.lowered && x.reference_after == st.initial_reference) best = std::min(best, x.energy_after);
            if (best < st.initial_energy)
                w += strprintf(" The lowest %s solution found has E = %.10f E_h (%.3f mE_h below).", st.initial_reference.c_str(),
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
            t += indent + strprintf("%-13s %14.6f   %s%s\n", e.kind.c_str(), std::isfinite(e.eigenvalue) ? e.eigenvalue : 0.0,
                                 state.c_str(), e.converged ? "" : " (Davidson not converged)");
        }
    };
    table(first, "      ");
    for (std::size_t k = 0; k < st.steps.size(); ++k) {
        const StabilityStep& s = st.steps[k];
        t += strprintf("      step %zu: along the %s eigenvector (%s sign), %s %.10f E_h -> %s %.10f E_h%s\n", k + 1,
                    s.kind.c_str(), s.sign > 0 ? "+" : "-", s.reference_before.c_str(), s.energy_before, s.reference_after.c_str(),
                    s.energy_after, !s.converged ? " (SCF not converged)" : s.lowered ? "" : " (not lower; stopped)");
        if (s.other_ran)
            t += strprintf("        the other sign: %s %.10f E_h%s\n", s.reference_after.c_str(), s.energy_other,
                        s.converged_other ? "" : " (SCF not converged)");
        for (const auto& [sign, after] : {std::make_pair(s.sign, s.switch_iteration), std::make_pair(-s.sign, s.switch_iteration_other)})
            if (after)
                t += strprintf("        %s sign: switch to the quadratically convergent SCF (QC) after %d iterations\n", sign > 0 ? "+" : "-", after);
        if (s.lowered && k + 1 < st.analyses.size()) table(st.analyses[k + 1], "        ");
    }
    if (st.stable) {
        t += "      The SCF solution is stable: no lower solution of these kinds.\n";
    } else if (st.lower_found) {
        t += strprintf("      Lowest solution found: %s, E = %.10f E_h, %.6f mE_h below the SCF solution (%s)%s\n",
                    st.lowest_reference.c_str(), st.lowest_energy, lowering_meh,
                    st.followed ? "followed: the results below refer to it" : "not followed: the results refer to the SCF solution",
                    st.final_stable ? "" : "; still unstable");
    }
    t += strprintf("      Time %.2f s (%d Hessian-vector products, %d SCF iterations)\n", st.seconds, st.hessian_products,
                st.scf_iterations);
    return st;
}

}  // namespace psilab
