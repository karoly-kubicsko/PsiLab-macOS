// ΨLab 29.0: the iterative solver of Full-CI, for determinants (ci.cpp) and for configuration state functions (csf_ci.cpp):
// Davidson's method for the lowest state over all symmetry blocks of the CI vectors, and the search for low states that the
// first iterations may have missed. Moved from ci.cpp without changes for the determinants.
//
// Template parameters:
//   Hamiltonian   size(), diagonal(), apply(c, s, symmetric), same_spin_strings() (vectors C = C^T of n rows), symmetrize(v),
//                 alpha_strings(), beta_strings() (rows and columns of the vectors; CSFs: 1 and the number of CSFs)
//   Blocks        count(), coupling(), each(), each_parallel(), dots(), add(), divide(), combine(), part(): block-wise
//                 operations on the vectors; Blocks(rows, columns, threads) is one block
//   Projector     apply(v), contaminants (empty: nothing to project)
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <vector>

#include "psilab/ci.h"
#include "psilab/helpers.h"
#include "psilab/job.h"
#include "psilab/linalg.h"

namespace psilab::ci {

inline double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

inline void axpy(double alpha, const std::vector<double>& x, std::vector<double>& y) {
    for (std::size_t i = 0; i < x.size(); ++i) y[i] += alpha * x[i];
}

// Davidson subspace size: as many vector pairs (b, sigma) as fit into the memory left after
// the fixed arrays, between 3 and 10.
inline int davidson_subspace(double length, double fixed_bytes, double memory_limit_bytes) {
    const double pair = 2.0 * 8.0 * length;
    const double fit = std::floor((memory_limit_bytes - fixed_bytes) / pair);
    return static_cast<int>(std::clamp(fit, 3.0, 10.0));
}
// The same for a search of several states together (GroupDavidson): short vectors may take up to 64 MB.
inline std::size_t group_subspace(double length, double fixed_bytes, double memory_limit_bytes) {
    const double pair = 2.0 * 8.0 * length;
    const double fit = std::floor((memory_limit_bytes - fixed_bytes) / pair), usual = davidson_subspace(length, fixed_bytes, memory_limit_bytes);
    return static_cast<std::size_t>(std::clamp(std::max(usual, std::min(fit, std::floor(64.0 * 1048576.0 / pair))), 3.0, 250.0));
}

// ---- the symmetry of the integrals (ci.cpp)

// Labels of the orbitals: bit k is x_p of the k-th independent change of signs that leaves all integrals above `tol` unchanged.
// `irreps`: representations of the orbitals, if known; integrals that connect different ones count as zero.
std::vector<std::uint64_t> orbital_parities(const MOIntegrals& mo, double tol, const std::vector<int>& irreps = {});
// The largest integral that connects orbitals of different labels.
double largest_violation(const MOIntegrals& mo, const std::vector<std::uint64_t>& label, const std::vector<int>& irreps = {});
// An estimate of |V x|, V: the integrals that connect different labels, x: a CI vector with these occupation numbers.
double neglected_norm(const MOIntegrals& mo, const std::vector<std::uint64_t>& label, const std::vector<double>& occupation);

// ---- 29.0: the search for the lowest state over all symmetry blocks

inline constexpr double kInfinity = std::numeric_limits<double>::infinity();

// The lowest states of a block in the space of its determinants with the lowest diagonal elements (for n_alpha = n_beta
// the symmetric combinations C = C^T), with a penalty for other spins. They give start vectors and upper bounds of the
// energy, and they show low states that a search may have missed (missed_states). The number of determinants is about
// 100: between kModelMin and kModel the cut is made at the largest gap of the diagonal elements, so that
// determinants equivalent by symmetry stay together and degenerate states stay degenerate.
inline constexpr std::size_t kModelMin = 75;
inline constexpr std::size_t kModel = 125;
inline constexpr std::size_t kLow = 20;       // the number of states whose parts in the Ritz vectors are recorded
inline constexpr double kNear = 0.1;          // E_h: the order of two states in the model space can be wrong by about this much
inline constexpr double kClose = 0.01;        // E_h, kAmplitude: see missed_states
inline constexpr double kAmplitude = 0.01;
inline constexpr double kDegenerate = 1.0e-9;  // E_h: two energies closer than this belong to one degenerate level
inline constexpr int kSlow = 30;               // iterations of a search, after which the restarts keep more vectors
// The search for the states of a group (GroupDavidson), see lowest_state()
// Effectively unpaired electrons beyond 2S, from which on the local spins of the state found may not be those of the ground state. In
// such a state at least one bond is a triplet: with a second one in a singlet (4 unpaired electrons), or with one unpaired
// electron more in an open shell (2 beyond 2S).
inline constexpr double kUnpairedSinglet = 3.0, kUnpairedOpen = 1.8;
inline constexpr double kNearLevel = 1.0e-5;   // E_h: a second state this close is separated from the lowest one
inline constexpr double kAboveKnown = 1.0e-6;  // E_h: a state this far above the energy of a determinant is not the lowest one
inline constexpr double kGroup = 1.0e-4;       // E_h: the group is complete if one of its states is certainly this much higher
inline constexpr double kGroupResidual = 1.0e-7;  // of the lowest state of a group; the others: ten times as much
inline constexpr std::size_t kGroupStates = 4, kGroupLimit = 64;  // number of states at the start, and at most
inline constexpr double kHidden = 30.0;        // see GroupDavidson
struct ModelSpace {
    std::vector<std::size_t> determinants;  // I_alpha * n + I_beta, ascending diagonal elements
    std::vector<double> energies;           // ascending
    Matrix vectors;                         // columns
    bool complete = false;                  // the model space is the whole block

    // v += weight |state i>
    void add_state(std::size_t i, double weight, bool symmetric, std::size_t Nb, std::vector<double>& v) const {
        for (std::size_t j = 0; j < determinants.size(); ++j) {
            const std::size_t d = determinants[j], transposed = (d % Nb) * Nb + d / Nb;
            if (symmetric && transposed != d) {
                v[d] += std::sqrt(0.5) * weight * vectors(j, i);
                v[transposed] += std::sqrt(0.5) * weight * vectors(j, i);
            } else {
                v[d] += weight * vectors(j, i);
            }
        }
    }
    // <state i|v> for the `count` lowest states (v = v^T if `symmetric`)
    std::vector<double> overlaps(std::size_t count, bool symmetric, std::size_t Nb, const std::vector<double>& v) const {
        std::vector<double> o(std::min(count, energies.size()), 0.0);
        for (std::size_t j = 0; j < determinants.size(); ++j) {
            const std::size_t d = determinants[j];
            const double c = (symmetric && d / Nb != d % Nb ? std::sqrt(2.0) : 1.0) * v[d];
            for (std::size_t i = 0; i < o.size(); ++i) o[i] += vectors(j, i) * c;
        }
        return o;
    }
};

// Loewdin's projector in every block; a part of which less than 1e-8 remains has no component of the requested spin
template <class Blocks, class Projector>
void project_spin(const Projector& projector, const Blocks& blocks, std::vector<double>& v) {
    if (projector.contaminants.empty()) return;
    const std::vector<double> before = blocks.dots(v, v);
    projector.apply(v);
    std::vector<double> keep = blocks.dots(v, v);
    for (std::size_t k = 0; k < keep.size(); ++k) keep[k] = keep[k] > 1.0e-16 * before[k] ? 1.0 : 0.0;
    blocks.divide(v, keep);
}

// Davidson's method for the lowest state of the requested spin over all symmetry blocks. H does not leave a block, so an
// iteration that starts from one determinant finds the lowest state of the block of this determinant only (until
// 28.0: an excited state if the ground state has another symmetry, e.g. CO+ in UHF orbitals or BN in RHF orbitals).
// Here every trial vector is the sum of one vector for each block. Because H does not mix them, one product H b
// serves all blocks: the Rayleigh-Ritz step, the residual, the correction and the orthogonalisation are done block
// by block, and an iteration costs one product and one pair of vectors, as with one block.
template <class Hamiltonian, class Blocks, class Projector>
class BlockDavidson {
public:
    BlockDavidson(const Projector& projector, const FCIOptions& options, double nuclear_repulsion,
                  const FCIProgress& progress, FCIResultGeneral& result)
        : projector_(projector), opt_(options), e_nuc_(nuclear_repulsion), progress_(progress), r_(result) {}

    struct Search {
        std::vector<double> start;                    // the first trial vector: one vector, or zero, in every block
        std::vector<std::vector<double>> more;        // further trial vectors, used if H couples them to the first
        std::vector<double> bound;                    // an upper bound of the lowest energy of every block, if known
        std::size_t home = 0;                         // the block preferred if its state is degenerate with the lowest
        double tol = 0.0;                             // of the residual norm
        std::size_t subspace = 10;                    // at most this number of trial vectors
        double energy = kInfinity;                    // of `start`, if it is a converged state
        const std::vector<double>* found = nullptr;   // the states of an earlier search (of all blocks): this one takes
        double found_energy = kInfinity;              // place in their complement, for a state below found_energy only
        const std::vector<ModelSpace>* models = nullptr;  // the parts of their states in the Ritz vectors are recorded
        // CSF code (csf_ci.cpp): the energy of the lowest state of the other representations, and of its counterpart in a
        // model space. The search ends as soon as no state below or at this energy is possible (excluded()).
        double ceiling = kInfinity, ceiling_model = kInfinity;
        // Asked once, after kSlow iterations, with the lowest states of all blocks and the number of the lowest block: whether to
        // end this search, because another one follows that converges better
        std::function<bool(const std::vector<double>&, std::size_t)> give_up;
    };

    // Iterates until the lowest state has converged and no other block can contain a lower one. Returns whether this
    // was reached within FCIOptions::max_iter; lower(): whether the state lies below found_energy.
    bool run(const Hamiltonian& H, const Blocks& blocks, Search s) {
        const std::size_t nk = blocks.count(), Nd = H.size(), before = r_.history.size();
        const int first = r_.iterations + 1, limit = r_.iterations + opt_.max_iter;
        const std::vector<double>& hd = H.diagonal();
        const bool symmetric = H.same_spin_strings();
        const FCIIteration known = before > 0 ? r_.history.back() : FCIIteration();
        std::vector<std::vector<double>> bv, sv;       // trial vectors b and H b
        std::vector<std::vector<char>> used(nk);       // used[k][i]: b_i has a part in the block k
        std::vector<Matrix> G(nk, Matrix(s.subspace + 2, s.subspace + 2));  // <b_i| H |b_j>
        std::vector<std::vector<double>> y(nk), y_prev(nk);  // the Ritz vectors in the b_i, now and one iteration ago
        std::vector<std::vector<std::vector<double>>> higher(2, y);  // the next two Ritz vectors
        std::vector<char> finished(nk, 0), converged(nk, 0);
        std::vector<double> last(nk, s.energy), next(nk, kInfinity), fall(nk, kInfinity);  // next: second state
        std::vector<std::vector<double>> energies, residuals;  // of all blocks in every iteration
        std::vector<int> subspaces;                            // number of trial vectors in every iteration
        s.bound.resize(nk, kInfinity);
        theta_.assign(nk, kInfinity);
        residual_.assign(nk, kInfinity);
        lower_ = s.found == nullptr;
        excluded_ = false;
        present_.clear();
        for (std::size_t k = 0; s.models && k < nk; ++k) {
            const std::size_t n = std::min(kLow, (*s.models)[k].energies.size());
            present_.emplace_back(n, n);
        }
        x_.assign(Nd, 0.0);
        std::vector<double> sx(Nd, 0.0), res(Nd, 0.0), c(nk);

        auto push = [&](std::vector<double>&& v, const std::vector<double>& norm) {
            bv.push_back(std::move(v));
            sv.emplace_back();
            H.apply(bv.back(), sv.back(), symmetric);
            const std::size_t j = bv.size() - 1;
            for (std::size_t k = 0; k < nk; ++k) used[k].push_back(norm[k] > 0.0);
            for (std::size_t i = 0; i <= j; ++i) {
                const std::vector<double> g = blocks.dots(bv[i], sv[j]);
                for (std::size_t k = 0; k < nk; ++k) G[k](i, j) = G[k](j, i) = g[k];
            }
        };
        // v -= u <u|v> in every block (c: minus the overlaps)
        auto remove = [&](const std::vector<double>& u, std::vector<double>& v) {
            c = blocks.dots(u, v);
            for (double& a : c) a = -a;
            blocks.add(c, u, v);
        };
        // unit length in every block (zero where the norm is not above `least`); returns the norms (0: set to zero)
        auto normalise = [&](std::vector<double>& v, double least) {
            std::vector<double> n = blocks.dots(v, v);
            for (double& a : n) a = a > least * least ? std::sqrt(a) : 0.0;
            blocks.divide(v, n);
            return n;
        };
        // the iterations of this search in the table are those of the state that is reported
        auto finish = [&](bool ok) {
            for (std::size_t i = 0; i < energies.size(); ++i) {
                FCIIteration& line = r_.history[before + i];
                line.energy = lower_ ? energies[i][best_] + e_nuc_ : known.energy;
                line.residual = lower_ ? residuals[i][best_] : known.residual;
                line.subspace = lower_ ? subspaces[i] : known.subspace;
            }
            return ok;
        };

        project(blocks, s.start);
        std::vector<double> n0 = normalise(s.start, 0.0);
        if (s.found) {
            for (int pass = 0; pass < 2; ++pass) remove(*s.found, s.start);
            n0 = normalise(s.start, 1.0e-3);
        }
        push(std::move(s.start), n0);
        for (std::vector<double>& v : s.more) {
            if (bv.size() == s.subspace || std::fabs(dot(v, sv[0])) < 1.0e-10) continue;
            for (int pass = 0; pass < 2; ++pass)
                for (const auto& b : bv) remove(b, v);
            const std::vector<double> n = normalise(v, 1.0e-3);
            push(std::move(v), n);
        }

        for (;;) {
            const int it = ++r_.iterations;
            const std::size_t m = bv.size();
            // Rayleigh-Ritz in every block
            for (std::size_t k = 0; k < nk; ++k) {
                y[k].resize(m, 0.0);
                for (auto& h : higher) h[k].assign(m, 0.0);
                if (finished[k]) continue;
                std::vector<std::size_t> idx;
                for (std::size_t i = 0; i < m; ++i)
                    if (used[k][i]) idx.push_back(i);
                if (idx.empty()) {  // no state of this spin
                    finished[k] = 1;
                    continue;
                }
                Matrix Gm(idx.size(), idx.size());
                for (std::size_t i = 0; i < idx.size(); ++i)
                    for (std::size_t j = 0; j < idx.size(); ++j)
                        Gm(i, j) = 0.5 * (G[k](idx[i], idx[j]) + G[k](idx[j], idx[i]));
                const EigenResult eg = symmetric_eigen(Gm);
                if (!energies.empty()) last[k] = theta_[k];
                theta_[k] = eg.values[0];
                if (idx.size() > 1) next[k] = std::min(next[k], eg.values[1]);
                std::fill(y[k].begin(), y[k].end(), 0.0);
                for (std::size_t i = 0; i < idx.size(); ++i) {
                    y[k][idx[i]] = eg.vectors(i, 0);
                    for (std::size_t a = 1; a <= higher.size() && a < idx.size(); ++a)
                        higher[a - 1][k][idx[i]] = eg.vectors(i, a);
                }
            }
            // the Ritz vectors and their residuals
            std::fill(x_.begin(), x_.end(), 0.0);
            std::fill(sx.begin(), sx.end(), 0.0);
            for (std::size_t i = 0; i < m; ++i) {
                for (std::size_t k = 0; k < nk; ++k) c[k] = y[k][i];
                blocks.add(c, bv[i], x_);
                blocks.add(c, sv[i], sx);
            }
            for (std::size_t k = 0; k < present_.size(); ++k) {
                const std::vector<double> o = (*s.models)[k].overlaps(kLow, symmetric, H.beta_strings(), x_);
                for (std::size_t i = 0; i < o.size(); ++i)
                    for (std::size_t j = 0; j < o.size(); ++j) present_[k](i, j) += o[i] * o[j];
            }
            blocks.each_parallel([&](std::size_t i, std::size_t k) {
                res[i] = std::isfinite(theta_[k]) ? sx[i] - theta_[k] * x_[i] : 0.0;
            });
            if (s.found) remove(*s.found, res);
            const std::vector<double> rr = blocks.dots(res, res);
            for (std::size_t k = 0; k < nk; ++k) {
                if (std::isfinite(theta_[k])) residual_[k] = std::sqrt(rr[k]);
                if (!finished[k] && ((residual_[k] < s.tol && std::fabs(theta_[k] - last[k]) < opt_.energy_tol) ||
                                     residual_[k] < 1.0e-3 * s.tol))  // the latter: exact within the subspace
                    converged[k] = finished[k] = 1;
            }
            // the lowest block (of a degenerate level `home` or else the first one, so that rounding does not decide which
            // component is reported), and whether another block can still come below it
            double lowest = *std::min_element(theta_.begin(), theta_.end());
            best_ = s.home;
            if (theta_[s.home] > lowest + kDegenerate)
                for (best_ = 0; theta_[best_] > lowest + kDegenerate;) ++best_;
            lower_ = !s.found || lowest < s.found_energy - kDegenerate;
            if (!lower_) lowest = s.found_energy;
            bool decided = true;
            for (std::size_t k = 0; k < nk; ++k) {
                // How far can the energy of the block still fall? By about r^2 / gap (r: residual norm, gap: to the
                // second state), hardly by more than a few r. This holds only if the lowest state of the block has
                // appeared in the trial vectors. It has at a small residual, or if the block lies high in the model space.
                // In a second search, a state close to the one found has to converge: it can still hide a lower one.
                const double r = residual_[k];
                const bool close = s.found && theta_[k] < lowest + kClose;
                fall[k] = finished[k] ? 0.0 : kInfinity;
                if (!finished[k] && !close && (r < 1.0e-3 || s.bound[k] > s.bound[best_] + kNear)) {
                    fall[k] = 5.0 * r;
                    if (r < 1.0e-3 && std::isfinite(next[k]) && next[k] > theta_[k])
                        fall[k] = std::min(fall[k], 10.0 * r * r / (next[k] - theta_[k]));
                }
                const bool open = !finished[k] && !(lower_ && k == best_);
                if (open && std::min(theta_[k], s.bound[k]) - fall[k] < lowest - kDegenerate) decided = false;
            }
            if (s.ceiling < kInfinity) {
                excluded_ = true;
                for (std::size_t k = 0; k < nk; ++k) {
                    const double r = residual_[k];
                    double drop = finished[k] ? 0.0 : kInfinity;  // as `fall`, compared with the state of the ceiling
                    if (!finished[k] && (r < 1.0e-3 || s.bound[k] > s.ceiling_model + kNear)) {
                        drop = 5.0 * r;
                        if (r < 1.0e-3 && std::isfinite(next[k]) && next[k] > theta_[k])
                            drop = std::min(drop, 10.0 * r * r / (next[k] - theta_[k]));
                    }
                    if (!(std::min(theta_[k], s.bound[k]) - drop > s.ceiling + kDegenerate)) excluded_ = false;
                }
            }
            const bool done = excluded_ || (decided && (!lower_ || converged[best_]));

            energies.push_back(theta_);
            residuals.push_back(residual_);
            subspaces.push_back(static_cast<int>(m));
            // while the calculation runs: the block `home` (or the state found), until another one is certainly lower
            const std::size_t shown = done || theta_[s.home] - fall[s.home] > theta_[best_] ? best_ : s.home;
            FCIIteration line = known;
            line.iteration = it;
            if (lower_) line = FCIIteration{it, theta_[shown] + e_nuc_, residual_[shown], static_cast<int>(m), ""};
            r_.history.push_back(line);
            report_progress(JobStage::FullCI, it, line.energy, line.residual);
            check_cancelled();
            if (progress_) progress_(line);
            if (done) return finish(true);
            if (it >= limit || (it - first == kSlow && s.give_up && s.give_up(x_, best_))) return finish(false);

            if (m >= s.subspace) {
                // Thick restart: the trial vectors are replaced by the current and the previous Ritz vectors, in slow
                // searches also by the next two (29.0: states of similar energy then converge much faster). They are
                // orthonormalised in the space of the coefficients. Until 28.0 this was done with the vectors b and H b,
                // whose rounding errors were multiplied by 1 / |x2| (up to 1000) at every restart: in slowly
                // converging calculations the trial vectors lost their orthogonality, and the residual stagnated or
                // the energy fell below that of the ground state.
                const bool slow = it - first >= kSlow;
                std::vector<std::vector<std::vector<double>>> kept;
                auto keep = [&](std::vector<std::vector<double>> v, double least) {
                    bool any = false;
                    for (std::size_t k = 0; k < nk; ++k) {
                        v[k].resize(m, 0.0);
                        for (int pass = 0; pass < 2; ++pass)
                            for (const auto& u : kept) {
                                const double overlap = dot(u[k], v[k]);
                                for (std::size_t i = 0; i < m; ++i) v[k][i] -= overlap * u[k][i];
                            }
                        const double norm = std::sqrt(dot(v[k], v[k]));
                        for (double& a : v[k]) a = norm > least ? a / norm : 0.0;
                        any = any || norm > least;
                    }
                    if (any) kept.push_back(std::move(v));
                };
                keep(y, 0.0);
                keep(y_prev, slow ? 1.0e-7 : 1.0e-3);
                for (const auto& h : higher)
                    if (slow && kept.size() + 2 < s.subspace) keep(h, 1.0e-7);
                blocks.combine(kept, bv);
                blocks.combine(kept, sv);
                for (std::size_t k = 0; k < nk; ++k) {
                    used[k].clear();
                    for (const auto& u : kept) used[k].push_back(dot(u[k], u[k]) > 0.0);
                    y[k].assign(kept.size(), 0.0);
                    y[k][0] = 1.0;
                }
                for (std::size_t i = 0; i < bv.size(); ++i)
                    for (std::size_t j = 0; j < bv.size(); ++j) {
                        const std::vector<double> g = blocks.dots(bv[i], sv[j]);
                        for (std::size_t k = 0; k < nk; ++k) G[k](i, j) = g[k];
                    }
            }
            y_prev = y;
            // Correction vector (diagonal preconditioner), spin projection, orthogonalisation.
            std::vector<double> t(Nd);
            blocks.each_parallel([&](std::size_t i, std::size_t k) {
                double d = finished[k] ? 1.0 : hd[i] - theta_[k];
                if (std::fabs(d) < 1e-4) d = d < 0 ? -1e-4 : 1e-4;
                t[i] = finished[k] ? 0.0 : -res[i] / d;
            });
            if (symmetric) H.symmetrize(t);
            project(blocks, t);
            for (int pass = 0; pass < 2; ++pass) {
                if (s.found) remove(*s.found, t);
                for (const auto& b : bv) remove(b, t);
                if (pass > 0) break;
                // If little of t is left, the division by its norm enlarges the tiny parts of other spins that the b_i
                // contain, in every iteration again; so what is left is projected too.
                if (symmetric) H.symmetrize(t);
                project(blocks, t);
            }
            std::vector<double> tn = blocks.dots(t, t);
            bool any = false;
            for (std::size_t k = 0; k < nk; ++k) {
                tn[k] = std::sqrt(tn[k]);
                if (!finished[k] && tn[k] < 1e-12) {  // nothing new in this block
                    finished[k] = 1;
                    converged[k] = residual_[k] < 10.0 * s.tol;
                }
                if (finished[k]) tn[k] = 0.0;
                any = any || tn[k] > 0.0;
            }
            if (!any) return finish(!lower_ || converged[best_]);
            blocks.divide(t, tn);
            push(std::move(t), tn);
        }
    }

    bool lower() const { return lower_; }                            // the last search found a state below found_energy
    bool excluded() const { return excluded_; }                      // it ended because of the ceiling
    std::size_t best() const { return best_; }                       // the block of the lowest state
    double energy(std::size_t k) const { return theta_[k]; }         // electronic energy of the block k
    double residual(std::size_t k) const { return residual_[k]; }
    // sum of <i|x><x|j> over the Ritz vectors x of all iterations, for the low states i, j of the model space of block k
    const Matrix& present(std::size_t k) const { return present_[k]; }
    const std::vector<double>& states() const { return x_; }         // the sum of the lowest states of all blocks

private:
    void project(const Blocks& blocks, std::vector<double>& v) const { project_spin(projector_, blocks, v); }

    const Projector& projector_;
    const FCIOptions& opt_;
    const double e_nuc_;
    const FCIProgress& progress_;
    FCIResultGeneral& r_;
    std::size_t best_ = 0;
    bool lower_ = true, excluded_ = false;
    std::vector<double> theta_, residual_, x_;
    std::vector<Matrix> present_;
};

// The lowest states of every symmetry block together (block Davidson: one new trial vector for every state that has not converged).
// 29.0: with several broken bonds the electrons of every bond (or atom) keep their own spin, although no symmetry of the
// orbitals shows it. States with different local spins do not mix, their energies are similar, and the determinants of lowest
// energy belong to higher states (parallel spins avoid the ionic terms). An iteration for one state then converges to the
// lowest state with the local spins of its start. Nearly free atoms have many states of almost the same energy (6 atoms H: 5
// singlets, 8: 14), which one trial vector per iteration separates very slowly. Here
//   - several states are kept, and pseudo-random trial vectors contain all local spins;
//   - a state is finished if it has converged or is certainly higher than the lowest one. A lower state that is hidden in its vector
//     with the amplitude a, and lies lower by D, leaves a residual of about a D. A random vector of N elements contains every state
//     with a = 1 / sqrt(N) or so. So the energy must be higher by more than sqrt(N) residual norms (at least kHidden) and kGroup.
//     (With 5 residual norms, as in BlockDavidson, a group that started without the SCF determinant missed the ground state in 5 of
//     260 calculations of stretched H6 to H8, with this rule in none of 520.)
//   - a block is finished if one of its states is certainly higher; otherwise the number of states is doubled. So the group contains
//     all states that are as low as the lowest one, and the residual of the lowest state has parts of higher states only: its
//     energy has an error of residual^2 / kGroup at most.
template <class Hamiltonian, class Blocks, class Projector>
class GroupDavidson {
public:
    GroupDavidson(const Projector& projector, const FCIOptions& options, double nuclear_repulsion, const FCIProgress& progress,
                  FCIResultGeneral& result)
        : projector_(projector), opt_(options), e_nuc_(nuclear_repulsion), progress_(progress), r_(result) {}

    struct Search {
        std::vector<std::vector<double>> start;            // trial vectors, each with parts in all blocks
        std::function<void(std::vector<double>&)> restrict;  // removes the parts of a random vector that do not belong to the search
        std::size_t home = 0;                              // the block preferred if its state is degenerate with the lowest
        double tol = kGroupResidual;                       // of the residual norm of the lowest state
        double ceiling = kInfinity;                        // the energy of a state in another space: only lower states matter
        std::size_t subspace = 10;                         // pairs of vectors that fit into the memory
    };

    // Returns whether the lowest state has converged; complete(): whether also no other state can be lower.
    bool run(const Hamiltonian& H, const Blocks& blocks, Search s) {
        const std::size_t nk = blocks.count(), Nd = H.size();
        const std::vector<double>& hd = H.diagonal();
        const bool symmetric = H.same_spin_strings();
        const int limit = r_.iterations + 2 * opt_.max_iter;  // the last ones need one or two products only
        // pairs of trial vectors for p states, besides the new vectors and those of the caller; the matrices of all blocks: 64 MB
        const std::size_t most = std::min(std::max<std::size_t>(s.subspace, 6) - 2,
                                          std::max<std::size_t>(12, static_cast<std::size_t>(std::sqrt(8.0e6 / static_cast<double>(nk)))));
        const std::size_t states_limit = std::clamp<std::size_t>(2 * most / 7, 1, kGroupLimit);
        auto vectors = [&](std::size_t p) { return std::max<std::size_t>(3, std::min(std::max<std::size_t>(10 * p, 120), most - p / 2)); };

        struct Block {
            std::vector<std::vector<double>> G;  // <b_i| H |b_j>, j <= i, of the trial vectors with a part in this block
            std::vector<int> position;           // of every trial vector in G, or -1
            std::vector<double> w;               // Ritz values
            Matrix y;                            // Ritz vectors (columns)
            std::size_t roots = 0;
            bool settled = false, exhausted = false, limited = false, changed = true, stuck = false;
            double last = kInfinity, residual = kInfinity, hidden = kHidden;  // hidden: 1 / the smallest amplitude of a state
        };
        std::vector<Block> block(nk);
        {
            std::vector<double> size(nk, 0.0);
            blocks.each([&](std::size_t, std::size_t k) { size[k] += 1.0; });
            for (std::size_t k = 0; k < nk; ++k) {
                block[k].roots = std::min(kGroupStates, states_limit);
                block[k].hidden = std::max(kHidden, std::sqrt(size[k]));
            }
        }
        std::vector<std::vector<double>> bv, sv;
        std::vector<double> c(nk);

        auto normalise = [&](std::vector<double>& v, double least) {
            std::vector<double> n = blocks.dots(v, v);
            for (double& a : n) a = a > least * least ? std::sqrt(a) : 0.0;
            blocks.divide(v, n);
            return n;
        };
        // Orthonormal to the trial vectors, of pure spin; then H v. Returns in which blocks a part is new.
        auto push = [&](std::vector<double>&& v) {
            if (symmetric) H.symmetrize(v);
            project_spin(projector_, blocks, v);
            std::vector<double> n = normalise(v, 0.0);
            for (int pass = 0; pass < 3; ++pass) {
                for (const auto& b : bv) {
                    c = blocks.dots(b, v);
                    for (double& a : c) a = -a;
                    blocks.add(c, b, v);
                }
                if (pass > 0) {
                    if (symmetric) H.symmetrize(v);
                    project_spin(projector_, blocks, v);
                }
                n = normalise(v, pass == 0 ? 1.0e-7 : 0.1);
            }
            std::vector<char> added(nk, 0);
            bool any = false;
            for (std::size_t k = 0; k < nk; ++k) any = (added[k] = n[k] > 0.0) || any;
            if (!any) return added;
            bv.push_back(std::move(v));
            sv.emplace_back();
            H.apply(bv.back(), sv.back(), symmetric);
            for (std::size_t k = 0; k < nk; ++k) {
                Block& b = block[k];
                b.position.push_back(added[k] ? static_cast<int>(b.G.size()) : -1);
                if (added[k]) {
                    b.G.emplace_back(b.G.size() + 1);
                    b.changed = true;
                }
            }
            for (std::size_t i = 0; i < bv.size(); ++i) {
                const std::vector<double> g = blocks.dots(bv[i], sv.back());
                for (std::size_t k = 0; k < nk; ++k)
                    if (added[k] && block[k].position[i] >= 0) block[k].G.back()[static_cast<std::size_t>(block[k].position[i])] = g[k];
            }
            return added;
        };
        auto random = [&]() {
            std::vector<double> v(Nd);
            for (double& a : v) {
                seed_ = seed_ * 6364136223846793005ull + 1442695040888963407ull;
                a = static_cast<double>(seed_ >> 11) / static_cast<double>(1ull << 53) * 2.0 - 1.0;
            }
            if (s.restrict) s.restrict(v);
            return v;
        };
        // coefficient of the trial vector i in the Ritz vector a of the block k
        auto coefficient = [&](std::size_t k, std::size_t a, std::size_t i) {
            const Block& b = block[k];
            return i < b.position.size() && b.position[i] >= 0 && a < b.w.size() ? b.y(static_cast<std::size_t>(b.position[i]), a) : 0.0;
        };
        // the sum of the Ritz vectors a of all blocks
        auto ritz = [&](std::size_t a) {
            std::vector<double> x(Nd, 0.0);
            for (std::size_t i = 0; i < bv.size(); ++i) {
                for (std::size_t k = 0; k < nk; ++k) c[k] = coefficient(k, a, i);
                blocks.add(c, bv[i], x);
            }
            return x;
        };

        for (std::vector<double>& v : s.start) push(std::move(v));
        std::vector<std::vector<double>>().swap(s.start);
        for (std::size_t i = 0; i < 1 || bv.size() < std::min(kGroupStates, states_limit); ++i) {
            const std::vector<char> added = push(random());
            if (std::none_of(added.begin(), added.end(), [](char a) { return a != 0; })) break;
        }
        const double other_tol = std::max(10.0 * kGroupResidual, s.tol);
        complete_ = converged_ = false;
        for (;;) {
            const int it = ++r_.iterations;
            const std::size_t m = bv.size();
            for (Block& b : block) {
                if (b.G.empty()) b.settled = b.exhausted = true;  // no state of this spin
                if (b.settled || !b.changed) continue;
                const std::size_t n = b.G.size();
                Matrix g(n, n);
                for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t j = 0; j <= i; ++j) g(i, j) = g(j, i) = b.G[i][j];
                EigenResult e = symmetric_eigen(g);
                b.last = b.w.empty() ? kInfinity : b.w[0];
                b.w = std::move(e.values);
                b.y = std::move(e.vectors);
                b.changed = false;
            }
            auto theta = [&](std::size_t k) { return block[k].w.empty() ? kInfinity : block[k].w[0]; };
            double lowest = kInfinity;
            for (std::size_t k = 0; k < nk; ++k) lowest = std::min(lowest, theta(k));
            best_ = s.home;
            if (theta(best_) > lowest + kDegenerate)
                for (best_ = 0; theta(best_) > lowest + kDegenerate;) ++best_;
            const double reference = std::min(lowest, s.ceiling) + kGroup;

            // residuals, and the corrections of the states that are neither converged nor certainly higher
            std::vector<std::vector<double>> fresh;
            std::vector<char> open(nk, 0), higher(nk, 0), grow(nk, 0), close(nk, 1);  // close: all states certainly near the lowest
            std::size_t p = 0;
            for (const Block& b : block)
                if (!b.settled) p = std::max(p, std::min(b.roots, b.w.size()));
            for (std::size_t a = 0; a < p; ++a) {
                std::vector<double> t(Nd, 0.0), d(nk);
                for (std::size_t i = 0; i < m; ++i) {
                    for (std::size_t k = 0; k < nk; ++k) {
                        c[k] = !block[k].settled && a < block[k].roots ? coefficient(k, a, i) : 0.0;
                        d[k] = c[k] != 0.0 ? -c[k] * block[k].w[a] : 0.0;
                    }
                    blocks.add(c, sv[i], t);
                    blocks.add(d, bv[i], t);
                }
                const std::vector<double> rr = blocks.dots(t, t);
                std::vector<char> needed(nk, 0);
                bool any = false;
                for (std::size_t k = 0; k < nk; ++k) {
                    Block& b = block[k];
                    if (b.settled || a >= std::min(b.roots, b.w.size())) continue;
                    const double residual = std::sqrt(rr[k]);
                    if (a == 0) b.residual = residual;
                    const bool sure = b.w[a] - b.hidden * residual > reference;
                    const bool done = a == 0 ? (residual < s.tol && std::fabs(b.w[0] - b.last) < opt_.energy_tol) || residual < 1.0e-3 * s.tol
                                             : residual < other_tol;
                    if (sure) higher[k] = 1;
                    if (!(b.w[a] + 5.0 * residual < reference)) close[k] = 0;
                    needed[k] = !sure && !done && !b.exhausted && !b.stuck;
                    if (needed[k]) open[k] = 1;
                    any = any || needed[k];
                }
                if (!any) continue;
                blocks.each_parallel([&](std::size_t i, std::size_t k) {
                    if (!needed[k]) {
                        t[i] = 0.0;
                        return;
                    }
                    double e = hd[i] - block[k].w[a];
                    if (std::fabs(e) < 1.0e-2) e = e < 0.0 ? -1.0e-2 : 1.0e-2;
                    t[i] = -t[i] / e;
                });
                fresh.push_back(std::move(t));
            }
            bool finished = true, more = false;
            for (std::size_t k = 0; k < nk; ++k) {
                Block& b = block[k];
                if (b.settled) continue;
                if (open[k] && close[k] && !b.exhausted && b.w.size() >= b.roots && b.roots < states_limit) {
                    // there may be more states as low as these, which keep them from converging
                    b.roots = std::min(states_limit, 2 * b.roots);
                    grow[k] = 1;
                    more = true;
                } else if (!open[k]) {
                    if (higher[k] || b.exhausted) {
                        b.settled = true;
                    } else if (b.roots >= states_limit && b.w.size() >= b.roots) {
                        b.settled = b.limited = true;
                    } else {  // all states of the group are as low as the lowest one: there may be more
                        if (b.w.size() >= b.roots) b.roots = std::min(states_limit, 2 * b.roots);
                        b.stuck = false;
                        grow[k] = 1;
                        more = true;
                    }
                }
                finished = finished && b.settled;
            }
            group_ = 0;
            for (const Block& b : block) group_ = std::max(group_, b.roots);

            FCIIteration line{it, theta(best_) + e_nuc_, block[best_].residual, static_cast<int>(m), ""};
            r_.history.push_back(line);
            report_progress(JobStage::FullCI, it, line.energy, line.residual);
            check_cancelled();
            if (progress_) progress_(line);
            if (finished || it >= limit) {
                complete_ = finished && std::none_of(block.begin(), block.end(), [](const Block& b) { return b.limited; });
                converged_ = block[best_].residual < (block[best_].stuck ? 10.0 : 1.0) * s.tol;
                break;
            }

            const std::size_t p_now = std::min(group_, states_limit);
            std::size_t added = fresh.size();
            for (std::size_t k = 0; k < nk; ++k)
                if (grow[k]) added = std::max(added, fresh.size() + block[k].roots - std::min(block[k].roots, block[k].w.size()) + (block[k].w.size() >= block[k].roots));
            if (m + added > vectors(p_now)) {
                // restart: the lowest Ritz vectors, twice as many as states if possible
                const std::size_t room = vectors(p_now) > added ? vectors(p_now) - added : 1, keep = std::min(2 * p_now, std::max(room, p_now));
                std::vector<std::vector<std::vector<double>>> u;
                for (std::size_t a = 0; a < std::min(keep, m); ++a) {
                    bool any = false;
                    std::vector<std::vector<double>> q(nk, std::vector<double>(m, 0.0));
                    for (std::size_t k = 0; k < nk; ++k) {
                        if (a >= block[k].w.size() || (block[k].settled && a > 1)) continue;
                        any = true;
                        for (std::size_t i = 0; i < m; ++i) q[k][i] = coefficient(k, a, i);
                    }
                    if (any) u.push_back(std::move(q));
                }
                blocks.combine(u, bv);
                blocks.combine(u, sv);
                for (Block& b : block) {
                    const std::size_t n = std::min({b.w.size(), u.size(), b.settled ? std::size_t{2} : u.size()});
                    b.w.resize(n);
                    b.y = Matrix(n, n);
                    b.G.assign(n, {});
                    b.position.assign(u.size(), -1);
                    for (std::size_t i = 0; i < n; ++i) {
                        b.G[i].assign(i + 1, 0.0);
                        b.G[i][i] = b.w[i];
                        b.y(i, i) = 1.0;
                        b.position[i] = static_cast<int>(i);
                    }
                }
            }
            std::vector<char> any_new(nk, 0);
            for (std::vector<double>& t : fresh) {
                const std::vector<char> now = push(std::move(t));
                for (std::size_t k = 0; k < nk; ++k) any_new[k] = any_new[k] || now[k];
            }
            for (std::size_t k = 0; k < nk; ++k)
                if (open[k] && !any_new[k]) block[k].stuck = true;  // nothing new: converged as far as the arithmetic allows
            while (more) {  // random vectors for the additional states
                std::vector<double> v = random(), part(nk, 0.0);
                more = false;
                for (std::size_t k = 0; k < nk; ++k)
                    if (grow[k]) part[k] = 1.0;
                blocks.divide(v, part);
                const std::vector<char> now = push(std::move(v));
                for (std::size_t k = 0; k < nk; ++k) {
                    if (!grow[k]) continue;
                    if (!now[k]) block[k].exhausted = true;
                    grow[k] = now[k] && block[k].G.size() < block[k].roots;
                    more = more || grow[k];
                }
            }
        }
        theta_.assign(nk, kInfinity);
        residual_.assign(nk, kInfinity);
        for (std::size_t k = 0; k < nk; ++k)
            if (!block[k].w.empty()) {
                theta_[k] = block[k].w[0];
                residual_[k] = block[k].residual;
            }
        next_ = block[best_].w.size() > 1 ? block[best_].w[1] : kInfinity;
        states_ = ritz(0);
        return converged_;
    }

    bool converged() const { return converged_; }
    bool complete() const { return complete_; }              // no lower state is possible, as far as the residuals tell
    std::size_t best() const { return best_; }               // the block of the lowest state
    double energy(std::size_t k) const { return theta_[k]; }
    double residual(std::size_t k) const { return residual_[k]; }
    double next() const { return next_; }                    // energy of the second state of the block best()
    std::size_t group() const { return group_; }             // number of states
    const std::vector<double>& states() const { return states_; }  // the sum of the lowest states of all blocks

private:
    const Projector& projector_;
    const FCIOptions& opt_;
    const double e_nuc_;
    const FCIProgress& progress_;
    FCIResultGeneral& r_;
    bool complete_ = false, converged_ = false;
    std::size_t best_ = 0, group_ = 0;
    std::uint64_t seed_ = 0x2545F4914F6CDD1Dull;
    double next_ = kInfinity;
    std::vector<double> theta_, residual_, states_;
};

// The first trial vector of the search over all blocks. The block of the start determinant starts from this determinant
// (for singlets symmetrised), exactly as until 28.0. Every other block starts from the lowest state of its model
// space, with some of its other low states and a small deterministic pseudo-random part (norm 0.01, as in
// scf_stability.cpp), so that all states of the block can be reached.
template <class Hamiltonian, class Blocks>
std::vector<double> start_vector(const Hamiltonian& H, const Blocks& blocks,
                                 const std::vector<ModelSpace>& models, std::size_t start, std::size_t home) {
    const std::size_t Nb = H.beta_strings();
    const bool symmetric = H.same_spin_strings();
    std::vector<double> v(H.size(), 0.0);
    if (blocks.count() > 1) {
        std::vector<std::size_t> size(blocks.count(), 0);
        blocks.each([&](std::size_t, std::size_t k) { ++size[k]; });
        std::uint64_t seed = 0x9E3779B97F4A7C15ull;
        blocks.each([&](std::size_t i, std::size_t k) {
            seed = seed * 6364136223846793005ull + 1442695040888963407ull;
            const double u = static_cast<double>(seed >> 11) / static_cast<double>(1ull << 53) * 2.0 - 1.0;
            if (k != home && !models[k].complete) v[i] = 1.0e-2 * u / std::sqrt(static_cast<double>(size[k]));
        });
        if (symmetric) H.symmetrize(v);
    }
    for (std::size_t k = 0; k < blocks.count(); ++k) {
        const ModelSpace& m = models[k];
        if (k == home || m.energies.empty()) continue;
        m.add_state(0, 1.0, symmetric, Nb, v);
        for (std::size_t i = 1; i < m.energies.size() && i < 5 && !m.complete; ++i)
            if (m.energies[i] < m.energies[0] + kNear && m.energies[i] > m.energies[i - 1] + kDegenerate)
                m.add_state(i, 0.3, symmetric, Nb, v);
    }
    const std::size_t transposed = (start % Nb) * Nb + start / Nb;
    v[start] = 1.0;
    if (symmetric && transposed != start) v[start] = v[transposed] = std::sqrt(0.5);
    return v;
}

// The low states of a block that a search may have missed, as eigenvectors of H in the space of the low states of its model
// space (the columns of `vectors` refer to these). A state with the amplitude a in the Ritz vectors that lies lower by D
// than the state found leaves a residual of about a D, and the iteration goes on until it has appeared. If a D is below the
// threshold of the residual, the iteration can end too early. For a > kAmplitude and D > kClose it cannot. So these
// states may be missing:
//   - every other state closer than kClose to the state found (whose energy in the model space is `found`). y: the
//     overlaps of the states with the lowest state of the block that the search has found;
//   - every state whose amplitude in the Ritz vectors never exceeded kAmplitude (`present`: BlockDavidson::present). A
//     block can hold several species of a symmetry that is not a change of signs, e.g. Sigma+ and Delta with arbitrarily
//     turned pi orbitals, and an iteration that starts from one of them does not reach the others.
// Both are decided for directions in the space of the states, because single states can be mixtures. Left out are the
// states higher than `found` by more than kNear plus the part of the correlation energy that the model space misses
// (`energy`: that of the state found in the whole space). The energies of a complete model space are exact: there the
// states below `energy` are missing.
inline EigenResult missed_states(const ModelSpace& m, const std::vector<double>& y, const Matrix& present, double found,
                          double energy) {
    const double highest = m.complete ? energy : found + kNear + std::max(found - energy, 0.0);
    std::size_t low = 0, close = 0;
    while (low < y.size() && m.energies[low] < highest) ++low;
    while (close < low && (m.complete || m.energies[close] < found + kClose)) ++close;
    std::vector<std::vector<double>> directions;
    // the directions in the space of the states first ... last - 1 in which the part contained is below `limit`
    auto collect = [&](std::size_t first, std::size_t last, double limit, auto contained) {
        if (first == last) return;
        Matrix P(last - first, last - first);
        for (std::size_t i = first; i < last; ++i)
            for (std::size_t j = first; j < last; ++j) P(i - first, j - first) = contained(i, j);
        const EigenResult u = symmetric_eigen(P);
        for (std::size_t a = 0; a < last - first && u.values[a] < limit; ++a) {
            directions.emplace_back(low, 0.0);
            for (std::size_t i = first; i < last; ++i) directions.back()[i] = u.vectors(i - first, a);
        }
    };
    collect(0, close, 0.3, [&](std::size_t i, std::size_t j) { return m.complete ? 0.0 : y[i] * y[j]; });
    collect(close, low, kAmplitude * kAmplitude, [&](std::size_t i, std::size_t j) { return present(i, j); });
    const std::size_t n = directions.size();
    if (n == 0) return EigenResult();
    Matrix T(n, n), vectors(low, n);
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = 0; b < n; ++b)
            for (std::size_t i = 0; i < low; ++i) T(a, b) += directions[a][i] * m.energies[i] * directions[b][i];
    EigenResult e = symmetric_eigen(T);
    for (std::size_t i = 0; i < low; ++i)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t a = 0; a < n; ++a) vectors(i, j) += directions[a][i] * e.vectors(a, j);
    e.vectors = vectors;
    return e;
}

// The lowest state found so far in other spaces (representations): lowest_state() then looks for states at or below it only.
struct SearchCeiling {
    double energy = kInfinity;        // electronic energy
    double model_energy = kInfinity;  // of the state that resembles it in its model space
    // results
    bool excluded = false;            // no state at or below `energy` in this space
    double energy_here = kInfinity, residual_here = kInfinity;  // of the lowest state of this space, converged or not
    double model_here = kInfinity;
    bool repeated = false;            // the level of the lowest state occurs more than once in this space
};

// What lowest_state() needs of the code of the vectors.
template <class Hamiltonian>
struct SearchSpace {
    // an estimate of |V x| for the integrals V that the Hamiltonian leaves out; the Hamiltonian with all integrals (called
    // after the first one has been released)
    std::function<double(const std::vector<double>&)> neglected;
    std::function<std::unique_ptr<Hamiltonian>()> complete;
    std::function<std::vector<double>(const std::vector<double>&)> occupations;  // of the orbitals in a normalised vector
    std::function<std::vector<double>()> scf;  // the part of the SCF determinant in this space (empty: none), for the group search
    int open = 0;                    // 2S
    double known = kInfinity;        // electronic energy of a determinant: the lowest state cannot lie above it
    std::size_t subspace = 10;       // pairs of vectors of a search for one state
    std::size_t group_subspace = 10;  // ... for several states (group_subspace())
    bool group = false;              // search for several states at once
};

// The number of effectively unpaired electrons beyond 2S from the occupation numbers of the orbitals, sum_p n_p (2 - n_p) - 2S
// (K. Takatsuka, T. Fueno, K. Yamaguchi, Theor. Chim. Acta 48, 175 (1978)): 0 for an SCF determinant, 2 for one broken bond, 4
// for two. The numbers are those of the orbitals of the CI, so it is an upper bound of the value in natural orbitals.
inline double unpaired_electrons(const std::vector<double>& occupations, int open) {
    double u = -open;
    for (double n : occupations) u += n * (2.0 - n);
    return u;
}
inline bool several_broken_bonds(double unpaired, int open) { return unpaired > (open == 0 ? kUnpairedSinglet : kUnpairedOpen); }

// The lowest state of the requested spin over all symmetry blocks: its vector (the energy, the iterations and the notes
// go into r). Ordinary molecules: at most three searches: over all blocks; for the states that the first one may have
// missed; and final iterations with everything that can still mix: a second state of almost the same energy, and the
// integrals that connect the blocks. `H` leaves these integrals out and is replaced by the complete one if they matter.
// The model spaces, with which these searches decide what they may have missed, are not reliable for several broken bonds:
// their error grows with the number of bonds (0.12 E_h for three stretched H2, 0.24 E_h for four). So a group of states is
// searched instead (GroupDavidson) if the state found has several broken bonds (several_broken_bonds()), if a second
// state lies within kNearLevel, or if a determinant of lower energy is known.
// With a ceiling (`above`) the vector is empty if no state at or below it exists.
template <class Hamiltonian, class Blocks, class Projector>
std::vector<double> lowest_state(std::unique_ptr<Hamiltonian>& H, const Blocks& blocks, const std::vector<ModelSpace>& models,
                                 const Projector& projector, const SearchSpace<Hamiltonian>& space, double nuclear_repulsion,
                                 const FCIOptions& opt, const FCIProgress& progress, FCIResultGeneral& r, SearchCeiling* above = nullptr) {
    using Davidson = BlockDavidson<Hamiltonian, Blocks, Projector>;
    using Search = typename Davidson::Search;
    const std::size_t Nb = H->beta_strings();
    const bool symmetric = H->same_spin_strings();
    // The integrals that a nearly symmetric molecule leaves between the blocks (above 1e-7 E_h; below, they are rounding
    // errors) limit the residual that makes sense before the final iterations.
    const double tol = blocks.coupling() > 1.0e-7 ? std::max(opt.residual_tol, 3.0 * blocks.coupling()) : opt.residual_tol;
    Davidson davidson(projector, opt, nuclear_repulsion, progress, r);
    const std::size_t max_subspace = space.subspace;
    r.symmetry_blocks = blocks.count();

    // First search. The start determinant is the one with the lowest diagonal element of all, `home` its block.
    std::size_t start = 0, home = 0;
    {
        const std::vector<double>& hd = H->diagonal();
        bool any = false;
        blocks.each([&](std::size_t i, std::size_t k) {
            if (models[k].energies.empty() || (any && !(hd[i] < hd[start]))) return;
            any = true;
            start = i;
            home = k;
        });
    }
    auto first_search = [&](std::vector<double>&& vector, bool ceiling) {
        Search first;
        first.start = std::move(vector);
        for (const ModelSpace& m : models) first.bound.push_back(m.energies.empty() ? kInfinity : m.energies[0]);
        first.home = home;
        first.tol = tol;
        first.subspace = max_subspace;
        first.models = &models;
        if (above && ceiling) {
            first.ceiling = above->energy;
            first.ceiling_model = above->model_energy;
        }
        first.give_up = [&](const std::vector<double>& v, std::size_t k) {  // the condition of the group search below
            return (!above || davidson.energy(k) < above->energy + kDegenerate) &&
                   several_broken_bonds(unpaired_electrons(space.occupations(blocks.part(v, k)), space.open), space.open);
        };
        r.converged = davidson.run(*H, blocks, std::move(first));
    };
    std::vector<double> x, partner;  // the lowest state, and one that can still mix with it

    // Several states at once, instead of the second search and the final iterations. `found`: trial vectors besides the SCF determinant,
    // a mixture of the low states of the model spaces and random vectors. `model`: SearchCeiling::model_here.
    auto group_search = [&](std::vector<std::vector<double>>&& found, bool converged_before, double energy_before, double model) {
        std::vector<double> mask(blocks.count(), 1.0);
        for (std::size_t k = 0; k < blocks.count(); ++k)
            if (models[k].energies.empty()) mask[k] = 0.0;
        const Blocks whole(H->alpha_strings(), Nb, resolve_threads(opt.threads));
        const double limit = std::min(opt.residual_tol, kGroupResidual);
        const std::vector<double> before = found.empty() ? std::vector<double>() : found[0];
        std::size_t best = home;
        if (!before.empty() && converged_before) {
            const std::vector<double> e = blocks.dots(before, before);
            for (std::size_t k = 0; k < e.size(); ++k)
                if (e[k] > 0.5 && !(e[best] > 0.5)) best = k;
        }
        GroupDavidson<Hamiltonian, Blocks, Projector> group(projector, opt, nuclear_repulsion, progress, r);
        r.group_first = r.iterations + 1;
        r.search_first = r.search_last = 0;
        std::vector<double> y;
        // first with the blocks, then, if the integrals between them matter, with all integrals in one block
        for (bool all = false;; all = true) {
            typename GroupDavidson<Hamiltonian, Blocks, Projector>::Search g;
            g.start = std::move(found);
            if (std::vector<double> scf = space.scf(); !scf.empty()) g.start.push_back(std::move(scf));
            std::vector<double> mixture(H->size(), 0.0);
            for (std::size_t k = 0; k < blocks.count(); ++k) {
                double weight = 1.0;
                for (std::size_t i = 0; i < std::min(kLow, models[k].energies.size()); ++i, weight *= 0.8) models[k].add_state(i, weight, symmetric, Nb, mixture);
            }
            g.start.push_back(std::move(mixture));
            g.restrict = [&](std::vector<double>& v) { blocks.divide(v, mask); };  // with a chosen representation: nothing of the others
            for (std::vector<double>& v : g.start) g.restrict(v);
            g.home = all ? 0 : home;
            g.tol = limit;
            if (above) g.ceiling = above->energy;
            g.subspace = space.group_subspace;
            r.converged = group.run(*H, all ? whole : blocks, std::move(g));
            r.electronic_energy = group.energy(group.best());
            r.check_complete = group.complete();
            r.group_states = static_cast<int>(group.group());
            y = all ? group.states() : blocks.part(group.states(), group.best());
            if (!all) best = group.best();
            const bool lower = !above || r.electronic_energy < above->energy + kNearLevel;
            if (all || blocks.count() == 1 || !lower || !(tol > opt.residual_tol || space.neglected(y) > 0.1 * limit)) break;
            // the states of all blocks that lie close to the lowest one
            found.clear();
            found.push_back(std::move(y));
            std::vector<double> others = group.states();
            for (std::size_t k = 0; k < blocks.count() && found.size() < 8; ++k)
                if (k != best && group.energy(k) < r.electronic_energy + kGroup) found.push_back(blocks.part(others, k));
            found.push_back(std::move(others));
            H.reset();  // at most one Hamiltonian in memory
            H = space.complete();
        }
        r.group_last = r.iterations;
        r.converged = r.converged || group.residual(group.best()) < opt.residual_tol;  // the limit asked for; that of the group is tighter
        // The group did not converge, but the first search did, and there is no lower state so far (within 1e-8 E_h): its result stays.
        if (!r.converged && converged_before && r.electronic_energy > energy_before - 1.0e-8) {
            r.converged = true;
            r.check_complete = false;
            y = blocks.part(before, best);
            r.electronic_energy = energy_before;
            r.history.back().energy = energy_before + nuclear_repulsion;
        }
        if (converged_before && r.converged && r.electronic_energy > energy_before - 1.0e-8) {  // no lower state than before
            r.search_first = r.group_first;
            r.search_last = r.group_last;
        }
        r.unpaired = unpaired_electrons(space.occupations(y), space.open);
        r.other_symmetry = best != home || std::fabs(y[start]) < 1.0e-5;
        if (above) {
            above->energy_here = r.electronic_energy;
            above->residual_here = group.residual(group.best());
            above->model_here = model;
            above->repeated = group.next() - r.electronic_energy < 1.0e-8;
            above->excluded = r.electronic_energy > above->energy + kDegenerate;
            if (above->excluded) return std::vector<double>();
        }
        return y;
    };
    if (space.group) {
        std::vector<std::vector<double>> found;
        found.push_back(start_vector(*H, blocks, models, start, home));
        return group_search(std::move(found), false, 0.0, kInfinity);
    }

    first_search(start_vector(*H, blocks, models, start, home), true);
    std::size_t best = davidson.best();
    double energy = davidson.energy(best), residual = davidson.residual(best);
    std::vector<double> states = davidson.states();  // the lowest states of all blocks, in one vector
    r.unpaired = unpaired_electrons(space.occupations(blocks.part(states, best)), space.open);
    if (several_broken_bonds(r.unpaired, space.open) && (!above || energy < above->energy + kDegenerate)) {
        std::vector<std::vector<double>> found;
        found.push_back(std::move(states));
        return group_search(std::move(found), r.converged, energy, kInfinity);
    }
    std::vector<std::pair<double, std::size_t>> other_blocks;  // lowest possible energy, block
    for (std::size_t k = 0; k < blocks.count(); ++k)
        if (k != best) other_blocks.emplace_back(davidson.energy(k) - davidson.residual(k), k);

    // Second search, in all blocks where low states may have been missed. The states found are represented in the model
    // spaces by the states that resemble them (the largest overlap).
    auto resembling = [&](std::size_t k) {
        const std::vector<double> o = models[k].overlaps(kModel, symmetric, Nb, states);
        std::size_t i = 0;
        for (std::size_t j = 1; j < o.size(); ++j)
            if (std::fabs(o[j]) > std::fabs(o[i])) i = j;
        return models[k].energies[i];
    };
    // The states that may be missing, compared with the lowest state known: that of this space, or the ceiling. An empty
    // start vector: none.
    double found = 0.0;
    auto missing = [&]() {
        found = resembling(best);
        double lowest = energy;
        if (above && above->energy < energy) {
            found = above->model_energy;
            lowest = above->energy;
        }
        Search second;
        for (std::size_t k = 0; r.converged && k < blocks.count(); ++k) {
            if (models[k].energies.empty()) continue;
            const EigenResult missed = missed_states(models[k], models[k].overlaps(kLow, symmetric, Nb, states),
                                                     davidson.present(k), found, lowest - kDegenerate);
            const double same = resembling(k);
            double weight = 1.0;
            for (std::size_t j = 0; j < missed.values.size(); ++j) {
                // exactly degenerate with the state found in this block: by symmetry, so also in the whole block
                if (std::fabs(missed.values[j] - same) < kDegenerate) {
                    if (above && k == best) above->repeated = true;
                    if (!models[k].complete) continue;
                }
                if (second.start.empty()) {
                    second.start.assign(H->size(), 0.0);
                    second.bound.assign(blocks.count(), kInfinity);
                }
                second.bound[k] = std::min(second.bound[k], missed.values[j]);
                for (std::size_t i = 0; i < missed.vectors.rows(); ++i)
                    models[k].add_state(i, weight * missed.vectors(i, j), symmetric, Nb, second.start);
                weight *= 0.7;  // the lowest state with the largest weight
            }
        }
        return second;
    };
    Search second = missing();
    if (above && davidson.excluded()) {
        if (second.start.empty()) {
            above->excluded = true;
            above->energy_here = energy;
            above->residual_here = residual;
            return {};
        }
        // a second search needs converged states: the first one goes on without the ceiling
        first_search(std::move(states), false);
        best = davidson.best();
        energy = davidson.energy(best);
        residual = davidson.residual(best);
        states = davidson.states();
        second = missing();
    }
    double partner_energy = kInfinity;
    if (!second.start.empty()) {
        second.home = best;
        second.tol = tol;
        second.subspace = std::max<std::size_t>(3, max_subspace - 1);  // `states` is in memory too
        second.found = &states;
        second.found_energy = above ? std::min(energy, above->energy) : energy;
        const int before = r.iterations;
        const double first_energy = energy;
        r.converged = davidson.run(*H, blocks, std::move(second));
        if (davidson.lower()) {
            best = davidson.best();
            energy = davidson.energy(best);
            x = blocks.part(davidson.states(), best);
            partner = blocks.part(states, best);
            partner_energy = first_energy;
        } else {
            if (davidson.energy(best) - davidson.residual(best) < energy + 10.0 * residual) {
                partner = blocks.part(davidson.states(), best);
                partner_energy = davidson.energy(best);
            }
            r.search_first = before + 1;
            r.search_last = r.iterations;
        }
        // a second state of the same energy in the same space (e.g. two components of a D state of an atom in Ag)
        if (above && !partner.empty() && std::fabs(davidson.energy(best) - (davidson.lower() ? first_energy : energy)) < 1.0e-8) above->repeated = true;
    }
    if (above) {
        if (models[best].complete)  // the energies of a complete model space are exact
            above->repeated = std::count_if(models[best].energies.begin(), models[best].energies.end(),
                                            [&](double e) { return std::fabs(e - energy) < 1.0e-8; }) > 1;
        above->energy_here = energy;
        above->residual_here = residual;
        above->excluded = energy > above->energy + kDegenerate;
        above->model_here = found;
        if (above->excluded) return {};
    }
    if (x.empty()) x = blocks.part(states, best);
    // A second state of nearly the same energy, which the residual does not separate (exactly degenerate ones do not matter), or a
    // determinant of lower energy
    const bool near = !partner.empty() && std::fabs(partner_energy - energy) > kDegenerate && std::fabs(partner_energy - energy) < kNearLevel;
    if ((r.converged && near) || energy > space.known + kAboveKnown) {
        std::vector<std::vector<double>> both;
        both.push_back(std::move(x));
        if (!partner.empty()) both.push_back(std::move(partner));
        both.push_back(std::move(states));
        return group_search(std::move(both), r.converged, energy, found);
    }

    // Final iterations. The integrals left out change the energy only in second order; if they matter for the residual, all
    // integrals are used now, together with the states of other blocks that they could mix with x.
    const double neglected = space.neglected(x);
    const bool all_integrals = neglected > 0.1 * opt.residual_tol || tol > opt.residual_tol;
    if (r.converged && (all_integrals || !partner.empty())) {
        Search last;
        last.start = std::move(x);
        if (!partner.empty()) last.more.push_back(std::move(partner));
        last.tol = opt.residual_tol;
        last.subspace = max_subspace;
        last.energy = energy;
        if (all_integrals) {
            std::sort(other_blocks.begin(), other_blocks.end());
            for (const auto& [lowest, k] : other_blocks)
                if (lowest < energy + residual + 10.0 * neglected && last.more.size() + 1 < last.subspace)
                    last.more.push_back(blocks.part(states, k));
            std::vector<double>().swap(states);
            const Blocks whole(H->alpha_strings(), Nb, resolve_threads(opt.threads));
            H.reset();  // at most one Hamiltonian in memory
            H = space.complete();
            r.converged = davidson.run(*H, whole, std::move(last));
        } else {
            last.home = best;
            r.converged = davidson.run(*H, blocks, std::move(last));
        }
        x = davidson.states();
        energy = davidson.energy(davidson.best());
    }
    r.electronic_energy = energy;
    r.other_symmetry = best != home || std::fabs(x[start]) < 1.0e-5;
    return x;
}

}  // namespace psilab::ci
