// Determinant-based Full-CI for closed-shell molecules (ΨLab 3.0: H2, LiH).
//
// The CI vector is a matrix C(I_alpha, I_beta) over alpha and beta occupation strings
// (M_S = 0, all electrons correlated). sigma = H C is built from
//   - the same-spin parts: C F + F C, with F the one-spin string Hamiltonian;
//   - the opposite-spin part through the (N-1)-electron resolution of the identity:
//       D_jl(K_a,K_b) = <K_a|a_j|J_a><K_b|a_l|J_b> C(J_a,J_b),
//       E_ik = sum_jl (ij|kl) D_jl   (a matrix product, cost n^6 for two electrons per spin),
//       sigma(I_a,I_b) += <I_a|a+_i|K_a><I_b|a+_k|K_b> E_ik(K_a,K_b).
// The lowest root is found with the Davidson method (diagonal preconditioner); trial
// vectors are kept symmetric, C = C^T, which removes the odd-spin (triplet) components.
// 15.0: spin adaptation. The determinant basis is kept for sigma = H C (the string-driven
// algorithm, which is faster than CSF-based sigma vectors), and every Davidson vector is
// projected onto the requested total spin S = M_S with Loewdin's projector built from S^2 =
// S_- S_+ + M_S (M_S + 1). The CI is then exactly the CI in the space of the configuration state
// functions (CSFs) of that spin: spin-pure, also for open shells and when a state of higher spin
// lies lower; the number of CSFs (Weyl-Paldus) is reported with the number of determinants.
// 29.0: the lowest state over all spatial symmetries. H does not couple determinants of different symmetry, and
// until 28.0 the iteration started from one determinant and stayed in its symmetry, so that the result could be an
// excited state and depend on the orbitals. The symmetry blocks are found from the MO integrals, and one Davidson
// iteration serves all of them (each trial vector is the sum of one vector per block), at the cost of one.
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "psilab/correlated_gradient.h"
#include "psilab/mo_integrals.h"
#include "psilab/so_methods.h"

namespace psilab {

// Occupation strings of N electrons in n orbitals (one spin), addressed by the
// combinatorial number system: index = sum_k binom(o_k, k + 1) for o_0 < o_1 < ...
class StringSpace {
public:
    StringSpace(int n_orbitals, int n_electrons);
    std::size_t size() const { return count_; }
    int orbitals() const { return n_; }
    int electrons() const { return N_; }
    const std::uint16_t* occupation(std::size_t I) const { return occ_.data() + I * static_cast<std::size_t>(N_); }
    std::size_t index(const std::uint16_t* sorted) const;

private:
    int n_ = 0, N_ = 0;
    std::size_t count_ = 0;
    std::vector<std::uint16_t> occ_;
    std::vector<std::vector<std::size_t>> binom_;  // binom_[i][k] = C(i, k), k <= N + 1
};

// "1,656,369", "5.60e+11" (from 1e9 on), "more than 10^300"
std::string count_text(double value);

// Number of strings C(n, N) as a floating-point number (no overflow).
double binomial_count(int n, int N);
// 15.0: number of configuration state functions of N electrons in n orbitals with total spin S
// (Weyl-Paldus dimension formula).
double csf_count(int n, int N, double S);

// 29.0, CSF code: the search in one representation.
struct FCIRepresentation {
    std::string name;
    double determinants = 0.0, csfs = 0.0;
    double energy = 0.0;       // total energy of the lowest state found (E_h)
    double residual = 0.0;
    int iterations = 0;
    bool searched = false;     // false: not asked for, or no CSF of this spin
    bool converged = false;
    bool excluded = false;     // the search ended before convergence, because the ground state is certainly lower
    bool degenerate = false;   // with the state reported
};

struct FCISize {
    int orbitals = 0, alpha = 0, beta = 0;
    double alpha_strings = 0.0, beta_strings = 0.0;
    double determinants = 0.0;
    double memory_bytes = 0.0;   // peak, estimated
    double seconds = 0.0;        // integral transformation + Davidson, estimated
    bool feasible = true;
    std::string reason;          // why not feasible
    // 29.0, CSF code (estimate_csf): CSFs of the spin, the representations, determinants of the largest one (or the chosen one)
    double csfs = 0.0, largest = 0.0;
    std::vector<FCIRepresentation> representations;
    std::string group;
};

// Hard limit on the determinant space (about 160 MB per CI vector).
constexpr double kMaxFCIDeterminants = 2.0e7;

// Size, memory and time of a Full-CI with n orbitals (N basis functions) and the
// given electrons; `rhf_pass_seconds` is the time of one pass over all two-electron
// integrals (from the RHF estimate). Sets feasible = false with a reason above the
// determinant limit or the memory limit, and (28.0, OI-07) when the electrons do not fit
// (n_alpha or n_beta negative or above n, or no electron).
FCISize estimate_fci(int n_orbitals, int n_basis, int n_alpha, int n_beta, int threads, double memory_limit_mb,
                     double eri_pass_seconds);

struct FCIOptions {
    // 29.0: only the determinants of one representation: those of the orbitals (products: exclusive or), and the one wanted
    std::vector<int> orbital_irreps;
    int irrep = -1;
    bool keep_vector = false;  // return the CI vector (for density matrices and gradients)
    int threads = 0;
    double memory_limit_mb = 4096.0;
    int max_iter = 100;  // 29.0: of every search for the lowest state (up to three; twice as many for several states at once, see ci_davidson.h)
    double residual_tol = 1.0e-6;
    double energy_tol = 1.0e-10;
    // 29.0: total energy of a determinant with the same M_S (of the SCF or its stability analysis): an upper bound of the lowest
    // energy of this M_S, so a state above it is searched again (not with a chosen representation)
    double known_energy = std::numeric_limits<double>::infinity();
};

struct FCIIteration {
    int iteration = 0;
    double energy = 0.0;     // total energy (E_h)
    double residual = 0.0;   // norm of H x - E x
    int subspace = 0;
    std::string representation;  // 29.0, CSF code: the representation of the vector
};

struct FCIDeterminant {
    double coefficient = 0.0;
    std::vector<int> alpha, beta;  // occupied MOs, 1-based
    int excitation = 0;            // relative to the determinant of the lowest orbitals
};

struct FCIResultGeneral {
    bool converged = false;
    int iterations = 0;
    double electronic_energy = 0.0;
    double total_energy = 0.0;
    double correlation_energy = 0.0;  // E_FCI - E_RHF
    double s2 = 0.0;                  // <S^2>
    // 15.0: the Davidson vectors are projected onto the requested spin S (Loewdin), so the CI
    // is that of the configuration state functions of S; their number (Weyl-Paldus)
    bool spin_adapted = false;
    double spin = 0.0;
    double csfs = 0.0;
    double hf_weight = 0.0;           // |C_RHF|^2
    int orbitals = 0, alpha = 0, beta = 0;
    std::size_t alpha_strings = 0, beta_strings = 0, determinants = 0;
    std::vector<FCIDeterminant> leading;          // largest |C| first
    std::vector<double> natural_occupations;      // descending, sum = number of electrons
    Matrix natural_orbitals;                      // MO x natural orbital (columns, same order)
    std::vector<FCIIteration> history;
    double transform_seconds = 0.0, ci_seconds = 0.0;
    std::vector<double> vector;   // normalised CI vector C(I_alpha, I_beta), if FCIOptions::keep_vector
    bool dense_integrals = false;  // (ij|kl) as an n^2 x n^2 matrix for the matrix products
    // 29.0: the symmetry blocks of the determinants (1: the orbitals have no symmetry); whether the state found has
    // another symmetry than the determinant with the lowest diagonal element, from which the iteration starts; and the
    // first and last iteration that looked for another, lower state without finding one (0: not needed)
    std::size_t symmetry_blocks = 1;
    bool other_symmetry = false;
    int search_first = 0, search_last = 0;
    double residual_tol = 1.0e-6, energy_tol = 1.0e-10;  // 29.0: the thresholds of this calculation
    // 29.0: effectively unpaired electrons beyond 2S (unpaired_electrons(), ci_davidson.h); the iterations that searched for several
    // states at once (0: not needed), the number of states; false: this search did not end, so a lower state is possible
    double unpaired = 0.0;
    int group_first = 0, group_last = 0, group_states = 0;
    bool check_complete = true;
    double above_known = 0.0;  // 29.0: by how much the energy lies above FCIOptions::known_energy
    // 29.0, CSF code (csf_ci.h); `iterations`, `history` and the notes above are those of the representation reported
    bool csf_vectors = false;
    std::string group, point_group, axes;      // Abelian group, point group of the molecule, axes in the input frame
    std::string representation, species;       // of the state, and what it can be in a linear molecule
    bool chosen = false;                       // the representation was asked for
    std::vector<FCIRepresentation> representations;
    int products = 0;                          // H c, all representations
    double neglected_energy = 0.0;             // nearly symmetric molecule: effect of the integrals left out (estimate, E_h)
    std::string exact_group;                   // the group of the last iterations, if they were done with all integrals
    double asymmetry = 0.0;                    // largest distance of an atom from the image of another one (bohr)
    // the orbitals of the CI: numbers, representation, occupation in the SCF density, energy; the SCF orbital they equal (or -1)
    struct Orbital {
        std::string irrep;
        double occupation = 0.0, energy = 0.0;
        int scf_orbital = -1;
    };
    std::vector<Orbital> orbitals_used;
    bool natural_uhf = false;                  // they are the natural orbitals of the UHF density
};

using FCIProgress = std::function<void(const FCIIteration&)>;

// Full-CI in the MO basis (electronic Hamiltonian from `mo`), lowest root of spin S = (n_alpha - n_beta)/2
// (29.0: over all spatial symmetries, so the energy does not depend on the orbitals).
// 28.0 (OI-07): n_alpha = 0 or n_beta = 0 is allowed (no opposite-spin term).
FCIResultGeneral run_fci_determinants(const MOIntegrals& mo, int n_alpha, int n_beta, double nuclear_repulsion,
                                      double rhf_energy, const FCIOptions& options,
                                      const FCIProgress& progress = FCIProgress());

// One- and two-particle density matrices of a normalised CI vector (n_alpha == n_beta,
// singlet, C = C^T) in the form of correlated_gradient: D_pq = <E_pq>, and
// G_pqrs = 1/2 sum_{st} <a+_ps a+_rt a_st a_qs> (symmetrised), so that
// E = sum D h + sum G (pq|rs) + V_nn. The opposite-spin part uses the (N-1)-electron
// intermediates A_xy(K) = <K| a_y,beta a_x,alpha |Psi>, the same-spin part the (N-2)-electron
// ones; each is one matrix product.
CorrelatedDensity fci_densities(int n_orbitals, int n_alpha, int n_beta, const std::vector<double>& vector,
                                int threads = 0);
// 15.0: spin-resolved densities of any n_alpha, n_beta in the convention of the spin-orbital engine
// (so_methods.h: E = sum_s D_s h_s + sum G_aa (pq|rs) + G_bb (pq|rs) + G_ab (pq|rs)_ab), of the
// symmetrised bilinear form 1/2 (<x|O|y> + <y|O|x>) of two CI vectors (x = y: the ordinary
// densities): D^s_pq = <a+_ps a_qs>, G_ss,pqrs = <a+_ps a+_rs a_ss a_qs> / 2, G_ab,pqrs =
// <a+_pa a+_rb a_sb a_qa>.
SODensities fci_spin_densities(int n_orbitals, int n_alpha, int n_beta, const std::vector<double>& x,
                               const std::vector<double>& y, int threads = 0);
// Memory (bytes) of fci_densities.
double fci_density_bytes(int n_orbitals, int n_alpha);

// States of the same energy (both codes). A response y is suspicious if y.(H - E).y < kNearlyDegenerate y.y: then it is solved
// again with H - E + kResponseShift. A partner that the perturbation couples with the element J contributes J^2 / (energy
// difference) to y.b, and J^2 / shift to shift y.y. More than kStateMixing (E_h/bohr^2) means that there are no second
// derivatives: Jahn-Teller states give 40 and more, the two components of a Pi state in a linear molecule with rounded coordinates
// (Renner-Teller) up to 5. If the energy difference is lost in rounding errors (below 1e-10 E_h), the solution with the shift is
// kept: the partner does not contribute, as in the exactly linear molecule.
constexpr double kNearlyDegenerate = 1.0e-5, kResponseShift = 1.0e-7, kStateMixing = 20.0;
// false: no second derivatives; otherwise `y` (the solution with the shift) becomes the response. `positive`: `first` is a solution.
bool resolve_degeneracy(bool positive, std::vector<double>& first, std::vector<double>& y, const std::vector<double>& b);

// ΨLab 10.0: first-order response of the Full-CI ground state (normalised vector c, electronic
// energy E) to perturbed Hamiltonians H^(x) (the electronic part, e.g. perturbed_hamiltonian):
//   (H - E) c^x = -(H^(x) - E^(x)) c,  c' c^x = 0,  E^(x) = c' H^(x) c,
// solved by preconditioned conjugate gradients in the orthogonal complement of c (where H - E
// is positive definite for the ground state), with the diagonal preconditioner; the vectors
// stay singlets (C = C^T).
struct FCIResponse {
    std::vector<std::vector<double>> vectors;  // c^x
    std::vector<double> energy_derivatives;    // E^(x) (electronic)
    bool converged = true;
    int iterations = 0;                        // largest number of iterations
    double residual = 0.0;                     // largest final residual norm
    bool degenerate = false;                   // 29.0: a perturbation couples a state of the same energy: no second derivatives exist
    bool higher = false;                       // 29.0: other states lie below c: the equations are not positive definite
};
FCIResponse fci_vector_responses(const MOIntegrals& mo, int n_alpha, int n_beta, const std::vector<double>& c,
                                 double electronic_energy, std::size_t count,
                                 const std::function<MOIntegrals(std::size_t)>& perturbation, int threads = 0,
                                 double memory_limit_mb = 4096.0, double tol = 1.0e-9, int max_iter = 200);

}  // namespace psilab
