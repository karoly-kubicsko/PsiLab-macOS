// Closed-shell restricted Hartree-Fock for general molecules in contracted
// spherical Gaussian basis sets (H2, LiH, H2O in ΨLab 3.0).
#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "psilab/basis.h"
#include "psilab/gto_integrals.h"
#include "psilab/linalg.h"
#include "psilab/molecule.h"

namespace psilab {

// Two-electron part of the Fock matrix, G(P) = J(P) - K(P)/2 for a total density P.
// The unique integrals (ij|kl) are kept in memory when they fit into the memory
// limit ("stored"); otherwise they are recomputed for every Fock build ("direct",
// with Schwarz and density screening).
class FockBuilder {
public:
    FockBuilder(const BasisSet& basis, int threads, double memory_limit_mb);

    Matrix build(const Matrix& P) const;

    // 15.0 (open shells): the Coulomb and exchange matrices of several symmetric densities in one
    // pass over the integrals, J(D)_pq = sum_rs (pq|rs) D_rs, K(D)_pr = sum_qs (pq|rs) D_qs.
    void build_jk(const std::vector<Matrix>& D, std::vector<Matrix>& J, std::vector<Matrix>& K) const;

    bool stored() const { return stored_; }
    std::size_t unique_integrals() const { return unique_; }
    std::size_t significant_shell_quartets() const { return quartets_; }
    double setup_seconds() const { return setup_seconds_; }
    int threads() const { return threads_; }
    const BasisSet& basis() const { return basis_; }
    // 28.0 (batch B7, OI-31): whether this builder is the one FockBuilder(basis, threads, memory_limit_mb) would
    // build: the same basis-set object (the builder refers to it), the same thread count and the same decision
    // between stored and integral-direct.
    bool compatible(const BasisSet& basis, int threads, double memory_limit_mb) const;

    // Packed unique (ij|kl), i >= j, k >= l, ij >= kl (stored mode only).
    const std::vector<double>& packed() const { return eri_; }
    static std::size_t pair_index(std::size_t i, std::size_t j) {
        return i >= j ? i * (i + 1) / 2 + j : j * (j + 1) / 2 + i;
    }

private:
    Matrix build_stored(const Matrix& P) const;
    Matrix build_direct(const Matrix& P) const;
    void build_jk_stored(const std::vector<Matrix>& D, std::vector<Matrix>& J, std::vector<Matrix>& K) const;
    void build_jk_direct(const std::vector<Matrix>& D, std::vector<Matrix>& J, std::vector<Matrix>& K) const;

    const BasisSet& basis_;
    ShellPairList pairs_;
    int threads_ = 1;
    bool stored_ = false;
    std::size_t unique_ = 0, quartets_ = 0;
    double setup_seconds_ = 0.0;
    std::vector<double> eri_;
};

// Number of unique two-electron integrals for n basis functions, n^4/8 asymptotically.
std::size_t unique_eri_count(std::size_t n);

// 29.0: the algorithm of every SCF for which none is given
constexpr const char* kDefaultScfAlgorithm = "ediis";

struct RHFOptions {
    int max_iter = 100;
    double energy_tol = 1.0e-10;    // |E_n - E_(n-1)| (E_h)
    double gradient_tol = 1.0e-7;   // max |X^T (FPS - SPF) X|
    double lindep_tol = 1.0e-7;     // overlap eigenvalues below this are removed
    int diis_size = 8;
    int threads = 0;                // 0: all hardware threads
    double memory_limit_mb = 1024;  // for storing the two-electron integrals
    // Optional starting orbitals (AO x MO coefficients of a nearby geometry, same basis):
    // the occupied ones are orthonormalised in the current overlap metric and give the
    // starting density instead of the initial guess (geometry optimisations, finite differences).
    const Matrix* guess_orbitals = nullptr;
    // 14.0: the initial guess without starting orbitals: "sad" (default), the superposition of
    // the densities of the neutral atoms, each from an SCF of the atom in its basis functions
    // (and its ECP) with the electrons of its open shell spread evenly over the degenerate
    // orbitals; or "core", the orbitals of the core Hamiltonian (earlier versions).
    std::string guess = "sad";
    // Optional uniform electric field F (atomic units, about the origin): adds F . r to the
    // core Hamiltonian of the electrons and -F . sum_A Z_A R_A to the nuclear energy, so that
    // E(F) = E(0) - mu . F + ... (finite-field dipole moments; energies only, no gradients).
    std::array<double, 3> field{0.0, 0.0, 0.0};
    // 15.0: the reference determinant. "RHF" (closed-shell singlet), "UHF" (different orbitals for
    // the alpha and the beta electrons) or "ROHF" (doubly and singly occupied orbitals of one set);
    // run_scf chooses the routine. The spin multiplicity 2S + 1 fixes n_alpha - n_beta = 2S.
    std::string reference = "RHF";
    int multiplicity = 1;
    // UHF: starting beta orbitals (with guess_orbitals for the alpha ones); nullptr: the alpha ones.
    const Matrix* guess_orbitals_b = nullptr;
    // Open shells: a level shift (E_h) of the virtual orbitals in the first iterations, which
    // stabilises the aufbau of atoms with degenerate open shells; 0: automatic.
    // The shift is applied (without DIIS) until the largest orbital-gradient element falls below 1e-2.
    double level_shift = 0.0;
    // 29.0: the algorithm. "diis"; "ediis" (default, as in Gaussian): EDIIS + DIIS (scf_convergence.h; UHF: in place of the level shift,
    // ROHF: together with it); "qc": quadratically convergent (scf_qc.h) from the first orbitals on, in run_scf only.
    std::string algorithm = kDefaultScfAlgorithm;
    // 29.0: what run_scf does when the ordinary SCF stalls or has not converged after 32 iterations: "qc", the switch to the
    // quadratically convergent SCF, or "none": the ordinary SCF alone, up to max_iter iterations.
    std::string fallback = "qc";
    // 29.0: the starting orbitals belong to a solution in which an empty orbital lies below an occupied one
    // (RHFResult::aufbau). The ordinary SCF would lose it in the first diagonalisation: run_scf starts with "qc".
    bool keep_occupation = false;
    // 29.0, set by run_scf: run_rhf, run_uhf and run_rohf end (converged = false) when the SCF stalls for this number of
    // iterations (StallTest in scf_convergence.h; 0: never), and return the orbitals from which QC continues.
    int stall_window = 0;
};

struct RHFIteration {
    int iteration = 0;
    double energy = 0.0;      // total energy (E_h)
    double delta_e = 0.0;
    double gradient = 0.0;    // max |orbital gradient|
    bool diis = false;        // DIIS (alone or with EDIIS)
    // 29.0: "EDIIS", "EDIIS+DIIS", "QC, linear search", "QC, Newton", "QC, exchange of orbitals", "QC, start"; empty for the
    // ordinary iterations with DIIS, with the level shift or without either (as until 28.0)
    std::string step;
    int fock_builds = 1;      // J/K builds of this step (QC: the energies of the step and the Hessian-vector products)
    std::string note;         // text printed before this line (the switch to QC), else empty
};

struct RHFResult {
    bool converged = false;
    int iterations = 0;
    double electronic_energy = 0.0;
    double nuclear_repulsion = 0.0;
    double total_energy = 0.0;
    double kinetic_energy = 0.0;           // Tr(P T)
    double nuclear_attraction_energy = 0.0;  // Tr(P V)
    double two_electron_energy = 0.0;      // Tr(P G)/2
    double virial_ratio = 0.0;             // -V/T
    int n_basis = 0;
    int n_mo = 0;          // after removal of linear dependencies
    int n_occupied = 0;
    double smallest_overlap_eigenvalue = 0.0;
    int removed_functions = 0;
    std::vector<double> orbital_energies;  // n_mo values, the occupied orbitals first, ascending among them and among the
                                           // empty ones (ROHF: closed, open, empty); see `aufbau`
    Matrix C;              // AO x MO coefficients
    Matrix P;              // total density
    Matrix H;              // core Hamiltonian
    Matrix S;              // overlap
    std::vector<RHFIteration> history;
    bool eri_stored = false;
    std::size_t unique_integrals = 0;
    int threads = 1;
    double integral_seconds = 0.0;  // one-electron + stored ERIs (or Schwarz setup)
    double scf_seconds = 0.0;
    bool guess_from_orbitals = false;  // the SCF started from RHFOptions::guess_orbitals
    std::string guess;                 // 14.0: "orbitals", "sad" or "core"

    // 15.0, open shells. For RHF: reference "RHF", n_alpha = n_beta = n_occupied, Cb empty.
    // UHF: C and orbital_energies are the alpha orbitals, Cb and orbital_energies_b the beta ones;
    // n_occupied = n_alpha (UHF and ROHF; 28.0: the comment said n_beta, the code always set n_alpha).
    // ROHF: one set C, the first n_beta orbitals doubly and the next
    // n_alpha - n_beta singly occupied; orbital_energies are the eigenvalues of the Roothaan
    // effective Fock matrix (PySCF's choice of the blocks). P = Pa + Pb in every case.
    std::string reference = "RHF";
    int multiplicity = 1;
    int n_alpha = 0, n_beta = 0;
    Matrix Cb;
    std::vector<double> orbital_energies_b;
    Matrix Pa, Pb;                      // alpha and beta densities (open shells; RHF: P/2 each)
    Matrix Fa, Fb;                      // alpha and beta Fock matrices (AO) at convergence (open shells)
    double s2 = 0.0;                    // <S^2> of the determinant
    double s2_exact = 0.0;              // S(S+1)
    // 29.0: the switch to the quadratically convergent SCF (run_scf). switch_iteration: the number of ordinary iterations
    // before it (0: no switch); switch_reason: "stall" or "limit"; QC continued from the orbitals of iteration
    // start_iteration with the energy start_energy. iterations, history and the times count the ordinary and the QC steps.
    int switch_iteration = 0;
    std::string switch_reason;
    int start_iteration = 0;
    double start_energy = 0.0;
    std::string algorithm = "diis";  // of the options
    int qc_steps = 0;                // steps of the quadratically convergent SCF
    std::string qc_failure;          // why it ended without convergence, else empty
    int fock_builds = 0;             // J/K builds of all steps
    // 29.0: false if an empty orbital lies below an occupied one (possible for a solution of QC with RHF or ROHF; ROHF: in
    // the order closed, open, empty of the effective Fock matrix). The occupied orbitals come first in every case.
    bool aufbau = true;
    // 29.0: when the SCF ended without convergence and RHFOptions::stall_window was set: whether it stalled, and the occupied
    // orbitals from which QC continues: those of the iteration with the lowest energy, or of the last one if its energy is
    // within 1e-6 E_h of the lowest.
    bool stalled = false;
    Matrix start_C, start_Cb;
    bool open_shell() const { return reference != "RHF"; }
    // The beta orbitals: Cb for UHF, C otherwise.
    const Matrix& beta_orbitals() const { return Cb.rows() ? Cb : C; }
    const std::vector<double>& beta_orbital_energies() const {
        return orbital_energies_b.empty() ? orbital_energies : orbital_energies_b;
    }
};

// 29.0: the energies of the highest occupied and of the lowest empty orbital of a set whose first n_occupied orbitals are
// occupied (1 <= n_occupied < size). They are orbitals n_occupied and n_occupied + 1 unless RHFResult::aufbau is false.
double homo_energy(const std::vector<double>& orbital_energies, int n_occupied);
double lumo_energy(const std::vector<double>& orbital_energies, int n_occupied);

// Progress callback: called after each SCF iteration (may be empty).
using RHFProgress = std::function<void(const RHFIteration&)>;

// 28.0 (batch B7, OI-31): the FockBuilder of an SCF, kept for the stability analysis that follows it, so that the
// analysis and the SCFs of its steps do not compute the two-electron integrals again. The SCF routines take an
// optional FockSlot*:
//   nullptr      the SCF builds its own builder and frees it on return (as before);
//   empty slot   the SCF builds its builder into the slot and leaves it to the caller, who frees it (reset())
//                before any later step that builds one of its own, so that at most one copy of the stored
//                integrals exists at a time;
//   filled slot  the SCF uses that builder if it is compatible() with the basis set and the options (else, and
//                in that case only, it builds its own, as before).
// They also take an optional `shared` builder that the caller keeps (not owned; used if compatible, before the
// slot): the SCFs of the steps of the stability analysis (scf_stability.cpp).
// The SCF itself is unchanged: a FockBuilder holds no state that a build changes (build and build_jk are const).
using FockSlot = std::unique_ptr<FockBuilder>;

// Throws std::runtime_error for impossible input (e.g. odd electron count).
// Non-convergence is reported through RHFResult::converged.
RHFResult run_rhf(const Molecule& mol, const BasisSet& basis, const RHFOptions& options,
                  const RHFProgress& progress = RHFProgress(), FockSlot* fock = nullptr,
                  const FockBuilder* shared = nullptr);

// 15.0: unrestricted Hartree-Fock (Pople-Nesbet equations; DIIS on both Fock matrices with one
// set of coefficients) and restricted open-shell Hartree-Fock (one set of orbitals; the Roothaan
// effective Fock matrix with PySCF's blocks: (F_a + F_b)/2 in the closed-closed, open-open,
// virtual-virtual and closed-virtual blocks, F_b closed-open, F_a open-virtual). Both start from
// the SAD density split evenly into alpha and beta, from given orbitals, or from the core
// Hamiltonian, and report <S^2>. Throws for impossible electron counts and multiplicities.
RHFResult run_uhf(const Molecule& mol, const BasisSet& basis, const RHFOptions& options,
                  const RHFProgress& progress = RHFProgress(), FockSlot* fock = nullptr,
                  const FockBuilder* shared = nullptr);
RHFResult run_rohf(const Molecule& mol, const BasisSet& basis, const RHFOptions& options,
                   const RHFProgress& progress = RHFProgress(), FockSlot* fock = nullptr,
                   const FockBuilder* shared = nullptr);
// RHF, UHF or ROHF according to options.reference. 29.0: with options.fallback = "qc" (default) the ordinary SCF ends after
// min(32, max_iter) iterations, or before if it stalls (scf_convergence.h), and the quadratically convergent SCF (scf_qc.h)
// continues from the best orbitals found so far. An SCF that converges before is unchanged. This takes the place of the
// second attempt with a level shift of 28.0 (UHF and ROHF).
RHFResult run_scf(const Molecule& mol, const BasisSet& basis, const RHFOptions& options,
                  const RHFProgress& progress = RHFProgress(), FockSlot* fock = nullptr,
                  const FockBuilder* shared = nullptr);
// The builder an SCF works with: `shared` if compatible; else the builder in *slot if compatible; else a new one,
// put into *slot if slot is given (the caller keeps it), else into `local`. Sets *built to whether a new one was built.
const FockBuilder& scf_fock_builder(const BasisSet& basis, const RHFOptions& options, FockSlot* slot,
                                    const FockBuilder* shared, FockSlot& local, bool* built = nullptr);
// 29.0: the text of the output file about the algorithm, the switch to QC and a solution in which an empty orbital lies
// below an occupied one ("" for an SCF that converged with DIIS).
std::string scf_algorithm_note(const RHFResult& r);
// 29.0: the warnings of an SCF for output, JSON and app: no convergence, an empty orbital below an occupied one.
std::vector<std::string> scf_warnings(const RHFResult& r);
// 29.0: why the SCF did not converge, e.g. "in 32 iterations with DIIS and 100 steps of the quadratically convergent SCF".
std::string scf_failure_text(const RHFResult& r);
// 29.0: "diis", "ediis" or "qc", and "qc" or "none", for any accepted spelling; "" if unknown.
std::string canonical_scf_algorithm(const std::string& text);
std::string canonical_scf_fallback(const std::string& text);

// Numbers of alpha and beta electrons for `electrons` and the multiplicity 2S + 1; throws with an
// explanation if they do not fit (e.g. an even number of electrons in a doublet).
std::pair<int, int> alpha_beta_electrons(int electrons, int multiplicity);
// The superposition of atomic densities of the molecule (the SAD guess of the SCF), total density.
Matrix sad_guess_density(const Molecule& mol, const BasisSet& basis, int threads, double memory_mb);
// Canonical name of a reference ("RHF", "UHF", "ROHF") for any spelling, or "".
std::string canonical_reference_name(const std::string& name);

}  // namespace psilab
