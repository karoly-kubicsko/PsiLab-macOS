// 28.0: stability analysis of a converged SCF solution (review of 27.0, R-16).
//
// The SCF stops at any stationary point of the energy. Whether the solution is a minimum is decided
// by the lowest eigenvalue of the orbital Hessian, the second derivative of the energy with respect
// to real orbital rotations C' = C exp(kappa) (Seeger and Pople, J. Chem. Phys. 66 (1977) 3045;
// Bauernschmitt and Ahlrichs, J. Chem. Phys. 104 (1996) 9047). The kinds analysed:
//   RHF -> RHF    one spatial rotation for both spins (the singlet matrix, 4 (A + B))
//   RHF -> UHF    opposite rotations of the alpha and the beta orbitals (the triplet matrix, 4 (A + B))
//   UHF -> UHF    independent alpha and beta rotations (2 (A + B))
//   ROHF -> ROHF  closed-open, closed-virtual and open-virtual rotations of the one set of orbitals
//   ROHF -> UHF   the UHF Hessian at the ROHF determinant (curvature of the UHF energy there)
// The eigenvalues are in E_h. RHF -> RHF, UHF -> UHF and ROHF -> ROHF equal PySCF's
// stability eigenvalues; PySCF reports (A + B) for RHF -> UHF, a quarter of the value here; PySCF
// has no ROHF -> UHF analysis. Only Hessian-vector products are formed (one J/K build per Davidson
// iteration, shared by the kinds of the reference), never the Hessian itself.
//
// A negative eigenvalue (below -1e-5 E_h) means that a lower solution exists. scf_stability()
// rotates the orbitals along the eigenvector, converges the SCF again and repeats (internal
// instabilities first, then RHF -> UHF or ROHF -> UHF), so that the energy lowering is known.
// Mode "check" reports it and keeps the solution; mode "follow" replaces the solution by the
// lowest one found (an RHF or ROHF calculation then continues as UHF if the instability was of
// that kind).
#pragma once

#include <string>
#include <vector>

#include "psilab/basis.h"
#include "psilab/linalg.h"
#include "psilab/molecule.h"
#include "psilab/rhf.h"

namespace psilab {

// The threshold below which an eigenvalue counts as an instability (E_h), as in PySCF.
constexpr double kStabilityThreshold = -1.0e-5;

struct StabilityEigenvalue {
    std::string kind;          // "RHF -> RHF", "RHF -> UHF", "UHF -> UHF", "ROHF -> ROHF", "ROHF -> UHF"
    double eigenvalue = 0.0;   // lowest eigenvalue of the orbital Hessian (E_h)
    bool converged = true;     // Davidson residual below its threshold
    int iterations = 0;
    int parameters = 0;        // number of rotation parameters
    bool unstable = false;     // eigenvalue < kStabilityThreshold
    bool internal = true;      // the same kind of determinant (RHF -> RHF, UHF -> UHF, ROHF -> ROHF)
    Matrix kappa_a, kappa_b;   // the eigenvector as antisymmetric MO rotations of the alpha and beta orbitals
};

struct StabilityAnalysis {
    std::string reference;     // of the analysed solution
    double energy = 0.0;
    std::vector<StabilityEigenvalue> eigenvalues;
    int hessian_products = 0;  // Hessian-vector products (each one trial density pair)
    double seconds = 0.0;
    // 28.0 (batch B7, OI-31): whether the analysis used a FockBuilder it was given (that of the SCF of the solution,
    // or the one shared by the analyses of scf_stability()) instead of building one; integral_seconds is the setup
    // time (Schwarz bounds and, with stored integrals, the two-electron integrals) of a builder of its own, 0 if
    // reused. Not part of the output text or the JSON.
    bool reused_builder = false;
    double integral_seconds = 0.0;
    bool stable() const {
        for (const auto& e : eigenvalues)
            if (e.unstable) return false;
        return true;
    }
};

// One step of following an instability: rotate, converge the SCF again.
struct StabilityStep {
    std::string kind;
    double eigenvalue = 0.0;
    std::string reference_before, reference_after;
    double energy_before = 0.0, energy_after = 0.0;
    bool converged = false;
    bool lowered = false;      // converged and lower than before
    int iterations = 0;        // SCF iterations (of both signs)
    // 28.0 (batch B2): the SCF is converged from both signs of the eigenvector and the lower solution kept
    int sign = 1;              // +1: C exp(+kappa) (the eigenvector with its largest element positive), -1: C exp(-kappa)
    bool other_ran = false;    // the SCF of the other sign ran (it did not throw)
    double energy_other = 0.0;
    bool converged_other = false;
    // 29.0: the ordinary iterations after which the SCF of the kept and of the other sign switched to the quadratically
    // convergent SCF (0: no switch)
    int switch_iteration = 0, switch_iteration_other = 0;
};

struct SCFStability {
    std::string mode;                       // "check" or "follow"
    std::vector<StabilityAnalysis> analyses;  // [0]: the solution as converged; then after each accepted step
    std::vector<StabilityStep> steps;
    bool stable = true;                     // the solution as converged
    bool lower_found = false;               // a lower converged solution was found
    bool followed = false;                  // mode follow and the solution was replaced
    bool final_stable = true;               // the lowest solution found passes every check
    std::string initial_reference, lowest_reference;
    double initial_energy = 0.0, lowest_energy = 0.0;
    double seconds = 0.0;
    int hessian_products = 0;
    int scf_iterations = 0;                 // of the re-converged SCFs
    // 28.0 (batch B7, OI-31): FockBuilders constructed by the analyses and the SCFs of the steps (0 when they all
    // reuse the builder of the SCF of the solution). Not part of the output text or the JSON.
    int fock_builds = 0;
    std::vector<std::string> warnings;
    std::string text;                       // block for the output file (4-space indent)
};

// "check", "follow" or "off" for any accepted spelling (also yes/no, on); "" if unknown.
std::string canonical_stability_mode(const std::string& text);

// The lowest Hessian eigenvalue of every kind that applies to the reference of `scf`. 28.0 (batch B7, OI-31): `fock`, if
// given and compatible with `basis` and `options` (FockBuilder::compatible), is used for the Fock and the Hessian-vector
// builds instead of a builder of the analysis's own (with stored integrals: no two-electron integral is computed again);
// the results are the same.
StabilityAnalysis analyze_scf_stability(const Molecule& mol, const BasisSet& basis, const RHFResult& scf,
                                        const RHFOptions& options, const FockBuilder* fock = nullptr);

// Analysis and, if unstable, the search for the lower solution (up to `max_steps` steps). Mode
// "follow" replaces `scf` by the lowest solution found; mode "check" leaves it unchanged. `options`
// are those of the SCF of `scf` (thresholds, threads, memory, field, multiplicity). 28.0 (batch B7, OI-31): `fock`, the
// FockBuilder of the SCF of `scf` (run_scf with a FockSlot), is used by every analysis and every SCF of the steps; without
// it (or if it is not compatible) one builder is built at the start, shared by them and freed on return. The caller
// keeps `fock` and frees it afterwards.
SCFStability scf_stability(const Molecule& mol, const BasisSet& basis, RHFResult& scf, const RHFOptions& options,
                           const std::string& mode, int max_steps = 4, const FockBuilder* fock = nullptr);

}  // namespace psilab
