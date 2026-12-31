// ΨLab 29.0: Full-CI after an SCF, for all job types: the point group, the representation of the state, the orbitals of the CI,
// and the choice of the code: CSFs of one representation (csf_ci.h, default) or determinants (ci.h).
#pragma once

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "psilab/abelian_symmetry.h"
#include "psilab/correlated_gradient.h"
#include "psilab/correlated_hessian.h"
#include "psilab/csf_ci.h"
#include "psilab/scf_stability.h"

namespace psilab {

struct FCISettings {
    std::string algorithm = "csf";  // fci_algorithm: "csf" or "determinants"
    std::string irrep = "auto";     // fci_irrep: a representation ("A1", "B1u", ...), or "auto": the lowest state of all
    // Set by the jobs: a group that all geometries of an optimisation or a scan keep (empty: the group of each geometry).
    std::shared_ptr<const AbelianGroup> group;
    bool determinants() const { return algorithm == "determinants"; }
    bool chosen() const { return irrep != "auto"; }
};
// "csf" or "determinants" ("" -> "csf"); "" if unknown. "auto" ("" -> "auto") or the name as given.
std::string canonical_fci_algorithm(const std::string& text);
std::string canonical_fci_irrep(const std::string& text);

// The spaces of a Full-CI at one geometry, known before the calculation.
struct FCISpace {
    AbelianGroup group;          // of the search: its operations hold within kApproximateSymmetry
    AbelianGroup exact;          // those that hold within kExactSymmetry: memory and time are estimated for this group
    std::vector<int> functions;  // basis functions in every representation of `exact`
    int irrep = -1;              // the representation asked for (in `exact`), or -1
    bool determinants = false;
};
// Throws std::runtime_error with the list of the representations if the molecule does not have the one asked for, or if the
// geometry is not exactly symmetric then (see symmetric_geometry()).
FCISpace fci_space(const Molecule& mol, const BasisSet& basis, const FCISettings& settings, const std::array<double, 3>& field = {});
// With a chosen representation, or a fixed group: the geometry with every atom at the average of its images; `shift`: the
// largest displacement (bohr). Otherwise the geometry itself.
Molecule symmetric_geometry(const Molecule& mol, const FCISettings& settings, double* shift = nullptr);
// The group that all geometries of a job have, from its first one: the Abelian point group, for a relaxed scan ("B 1 2", "A 2 1 3",
// "D 3 1 2 4"; "": no scan) that of a geometry with another value of the coordinate. `kept`: the job keeps a group (a chosen
// representation, symmetric_step()): then also the operations that leave the scanned coordinate as it is, if they are more.
void fix_group(FCISettings& settings, const Molecule& mol, const std::string& scan_coordinate, bool kept);
// The next geometry `to` of an optimisation after `from`: with a fixed group only the totally symmetric part of the step, and
// exactly symmetric; otherwise only the rounding errors of the step (up to 1e-6 bohr) are removed, so that the Full-CI keeps
// its representations.
Molecule symmetric_step(const Molecule& from, const Molecule& to, const FCISettings& settings);
// "D2h (z through ...)": the group and its representations, for messages: "D2h: Ag, B1g, ..."
std::string list_irreps(const AbelianGroup& group);
// "representations (fci_irrep) of C2v: A1, A2, B1, B2": what a calculation can choose, for the estimate
std::string fci_choices_text(const std::string& group, const std::vector<std::string>& irreps);

// The displaced geometry of numerical derivatives with the largest representation (they have less symmetry than the
// molecule; the lowest state is computed there, see settings_for_displacements()). Diatomic molecules keep their group.
FCISpace displaced_fci_space(const Molecule& mol, const BasisSet& basis, const FCISettings& settings, int n_alpha, int n_beta);

// Size, memory and time (estimate_csf or estimate_fci) with the reason of a refusal.
FCISize estimate_full_ci(const FCISpace& space, int n_basis, int n_alpha, int n_beta, int threads, double memory_limit_mb,
                         double eri_pass_seconds);
// Memory (bytes) of the analytic gradient and Hessian.
double full_ci_gradient_bytes(const FCISpace& space, const std::string& reference, int n_alpha, int n_beta, int n_mo, int n_basis);
double full_ci_hessian_bytes(const FCISpace& space, const std::string& reference, int n_alpha, int n_beta, int n_mo, int n_basis,
                             int n_atoms);

// A Full-CI state with all that its derivatives need.
struct FullCI {
    FCIResultGeneral result;     // natural orbitals: in the SCF orbitals
    RHFResult scf;               // the SCF; CSF code: C holds the orbitals of the CI, orbital_energies their energies
    MOIntegrals mo;              // in these orbitals
    Matrix rotation;             // the SCF orbitals in those of the CI, if the closed-shell derivative code needs the former,
    std::vector<double> canonical_energies;  // and their energies
    CSFState state;              // CSF code
    AbelianGroup group;          // of the state
};
// `derivatives`: gradient or Hessian follow (the vector is kept, and an approximate group is not enough).
FullCI run_full_ci(const Molecule& mol, const BasisSet& basis, const RHFResult& scf, const FCISettings& settings,
                   const FCIOptions& options, const std::array<double, 3>& field = {}, bool derivatives = false,
                   const FCIProgress& progress = FCIProgress());
// The lowest total energy of a determinant with the M_S of the Full-CI that is known: of the SCF, or of a solution that its stability
// analysis found. The lowest energy of this M_S cannot lie above it (FCIOptions::known_energy).
double known_determinant_energy(const RHFResult& scf, const std::optional<SCFStability>& stability);
// Warnings about the state found: a search for lower states that did not end, or an energy above that of a known determinant.
std::vector<std::string> full_ci_warnings(const FCIResultGeneral& result, const RHFResult& scf, const std::optional<SCFStability>& stability);
// Numerical derivatives: displaced geometries (and electric fields) have less symmetry, so they are possible for the lowest
// state only. The settings for them: those given, or, with a chosen representation, "auto" if the state chosen (its energy:
// `energy`) is the lowest of all; otherwise a std::runtime_error. `symmetry_kept`: the displacements keep the group.
FCISettings settings_for_displacements(const Molecule& mol, const BasisSet& basis, const RHFResult& scf, const FCISettings& settings,
                                       const FCIOptions& options, double energy, bool symmetry_kept);
// Why a state has no second derivatives (CorrelatedHessianResult::degenerate; `higher`: ...::higher).
std::string degenerate_state_text(const FCIResultGeneral& state, bool higher);
CorrelatedGradientResult full_ci_gradient(const Molecule& mol, const BasisSet& basis, FullCI& ci, int threads, double memory_mb,
                                          const CPHFCallback& progress = CPHFCallback());
CorrelatedHessianResult full_ci_hessian(const Molecule& mol, const BasisSet& basis, FullCI& ci, int threads, double memory_mb,
                                        double fci_memory_mb, bool dipoles);

}  // namespace psilab
