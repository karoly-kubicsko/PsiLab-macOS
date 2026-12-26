// Energies and nuclear gradients at arbitrary Cartesian geometries for every method of
// ΨLab (5.0): the building block of geometry optimisations and numerical Hessians.
//
// Analytic gradients: RHF (derivative integrals, energy-weighted density, exact term for
// removed near-linear dependencies); CCSD and CCSD(T) (Lambda equations, relaxed densities,
// Z-vector); Full-CI (relaxed densities); 15.0: MPn, CI, QCI and open-shell references; 29.0: every
// method. The correlated methods use central differences of energies along (symmetry-adapted)
// internal coordinates when near-linear dependencies were removed or the analytic gradient does
// not fit into memory; the result says which was used and why.
#pragma once

#include <array>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "psilab/basis.h"
#include "psilab/cc.h"
#include "psilab/cc_gradient.h"
#include "psilab/ci.h"
#include "psilab/correlated_gradient.h"
#include "psilab/full_ci.h"
#include "psilab/molecule.h"
#include "psilab/rhf.h"
#include "psilab/scf_stability.h"
#include "psilab/so_methods.h"

namespace psilab {

struct ElectronicOptions {
    int threads = 0;                 // 0: all cores
    double memory_mb = 1024.0;       // AO two-electron integrals kept in memory up to this size
    double fci_memory_mb = 4096.0;   // memory limit of Full-CI, coupled cluster and correlated gradients
    int scf_max_iter = 100;
    double scf_energy_tol = 1.0e-10;
    double scf_gradient_tol = 1.0e-9;
    double lindep_tol = 1.0e-7;
    int cc_max_iter = 150;
    double cc_amplitude_tol = 1.0e-9;
    double cc_energy_tol = 1.0e-10;
    double fci_residual_tol = 1.0e-8;
    double numerical_step = 0.005;   // bohr (stretches) and rad (bends) of numerical gradients
    std::array<double, 3> field{0.0, 0.0, 0.0};  // uniform electric field (a.u.), energies only
    // 15.0: the reference determinant ("RHF", "UHF", "ROHF"; effective, see effective_reference)
    // and the spin multiplicity of the molecule
    std::string reference = "RHF";
    int multiplicity = 1;
    // 28.0 (R-16): the stability analysis after the SCF of run_single_point, "off" (default here: the
    // displaced geometries of numerical derivatives and the steps of optimisations), "check" or
    // "follow"; the jobs set it for the calculations whose energies they report.
    std::string scf_stability = "off";
    FCISettings full_ci;  // 29.0: code and representation of Full-CI (full_ci.h)
    // 29.0: RHFOptions::algorithm, fallback and keep_occupation (rhf.h)
    std::string scf_algorithm = kDefaultScfAlgorithm;
    std::string scf_fallback = "qc";
    bool scf_keep_occupation = false;
    // 29.0: follows every SCF of run_single_point and run_gradient at the displaced geometries of finite differences
    class SCFWatch* scf_watch = nullptr;
};

// 29.0: follows the SCF calculations of the displaced geometries of finite differences, which print nothing: how many
// switched to the quadratically convergent SCF, and whether one ended in another solution than the calculation at the
// geometry itself, which makes the derivatives meaningless. An example is a linear molecule with one hole in a pair of pi
// orbitals: the hole turns at a bent geometry, almost without a change of the energy.
class SCFWatch {
public:
    // the smallest singular value of the overlap of the occupied orbitals below which a solution is another one. The
    // displacements (0.005 bohr) change the orbitals of the same solution much less: above 0.9999 for ordinary molecules,
    // 0.993 for NO2 with UHF/6-31G*, which is close to an instability.
    static constexpr double kSameSolution = 0.98;

    SCFWatch(const RHFResult& reference, std::string what) : reference_(reference), what_(std::move(what)) {}
    void at(const std::string& where) { where_ = where; }  // the displacement of the next SCF
    double overlap(const RHFResult& scf) const;            // that singular value; 1 if it cannot be computed
    // the SCF of a displaced geometry; `repeated`: it left the solution and was repeated with DIIS alone, which kept it
    void check(const RHFResult& scf, bool repeated = false);
    std::vector<std::string> warnings() const;  // empty if nothing of this happened

private:
    const RHFResult& reference_;
    std::string what_, where_;
    int count_ = 0, switched_ = 0, repeated_ = 0, other_ = 0;
    std::string first_switch_, first_other_;
};

// Callbacks for progress and for the text output (each may be empty).
struct ElectronicCallbacks {
    RHFProgress scf;
    CCProgress cc;
    FCIProgress fci;
    LambdaProgress lambda;
    CPHFCallback cphf;                               // Z-vector / CPHF iterations
    std::function<void(const std::string&)> note;    // one line of text (e.g. a numerical step)
};

// Energy of one method at one geometry.
struct SinglePoint {
    Molecule molecule;
    std::string method;           // canonical: RHF, CCSD, CCSD(T), CCSDT, CCSDTQ, FCI
    double energy = 0.0;          // total energy of the method (E_h)
    RHFResult rhf;
    std::optional<CCResult> cc;
    std::optional<FCIResultGeneral> fci;
    std::optional<SOResult> so;   // 15.0: MPn, CI, QCI and open-shell coupled cluster
    std::string reference = "RHF";  // 15.0: the SCF reference of the calculation
    std::optional<SCFStability> stability;  // 28.0: the stability analysis (ElectronicOptions::scf_stability)
    std::vector<std::string> warnings;
    bool converged = false;       // SCF and the correlated method
    double seconds = 0.0;
};

struct GradientResult {
    SinglePoint point;            // the calculation at the geometry itself
    std::vector<double> gradient; // 3 n_atoms (E_h/bohr)
    bool analytic = false;
    std::string description;      // how it was computed (for the output and the UI)
    std::string numerical_reason; // why numerical (empty if analytic)
    int energy_evaluations = 0;   // numerical: energies computed (besides the reference)
    std::vector<std::string> internal_coordinates;  // numerical: the coordinates displaced
    std::array<double, 3> dipole{};  // e bohr: SCF dipole (RHF) or relaxed (correlated, analytic)
    bool has_dipole = false;
    std::optional<RHFGradientResult> rhf_gradient;
    std::optional<CorrelatedGradientResult> correlated;
    std::optional<SOResult> amplitudes;  // 29.0: closed-shell CCSDT and CCSDTQ, for the Hessian; the result is point.cc
    bool lambda_converged = false;
    int lambda_iterations = 0;
    double lambda_residual = 0.0;
    std::vector<double> l1, l2;   // 10.0: the CCSD / CCSD(T) multipliers (for the analytic Hessian)
    double seconds = 0.0;
};

// True for the methods with an analytic gradient: RHF, CCSD, CCSD(T), FCI; 15.0: every method of the
// spin-orbital engine (MP2-MP5, CI, QCI, coupled cluster on RHF and UHF references), the SCF of every
// reference. `reference` "" means a closed-shell RHF reference.
bool analytic_gradient_method(const std::string& canonical_method, const std::string& reference = "RHF");

// 15.0: whether the spin-orbital engine computes the method on this reference (all MPn, CI, QCI;
// coupled cluster on open-shell references and CCSDT/CCSDTQ where the general-order closed-shell
// engine is not used).
bool uses_so_engine(const std::string& canonical_method, const std::string& reference);

// Memory (bytes) of an analytic gradient of `method`, or 0 for RHF.
double analytic_gradient_bytes(const std::string& canonical_method, int n_occupied, int n_mo, int n_basis);

// `guess_orbitals`: starting orbitals of the SCF (e.g. those of a nearby geometry); 28.0:
// `guess_orbitals_b`, the starting beta orbitals of a UHF calculation (RHFResult::Cb of the earlier
// one). Without them a UHF restart takes the alpha orbitals for both spins and can converge to an
// excited UHF solution (review of 27.0, R-01). An empty matrix counts as none.
SinglePoint run_single_point(const Molecule& mol, const BasisSet& basis, const std::string& method,
                             const ElectronicOptions& options, const Matrix* guess_orbitals = nullptr,
                             const ElectronicCallbacks& callbacks = ElectronicCallbacks(),
                             const Matrix* guess_orbitals_b = nullptr);

// 28.0 (R-16): the stability analysis ("check") of the converged SCF of a calculation that was run without
// it (the last step of an optimisation, the reference point of a Hessian): sets sp.stability and adds its
// warnings to sp.warnings; the results are not changed. Does nothing if the SCF did not converge or the
// point has been analysed. `basis` is the basis set at sp.molecule.
void check_scf_stability(SinglePoint& sp, const BasisSet& basis, const ElectronicOptions& options);

// `force_numerical`: central differences of energies even where an analytic gradient exists
// (tests and comparisons). The displaced calculations of a numerical gradient start from the
// alpha and beta orbitals of the calculation at `mol`.
GradientResult run_gradient(const Molecule& mol, const BasisSet& basis, const std::string& method,
                            const ElectronicOptions& options, const Matrix* guess_orbitals = nullptr,
                            const ElectronicCallbacks& callbacks = ElectronicCallbacks(), bool force_numerical = false,
                            const Matrix* guess_orbitals_b = nullptr);

// Natural internal coordinates of the molecules of ΨLab: a diatomic has R; H2O (atom 0 = O)
// has R(O-H1), R(O-H2) and the angle H1-O-H2; H2O2 (atoms O1, O2, H3, H4) has R(O1-O2),
// R(O1-H3), R(O2-H4), A(O2-O1-H3), A(O1-O2-H4) and the dihedral D(H3-O1-O2-H4); NH3 (atoms N1,
// H2, H3, H4) has R(N1-H2), R(N1-H3), R(N1-H4), A(H2-N1-H3), A(H2-N1-H4) and the improper
// torsion D(H4-N1-H2-H3) (a Z-matrix; 180 degrees at the planar geometry) (7.0).
// values() in bohr and rad.
struct SimpleInternals {
    std::vector<std::string> names;
    std::vector<double> values;
    std::vector<std::vector<double>> B;  // Wilson B matrix rows (dq/dx), 3 n_atoms columns
};
SimpleInternals simple_internals(const Molecule& mol);

// 9.0: numerical derivatives of custom molecules with three or more atoms use Cartesian
// directions instead of the Z-matrix coordinates above (their atoms may come in any order).
bool uses_cartesian_displacements(const Molecule& mol);
// Orthonormal Cartesian directions (3 n_atoms components each) that span the complement of the
// three translations and the rigid rotations about the centroid: 3N - 6 directions, 3N - 5 for a
// linear molecule (*linear). Energies and gradients are invariant along the translations and
// rotations, so central differences along these directions give the whole gradient (2(3N - 6)
// energies) and the whole Hessian at a stationary point (2(3N - 6) gradients).
std::vector<std::vector<double>> vibrational_directions(const Molecule& mol, bool* linear = nullptr);
// The translations (3) and rotations (2 or 3) as orthonormal Cartesian directions u, with the
// derivative of the dipole moment along each (translations change the dipole by charge times
// the shift, a rotation by theta about n through the centroid c by theta n x (mu - charge c))
// and, given the gradient g, the Hessian times u, which invariance fixes exactly: H u = 0 for a
// translation, and for the rotation about n, H (n x (x_a - c))_a = (n x g_a)_a.
struct RigidMotion {
    std::vector<std::vector<double>> directions;
    std::vector<std::array<double, 3>> dipole_derivatives;
    std::vector<std::vector<double>> hessian_times;  // with a gradient: H u for every direction
};
RigidMotion rigid_motions(const Molecule& mol, const std::array<double, 3>& dipole,
                          const std::vector<double>* gradient = nullptr);
// The geometry with the given internal-coordinate values (same orientation of the first bond).
Molecule geometry_from_internals(const Molecule& reference, const std::vector<double>& values);

}  // namespace psilab
