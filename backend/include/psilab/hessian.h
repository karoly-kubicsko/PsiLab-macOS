// Molecular Hessians for harmonic frequencies (ΨLab 5.0).
//
//  - RHF: analytic (second-derivative integrals and CPHF, rhf_derivatives.h), with the analytic
//    dipole derivatives; when near-linear dependencies were removed, numerical (below).
//  - correlated methods: analytic (10.0: CCSD, CCSD(T), Full-CI; 15.0: MPn, CI, QCI, open shells; 29.0: all).
//  - On request (hessian = numerical), or RHF with removed functions: central differences of analytic
//    gradients along internal coordinates; for H2O with C2v symmetry the symmetry-adapted
//    coordinates S1 (symmetric stretch), S2 (bend) and S3 (antisymmetric stretch), otherwise
//    R(O-H1), R(O-H2) and the angle; for diatomics R. Two gradients per coordinate. The
//    Cartesian Hessian is B' H_q B + sum_i g_q,i d2q_i/dx2 (exact also away from a stationary
//    point). The displaced geometries are aligned with the reference (Eckart frame, mass-weighted
//    superposition), so the relaxed dipole moments of the gradients give the dipole derivatives.
//  - Where the analytic gradient does not fit into memory either (until 28.0 always for closed-shell CCSDT and CCSDTQ):
//    central differences of energies: diatomics and bent H2O along the same coordinates (second derivatives, mixed terms
//    only where symmetry allows them; dipole moments by finite fields, mu = -dE/dF, at the displaced geometries), other
//    molecules by hessian_from_energies() (29.0).
#pragma once

#include <array>
#include <functional>
#include <string>
#include <vector>

#include "psilab/gradient.h"
#include "psilab/linalg.h"

namespace psilab {

struct HessianOptions {
    double step = 0.005;        // bohr / rad
    double field = 2.0e-4;      // a.u., finite-field dipoles (CCSDT, CCSDTQ)
    bool dipoles = true;        // IR intensities
    bool force_numerical = false;
    bool from_energies = false;  // numerical from energies even where analytic gradients exist (tests)
    // Energy and gradient already computed at this geometry (e.g. the last optimisation step),
    // used instead of computing them again; nullptr: computed here.
    const GradientResult* reference = nullptr;
    double response_tol = 1.0e-9;  // 10.0: residual of the response equations of the analytic correlated Hessians
    // 10.0: only the analytic correlated Hessian: if it is not possible, return an empty Hessian
    // (numerical_reason says why) instead of computing a numerical one (initial Hessians)
    bool analytic_only = false;
};

struct HessianResult {
    Matrix hessian;             // Cartesian, E_h/bohr^2
    bool analytic = false;
    std::string description;
    std::string numerical_reason;
    int gradient_evaluations = 0, energy_evaluations = 0;
    std::vector<std::string> coordinates;  // displaced (symmetry-adapted) coordinates
    bool has_dipole_derivatives = false;
    std::vector<std::array<double, 3>> dipole_derivatives;  // [3 n_atoms][xyz], e
    std::string dipole_description;
    std::array<double, 3> dipole{};
    bool has_dipole = false;
    GradientResult reference;   // energy and gradient at the geometry
    int cphf_iterations = 0;
    bool cphf_converged = true;
    double seconds = 0.0;
    std::vector<std::string> scf_warnings;  // 29.0: about the SCF at the displaced geometries (SCFWatch in gradient.h)
};

// Called before each displaced calculation: (index, total, text).
using DisplacementProgress = std::function<void(int, int, const std::string&)>;

HessianResult run_hessian(const Molecule& mol, const BasisSet& basis, const std::string& method,
                          const ElectronicOptions& electronic, const HessianOptions& options = HessianOptions(),
                          const ElectronicCallbacks& callbacks = ElectronicCallbacks(),
                          const Matrix* guess_orbitals = nullptr,
                          const DisplacementProgress& progress = DisplacementProgress(),
                          const Matrix* guess_orbitals_b = nullptr);  // 28.0: UHF beta orbitals, see run_gradient

// ΨLab 10.0: the methods with an analytic Hessian (RHF, FCI, CCSD, CCSD(T)), and the memory
// (bytes) of an analytic correlated Hessian (0 for RHF) for n_occupied, n_mo orbitals, n_basis
// functions and n_atoms atoms.
// 15.0: with the reference: the SCF of every reference; the spin-orbital engine's methods on RHF.
bool analytic_hessian_method(const std::string& canonical_method, const std::string& reference = "RHF");
double analytic_hessian_bytes(const std::string& canonical_method, int n_occupied, int n_mo, int n_basis, int n_atoms);
// 15.0: the same for any reference (UHF and ROHF: the open-shell Hessian of open_shell_correlated.h).
double analytic_hessian_bytes(const std::string& canonical_method, const std::string& reference, int n_alpha, int n_beta,
                              int n_mo, int n_basis, int n_atoms);

// 29.0: the memory (bytes) of an analytic Hessian from so_densities() and so_second_order() (method_choice.h):
// `method_bytes` for the vectors of the method and `amplitudes` for each response.
double lagrangian_hessian_bytes(double method_bytes, double amplitudes, bool closed_shell, int n_mo, int n_basis, int n_atoms);
// 29.0: the memory (MB) of the analytic Hessian with the code that run_hessian() uses for this memory limit.
double analytic_hessian_mb(const std::string& canonical_method, const std::string& reference, int n_alpha, int n_beta,
                           int n_mo, int n_basis, int n_atoms, double limit_mb);

// Number of gradient (analytic-gradient methods) or energy (CCSDT, CCSDTQ) evaluations of a
// numerical Hessian of this molecule, without the reference point (for the estimates).
struct NumericalHessianCost {
    int gradients = 0, energies = 0, field_energies = 0;
    std::vector<std::string> coordinates;
};
NumericalHessianCost numerical_hessian_cost(const Molecule& mol, bool analytic_gradients, bool dipoles);

// `moved` translated and rotated onto `reference` (mass-weighted least squares, Horn's
// quaternion method): the Eckart frame to first order.
Molecule align_to(const Molecule& reference, const Molecule& moved);

}  // namespace psilab
