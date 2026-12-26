// 29.0: the quadratically convergent SCF (QC) for RHF, UHF and ROHF: minimisation of the Hartree-Fock energy with respect to
// orbital rotations C' = C exp(kappa).
//
// The scheme follows Gaussian's description of SCF=QC (https://gaussian.com/scf/, which names G. B. Bacskay, Chem. Phys. 61,
// 385 (1981) as the source of the method): linear searches when far from convergence, Newton-Raphson steps when close, and a
// shorter step when the energy goes up. Gaussian has no QC for ROHF.
//   far     the largest orbital-gradient element is above kQCFar: linear search along x = -g / |d|, d the orbital-energy
//           differences 2 (F_aa - F_ii) (at least 0.2 E_h); the energies and slopes at two points give the third (cubic).
//   close   H x = -g, solved by conjugate gradients with the preconditioner |d| and the products of orbital_hessian.h until the
//           residual is below min(0.1, sqrt|g|) of its start, or below a tenth of the threshold of the gradient. No element of x exceeds a limit (0.5 at first), which grows and
//           shrinks with the quality of the quadratic model; along a direction of negative curvature x goes to the limit.
//   energy  the change E(P') - E(P) = 1/2 sum_s Tr[(P'_s - P_s)(F'_s + F_s)] is exact for Hartree-Fock and has no difference of two
//           large numbers. A step that raises the energy by more than the rounding error is shortened.
//   exchange  an occupied orbital that lies above an empty one is exchanged with it if that lowers the energy: at the start (after
//           a switch from the ordinary SCF) and after convergence. For UHF the exchange always lowers the energy (V. Bach,
//           E. H. Lieb, M. Loss, J. P. Solovej, Phys. Rev. Lett. 72, 2981 (1994)). If the alpha and the beta orbitals are the
//           same (UHF singlets), both spins are exchanged.
// The thresholds are those of the ordinary SCF, with the same orbital gradient.
#pragma once

#include <string>
#include <vector>

#include "psilab/linalg.h"
#include "psilab/rhf.h"

namespace psilab {

constexpr int kQCMaxSteps = 100;
constexpr double kQCFar = 0.1;  // largest orbital-gradient element (as printed) above which the linear searches are used
constexpr double kQCValley = 1.0e-3;  // below it a Newton step that raises the energy is first relaxed before it is shortened

struct QCProblem {
    std::string reference = "RHF";
    int n_alpha = 0, n_beta = 0;
    const Matrix* S = nullptr;      // overlap
    const Matrix* H = nullptr;      // core Hamiltonian
    const Matrix* X = nullptr;      // orthonormal basis (n_basis x n_mo)
    const FockBuilder* fock = nullptr;
    double nuclear_repulsion = 0.0;
    double energy_tol = 1.0e-10, gradient_tol = 1.0e-7;
    int max_steps = kQCMaxSteps;
    int first_iteration = 1;        // number of the first line in the history
    double start_energy = 0.0;      // energy of the starting orbitals if they have been listed already
    bool list_start = true;         // whether the starting orbitals get a line of their own ("QC, start")
    bool exchange_at_start = false;
    std::string note;               // printed before the first line
};

struct QCResult {
    bool converged = false;
    std::string failure;            // why not
    int steps = 0;
    int fock_builds = 0;
    double electronic_energy = 0.0;
    Matrix C, Cb;                   // canonical within the occupied and the empty orbitals (ROHF: closed, open, empty)
    std::vector<double> orbital_energies, orbital_energies_b;
    Matrix Pa, Pb, Fa, Fb;          // AO; RHF: Pa = Pb = P/2, Fa = Fb = F
    bool aufbau = true;             // no empty orbital below an occupied one
    std::vector<RHFIteration> history;
};

// Minimises the energy from the given occupied orbitals (AO x occupied; ROHF: `a` with the closed ones first, `b` not used;
// RHF: `b` not used).
QCResult minimise_orbitals(const QCProblem& problem, const Matrix& a, const Matrix& b, const RHFProgress& progress = RHFProgress());

// The orbital gradient and the Hessian of the minimisation at given orbitals, for the tests: the gradient with respect to the
// parameters of the rotations (rhf_rotations, uhf_rotations, rohf_rotations of orbital_hessian.h).
struct QCDerivatives {
    double energy = 0.0;                      // electronic
    std::vector<double> gradient;
    std::vector<double> hessian_times_x;
    std::vector<double> energies_along_x;     // electronic energies of C exp(t x) for the given t
};
QCDerivatives qc_derivatives(const QCProblem& problem, const Matrix& a, const Matrix& b, const std::vector<double>& x,
                             const std::vector<double>& t);

}  // namespace psilab
