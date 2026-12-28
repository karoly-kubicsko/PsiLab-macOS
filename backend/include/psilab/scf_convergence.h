// 29.0: convergence of the SCF: EDIIS, its combination with DIIS, and the test for an SCF that stalls. Used by run_rhf
// (rhf.cpp), run_uhf and run_rohf (scf_open.cpp).
//
// EDIIS (K. N. Kudin, G. E. Scuseria, E. Cances, J. Chem. Phys. 116, 8255 (2002)): the next Fock matrix is sum_i c_i F_i,
// with the coefficients c_i >= 0, sum_i c_i = 1 that minimise
//     E(c) = sum_i c_i E_i - 1/4 sum_ij c_i c_j sum_s Tr[(F_i,s - F_j,s)(P_i,s - P_j,s)],
// the Hartree-Fock energy of the density sum_i c_i P_i (exact, because the energy is quadratic in the density). P_s are the
// densities of the two spins; with the total density P of a closed shell the sum over the spins is Tr[(F_i - F_j)(P_i - P_j)].
// The paper (Eq. 8) has the factor 1/2 for D = P/2.
//   UHF:  both Fock matrices with the same coefficients.
//   ROHF: the coefficients from the alpha and beta matrices (E(c) is exact for them, too), applied to the effective Fock
//         matrices; there is no proof that this lowers the energy.
//
// EDIIS + DIIS (A. J. Garza, G. E. Scuseria, J. Chem. Phys. 137, 054110 (2012), p. 054110-3, the default of Gaussian): with
// the error e, the largest element of the orbital gradient,
//     e > 0.1: EDIIS;  e < 1e-4: DIIS;  between: 10 e (EDIIS) + (1 - 10 e) (DIIS);  e more than 10 % above the smallest
//     error so far (and not below 1e-4): EDIIS.
// ΨLab takes the orbital gradient in the symmetric orthonormal basis (ediis_error); for RHF and ROHF this is twice the element of
// [F, D] of the paper.
#pragma once

#include <cstddef>
#include <vector>

#include "psilab/linalg.h"

namespace psilab {

// The limits of the automatic switch to the quadratically convergent SCF (run_scf): the ordinary SCF ends after
// kScfOrdinaryLimit iterations (the limit of Gaussian's SCF=XQC), or before if it stalls, that is if for kScfStallWindow
// iterations neither the energy fell below its lowest value by more than kScfStallEnergy nor the largest orbital-gradient
// element below its smallest value.
constexpr int kScfOrdinaryLimit = 32;
constexpr int kScfStallWindow = 15;
constexpr double kScfStallEnergy = 1.0e-6;  // E_h

constexpr double kEdiisAbove = 1.0e-1;   // the limits of Garza and Scuseria
constexpr double kDiisBelow = 1.0e-4;

// The coefficients c_i >= 0, sum_i c_i = 1 that minimise sum_i c_i E_i - 1/4 sum_ij c_i c_j B_ij: the stationary points in
// the interior of every face of the simplex are computed (the 2^m - 1 linear systems of Kudin et al., Eq. 16) and the
// lowest is taken, so that the global minimum is found. `value`: the minimum. m <= 12.
std::vector<double> ediis_coefficients(const std::vector<double>& E, const Matrix& B, double* value = nullptr);

// The weight of EDIIS in EDIIS + DIIS (0: DIIS alone, 1: EDIIS alone) for the error of the last iteration and the smallest
// error of the stored iterations.
double ediis_weight(double error, double smallest_error);

// The error for this weight: the largest element of the orbital gradient in the basis of the symmetric (Loewdin)
// orthonormalisation, S^-1/2. `gradient` is X'(FPS - SPF)X with X = U s^-1/2 (canonical orthogonalisation). The orientation of X
// is arbitrary where S has equal eigenvalues, so the largest element in that basis (the printed gradient) can depend on the last
// bits of the arithmetic, and the path of the SCF would depend on them too; S^-1/2 is unique.
double ediis_error(const Matrix& X, const Matrix& gradient);

// The stored iterations of EDIIS: energies, errors, spin densities and spin Fock matrices (one of each for a closed shell:
// the total density) and the matrices F that are combined.
class EdiisHistory {
public:
    explicit EdiisHistory(std::size_t size) : size_(size) {}
    void add(double energy, double error, std::vector<Matrix> densities, std::vector<Matrix> focks, std::vector<Matrix> combined);
    std::size_t count() const { return energies_.size(); }
    double smallest_error() const;
    // sum_i c_i F_i with the coefficients of EDIIS
    std::vector<Matrix> combine(std::vector<double>* coefficients = nullptr) const;
    const Matrix& B() const { return B_; }
    const std::vector<double>& energies() const { return energies_; }

private:
    std::size_t size_;
    std::vector<double> energies_, errors_;
    std::vector<std::vector<Matrix>> densities_, focks_, combined_;  // focks_ empty: the same as combined_
    Matrix B_;
};

// Whether the SCF stalls (see above). Iterations whose density has no orbitals (iteration 1 from the superposition of atomic
// densities in RHF and UHF: its energy can lie far below the converged one) are not counted.
class StallTest {
public:
    explicit StallTest(int window) : window_(window) {}
    // after iteration `iteration`: true if the last improvement is `window` iterations ago
    bool stalled(int iteration, double energy, double gradient, bool counts);

private:
    int window_, last_ = 1;
    double energy_ = 1.0e300, gradient_ = 1.0e300;
};

// The orbitals from which the quadratically convergent SCF continues: those of the last iteration if its energy is within
// kScfStallEnergy of the lowest one (an SCF close to convergence keeps its solution), else those of the lowest energy.
struct SCFStart {
    int iteration = 0;  // 0: none
    double energy = 0.0;
    Matrix a, b;        // occupied orbitals (b: UHF, the beta ones)
};
class SCFStartChoice {
public:
    void add(int iteration, double energy, const Matrix& a, const Matrix& b);
    SCFStart choose() const { return last_.iteration && last_.energy <= lowest_.energy + kScfStallEnergy ? last_ : lowest_; }

private:
    SCFStart lowest_, last_;
};

}  // namespace psilab
