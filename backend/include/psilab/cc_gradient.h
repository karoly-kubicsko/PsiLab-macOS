// Response densities of closed-shell CCSD and CCSD(T) for analytic gradients (ΨLab 5.0).
//
// Lambda equations: the closed-shell CCSD left-hand equations in the form of PySCF's
// ccsd_lambda (Stanton-Gauss intermediates), with the particle-particle ladder through the
// same LadderOperator as the amplitude equations (AO-driven: no (vv|vv) integrals stored).
// CCSD(T): the Lambda equations of the CCSD(T) Lagrangian get the (T) source terms, and
// the densities the (T) contributions, in the formulation where the triples denominators
// come from the full Fock matrix (so the Lagrangian is invariant to occupied-occupied and
// virtual-virtual rotations and only the occupied-virtual orbital response is needed).
// The one- and two-particle densities (spin-traced, all orbitals correlated) are returned in
// the packed form of correlated_gradient (E = sum D h + sum G (pq|rs) + V_nn).
#pragma once

#include <functional>
#include <vector>

#include "psilab/cc.h"
#include "psilab/correlated_gradient.h"

namespace psilab {

struct LambdaIteration {
    int iteration = 0;
    double residual = 0.0;  // largest |lambda_new - lambda|
};

struct CCDensityResult {
    CorrelatedDensity density;
    bool lambda_converged = false;
    int lambda_iterations = 0;
    double lambda_residual = 0.0;
    std::vector<LambdaIteration> history;
    std::vector<double> l1, l2;          // the converged multipliers [i][a], [i][j][a][b] (10.0)
    double lambda_seconds = 0.0, density_seconds = 0.0, triples_seconds = 0.0;
};

using LambdaProgress = std::function<void(const LambdaIteration&)>;

// t1, t2 from run_ccsd_closed_shell (converged tightly). `triples` adds the (T) terms.
CCDensityResult ccsd_densities(const CCIntegrals& ints, LadderOperator& ladder, const std::vector<double>& t1,
                               const std::vector<double>& t2, bool triples, const CCOptions& options,
                               const LambdaProgress& progress = LambdaProgress());

// ΨLab 10.0 (analytic Hessians, CCSD): the residual of the Lambda equations, R = n(l; t) - D l
// (n: the numerators of the Jacobi step, D: Fock-diagonal denominators of `ints`; zero at the
// solution). R is affine in l, linear in the integrals and a polynomial in t.
void ccsd_lambda_residual(const CCIntegrals& ints, LadderOperator& ladder, const std::vector<double>& t1,
                          const std::vector<double>& t2, const std::vector<double>& l1,
                          const std::vector<double>& l2, std::vector<double>& r1, std::vector<double>& r2,
                          int threads = 0);
// The CCSD Lagrangian densities (as ccsd_densities, without (T)) for any amplitudes and
// multipliers; linear in l, polynomial in t, independent of the integrals.
// `triples_ints`: with the (T) terms of the CCSD(T) Lagrangian for these integrals (canonical or
// not in the occupied-occupied and virtual-virtual blocks: the terms use the diagonal Fock
// elements, i.e. they are the derivatives at semicanonical orbitals); the (T) terms depend on
// t1, t2 and the integrals only.
CorrelatedDensity ccsd_lagrangian_densities(int o, int v, const std::vector<double>& t1, const std::vector<double>& t2,
                                            const std::vector<double>& l1, const std::vector<double>& l2,
                                            int threads = 0, const CCIntegrals* triples_ints = nullptr);

// Largest difference between the (T) Lambda sources and density terms on full o^3 v^3 arrays
// (PySCF's formulation) and the blocked implementation used (tests).
double compare_triples_implementations(const CCIntegrals& ints, const std::vector<double>& t1,
                                       const std::vector<double>& t2, int threads = 0);

// Memory (bytes) of ccsd_densities for o occupied and v virtual orbitals (with (T): the
// triples work arrays).
double ccsd_density_bytes(int o, int v, bool triples);

}  // namespace psilab
