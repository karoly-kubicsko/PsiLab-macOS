// ΨLab 29.0: correlated methods with any excitation rank, by strings (string_vectors.h): CI-n, QCI-n and CC-n with
// n = 2 ... 6 (CISD ... CISDTQ56, QCISD ... QCISDTQ56, CCSD ... CCSDTQ56) and MP2 ... MP6, for RHF, UHF and ROHF.
//
// The equations are those of the spin-orbital engine (so_methods.h), written with H x and with products of
// excitation operators instead of generated diagrams. H is normal ordered (<0|H|0> = 0), |0> is the reference.
//   CI-n    <m|H (1 + C)|0> = E c_m
//   CC-n    <m|e^(-T) H e^T|0> = 0: C = e^T|0> up to rank n + 2 from k C_k = sum_j j T_j C_(k-j), Z = H C, and R from
//           C R = Z, rank by rank; E = R_0
//   QCI-n   <m|[H, T]|0> + <m|H|0> + (quadratic terms) = 0. The quadratic term of rank p is (T1 T2)_C for p = 1,
//           (T2^2/2)_C for p = 2 and (T2 T_p)_C for p > 2 (Y. He, Z. He and D. Cremer, Chem. Phys. Lett. 317 (2000)
//           535, Eqs. (4)-(7), for every n). With H-, the part of H that lowers the excitation level by two:
//           (T2 T_p)_C = H- (T2 T_p) - T2 (H- T_p) - T_p <0|H- T2|0>.
//   MPn     e^(-T) H e^T|0> order by order, H0 = F_oo + F_vv, with the connected amplitudes that the energy needs:
//           E(m) = <0|V C(m-1)|0>, C(m) = sum_k (k/m) T(k) C(m-k). MP6 needs T1 ... T4 at most.
// Every expression is linear or bilinear in vectors and linear in H, so that the derivatives (multipliers, densities,
// amplitude responses, second-order terms) are computed exactly with the same operations (reverse and forward
// differentiation of the graph of operations). so_densities() and so_second_order() use them for a result of
// run_string_method(), so that all gradients and Hessians work with both codes.
//
// J. Olsen, J. Chem. Phys. 113 (2000) 7140; S. Hirata and R. J. Bartlett, Chem. Phys. Lett. 321 (2000) 216;
// M. Kallay and P. R. Surjan, J. Chem. Phys. 113 (2000) 1359.
#pragma once

#include <string>
#include <vector>

#include "psilab/cc.h"
#include "psilab/so_methods.h"

namespace psilab {

// The canonical names of the methods ("MP2" ... "MP6", "CISD" ... "CISDTQ56", "QCISD" ..., "CCSD" ...; no "(T)").
bool string_method(const std::string& canonical);
// Highest excitation rank of the amplitudes.
int string_method_max_rank(const std::string& canonical);

// Size of a calculation, from the lengths of the vectors and the work of the operations.
struct StringSize {
    double amplitudes = 0.0;                   // amplitudes stored (closed shells: C(I,J) and C(J,I) both)
    double determinants = 0.0;                 // in the longest vector
    double memory_bytes[3] = {0.0, 0.0, 0.0};  // of the energy, of the densities (gradient), of the responses (Hessian)
    double seconds[3] = {0.0, 0.0, 0.0};       // on one thread: energy; multipliers and densities; one perturbation
};
StringSize estimate_string_method(const std::string& method, const int nocc[2], const int nvir[2], bool closed_shell);

// With an RHF reference the vectors are symmetric in alpha and beta; that halves the work.
SOResult run_string_method(const std::string& method, const SpatialHamiltonian& H, const std::string& reference,
                           const SOOptions& options, const SOProgress& progress = SOProgress());
// The result of closed-shell CCSDT or CCSDTQ in the form of the coupled-cluster engines (cc.h), with the largest
// amplitudes: jobs with derivatives report it as the energies of run_cc_spin_orbital().
CCResult string_coupled_cluster(const SOResult& result, const SOOptions& options);
SODensities string_densities(SOResult& result, const SOOptions& options, const SOProgress& progress = SOProgress());
SOSecondOrder string_second_order(SOResult& result, const std::vector<HamiltonianDerivative>& perturbations,
                                  const SOOptions& options, const SOProgress& progress = SOProgress());

}  // namespace psilab
