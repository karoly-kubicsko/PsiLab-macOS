// ΨLab 29.0: which code computes a correlated method, and with how much memory. The calculation, its estimate and
// its refusal use the same function.
//
//   spin-orbital engine (so_methods.h)     dense spin blocks; MP2 ... MP5, CI, QCI and coupled cluster up to quadruples
//   string-based code (string_methods.h)   MP2 ... MP6, CI-n, QCI-n and CC-n up to six-fold excitations; no "(T)"
//   occupied integrals (mp2_energy.h)      MP2 energies only, with little memory
//
// The string-based code computes MP5, MP6 and every method with quadruple or higher excitations. MP5, CISDTQ, QCISDTQ and
// open-shell CCSDTQ fall back to the spin-orbital engine only where the string-based code (at least about 130 MB) does not
// fit into the memory limit. The spin-orbital engine computes MP2 to MP4 and the methods with double and triple excitations
// while it fits and needs less than ten minutes per energy (estimate for one thread); otherwise the string-based code.
// MP2 energies use the third code only where neither of the other two fits into the memory limit (large basis sets).
// Closed-shell coupled cluster: energies by cc.h; the gradients and Hessians of CCSDT and CCSDTQ by the string-based
// code (CCSD and CCSD(T) have their own, cc_gradient.cpp and cc_hessian.cpp).
#pragma once

#include <string>

#include "psilab/so_methods.h"

namespace psilab {

enum class MethodCode { SpinOrbital, Strings, OccupiedIntegrals };

struct MethodChoice {
    MethodCode code = MethodCode::SpinOrbital;  // the code to use; if nothing fits, the one that needs less memory
    bool fits = false;
    double memory_mb = 0.0;                     // of `code`
};

// True for the methods whose gradients and Hessians come from so_densities() and so_second_order(): those of
// uses_so_engine() (gradient.h) and, since 29.0, closed-shell CCSDT and CCSDTQ.
bool lagrangian_method(const std::string& method, const std::string& reference);

// `derivative` 0: energy, 1: analytic gradient, 2: analytic Hessian. Energies: `largest_pair` functions of the largest shell
// pair (largest_shell_pair()) and the number of threads, for the memory of OccupiedIntegrals (0: not considered).
MethodChoice choose_method_code(const std::string& method, const std::string& reference, int n_alpha, int n_beta,
                                int n_mo, int n_basis, int n_atoms, int derivative, double limit_mb, int largest_pair = 0,
                                int threads = 1);

// Runs the method with that code (not OccupiedIntegrals: run_mp2_energy()).
SOResult run_lagrangian_method(MethodCode code, const std::string& method, const SpatialHamiltonian& H,
                               const std::string& reference, const SOOptions& options,
                               const SOProgress& progress = SOProgress());

}  // namespace psilab
