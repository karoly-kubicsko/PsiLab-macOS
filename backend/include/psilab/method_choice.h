// ΨLab 29.0: which code computes a correlated method, and with how much memory. The calculation, its estimate and
// its refusal use the same function.
//
//   spin-orbital engine (so_methods.h)     dense spin blocks; MP2 ... MP5, CI, QCI and coupled cluster up to quadruples
//   string-based code (string_methods.h)   MP2 ... MP6, CI-n, QCI-n and CC-n up to six-fold excitations; no "(T)"
//
// The spin-orbital engine keeps every method it had while it fits into the memory limit and needs less than ten minutes
// per energy (estimate for one thread); otherwise the string-based code takes over. MP6 and the methods with five- and six-fold excitations always use the string-based code.
// Closed-shell coupled cluster: energies by cc.h; the gradients and Hessians of CCSDT and CCSDTQ by the string-based
// code (CCSD and CCSD(T) have their own, cc_gradient.cpp and cc_hessian.cpp).
#pragma once

#include <string>

#include "psilab/so_methods.h"

namespace psilab {

enum class MethodCode { SpinOrbital, Strings };

struct MethodChoice {
    MethodCode code = MethodCode::SpinOrbital;  // the code to use; if nothing fits, the one that needs less memory
    bool fits = false;
    double memory_mb = 0.0;                     // of `code`
};

// True for the methods whose gradients and Hessians come from so_densities() and so_second_order(): those of
// uses_so_engine() (gradient.h) and, since 29.0, closed-shell CCSDT and CCSDTQ.
bool lagrangian_method(const std::string& method, const std::string& reference);

// `derivative` 0: energy, 1: analytic gradient, 2: analytic Hessian.
MethodChoice choose_method_code(const std::string& method, const std::string& reference, int n_alpha, int n_beta,
                                int n_mo, int n_basis, int n_atoms, int derivative, double limit_mb);

// Runs the method with that code.
SOResult run_lagrangian_method(MethodCode code, const std::string& method, const SpatialHamiltonian& H,
                               const std::string& reference, const SOOptions& options,
                               const SOProgress& progress = SOProgress());

}  // namespace psilab
