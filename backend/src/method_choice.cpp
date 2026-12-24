// ΨLab 29.0: the choice of the code of a correlated method (see method_choice.h).
#include "psilab/method_choice.h"

#include <algorithm>
#include <limits>

#include "psilab/correlated_gradient.h"
#include "psilab/gradient.h"
#include "psilab/hessian.h"
#include "psilab/string_methods.h"

namespace psilab {

namespace {
// The spin-orbital engine needs hours for quadruple excitations of more than a few functions (CH3/STO-3G CCSDTQ: about a
// quarter of an hour per energy, the string-based code half a second). Above ten minutes per energy (one thread) the
// string-based code is used also where the engine fits into memory, if it is at least ten times faster.
constexpr double kSlowDenseSeconds = 600.0;
}  // namespace

bool lagrangian_method(const std::string& m, const std::string& reference) {
    if (uses_so_engine(m, reference)) return true;
    return (reference.empty() || reference == "RHF") && (m == "CCSDT" || m == "CCSDTQ");
}

MethodChoice choose_method_code(const std::string& m, const std::string& reference, int n_alpha, int n_beta, int n_mo,
                                int n_basis, int n_atoms, int derivative, double limit_mb) {
    const bool closed = reference.empty() || reference == "RHF";
    const int occ[2] = {n_alpha, n_beta}, vir[2] = {n_mo - n_alpha, n_mo - n_beta};
    const double none = std::numeric_limits<double>::infinity();
    double dense = none, strings = none, dense_seconds = 0.0;
    const double densities = correlated_gradient_bytes(static_cast<std::size_t>(n_mo), static_cast<std::size_t>(n_basis)) *
                             (reference == "UHF" ? 3.0 : 1.0);
    if (so_engine_method(m) && m != "MP6" && uses_so_engine(m, reference)) {
        const SOSize s = estimate_so_method(m, occ, vir);
        dense_seconds = so_method_seconds(m, s, 1);
        dense = derivative == 0 ? s.memory_bytes
                : derivative == 1 ? 1.6 * s.memory_bytes + densities
                                  : lagrangian_hessian_bytes(2.0 * s.memory_bytes, s.amplitudes, closed, n_mo, n_basis, n_atoms);
    }
    const bool dense_fits = dense / 1048576.0 <= limit_mb;
    bool faster = false;
    if (string_method(m) && (!dense_fits || dense_seconds > kSlowDenseSeconds)) {
        const StringSize s = estimate_string_method(m, occ, vir, closed);
        faster = s.seconds[0] < 0.1 * dense_seconds;
        // the density responses of string_second_order(): three full arrays for each internal direction and field;
        // lagrangian_hessian_bytes() contains them for open shells only
        const double n = n_mo, responses = std::max(1, 3 * n_atoms - 5) + 3.0;
        const double full = closed ? 24.0 * responses * n * n * n * n : 0.0;
        strings = derivative == 0 ? s.memory_bytes[0]
                  : derivative == 1 ? s.memory_bytes[1] + densities
                                    : lagrangian_hessian_bytes(s.memory_bytes[2] + full, s.amplitudes, closed, n_mo, n_basis, n_atoms);
    }
    MethodChoice c;
    const bool use_strings = dense_fits ? faster && strings / 1048576.0 <= limit_mb : strings < dense;
    c.code = use_strings ? MethodCode::Strings : MethodCode::SpinOrbital;
    c.memory_mb = (use_strings ? strings : dense) / 1048576.0;
    c.fits = c.memory_mb <= limit_mb;
    return c;
}

SOResult run_lagrangian_method(MethodCode code, const std::string& method, const SpatialHamiltonian& H,
                               const std::string& reference, const SOOptions& options, const SOProgress& progress) {
    return code == MethodCode::Strings ? run_string_method(method, H, reference, options, progress)
                                       : run_so_method(method, H, reference, options, progress);
}

}  // namespace psilab
