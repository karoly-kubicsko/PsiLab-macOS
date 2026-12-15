// ΨLab 25.0: the analytic hydrogen-atom eigenfunctions and their isosurfaces (see hydrogen.h);
// 27.0: the hydrogen-like ions of nuclear charge Z.
#include "psilab/hydrogen.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <stdexcept>
#include <string>

#include "psilab/gto_integrals.h"
#include "psilab/helpers.h"
#include "psilab/parallel.h"

namespace psilab {
namespace hydrogen {

namespace {

constexpr double kPi = 3.14159265358979323846;

double log_factorial(int k) { return log_gamma(static_cast<double>(k) + 1.0); }

// L_k^{(α)}(x) by the three-term recurrence
double laguerre(int k, double alpha, double x) {
    if (k == 0) return 1.0;
    double prev = 1.0, cur = 1.0 + alpha - x;
    for (int j = 1; j < k; ++j) {
        const double next = ((2.0 * j + 1.0 + alpha - x) * cur - (j + alpha) * prev) / (j + 1.0);
        prev = cur;
        cur = next;
    }
    return cur;
}

// N_l^{|m|} = sqrt((2l+1)/(4π) (l-|m|)!/(l+|m|)!)
double angular_norm(int l, int am) {
    return std::sqrt((2.0 * l + 1.0) / (4.0 * kPi) * std::exp(log_factorial(l - am) - log_factorial(l + am)));
}

}  // namespace

void check_quantum_numbers(int n, int l, int m) {
    if (n < 1 || n > kMaxN)
        throw std::invalid_argument("hydrogen: n must be 1 ... " + std::to_string(kMaxN) + " (got " + std::to_string(n) + ")");
    if (l < 0 || l >= n)
        throw std::invalid_argument("hydrogen: l must be 0 ... n-1 = " + std::to_string(n - 1) + " (got " + std::to_string(l) + ")");
    if (m < -l || m > l)
        throw std::invalid_argument("hydrogen: m must be -l ... l (l = " + std::to_string(l) + ", got " + std::to_string(m) + ")");
}

void check_nuclear_charge(double Z) {
    if (!(Z >= 1.0) || Z > kMaxZ)
        throw std::invalid_argument("hydrogen: the nuclear charge Z must be 1 ... " + std::to_string(kMaxZ));
}

double energy(int n, double Z) { return -0.5 * Z * Z / (static_cast<double>(n) * n); }

double radial(int n, int l, double r_in, double Z) {
    // 27.0: R_nl(Z; r) = Z^{3/2} R_nl(1; Zr)
    const double r = Z * r_in;
    const double rho = 2.0 * r / n;
    // log of sqrt((2/n)^3 (n-l-1)! / (2n (n+l)!))
    const double log_norm =
        0.5 * (3.0 * std::log(2.0 / n) + log_factorial(n - l - 1) - std::log(2.0 * n) - log_factorial(n + l));
    const double power = l == 0 ? 1.0 : std::pow(rho, l);
    return std::exp(log_norm + 1.5 * std::log(Z) - rho / 2.0) * power * laguerre(n - l - 1, 2.0 * l + 1.0, rho);
}

double legendre(int l, int m, double x) {
    if (m < 0 || m > l) return 0.0;
    // P_m^m = (2m-1)!! (1-x²)^{m/2} (no Condon–Shortley phase)
    const double s = std::sqrt(std::max(0.0, (1.0 - x) * (1.0 + x)));
    double pmm = 1.0;
    for (int k = 1; k <= m; ++k) pmm *= (2.0 * k - 1.0) * s;
    if (l == m) return pmm;
    double pm1 = x * (2.0 * m + 1.0) * pmm;
    if (l == m + 1) return pm1;
    double pll = 0.0;
    for (int ll = m + 2; ll <= l; ++ll) {
        pll = ((2.0 * ll - 1.0) * x * pm1 - (ll + m - 1.0) * pmm) / (ll - m);
        pmm = pm1;
        pm1 = pll;
    }
    return pll;
}

double angular(int l, int m, bool real, double theta, double phi) {
    const int am = std::abs(m);
    const double y = angular_norm(l, am) * legendre(l, am, std::cos(theta));
    if (!real || m == 0) return y;
    return std::sqrt(2.0) * y * (m > 0 ? std::cos(am * phi) : std::sin(am * phi));
}

double value(int n, int l, int m, bool real, double x, double y, double z, double Z) {
    const double r = std::sqrt(x * x + y * y + z * z);
    const double theta = r > 0 ? std::acos(std::max(-1.0, std::min(1.0, z / r))) : 0.0;
    const double phi = std::atan2(y, x);
    return radial(n, l, r, Z) * angular(l, m, real, theta, phi);
}

double extent(int n, int l, double density, double Z) {
    if (!(density > 0)) throw std::invalid_argument("hydrogen: the density of the surface must be positive");
    // 27.0: |ψ_Z(r)|² = Z³ |ψ_1(Zr)|²: the radius for Z is that of hydrogen at density/Z³, divided by Z
    if (Z != 1.0) {
        check_nuclear_charge(Z);
        return extent(n, l, density / (Z * Z * Z), 1.0) / Z;
    }
    const double bound = (2.0 * l + 1.0) / (4.0 * kPi);
    // R_nl² decays as r^{2n-2} e^{-2r/n}: beyond 2n² + 40n it is negligible for any density shown
    const double rmax = 2.0 * n * n + 40.0 * n;
    const double h = 0.002 * n;
    double last = 0.0;
    for (double r = h; r <= rmax; r += h) {
        const double R = radial(n, l, r);
        if (R * R * bound >= density) last = r;
    }
    if (last == 0.0) {
        const double R0 = radial(n, l, 0.0);
        if (R0 * R0 * bound >= density) last = h;
    }
    return last;
}

Surfaces surfaces(int n, int l, int m, bool real, double density, int max_points, int threads, double Z) {
    check_quantum_numbers(n, l, m);
    check_nuclear_charge(Z);
    if (!(density > 0)) throw std::invalid_argument("hydrogen: the density of the surface must be positive");
    if (max_points < 1000) max_points = 1000;
    if (max_points > 27000000) max_points = 27000000;
    Surfaces out;
    const double reach = extent(n, l, density, Z);
    if (reach <= 0) return out;
    const int points = std::max(10, static_cast<int>(std::floor(std::cbrt(static_cast<double>(max_points)))));
    // a margin of two grid steps, so that the surface closes inside the cube
    const double half = reach * (1.0 + 2.5 / points) + 1e-6;
    const double step = 2.0 * half / (points - 1);
    GridSpec g;
    g.origin = {-half, -half, -half};
    g.axes = {{{step, 0.0, 0.0}, {0.0, step, 0.0}, {0.0, 0.0, step}}};
    g.n = {points, points, points};
    std::vector<double> f(g.size(), 0.0);
    const int rows = points * points;
    const int nth = std::max(1, std::min(resolve_threads(threads), rows));
    std::atomic<int> next{0};
    std::vector<double> partial_max(static_cast<std::size_t>(nth), 0.0);
    run_parallel(nth, [&](int t) {
        double mx = 0.0;
        for (int row; (row = next++) < rows;) {
            const int k = row / points, j = row % points;
            for (int i = 0; i < points; ++i) {
                const std::array<double, 3> p = g.point(i, j, k);
                const double v = value(n, l, m, real, p[0], p[1], p[2], Z);
                f[g.index(i, j, k)] = v;
                mx = std::max(mx, v * v);
            }
        }
        partial_max[static_cast<std::size_t>(t)] = mx;
    });
    for (double v : partial_max) out.max_density = std::max(out.max_density, v);
    const double level = std::sqrt(density);
    out.positive = isosurface(f, g, level);
    for (double& v : f) v = -v;
    out.negative = isosurface(f, g, level);
    out.grid = g;
    out.half_width = half;
    return out;
}

}  // namespace hydrogen
}  // namespace psilab
