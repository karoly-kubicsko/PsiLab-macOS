// Tests of the analytic hydrogen atom of ΨLab 25.0 (CTest):
//  - the eigenfunctions of the lecture notes (Ψ_100 … Ψ_32±2, Theoretical Chemistry, p. 32; Ψ_300 with
//    1/(81√(3π)), the notes print 2/(81√(3π)), which is not normalised) and the
//    real combinations 2p_x, 2p_y, 3d_xy, 3d_x²-y² (p. 38) at points;
//  - R_nl normalised and orthogonal for n ≤ 10 (radial quadrature), ⟨r⟩ = (3n² - l(l+1))/2;
//  - the angular functions (real and complex) normalised, the real ones orthogonal, for l ≤ 9;
//  - the radial density of 1s has its maximum at 1 bohr, 32.4 % within 1 bohr (p. 41-42);
//  - the isosurfaces: the 1s sphere |ψ|² = 0.05 (radius -ln(0.05π)/2), the two lobes of 2p_z, and
//    every n = 10 function at the density of the Mathematica notebook (0.05/n⁶) is drawn;
//  - the C API (values and errors).
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "psilab/hydrogen.h"
#include "psilab/psilab_api.h"

using namespace psilab;

namespace {

int failures = 0;
int checks = 0;

#define CHECK(cond)                                                              \
    do {                                                                         \
        ++checks;                                                                \
        if (!(cond)) {                                                           \
            ++failures;                                                          \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);          \
        }                                                                        \
    } while (0)

#define CHECK_NEAR(a, b, tol)                                                                          \
    do {                                                                                               \
        ++checks;                                                                                      \
        const double va = (a), vb = (b);                                                               \
        if (!(std::fabs(va - vb) <= (tol))) {                                                          \
            ++failures;                                                                                \
            std::printf("FAIL %s:%d: %s = %.12g, expected %.12g (tol %.1e)\n", __FILE__, __LINE__, #a, va, vb, \
                        static_cast<double>(tol));                                                     \
        }                                                                                              \
    } while (0)

constexpr double kPi = 3.14159265358979323846;

// the point (r, θ, φ) in Cartesian coordinates
double psi(int n, int l, int m, bool real, double r, double t, double p) {
    return hydrogen::value(n, l, m, real, r * std::sin(t) * std::cos(p), r * std::sin(t) * std::sin(p), r * std::cos(t));
}

// ∫_0^rmax f(r) dr, composite Simpson
template <class F>
double simpson(F f, double rmax, int intervals) {
    const double h = rmax / intervals;
    double s = f(0.0) + f(rmax);
    for (int i = 1; i < intervals; ++i) s += (i % 2 ? 4.0 : 2.0) * f(i * h);
    return s * h / 3.0;
}

// ∫ f(θ, φ) sin θ dθ dφ (Gauss–Legendre in cos θ would be exact; a fine midpoint rule suffices)
template <class F>
double sphere(F f) {
    const int nt = 400, np = 400;
    double s = 0.0;
    for (int i = 0; i < nt; ++i) {
        const double t = (i + 0.5) * kPi / nt;
        for (int j = 0; j < np; ++j) {
            const double p = (j + 0.5) * 2.0 * kPi / np;
            s += f(t, p) * std::sin(t);
        }
    }
    return s * (kPi / nt) * (2.0 * kPi / np);
}

}  // namespace

int main() {
    // --- the eigenfunctions of the lecture notes (p. 32) ---
    const double sp = std::sqrt(kPi);
    for (double r : {0.0, 0.3, 1.0, 2.5, 7.0}) {
        for (double t : {0.0, 0.4, 1.2, 2.0, 3.0}) {
            const double c = std::cos(t), s = std::sin(t);
            CHECK_NEAR(psi(1, 0, 0, false, r, t, 0.7), std::exp(-r) / sp, 1e-13);
            CHECK_NEAR(psi(2, 0, 0, false, r, t, 0.7), (2 - r) * std::exp(-r / 2) / (4 * std::sqrt(2 * kPi)), 1e-13);
            CHECK_NEAR(psi(2, 1, 0, false, r, t, 0.7), r * std::exp(-r / 2) * c / (4 * std::sqrt(2 * kPi)), 1e-13);
            CHECK_NEAR(psi(2, 1, 1, false, r, t, 0.7), r * std::exp(-r / 2) * s / (8 * sp), 1e-13);
            CHECK_NEAR(psi(2, 1, -1, false, r, t, 0.7), r * std::exp(-r / 2) * s / (8 * sp), 1e-13);
            // the notes print 2/(81√(3π)): the normalised function has 1/(81√(3π)) (∫|ψ|² dV = 1 below)
            CHECK_NEAR(psi(3, 0, 0, false, r, t, 0.7),
                       (27 - 18 * r + 2 * r * r) * std::exp(-r / 3) / (81 * std::sqrt(3 * kPi)), 1e-13);
            CHECK_NEAR(psi(3, 1, 0, false, r, t, 0.7), std::sqrt(2.0) * r * (6 - r) * std::exp(-r / 3) * c / (81 * sp), 1e-13);
            CHECK_NEAR(psi(3, 1, 1, false, r, t, 0.7), r * (6 - r) * std::exp(-r / 3) * s / (81 * sp), 1e-13);
            CHECK_NEAR(psi(3, 2, 0, false, r, t, 0.7),
                       r * r * std::exp(-r / 3) * (3 * c * c - 1) / (81 * std::sqrt(6 * kPi)), 1e-13);
            CHECK_NEAR(psi(3, 2, -1, false, r, t, 0.7), r * r * std::exp(-r / 3) * s * c / (81 * sp), 1e-13);
            CHECK_NEAR(psi(3, 2, 2, false, r, t, 0.7), r * r * std::exp(-r / 3) * s * s / (162 * sp), 1e-13);
        }
    }
    // the real combinations (p. 38): 2p_x = r sinθ cosφ e^{-r/2}/(4√(2π)), 2p_y, 3d_xy, 3d_x²-y², 3d_xz
    for (double x : {-2.0, 0.5, 3.0}) {
        for (double y : {-1.0, 0.7}) {
            for (double z : {-0.4, 1.1}) {
                const double r = std::sqrt(x * x + y * y + z * z);
                const double p2 = std::exp(-r / 2) / (4 * std::sqrt(2 * kPi));
                CHECK_NEAR(hydrogen::value(2, 1, 1, true, x, y, z), x * p2, 1e-13);
                CHECK_NEAR(hydrogen::value(2, 1, -1, true, x, y, z), y * p2, 1e-13);
                CHECK_NEAR(hydrogen::value(2, 1, 0, true, x, y, z), z * p2, 1e-13);
                const double d3 = std::exp(-r / 3) / (81 * std::sqrt(2 * kPi));
                CHECK_NEAR(hydrogen::value(3, 2, 1, true, x, y, z), 2 * x * z * d3, 1e-13);       // d_xz
                CHECK_NEAR(hydrogen::value(3, 2, -1, true, x, y, z), 2 * y * z * d3, 1e-13);      // d_yz
                CHECK_NEAR(hydrogen::value(3, 2, 2, true, x, y, z), (x * x - y * y) * d3, 1e-13); // d_x²-y²
                CHECK_NEAR(hydrogen::value(3, 2, -2, true, x, y, z), 2 * x * y * d3, 1e-13);      // d_xy
                CHECK_NEAR(hydrogen::value(3, 2, 0, true, x, y, z),
                           (3 * z * z - r * r) * std::exp(-r / 3) / (81 * std::sqrt(6 * kPi)), 1e-13);  // d_z²
            }
        }
    }
    CHECK_NEAR(hydrogen::energy(1), -0.5, 0);
    CHECK_NEAR(hydrogen::energy(10), -0.005, 1e-18);

    // --- radial functions: normalised, orthogonal, <r> ---
    for (int n = 1; n <= 10; ++n) {
        const double rmax = 4.0 * n * n + 60.0;
        for (int l = 0; l < n; ++l) {
            const double norm = simpson([&](double r) { const double R = hydrogen::radial(n, l, r); return R * R * r * r; },
                                        rmax, 20000);
            CHECK_NEAR(norm, 1.0, 1e-9);
            const double mean = simpson([&](double r) { const double R = hydrogen::radial(n, l, r); return R * R * r * r * r; },
                                        rmax, 20000);
            CHECK_NEAR(mean, (3.0 * n * n - l * (l + 1.0)) / 2.0, 1e-7 * n * n);
            if (n > l + 1) {
                const double overlap = simpson(
                    [&](double r) { return hydrogen::radial(n, l, r) * hydrogen::radial(n - 1, l, r) * r * r; }, rmax, 20000);
                CHECK_NEAR(overlap, 0.0, 1e-9);
            }
        }
    }
    // 1s radial density 4 r² e^{-2r}: maximum at 1 bohr, 32.33 % within 1 bohr (1 - 5 e^{-2})
    {
        double best = 0, rbest = 0;
        for (double r = 0.001; r < 5; r += 0.001) {
            const double R = hydrogen::radial(1, 0, r);
            if (R * R * r * r > best) { best = R * R * r * r; rbest = r; }
        }
        CHECK_NEAR(rbest, 1.0, 1.1e-3);
        const double within = simpson([](double r) { const double R = hydrogen::radial(1, 0, r); return R * R * r * r; }, 1.0, 2000);
        CHECK_NEAR(within, 1 - 5 * std::exp(-2.0), 1e-10);
    }

    // --- angular functions: normalised; real ones orthogonal ---
    for (int l = 0; l <= 9; ++l) {
        for (int m = -l; m <= l; ++m) {
            for (bool real : {false, true}) {
                const double norm = sphere([&](double t, double p) { const double y = hydrogen::angular(l, m, real, t, p); return y * y; });
                CHECK_NEAR(norm, 1.0, 2e-4);
            }
            if (m < l) {
                const double o = sphere([&](double t, double p) {
                    return hydrogen::angular(l, m, true, t, p) * hydrogen::angular(l, m + 1, true, t, p);
                });
                CHECK_NEAR(o, 0.0, 1e-8);
            }
        }
    }

    // --- isosurfaces ---
    {
        const hydrogen::Surfaces s = hydrogen::surfaces(1, 0, 0, false, 0.05, 125000);
        const double radius = -std::log(0.05 * kPi) / 2;  // e^{-2r}/π = 0.05
        CHECK(s.positive.triangle_count() > 100);
        CHECK(s.negative.triangle_count() == 0);
        double worst = 0;
        for (std::size_t v = 0; v < s.positive.vertex_count(); ++v) {
            const float* p = &s.positive.positions[3 * v];
            worst = std::max(worst, std::fabs(std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) - radius));
        }
        CHECK(worst < 0.02);
        CHECK_NEAR(s.max_density, 1 / kPi, 0.2);
    }
    {
        const hydrogen::Surfaces s = hydrogen::surfaces(2, 1, 0, true, 0.05 / 64, 200000);
        CHECK(s.positive.triangle_count() > 100 && s.negative.triangle_count() > 100);
        bool up = true, down = true;
        for (std::size_t v = 0; v < s.positive.vertex_count(); ++v) up = up && s.positive.positions[3 * v + 2] > 0;
        for (std::size_t v = 0; v < s.negative.vertex_count(); ++v) down = down && s.negative.positions[3 * v + 2] < 0;
        CHECK(up && down);
        CHECK(s.positive.vertex_count() == s.negative.vertex_count());
    }
    // every function of n = 10 is drawn at the notebook's density 0.05/n⁶
    for (int l = 0; l < 10; ++l) {
        for (int m : {0, l}) {
            const hydrogen::Surfaces s = hydrogen::surfaces(10, l, m, false, 0.05 / 1e6, 64000);
            CHECK(s.positive.triangle_count() + s.negative.triangle_count() > 50);
            CHECK(s.half_width > 20 && s.half_width < 400);
        }
    }
    // a density above the largest one: empty
    {
        const hydrogen::Surfaces s = hydrogen::surfaces(2, 1, 1, true, 10.0, 64000);
        CHECK(s.positive.triangle_count() == 0 && s.negative.triangle_count() == 0);
    }

    // --- C API ---
    {
        const double r[3] = {0.0, 1.0, 2.0};
        double out[3];
        CHECK(psilab_hydrogen_radial(1, 0, r, 3, out) == nullptr);
        CHECK_NEAR(out[1], 2 * std::exp(-1.0), 1e-14);
        char* e = psilab_hydrogen_radial(2, 2, r, 3, out);
        CHECK(e != nullptr && std::string(e).find("l must be") != std::string::npos);
        psilab_free(e);
        const double t[1] = {0.0}, p[1] = {0.0};
        CHECK(psilab_hydrogen_angular(1, 0, 1, t, p, 1, out) == nullptr);
        CHECK_NEAR(out[0], std::sqrt(3 / (4 * kPi)), 1e-14);
        e = psilab_hydrogen_angular(1, 2, 0, t, p, 1, out);
        CHECK(e != nullptr);
        psilab_free(e);
        psilab_mesh pos, neg;
        double half = 0, mx = 0;
        CHECK(psilab_hydrogen_surface(3, 2, -2, 1, 0.05 / 729, 64000, &pos, &neg, &half, &mx) == nullptr);
        CHECK(pos.triangle_count > 0 && neg.triangle_count > 0 && half > 0 && mx > 0.05 / 729);
        psilab_mesh_free(&pos);
        psilab_mesh_free(&neg);
        e = psilab_hydrogen_surface(11 + hydrogen::kMaxN, 0, 0, 1, 0.01, 0, &pos, &neg, nullptr, nullptr);
        CHECK(e != nullptr && pos.triangle_count == 0);
        psilab_free(e);
    }

    std::printf("%d checks, %d failures\n", checks, failures);
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
