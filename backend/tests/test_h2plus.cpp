// Tests of ΨLab 27.0: the hydrogen molecule ion solved exactly in prolate spheroidal coordinates
// (h2plus.h) and the hydrogen-like ions (hydrogen.h with the nuclear charge Z).
//  - 1sσ_g at R = 2 bohr: E = -0.6026342144949 E_h (Madsen and Peek, At. Data 2, 171 (1971), as quoted
//    by Scott, Aubert-Frécon and Grotendorst, Chem. Phys. 324, 323 (2006)); the minimum
//    R_e = 1.997193319969992 bohr, E = -0.6026346191065398 E_h (Scott et al.);
//  - the excited states 2pσ_u, 2sσ_g, 2pπ_u at R = 2 bohr; HeH²⁺ at R = 4 bohr;
//  - the united-atom limit (He⁺: 1s -2, 2p -0.5 E_h) and the separated atoms (H 1s: -0.5 E_h);
//  - ψ solves the Schrödinger equation: (Ĥ - E)ψ = 0 at points, by Cartesian finite differences;
//  - ψ is normalised (cylindrical quadrature) and the states are orthogonal;
//  - the nodes and the labels (united atom, g/u, separated atom);
//  - the minimal-basis LCAO energies of the lecture notes (R_e ≈ 2.5 bohr, D_e ≈ 1.76 eV);
//  - isosurfaces and the C API (JSON);
//  - hydrogen-like ions: E_n = -Z²/(2n²), R_nl(Z) normalised, ⟨r⟩ = (3n² - l(l+1))/(2Z), the surfaces scaled.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include "psilab/h2plus.h"
#include "psilab/hydrogen.h"
#include "psilab/psilab_api.h"
#include "nlohmann/json.hpp"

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
            std::printf("FAIL %s:%d: %s = %.15g, expected %.15g (tol %.1e)\n", __FILE__, __LINE__, #a, va, vb, \
                        static_cast<double>(tol));                                                     \
        }                                                                                              \
    } while (0)

constexpr double kPi = 3.14159265358979323846;

// (Ĥ - E)ψ / max|ψ| at a point, the Laplacian by a fourth-order finite difference
double residual(const h2plus::Solution& s, h2plus::Phi phi, double x, double y, double z) {
    const double h = 2e-3;
    auto f = [&](double a, double b, double c) { return h2plus::value(s, phi, a, b, c); };
    const double f0 = f(x, y, z);
    double lap = 0.0;
    const double d[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (const auto& e : d) {
        const double p1 = f(x + h * e[0], y + h * e[1], z + h * e[2]), m1 = f(x - h * e[0], y - h * e[1], z - h * e[2]);
        const double p2 = f(x + 2 * h * e[0], y + 2 * h * e[1], z + 2 * h * e[2]),
                     m2 = f(x - 2 * h * e[0], y - 2 * h * e[1], z - 2 * h * e[2]);
        lap += (-p2 + 16 * p1 - 30 * f0 + 16 * m1 - m2) / (12 * h * h);
    }
    const double hR = s.R / 2;
    const double ra = std::sqrt(x * x + y * y + (z + hR) * (z + hR)), rb = std::sqrt(x * x + y * y + (z - hR) * (z - hR));
    return -0.5 * lap - (s.ZA / ra + s.ZB / rb) * f0 - s.energy * f0;
}

// ∫|ψ|² dV and ∫ψ_a ψ_b dV in cylindrical coordinates (m = 0 functions), midpoint rule in (ρ, z)
double overlap(const h2plus::Solution& a, const h2plus::Solution& b, double L) {
    const int nr = 900, nz = 1800;
    const double hr = L / nr, hz = 2 * L / nz;
    double sum = 0.0;
    for (int j = 0; j < nz; ++j) {
        const double z = -L + (j + 0.5) * hz;
        for (int i = 0; i < nr; ++i) {
            const double rho = (i + 0.5) * hr;
            sum += 2 * kPi * rho * h2plus::value(a, h2plus::Phi::cosine, rho, 0, z) *
                   h2plus::value(b, h2plus::Phi::cosine, rho, 0, z);
        }
    }
    return sum * hr * hz;
}

}  // namespace

int main() {
    using h2plus::StateId;
    // --- energies at R = 2 bohr
    const h2plus::Solution g = h2plus::solve(2.0, {0, 0, 0});
    CHECK_NEAR(g.total, -0.6026342144949, 2e-13);
    CHECK_NEAR(g.energy, -1.1026342144949, 2e-13);
    CHECK(g.residual < 1e-9);
    const h2plus::Solution u = h2plus::solve(2.0, {0, 1, 0});
    CHECK_NEAR(u.energy, -0.6675343922, 2e-10);
    const h2plus::Solution s2 = h2plus::solve(2.0, {0, 0, 1});
    CHECK_NEAR(s2.energy, -0.3608648753, 2e-10);
    const h2plus::Solution pi = h2plus::solve(2.0, {1, 0, 0});
    CHECK_NEAR(pi.energy, -0.4287718199, 2e-10);
    // basis-set convergence: smaller and larger expansions agree
    CHECK_NEAR(h2plus::solve(2.0, {0, 0, 0}, 1, 1, 24, 24).energy, g.energy, 1e-12);
    CHECK_NEAR(h2plus::solve(2.0, {0, 2, 1}, 1, 1, 60, 60).energy, h2plus::solve(2.0, {0, 2, 1}).energy, 1e-11);
    // HeH²⁺ (Z_A = 2, Z_B = 1), 1sσ at R = 4 bohr: E = -2.2506053878 E_h (electronic)
    CHECK_NEAR(h2plus::solve(4.0, {0, 0, 0}, 2.0, 1.0).energy, -2.2506053878, 1e-9);

    // --- the minimum of the ground state (Scott et al. 2006)
    double Re = 0, Ee = 0;
    CHECK(h2plus::minimum({0, 0, 0}, 0.5, 10.0, Re, Ee));
    CHECK_NEAR(Re, 1.997193319969992, 2e-7);
    CHECK_NEAR(Ee, -0.6026346191065398, 1e-12);
    // 1sσ_g's D_e = 0.1026346 E_h = 2.7928 eV
    CHECK_NEAR(-0.5 - Ee, 0.1026346191, 1e-9);
    // the excited states with a minimum: 2pσ_u (van der Waals, R ≈ 12.55 bohr, depth 6.1e-5 E_h),
    // 2pπ_u (R ≈ 7.93 bohr) and 3dσ_g (R ≈ 8.83 bohr) (Bates, Ledsham and Stewart 1953; Peek 1965)
    CHECK(h2plus::minimum({0, 1, 0}, 0.5, 30.0, Re, Ee));
    CHECK_NEAR(Re, 12.546, 0.01);
    CHECK_NEAR(-0.5 - Ee, 6.08e-5, 2e-6);
    CHECK(h2plus::minimum({1, 0, 0}, 0.5, 30.0, Re, Ee));
    CHECK_NEAR(Re, 7.9307, 1e-3);
    CHECK(h2plus::minimum({0, 2, 0}, 0.5, 30.0, Re, Ee));
    CHECK_NEAR(Re, 8.834, 2e-3);
    CHECK(!h2plus::minimum({0, 0, 1}, 0.5, 30.0, Re, Ee));  // 2sσ_g: repulsive

    // --- limits
    const h2plus::Solution ua = h2plus::solve(0.002, {0, 0, 0});
    CHECK_NEAR(ua.energy, -2.0, 2e-4);                         // He⁺ 1s
    CHECK_NEAR(h2plus::solve(0.002, {0, 1, 0}).energy, -0.5, 1e-5);  // He⁺ 2p
    CHECK_NEAR(h2plus::solve(0.002, {1, 0, 0}).energy, -0.5, 1e-5);
    CHECK_NEAR(ua.lambda, 0.0, 1e-4);                          // λ → l(l+1)
    CHECK_NEAR(h2plus::solve(0.002, {0, 2, 0}).lambda, 6.0, 1e-3);
    CHECK_NEAR(h2plus::solve(30.0, {0, 0, 0}).total, -0.5, 1e-5);  // H(1s) + H⁺
    CHECK_NEAR(h2plus::solve(30.0, {0, 1, 0}).total, -0.5, 1e-5);
    CHECK_NEAR(h2plus::solve(40.0, {1, 0, 0}).total, -0.125, 2e-4);  // H(2p) + H⁺

    // --- ψ solves the Schrödinger equation
    {
        std::mt19937 rng(7);
        std::uniform_real_distribution<double> U(-2.5, 2.5);
        const StateId ids[] = {{0, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 0}, {0, 2, 0}, {1, 1, 1}, {2, 0, 0}};
        for (const StateId& id : ids) {
            for (double R : {0.7, 2.0, 5.0}) {
                const h2plus::Solution s = h2plus::solve(R, id);
                double scale = 0.0, worst = 0.0;
                for (int i = 0; i < 400; ++i)
                    scale = std::max(scale, std::fabs(h2plus::value(s, h2plus::Phi::cosine, U(rng), U(rng), U(rng))));
                for (int i = 0; i < 40; ++i) {
                    const double x = U(rng), y = U(rng), z = U(rng);
                    const double hR = R / 2;
                    if (std::sqrt(x * x + y * y + (z - hR) * (z - hR)) < 0.15 ||
                        std::sqrt(x * x + y * y + (z + hR) * (z + hR)) < 0.15 || x * x + y * y < 0.01)
                        continue;  // the finite difference is poor at the cusps and on the axis (m ≠ 0)
                    worst = std::max(worst, std::fabs(residual(s, h2plus::Phi::cosine, x, y, z)));
                }
                if (!(worst < 2e-5 * std::max(scale, 1e-3))) {
                    std::printf("residual (m,q,k)=(%d,%d,%d) R=%.1f: %.3e (max|psi| %.3e)\n", id.m, id.q, id.k, R, worst, scale);
                }
                CHECK(worst < 2e-5 * std::max(scale, 1e-3));
            }
        }
        // the sine function (π_y) too
        const h2plus::Solution s = h2plus::solve(2.0, {1, 0, 0});
        CHECK(std::fabs(residual(s, h2plus::Phi::sine, 0.4, 0.9, 0.3)) < 1e-6);
        CHECK_NEAR(h2plus::value(s, h2plus::Phi::sine, 0.0, 0.9, 0.3), h2plus::value(s, h2plus::Phi::cosine, 0.9, 0.0, 0.3), 1e-14);
    }

    // --- normalisation and orthogonality (m = 0)
    CHECK_NEAR(overlap(g, g, 14.0), 1.0, 2e-4);
    CHECK_NEAR(overlap(u, u, 14.0), 1.0, 2e-4);
    CHECK_NEAR(overlap(s2, s2, 30.0), 1.0, 5e-4);
    CHECK_NEAR(overlap(g, s2, 30.0), 0.0, 5e-4);
    CHECK_NEAR(overlap(g, u, 14.0), 0.0, 1e-8);  // g and u: zero by symmetry
    // signs: 1sσ_g > 0 everywhere, 2pσ_u > 0 at nucleus B (+z), < 0 at A
    CHECK(h2plus::value(g, h2plus::Phi::cosine, 0.3, 0.1, 0.0) > 0);
    CHECK(h2plus::value(u, h2plus::Phi::cosine, 0.0, 0.0, 1.0) > 0);
    CHECK(h2plus::value(u, h2plus::Phi::cosine, 0.0, 0.0, -1.0) < 0);
    CHECK_NEAR(h2plus::value(u, h2plus::Phi::cosine, 0.3, 0.2, 0.0), 0.0, 1e-14);
    // the ground state at the nuclei vs. the middle of the bond (the electron density between them)
    CHECK(h2plus::value(g, h2plus::Phi::cosine, 0, 0, 1.0) > h2plus::value(g, h2plus::Phi::cosine, 0, 0, 0));

    // --- labels
    {
        const h2plus::Labels a = h2plus::labels({0, 0, 0});
        CHECK(a.plain == "1sσg");
        CHECK(a.term_plain == "²Σg+");
        CHECK(a.separated_n == 1);
        const h2plus::Labels b = h2plus::labels({0, 1, 0});
        CHECK(b.plain == "2pσu");
        CHECK(!b.gerade);
        const h2plus::Labels c = h2plus::labels({1, 0, 0});
        CHECK(c.plain == "2pπu");
        CHECK(c.term_plain == "²Πu");
        CHECK(c.separated_n == 2);
        CHECK(h2plus::labels({0, 2, 0}).plain == "3dσg");
        CHECK(h2plus::labels({0, 2, 0}).separated_n == 2);
        CHECK(h2plus::labels({0, 3, 0}).plain == "4fσu");
        CHECK(h2plus::labels({2, 0, 0}).plain == "3dδg");
        CHECK(h2plus::labels({1, 1, 0}).plain == "3dπg");
    }
    // the lowest states at R = 2: 1sσg, 2pσu, 2pπu, 2sσg, …
    {
        const std::vector<h2plus::Solution> st = h2plus::lowest_states(2.0, 3);
        CHECK(st.size() == 10);
        CHECK(st[0].id == (StateId{0, 0, 0}));
        CHECK(st[1].id == (StateId{0, 1, 0}));
        CHECK(st[2].id == (StateId{1, 0, 0}));
        CHECK(st[3].id == (StateId{0, 0, 1}));
    }

    // --- LCAO (lecture notes pp. 64-66): R_e ≈ 2.5 bohr; at R = 2.5: S = 0.4583, E+ = -0.5648 E_h
    {
        const h2plus::Lcao L = h2plus::lcao(2.5);
        CHECK_NEAR(L.S, 0.458316, 1e-5);
        CHECK_NEAR(L.bonding, -0.564824, 2e-5);
        CHECK(L.antibonding > -0.5);
        const h2plus::Lcao L0 = h2plus::lcao(1e3);
        CHECK_NEAR(L0.bonding, -0.5, 1e-6);
    }

    // --- isosurfaces
    {
        const h2plus::Surfaces sg = h2plus::surfaces(g, h2plus::Phi::cosine, 0.05, 200000);
        CHECK(sg.positive.triangle_count() > 100);
        CHECK(sg.negative.triangle_count() == 0);
        // the largest |ψ|² on the grid: at most that at the nuclei (ψ = 0.4579 bohr^{-3/2}), which the grid misses
        CHECK(sg.max_density > 0.18 && sg.max_density <= 0.20967);
        const h2plus::Surfaces su = h2plus::surfaces(u, h2plus::Phi::cosine, 0.02, 200000);
        CHECK(su.positive.triangle_count() > 100);
        CHECK(su.negative.triangle_count() > 100);
        // the lobes lie on either side of z = 0
        bool pos_up = true;
        for (std::size_t v = 0; v < su.positive.vertex_count(); ++v) pos_up = pos_up && su.positive.positions[3 * v + 2] > 0;
        CHECK(pos_up);
        const h2plus::Surfaces none = h2plus::surfaces(g, h2plus::Phi::cosine, 10.0, 100000);
        CHECK(none.positive.triangle_count() == 0);
    }

    // --- C API
    {
        char* text = psilab_h2plus(R"({"task":"states","R":2.0,"maxN":3})");
        const nlohmann::json j = nlohmann::json::parse(text);
        psilab_free(text);
        CHECK(j["error"].is_null());
        CHECK(j["states"].size() == 10);
        CHECK_NEAR(j["states"][0]["total"].get<double>(), -0.6026342144949, 1e-12);
        CHECK(j["states"][0]["label"].get<std::string>() == "1sσg");
        CHECK(j.contains("lcao"));
        CHECK_NEAR(j["lcao"]["zeta"].get<double>(), 1.238, 2e-3);

        char* t2 = psilab_h2plus(R"({"task":"curves","states":[{"m":0,"q":0,"k":0},{"m":0,"q":1,"k":0}],"Rmin":0.5,"Rmax":10,"points":40})");
        const nlohmann::json c = nlohmann::json::parse(t2);
        psilab_free(t2);
        CHECK(c["error"].is_null());
        CHECK(c["R"].size() == 40);
        CHECK_NEAR(c["curves"][0]["Re"].get<double>(), 1.997193319969992, 2e-7);
        CHECK_NEAR(c["curves"][0]["De"].get<double>(), 0.1026346191, 1e-9);
        CHECK_NEAR(c["lcaoMinimum"]["Re"].get<double>(), 2.4928, 2e-3);
        CHECK_NEAR(c["lcaoMinimum"]["De"].get<double>() * 27.211386245988, 1.7647, 2e-3);
        CHECK_NEAR(c["lcaoMinimum"]["ReOptimised"].get<double>(), 2.003, 5e-3);

        char* t3 = psilab_h2plus(R"({"task":"functions","R":2.0,"m":0,"q":2,"k":1})");
        const nlohmann::json f = nlohmann::json::parse(t3);
        psilab_free(t3);
        CHECK(f["error"].is_null());
        CHECK(f["xiNodes"].size() == 1);
        CHECK(f["etaNodes"].size() == 2);

        char* t4 = psilab_h2plus(R"({"task":"plane","R":2.0,"m":1,"q":0,"k":0,"phi":"sin","nu":61,"nz":81})");
        const nlohmann::json pl = nlohmann::json::parse(t4);
        psilab_free(t4);
        CHECK(pl["error"].is_null());
        CHECK(pl["values"].size() == 61 * 81);
        CHECK(pl["maxAbs"].get<double>() > 0.05);

        char* t5 = psilab_h2plus(R"({"task":"states","R":-1})");
        const nlohmann::json e = nlohmann::json::parse(t5);
        psilab_free(t5);
        CHECK(!e["error"].is_null());

        psilab_mesh pos{}, neg{};
        double half = 0, mx = 0;
        char* err = psilab_h2plus_surface(2.0, 0, 1, 0, 0, 0.02, 100000, &pos, &neg, &half, &mx);
        CHECK(err == nullptr);
        CHECK(pos.triangle_count > 0 && neg.triangle_count > 0);
        CHECK(half > 1.0);
        psilab_mesh_free(&pos);
        psilab_mesh_free(&neg);
    }

    // --- hydrogen-like ions
    {
        CHECK_NEAR(hydrogen::energy(1, 2.0), -2.0, 1e-15);
        CHECK_NEAR(hydrogen::energy(3, 18.0), -18.0, 1e-13);
        for (double Z : {2.0, 3.0, 10.0}) {
            for (int n = 1; n <= 4; ++n) {
                for (int l = 0; l < n; ++l) {
                    // ∫R² r² dr = 1 and ⟨r⟩ = (3n² - l(l+1))/(2Z) (Simpson)
                    const double rmax = (2.0 * n * n + 40.0 * n) / Z;
                    const int N = 20000;
                    const double h = rmax / N;
                    double norm = 0, mean = 0;
                    for (int i = 0; i <= N; ++i) {
                        const double r = i * h, R = hydrogen::radial(n, l, r, Z);
                        const double w = (i == 0 || i == N) ? 1 : (i % 2 ? 4 : 2);
                        norm += w * R * R * r * r;
                        mean += w * R * R * r * r * r;
                    }
                    CHECK_NEAR(norm * h / 3, 1.0, 1e-9);
                    CHECK_NEAR(mean * h / 3, (3.0 * n * n - l * (l + 1)) / (2.0 * Z), 1e-8);
                }
            }
        }
        // ψ_100(He⁺) = (Z³/π)^{1/2} e^{-Zr}
        CHECK_NEAR(hydrogen::value(1, 0, 0, true, 0.3, 0.0, 0.4, 2.0), std::sqrt(8.0 / kPi) * std::exp(-1.0), 1e-13);
        // the surface of He⁺ 1s at density 0.05·8 is the H 1s sphere of density 0.05 halved
        const hydrogen::Surfaces hs = hydrogen::surfaces(1, 0, 0, true, 0.05, 200000, 0, 1.0);
        const hydrogen::Surfaces he = hydrogen::surfaces(1, 0, 0, true, 0.4, 200000, 0, 2.0);
        CHECK_NEAR(he.half_width, hs.half_width / 2, 1e-6);  // (the grid adds 1e-6 bohr either way)
        CHECK_NEAR(hydrogen::extent(2, 1, 0.4, 2.0), hydrogen::extent(2, 1, 0.05, 1.0) / 2, 1e-12);
        double out[2];
        const double r[2] = {0.0, 0.5};
        CHECK(psilab_hydrogenic_radial(3.0, 1, 0, r, 2, out) == nullptr);
        CHECK_NEAR(out[0], 2.0 * std::pow(3.0, 1.5), 1e-12);
        char* bad = psilab_hydrogenic_radial(0.5, 1, 0, r, 2, out);
        CHECK(bad != nullptr);
        psilab_free(bad);
    }

    std::printf("%d checks, %d failures\n", checks, failures);
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
