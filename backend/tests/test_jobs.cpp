// Tests of the job types, the output file and the C API of ΨLab 5.0 (CTest):
//  - job-type spellings, input validation (HeH+ only runs the energy job);
//  - every job type through the C API for H2, LiH and H2O with RHF/aug-cc-pVDZ, against the
//    PySCF + geomeTRIC geometries (optimization_reference.json) and PySCF frequencies and
//    thermochemistry (frequency_reference.json);
//  - opt+freq with every feasible correlated method for H2 and LiH; exact identities:
//    H2: CCSD = CCSDT = CCSDTQ = Full-CI and (T) = 0 (2 electrons); LiH: CCSDTQ = Full-CI
//    (4 electrons); numerical-gradient methods against analytic ones;
//  - H2O opt+freq with CCSD and CCSD(T) (aug-cc-pVDZ) against PySCF + geomeTRIC;
//  - opt+freq+sp: the single point equals an energy job at the optimised geometry, and the
//    final G, H, U are the single-point energy plus the thermal corrections of the frequencies;
//  - refusals (H2O CCSDTQ frequencies and optimisation, H2O Full-CI) with the estimate's counts
//    of energies and gradients of numerical Hessians;
//  - the streamed output file: read while the job runs with psilab_job_output, it equals the
//    "output" of the result; progress text; cancellation during an optimisation;
//  - 13.0: the appendix of the output file (basis set in full, molecular orbitals, the archive
//    that reproduces the result JSON).
//  - 28.0 (review of 27.0, WP1): UHF restarts take the beta orbitals of the previous point (NH2
//    opt+freq+sp against PySCF UMP2, numerical against analytic UHF Hessian, an optimisation from
//    a rough start, OH rigid and NH2 relaxed scans); q_el = 2S + 1 in the thermochemistry (NH2
//    doublet, CH2 triplet against independent rigid-rotor/harmonic-oscillator formulas); nearly
//    linear CO2 and HCN keep both bending modes; CO2 bent by 0.1 degrees is D-infinity-h, sigma = 2.
// PSILAB_TEST_MAX_NBF > 200 (the manual "full" CI job; 28.0, R-11: the same threshold as the other
// test programs, 27.0 used >= 100 here) adds LiH CCSDT and CCSDTQ opt+freq and H2O CCSDT frequencies
// (numerical Hessian from 19 energies).
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "psilab/calculation.h"
#include "psilab/constants.h"
#include "psilab/helpers.h"
#include "psilab/jobs.h"
#include "psilab/psilab_api.h"
#include "nlohmann/json.hpp"
#include "test_limits.h"

using nlohmann::json;

static int g_checks = 0, g_failures = 0;

static void check_max(const std::string& name, double worst, double tol) {
    ++g_checks;
    const bool ok = worst <= tol;
    if (!ok) ++g_failures;
    std::printf("%s %-78s %.2e (tol %.0e)\n", ok ? "ok  " : "FAIL", name.c_str(), worst, tol);
}

#define CHECK(cond)                                                     \
    do {                                                                \
        ++g_checks;                                                     \
        if (!(cond)) {                                                  \
            ++g_failures;                                               \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
        }                                                               \
    } while (0)

using Clock = std::chrono::steady_clock;

static bool contains(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

static std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

static json run(const json& input, psilab_job* job = nullptr) {
    char* r = psilab_run_job(input.dump().c_str(), job);
    const json j = json::parse(r);
    psilab_free(r);
    return j;
}

static json run_logged(const std::string& label, const json& input) {
    const auto t0 = Clock::now();
    const json j = run(input);
    std::printf("     %-60s %6.1f s%s\n", label.c_str(), psilab::seconds_since(t0),
                j["error"].is_null() ? "" : (" error: " + j["error"].get<std::string>()).c_str());
    return j;
}

static const json* find_case(const json& cases, const std::string& mol, const std::string& basis, const std::string& method) {
    for (const auto& c : cases)
        if (c["molecule"] == mol && c["basis"] == basis && c["method"] == method) return &c;
    return nullptr;
}

constexpr double kBohr = psilab::kBohrInAngstrom;  // as in the reference files (CODATA 2018 since 28.0)

static double angstrom(const json& g, const char* key) { return g[key].get<double>() * kBohr; }

// ---- 28.0 (WP1 of the review of 27.0): open shells and nearly linear molecules
// Atoms of a custom molecule, positions in angstrom.
static json atoms_json(const std::vector<std::pair<std::string, std::array<double, 3>>>& atoms) {
    json a = json::array();
    for (const auto& [symbol, x] : atoms) a.push_back({{"symbol", symbol}, {"x", x[0]}, {"y", x[1]}, {"z", x[2]}});
    return a;
}

static double jmol_to_hartree(double x) { return x / (psilab::codata2018::kHartree * psilab::codata2018::kAvogadro); }

static std::vector<double> wavenumbers(const json& r) {
    std::vector<double> w;
    if (r["frequencies"].is_object())
        for (const auto& m : r["frequencies"]["modes"]) w.push_back(m["wavenumber"].get<double>());
    return w;
}

static double worst_difference(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size()) return 1.0e300;
    double w = 0.0;
    for (std::size_t k = 0; k < a.size(); ++k) w = std::max(w, std::fabs(a[k] - b[k]));
    return w;
}

// Ideal gas, rigid rotor, harmonic oscillators (textbook formulas, written independently of
// frequencies.cpp): entropy (J/(mol K)) and thermal correction to G (J/mol) from the mass (u),
// the principal moments of inertia (u bohr^2, ascending), the symmetry number, the wavenumbers
// (cm-1) and the electronic degeneracy q_el = 2S + 1.
struct RRHO {
    double entropy = 0.0, gibbs = 0.0;
};
static RRHO rrho(double mass, const std::array<double, 3>& moments, bool linear, int sigma, const std::vector<double>& nu,
                 int q_el, double T = 298.15, double P = 101325.0) {
    using psilab::codata2018::kAtomicMassUnit, psilab::codata2018::kBoltzmann, psilab::codata2018::kGasConstant,
        psilab::codata2018::kPi, psilab::codata2018::kPlanck, psilab::codata2018::kSpeedOfLight;
    const double bohr = psilab::codata2018::kBohr;  // m
    const double R = kGasConstant, kT = kBoltzmann * T, h = kPlanck;
    const double m = mass * kAtomicMassUnit;
    const double q_trans = std::pow(2.0 * kPi * m * kT / (h * h), 1.5) * kT / P;
    double S = R * (std::log(q_trans) + 2.5), U = 1.5 * R * T;
    auto theta_rot = [&](double I) { return h * h / (8.0 * kPi * kPi * I * kAtomicMassUnit * bohr * bohr * kBoltzmann); };
    if (linear) {
        const double q = T / (sigma * theta_rot(moments[2]));
        S += R * (std::log(q) + 1.0);
        U += R * T;
    } else {
        const double q = std::sqrt(kPi) / sigma * std::pow(T, 1.5) /
                         std::sqrt(theta_rot(moments[0]) * theta_rot(moments[1]) * theta_rot(moments[2]));
        S += R * (std::log(q) + 1.5);
        U += 1.5 * R * T;
    }
    for (double w : nu) {
        const double x = h * kSpeedOfLight * 100.0 * w / kT;
        S += R * (x / (std::exp(x) - 1.0) - std::log(1.0 - std::exp(-x)));
        U += R * T * x * (0.5 + 1.0 / (std::exp(x) - 1.0));
    }
    S += R * std::log(static_cast<double>(q_el));
    return {S, U + R * T - T * S};
}

static void test_open_shell_and_linear() {
    std::printf("28.0 (WP1): UHF restarts (R-01), nearly linear molecules (R-02, R-17), q_el = 2S + 1 (R-03)\n");
    // the UHF/6-31G* minimum of NH2 (review of 27.0, Appendix A.3)
    const json nh2 = atoms_json({{"N", {0.0011334408, -0.0009592578, -0.0000511175}},
                                 {"H", {1.0126780154, 0.0445431254, 0.0002459990}},
                                 {"H", {-0.2938114563, 0.9664161324, 0.0498051185}}});
    const json uhf = {{"molecule", "custom"}, {"atoms", nh2}, {"multiplicity", 2}, {"reference", "UHF"},
                      {"method", "HF"}, {"basis", "6-31G*"}, {"threads", 1}, {"printLevel", 0}};
    auto with = [](json j, const json& extra) {
        for (auto it = extra.begin(); it != extra.end(); ++it) j[it.key()] = it.value();
        return j;
    };

    // R-01: the single point of opt+freq+sp starts from the alpha and the beta orbitals of the
    // optimisation; 27.0 took both from the alpha ones and converged to an excited UHF solution
    // (UMP2 -55.6128166806 E_h with "Normal termination"). Reference: PySCF 2.15.1 UMP2/6-31G*
    // (Cartesian d) at this geometry.
    {
        const json r = run_logged("NH2 UHF/6-31G* opt+freq+sp UMP2", with(uhf, {{"job", "opt+freq+sp"}, {"spMethod", "MP2"}}));
        CHECK(r["error"].is_null());
        if (r["error"].is_null()) {
            CHECK(r["job"]["termination"] == "normal");
            check_max("NH2 UHF/6-31G* opt+freq+sp: final UMP2 energy vs PySCF (E_h)",
                      std::fabs(r["job"]["finalEnergy"].get<double>() - (-55.6933735956)), 1e-6);
        }
    }
    // R-01: numerical Hessian (displaced UHF gradients from the orbitals of the reference point)
    // against the analytic UHF Hessian (1711.08, 3607.47, 3708.05 cm-1; 27.0: 1769.44, 3619.34,
    // 3747.80 cm-1 and ZPE 0.02081465 instead of 0.02056412 E_h).
    // R-03: q_el = 2 for the doublet. 27.0: q_el = 1, S = 188.3840 J/(mol K), G correction
    // 0.00295012 E_h; expected 194.1472 J/(mol K) (= 188.3840 + R ln 2) and 0.00229566 E_h
    // (independent rigid-rotor/harmonic-oscillator recomputation of the review).
    {
        const json a = run_logged("NH2 UHF/6-31G* freq (analytic Hessian)", with(uhf, {{"job", "freq"}, {"hessian", "analytic"}}));
        const json n = run_logged("NH2 UHF/6-31G* freq (numerical Hessian)", with(uhf, {{"job", "freq"}, {"hessian", "numerical"}}));
        CHECK(a["error"].is_null() && n["error"].is_null());
        if (a["error"].is_null() && n["error"].is_null()) {
            CHECK(a["frequencies"]["analytic"] == true && n["frequencies"]["analytic"] == false);
            check_max("NH2 UHF/6-31G* analytic Hessian: wavenumbers vs 1711.08, 3607.47, 3708.05 (cm-1)",
                      worst_difference(wavenumbers(a), {1711.08, 3607.47, 3708.05}), 0.005);
            // step error of the Cartesian numerical Hessian: 0.2 cm-1 as for HOCl in test_custom.cpp
            check_max("NH2 UHF/6-31G* numerical vs analytic Hessian: wavenumbers (cm-1)",
                      worst_difference(wavenumbers(n), wavenumbers(a)), 0.2);
            check_max("NH2 UHF/6-31G* numerical Hessian: ZPE vs 0.02056412 E_h",
                      std::fabs(jmol_to_hartree(n["thermochemistry"]["zeroPointEnergy"].get<double>()) - 0.02056412), 1e-6);
            const json& t = a["thermochemistry"];
            const double R = psilab::codata2018::kGasConstant;
            check_max("NH2 doublet: q_el = 2", std::fabs(t["terms"]["electronic"]["q"].get<double>() - 2.0), 0.0);
            check_max("NH2 doublet: S_el = R ln 2 (J/(mol K))",
                      std::fabs(t["terms"]["electronic"]["entropy"].get<double>() - R * std::log(2.0)), 1e-10);
            check_max("NH2 doublet: S vs 194.1472 J/(mol K)", std::fabs(t["terms"]["total"]["entropy"].get<double>() - 194.1472), 1e-4);
            check_max("NH2 doublet: thermal correction to G vs 0.00229566 E_h",
                      std::fabs(jmol_to_hartree(t["corrections"]["gibbs"].get<double>()) - 0.00229566), 1e-8);
            CHECK(contains(a["output"].get<std::string>(), "doublet (q_el = 2)"));
        }
    }
    // R-01: optimisation from a rough start; 27.0 alternated between two UHF solutions (-55.5330
    // and -55.4704 E_h) and stopped after 50 steps.
    {
        const json r = run_logged("NH2 UHF/6-31G opt from a rough start",
                                  {{"molecule", "custom"}, {"atoms", atoms_json({{"N", {0.0, 0.0, 0.149}}, {"H", {0.0, 0.80, -0.52}},
                                                                                 {"H", {0.0, -0.80, -0.52}}})},
                                   {"multiplicity", 2}, {"reference", "UHF"}, {"method", "HF"}, {"basis", "6-31G"},
                                   {"job", "opt"}, {"threads", 1}, {"printLevel", 0}});
        CHECK(r["error"].is_null());
        if (r["error"].is_null()) {
            CHECK(r["optimization"]["converged"] == true);
            double rise = 0.0;
            const json& hist = r["optimization"]["history"];
            for (std::size_t k = 1; k < hist.size(); ++k)
                rise = std::max(rise, hist[k]["energy"].get<double>() - hist[k - 1]["energy"].get<double>());
            check_max("NH2 UHF/6-31G opt: largest energy rise between steps (E_h)", rise, 1e-8);
            check_max("NH2 UHF/6-31G opt: final energy vs -55.533 E_h",
                      std::fabs(r["optimization"]["finalEnergy"].get<double>() - (-55.533)), 1e-3);
        }
    }
    // R-01: rigid scan of a diatomic doublet (each point from the orbitals of the previous one);
    // 27.0 stopped at the last point ("did not converge"). Reference: PySCF 2.15.1 UHF/6-31G with
    // stability following (the stable UHF solution at each point). An energy job at 1.37 angstrom
    // from the SAD guess: DIIS does not converge (WP1 read its last iterate, -75.2854572152 E_h, as a
    // higher UHF solution; no such solution exists, batch B2); the quadratically convergent SCF, to which run_scf
    // switches (29.0; 28.0: a second attempt with a level shift), reaches the PySCF solution below (test_scf_stability.cpp).
    {
        const json r = run_logged("OH UHF/6-31G rigid scan 0.97-1.37 angstrom",
                                  {{"molecule", "custom"}, {"atoms", atoms_json({{"O", {0.0, 0.0, 0.0}}, {"H", {0.0, 0.0, 0.97}}})},
                                   {"multiplicity", 2}, {"reference", "UHF"}, {"method", "HF"}, {"basis", "6-31G"},
                                   {"threads", 1}, {"printLevel", 0}, {"job", "scan"}, {"scan", "1 2 S 4 0.1"}});
        const std::vector<double> pyscf = {-75.3631682496, -75.3552890695, -75.3385004359, -75.3191479717, -75.3034313000};
        CHECK(r["error"].is_null());
        if (r["error"].is_null()) {
            std::vector<double> e;
            for (const auto& p : r["scan"]["points"]) e.push_back(p["energy"].get<double>());
            CHECK(e.size() == 5);
            check_max("OH UHF/6-31G rigid scan 0.97-1.37 angstrom: energies vs PySCF (E_h)", worst_difference(e, pyscf), 1e-7);
        }
    }
    // R-01: relaxed scan (each constrained optimisation from the orbitals of the previous point)
    {
        const json r = run_logged("NH2 UHF/6-31G relaxed scan of the angle",
                                  with(uhf, {{"basis", "6-31G"}, {"job", "scan"}, {"scan", "2 1 3 S 1 10"}}));
        CHECK(r["error"].is_null());
        if (r["error"].is_null()) {
            CHECK(r["scan"]["converged"] == true);
            double rise = 0.0;
            for (const auto& p : r["scan"]["points"]) {
                CHECK(p["converged"] == true);
                const json& s = p["optimizationSteps"];
                for (std::size_t k = 1; k < s.size(); ++k)
                    rise = std::max(rise, s[k]["energy"].get<double>() - s[k - 1]["energy"].get<double>());
            }
            check_max("NH2 UHF/6-31G relaxed scan: largest energy rise between steps (E_h)", rise, 1e-8);
        }
    }

    // R-03 (R-15): triplet thermochemistry, CH2 (3B1) UHF/6-31G opt+freq, against the
    // independent rigid-rotor/harmonic-oscillator formulas above with q_el = 3
    {
        const json r = run_logged("CH2 triplet UHF/6-31G opt+freq",
                                  {{"molecule", "custom"},
                                   {"atoms", atoms_json({{"C", {0.0, 0.0, 0.0}}, {"H", {0.0, 0.95, 0.55}}, {"H", {0.0, -0.95, 0.55}}})},
                                   {"multiplicity", 3}, {"reference", "UHF"}, {"method", "HF"}, {"basis", "6-31G"},
                                   {"job", "opt+freq"}, {"threads", 1}, {"printLevel", 0}});
        CHECK(r["error"].is_null());
        if (r["error"].is_null()) {
            const json& t = r["thermochemistry"];
            std::array<double, 3> I{};
            for (std::size_t k = 0; k < 3; ++k) I[k] = t["moments"][k].get<double>();
            const RRHO x = rrho(t["mass"].get<double>(), I, t["linear"].get<bool>(), t["symmetryNumber"].get<int>(),
                                wavenumbers(r), 3);
            CHECK(t["symmetryNumber"] == 2 && t["linear"] == false && t["excludedModes"] == 0);
            check_max("CH2 triplet: q_el = 3", std::fabs(t["terms"]["electronic"]["q"].get<double>() - 3.0), 0.0);
            check_max("CH2 triplet: S vs independent RRHO with q_el = 3 (J/(mol K))",
                      std::fabs(t["terms"]["total"]["entropy"].get<double>() - x.entropy), 1e-6);
            check_max("CH2 triplet: correction to G vs independent RRHO with q_el = 3 (J/mol)",
                      std::fabs(t["corrections"]["gibbs"].get<double>() - x.gibbs), 1e-4);
            CHECK(contains(r["output"].get<std::string>(), "triplet (q_el = 3)"));
        }
    }

    // R-02: CO2 HF/6-31G, linear only to within 1e-6 angstrom; 27.0 projected out one component
    // of the degenerate bend (3 vibrations, ZPE 0.01011169 E_h). Expected: the values of the
    // exactly linear molecule, 656.56 (x2), 1407.46, 2374.50 cm-1, ZPE 0.01160745 E_h.
    const std::vector<double> co2_ref = {656.56, 656.56, 1407.46, 2374.50};
    const json co2 = {{"molecule", "custom"}, {"method", "HF"}, {"basis", "6-31G"}, {"threads", 1}, {"printLevel", 0}};
    {
        const json lin = run_logged("CO2 HF/6-31G freq, linear",
                                    with(co2, {{"job", "freq"}, {"atoms", atoms_json({{"C", {0.0, 0.0, 0.0}}, {"O", {0.0, 0.0, 1.16100694}},
                                                                                      {"O", {0.0, 0.0, -1.16100694}}})}}));
        const json eps = run_logged("CO2 HF/6-31G freq, C 1e-6 angstrom off the axis",
                                    with(co2, {{"job", "freq"}, {"atoms", atoms_json({{"C", {0.000001, 0.0, 0.0}}, {"O", {0.0, 0.0, 1.16100694}},
                                                                                      {"O", {0.0, 0.0, -1.16100694}}})}}));
        CHECK(lin["error"].is_null() && eps["error"].is_null());
        if (lin["error"].is_null() && eps["error"].is_null()) {
            CHECK(lin["frequencies"]["vibrations"] == 4 && eps["frequencies"]["vibrations"] == 4);
            check_max("CO2 linear: wavenumbers vs 656.56 (x2), 1407.46, 2374.50 (cm-1)", worst_difference(wavenumbers(lin), co2_ref), 0.005);
            check_max("CO2 1e-6 angstrom off the axis: wavenumbers vs the linear molecule (cm-1)",
                      worst_difference(wavenumbers(eps), wavenumbers(lin)), 1e-3);
            check_max("CO2 1e-6 angstrom off the axis: ZPE vs 0.01160745 E_h",
                      std::fabs(jmol_to_hartree(eps["thermochemistry"]["zeroPointEnergy"].get<double>()) - 0.01160745), 1e-8);
            CHECK(contains(eps["output"].get<std::string>(), "Linear molecule: 4 vibrations (3N - 5)"));
        }
    }
    // R-02: opt+freq from 170 degrees (27.0: ends at 179.999956 degrees with 3 vibrations)
    {
        const json r = run_logged("CO2 HF/6-31G opt+freq from 170 degrees",
                                  with(co2, {{"job", "opt+freq"}, {"atoms", atoms_json({{"C", {0.0, 0.0, 0.0}}, {"O", {0.10458689, 0.0, 1.19543364}},
                                                                                       {"O", {0.10458689, 0.0, -1.19543364}}})}}));
        CHECK(r["error"].is_null());
        if (r["error"].is_null()) {
            CHECK(r["frequencies"]["vibrations"] == 4 && r["frequencies"]["linear"] == true);
            check_max("CO2 opt+freq from 170 degrees: wavenumbers vs the linear molecule (cm-1)", worst_difference(wavenumbers(r), co2_ref), 0.05);
            check_max("CO2 opt+freq from 170 degrees: ZPE vs 0.01160745 E_h",
                      std::fabs(jmol_to_hartree(r["thermochemistry"]["zeroPointEnergy"].get<double>()) - 0.01160745), 2e-7);
        }
    }
    // R-02: HCN started bent (27.0: 3 vibrations, 882.79, 2362.22, 3697.36 cm-1)
    {
        const json r = run_logged("HCN HF/6-31G opt+freq from a bent start",
                                  with(co2, {{"job", "opt+freq"}, {"atoms", atoms_json({{"H", {0.18, 0.0, -1.05}}, {"C", {0.0, 0.0, 0.0}},
                                                                                       {"N", {0.0, 0.0, 1.15}}})}}));
        CHECK(r["error"].is_null());
        if (r["error"].is_null()) {
            const std::vector<double> w = wavenumbers(r);
            CHECK(r["frequencies"]["vibrations"] == 4 && w.size() == 4);
            if (w.size() == 4) check_max("HCN opt+freq from a bent start: degenerate bend (cm-1)", std::fabs(w[0] - w[1]), 0.05);
        }
    }
    // R-17: CO2 bent by 0.1 degrees (O-C-O 179.9 degrees) is treated as linear by the harmonic
    // analysis; its point group must then be D-infinity-h with symmetry number 2 (27.0: C-infinity-v, 1)
    {
        const json r = run_logged("CO2 HF/6-31G freq at 179.9 degrees",
                                  with(co2, {{"job", "freq"}, {"atoms", atoms_json({{"C", {0.0, 0.0, 0.0}}, {"O", {0.00101229, 0.0, 1.15999956}},
                                                                                   {"O", {0.00101229, 0.0, -1.15999956}}})}}));
        CHECK(r["error"].is_null());
        if (r["error"].is_null()) {
            CHECK(r["frequencies"]["linear"] == true && r["thermochemistry"]["linear"] == true);
            CHECK(r["thermochemistry"]["symmetryNumber"] == 2);
            CHECK(r["frequencies"]["vibrations"] == 4);
            CHECK(contains(r["output"].get<std::string>(), "Point group D\xE2\x88\x9Eh"));
        }
    }
}

int main() {
    std::setvbuf(stdout, nullptr, _IOLBF, 0);  // progress visible in CI logs
    // full mode (manual "full" CI job): PSILAB_TEST_MAX_NBF > 200, as for the other test programs
    // (28.0, R-11: 27.0 used >= 100 here; a value that does not parse is an error)
    psilab_test::print_limits();
    const bool full = psilab_test::full_mode();
    psilab_test::CaseCount full_cases("full-mode jobs (LiH CCSDT and CCSDTQ opt+freq, H2O CCSDT freq)",
                                      "PSILAB_TEST_MAX_NBF > 200", false);
    const std::string data = PSILAB_TEST_DATA_DIR;
    const json opt_ref = json::parse(read_file(data + "/optimization_reference.json"))["cases"];
    const json freq_ref = json::parse(read_file(data + "/frequency_reference.json"))["cases"];

    // ---- job types and validation
    CHECK(psilab::canonical_job_type("OPT FREQ") == "opt+freq");
    CHECK(psilab::canonical_job_type("optfreq") == "opt+freq");
    CHECK(psilab::canonical_job_type("Opt+Freq+SP") == "opt+freq+sp");
    CHECK(psilab::canonical_job_type("5") == "opt+freq+sp");
    CHECK(psilab::canonical_job_type("frequencies") == "freq");
    CHECK(psilab::canonical_job_type("sp") == "energy");
    CHECK(psilab::canonical_job_type("scan") == "scan");  // 7.0
    CHECK(psilab::canonical_job_type("sweep").empty());
    CHECK(psilab::canonical_job_type("Opt=TS") == "ts" && psilab::canonical_job_type("ts+freq") == "ts+freq");  // 7.3
    CHECK(psilab::canonical_job_type("TS FREQ SP") == "ts+freq+sp" && psilab::canonical_job_type("9") == "ts+freq+sp");
    {
        json bad = run({{"molecule", "H2"}, {"job", "sweep"}});
        CHECK(contains(bad["error"].get<std::string>(), "job must be energy, opt, freq, opt+freq, opt+freq+sp, scan, ts, ts+freq or ts+freq+sp"));
        bad = run({{"molecule", "HeH+"}, {"job", "opt"}});
        CHECK(contains(bad["error"].get<std::string>(), "HeH+ in an STO-nG basis (Szabo–Ostlund) supports only the energy job"));
        bad = run({{"molecule", "H2"}, {"job", "freq"}, {"temperature", -5.0}});
        CHECK(contains(bad["error"].get<std::string>(), "temperature"));
        bad = run({{"molecule", "H2"}, {"job", "opt"}, {"optConvergence", "loose"}});
        CHECK(contains(bad["error"].get<std::string>(), "optConvergence must be normal or tight"));
        bad = run({{"molecule", "H2"}, {"job", "opt+freq+sp"}, {"spMethod", "MP7"}});  // 15.0: MP2 is a method
        CHECK(contains(bad["error"].get<std::string>(), "spMethod"));
        // HeH+ energy: the 4.0 path, no job output
        const json heh = run({{"molecule", "HeH+"}});
        CHECK(heh["error"].is_null() && !heh["hf"].is_null());
        CHECK(contains(heh["report"].get<std::string>(), "STO-3G FOR ATOMIC NUMBERS"));
    }

    // ---- every job type, RHF/aug-cc-pVDZ, against PySCF
    std::printf("Job types with RHF/aug-cc-pVDZ (PySCF + geomeTRIC, PySCF Hessians and thermochemistry)\n");
    const std::vector<std::string> jobs = {"energy", "opt", "freq", "opt+freq", "opt+freq+sp"};
    struct Mol {
        std::string name, basis;
    };
    for (const Mol& mol : {Mol{"H2", "aug-cc-pVTZ"}, Mol{"LiH", "aug-cc-pVDZ"}, Mol{"H2O", "aug-cc-pVDZ"}}) {
        const json* oref = find_case(opt_ref, mol.name, mol.basis, "RHF");
        const json* fref = find_case(freq_ref, mol.name, mol.basis, "RHF");
        // geometry of the frequency reference (bohr, degrees)
        double fR = 0.0, fangle = 104.52;
        if (fref) {
            const auto& a = (*fref)["atoms"];
            auto pos = [&](int i, int k) { return a[i][1][k].get<double>(); };
            auto dist = [&](int i, int j) {
                double d = 0.0;
                for (int k = 0; k < 3; ++k) d += (pos(i, k) - pos(j, k)) * (pos(i, k) - pos(j, k));
                return std::sqrt(d);
            };
            fR = dist(0, 1);
            if (mol.name == "H2O") {
                double dot = 0.0;
                for (int k = 0; k < 3; ++k) dot += (pos(1, k) - pos(0, k)) * (pos(2, k) - pos(0, k));
                fangle = std::acos(dot / (dist(0, 1) * dist(0, 2))) * 180.0 / 3.14159265358979323846;
            }
        }
        auto compare_frequencies = [&](const std::string& label, const json& r, double tol_cm) {
            const json& f = r["frequencies"];
            const auto& fr = (*fref)["frequencies"];
            CHECK(f["modes"].size() == fr.size());
            double worst = 0.0;
            for (std::size_t k = 0; k < fr.size() && k < f["modes"].size(); ++k)
                worst = std::max(worst, std::fabs(f["modes"][k]["wavenumber"].get<double>() - fr[k].get<double>()));
            check_max("  " + label + ": wavenumbers vs PySCF analytic Hessian (cm-1)", worst, tol_cm);
            const json& t = r["thermochemistry"];
            const json& pt = (*fref)["pyscf_thermo"];
            constexpr double kJmolPerEh = 2625499.639479;  // J/mol per E_h (CODATA 2018)
            check_max("  " + label + ": ZPE vs PySCF (E_h)",
                      std::fabs(t["zeroPointEnergy"].get<double>() / kJmolPerEh - pt["ZPE"].get<double>()), 3e-7);
            check_max("  " + label + ": S vs PySCF (J/(mol K))",
                      std::fabs(t["terms"]["total"]["entropy"].get<double>() - pt["S_tot"].get<double>() * kJmolPerEh), 0.01);
            check_max("  " + label + ": G vs PySCF (E_h)", std::fabs(t["totals"]["gibbs"].get<double>() - pt["G_tot"].get<double>()),
                      3e-6);
        };
        for (const auto& job : jobs) {
            json in = {{"molecule", mol.name}, {"basis", mol.basis}, {"method", "HF"}, {"job", job}, {"optConvergence", "tight"}};
            if (job == "freq" && fref) {
                in["R"] = fR;
                in["angle"] = fangle;
            }
            const json r = run_logged(mol.name + " RHF/" + mol.basis + " " + job, in);
            CHECK(r["error"].is_null());
            CHECK(r["job"]["type"] == job);
            CHECK(r["job"]["termination"] == "normal");
            const std::string out = r["output"].is_string() ? r["output"].get<std::string>() : "";
            CHECK(contains(out, "Normal termination of"));
            CHECK(contains(out, "---- Input"));
            CHECK(contains(out, "Atomic charges (SCF density)"));
            CHECK(contains(out, "Orbital energies"));
            CHECK(r["optimization"].is_null() == !psilab::job_has_optimization(job));
            CHECK(r["frequencies"].is_null() == !psilab::job_has_frequencies(job));
            CHECK(r["thermochemistry"].is_null() == !psilab::job_has_frequencies(job));
            CHECK(r["singlePoint"].is_null() == !psilab::job_has_single_point(job));
            if (psilab::job_has_optimization(job)) {
                const json& o = r["optimization"];
                CHECK(o["converged"].get<bool>());
                CHECK(contains(out, "Stationary point found"));
                CHECK(o["history"].size() == static_cast<std::size_t>(o["steps"].get<int>()));
                CHECK(o["history"][0]["deltaE"].is_null());
                if (oref) {
                    const json& g = o["finalGeometry"];
                    double dr = 0.0;
                    if (mol.name == "H2O") {
                        dr = std::max(std::fabs(angstrom(g, "R1") - (*oref)["R1"].get<double>()),
                                      std::fabs(angstrom(g, "R2") - (*oref)["R2"].get<double>()));
                        check_max("  " + mol.name + " " + job + ": angle vs PySCF + geomeTRIC (deg)",
                                  std::fabs(g["angle"].get<double>() - (*oref)["angle"].get<double>()), 2e-3);
                        CHECK(o["symmetricEnd"].get<bool>());
                    } else {
                        dr = std::fabs(angstrom(g, "R") - (*oref)["R"].get<double>());
                    }
                    check_max("  " + mol.name + " " + job + ": bond lengths vs PySCF + geomeTRIC (angstrom)", dr, 2e-5);
                    check_max("  " + mol.name + " " + job + ": energy vs PySCF + geomeTRIC (E_h)",
                              std::fabs(o["finalEnergy"].get<double>() - (*oref)["energy"].get<double>()), 1e-9);
                }
            }
            if (psilab::job_has_frequencies(job) && fref) {
                CHECK(r["frequencies"]["analytic"].get<bool>());
                CHECK(contains(out, "Thermochemistry (ideal gas, rigid rotor, harmonic oscillators)"));
                CHECK(contains(out, "Zero-point energy"));
                if (job == "freq") {
                    compare_frequencies(mol.name + " freq", r, 0.01);
                } else {
                    // at ΨLab's optimised geometry, if PySCF's reference is at the same minimum
                    const json& g = r["optimization"]["finalGeometry"];
                    if (std::fabs(g["R"].get<double>() - fR) * kBohr < 1e-4) compare_frequencies(mol.name + " " + job, r, 0.05);
                }
            }
            if (job == "opt+freq+sp") {
                CHECK(r["singlePoint"]["method"] == "RHF");
                const json& t = r["thermochemistry"];
                // same method and basis: the single point reproduces the optimised energy
                check_max("  " + mol.name + " opt+freq+sp: single point = optimised energy (E_h)",
                          std::fabs(r["singlePoint"]["energy"].get<double>() - r["optimization"]["finalEnergy"].get<double>()),
                          1e-9);
                check_max("  " + mol.name + " opt+freq+sp: G = E(SP) + thermal correction (E_h)",
                          std::fabs(t["totals"]["gibbs"].get<double>() -
                                    (r["job"]["finalEnergy"].get<double>() + t["corrections"]["gibbs"].get<double>() / 2625499.639479)),
                          1e-10);
            }
        }
    }
    {
        // frequencies at a non-stationary geometry: a warning in the output and the result
        const json r = run({{"molecule", "H2O"}, {"method", "HF"}, {"job", "freq"}});
        CHECK(r["error"].is_null());
        CHECK(contains(r["output"].get<std::string>(), "not a stationary point"));
        bool warned = false;
        for (const auto& w : r["job"]["warnings"])
            if (contains(w.get<std::string>(), "not a stationary point")) warned = true;
        CHECK(warned);
    }

    // ---- opt+freq+sp with a higher-level single point
    {
        std::printf("opt+freq+sp: H2O RHF/aug-cc-pVDZ geometry and frequencies, CCSD(T)/aug-cc-pVTZ single point\n");
        const json r = run_logged("H2O opt+freq+sp HF -> CCSD(T)/aug-cc-pVTZ",
                                  {{"molecule", "H2O"}, {"basis", "aug-cc-pVDZ"}, {"method", "HF"}, {"job", "opt+freq+sp"},
                                   {"spMethod", "CCSD(T)"}, {"spBasis", "aug-cc-pVTZ"}, {"optConvergence", "tight"}});
        CHECK(r["error"].is_null());
        CHECK(r["singlePoint"]["method"] == "CCSD(T)");
        CHECK(r["job"]["finalEnergyLabel"] == "CCSD(T)/aug-cc-pVTZ");
        const json& g = r["optimization"]["finalGeometry"];
        const json e = run({{"molecule", "H2O"}, {"basis", "aug-cc-pVTZ"}, {"method", "CCSD(T)"}, {"R", g["R"]}, {"angle", g["angle"]}});
        // both converge the amplitudes to 1e-9 (28.0, B10, OI-45; until B10 the energy job to 1e-8)
        check_max("  single point = CCSD(T)/aug-cc-pVTZ energy job at the optimised geometry (E_h)",
                  std::fabs(r["singlePoint"]["energy"].get<double>() - e["coupledCluster"]["totalEnergy"].get<double>()), 5e-9);
        const json& t = r["thermochemistry"];
        const double esp = r["singlePoint"]["energy"].get<double>();
        double worst = 0.0;
        for (const char* k : {"zeroPoint", "thermalEnergy", "enthalpy", "gibbs", "helmholtz"})
            worst = std::max(worst, std::fabs(t["totals"][k].get<double>() - (esp + t["corrections"][k].get<double>() / 2625499.639479)));
        check_max("  E+ZPE, U, H, G, A = E(CCSD(T)/aug-cc-pVTZ) + corrections of RHF/aug-cc-pVDZ (E_h)", worst, 1e-10);
        // the 4.0 fields describe the final (single-point) calculation
        CHECK(r["coupledCluster"]["method"] == "CCSD(T)" && r["basis"]["name"] == "aug-cc-pVTZ");
        const std::string out = r["output"].get<std::string>();
        CHECK(contains(out, "Single-point energy at the optimised geometry: CCSD(T)/aug-cc-pVTZ"));
    }

    // ---- correlated methods for H2 and LiH: exact identities
    // H2 (2 electrons): opt+freq with every method; CCSD = CCSDT = CCSDTQ = Full-CI, (T) = 0.
    // LiH (4 electrons): opt+freq with CCSD, CCSD(T) and Full-CI; in the full mode also CCSDT and
    // CCSDTQ with CCSDTQ = Full-CI. 29.0: the derivatives of CCSDT and CCSDTQ are analytic; for H2 with 100 MB
    // they do not fit, and the numerical ones run (gradients and Hessians from energies, as in 5.0-28.0).
    std::printf("Correlated methods: H2 (2 electrons) and LiH (4 electrons), aug-cc-pVDZ\n");
    {
        const std::vector<std::string> methods = {"CCSD", "CCSD(T)", "CCSDT", "CCSDTQ", "FCI"};
        for (const std::string mol : {"H2", "LiH"}) {
            std::vector<json> res(methods.size());
            std::vector<bool> ran(methods.size(), false);
            // Full-CI first: its geometry is the reference of the frequency-only runs
            for (int k = static_cast<int>(methods.size()) - 1; k >= 0; --k) {
                const std::string& m = methods[static_cast<std::size_t>(k)];
                const bool high = m == "CCSDT" || m == "CCSDTQ", numerical = high && mol == "H2";
                // LiH CCSDT and CCSDTQ: full mode only
                if (mol == "LiH" && high && !full) {
                    ++full_cases.skipped;
                    continue;
                }
                if (mol == "LiH" && high) ++full_cases.run;
                json in = {{"molecule", mol}, {"basis", "aug-cc-pVDZ"}, {"method", m}, {"job", "opt+freq"},
                           {"optConvergence", "tight"}};
                if (numerical) in["fciMemoryMB"] = 100;
                const json r = run_logged(mol + " " + m + "/aug-cc-pVDZ " + in["job"].get<std::string>(), in);
                CHECK(r["error"].is_null());
                CHECK(r["frequencies"]["modes"].size() == 1);
                // 10.0: CCSD, CCSD(T) and Full-CI analytic; CCSDT and CCSDTQ with too little memory from 2 displaced
                // energies
                CHECK(r["frequencies"]["analytic"].get<bool>() == !numerical);
                if (numerical) CHECK(r["frequencies"]["energyEvaluations"].get<int>() == 2);
                else CHECK(r["frequencies"]["gradientEvaluations"].get<int>() == 0);
                if (in["job"] == "opt+freq") {
                    CHECK(r["optimization"]["converged"].get<bool>());
                    CHECK(contains(r["optimization"]["gradient"].get<std::string>(), numerical ? "numerical" : "analytic"));
                }
                res[static_cast<std::size_t>(k)] = r;
                ran[static_cast<std::size_t>(k)] = true;
            }
            const json& fci = res.back();
            const double r_fci = fci["optimization"]["finalGeometry"]["R"].get<double>();
            const double w_fci = fci["frequencies"]["modes"][0]["wavenumber"].get<double>();
            const double e_fci = fci["optimization"]["finalEnergy"].get<double>();
            // 29.0: the analytic derivatives of CCSDT and CCSDTQ; reported as coupled cluster, with the largest amplitudes
            for (const std::string m : {"CCSDT", "CCSDTQ"}) {
                if (mol != "H2") break;
                const json r = run_logged("H2 " + m + "/aug-cc-pVDZ opt+freq, analytic",
                                          {{"molecule", "H2"}, {"basis", "aug-cc-pVDZ"}, {"method", m}, {"job", "opt+freq"}, {"optConvergence", "tight"}});
                CHECK(r["error"].is_null() && r["frequencies"]["analytic"].get<bool>() && r["frequencies"]["energyEvaluations"].get<int>() == 0);
                CHECK(contains(r["optimization"]["gradient"].get<std::string>(), "analytic (" + m));
                CHECK(r["correlated"].is_null() && r["coupledCluster"]["leadingAmplitudes"].size() == 12);
                check_max("  H2 " + m + " (analytic) = Full-CI: R_e (angstrom)",
                          std::fabs(r["optimization"]["finalGeometry"]["R"].get<double>() - r_fci) * kBohr, 1e-6);
                check_max("  H2 " + m + " (analytic) = Full-CI: wavenumber (cm-1)",
                          std::fabs(r["frequencies"]["modes"][0]["wavenumber"].get<double>() - w_fci), 0.05);
            }
            for (std::size_t k = 0; k + 1 < methods.size(); ++k) {
                if (!ran[k]) continue;
                const bool exact = mol == "H2" || methods[k] == "CCSDTQ";
                if (!exact) continue;
                const bool numerical = mol == "H2" && (methods[k] == "CCSDT" || methods[k] == "CCSDTQ");
                const json& r = res[k];
                const double dw = std::fabs(r["frequencies"]["modes"][0]["wavenumber"].get<double>() - w_fci);
                if (!r["optimization"].is_null()) {
                    const double dr = std::fabs(r["optimization"]["finalGeometry"]["R"].get<double>() - r_fci) * kBohr;
                    const double de = std::fabs(r["optimization"]["finalEnergy"].get<double>() - e_fci);
                    check_max("  " + mol + " " + methods[k] + " = Full-CI: R_e (angstrom)", dr, numerical ? 5e-5 : 1e-6);
                    check_max("  " + mol + " " + methods[k] + " = Full-CI: energy at R_e (E_h)", de, numerical ? 1e-8 : 1e-9);
                } else {
                    check_max("  " + mol + " " + methods[k] + " = Full-CI: energy at the Full-CI R_e (E_h)",
                              std::fabs(r["frequencies"]["energy"].get<double>() - e_fci), 1e-9);
                }
                check_max("  " + mol + " " + methods[k] + " = Full-CI: wavenumber (cm-1)", dw, numerical ? 0.5 : 0.05);
            }
            if (mol == "LiH") {
                // LiH CCSD(T) and Full-CI against PySCF + geomeTRIC
                for (const std::string m : {"CCSD(T)", "FCI"}) {
                    const json* ref = find_case(opt_ref, "LiH", "aug-cc-pVDZ", m);
                    const json& r = res[m == "FCI" ? 4 : 1];
                    if (!ref) continue;
                    check_max("  LiH " + m + ": R_e vs PySCF + geomeTRIC (angstrom)",
                              std::fabs(angstrom(r["optimization"]["finalGeometry"], "R") - (*ref)["R"].get<double>()), 2e-5);
                }
            }
        }
    }

    // ---- H2O with CCSD and CCSD(T)
    std::printf("H2O opt+freq with CCSD and CCSD(T)/aug-cc-pVDZ (analytic gradients and Hessians)\n");
    for (const std::string m : {"CCSD", "CCSD(T)"}) {
        const json r = run_logged("H2O " + m + "/aug-cc-pVDZ opt+freq",
                                  {{"molecule", "H2O"}, {"basis", "aug-cc-pVDZ"}, {"method", m}, {"job", "opt+freq"},
                                   {"optConvergence", "tight"}});
        CHECK(r["error"].is_null());
        const json* ref = find_case(opt_ref, "H2O", "aug-cc-pVDZ", m);
        if (ref) {
            const json& g = r["optimization"]["finalGeometry"];
            check_max("  H2O " + m + ": R(O–H) vs PySCF + geomeTRIC (angstrom)",
                      std::fabs(angstrom(g, "R1") - (*ref)["R1"].get<double>()), 2e-5);
            check_max("  H2O " + m + ": angle vs PySCF + geomeTRIC (deg)", std::fabs(g["angle"].get<double>() - (*ref)["angle"].get<double>()),
                      2e-3);
        }
        CHECK(r["frequencies"]["analytic"].get<bool>());
        CHECK(contains(r["optimization"]["initialHessian"].get<std::string>(), "analytic " + m + " Hessian"));
        CHECK(contains(r["frequencies"]["intensityDescription"].get<std::string>(), "analytic"));
        CHECK(r["frequencies"]["intensities"].get<bool>());
        CHECK(r["frequencies"]["modes"].size() == 3);
        const auto& est = r["job"]["estimate"]["steps"];
        // 3 internal directions and 3 field components
        CHECK(est.size() == 2 && est[1]["evaluations"].get<int>() == 6 && est[1]["evaluationKind"] == "responses");
    }

    // ---- 10.0: analytic vs numerical Hessians of the same job, the analytic initial Hessian
    std::printf("H2O CCSD/aug-cc-pVDZ frequencies: analytic and numerical Hessian; analytic initial Hessian\n");
    {
        const json in = {{"molecule", "H2O"}, {"basis", "aug-cc-pVDZ"}, {"method", "CCSD"}, {"job", "freq"}};
        json inn = in;
        inn["hessian"] = "numerical";
        const json a = run_logged("H2O CCSD/aug-cc-pVDZ freq, analytic Hessian", in);
        // 11.0: the enthalpy is defined as H = U + pV (ideal gas: pV = RT per mole)
        CHECK(contains(a["output"].get<std::string>(), "Thermal correction to H = U + pV"));
        CHECK(!contains(a["output"].get<std::string>(), "U + kT"));
        {
            const json& tc = a["thermochemistry"]["corrections"];
            check_max("  H - U = pV = RT of one mole of ideal gas at 298.15 K (J/mol)",
                      std::fabs(tc["enthalpy"].get<double>() - tc["thermalEnergy"].get<double>() -
                                psilab::codata2018::kGasConstant * 298.15),
                      1e-6);
        }
        const json n = run_logged("H2O CCSD/aug-cc-pVDZ freq, numerical Hessian", inn);
        CHECK(a["error"].is_null() && n["error"].is_null());
        CHECK(a["frequencies"]["analytic"].get<bool>() && !n["frequencies"]["analytic"].get<bool>());
        CHECK(n["frequencies"]["gradientEvaluations"].get<int>() == 6);
        double dw = 0.0, di = 0.0;
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& ma = a["frequencies"]["modes"][k];
            const auto& mn = n["frequencies"]["modes"][k];
            dw = std::max(dw, std::fabs(ma["wavenumber"].get<double>() - mn["wavenumber"].get<double>()));
            di = std::max(di, std::fabs(ma["irIntensity"].get<double>() - mn["irIntensity"].get<double>()));
        }
        // the numerical Hessian (central differences, 0.005 bohr) is accurate to about 3e-5 E_h/bohr^2
        check_max("  analytic vs numerical CCSD Hessian: wavenumbers (cm-1)", dw, 0.5);
        check_max("  analytic vs numerical CCSD Hessian: IR intensities (km/mol)", di, 0.05);
        const json bad = run({{"molecule", "H2"}, {"job", "freq"}, {"hessian", "exact"}});
        CHECK(contains(bad["error"].get<std::string>(), "hessian must be analytic or numerical"));
        const json bad2 = run({{"molecule", "H2"}, {"job", "opt"}, {"initialHessian", "unit"}});
        CHECK(contains(bad2["error"].get<std::string>(), "initialHessian must be auto, analytic or model"));
        const json o = run_logged("H2O CCSD/aug-cc-pVDZ opt, analytic initial Hessian",
                                  {{"molecule", "H2O"}, {"basis", "aug-cc-pVDZ"}, {"method", "CCSD"}, {"job", "opt"},
                                   {"R", 1.9}, {"angle", 112.0}, {"initialHessian", "analytic"}});
        CHECK(o["error"].is_null() && o["optimization"]["converged"].get<bool>());
        CHECK(contains(o["optimization"]["initialHessian"].get<std::string>(), "analytic CCSD Hessian"));
        const json om = run_logged("H2O CCSD/aug-cc-pVDZ opt, model initial Hessian",
                                   {{"molecule", "H2O"}, {"basis", "aug-cc-pVDZ"}, {"method", "CCSD"}, {"job", "opt"},
                                    {"R", 1.9}, {"angle", 112.0}, {"initialHessian", "model"}});
        CHECK(om["error"].is_null() && om["optimization"]["converged"].get<bool>());
        CHECK(contains(om["optimization"]["initialHessian"].get<std::string>(), "Lindh"));
        std::printf("     optimisation from the analytic CCSD Hessian: %s steps\n", o["optimization"]["steps"].dump().substr(0, 40).c_str());
    }

    // ---- refusals and estimates
    std::printf("Refusals and estimates\n");
    {
        // with 4 GB the CCSDTQ energy of H2O/aug-cc-pVDZ (5.5 GB) is not possible
        json r = run({{"molecule", "H2O"}, {"method", "CCSDTQ"}, {"job", "freq"}});
        CHECK(!r["error"].is_null() && contains(r["error"].get<std::string>(), "CCSDTQ is not possible here"));
        CHECK(r["job"]["termination"] == "refused");
        CHECK(contains(r["output"].get<std::string>(), "NOT POSSIBLE"));
        CHECK(contains(r["output"].get<std::string>(), "Error termination"));
        // 29.0: with 8 GB the energy is possible, and the derivatives from energies (until 28.0 refused for CCSDTQ of
        // H2O); whether the job fits into three days depends on the number of threads. In a small basis set
        // everything is analytic
        r = run({{"molecule", "H2O"}, {"method", "CCSDTQ"}, {"job", "freq"}, {"estimateOnly", true}, {"fciMemoryMB", 8192}});
        CHECK(r["job"]["estimate"]["steps"][0]["evaluations"].get<int>() == 19);
        CHECK(contains(r["job"]["estimate"]["steps"][0]["how"].get<std::string>(), "9 CCSDTQ energies"));
        CHECK(r["job"]["estimate"]["refusal"].is_null() || contains(r["job"]["estimate"]["refusal"].get<std::string>(), "limit: three days"));
        r = run({{"molecule", "H2O"}, {"method", "CCSDTQ"}, {"basis", "6-31G"}, {"job", "opt"}, {"estimateOnly", true}});
        CHECK(r["job"]["estimate"]["refusal"].is_null() && r["job"]["estimate"]["steps"][0]["analytic"] == true);
        CHECK(contains(r["job"]["estimate"]["steps"][0]["how"].get<std::string>(), "string-based code"));
        r = run({{"molecule", "H2O"}, {"method", "CCSDTQ"}, {"job", "energy"}, {"estimateOnly", true}, {"fciMemoryMB", 8192}});
        CHECK(r["job"]["estimate"]["refusal"].is_null());
        r = run({{"molecule", "H2O"}, {"method", "CCSDTQ"}, {"job", "energy"}, {"estimateOnly", true}});
        CHECK(contains(r["job"]["estimate"]["refusal"].get<std::string>(), "CCSDTQ is not possible here"));
        r = run({{"molecule", "H2O"}, {"method", "FCI"}, {"job", "opt+freq"}});
        // 29.0: until 28.0 "impossible in every basis set offered", which is wrong for small ones
        CHECK(!r["error"].is_null() && contains(r["error"].get<std::string>(), "Full-CI is not possible here: 10 electrons (5 alpha, 5 beta) in 41 orbitals") &&
              contains(r["error"].get<std::string>(), "feasible only for few electrons in small basis sets"));
        // job 5 with an impossible single point is refused before anything runs
        r = run({{"molecule", "H2O"}, {"method", "HF"}, {"job", "opt+freq+sp"}, {"spMethod", "FCI"}});
        CHECK(!r["error"].is_null() && contains(r["error"].get<std::string>(), "single-point step is not possible"));
        CHECK(r["optimization"].is_null());
        // numerical Hessians: counts of energies and gradients
        r = run({{"molecule", "H2O"}, {"method", "CCSDT"}, {"job", "freq"}, {"estimateOnly", true}});
        auto st = r["job"]["estimate"]["steps"][0];
        CHECK(st["evaluationKind"] == "energies" && st["evaluations"].get<int>() == 19 && !st["analytic"].get<bool>());
        CHECK(contains(st["how"].get<std::string>(), "9 CCSDT energies") && contains(st["how"].get<std::string>(), "10 finite-field"));
        // 10.0: LiH CCSD(T) analytic (1 internal direction and 3 field components); numerical on request
        r = run({{"molecule", "LiH"}, {"method", "CCSD(T)"}, {"job", "freq"}, {"estimateOnly", true}});
        st = r["job"]["estimate"]["steps"][0];
        CHECK(st["analytic"].get<bool>() && st["evaluationKind"] == "responses" && st["evaluations"].get<int>() == 4);
        r = run({{"molecule", "LiH"}, {"method", "CCSD(T)"}, {"job", "freq"}, {"estimateOnly", true}, {"hessian", "numerical"}});
        st = r["job"]["estimate"]["steps"][0];
        CHECK(st["evaluationKind"] == "gradients" && st["evaluations"].get<int>() == 2);
        r = run({{"molecule", "H2O"}, {"method", "HF"}, {"job", "opt+freq"}, {"estimateOnly", true}});
        st = r["job"]["estimate"]["steps"][1];
        CHECK(st["analytic"].get<bool>() && st["evaluationKind"] == "Hessians");
        CHECK(r["job"]["estimate"]["totalSeconds"].get<double>() > 0.0);
    }

    // ---- streaming, progress text, cancellation
    std::printf("Streamed output, progress text, cancellation\n");
    {
        psilab_job* job = psilab_job_create();
        std::string result;
        std::atomic<bool> done{false};
        std::thread worker([&] {
            char* r = psilab_run_job(json({{"molecule", "H2O"}, {"basis", "aug-cc-pVDZ"}, {"method", "HF"}, {"job", "opt+freq"},
                                           {"R", 1.9}, {"angle", 112.0}})
                                        .dump()
                                        .c_str(),
                                    job);
            result = r;
            psilab_free(r);
            done = true;
        });
        std::string streamed;
        long long offset = 0;
        int pieces = 0;
        std::set<std::string> progress;
        // 28.0 (OI-08): every read must return all output written so far (offset == total). Checked once
        // after the loop, so that the number of checks does not depend on how often the loop polls.
        bool offsets_consistent = true;
        while (true) {
            const bool finished = done.load();
            long long total = 0;
            char* t = psilab_job_output(job, offset, &total);
            const std::string piece = t ? t : "";
            psilab_free(t);
            if (!piece.empty()) ++pieces;
            streamed += piece;
            offset += static_cast<long long>(piece.size());
            offsets_consistent = offsets_consistent && offset == total;
            char* p = psilab_job_progress_text(job);
            if (p && *p) progress.insert(std::string(p).substr(0, 18));
            psilab_free(p);
            if (finished) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
        worker.join();
        CHECK(offsets_consistent);
        const json r = json::parse(result);
        CHECK(r["error"].is_null());
        CHECK(streamed == r["output"].get<std::string>());
        std::printf("     output read in %d pieces while the job ran (%zu bytes)\n", pieces, streamed.size());
        CHECK(pieces >= 5);
        bool step_seen = false;
        for (const auto& p : progress)
            if (p.rfind("Optimisation step", 0) == 0) step_seen = true;
        CHECK(step_seen);
        psilab_job_free(job);
    }
    {
        // cancel during the optimisation (from another thread)
        psilab_job* job = psilab_job_create();
        std::string result;
        std::thread worker([&] {
            char* r = psilab_run_job(json({{"molecule", "H2O"}, {"basis", "aug-cc-pVTZ"}, {"method", "HF"}, {"job", "opt+freq"},
                                           {"R", 1.9}, {"angle", 112.0}})
                                        .dump()
                                        .c_str(),
                                    job);
            result = r;
            psilab_free(r);
        });
        const auto t0 = Clock::now();
        while (psilab::seconds_since(t0) < 120.0) {
            char* t = psilab_job_output(job, 0, nullptr);
            const bool step2 = t && contains(t, "Optimisation step 2");
            psilab_free(t);
            if (step2) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        const auto tc = Clock::now();
        psilab_job_cancel(job);
        worker.join();
        const double latency = psilab::seconds_since(tc);
        const json r = json::parse(result);
        CHECK(r["error"] == "calculation cancelled");
        char* t = psilab_job_output(job, 0, nullptr);
        CHECK(t && contains(t, "Calculation cancelled"));
        CHECK(t && !contains(t, "Harmonic frequencies"));
        psilab_free(t);
        check_max("  cancellation latency during an optimisation step (s)", latency, 5.0);
        psilab_job_free(job);
    }

    // ---- 13.0: the appendix of the output file. The archive reproduces the result JSON (all but
    // "output") exactly; the basis set in full and the molecular orbitals are written before it
    {
        auto archive_of = [](const json& r) {
            const std::string text = r["output"].get<std::string>();
            const std::string a = psilab::archive_from_output_text(text);
            return a.empty() ? json() : json::parse(a);
        };
        // 28.0 (OI-01): open shells. UHF: alpha and beta orbitals, occupations 1/0; ROHF: 2/1/0 and a note
        // on the canonicalisation; the occupations of every set add up to the number of electrons.
        const std::vector<std::pair<std::string, json>> jobs = {
            {"H2O RHF opt+freq", {{"molecule", "H2O"}, {"method", "RHF"}, {"job", "opt+freq"}, {"R", 1.0}, {"angle", 110.0}}},
            {"LiH Full-CI energy", {{"molecule", "LiH"}, {"method", "FCI"}}},
            {"H2O CCSD energy", {{"molecule", "H2O"}, {"method", "CCSD"}}},
            {"O2 UHF energy", {{"molecule", "O2"}, {"method", "HF"}, {"reference", "UHF"}, {"basis", "STO-3G"}}},
            {"O2 ROHF energy", {{"molecule", "O2"}, {"method", "HF"}, {"reference", "ROHF"}, {"basis", "STO-3G"}}},
            {"Li ROHF Full-CI energy", {{"molecule", "Li"}, {"method", "FCI"}, {"reference", "ROHF"}, {"basis", "6-31G"}}},
        };
        for (const auto& [label, input] : jobs) {
            const json r = run_logged("13.0 archive: " + label, input);
            CHECK(r["error"].is_null());
            const std::string text = r["output"].get<std::string>();
            json a = archive_of(r);
            CHECK(a.is_object());
            if (!a.is_object()) continue;
            CHECK(a["archive"]["format"] == 1 && contains(a["archive"]["program"].get<std::string>(), psilab::kProgramVersion));
            a.erase("archive");
            json b = r;
            b.erase("output");
            CHECK(a == b);
            if (a != b)
                for (auto it = b.begin(); it != b.end(); ++it)
                    if (!a.contains(it.key()) || a[it.key()] != it.value()) std::printf("     differs: %s\n", it.key().c_str());
            // the readable appendix before the archive, the termination banner after it
            const std::size_t basis = text.find("---- Basis set in full"), mos = text.find("---- Molecular orbitals"),
                              arch = text.find("@@PSILAB-ARCHIVE-BEGIN 1"), term = text.find("Normal termination");
            CHECK(basis != std::string::npos && mos > basis && arch > mos && term > arch);
            if (input["method"] == "FCI") CHECK(contains(text, "natural orbitals"));
            // the orbital sets (OI-01)
            const std::string ref = r["rhf"]["reference"].get<std::string>();
            const int na = r["rhf"]["alphaElectrons"].get<int>(), nb = r["rhf"]["betaElectrons"].get<int>();
            const int nmo = static_cast<int>(r["rhf"]["orbitalEnergies"].size());
            const int electrons = r["molecule"]["electrons"].get<int>();
            CHECK(na + nb == electrons);
            const json& sets = r["orbitals"]["sets"];
            const std::size_t n_canonical = ref == "UHF" ? 2 : 1;
            CHECK(sets.size() == n_canonical + (input["method"] == "FCI" ? 1 : 0));
            if (sets.size() < n_canonical) continue;
            auto occupation_sum = [](const json& set) {
                double s = 0.0;
                for (const auto& o : set["orbitals"]) s += o["occupation"].get<double>();
                return s;
            };
            // HOMO at the last occupied orbital n_occ - 1; n_occ + up to ten virtual orbitals
            auto check_frontier = [&](const json& set, int nocc) {
                CHECK(static_cast<int>(set["orbitals"].size()) == std::min(nmo, nocc + 10));
                if (nocc >= 1) CHECK(set["orbitals"][nocc - 1]["label"] == "HOMO");
                if (nocc < nmo) CHECK(set["orbitals"][nocc]["label"] == "LUMO");
            };
            double canonical_sum = 0.0;
            for (std::size_t k = 0; k < n_canonical; ++k) {
                CHECK(sets[k]["kind"] == "canonical");
                canonical_sum += occupation_sum(sets[k]);
            }
            check_max("  " + label + ": canonical occupations - electrons", std::fabs(canonical_sum - electrons), 1e-12);
            if (ref == "RHF") {
                CHECK(contains(text, "RHF canonical orbitals") && !contains(text, "alpha orbitals"));
                CHECK(sets[0]["title"] == "RHF canonical orbitals");
                // 27.0's keys only (the RHF output is unchanged)
                CHECK(sets[0].size() == 4 && !sets[0].contains("spin") && !sets[0].contains("note"));
                check_frontier(sets[0], na);
                for (const auto& o : sets[0]["orbitals"]) {
                    const double occ = o["occupation"].get<double>();
                    CHECK(occ == (o["number"].get<int>() <= na ? 2.0 : 0.0));
                }
            } else if (ref == "UHF") {
                CHECK(contains(text, "UHF canonical alpha orbitals") && contains(text, "UHF canonical beta orbitals"));
                CHECK(!contains(text, "RHF canonical orbitals"));
                const int nocc[2] = {na, nb};
                const char* spin[2] = {"alpha", "beta"};
                for (int k = 0; k < 2; ++k) {
                    const json& set = sets[static_cast<std::size_t>(k)];
                    CHECK(set["title"] == std::string("UHF canonical ") + spin[k] + " orbitals");
                    CHECK(set["spin"] == spin[k] && !set.contains("note"));
                    check_frontier(set, nocc[k]);
                    for (const auto& o : set["orbitals"])
                        CHECK(o["occupation"].get<double>() == (o["number"].get<int>() <= nocc[k] ? 1.0 : 0.0));
                    std::printf("     %s %s orbitals: %zu, occupations %.0f\n", label.c_str(), spin[k],
                                set["orbitals"].size(), occupation_sum(set));
                }
                // the beta energies are those of the SCF (not the alpha ones)
                CHECK(sets[1]["orbitals"][0]["energy"].get<double>() == r["rhf"]["orbitalEnergiesBeta"][0].get<double>());
            } else {
                CHECK(ref == "ROHF");
                CHECK(contains(text, "ROHF canonical orbitals") && !contains(text, "RHF canonical orbitals"));
                CHECK(contains(text, "    Canonical ROHF orbitals are not unique"));  // the note, in the appendix
                const json& set = sets[0];
                CHECK(set["title"] == "ROHF canonical orbitals" && !set.contains("spin"));
                CHECK(set.contains("note") && contains(set["note"].get<std::string>(), "not unique"));
                check_frontier(set, na);
                for (const auto& o : set["orbitals"]) {
                    const int k = o["number"].get<int>();
                    CHECK(o["occupation"].get<double>() == (k <= nb ? 2.0 : (k <= na ? 1.0 : 0.0)));
                }
            }
            if (input["method"] == "FCI") {
                // natural orbitals: the occupations sum to the number of electrons (open shells too)
                const json& nat = sets.back();
                CHECK(nat["kind"] == "natural");
                double s = 0.0;
                for (double x : r["fullCI"]["naturalOccupations"].get<std::vector<double>>()) s += x;
                check_max("  " + label + ": Full-CI natural occupations - electrons", std::fabs(s - electrons), 1e-10);
            }
            // ASCII only between the markers (the JSON escapes non-ASCII characters)
            bool ascii = true;
            for (std::size_t k = arch; k < term; ++k) ascii = ascii && static_cast<unsigned char>(text[k]) < 128;
            CHECK(ascii);
        }
        CHECK(psilab::archive_from_output_text("no archive here").empty());
        CHECK(psilab::archive_from_output_text("@@PSILAB-ARCHIVE-BEGIN 1\n{\"a\":\r\n1}\r\n@@PSILAB-ARCHIVE-END\n") == "{\"a\":1}");
        CHECK(psilab::archive_from_output_text("@@PSILAB-ARCHIVE-BEGIN 1\n{\"a\":1}\n").empty());  // incomplete
    }

    test_open_shell_and_linear();

    if (full) {
        std::printf("Full tests: H2O CCSDT/aug-cc-pVDZ frequencies (numerical Hessian from 19 energies)\n");
        const json r = run_logged("H2O CCSDT/aug-cc-pVDZ freq", {{"molecule", "H2O"}, {"method", "CCSDT"}, {"job", "freq"}});
        CHECK(r["error"].is_null());
        CHECK(r["frequencies"]["energyEvaluations"].get<int>() == 19);
        ++full_cases.run;
    } else {
        ++full_cases.skipped;
    }
    full_cases.report();

    std::printf("%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
