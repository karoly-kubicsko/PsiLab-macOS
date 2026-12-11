// Tests of the SCF stability analysis of ΨLab 28.0 (CTest; review of 27.0, R-16).
//  - against PySCF (backend/tests/data/stability_reference.json from reference/pyscf_stability_reference.py):
//    NO2 UHF/STO-3G, O2 ROHF/6-31G, H2 UHF/cc-pVDZ at R = 4 bohr and N2 RHF/6-31G at R = 4 bohr are
//    unstable, H2O RHF/cc-pVDZ, the NH2 UHF/6-31G* minimum and the N atom ROHF/6-31G* are stable; batch B2
//    added the instabilities that CI reports (O2 UHF/6-31G, NO2 ROHF/STO-3G and O2 UHF/6-31G* at the
//    minima of the UMP2, ROMP2 and UMP2 opt+freq jobs; OI-09) and large bases in which the lowest root lies
//    in a small symmetry block (O2 ROHF/cc-pVTZ, N2 RHF/cc-pVDZ at 4 bohr, NO2 UHF/cc-pVDZ; OI-10):
//      scf_stability = check (default): the energies are unchanged, the lowest orbital-Hessian eigenvalue of
//        every kind agrees with PySCF (sign and value), a warning with the energy lowering appears in the
//        output file, in the warnings of the result and in the JSON for the app; the stable cases give no warning;
//      scf_stability = follow: the lower solutions of PySCF to 1e-8 E_h, through the same steps (N2:
//        RHF -> RHF, RHF -> UHF, UHF -> UHF; the calculation continues as UHF);
//      scf_stability = off: no analysis;
//    NO2 at its ROMP2/STO-3G minimum follows ROHF -> UHF along an eigenvector whose two largest elements
//    (-0.648, +0.644) decide its sign, so it ends at either of two UHF solutions; both are stored and ΨLab is
//    compared with the path it took;
//  - OH UHF/6-31G at R = 1.37 angstrom (OI-03): from the SAD guess the SCF does not converge (an error) or
//    reaches the stable solution of PySCF, never an excited one; the stable solution of the rigid scan from
//    0.97 angstrom has the lowest eigenvalue 0 (the rotation of the Pi hole about the axis), as in PySCF;
//  - the input: the text key and its values, the refusals, the JSON key scfStability of the C API;
//  - the jobs: every point of a scan, the reference point of a frequency job (not its displaced
//    geometries), the final geometry and the single point of opt+freq+sp, and the following at the
//    starting geometry of an optimisation.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

#include "psilab/calculation.h"
#include "psilab/helpers.h"
#include "psilab/psilab_api.h"
#include "nlohmann/json.hpp"
#include "psilab_text.h"

using nlohmann::json;

static int g_checks = 0, g_failures = 0;

static void check_max(const std::string& name, double worst, double tol) {
    ++g_checks;
    const bool ok = worst <= tol && std::isfinite(worst);
    if (!ok) ++g_failures;
    std::printf("%s %-84s %.2e (tol %.0e)\n", ok ? "ok  " : "FAIL", name.c_str(), worst, tol);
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
// occurrences in the output file before its archive (which repeats the report)
static int count(const std::string& text, const std::string& part) {
    const std::string s = text.substr(0, text.find("@@PSILAB-ARCHIVE-BEGIN"));
    int n = 0;
    for (std::size_t p = s.find(part); p != std::string::npos; p = s.find(part, p + 1)) ++n;
    return n;
}

struct Run {
    psilab::Output output;
    std::string text, error;
};

static Run run_text(const std::string& text) {
    psilab::Settings st = psilab::parse_input_text(text);
    st.input.threads = 2;
    const psilab::RunResult r = psilab::run_to_text(st);
    Run out;
    if (r.output) out.output = *r.output;
    out.text = r.text;
    out.error = r.error;
    return out;
}

static std::vector<std::string> stability_warnings(const std::vector<std::string>& w) {
    std::vector<std::string> out;
    for (const auto& x : w)
        if (contains(x, "SCF stability")) out.push_back(x);
    return out;
}

static std::string fmt(const char* f, double v) {
    char b[64];
    std::snprintf(b, sizeof b, f, v);
    return b;
}

int main() {
    std::ifstream f(std::string(PSILAB_TEST_DATA_DIR) + "/stability_reference.json");
    if (!f) {
        std::printf("FAIL cannot read stability_reference.json\n");
        return 1;
    }
    const json ref = json::parse(f);
    std::printf("Reference: %s\n", ref["program"].get<std::string>().c_str());

    // ---- the reference cases: check (default), follow, off
    for (const auto& c : ref["cases"]) {
        const std::string name = c["name"], input = c["input"];
        const bool stable = c["stable"];
        const double e0 = c["energy"];

        // check (default)
        const auto t0 = Clock::now();
        const Run r = run_text(input);
        const double seconds = psilab::seconds_since(t0);
        CHECK(r.error.empty());
        if (!r.output.molecular || !r.output.molecular->rhf || !r.output.molecular->stability) {
            CHECK(false);
            continue;
        }
        const psilab::MolecularResult& m = *r.output.molecular;
        const psilab::SCFStability& st = *m.stability;
        check_max(name + ": SCF energy unchanged by the check (E_h)", std::fabs(m.rhf->total_energy - e0), 1e-8);
        check_max(name + ": final energy of the job (E_h)", std::fabs(r.output.job->final_energy - e0), 1e-8);
        CHECK(st.mode == "check");
        CHECK(st.stable == stable);
        CHECK(!st.followed);
        for (const auto& [kind, value] : c["eigenvalues"].items()) {
            bool found = false;
            for (const auto& e : st.analyses.front().eigenvalues) {
                if (e.kind != kind) continue;
                found = true;
                const double v = value.get<double>();
                CHECK((e.eigenvalue < 0.0) == (v < 0.0));  // the sign
                CHECK(e.unstable == (v < psilab::kStabilityThreshold));
                CHECK(e.converged);
                check_max(name + ": lowest eigenvalue " + kind + " (E_h) vs PySCF", std::fabs(e.eigenvalue - v), 1e-6);
            }
            CHECK(found);
        }
        CHECK(st.analyses.front().eigenvalues.size() == c["eigenvalues"].size());
        const auto w = stability_warnings(m.warnings);
        // a case whose following depends on the sign of an eigenvector stores the second path as "alternative"
        // (NO2 at its ROMP2/STO-3G minimum); ΨLab is compared with the path it took, every value to 1e-8 E_h
        auto path_of = [&c](double lowest) -> const json& {
            if (c.contains("alternative") && std::fabs(lowest - c["alternative"]["lowest_energy"].get<double>()) < 1e-8)
                return c["alternative"];
            return c;
        };
        const std::string json_out = psilab::output_to_json(r.output);
        const json j = json::parse(json_out);
        if (stable) {
            CHECK(w.empty());
            CHECK(!contains(r.text, "Warning: SCF stability"));
            CHECK(contains(r.text, "The SCF solution is stable"));
            CHECK(j["scfStability"]["stable"].get<bool>());
        } else {
            // the warning: the kind, the eigenvalue, the lower energy and the lowering
            CHECK(w.size() == 1);
            const json& pc = path_of(st.lowest_energy);
            const double elow_c = pc["lowest_energy"];
            if (&pc != &c) std::printf("     %s: the check took the stored alternative path\n", name.c_str());
            const std::string lowering = fmt("%.3f mE_h", (e0 - elow_c) * 1e3);
            if (!w.empty()) {
                CHECK(contains(w[0], "is unstable"));
                CHECK(contains(w[0], fmt("%.10f E_h", elow_c)));
                CHECK(contains(w[0], lowering));
                CHECK(contains(w[0], pc["steps"][0]["kind"].get<std::string>()));
                std::printf("     warning: %s\n", w[0].c_str());
            }
            CHECK(st.lower_found);
            check_max(name + ": lowest solution found by the check (E_h) vs PySCF", std::fabs(st.lowest_energy - elow_c), 1e-8);
            CHECK(contains(r.text, "Warning: SCF stability"));      // output file
            CHECK(contains(r.text, "SCF stability analysis (check)"));
            CHECK(!j["scfStability"]["stable"].get<bool>());       // JSON returned to the app
            CHECK(std::fabs(j["scfStability"]["lowestEnergy"].get<double>() - elow_c) < 1e-8);
            bool in_json = false;
            for (const auto& x : j["warnings"]) in_json = in_json || contains(x.get<std::string>(), "SCF stability");
            CHECK(in_json);
            bool in_job = false;
            for (const auto& x : j["job"]["warnings"]) in_job = in_job || contains(x.get<std::string>(), "SCF stability");
            CHECK(in_job);
        }
        std::printf("     %s: SCF %.3f s, stability analysis %.3f s (%d Hessian-vector products, %d SCF iterations), "
                    "whole run %.3f s\n",
                    name.c_str(), m.rhf->scf_seconds + m.rhf->integral_seconds, st.seconds, st.hessian_products,
                    st.scf_iterations, seconds);

        // follow
        const Run rf = run_text(input + "scf_stability = follow\n");
        CHECK(rf.error.empty());
        if (rf.output.molecular && rf.output.molecular->rhf && rf.output.molecular->stability) {
            const psilab::MolecularResult& mf = *rf.output.molecular;
            const psilab::SCFStability& sf = *mf.stability;
            const json& pf = path_of(rf.output.job->final_energy);
            const double elow_f = pf["lowest_energy"];
            if (&pf != &c) std::printf("     %s: follow took the stored alternative path\n", name.c_str());
            check_max(name + ": follow, final energy (E_h) vs PySCF", std::fabs(rf.output.job->final_energy - elow_f), 1e-8);
            check_max(name + ": follow, SCF energy (E_h) vs PySCF", std::fabs(mf.rhf->total_energy - elow_f), 1e-8);
            CHECK(mf.rhf->reference == pf["lowest_reference"].get<std::string>());
            CHECK(mf.reference == pf["lowest_reference"].get<std::string>());
            CHECK(sf.followed == !stable);
            CHECK(sf.final_stable);
            std::size_t lowered = 0;
            for (const auto& s : sf.steps) lowered += s.lowered ? 1 : 0;
            CHECK(lowered == pf["steps"].size());
            for (std::size_t k = 0; k < std::min(sf.steps.size(), pf["steps"].size()); ++k) {
                CHECK(sf.steps[k].kind == pf["steps"][k]["kind"].get<std::string>());
                CHECK(sf.steps[k].reference_after == pf["steps"][k]["reference_after"].get<std::string>());
                check_max(name + ": follow, step " + std::to_string(k + 1) + " " + sf.steps[k].kind + " (E_h) vs PySCF",
                          std::fabs(sf.steps[k].energy_after - pf["steps"][k]["energy_after"].get<double>()), 1e-8);
            }
            const auto wf = stability_warnings(mf.warnings);
            CHECK(wf.size() == (stable ? 0u : 1u));
            if (!stable && !wf.empty()) {
                CHECK(contains(wf[0], "was followed") || contains(wf[0], "It was followed"));
                CHECK(contains(rf.text, fmt("%.10f", elow_f)));
                if (pf["lowest_reference"] != c["reference"]) {
                    CHECK(contains(wf[0], "The reference changed from " + c["reference"].get<std::string>() + " to UHF"));
                    CHECK(contains(rf.output.job->final_energy_label, "UHF"));
                }
            }
        } else {
            CHECK(false);
        }

        // off
        const Run ro = run_text(input + "scf_stability = off\n");
        CHECK(ro.error.empty() && ro.output.molecular && !ro.output.molecular->stability);
        if (ro.output.molecular && ro.output.molecular->rhf)
            check_max(name + ": scf_stability = off, energy (E_h)", std::fabs(ro.output.molecular->rhf->total_energy - e0), 1e-8);
        CHECK(!contains(ro.text, "SCF stability"));
    }

    // ---- OI-03 (batch B2): OH UHF/6-31G at R = 1.37 angstrom. WP1 read the energy of the last iteration of an
    // SCF that does not converge (-75.2854572152 E_h) as an excited UHF solution. The only UHF solution found
    // there (ref["oh"], PySCF) is a minimum: its lowest orbital-Hessian eigenvalue is 0 (the rotation of the Pi
    // hole about the axis), the next +0.206 E_h; a search for another stationary point from the ROHF orbitals,
    // where the UHF iterations stall, ends at max |g| = 7e-3 (no stationary point).
    {
        const json& oh = ref["oh"];
        const double e_oh = oh["energy"], ev0 = oh["eigenvalues"][0];
        CHECK(oh["search"]["max_gradient"].get<double>() > 1e-3);
        // from the SAD guess, check and follow: the SCF does not converge (an error, no analysis; ΨLab 28.0) or
        // reaches the stable solution, never an excited one
        for (const std::string mode : {"", "scf_stability = follow\n"}) {
            const Run r = run_text(oh["input"].get<std::string>() + mode);
            const bool converged = r.output.molecular && r.output.molecular->rhf && r.output.molecular->rhf->converged;
            if (!converged) {
                CHECK(contains(r.error, "SCF did not converge"));
                CHECK(!r.output.molecular || !r.output.molecular->stability);
                CHECK(!contains(r.text, "SCF stability analysis"));
            } else {
                check_max("OH UHF/6-31G at 1.37 angstrom from the SAD guess: energy (E_h) vs PySCF",
                          std::fabs(r.output.molecular->rhf->total_energy - e_oh), 1e-8);
                CHECK(r.output.molecular->stability && r.output.molecular->stability->stable);
            }
            std::printf("     OH UHF/6-31G at 1.37 angstrom from the SAD guess%s: %s\n", mode.empty() ? "" : " (follow)",
                        converged ? "converged" : ("not converged: " + r.error).c_str());
        }
        // the stable solution, reached by the rigid scan from 0.97 angstrom (each point from the orbitals of the
        // previous one): every point is checked and stable, the last one is the PySCF solution
        const Run s = run_text(oh["scan_input"].get<std::string>());
        CHECK(s.error.empty());
        CHECK(count(s.text, "SCF stability analysis (check)") == 6);  // 5 points, and the last again
        CHECK(stability_warnings(s.output.job ? s.output.job->warnings : std::vector<std::string>()).empty());
        if (s.output.molecular && s.output.molecular->rhf && s.output.molecular->stability) {
            const psilab::SCFStability& st = *s.output.molecular->stability;
            check_max("OH UHF/6-31G at 1.37 angstrom (rigid scan): energy (E_h) vs PySCF",
                      std::fabs(s.output.molecular->rhf->total_energy - e_oh), 1e-8);
            CHECK(st.stable && !st.lower_found);
            const psilab::StabilityEigenvalue& e = st.analyses.front().eigenvalues.front();
            CHECK(e.kind == "UHF -> UHF" && e.converged && !e.unstable);
            check_max("OH UHF/6-31G at 1.37 angstrom: lowest eigenvalue UHF -> UHF (E_h) vs PySCF (0, the Pi hole)",
                      std::fabs(e.eigenvalue - ev0), 1e-6);
        } else {
            CHECK(false);
        }
    }

    // ---- the input
    {
        CHECK(psilab::parse_input_text("molecule = H2O\n").input.scfStability == "check");
        CHECK(psilab::parse_input_text("molecule = H2O\nscf_stability = Follow\n").input.scfStability == "follow");
        CHECK(psilab::parse_input_text("molecule = H2O\nstability = no\n").input.scfStability == "off");
        auto rejects = [](const std::string& text, const std::string& part) {
            try {
                psilab::parse_input_text(text);
            } catch (const std::exception& e) {
                return contains(e.what(), part);
            }
            return false;
        };
        CHECK(rejects("molecule = H2O\nscf_stability = maybe\n", "scf_stability must be check, follow or off"));
        CHECK(rejects("scf_stability = check\n", "applies to"));  // HeH+ in STO-3G (Szabo-Ostlund)
        CHECK(contains(psilab::input_echo_text(psilab::parse_input_text("molecule = H2O\nscf_stability = follow\n")),
                       "scf_stability    = follow"));
        // the C API (JSON of the app)
        const json& h2 = ref["cases"][2];
        char* out = psilab_run(R"({"molecule":"H2","R":4.0,"basis":"cc-pVDZ","reference":"UHF","scfStability":"follow","threads":2,"printLevel":0})");
        const json j = json::parse(out);
        psilab_free(out);
        check_max("C API, scfStability = follow: H2 at 4 bohr (E_h) vs PySCF",
                  std::fabs(j["job"]["finalEnergy"].get<double>() - h2["lowest_energy"].get<double>()), 1e-8);
        CHECK(j["input"]["scfStability"] == "follow");
        CHECK(j["scfStability"]["followed"].get<bool>());
        out = psilab_run(R"({"molecule":"H2","R":4.0,"basis":"cc-pVDZ","reference":"UHF","threads":2,"printLevel":0})");
        const json j2 = json::parse(out);
        psilab_free(out);
        check_max("C API, default (check): H2 at 4 bohr, energy unchanged (E_h)",
                  std::fabs(j2["job"]["finalEnergy"].get<double>() - h2["energy"].get<double>()), 1e-8);
        CHECK(j2["scfStability"]["mode"] == "check" && !j2["scfStability"]["stable"].get<bool>());
        out = psilab_run(R"({"molecule":"H2","basis":"cc-pVDZ","scfStability":"sometimes","printLevel":0})");
        const json j3 = json::parse(out);
        psilab_free(out);
        CHECK(j3["error"].is_string() && contains(j3["error"].get<std::string>(), "scfStability must be check, follow or off"));
    }

    // ---- the estimate (psilab --estimate, estimateOnly): the analyses are included, and off removes them
    {
        const std::string h2o = "molecule = H2O\nbasis = cc-pVDZ\n";
        CHECK(contains(psilab::estimate_text(psilab::parse_input_text(h2o)), "SCF stability check (scf_stability = check"));
        CHECK(!contains(psilab::estimate_text(psilab::parse_input_text(h2o + "scf_stability = off\n")), "SCF stability"));
        auto estimate = [](const std::string& in) {
            char* out = psilab_run(in.c_str());
            const json j = json::parse(out);
            psilab_free(out);
            return j;
        };
        const json e = estimate(R"({"molecule":"H2O","basis":"cc-pVDZ","estimateOnly":true})");
        CHECK(e["estimate"]["stabilitySeconds"].get<double>() > 0.0);
        const json eo = estimate(R"({"molecule":"H2O","basis":"cc-pVDZ","estimateOnly":true,"scfStability":"off"})");
        CHECK(eo["estimate"]["stabilitySeconds"].get<double>() == 0.0);
        const json ej = estimate(R"({"molecule":"H2O","basis":"cc-pVDZ","estimateOnly":true,"job":"opt+freq+sp","spMethod":"MP2"})");
        const json& je = ej["job"]["estimate"];
        CHECK(je["stabilitySeconds"].get<double>() > 0.0 && je["totalSeconds"].get<double>() >= je["stabilitySeconds"].get<double>());
        bool note = false;
        for (const auto& n : je["notes"]) note = note || contains(n.get<std::string>(), "after each of the 2 reported SCFs");
        CHECK(note);
        const json ejo = estimate(R"({"molecule":"H2O","basis":"cc-pVDZ","estimateOnly":true,"job":"opt+freq+sp","spMethod":"MP2","scfStability":"off"})");
        CHECK(ejo["job"]["estimate"]["stabilitySeconds"].get<double>() == 0.0);
        CHECK(std::fabs(je["totalSeconds"].get<double>() - je["stabilitySeconds"].get<double>() -
                        ejo["job"]["estimate"]["totalSeconds"].get<double>()) < 1e-9);
    }

    // ---- jobs
    {
        // a scan of H2 (UHF singlet, cc-pVDZ): every point is checked; beyond about 2.3 bohr the RHF-like
        // solution is unstable (Coulson-Fischer point)
        const Run r = run_text("molecule = H2\nbasis = cc-pVDZ\nreference = UHF\njob = scan\n"
                                             "scan = 1 2 S 2 0.5\nscan_start = 1.5 angstrom\n");
        CHECK(r.error.empty());
        // one analysis per point, and that of the last point again with its electronic structure
        CHECK(count(r.text, "SCF stability analysis (check)") == 4);
        int point_warnings = 0;
        if (r.output.job)
            for (const auto& x : r.output.job->warnings) point_warnings += contains(x, "Scan point") && contains(x, "SCF stability");
        CHECK(point_warnings == 3);
        // the energies are those without the check
        const Run ro = run_text("molecule = H2\nbasis = cc-pVDZ\nreference = UHF\njob = scan\n"
                                              "scan = 1 2 S 2 0.5\nscan_start = 1.5 angstrom\nscf_stability = off\n");
        if (r.output.job && ro.output.job && r.output.job->scan && ro.output.job->scan) {
            double worst = 0.0;
            for (std::size_t k = 0; k < r.output.job->scan->points.size(); ++k)
                worst = std::max(worst, std::fabs(r.output.job->scan->points[k].energy - ro.output.job->scan->points[k].energy));
            check_max("scan: point energies with and without the check (E_h)", worst, 1e-10);
        } else {
            CHECK(false);
        }
    }
    {
        // frequencies of NH2 (UHF/6-31G*, numerical Hessian): the reference point is checked, the displaced
        // geometries are not
        const json& nh2 = ref["cases"][5];
        const Run r = run_text(nh2["input"].get<std::string>() + "job = freq\nhessian = numerical\n");
        CHECK(r.error.empty());
        CHECK(count(r.text, "SCF stability analysis") == 1);
        CHECK(r.output.job && r.output.job->point && r.output.job->point->stability &&
              r.output.job->point->stability->stable);
        CHECK(stability_warnings(r.output.job ? r.output.job->warnings : std::vector<std::string>()).empty());
    }
    {
        // opt+freq+sp: the optimised geometry and the single point are checked
        const Run r = run_text("molecule = H2O\nbasis = STO-3G\nmethod = HF\njob = opt+freq+sp\nsp_method = MP2\n");
        CHECK(r.error.empty());
        CHECK(r.output.job && r.output.job->point && r.output.job->point->stability);
        CHECK(r.output.job && r.output.job->single_point && r.output.job->single_point->stability &&
              r.output.job->single_point->stability->stable);
        CHECK(count(r.text, "SCF stability analysis (check)") == 2);
    }
    {
        // follow at the starting geometry of an optimisation: H2 (UHF singlet, cc-pVDZ) from 4 bohr
        const Run r = run_text("molecule = H2\nR = 4 bohr\nbasis = cc-pVDZ\nreference = UHF\njob = opt\n"
                                             "scf_stability = follow\n");
        CHECK(r.error.empty());
        CHECK(contains(r.text, "SCF stability at the starting geometry (scf_stability = follow)"));
        bool start = false;
        if (r.output.job)
            for (const auto& x : r.output.job->warnings) start = start || contains(x, "Starting geometry: SCF stability");
        CHECK(start);
        CHECK(r.output.job && r.output.job->point && r.output.job->point->stability &&
              r.output.job->point->stability->stable);
    }

    std::printf("\n%d checks, %d failures\n", g_checks, g_failures);
    return g_failures ? 1 : 0;
}
