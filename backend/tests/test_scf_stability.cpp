// Tests of the SCF stability analysis of ΨLab 28.0 (CTest; review of 27.0, R-16).
//  - against PySCF (backend/tests/data/stability_reference.json from reference/pyscf_stability_reference.py):
//    NO2 UHF/STO-3G, O2 ROHF/6-31G, H2 UHF/cc-pVDZ at R = 4 bohr and N2 RHF/6-31G at R = 4 bohr are
//    unstable, H2O RHF/cc-pVDZ, the NH2 UHF/6-31G* minimum and the N atom ROHF/6-31G* are stable; batch B2
//    added the instabilities that CI reports (O2 UHF/6-31G, NO2 ROHF/STO-3G and O2 UHF/6-31G* at the
//    minima of the UMP2, ROMP2 and UMP2 opt+freq jobs; OI-09) and large bases in which the lowest root lies
//    in a small symmetry block (O2 ROHF/cc-pVTZ, N2 RHF/cc-pVDZ and cc-pVTZ at 4 bohr, NO2 UHF/cc-pVDZ, and the
//    stable NO2 UHF/cc-pVTZ, NO2 ROHF/cc-pVTZ and O2 UHF/cc-pVTZ; OI-10):
//      scf_stability = check (default): the energies are unchanged, the lowest orbital-Hessian eigenvalue of
//        every kind agrees with PySCF (sign and value), a warning with the energy lowering appears in the
//        output file, in the warnings of the result and in the JSON for the app; the stable cases give no warning;
//      scf_stability = follow: the lower solutions of PySCF to 1e-8 E_h, through the same steps (N2:
//        RHF -> RHF, RHF -> UHF, UHF -> UHF; the calculation continues as UHF);
//      scf_stability = off: no analysis;
//    every step converges the SCF from both signs of the eigenvector and keeps the lower solution (batch B2):
//    NO2 at its ROMP2/STO-3G minimum reaches UHF -201.3360269152 E_h at 1, 3 and 4 threads, run after run
//    (with one sign, ΨLab ended at either of two UHF solutions from run to run);
//  - OH UHF/6-31G at R = 1.37 angstrom (OI-03): DIIS from the SAD guess does not converge; run_scf switches to the
//    quadratically convergent SCF (29.0; 28.0, batch B2: a second attempt with a level shift), which reaches the stable
//    solution of PySCF at 1, 2 and 4 threads; the
//    rigid scan from 0.97 angstrom ends at the same solution, with the lowest eigenvalue 0 (the rotation of
//    the Pi hole about the axis), as in PySCF;
//  - batch B7 (OI-31): the analysis and the SCFs of its steps reuse the FockBuilder of the SCF of the solution (no
//    two-electron integral of their own) in single points, scan points and the single point of opt+freq+sp; where
//    no builder is at hand (final geometry, reference point of a frequency job) one is built for the whole search;
//    a reused and a fresh builder give bit-identical eigenvalues, products, steps and texts with one thread;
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
#include "psilab/molecular.h"
#include "psilab/scf_stability.h"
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

static Run run_text(const std::string& text, int threads = 2) {
    psilab::Settings st = psilab::parse_input_text(text);
    st.input.threads = threads;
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

// 28.0 (batch B7, OI-31): the analyses and the SCFs of the steps reused the FockBuilder of the SCF of the solution:
// no FockBuilder of their own, no integral time of their own
static bool reused(const psilab::SCFStability& st) {
    bool all = st.fock_builds == 0 && !st.analyses.empty();
    for (const auto& a : st.analyses) all = all && a.reused_builder && a.integral_seconds == 0.0;
    return all;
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
        const double e0 = c["energy"], elow = c["lowest_energy"];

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
        CHECK(m.rhf->eri_stored);
        CHECK(reused(st));  // batch B7 (OI-31)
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
            const std::string lowering = psilab::strprintf("%.3f mE_h", (e0 - elow) * 1e3);
            if (!w.empty()) {
                CHECK(contains(w[0], "is unstable"));
                CHECK(contains(w[0], psilab::strprintf("%.10f E_h", elow)));
                CHECK(contains(w[0], lowering));
                CHECK(contains(w[0], c["steps"][0]["kind"].get<std::string>()));
                std::printf("     warning: %s\n", w[0].c_str());
            }
            CHECK(st.lower_found);
            check_max(name + ": lowest solution found by the check (E_h) vs PySCF", std::fabs(st.lowest_energy - elow), 1e-8);
            CHECK(contains(r.text, "Warning: SCF stability"));      // output file
            CHECK(contains(r.text, "SCF stability analysis (check)"));
            CHECK(!j["scfStability"]["stable"].get<bool>());       // JSON returned to the app
            CHECK(std::fabs(j["scfStability"]["lowestEnergy"].get<double>() - elow) < 1e-8);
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
            check_max(name + ": follow, final energy (E_h) vs PySCF", std::fabs(rf.output.job->final_energy - elow), 1e-8);
            check_max(name + ": follow, SCF energy (E_h) vs PySCF", std::fabs(mf.rhf->total_energy - elow), 1e-8);
            CHECK(mf.rhf->reference == c["lowest_reference"].get<std::string>());
            CHECK(mf.reference == c["lowest_reference"].get<std::string>());
            CHECK(sf.followed == !stable);
            CHECK(reused(sf));  // batch B7 (OI-31): also the SCFs of the steps
            CHECK(sf.final_stable);
            std::size_t lowered = 0;
            for (const auto& s : sf.steps) lowered += s.lowered ? 1 : 0;
            CHECK(lowered == c["steps"].size());
            for (std::size_t k = 0; k < std::min(sf.steps.size(), c["steps"].size()); ++k) {
                CHECK(sf.steps[k].kind == c["steps"][k]["kind"].get<std::string>());
                CHECK(sf.steps[k].reference_after == c["steps"][k]["reference_after"].get<std::string>());
                check_max(name + ": follow, step " + std::to_string(k + 1) + " " + sf.steps[k].kind + " (E_h) vs PySCF",
                          std::fabs(sf.steps[k].energy_after - c["steps"][k]["energy_after"].get<double>()), 1e-8);
            }
            const auto wf = stability_warnings(mf.warnings);
            CHECK(wf.size() == (stable ? 0u : 1u));
            if (!stable && !wf.empty()) {
                CHECK(contains(wf[0], "was followed") || contains(wf[0], "It was followed"));
                CHECK(contains(rf.text, psilab::strprintf("%.10f", elow)));
                if (c["lowest_reference"] != c["reference"]) {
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
    // where the UHF iterations stall, ends at max |g| = 7e-3 (no stationary point). DIIS from the SAD guess
    // oscillates; the quadratically convergent SCF, to which run_scf switches (29.0; since batch B2 a second attempt with a
    // level shift), converges to the PySCF solution at any thread count.
    {
        const json& oh = ref["oh"];
        const double e_oh = oh["energy"], ev0 = oh["eigenvalues"][0];
        CHECK(oh["search"]["max_gradient"].get<double>() > 1e-3);
        for (int threads : {1, 2, 4})
            for (const std::string mode : {"", "scf_stability = follow\n"}) {
                const std::string what = "OH UHF/6-31G at 1.37 angstrom from the SAD guess, " + std::to_string(threads) +
                                         " threads" + (mode.empty() ? "" : ", follow");
                const Run r = run_text(oh["input"].get<std::string>() + "scf_algorithm = diis\n" + mode, threads);
                CHECK(r.error.empty());
                if (!r.output.molecular || !r.output.molecular->rhf || !r.output.molecular->stability) {
                    CHECK(false);
                    continue;
                }
                const psilab::RHFResult& h = *r.output.molecular->rhf;
                // 29.0: the switch to the quadratically convergent SCF, when DIIS stalls or after 32 iterations (28.0: a second
                // attempt with a level shift after 100 iterations)
                CHECK(h.converged && h.switch_iteration > 15 && h.switch_iteration <= 32 && h.qc_steps > 0 && h.qc_failure.empty());
                CHECK(h.switch_reason == "stall" || (h.switch_reason == "limit" && h.switch_iteration == 32));
                CHECK(contains(r.text, "Switch to the quadratically convergent SCF (QC) from the orbitals of iteration"));
                CHECK(h.total_energy <= h.start_energy);
                check_max(what + ": energy (E_h) vs PySCF", std::fabs(h.total_energy - e_oh), 1e-8);
                const psilab::SCFStability& st = *r.output.molecular->stability;
                CHECK(st.stable && !st.lower_found && !st.followed);
                check_max(what + ": lowest eigenvalue UHF -> UHF (E_h) vs PySCF (0, the Pi hole)",
                          std::fabs(st.analyses.front().eigenvalues.front().eigenvalue - ev0), 1e-6);
                std::printf("     %s: %d SCF iterations and %d QC steps, %d Fock builds\n", what.c_str(), h.switch_iteration, h.qc_steps,
                            h.fock_builds);
            }
        // 29.0: the default, EDIIS with DIIS, converges to the same solution without the switch
        const Run d = run_text(oh["input"].get<std::string>(), 1);
        CHECK(d.error.empty() && d.output.molecular && d.output.molecular->rhf && d.output.molecular->stability);
        if (d.output.molecular && d.output.molecular->rhf && d.output.molecular->stability) {
            CHECK(d.output.molecular->rhf->converged && d.output.molecular->rhf->switch_iteration == 0);
            check_max("OH UHF/6-31G at 1.37 angstrom with the default algorithm: energy (E_h) vs PySCF",
                      std::fabs(d.output.molecular->rhf->total_energy - e_oh), 1e-8);
            CHECK(d.output.molecular->stability->stable);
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

    // ---- batch B2: following is deterministic. NO2 ROHF/STO-3G at its ROMP2/STO-3G minimum: the two largest
    // elements of the ROHF -> UHF eigenvector are -0.648 and +0.644, and the two signs lead to UHF -201.3360269152
    // and -201.3302909584 E_h; with one sign ΨLab ended at either from run to run. Both signs are tried and the
    // lower kept, at every thread count.
    for (const auto& c : ref["cases"]) {
        if (c["name"] != "NO2 ROHF/STO-3G, ROMP2/STO-3G minimum") continue;
        for (int threads : {1, 3, 4, 4, 4})
            for (int repeat = 0; repeat < 2; ++repeat) {
                const Run r = run_text(c["input"].get<std::string>() + "scf_stability = follow\n", threads);
                CHECK(r.error.empty() && r.output.job);
                if (!r.output.job || !r.output.molecular || !r.output.molecular->stability) continue;
                check_max("NO2 ROHF/STO-3G, ROMP2 minimum, follow at " + std::to_string(threads) + " threads (E_h) vs PySCF",
                          std::fabs(r.output.job->final_energy - c["lowest_energy"].get<double>()), 1e-8);
                const auto& steps = r.output.molecular->stability->steps;
                CHECK(steps.size() == c["steps"].size());
                if (steps.size() == 2) CHECK(steps[1].other_ran && steps[1].converged_other &&
                                             steps[1].energy_other > steps[1].energy_after + 1e-3);
            }
    }

    // ---- batch B7 (OI-31): the analysis reuses the FockBuilder of the SCF it follows. With stored integrals it
    // computes no two-electron integral of its own (until 28.0 it built its own builder, and every SCF of a step
    // another one). Where no builder is at hand (check_scf_stability: the final geometry of an optimisation, the
    // reference point of a frequency job, the points of a relaxed scan) one builder is built and shared by the
    // analyses and the SCFs of the steps.
    {
        // closed shell (run_molecular), open shell (run_single_point), integral-direct (memory = 0)
        for (const std::string& in : {std::string("molecule = H2O\nbasis = cc-pVDZ\n"),
                                      ref["cases"][5]["input"].get<std::string>(),
                                      std::string("molecule = H2O\nbasis = aug-cc-pVDZ\nmemory = 0\n"),
                                      std::string("molecule = H2O\nbasis = aug-cc-pVDZ\nmemory = 0\nscf_stability = follow\n")})
            for (int threads : {1, 4}) {
                const Run r = run_text(in, threads);
                CHECK(r.error.empty());
                if (!r.output.molecular || !r.output.molecular->rhf || !r.output.molecular->stability) {
                    CHECK(false);
                    continue;
                }
                CHECK(r.output.molecular->rhf->eri_stored == !contains(in, "memory = 0"));
                CHECK(reused(*r.output.molecular->stability));
            }
        // unstable, followed: O2 ROHF/6-31G (ROHF -> ROHF step) and N2 RHF/6-31G at 4 bohr (RHF -> UHF steps)
        for (const int k : {1, 3}) {
            const Run r = run_text(ref["cases"][k]["input"].get<std::string>() + "scf_stability = follow\n", 1);
            CHECK(r.error.empty());
            if (r.output.molecular && r.output.molecular->stability) {
                const psilab::SCFStability& st = *r.output.molecular->stability;
                CHECK(!st.steps.empty() && st.followed && reused(st));
            } else {
                CHECK(false);
            }
        }
        // a rigid scan: every point is a single point (run_single_point) and reuses its builder
        const Run s = run_text("molecule = H2\nbasis = cc-pVDZ\nreference = UHF\njob = scan\nscan = 1 2 S 2 0.5\n"
                               "scan_start = 1.5 angstrom\n");
        CHECK(s.error.empty() && s.output.job && s.output.job->point && s.output.job->point->stability &&
              reused(*s.output.job->point->stability));
        // opt+freq+sp: the optimised geometry has no builder at hand (one is built), the single point reuses its own
        const Run o = run_text("molecule = H2O\nbasis = STO-3G\nmethod = HF\njob = opt+freq+sp\nsp_method = MP2\n");
        CHECK(o.error.empty());
        CHECK(o.output.job && o.output.job->point && o.output.job->point->stability &&
              o.output.job->point->stability->fock_builds == 1);
        CHECK(o.output.job && o.output.job->single_point && o.output.job->single_point->stability &&
              reused(*o.output.job->single_point->stability));
        // the reference point of a frequency job, unstable: one builder for the analyses and the SCFs of the step
        const Run f = run_text(ref["cases"][1]["input"].get<std::string>() + "job = freq\n", 2);
        CHECK(f.error.empty());
        if (f.output.job && f.output.job->point && f.output.job->point->stability) {
            const psilab::SCFStability& st = *f.output.job->point->stability;
            CHECK(!st.stable && !st.steps.empty() && st.analyses.size() >= 2 && st.fock_builds == 1);
            for (const auto& a : st.analyses) CHECK(a.reused_builder && a.integral_seconds == 0.0);
        } else {
            CHECK(false);
        }
    }

    // ---- batch B7 (OI-31): a reused builder and a builder of the analysis's own give bit-identical results with one
    // thread: the eigenvalues, the Davidson iterations, the Hessian-vector products, the eigenvectors, and the steps,
    // energies and texts of follow. N2 RHF/6-31G at 4 bohr (RHF -> RHF and RHF -> UHF, then UHF -> UHF), NO2 UHF/STO-3G,
    // O2 ROHF/6-31G (ROHF -> ROHF and ROHF -> UHF), and H2O RHF/aug-cc-pVDZ integral-direct.
    {
        auto molecular_input = [](const std::string& text) {
            const psilab::Input in = psilab::parse_input_text(text).input;
            psilab::MolecularInput m;
            m.molecule = in.molecule;
            m.R = in.R;
            m.angle = in.angle;
            m.atoms = in.atoms;
            m.charge = in.charge;
            m.multiplicity = in.multiplicity;
            m.charge_given = in.chargeGiven || in.molecule == "custom";
            m.multiplicity_given = in.multiplicityGiven || in.molecule == "custom";
            m.reference = in.reference;
            m.basis = in.basis;
            m.method = in.method;
            m.basis_directory = in.basisDirectory;
            m.threads = 1;
            m.memory_mb = in.memoryMB;
            return m;
        };
        auto same_matrix = [](const psilab::Matrix& a, const psilab::Matrix& b) {
            if (a.rows() != b.rows() || a.cols() != b.cols()) return false;
            for (std::size_t i = 0; i < a.rows(); ++i)
                for (std::size_t j = 0; j < a.cols(); ++j)
                    if (a(i, j) != b(i, j)) return false;
            return true;
        };
        auto same_analysis = [&](const psilab::StabilityAnalysis& a, const psilab::StabilityAnalysis& b) {
            bool same = a.eigenvalues.size() == b.eigenvalues.size() && a.hessian_products == b.hessian_products &&
                        a.reference == b.reference && a.energy == b.energy;
            for (std::size_t k = 0; same && k < a.eigenvalues.size(); ++k) {
                const auto &x = a.eigenvalues[k], &y = b.eigenvalues[k];
                same = x.kind == y.kind && x.eigenvalue == y.eigenvalue && x.iterations == y.iterations &&
                       x.converged == y.converged && x.parameters == y.parameters && same_matrix(x.kappa_a, y.kappa_a) &&
                       same_matrix(x.kappa_b, y.kappa_b);
            }
            return same;
        };
        for (const std::string& text : {ref["cases"][3]["input"].get<std::string>(), ref["cases"][0]["input"].get<std::string>(),
                                        ref["cases"][1]["input"].get<std::string>(),
                                        std::string("molecule = H2O\nbasis = aug-cc-pVDZ\nmemory = 0\n")}) {
            const psilab::MolecularResult p = psilab::prepare_molecular(molecular_input(text));
            psilab::RHFOptions o;
            o.threads = 1;
            o.memory_limit_mb = p.input.memory_mb;
            o.reference = p.reference;
            o.multiplicity = p.input.multiplicity;
            psilab::FockSlot fock;
            const psilab::RHFResult scf = psilab::run_scf(p.molecule, p.basis, o, psilab::RHFProgress(), &fock);
            CHECK(scf.converged && fock && fock->stored() == (p.input.memory_mb > 0.0));
            if (!scf.converged || !fock) continue;
            const psilab::StabilityAnalysis fresh = psilab::analyze_scf_stability(p.molecule, p.basis, scf, o);
            const psilab::StabilityAnalysis reuse = psilab::analyze_scf_stability(p.molecule, p.basis, scf, o, fock.get());
            CHECK(!fresh.reused_builder && reuse.reused_builder && reuse.integral_seconds == 0.0);
            CHECK(same_analysis(fresh, reuse));
            // the whole search (follow): with the SCF's builder, and with one of its own
            psilab::RHFResult a = scf, b = scf;
            const psilab::SCFStability sa = psilab::scf_stability(p.molecule, p.basis, a, o, "follow", 4, fock.get());
            const psilab::SCFStability sb = psilab::scf_stability(p.molecule, p.basis, b, o, "follow");
            CHECK(sa.fock_builds == 0 && sb.fock_builds == 1);
            bool same = sa.analyses.size() == sb.analyses.size() && sa.steps.size() == sb.steps.size() &&
                        sa.warnings == sb.warnings && sa.hessian_products == sb.hessian_products &&
                        sa.scf_iterations == sb.scf_iterations && sa.lowest_energy == sb.lowest_energy &&
                        a.total_energy == b.total_energy && same_matrix(a.C, b.C) && same_matrix(a.Cb, b.Cb);
            for (std::size_t k = 0; same && k < sa.analyses.size(); ++k) same = same_analysis(sa.analyses[k], sb.analyses[k]);
            for (std::size_t k = 0; same && k < sa.steps.size(); ++k) {
                const auto &x = sa.steps[k], &y = sb.steps[k];
                same = x.kind == y.kind && x.eigenvalue == y.eigenvalue && x.energy_after == y.energy_after &&
                       x.energy_other == y.energy_other && x.sign == y.sign && x.iterations == y.iterations &&
                       x.reference_after == y.reference_after;
            }
            // the texts, with the time masked
            auto masked = [](std::string t) { return t.substr(0, t.rfind("      Time ")); };
            CHECK(same && masked(sa.text) == masked(sb.text));
            std::printf("     %s: reused and fresh builder identical (1 thread): %s; %zu analyses, %zu steps\n",
                        p.basis.name.c_str(), same ? "yes" : "NO", sa.analyses.size(), sa.steps.size());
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
