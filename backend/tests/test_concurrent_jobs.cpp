// ΨLab 28.0 (review of 27.0, R-26): coupled-cluster jobs that run at the same time through the C API
// (psilab_run_job), as in the app, which can run a single job and a potential-curve scan at once.
//
// Until 28.0 the number of threads of the tensor products was a global (g_threads, tensor.cpp),
// written at the start of every coupled-cluster or spin-orbital job and read during it: a data race
// between two such jobs, and a job could run its products with the other job's thread count. Since
// 28.0 each job passes its own count. This test runs three jobs, first one after the other and then
// all at the same time, and checks that the concurrent results equal the sequential ones: a UCCSD
// energy (spin-orbital engine, 1 thread) and two CCSD geometry optimisations (CCSD Lambda equations,
// cc_gradient.cpp; 1 and 3 threads). Built with -fsanitize=thread, it shows the race on 27.0 and its
// absence since 28.0 (pull request of WP8); in the normal build it checks the results.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <functional>
#include <cmath>
#include <cstdio>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "psilab/helpers.h"
#include "psilab/psilab_api.h"
#include "nlohmann/json.hpp"

using json = nlohmann::json;

static int g_failures = 0;
static int g_checks = 0;

#define CHECK(cond)                                                              \
    do {                                                                         \
        ++g_checks;                                                              \
        if (!(cond)) {                                                           \
            ++g_failures;                                                        \
            std::printf("FAILED: %s (%s:%d)\n", #cond, __FILE__, __LINE__);      \
        }                                                                        \
    } while (0)

static json run(const json& input) {
    psilab_job* job = psilab_job_create();
    char* r = psilab_run_job(input.dump().c_str(), job);
    const json j = json::parse(r);
    psilab_free(r);
    psilab_job_free(job);
    return j;
}

struct Outcome {
    bool ok = false;
    double energy = 0.0;
    std::string error;
};

static Outcome outcome(const json& r) {
    Outcome o;
    if (!r["error"].is_null()) {
        o.error = r["error"].get<std::string>();
        return o;
    }
    o.ok = r["job"]["termination"] == "normal";
    o.energy = r["job"]["finalEnergy"].get<double>();
    if (!o.ok) o.error = "termination " + r["job"]["termination"].dump();
    return o;
}

int main() {
    std::printf("28.0 (review of 27.0, R-26): coupled-cluster jobs at the same time (C API)\n");
    // UCCSD/6-31G of NH2 at its UHF/6-31G* minimum (review of 27.0, A.3): the spin-orbital engine
    const json nh2 = json::array({{{"symbol", "N"}, {"x", 0.0011334408}, {"y", -0.0009592578}, {"z", -0.0000511175}},
                                  {{"symbol", "H"}, {"x", 1.0126780154}, {"y", 0.0445431254}, {"z", 0.0002459990}},
                                  {{"symbol", "H"}, {"x", -0.2938114563}, {"y", 0.9664161324}, {"z", 0.0498051185}}});
    const json uccsd = {{"molecule", "custom"}, {"atoms", nh2},     {"multiplicity", 2}, {"reference", "UHF"},
                        {"method", "CCSD"},     {"basis", "6-31G"}, {"threads", 1},      {"printLevel", 0}};
    // CCSD/6-31G optimisations of H2O: analytic gradients from the CCSD Lambda equations (cc_gradient.cpp)
    const json opt1 = {{"molecule", "H2O"}, {"method", "CCSD"}, {"basis", "6-31G"},
                       {"job", "opt"},      {"threads", 1},     {"printLevel", 0}};
    json opt3 = opt1;
    opt3["threads"] = 3;
    const std::vector<std::pair<std::string, json>> jobs = {
        {"UCCSD NH2 (1 thread)", uccsd}, {"CCSD opt H2O (1 thread)", opt1}, {"CCSD opt H2O (3 threads)", opt3}};
    // the values of these jobs (ΨLab 28.0), so that a wrong job set-up is noticed
    const std::vector<double> expected = {-55.6332421205, -76.1207714746, -76.1207714746};
    constexpr int kRepeats = 2;

    std::vector<Outcome> sequential;
    for (std::size_t i = 0; i < jobs.size(); ++i) {
        const auto t0 = std::chrono::steady_clock::now();
        sequential.push_back(outcome(run(jobs[i].second)));
        const Outcome& o = sequential.back();
        std::printf("     one after the other: %-26s %.10f E_h%s (%.1f s)\n", jobs[i].first.c_str(), o.energy,
                    o.ok ? "" : (" error: " + o.error).c_str(), psilab::seconds_since(t0));
        CHECK(o.ok);
        CHECK(std::fabs(o.energy - expected[i]) < 1e-9);
    }

    std::vector<std::vector<Outcome>> concurrent(jobs.size(), std::vector<Outcome>(kRepeats));
    const auto t1 = std::chrono::steady_clock::now();
    std::vector<std::thread> threads;
    for (std::size_t i = 0; i < jobs.size(); ++i)
        threads.emplace_back([&, i] {
            for (Outcome& o : concurrent[i]) o = outcome(run(jobs[i].second));
        });
    for (std::thread& t : threads) t.join();
    std::printf("     at the same time: the %zu jobs, %d times each (%.1f s)\n", jobs.size(), kRepeats,
                psilab::seconds_since(t1));
    double worst = 0.0;
    for (std::size_t i = 0; i < jobs.size(); ++i)
        for (int k = 0; k < kRepeats; ++k) {
            const Outcome& o = concurrent[i][static_cast<std::size_t>(k)];
            CHECK(o.ok);
            if (!o.ok) std::printf("     %s, run %d: %s\n", jobs[i].first.c_str(), k + 1, o.error.c_str());
            worst = std::max(worst, std::fabs(o.energy - sequential[i].energy));
        }
    std::printf("     largest difference concurrent - sequential: %.3e E_h (tolerance 1e-10)\n", worst);
    CHECK(worst < 1e-10);

    // 28.0 (B9, OI-39): the other job types at the same time (WP8 ran only coupled-cluster jobs concurrently):
    // an RHF + MP2 energy (stored-integral Fock builds on 2 threads), a relaxed scan, two nuclear-motion jobs
    // with an export each (the shared export slot, g_nuclear_export_mutex in api.cpp) and H2+ curves (the
    // cached quadratures of h2plus.cpp, guarded by a mutex). Each returns a few numbers; the concurrent ones
    // must equal the sequential ones. In the ThreadSanitizer build (PSILAB_SANITIZE=thread, the sanitizer job
    // of backend.yml) this checks the shared state that a static scan found guarded (open-issues.md, OI-39).
    std::printf("28.0 (B9, OI-39): SCF/MP2, scan, nuclear-motion and H2+ jobs at the same time (C API)\n");
    auto job_values = [](const json& input) {
        const Outcome o = outcome(run(input));
        if (!o.ok) std::printf("     error: %s\n", o.error.c_str());
        return std::vector<double>{o.ok ? o.energy : NAN};
    };
    auto nuclear_values = [](int index) {
        char* raw = psilab_nuclear_run_job(R"({"isotopologue":"D2(16)O","radialPoints":8,"angularPoints":10,"levels":4,
                                              "coordinates":"radau","threads":2})", nullptr);
        const json j = json::parse(raw);
        psilab_free(raw);
        std::vector<double> v;
        if (!j["error"].is_null()) {
            std::printf("     nuclear-motion error: %s\n", j["error"].get<std::string>().c_str());
            return std::vector<double>{NAN};
        }
        for (const auto& l : j["levels"]) v.push_back(l["energy"].get<double>());
        // the export of this result: written, or (another run replaced the slot in the meantime) refused with
        // the documented message; both are correct, a crash or a torn identifier is not
        const std::string path = "concurrent_export_" + std::to_string(index) + ".txt";
        char* e = psilab_nuclear_export(("{\"exportId\":\"" + j["exportId"].get<std::string>() + "\",\"path\":\"" + path +
                                         "\",\"eigenvalues\":true}").c_str());
        const json r = json::parse(e);
        psilab_free(e);
        const bool replaced = r["error"].is_string() && r["error"].get<std::string>().find("no longer in memory") != std::string::npos;
        v.push_back(r["error"].is_null() || replaced ? 1.0 : NAN);
        std::remove(path.c_str());
        return v;
    };
    auto h2plus_values = [] {
        char* t = psilab_h2plus(R"({"task":"curves","states":[{"m":0,"q":0,"k":0},{"m":1,"q":0,"k":0}],"Rmin":0.5,"Rmax":8,"points":24})");
        const json c = json::parse(t);
        psilab_free(t);
        if (!c["error"].is_null()) return std::vector<double>{NAN};
        std::vector<double> v;
        for (const auto& curve : c["curves"])
            for (const auto& e : curve["total"]) v.push_back(e.get<double>());
        return v;
    };
    const json mp2 = {{"molecule", "H2O"}, {"method", "MP2"}, {"basis", "cc-pVDZ"}, {"threads", 2}, {"printLevel", 0}};
    const json scan = {{"molecule", "H2O"}, {"method", "HF"}, {"basis", "STO-3G"}, {"job", "scan"},
                       {"scan", "B 1 2 S 2 0.05"}, {"threads", 2}, {"printLevel", 0}};
    const std::vector<std::pair<std::string, std::function<std::vector<double>(int)>>> other = {
        {"RHF + MP2 H2O/cc-pVDZ (2 threads)", [&](int) { return job_values(mp2); }},
        {"HF relaxed scan H2O (2 threads)", [&](int) { return job_values(scan); }},
        {"nuclear motion D2O + export (2 threads)", [&](int i) { return nuclear_values(i); }},
        {"nuclear motion D2O + export, second", [&](int i) { return nuclear_values(100 + i); }},
        {"H2+ curves (cached quadratures)", [&](int) { return h2plus_values(); }},
    };
    std::vector<std::vector<double>> seq2;
    for (std::size_t i = 0; i < other.size(); ++i) {
        const auto t0 = std::chrono::steady_clock::now();
        seq2.push_back(other[i].second(static_cast<int>(i)));
        bool finite = !seq2.back().empty();
        for (double x : seq2.back()) finite = finite && std::isfinite(x);
        std::printf("     one after the other: %-40s %zu values (%.1f s)\n", other[i].first.c_str(), seq2.back().size(),
                    psilab::seconds_since(t0));
        CHECK(finite);
    }
    std::vector<std::vector<std::vector<double>>> conc2(other.size(), std::vector<std::vector<double>>(kRepeats));
    const auto t2 = std::chrono::steady_clock::now();
    std::vector<std::thread> threads2;
    for (std::size_t i = 0; i < other.size(); ++i)
        threads2.emplace_back([&, i] {
            for (int k = 0; k < kRepeats; ++k)
                conc2[i][static_cast<std::size_t>(k)] = other[i].second(static_cast<int>(10 * (i + 1) + k));
        });
    for (std::thread& t : threads2) t.join();
    std::printf("     at the same time: the %zu jobs, %d times each (%.1f s)\n", other.size(), kRepeats,
                psilab::seconds_since(t2));
    double worst2 = 0.0;
    for (std::size_t i = 0; i < other.size(); ++i)
        for (const std::vector<double>& v : conc2[i]) {
            CHECK(v.size() == seq2[i].size());
            for (std::size_t k = 0; k < v.size() && k < seq2[i].size(); ++k) {
                CHECK(std::isfinite(v[k]));
                worst2 = std::max(worst2, std::fabs(v[k] - seq2[i][k]));
            }
        }
    std::printf("     largest difference concurrent - sequential: %.3e (tolerance 1e-10)\n", worst2);
    CHECK(worst2 < 1e-10);

    std::printf("%d checks, %d failed\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
