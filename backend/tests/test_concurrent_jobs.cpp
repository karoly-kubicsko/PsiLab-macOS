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

    std::printf("%d checks, %d failed\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
