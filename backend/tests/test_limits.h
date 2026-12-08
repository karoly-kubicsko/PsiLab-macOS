// 28.0 (review of 27.0, R-11): the size limits of the test programs.
//
// PSILAB_TEST_MAX_NBF (largest number of basis functions, default 130) and PSILAB_TEST_MAX_DET
// (largest number of determinants, default 500000) select the larger reference cases. In 27.0 a
// value that did not parse was read as 0 (atoi/atof) and silently skipped every PySCF case while
// the program still passed. Here:
//  - a value that is not a non-negative number is an error (exit status 2);
//  - every group of reference comparisons prints how many cases it ran and skipped;
//  - a group of external references (PySCF, published values) fails if the limit skipped all of it;
//  - "full mode" (the manual rhf-full CI job, PSILAB_TEST_MAX_NBF=400) means PSILAB_TEST_MAX_NBF > 200
//    in every program (27.0: >= 100 in test_jobs.cpp, > 200 elsewhere).
#pragma once

#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace psilab_test {

// Full mode: PSILAB_TEST_MAX_NBF above this value.
constexpr int kFullModeNbf = 200;

// The value of the environment variable `name`, or `fallback` if it is not set. Exits with status 2
// if it is set but is not a finite non-negative number (with `integer`, also if it is not integral).
inline double env_limit(const char* name, double fallback, bool integer) {
    const char* e = std::getenv(name);
    if (!e) return fallback;
    char* end = nullptr;
    errno = 0;
    const double v = std::strtod(e, &end);
    while (end && (*end == ' ' || *end == '\t')) ++end;
    const bool ok = end != e && end && *end == '\0' && errno == 0 && std::isfinite(v) && v >= 0.0 &&
                    (!integer || (v == std::floor(v) && v <= 1.0e9));
    if (!ok) {
        std::printf("error: %s=\"%s\" is not a non-negative %s; refusing to run with an unknown limit\n", name, e,
                    integer ? "integer" : "number");
        std::fflush(stdout);
        std::fprintf(stderr, "error: %s=\"%s\" does not parse\n", name, e);
        std::exit(2);
    }
    return v;
}

inline int max_nbf() { return static_cast<int>(env_limit("PSILAB_TEST_MAX_NBF", 130.0, true)); }
inline double max_det() { return env_limit("PSILAB_TEST_MAX_DET", 5.0e5, false); }
inline bool full_mode() { return max_nbf() > kFullModeNbf; }

// Reads (and so validates) both limits and prints them; call it first in main().
inline void print_limits() {
    std::printf("limits: PSILAB_TEST_MAX_NBF = %d, PSILAB_TEST_MAX_DET = %.0f, full mode (MAX_NBF > %d): %s\n",
                max_nbf(), max_det(), kFullModeNbf, full_mode() ? "yes" : "no");
    std::fflush(stdout);
}

// The cases of one group of comparisons: how many ran and how many a limit skipped.
struct CaseCount {
    const char* what;   // e.g. "RHF energies against PySCF"
    const char* limit;  // the environment variable that selects the cases
    bool external;      // an external reference (PySCF, published values): skipping all of it is a failure
    int run = 0;
    int skipped = 0;

    CaseCount(const char* w, const char* l, bool ext) : what(w), limit(l), external(ext) {}

    // Prints the counts; returns false if this is an external reference and the limit skipped every case.
    bool report() const {
        std::printf("cases: %s: %d run, %d skipped (%s)\n", what, run, skipped, limit);
        if (external && run == 0) {
            std::printf("FAIL: %s: the limit %s skipped every case of this external reference\n", what, limit);
            std::fflush(stdout);
            return false;
        }
        std::fflush(stdout);
        return true;
    }
};

}  // namespace psilab_test
