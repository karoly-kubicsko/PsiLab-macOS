// Small helpers shared by the backend, the terminal version and the tests: elapsed time and
// printf-style formatting into a std::string.
//
// 28.0 (review of 27.0, R-30): each helper is defined once, here and in helpers.cpp. Before, there
// was a file-local copy of seconds_since in 20 source files (and seconds_since_start in api.cpp,
// since in 13 test programs), and a file-local printf helper (format, fmt) in 7 files besides
// strprintf (then in output.cpp).
#pragma once

#include <chrono>
#include <cstddef>
#include <string>

#if defined(__GNUC__) || defined(__clang__)
#define PSILAB_PRINTF_FORMAT(fmt_index, first_arg) __attribute__((format(printf, fmt_index, first_arg)))
#else
#define PSILAB_PRINTF_FORMAT(fmt_index, first_arg)
#endif

namespace psilab {

// Seconds of the steady clock elapsed since t0.
inline double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// 28.0 (B9, OI-39): ln Gamma(x), the value of std::lgamma, without writing the global signgam.
// std::lgamma (POSIX lgamma) stores the sign of Gamma(x) in signgam, a data race when two jobs, or the
// threads of one job, call it at the same time (ThreadSanitizer, psilab_concurrent_jobs_tests: H2+ at
// h2plus.cpp:447 and :455; hydrogen.cpp:21); lgamma_r computes the same value (glibc: bit for bit at
// 1 001 597 arguments; macOS: the H2+ and hydrogen tests compare the values) and stores the sign in its argument.
double log_gamma(double x);

// printf into a std::string of any length.
std::string strprintf(const char* fmt, ...) PSILAB_PRINTF_FORMAT(1, 2);

// printf into a buffer of `buffer_size` bytes, returned as a std::string: a longer text is cut to
// buffer_size - 1 characters, as std::vsnprintf cuts it (and the text ends at an embedded NUL). This
// is the behaviour of the former file-local helpers, kept unchanged: buffer_size 1024 for gradient.cpp,
// hessian.cpp, molecular.cpp, nuclear_motion.cpp, optimizer.cpp and psilab_text.cpp, 2048 for
// scf_stability.cpp. buffer_size must be at least 1.
std::string strprintf_cut(std::size_t buffer_size, const char* fmt, ...) PSILAB_PRINTF_FORMAT(2, 3);

}  // namespace psilab
