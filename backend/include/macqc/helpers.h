// Small helpers shared by the backend, the terminal version and the tests: elapsed time.
//
// 28.0 (review of 27.0, R-30): each helper is defined once, here. 5.0-27.0 had a file-local copy of
// seconds_since in 20 source files (and seconds_since_start in api.cpp, since in 13 test programs).
#pragma once

#include <chrono>

namespace macqc {

// Seconds of the steady clock elapsed since t0.
inline double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace macqc
