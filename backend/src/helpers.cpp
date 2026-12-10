#include "psilab/helpers.h"

#include <algorithm>
#include <cstdarg>
#include <cstdio>
#include <stdexcept>
#include <vector>

namespace psilab {

std::string strprintf(const char* fmt, ...) {
    va_list args;
    va_start(args, fmt);
    va_list copy;
    va_copy(copy, args);
    const int n = std::vsnprintf(nullptr, 0, fmt, copy);
    va_end(copy);
    std::string out(static_cast<std::size_t>(std::max(0, n)), '\0');
    std::vsnprintf(out.data(), out.size() + 1, fmt, args);
    va_end(args);
    return out;
}

std::string strprintf_cut(std::size_t buffer_size, const char* fmt, ...) {
    if (buffer_size == 0) throw std::invalid_argument("strprintf_cut: buffer_size must be at least 1");
    std::vector<char> buf(buffer_size, '\0');
    va_list args;
    va_start(args, fmt);
    std::vsnprintf(buf.data(), buf.size(), fmt, args);
    va_end(args);
    return buf.data();
}

}  // namespace psilab
