// DIIS (P. Pulay, Chem. Phys. Lett. 73 (1980) 393; J. Comput. Chem. 3 (1982) 556) for amplitude equations.
// 29.0: moved unchanged from so_methods.cpp, for the spin-orbital engine and the string-based methods.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace psilab {

// DIIS (Pulay) on flattened vectors; returns the extrapolated vector or the last one.
class Diis {
public:
    explicit Diis(int size) : size_(size) {}
    std::vector<double> extrapolate(const std::vector<double>& x, const std::vector<double>& err) {
        xs_.push_back(x);
        es_.push_back(err);
        if (static_cast<int>(xs_.size()) > size_) {
            xs_.erase(xs_.begin());
            es_.erase(es_.begin());
        }
        const std::size_t m = xs_.size();
        if (m < 2) return x;
        const std::size_t N = m + 1;
        std::vector<double> B(N * N, 0.0), rhs(N, 0.0);
        double scale = 0.0;
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                double v = 0.0;
                for (std::size_t k = 0; k < es_[i].size(); ++k) v += es_[i][k] * es_[j][k];
                B[i * N + j] = B[j * N + i] = v;
                scale = std::max(scale, v);
            }
        if (scale <= 0.0) return x;
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < m; ++j) B[i * N + j] /= scale;
        for (std::size_t i = 0; i < m; ++i) B[i * N + m] = B[m * N + i] = -1.0;
        rhs[m] = -1.0;
        // Gaussian elimination
        std::vector<double> a = B, b = rhs;
        for (std::size_t c = 0; c < N; ++c) {
            std::size_t piv = c;
            for (std::size_t r = c + 1; r < N; ++r)
                if (std::fabs(a[r * N + c]) > std::fabs(a[piv * N + c])) piv = r;
            if (std::fabs(a[piv * N + c]) < 1e-14) {
                xs_.erase(xs_.begin());
                es_.erase(es_.begin());
                return x;
            }
            if (piv != c) {
                for (std::size_t q = 0; q < N; ++q) std::swap(a[piv * N + q], a[c * N + q]);
                std::swap(b[piv], b[c]);
            }
            for (std::size_t r = c + 1; r < N; ++r) {
                const double f = a[r * N + c] / a[c * N + c];
                for (std::size_t q = c; q < N; ++q) a[r * N + q] -= f * a[c * N + q];
                b[r] -= f * b[c];
            }
        }
        std::vector<double> cvec(N, 0.0);
        for (std::size_t r = N; r-- > 0;) {
            double sum = b[r];
            for (std::size_t q = r + 1; q < N; ++q) sum -= a[r * N + q] * cvec[q];
            cvec[r] = sum / a[r * N + r];
        }
        std::vector<double> out(x.size(), 0.0);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t k = 0; k < out.size(); ++k) out[k] += cvec[i] * xs_[i][k];
        return out;
    }

private:
    int size_;
    std::vector<std::vector<double>> xs_, es_;
};

}  // namespace psilab
