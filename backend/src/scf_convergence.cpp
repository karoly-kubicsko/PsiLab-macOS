// 29.0: EDIIS, EDIIS + DIIS and the test for an SCF that stalls (scf_convergence.h).
#include "psilab/scf_convergence.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>


namespace psilab {

namespace {

// Solves a x = b (n x n, row by row, Gaussian elimination with partial pivoting) in place; false if singular.
bool solve_small(std::vector<double>& a, std::vector<double>& b, std::size_t n) {
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r)
            if (std::fabs(a[r * n + c]) > std::fabs(a[p * n + c])) p = r;
        if (std::fabs(a[p * n + c]) < 1.0e-14) return false;
        if (p != c) {
            for (std::size_t k = c; k < n; ++k) std::swap(a[p * n + k], a[c * n + k]);
            std::swap(b[p], b[c]);
        }
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = a[r * n + c] / a[c * n + c];
            if (f == 0.0) continue;
            for (std::size_t k = c; k < n; ++k) a[r * n + k] -= f * a[c * n + k];
            b[r] -= f * b[c];
        }
    }
    for (std::size_t r = n; r-- > 0;) {
        for (std::size_t k = r + 1; k < n; ++k) b[r] -= a[r * n + k] * b[k];
        b[r] /= a[r * n + r];
    }
    return true;
}

// Tr[(A1 - A2)(B1 - B2)] of symmetric matrices
double difference_product(const Matrix& a1, const Matrix& a2, const Matrix& b1, const Matrix& b2) {
    double s = 0.0;
    for (std::size_t i = 0; i < a1.rows(); ++i)
        for (std::size_t j = 0; j < a1.cols(); ++j) s += (a1(i, j) - a2(i, j)) * (b1(i, j) - b2(i, j));
    return s;
}

}  // namespace

std::vector<double> ediis_coefficients(const std::vector<double>& E, const Matrix& B, double* value) {
    const std::size_t m = E.size();
    if (m == 0 || m > 12 || B.rows() != m || B.cols() != m) throw std::invalid_argument("EDIIS: wrong number of iterations");
    const double e0 = *std::min_element(E.begin(), E.end());
    // the scale of the systems: energies relative to the lowest one and the elements of B
    double scale = 0.0;
    for (std::size_t i = 0; i < m; ++i) {
        scale = std::max(scale, E[i] - e0);
        for (std::size_t j = 0; j < m; ++j) scale = std::max(scale, std::fabs(B(i, j)));
    }
    if (!(scale > 0.0)) scale = 1.0;
    auto energy = [&](const std::vector<double>& c) {
        double f = 0.0;
        for (std::size_t i = 0; i < m; ++i) {
            double bc = 0.0;
            for (std::size_t j = 0; j < m; ++j) bc += B(i, j) * c[j];
            f += c[i] * ((E[i] - e0) - 0.25 * bc);
        }
        return f;
    };
    std::vector<double> best;
    double lowest = std::numeric_limits<double>::infinity();
    for (std::size_t face = 1; face < (std::size_t(1) << m); ++face) {
        std::vector<std::size_t> idx;
        for (std::size_t i = 0; i < m; ++i)
            if (face & (std::size_t(1) << i)) idx.push_back(i);
        const std::size_t r = idx.size(), n = r + 1;
        std::vector<double> c(m, 0.0);
        if (r == 1) {
            c[idx[0]] = 1.0;
        } else {
            // stationary with sum c = 1:  1/2 sum_j B_ij c_j + lambda = E_i
            std::vector<double> a(n * n, 0.0), b(n, 0.0);
            for (std::size_t i = 0; i < r; ++i) {
                for (std::size_t j = 0; j < r; ++j) a[i * n + j] = 0.5 * B(idx[i], idx[j]) / scale;
                a[i * n + r] = a[r * n + i] = 1.0;
                b[i] = (E[idx[i]] - e0) / scale;
            }
            b[r] = 1.0;
            if (!solve_small(a, b, n)) continue;
            bool inside = true;
            double sum = 0.0;
            for (std::size_t i = 0; i < r; ++i) {
                inside = inside && std::isfinite(b[i]) && b[i] >= -1.0e-12;
                sum += std::max(b[i], 0.0);
            }
            if (!inside || !(sum > 0.0)) continue;
            for (std::size_t i = 0; i < r; ++i) c[idx[i]] = std::max(b[i], 0.0) / sum;
        }
        const double f = energy(c);
        if (f < lowest) {
            lowest = f;
            best = std::move(c);
        }
    }
    if (value) *value = lowest + e0;
    return best;
}

double ediis_weight(double error, double smallest_error) {
    if (error < kDiisBelow) return 0.0;
    if (error > kEdiisAbove || error > 1.1 * smallest_error) return 1.0;
    return error / kEdiisAbove;
}

double ediis_error(const Matrix& X, const Matrix& gradient) {
    const std::size_t n = X.rows(), m = X.cols();
    if (gradient.rows() != m || gradient.cols() != m) throw std::invalid_argument("EDIIS: wrong size of the orbital gradient");
    if (m == 0) return 0.0;
    Matrix U = X;  // the eigenvectors of S: the columns of X normalised
    for (std::size_t k = 0; k < m; ++k) {
        double s = 0.0;
        for (std::size_t i = 0; i < n; ++i) s += X(i, k) * X(i, k);
        const double f = 1.0 / std::sqrt(s);
        for (std::size_t i = 0; i < n; ++i) U(i, k) *= f;
    }
    Matrix T(n, m), G(n, n);  // U g, U g U'
    gemm(false, false, n, m, m, 1.0, U.data(), m, gradient.data(), m, 0.0, T.data(), m, 1);
    gemm(false, true, n, n, m, 1.0, T.data(), m, U.data(), m, 0.0, G.data(), n, 1);
    double largest = 0.0;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) largest = std::max(largest, std::fabs(G(i, j)));
    return largest;
}

void EdiisHistory::add(double energy, double error, std::vector<Matrix> densities, std::vector<Matrix> focks,
                       std::vector<Matrix> combined) {
    const std::size_t keep = energies_.size() == size_ ? size_ - 1 : energies_.size(), drop = energies_.size() - keep;
    if (drop) {
        energies_.erase(energies_.begin());
        errors_.erase(errors_.begin());
        densities_.erase(densities_.begin());
        focks_.erase(focks_.begin());
        combined_.erase(combined_.begin());
    }
    energies_.push_back(energy);
    errors_.push_back(error);
    densities_.push_back(std::move(densities));
    focks_.push_back(std::move(focks));
    combined_.push_back(std::move(combined));
    Matrix B(keep + 1, keep + 1);
    for (std::size_t i = 0; i < keep; ++i)
        for (std::size_t j = 0; j < keep; ++j) B(i, j) = B_(i + drop, j + drop);
    auto fock = [&](std::size_t i) -> const std::vector<Matrix>& { return focks_[i].empty() ? combined_[i] : focks_[i]; };
    for (std::size_t i = 0; i < keep; ++i) {
        double s = 0.0;
        for (std::size_t k = 0; k < densities_[i].size(); ++k)
            s += difference_product(fock(i)[k], fock(keep)[k], densities_[i][k], densities_[keep][k]);
        B(i, keep) = B(keep, i) = s;
    }
    B_ = std::move(B);
}

double EdiisHistory::smallest_error() const { return errors_.empty() ? 0.0 : *std::min_element(errors_.begin(), errors_.end()); }

std::vector<Matrix> EdiisHistory::combine(std::vector<double>* coefficients) const {
    const std::vector<double> c = ediis_coefficients(energies_, B_);
    std::vector<Matrix> F;
    for (const Matrix& f : combined_.back()) F.emplace_back(f.rows(), f.cols());
    for (std::size_t i = 0; i < c.size(); ++i) {
        if (c[i] == 0.0) continue;
        for (std::size_t k = 0; k < F.size(); ++k)
            for (std::size_t a = 0; a < F[k].rows(); ++a)
                for (std::size_t b = 0; b < F[k].cols(); ++b) F[k](a, b) += c[i] * combined_[i][k](a, b);
    }
    if (coefficients) *coefficients = c;
    return F;
}

bool StallTest::stalled(int iteration, double energy, double gradient, bool counts) {
    if (!counts) {
        last_ = iteration;
        return false;
    }
    if (gradient < gradient_ || energy < energy_ - kScfStallEnergy) last_ = iteration;
    gradient_ = std::min(gradient_, gradient);
    energy_ = std::min(energy_, energy);
    return window_ > 0 && iteration - last_ >= window_;
}

void SCFStartChoice::add(int iteration, double energy, const Matrix& a, const Matrix& b) {
    last_ = {iteration, energy, a, b};
    if (lowest_.iteration == 0 || energy < lowest_.energy) lowest_ = last_;
}

}  // namespace psilab
