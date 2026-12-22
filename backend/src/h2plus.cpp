// ΨLab 27.0: the exact (Born–Oppenheimer) solution of the hydrogen molecule ion H₂⁺ in prolate
// spheroidal coordinates; see h2plus.h for the equations and the method.
#include "psilab/h2plus.h"
#include "psilab/constants.h"
#include "psilab/helpers.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <map>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "psilab/gto_integrals.h"
#include "psilab/hydrogen.h"
#include "psilab/linalg.h"
#include "psilab/parallel.h"
#include "nlohmann/json.hpp"

namespace psilab {
namespace h2plus {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kHartreeToEV = codata2018::kHartreeInElectronvolts;

// ---------------------------------------------------------------------------------------------
// Generalised Gauss–Laguerre quadrature ∫_0^∞ t^α e^{-t} f(t) dt ≈ Σ w_i f(t_i), exact for
// polynomials of degree ≤ 2n - 1. Nodes: eigenvalues of the Jacobi matrix (Golub–Welsch), refined by
// Newton's method; weights w_i = Γ(n+α+1) t_i / (n! (n+1)² L_{n+1}^{(α)}(t_i)²) (in logarithms).

// log|L_k^{(α)}(x)| and its sign, and L_{k-1} relative to it (the recurrence rescaled against overflow)
struct LaguerreLog {
    double log_abs = 0;   // log|L_k|
    double sign = 1;
    double ratio = 0;     // L_{k-1}/L_k
};

LaguerreLog laguerre_log(int k, double alpha, double x) {
    double prev = 1.0, cur = 1.0 + alpha - x, scale = 0.0;
    if (k == 0) return {0.0, 1.0, 0.0};
    for (int j = 1; j < k; ++j) {
        const double next = ((2.0 * j + 1.0 + alpha - x) * cur - (j + alpha) * prev) / (j + 1.0);
        prev = cur;
        cur = next;
        const double a = std::fabs(cur);
        if (a > 1e100) {
            cur /= a;
            prev /= a;
            scale += std::log(a);
        }
    }
    LaguerreLog out;
    out.log_abs = scale + std::log(std::fabs(cur));
    out.sign = cur < 0 ? -1.0 : 1.0;
    out.ratio = cur != 0 ? prev / cur : 0.0;
    return out;
}

struct Quadrature {
    std::vector<double> t, w;
};

Quadrature make_gauss_laguerre(int n, double alpha) {
    Matrix J(static_cast<std::size_t>(n), static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        J(i, i) = 2.0 * i + alpha + 1.0;
        if (i + 1 < n) J(i, i + 1) = J(i + 1, i) = std::sqrt((i + 1.0) * (i + 1.0 + alpha));
    }
    const EigenResult e = symmetric_eigen(J);
    Quadrature q;
    q.t.resize(static_cast<std::size_t>(n));
    q.w.resize(static_cast<std::size_t>(n));
    const double log_c = log_gamma(n + alpha + 1.0) - log_gamma(n + 1.0) - 2.0 * std::log(n + 1.0);
    for (int i = 0; i < n; ++i) {
        double x = e.values[static_cast<std::size_t>(i)];
        // Newton on L_n^{(α)}: L_n' = (n L_n - (n+α) L_{n-1})/x
        for (int it = 0; it < 8; ++it) {
            const LaguerreLog L = laguerre_log(n, alpha, x);
            const double d = (n - (n + alpha) * L.ratio) / x;  // L_n'/L_n
            if (!(std::fabs(d) > 0)) break;
            const double dx = 1.0 / d;
            x -= dx;
            if (std::fabs(dx) <= 1e-15 * x) break;
        }
        const LaguerreLog L1 = laguerre_log(n + 1, alpha, x);
        q.t[static_cast<std::size_t>(i)] = x;
        q.w[static_cast<std::size_t>(i)] = std::exp(log_c + std::log(x) - 2.0 * L1.log_abs);
    }
    return q;
}

// The quadrature and the Laguerre basis at its nodes, cached by (m, basis size): they do not depend
// on p (the nodes are in t = 2p(ξ-1)).
struct XiTables {
    int m = 0, n = 0, nq = 0;
    Quadrature q;
    std::vector<double> L;   // L̃_j(t_i) = √(j!/(j+m)!) L_j^{(m)}(t_i), [j * nq + i]
    std::vector<double> dL;  // dL̃_j/dt
    std::vector<double> scale;  // √(j!/(j+m)!)
};

const XiTables& xi_tables(int m, int n) {
    static std::mutex mutex;
    static std::map<std::pair<int, int>, XiTables> cache;
    std::lock_guard<std::mutex> lock(mutex);
    auto it = cache.find({m, n});
    if (it != cache.end()) return it->second;
    XiTables T;
    T.m = m;
    T.n = n;
    T.nq = n + m + 6;
    T.q = make_gauss_laguerre(T.nq, m >= 1 ? m - 1.0 : 0.0);
    T.L.assign(static_cast<std::size_t>(n * T.nq), 0.0);
    T.dL.assign(static_cast<std::size_t>(n * T.nq), 0.0);
    T.scale.resize(static_cast<std::size_t>(n));
    for (int j = 0; j < n; ++j)
        T.scale[static_cast<std::size_t>(j)] = std::exp(0.5 * (log_gamma(j + 1.0) - log_gamma(j + m + 1.0)));
    for (int i = 0; i < T.nq; ++i) {
        const double t = T.q.t[static_cast<std::size_t>(i)];
        // L_j^{(m)} and L_{j-1}^{(m+1)} (dL_j^{(m)}/dt = -L_{j-1}^{(m+1)})
        double a0 = 1.0, a1 = 1.0 + m - t;      // L^{(m)}
        double b0 = 1.0, b1 = 2.0 + m - t;      // L^{(m+1)}
        for (int j = 0; j < n; ++j) {
            double Lj, Dj;
            if (j == 0) {
                Lj = 1.0;
                Dj = 0.0;
            } else if (j == 1) {
                Lj = a1;
                Dj = -1.0;
            } else {
                // advance L^{(m)} to j and L^{(m+1)} to j-1
                const double an = ((2.0 * (j - 1) + 1.0 + m - t) * a1 - (j - 1 + m) * a0) / j;
                a0 = a1;
                a1 = an;
                Lj = a1;
                if (j == 2) {
                    Dj = -b1;
                } else {
                    const double bn = ((2.0 * (j - 2) + 1.0 + m + 1 - t) * b1 - (j - 2 + m + 1) * b0) / (j - 1);
                    b0 = b1;
                    b1 = bn;
                    Dj = -b1;
                }
            }
            T.L[static_cast<std::size_t>(j * T.nq + i)] = T.scale[static_cast<std::size_t>(j)] * Lj;
            T.dL[static_cast<std::size_t>(j * T.nq + i)] = T.scale[static_cast<std::size_t>(j)] * Dj;
        }
    }
    return cache.emplace(std::make_pair(m, n), std::move(T)).first->second;
}

// Cholesky S = L Lᵀ (lower, in place); throws if S is not positive definite.
void cholesky(Matrix& S) {
    const std::size_t n = S.rows();
    for (std::size_t j = 0; j < n; ++j) {
        double d = S(j, j);
        for (std::size_t k = 0; k < j; ++k) d -= S(j, k) * S(j, k);
        if (!(d > 0)) throw std::runtime_error("h2plus: the overlap matrix of the ξ basis is not positive definite");
        S(j, j) = std::sqrt(d);
        for (std::size_t i = j + 1; i < n; ++i) {
            double v = S(i, j);
            for (std::size_t k = 0; k < j; ++k) v -= S(i, k) * S(j, k);
            S(i, j) = v / S(j, j);
        }
        for (std::size_t k = j + 1; k < n; ++k) S(j, k) = 0.0;
    }
}

struct XiResult {
    std::vector<double> values;  // μ ascending
    Matrix vectors;              // columns: coefficients (cᵀ S c = 1)
    double xi2 = 0;              // ⟨ξ²⟩ of the wanted vector
};

// The ξ equation: eigenvalues μ of -d/dξ (ξ²-1) d/dξ + m²/(ξ²-1) + p²ξ² - aξ in n Hylleraas functions.
// want >= 0: also the eigenvector of that eigenvalue and its ⟨ξ²⟩.
XiResult xi_problem(double p, int m, double a, int n, int want) {
    const XiTables& T = xi_tables(m, n);
    const int nq = T.nq;
    std::vector<double> wdd(static_cast<std::size_t>(nq)), wd0(static_cast<std::size_t>(nq)),
        w00(static_cast<std::size_t>(nq)), ws(static_cast<std::size_t>(nq)), wx2(static_cast<std::size_t>(nq));
    for (int i = 0; i < nq; ++i) {
        const double t = T.q.t[static_cast<std::size_t>(i)];
        const double W = T.q.w[static_cast<std::size_t>(i)] / (2.0 * p);
        const double s = t / (2.0 * p), xi = 1.0 + s, D = s * (s + 2.0);
        double Em1 = 0.0, E0 = 1.0;
        if (m >= 1) {
            Em1 = std::pow((s + 2.0) / (2.0 * p), m - 1);
            E0 = Em1 * D;
        }
        const double E1 = E0 * D;
        // the derivative in ξ of a basis function: w (g L̃ + 2p dL̃/dt), g = mξ/(ξ²-1) - p
        wdd[static_cast<std::size_t>(i)] = W * E1 * 4.0 * p * p;
        wd0[static_cast<std::size_t>(i)] = W * (E1 * (-p) + m * xi * E0) * 2.0 * p;
        const double kin00 = E1 * p * p - 2.0 * p * m * xi * E0 + m * m * xi * xi * Em1;
        const double pot = E0 * (p * p * xi * xi - a * xi) + m * m * Em1;
        w00[static_cast<std::size_t>(i)] = W * (kin00 + pot);
        ws[static_cast<std::size_t>(i)] = W * E0;
        wx2[static_cast<std::size_t>(i)] = W * E0 * xi * xi;
    }
    Matrix K(static_cast<std::size_t>(n), static_cast<std::size_t>(n)), S(static_cast<std::size_t>(n), static_cast<std::size_t>(n));
    for (int r = 0; r < n; ++r) {
        const double* Lr = &T.L[static_cast<std::size_t>(r * nq)];
        const double* Dr = &T.dL[static_cast<std::size_t>(r * nq)];
        for (int c = 0; c <= r; ++c) {
            const double* Lc = &T.L[static_cast<std::size_t>(c * nq)];
            const double* Dc = &T.dL[static_cast<std::size_t>(c * nq)];
            double k = 0.0, s = 0.0;
            for (int i = 0; i < nq; ++i) {
                k += wdd[static_cast<std::size_t>(i)] * Dr[i] * Dc[i] + wd0[static_cast<std::size_t>(i)] * (Dr[i] * Lc[i] + Lr[i] * Dc[i]) +
                     w00[static_cast<std::size_t>(i)] * Lr[i] * Lc[i];
                s += ws[static_cast<std::size_t>(i)] * Lr[i] * Lc[i];
            }
            K(r, c) = K(c, r) = k;
            S(r, c) = S(c, r) = s;
        }
    }
    // A = L⁻¹ K L⁻ᵀ
    cholesky(S);
    Matrix Y(static_cast<std::size_t>(n), static_cast<std::size_t>(n));  // L⁻¹ K
    for (int c = 0; c < n; ++c) {
        for (int r = 0; r < n; ++r) {
            double v = K(r, c);
            for (int k = 0; k < r; ++k) v -= S(r, k) * Y(k, c);
            Y(r, c) = v / S(r, r);
        }
    }
    Matrix A(static_cast<std::size_t>(n), static_cast<std::size_t>(n));  // (L⁻¹ (L⁻¹ K)ᵀ)ᵀ
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            double v = Y(r, c);
            for (int k = 0; k < c; ++k) v -= S(c, k) * A(r, k);
            A(r, c) = v / S(c, c);
        }
    }
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < r; ++c) A(r, c) = A(c, r) = 0.5 * (A(r, c) + A(c, r));
    const EigenResult e = symmetric_eigen(A);
    XiResult out;
    out.values = e.values;
    if (want >= 0) {
        // c = L⁻ᵀ y
        out.vectors = Matrix(static_cast<std::size_t>(n), 1);
        for (int r = n - 1; r >= 0; --r) {
            double v = e.vectors(static_cast<std::size_t>(r), static_cast<std::size_t>(want));
            for (int k = r + 1; k < n; ++k) v -= S(k, r) * out.vectors(static_cast<std::size_t>(k), 0);
            out.vectors(static_cast<std::size_t>(r), 0) = v / S(r, r);
        }
        double x2 = 0.0;
        for (int i = 0; i < nq; ++i) {
            double f = 0.0;
            for (int j = 0; j < n; ++j) f += out.vectors(static_cast<std::size_t>(j), 0) * T.L[static_cast<std::size_t>(j * nq + i)];
            x2 += wx2[static_cast<std::size_t>(i)] * f * f;
        }
        out.xi2 = x2;
    }
    return out;
}

struct EtaResult {
    std::vector<double> values;  // ν ascending
    std::vector<double> vector;  // of the wanted one
    double eta2 = 0;
};

// The η equation: eigenvalues ν of -d/dη (1-η²) d/dη + m²/(1-η²) - p²η² - bη in P̄_l^m, l = m … m+n-1.
EtaResult eta_problem(double p, int m, double b, int n, int want) {
    const int n1 = n + 1;
    std::vector<double> off(static_cast<std::size_t>(n1), 0.0);  // ⟨l|η|l+1⟩ for l = m + i
    for (int i = 0; i < n1; ++i) {
        const double l = m + i;
        off[static_cast<std::size_t>(i)] = std::sqrt(((l + 1) * (l + 1) - double(m) * m) / ((2 * l + 1) * (2 * l + 3)));
    }
    auto eta = [&](int i, int j) -> double {
        if (j == i + 1) return off[static_cast<std::size_t>(i)];
        if (i == j + 1) return off[static_cast<std::size_t>(j)];
        return 0.0;
    };
    Matrix H(static_cast<std::size_t>(n), static_cast<std::size_t>(n), 0.0), X2(static_cast<std::size_t>(n), static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = std::max(0, i - 2); j <= std::min(n - 1, i + 2); ++j) {
            double v = 0.0;
            for (int k = std::max(0, i - 1); k <= std::min(n1 - 1, i + 1); ++k) v += eta(i, k) * eta(k, j);
            X2(i, j) = v;
        }
    }
    for (int i = 0; i < n; ++i) {
        const double l = m + i;
        for (int j = 0; j < n; ++j) H(i, j) = -p * p * X2(i, j) - b * eta(i, j);
        H(i, i) += l * (l + 1);
    }
    const EigenResult e = symmetric_eigen(H);
    EtaResult out;
    out.values = e.values;
    if (want >= 0) {
        out.vector.resize(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) out.vector[static_cast<std::size_t>(i)] = e.vectors(static_cast<std::size_t>(i), static_cast<std::size_t>(want));
        double x2 = 0.0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) x2 += out.vector[static_cast<std::size_t>(i)] * X2(i, j) * out.vector[static_cast<std::size_t>(j)];
        out.eta2 = x2;
    }
    return out;
}

int auto_eta(double p, const StateId& s) { return std::min(200, 30 + 2 * s.q + static_cast<int>(std::ceil(2.5 * p))); }
int auto_xi(const StateId& s) { return std::min(90, 34 + 3 * s.k + s.m); }

// Brent's method for a root of a monotone f in [a, b] with f(a) ≤ 0 ≤ f(b)
template <class F>
double brent_root(F f, double a, double b, double fa, double fb, double tol) {
    double c = a, fc = fa, d = b - a, e = d;
    for (int iter = 0; iter < 200; ++iter) {
        if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) {
            c = a;
            fc = fa;
            d = e = b - a;
        }
        if (std::fabs(fc) < std::fabs(fb)) {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        const double tol1 = 2.0 * 1e-16 * std::fabs(b) + 0.5 * tol;
        const double xm = 0.5 * (c - b);
        if (std::fabs(xm) <= tol1 || fb == 0.0) return b;
        if (std::fabs(e) >= tol1 && std::fabs(fa) > std::fabs(fb)) {
            double pp, qq, r;
            const double s = fb / fa;
            if (a == c) {
                pp = 2.0 * xm * s;
                qq = 1.0 - s;
            } else {
                qq = fa / fc;
                r = fb / fc;
                pp = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                qq = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (pp > 0) qq = -qq;
            pp = std::fabs(pp);
            const double min1 = 3.0 * xm * qq - std::fabs(tol1 * qq);
            const double min2 = std::fabs(e * qq);
            if (2.0 * pp < std::min(min1, min2)) {
                e = d;
                d = pp / qq;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        b += std::fabs(d) > tol1 ? d : (xm > 0 ? tol1 : -tol1);
        fb = f(b);
    }
    return b;
}

// normalised associated Legendre functions P̄_l^m(x) (no Condon–Shortley phase), l = m … m+n-1
void legendre_normalised(int m, int n, double x, double* out) {
    const double s2 = std::max(0.0, (1.0 - x) * (1.0 + x));
    // P̄_m^m = √((2m+1)/2 / (2m)!) (2m-1)!! (1-x²)^{m/2}
    const double log_dfact = log_gamma(2.0 * m + 1.0) - m * std::log(2.0) - log_gamma(m + 1.0);
    double pmm = std::exp(0.5 * (std::log((2.0 * m + 1.0) / 2.0) - log_gamma(2.0 * m + 1.0)) + log_dfact);
    if (m > 0) pmm *= std::pow(s2, 0.5 * m);
    out[0] = pmm;
    if (n == 1) return;
    out[1] = x * std::sqrt(2.0 * m + 3.0) * pmm;
    for (int i = 2; i < n; ++i) {
        const double l = m + i;
        const double a = std::sqrt((4.0 * l * l - 1.0) / (l * l - double(m) * m));
        const double b = std::sqrt(((l - 1) * (l - 1) - double(m) * m) / (4.0 * (l - 1) * (l - 1) - 1.0));
        out[i] = a * (x * out[i - 1] - b * out[i - 2]);
    }
}

Solution solve_hint(double R, const StateId& s, double ZA, double ZB, int n_xi, int n_eta, double hint) {
    check_input(R, s, ZA, ZB);
    const double a = R * (ZA + ZB), b = R * (ZB - ZA);
    const int nx = n_xi > 0 ? n_xi : auto_xi(s);
    auto neta_for = [&](double p) { return n_eta > 0 ? n_eta : auto_eta(p, s); };
    if (s.k >= nx || s.q >= neta_for(0.0)) throw std::invalid_argument("h2plus: the basis is too small for the state");
    auto f = [&](double p) {
        return xi_problem(p, s.m, a, nx, -1).values[static_cast<std::size_t>(s.k)] +
               eta_problem(p, s.m, b, neta_for(p), -1).values[static_cast<std::size_t>(s.q)];
    };
    double hi = hint > 0 ? hint * 1.02 : 0.5 * a + 1.0, lo;
    double fhi = f(hi), flo;
    if (fhi < 0) {
        lo = hi;
        flo = fhi;
        while (fhi < 0) {
            lo = hi;
            flo = fhi;
            hi *= 2.0;
            if (hi > 1e6) throw std::runtime_error("h2plus: no bound state found (p too large)");
            fhi = f(hi);
        }
    } else {
        lo = hint > 0 ? hint * 0.98 : hi * 0.5;
        flo = f(lo);
        while (flo > 0) {
            hi = lo;
            fhi = flo;
            lo *= 0.5;
            if (lo < 1e-9) throw std::runtime_error("h2plus: no bound state found (p too small)");
            flo = f(lo);
        }
    }
    const double p = brent_root(f, lo, hi, flo, fhi, 1e-15 * hi);

    Solution out;
    out.id = s;
    out.R = R;
    out.ZA = ZA;
    out.ZB = ZB;
    out.p = p;
    out.energy = -2.0 * p * p / (R * R);
    out.total = out.energy + ZA * ZB / R;
    const XiResult xr = xi_problem(p, s.m, a, nx, s.k);
    const EtaResult er = eta_problem(p, s.m, b, neta_for(p), s.q);
    out.lambda = er.values[static_cast<std::size_t>(s.q)];
    out.residual = std::fabs(xr.values[static_cast<std::size_t>(s.k)] + out.lambda);
    out.xi2 = xr.xi2;
    out.eta2 = er.eta2;
    out.xi_coefficients.resize(static_cast<std::size_t>(nx));
    for (int j = 0; j < nx; ++j) out.xi_coefficients[static_cast<std::size_t>(j)] = xr.vectors(static_cast<std::size_t>(j), 0);
    out.eta_coefficients = er.vector;
    // signs: X > 0 near ξ = 1, Y > 0 near η = +1
    {
        const XiTables& T = xi_tables(s.m, nx);
        double sx = 0.0;
        for (int j = 0; j < nx; ++j)
            sx += out.xi_coefficients[static_cast<std::size_t>(j)] * T.scale[static_cast<std::size_t>(j)] *
                  std::exp(log_gamma(j + s.m + 1.0) - log_gamma(j + 1.0) - log_gamma(s.m + 1.0));
        if (sx < 0)
            for (double& c : out.xi_coefficients) c = -c;
        double sy = 0.0;
        for (std::size_t i = 0; i < out.eta_coefficients.size(); ++i) {
            const double l = s.m + static_cast<double>(i);
            // P̄_l^m ~ √((2l+1)/2 (l+m)!/(l-m)!)/(2^m m!) (1-η²)^{m/2} near η = 1
            sy += out.eta_coefficients[i] *
                  std::exp(0.5 * (std::log((2 * l + 1) / 2) + log_gamma(l + s.m + 1) - log_gamma(l - s.m + 1)));
        }
        if (sy < 0)
            for (double& c : out.eta_coefficients) c = -c;
    }
    // drop the negligible tail of the expansions (faster values)
    auto trim = [](std::vector<double>& c) {
        double mx = 0.0;
        for (double v : c) mx = std::max(mx, std::fabs(v));
        while (c.size() > 1 && std::fabs(c.back()) < 1e-16 * mx) c.pop_back();
    };
    trim(out.xi_coefficients);
    trim(out.eta_coefficients);
    const double h = R / 2.0;
    out.norm = 1.0 / std::sqrt(h * h * h * (out.xi2 - out.eta2));
    return out;
}

double phi_factor(int m, Phi phi, double angle) {
    if (m == 0 || phi == Phi::complex) return 1.0 / std::sqrt(2.0 * kPi);
    return (phi == Phi::sine ? std::sin(m * angle) : std::cos(m * angle)) / std::sqrt(kPi);
}

double phi_max(int m, Phi phi) { return m == 0 || phi == Phi::complex ? 1.0 / (2.0 * kPi) : 1.0 / kPi; }

// the box (ρ_b, z_b) around the region |ψ|² ≥ density (|Φ|² at its largest); false if empty
bool region(const Solution& s, Phi phi, double density, double& rho_b, double& z_b, double& max_density) {
    const double h = s.R / 2.0;
    const double f2 = s.norm * s.norm * phi_max(s.id.m, phi);
    // max_η Y²
    double ymax = 0.0;
    for (int i = 0; i <= 2000; ++i) {
        const double y = eta_function(s, -1.0 + 2.0 * i / 2000.0);
        ymax = std::max(ymax, y * y);
    }
    // the largest ξ with N² X² Ymax² Φmax² ≥ density (X decays as e^{-pξ})
    const double xi_far = 1.0 + (60.0 + 40.0 * (s.id.k + 1)) / std::max(s.p, 1e-3);
    double xi_b = 0.0;
    const int nscan = 6000;
    for (int i = 0; i <= nscan; ++i) {
        const double xi = 1.0 + (xi_far - 1.0) * std::pow(static_cast<double>(i) / nscan, 2.0);
        const double x = xi_function(s, xi);
        if (f2 * x * x * ymax >= density) xi_b = xi;
    }
    max_density = 0.0;
    if (xi_b == 0.0) {
        // only very close to ξ = 1 (or nowhere): check the nuclei region
        xi_b = 1.0 + 1e-3;
    }
    const double rho_max = h * std::sqrt(std::max(0.0, xi_b * xi_b - 1.0)) * 1.02 + 1e-3;
    const double z_max = h * xi_b * 1.02 + 1e-3;
    // refine on a (ρ, z) grid
    const int nr = 300, nz = 600;
    rho_b = 0.0;
    z_b = 0.0;
    bool any = false;
    for (int j = 0; j <= nz; ++j) {
        const double z = -z_max + 2.0 * z_max * j / nz;
        for (int i = 0; i <= nr; ++i) {
            const double rho = rho_max * i / nr;
            const double ra = std::sqrt(rho * rho + (z + h) * (z + h)), rb = std::sqrt(rho * rho + (z - h) * (z - h));
            const double xi = std::max(1.0, (ra + rb) / s.R), eta = std::max(-1.0, std::min(1.0, (ra - rb) / s.R));
            const double v = s.norm * xi_function(s, xi) * eta_function(s, eta);
            const double d = v * v * phi_max(s.id.m, phi);
            max_density = std::max(max_density, d);
            if (d >= density) {
                any = true;
                rho_b = std::max(rho_b, rho);
                z_b = std::max(z_b, std::fabs(z));
            }
        }
    }
    if (!any) return false;
    const double pad_r = rho_max / nr * 2.0, pad_z = 2.0 * z_max / nz * 2.0;
    rho_b = std::min(rho_b + pad_r, rho_max);
    z_b = std::min(z_b + pad_z, z_max);
    rho_b = std::max(rho_b, 0.05);
    z_b = std::max(z_b, 0.05);
    return true;
}

nlohmann::json state_json(const Solution& s) {
    const Labels L = labels(s.id, s.ZA, s.ZB);
    nlohmann::json j;
    j["m"] = s.id.m;
    j["q"] = s.id.q;
    j["k"] = s.id.k;
    j["label"] = L.plain;
    j["latex"] = L.latex;
    j["term"] = L.term_plain;
    j["termLatex"] = L.term_latex;
    j["symmetry"] = L.symmetry;
    j["gerade"] = L.gerade;
    j["unitedN"] = L.united_n;
    j["unitedL"] = L.united_l;
    j["separatedN"] = L.separated_n;
    j["dissociation"] = L.dissociation;
    j["energy"] = s.energy;
    j["total"] = s.total;
    j["p"] = s.p;
    j["lambda"] = s.lambda;
    j["xi2"] = s.xi2;
    j["eta2"] = s.eta2;
    j["norm"] = s.norm;
    j["residual"] = s.residual;
    j["xiTerms"] = s.xi_coefficients.size();
    j["etaTerms"] = s.eta_coefficients.size();
    return j;
}

StateId state_from(const nlohmann::json& j) {
    StateId s;
    s.m = j.value("m", 0);
    s.q = j.value("q", 0);
    s.k = j.value("k", 0);
    return s;
}

Phi phi_from(const nlohmann::json& j) {
    const std::string p = j.value("phi", std::string("cos"));
    if (p == "sin") return Phi::sine;
    if (p == "complex") return Phi::complex;
    return Phi::cosine;
}

}  // namespace

// ---------------------------------------------------------------------------------------------

void check_input(double R, const StateId& s, double ZA, double ZB) {
    if (!(R > 0) || R > 1000) throw std::invalid_argument("h2plus: R must be between 0 and 1000 bohr");
    if (!(ZA > 0) || !(ZB > 0) || ZA > 20 || ZB > 20) throw std::invalid_argument("h2plus: the nuclear charges must be 0 < Z ≤ 20");
    if (s.m < 0 || s.m > kMaxM) throw std::invalid_argument("h2plus: |m| must be 0 ... " + std::to_string(kMaxM));
    if (s.q < 0 || s.q > kMaxNodes || s.k < 0 || s.k > kMaxNodes)
        throw std::invalid_argument("h2plus: the numbers of nodes must be 0 ... " + std::to_string(kMaxNodes));
}

Solution solve(double R, const StateId& s, double ZA, double ZB, int n_xi, int n_eta) {
    return solve_hint(R, s, ZA, ZB, n_xi, n_eta, 0.0);
}

double xi_function(const Solution& s, double xi) {
    if (xi < 1.0) xi = 1.0;
    const int m = s.id.m;
    const double t = 2.0 * s.p * (xi - 1.0);
    if (t > 1400.0) return 0.0;
    double a0 = 1.0, a1 = 1.0 + m - t, sum = 0.0;
    double scale = std::exp(-0.5 * log_gamma(m + 1.0));
    const std::size_t n = s.xi_coefficients.size();
    for (std::size_t j = 0; j < n; ++j) {
        double Lj;
        if (j == 0) {
            Lj = a0;
        } else if (j == 1) {
            Lj = a1;
            scale *= std::sqrt(1.0 / (1.0 + m));
        } else {
            const double jj = static_cast<double>(j);
            const double an = ((2.0 * (jj - 1) + 1.0 + m - t) * a1 - (jj - 1 + m) * a0) / jj;
            a0 = a1;
            a1 = an;
            Lj = a1;
            scale *= std::sqrt(jj / (jj + m));
        }
        sum += s.xi_coefficients[j] * scale * Lj;
    }
    const double w = (m == 0 ? 1.0 : std::pow((xi - 1.0) * (xi + 1.0), 0.5 * m)) * std::exp(-0.5 * t);
    return w * sum;
}

double eta_function(const Solution& s, double eta) {
    eta = std::max(-1.0, std::min(1.0, eta));
    const std::size_t n = s.eta_coefficients.size();
    double buf[256];
    std::vector<double> big;
    double* P = buf;
    if (n > 256) {
        big.resize(n);
        P = big.data();
    }
    legendre_normalised(s.id.m, static_cast<int>(n), eta, P);
    double y = 0.0;
    for (std::size_t i = 0; i < n; ++i) y += s.eta_coefficients[i] * P[i];
    return y;
}

double value(const Solution& s, Phi phi, double x, double y, double z) {
    const double h = s.R / 2.0;
    const double rho2 = x * x + y * y;
    const double ra = std::sqrt(rho2 + (z + h) * (z + h)), rb = std::sqrt(rho2 + (z - h) * (z - h));
    const double xi = std::max(1.0, (ra + rb) / s.R);
    const double eta = std::max(-1.0, std::min(1.0, (ra - rb) / s.R));
    const double angle = std::atan2(y, x);
    return s.norm * xi_function(s, xi) * eta_function(s, eta) * phi_factor(s.id.m, phi, angle);
}

Labels labels(const StateId& s, double ZA, double ZB) {
    static const char* letters = "spdfghik";
    static const char* greek_plain[] = {"σ", "π", "δ", "φ", "γ"};
    static const char* greek_latex[] = {"\\upsigma", "\\uppi", "\\updelta", "\\upphi", "\\upgamma"};
    static const char* capital_plain[] = {"Σ", "Π", "Δ", "Φ", "Γ"};
    static const char* capital_latex[] = {"\\Sigma", "\\Pi", "\\Delta", "\\Phi", "\\Gamma"};
    Labels L;
    L.united_l = s.q + s.m;
    L.united_n = s.k + s.q + s.m + 1;
    const bool homonuclear = ZA == ZB;
    L.gerade = L.united_l % 2 == 0;
    const std::string lch = L.united_l < 8 ? std::string(1, letters[L.united_l]) : "[" + std::to_string(L.united_l) + "]";
    const int mm = std::min(s.m, 4);
    // 29.0: orbital letters, sigma, pi, … and g/u upright (names of LaTeX's upgreek package)
    L.latex = std::to_string(L.united_n) + "\\mathrm{" + lch + "}" + greek_latex[mm];
    L.plain = std::to_string(L.united_n) + lch + greek_plain[mm];
    L.term_latex = std::string("{}^2") + capital_latex[mm];
    L.term_plain = std::string("²") + capital_plain[mm];
    if (homonuclear) {
        L.latex += L.gerade ? "_\\mathrm{g}" : "_\\mathrm{u}";
        L.plain += L.gerade ? "g" : "u";
        L.term_latex += L.gerade ? "_\\mathrm{g}" : "_\\mathrm{u}";
        L.term_plain += L.gerade ? "g" : "u";
    }
    if (s.m == 0) {
        L.term_latex += "^+";
        L.term_plain += "+";
    }
    L.symmetry = homonuclear ? "D∞h" : "C∞v";
    if (homonuclear) {
        L.separated_n = s.k + s.q / 2 + s.m + 1;
        L.dissociation = -ZA * ZA / (2.0 * L.separated_n * L.separated_n);
    } else {
        // heteronuclear: the limit is the lower of the two atoms' levels only for some states; report
        // the hydrogen-like level of the larger charge for n = k + q + m + 1 - … (not used by the app)
        L.separated_n = 0;
        L.dissociation = 0.0;
    }
    return L;
}

std::vector<Solution> lowest_states(double R, int max_n, double ZA, double ZB, int threads) {
    std::vector<StateId> ids;
    for (int n = 1; n <= max_n; ++n)
        for (int m = 0; m <= std::min(kMaxM, n - 1); ++m)
            for (int q = 0; q + m <= n - 1; ++q) ids.push_back({m, q, n - 1 - m - q});
    std::vector<Solution> out(ids.size());
    const int nth = std::max(1, std::min(resolve_threads(threads), static_cast<int>(ids.size())));
    std::atomic<int> next{0};
    run_parallel(nth, [&](int) {
        for (int i; (i = next++) < static_cast<int>(ids.size());)
            out[static_cast<std::size_t>(i)] = solve(R, ids[static_cast<std::size_t>(i)], ZA, ZB);
    });
    std::stable_sort(out.begin(), out.end(), [](const Solution& a, const Solution& b) { return a.energy < b.energy; });
    return out;
}

Lcao lcao(double R, double zeta) {
    Lcao L;
    const double w = zeta * R;
    L.S = std::exp(-w) * (1.0 + w + w * w / 3.0);
    const double J = 1.0 / R - std::exp(-2.0 * w) * (zeta + 1.0 / R);  // ⟨1s_A|1/r_B|1s_A⟩
    const double K = zeta * std::exp(-w) * (1.0 + w);                 // ⟨1s_A|1/r_A|1s_B⟩
    L.alpha = 0.5 * zeta * zeta - zeta - J + 1.0 / R;
    L.beta = -0.5 * zeta * zeta * L.S + (zeta - 2.0) * K + L.S / R;
    L.bonding = (L.alpha + L.beta) / (1.0 + L.S);
    L.antibonding = (L.alpha - L.beta) / (1.0 - L.S);
    return L;
}

namespace {
// the exponent ζ that minimises the bonding LCAO energy at R (golden section on [0.4, 3])
double best_zeta(double R) {
    double a = 0.4, b = 3.0;
    const double g = 0.5 * (std::sqrt(5.0) - 1.0);
    double c = b - g * (b - a), d = a + g * (b - a);
    double fc = lcao(R, c).bonding, fd = lcao(R, d).bonding;
    for (int i = 0; i < 80; ++i) {
        if (fc < fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - g * (b - a);
            fc = lcao(R, c).bonding;
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + g * (b - a);
            fd = lcao(R, d).bonding;
        }
    }
    return 0.5 * (a + b);
}

// Brent's minimisation of f on [a, b] (golden section and parabolic steps)
template <class F>
double brent_minimum(F f, double a, double b, double& fmin, double tol) {
    const double g = 0.3819660112501051;
    double x = a + g * (b - a), w = x, v = x, fx = f(x), fw = fx, fv = fx, d = 0.0, e = 0.0;
    for (int iter = 0; iter < 200; ++iter) {
        const double xm = 0.5 * (a + b), tol1 = tol * std::fabs(x) + 1e-12, tol2 = 2.0 * tol1;
        if (std::fabs(x - xm) <= tol2 - 0.5 * (b - a)) break;
        if (std::fabs(e) > tol1) {
            double r = (x - w) * (fx - fv), q = (x - v) * (fx - fw), p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0) p = -p;
            q = std::fabs(q);
            const double etemp = e;
            e = d;
            if (std::fabs(p) >= std::fabs(0.5 * q * etemp) || p <= q * (a - x) || p >= q * (b - x)) {
                e = x >= xm ? a - x : b - x;
                d = g * e;
            } else {
                d = p / q;
                const double u = x + d;
                if (u - a < tol2 || b - u < tol2) d = xm - x >= 0 ? tol1 : -tol1;
            }
        } else {
            e = x >= xm ? a - x : b - x;
            d = g * e;
        }
        const double u = std::fabs(d) >= tol1 ? x + d : x + (d >= 0 ? tol1 : -tol1);
        const double fu = f(u);
        if (fu <= fx) {
            if (u >= x) a = x; else b = x;
            v = w; fv = fw;
            w = x; fw = fx;
            x = u; fx = fu;
        } else {
            if (u < x) a = u; else b = u;
            if (fu <= fw || w == x) {
                v = w; fv = fw;
                w = u; fw = fu;
            } else if (fu <= fv || v == x || v == w) {
                v = u; fv = fu;
            }
        }
    }
    fmin = fx;
    return x;
}
}  // namespace

std::vector<std::vector<double>> curves(const std::vector<StateId>& states, const std::vector<double>& R, double ZA,
                                        double ZB, int threads) {
    std::vector<std::vector<double>> out(states.size(), std::vector<double>(R.size(), 0.0));
    const int tasks = static_cast<int>(states.size());
    const int nth = std::max(1, std::min(resolve_threads(threads), std::max(1, tasks * static_cast<int>(R.size()))));
    // one task per state and block of R: the previous p is the hint of the next R (continuation)
    const int blocks = std::max(1, std::min(static_cast<int>(R.size()), (nth + tasks - 1) / std::max(1, tasks) * 2));
    const int per = (static_cast<int>(R.size()) + blocks - 1) / blocks;
    std::atomic<int> next{0};
    run_parallel(nth, [&](int) {
        for (int t; (t = next++) < tasks * blocks;) {
            const int si = t / blocks, bi = t % blocks;
            double hint = 0.0;
            for (int ri = bi * per; ri < std::min(static_cast<int>(R.size()), (bi + 1) * per); ++ri) {
                const Solution s = solve_hint(R[static_cast<std::size_t>(ri)], states[static_cast<std::size_t>(si)], ZA, ZB, 0, 0, hint);
                out[static_cast<std::size_t>(si)][static_cast<std::size_t>(ri)] = s.total;
                hint = s.p * (ri + 1 < static_cast<int>(R.size()) ? R[static_cast<std::size_t>(ri + 1)] / R[static_cast<std::size_t>(ri)] : 1.0);
            }
        }
    });
    return out;
}

bool minimum(const StateId& s, double r_lo, double r_hi, double& R_e, double& E_e, double ZA, double ZB) {
    const int n = 48;
    std::vector<double> R(n), E(n);
    for (int i = 0; i < n; ++i) {
        R[static_cast<std::size_t>(i)] = r_lo * std::pow(r_hi / r_lo, static_cast<double>(i) / (n - 1));
        E[static_cast<std::size_t>(i)] = solve(R[static_cast<std::size_t>(i)], s, ZA, ZB).total;
    }
    int best = 0;
    for (int i = 1; i < n; ++i)
        if (E[static_cast<std::size_t>(i)] < E[static_cast<std::size_t>(best)]) best = i;
    if (best == 0 || best == n - 1) return false;
    double fmin = 0.0;
    R_e = brent_minimum([&](double r) { return solve(r, s, ZA, ZB).total; }, R[static_cast<std::size_t>(best - 1)],
                        R[static_cast<std::size_t>(best + 1)], fmin, 1e-10);
    E_e = fmin;
    return true;
}

Surfaces surfaces(const Solution& s, Phi phi, double density, int max_points, int threads) {
    if (!(density > 0)) throw std::invalid_argument("h2plus: the density of the surface must be positive");
    max_points = std::max(1000, std::min(max_points, 27000000));
    Surfaces out;
    double rho_b = 0, z_b = 0, maxd = 0;
    if (!region(s, phi, density, rho_b, z_b, maxd)) {
        out.max_density = maxd;
        return out;
    }
    // equal steps: (2ρ_b/h)² (2z_b/h) = max_points
    const double h = std::cbrt(8.0 * rho_b * rho_b * z_b / max_points);
    const int nx = std::max(10, static_cast<int>(std::ceil(2.0 * rho_b / h)) + 1);
    const int nz = std::max(10, static_cast<int>(std::ceil(2.0 * z_b / h)) + 1);
    const double hx = 2.0 * rho_b / (nx - 1), hz = 2.0 * z_b / (nz - 1);
    const double step = std::max(hx, hz);
    GridSpec g;
    g.origin = {-(nx - 1) * step / 2, -(nx - 1) * step / 2, -(nz - 1) * step / 2};
    g.axes = {{{step, 0.0, 0.0}, {0.0, step, 0.0}, {0.0, 0.0, step}}};
    g.n = {nx, nx, nz};
    std::vector<double> f(g.size(), 0.0);
    const int rows = nx * nz;
    const int nth = std::max(1, std::min(resolve_threads(threads), rows));
    std::atomic<int> next{0};
    std::vector<double> partial(static_cast<std::size_t>(nth), 0.0);
    run_parallel(nth, [&](int t) {
        double mx = 0.0;
        for (int row; (row = next++) < rows;) {
            const int k = row / nx, j = row % nx;
            for (int i = 0; i < nx; ++i) {
                const std::array<double, 3> p = g.point(i, j, k);
                const double v = value(s, phi, p[0], p[1], p[2]);
                f[g.index(i, j, k)] = v;
                mx = std::max(mx, v * v);
            }
        }
        partial[static_cast<std::size_t>(t)] = mx;
    });
    for (double v : partial) out.max_density = std::max(out.max_density, v);
    const double level = std::sqrt(density);
    out.positive = isosurface(f, g, level);
    for (double& v : f) v = -v;
    out.negative = isosurface(f, g, level);
    out.grid = g;
    out.half_width = std::max((nx - 1) * step, (nz - 1) * step) / 2;
    return out;
}

std::vector<double> plane(const Solution& s, Phi phi, double u_max, double z_max, int nu, int nz, int threads) {
    if (nu < 2 || nz < 2 || static_cast<long long>(nu) * nz > 16000000LL)
        throw std::invalid_argument("h2plus: the plane must have 2 … 4000 points per side");
    const double a0 = (phi == Phi::sine && s.id.m > 0) ? kPi / (2.0 * s.id.m) : 0.0;
    std::vector<double> out(static_cast<std::size_t>(nu) * static_cast<std::size_t>(nz), 0.0);
    const int nth = std::max(1, std::min(resolve_threads(threads), nz));
    std::atomic<int> next{0};
    run_parallel(nth, [&](int) {
        for (int j; (j = next++) < nz;) {
            const double z = -z_max + 2.0 * z_max * j / (nz - 1);
            for (int i = 0; i < nu; ++i) {
                const double u = -u_max + 2.0 * u_max * i / (nu - 1);
                out[static_cast<std::size_t>(j) * static_cast<std::size_t>(nu) + static_cast<std::size_t>(i)] =
                    value(s, phi, u * std::cos(a0), u * std::sin(a0), z);
            }
        }
    });
    return out;
}

std::string run_json(const std::string& input) {
    using nlohmann::json;
    json out;
    try {
        const json in = json::parse(input);
        const std::string task = in.value("task", std::string("states"));
        const double ZA = in.value("ZA", 1.0), ZB = in.value("ZB", 1.0);
        out["error"] = nullptr;
        out["task"] = task;
        if (task == "states") {
            const double R = in.value("R", 2.0);
            const int max_n = std::max(1, std::min(6, in.value("maxN", 4)));
            const std::vector<Solution> states = lowest_states(R, max_n, ZA, ZB);
            out["R"] = R;
            out["nuclearRepulsion"] = ZA * ZB / R;
            json list = json::array();
            for (const Solution& s : states) list.push_back(state_json(s));
            out["states"] = list;
            if (ZA == 1.0 && ZB == 1.0) {
                const Lcao L = lcao(R, 1.0);
                const double z = best_zeta(R);
                const Lcao Lz = lcao(R, z);
                out["lcao"] = {{"S", L.S}, {"alpha", L.alpha}, {"beta", L.beta}, {"bonding", L.bonding},
                               {"antibonding", L.antibonding}, {"zeta", z}, {"bondingOptimised", Lz.bonding}};
            }
        } else if (task == "curves") {
            const double r0 = in.value("Rmin", 0.3), r1 = in.value("Rmax", 12.0);
            const int n = std::max(3, std::min(2000, in.value("points", 120)));
            if (!(r0 > 0) || !(r1 > r0)) throw std::invalid_argument("h2plus: 0 < Rmin < Rmax");
            std::vector<double> R(static_cast<std::size_t>(n));
            for (int i = 0; i < n; ++i) R[static_cast<std::size_t>(i)] = r0 + (r1 - r0) * i / (n - 1);
            std::vector<StateId> ids;
            for (const json& s : in.at("states")) ids.push_back(state_from(s));
            const auto E = curves(ids, R, ZA, ZB);
            out["R"] = R;
            json list = json::array();
            for (std::size_t i = 0; i < ids.size(); ++i) {
                json c = {{"m", ids[i].m}, {"q", ids[i].q}, {"k", ids[i].k}, {"total", E[i]}};
                const Labels L = labels(ids[i], ZA, ZB);
                c["label"] = L.plain;
                c["latex"] = L.latex;
                c["dissociation"] = L.dissociation;
                double Re = 0, Ee = 0;
                if (in.value("minima", true) && minimum(ids[i], std::max(0.2, r0), std::max(r1, 30.0), Re, Ee, ZA, ZB)) {
                    c["Re"] = Re;
                    c["Ee"] = Ee;
                    c["De"] = L.dissociation - Ee;
                } else {
                    c["Re"] = nullptr;
                }
                list.push_back(c);
            }
            out["curves"] = list;
            if (ZA == 1.0 && ZB == 1.0) {
                std::vector<double> bond, anti, opt;
                for (double r : R) {
                    const Lcao L = lcao(r, 1.0);
                    bond.push_back(L.bonding);
                    anti.push_back(L.antibonding);
                    opt.push_back(lcao(r, best_zeta(r)).bonding);
                }
                out["lcao"] = {{"bonding", bond}, {"antibonding", anti}, {"optimised", opt}};
                // the minima of the LCAO curves
                double fmin = 0;
                const double re1 = brent_minimum([](double r) { return lcao(r, 1.0).bonding; }, 1.0, 6.0, fmin, 1e-10);
                double fmin2 = 0;
                const double re2 = brent_minimum([](double r) { return lcao(r, best_zeta(r)).bonding; }, 1.0, 6.0, fmin2, 1e-9);
                out["lcaoMinimum"] = {{"Re", re1}, {"Ee", fmin}, {"De", -0.5 - fmin},
                                      {"ReOptimised", re2}, {"EeOptimised", fmin2}, {"DeOptimised", -0.5 - fmin2},
                                      {"zetaOptimised", best_zeta(re2)}};
            }
        } else if (task == "functions") {
            const double R = in.value("R", 2.0);
            const Solution s = solve(R, state_from(in), ZA, ZB);
            const Phi phi = phi_from(in);
            out["state"] = state_json(s);
            // X(ξ) up to where it has decayed to 1e-4 of its largest value
            const int n = std::max(50, std::min(4000, in.value("points", 400)));
            double xmax = 0.0;
            const double far = 1.0 + (40.0 + 25.0 * (s.id.k + 1)) / std::max(s.p, 1e-3);
            for (int i = 0; i <= 4000; ++i) xmax = std::max(xmax, std::fabs(xi_function(s, 1.0 + (far - 1.0) * i / 4000.0)));
            double xi_end = 1.0;
            for (int i = 0; i <= 4000; ++i) {
                const double xi = 1.0 + (far - 1.0) * i / 4000.0;
                if (std::fabs(xi_function(s, xi)) >= 1e-3 * xmax) xi_end = xi;
            }
            xi_end = 1.0 + 1.15 * (xi_end - 1.0) + 1e-3;
            std::vector<double> xs, X, es, Y;
            for (int i = 0; i < n; ++i) {
                const double xi = 1.0 + (xi_end - 1.0) * i / (n - 1);
                xs.push_back(xi);
                X.push_back(xi_function(s, xi));
                const double eta = -1.0 + 2.0 * i / (n - 1);
                es.push_back(eta);
                Y.push_back(eta_function(s, eta));
            }
            // nodes
            auto nodes = [](const std::vector<double>& x, const std::vector<double>& y) {
                std::vector<double> z;
                for (std::size_t i = 1; i + 1 < y.size(); ++i)
                    if (y[i - 1] != 0 && ((y[i - 1] < 0) != (y[i] < 0)) && std::fabs(y[i] - y[i - 1]) > 0)
                        z.push_back(x[i - 1] + (x[i] - x[i - 1]) * y[i - 1] / (y[i - 1] - y[i]));
                return z;
            };
            out["xi"] = xs;
            out["X"] = X;
            out["eta"] = es;
            out["Y"] = Y;
            out["xiNodes"] = nodes(xs, X);
            out["etaNodes"] = nodes(es, Y);
            // ψ along a line parallel to the axis (the axis itself for σ; 1 bohr away for m ≠ 0) and its
            // square
            const double offset = s.id.m == 0 ? 0.0 : in.value("offset", 1.0);
            const double a0 = (phi == Phi::sine && s.id.m > 0) ? kPi / (2.0 * s.id.m) : 0.0;
            const double zmax = R / 2.0 * xi_end;
            std::vector<double> zs, psi;
            for (int i = 0; i < n; ++i) {
                const double z = -zmax + 2.0 * zmax * i / (n - 1);
                zs.push_back(z);
                psi.push_back(value(s, phi, offset * std::cos(a0), offset * std::sin(a0), z));
            }
            out["z"] = zs;
            out["psiLine"] = psi;
            out["offset"] = offset;
            out["extent"] = zmax;
        } else if (task == "plane") {
            const double R = in.value("R", 2.0);
            const Solution s = solve(R, state_from(in), ZA, ZB);
            const Phi phi = phi_from(in);
            const int nu = std::max(2, std::min(1000, in.value("nu", 241)));
            const int nz = std::max(2, std::min(1000, in.value("nz", 241)));
            double umax = in.value("uMax", 0.0), zmax = in.value("zMax", 0.0);
            if (!(umax > 0) || !(zmax > 0)) {
                // automatic: where |ψ|² reaches 1e-3 of its largest value
                double rb = 0, zb = 0, mx = 0;
                region(s, phi, 1e-12, rb, zb, mx);
                double rb2 = 0, zb2 = 0, mx2 = 0;
                if (!region(s, phi, std::max(1e-12, 1e-3 * mx), rb2, zb2, mx2)) {
                    rb2 = R;
                    zb2 = R;
                }
                const double half = std::max(rb2, zb2) * 1.1;
                umax = half;
                zmax = half;
            }
            const std::vector<double> v = plane(s, phi, umax, zmax, nu, nz);
            double mx = 0.0;
            for (double x : v) mx = std::max(mx, std::fabs(x));
            out["state"] = state_json(s);
            out["uMax"] = umax;
            out["zMax"] = zmax;
            out["nu"] = nu;
            out["nz"] = nz;
            out["maxAbs"] = mx;
            out["values"] = v;
        } else {
            throw std::invalid_argument("h2plus: unknown task \"" + task + "\"");
        }
        out["hartreeToEV"] = kHartreeToEV;
    } catch (const std::exception& e) {
        out = json{{"error", e.what()}};
    } catch (...) {
        out = json{{"error", "h2plus: internal error"}};
    }
    return out.dump(-1, ' ', false, json::error_handler_t::replace);
}

}  // namespace h2plus
}  // namespace psilab
