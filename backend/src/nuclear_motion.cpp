// ΨLab 20.0/21.0: nuclear motion (see nuclear_motion.h). The Hamiltonian, its DVR and the solvers
// follow the program cpp_DOPI_expval_array.cpp (reference/nuclear_motion); the line references
// "(original: ...)" name its functions.
#include "psilab/nuclear_motion.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <thread>

#include "psilab/constants.h"
#include "psilab/helpers.h"
#include "psilab/job.h"
#include "psilab/jobs.h"
#include "psilab/output.h"
#include "psilab/linalg.h"
#include "psilab/parallel.h"

namespace psilab {
namespace {

// Conversion factors, CODATA 2018 (constants.h). 28.0 (R-33): m_u/m_e is CODATA 2018 too; 20.0-27.0
// used the original program's amtoau = 1822.8883 (1.0e-7 relative below it), which raised the
// kinetic energy and every level by about 1e-7 relative (H2(16)O: the zero-point level by
// 2.3e-4 cm-1). The original's other factors: 219474.630 cm-1 per E_h, 0.529177249 angstrom.
constexpr double kAmuToMe = codata2018::kAtomicMassUnitInElectronMasses;
constexpr double kHartreeToCm = codata2018::kHartreeInWavenumbers;
constexpr double kBohrToAngstrom = codata2018::kBohrRadiusInAngstrom;
constexpr double kPi = 3.14159265358979323846;

// The nuclear masses are nuclear_mass in constants.h (28.0, R-30: before, a table in this file).
struct IsotopologueData {
    const char* name;
    double hydrogen;  // u
    double oxygen;    // u
    double vmin;      // E_h: the minimum of the CVRQD surface (symmetric, C2v)
    double rmin;      // bohr
    double amin;      // degrees
};

// The minima were found by minimising cvrqd_potential (r1 = r2 and the angle; checked by the
// test suite). The original program subtracted 0.00358028360318797 (H2(16)O),
// 0.00343991010054165 (H2(17)O) and 0.00337543999746866 (D2(16)O): at most 3.2e-8 E_h
// (0.007 cm-1) from these minima.
IsotopologueData isotopologue_data(CvrqdIsotopologue iso) {
    switch (iso) {
    case CvrqdIsotopologue::H2_16O:
        return {"H2(16)O", nuclear_mass::kH, nuclear_mass::k16O, 0.00358030713628730351, 1.81008106, 104.499962};
    case CvrqdIsotopologue::H2_17O:
        return {"H2(17)O", nuclear_mass::kH, nuclear_mass::k17O, 0.00343994205004556847, 1.81008133, 104.500211};
    case CvrqdIsotopologue::D2_16O:
        return {"D2(16)O", nuclear_mass::kD, nuclear_mass::k16O, 0.00337544075604669785, 1.81004459, 104.490277};
    case CvrqdIsotopologue::H2_18O:
        return {"H2(18)O", nuclear_mass::kH, nuclear_mass::k18O, 0.00331573097906425179, 1.81008158, 104.500431};
    }
    throw std::invalid_argument("unknown isotopologue");
}

// ---------------------------------------------------------------------------------------------
// Dense vector helpers. 23.0: on all threads of the calculation (tl_threads, set by
// run_nuclear_motion) for vectors of at least kParallelMin numbers. A vector is cut into chunks of
// kChunk numbers; a reduction (dot) sums one partial sum per chunk in chunk order, so the result
// has the same bits for every number of threads (and, up to kChunk numbers, those of 22.0).

thread_local int tl_threads = 1;

// The threads of the vector operations while a calculation runs on this thread.
struct VectorThreads {
    int saved;
    explicit VectorThreads(int t) : saved(tl_threads) { tl_threads = std::max(1, t); }
    ~VectorThreads() { tl_threads = saved; }
    VectorThreads(const VectorThreads&) = delete;
    VectorThreads& operator=(const VectorThreads&) = delete;
};

constexpr std::size_t kChunk = 8192;
constexpr std::size_t kParallelMin = 65536;

int vector_threads(std::size_t n) { return n >= kParallelMin ? tl_threads : 1; }

// f(begin, end, chunk) for the chunks of [0, n), in parallel for long vectors.
template <class F>
void for_chunks(std::size_t n, F f) {
    const std::size_t chunks = (n + kChunk - 1) / kChunk;
    parallel_chunks(vector_threads(n), chunks, [&](std::size_t c) { f(c * kChunk, std::min(n, (c + 1) * kChunk), c); });
}

double dot(const std::vector<double>& a, const std::vector<double>& b) {
    const std::size_t n = a.size();
    if (n <= kChunk) {
        double s = 0.0;
        for (std::size_t i = 0; i < n; ++i) s += a[i] * b[i];
        return s;
    }
    std::vector<double> part((n + kChunk - 1) / kChunk);
    for_chunks(n, [&](std::size_t lo, std::size_t hi, std::size_t c) {
        double s = 0.0;
        for (std::size_t i = lo; i < hi; ++i) s += a[i] * b[i];
        part[c] = s;
    });
    double s = 0.0;
    for (double v : part) s += v;
    return s;
}

double norm(const std::vector<double>& a) { return std::sqrt(dot(a, a)); }

void axpy(double alpha, const std::vector<double>& x, std::vector<double>& y) {
    for_chunks(x.size(), [&](std::size_t lo, std::size_t hi, std::size_t) {
        for (std::size_t i = lo; i < hi; ++i) y[i] += alpha * x[i];
    });
}

void scale(std::vector<double>& x, double s) {
    for_chunks(x.size(), [&](std::size_t lo, std::size_t hi, std::size_t) {
        for (std::size_t i = lo; i < hi; ++i) x[i] *= s;
    });
}

// y = x + beta y (the search directions of conjugate gradients and BiCG)
void xpby(const std::vector<double>& x, double beta, std::vector<double>& y) {
    for_chunks(x.size(), [&](std::size_t lo, std::size_t hi, std::size_t) {
        for (std::size_t i = lo; i < hi; ++i) y[i] = x[i] + beta * y[i];
    });
}

// out[k] = sum_q c(q, k) v[q], q = 0 … m − 1 in this order for every element (the bits of the
// serial loop of axpy calls); in parallel over blocks of rows, each block of the m vectors read
// once for all k (the Ritz vectors of the Lanczos iteration: m × k axpy).
template <class Coef>
std::vector<std::vector<double>> combine(const std::vector<std::vector<double>>& v, int m, int k, Coef c) {
    const std::size_t n = v.empty() ? 0 : v.front().size();
    std::vector<std::vector<double>> out(static_cast<std::size_t>(k), std::vector<double>(n, 0.0));
    constexpr std::size_t block = 1024;
    const std::size_t blocks = (n + block - 1) / block;
    parallel_chunks(vector_threads(n), blocks, [&](std::size_t bl) {
        const std::size_t lo = bl * block, hi = std::min(n, lo + block);
        for (int q = 0; q < m; ++q) {
            const double* vq = v[static_cast<std::size_t>(q)].data();
            for (int kk = 0; kk < k; ++kk) {
                const double s = c(q, kk);
                double* y = out[static_cast<std::size_t>(kk)].data();
                for (std::size_t i = lo; i < hi; ++i) y[i] += s * vq[i];
            }
        }
    });
    return out;
}

// Gram-Schmidt of w against the orthonormal columns `basis`, twice (orthogonal to machine
// precision). 23.0: classical Gram-Schmidt twice ("twice is enough": Giraud, Langou and Rozložník,
// Comput. Math. Appl. 50, 1069 (2005)) instead of modified Gram-Schmidt twice, so that each pass
// is two parallel sweeps over the basis (all inner products, then all subtractions) instead of 2m
// vector operations one after the other; the inner products are summed per chunk in chunk order
// (the same bits for every number of threads).
void orthogonalize(std::vector<double>& w, const std::vector<std::vector<double>>& basis) {
    const std::size_t m = basis.size(), n = w.size();
    if (m == 0) return;
    const std::size_t chunks = (n + kChunk - 1) / kChunk;
    std::vector<double> part(chunks * m), h(m);
    for (int pass = 0; pass < 2; ++pass) {
        for_chunks(n, [&](std::size_t lo, std::size_t hi, std::size_t c) {
            for (std::size_t q = 0; q < m; ++q) {
                const double* v = basis[q].data();
                double s = 0.0;
                for (std::size_t i = lo; i < hi; ++i) s += w[i] * v[i];
                part[c * m + q] = s;
            }
        });
        for (std::size_t q = 0; q < m; ++q) {
            double s = 0.0;
            for (std::size_t c = 0; c < chunks; ++c) s += part[c * m + q];
            h[q] = s;
        }
        for_chunks(n, [&](std::size_t lo, std::size_t hi, std::size_t) {
            for (std::size_t q = 0; q < m; ++q) {
                const double* v = basis[q].data();
                const double s = h[q];
                for (std::size_t i = lo; i < hi; ++i) w[i] -= s * v[i];
            }
        });
    }
}

// ---------------------------------------------------------------------------------------------
// Sparse symmetric matrix (CSR, all entries of every row, columns ascending)

struct Csr {
    std::size_t n = 0;
    std::vector<std::size_t> row;       // n + 1
    std::vector<int> col;
    std::vector<double> val;
    std::vector<std::size_t> diag_pos;  // position of the diagonal entry of each row
    std::vector<double> diag;
    int threads = 1;

    // 23.0: the rows of the ILU sweeps by levels (see build_schedules); empty: serial sweeps
    struct Schedule {
        std::vector<int> rows;           // the rows, level after level (ascending within a level)
        std::vector<std::size_t> start;  // level L: rows[start[L] … start[L + 1])
        // thread k of `threads` takes rows[split[L·(threads + 1) + k] … split[L·(threads + 1) + k + 1])
        // of level L: parts with equal numbers of non-zero elements of the triangle
        std::vector<std::size_t> split;
    };
    Schedule lower, upper;

    void build_schedules();

    // y = H x on all threads; 23.0: the rows split into ranges of equal numbers of non-zero
    // elements (the rows of the K > 0 blocks are longer) instead of equal numbers of rows.
    void multiply(const std::vector<double>& x, std::vector<double>& y) const {
        y.resize(n);
        const int t = (n > 20000 && threads > 1) ? threads : 1;
        const std::size_t nnz = row[n];
        run_parallel(t, [&](int k) {
            auto first_row = [&](int part) {
                if (part <= 0) return std::size_t{0};
                if (part >= t) return n;
                const std::size_t target = nnz * static_cast<std::size_t>(part) / static_cast<std::size_t>(t);
                return static_cast<std::size_t>(std::lower_bound(row.begin(), row.begin() + static_cast<long>(n), target) - row.begin());
            };
            const std::size_t a = first_row(k), b = first_row(k + 1);
            for (std::size_t i = a; i < b; ++i) {
                double s = 0.0;
                for (std::size_t p = row[i]; p < row[i + 1]; ++p) s += val[p] * x[static_cast<std::size_t>(col[p])];
                y[i] = s;
            }
        });
    }
};

// 23.0: the level schedules of the two triangular sweeps of the ILU preconditioner. Row i of
// the forward sweep (D' + L) w = r needs w at the columns of L in row i; its level is one more
// than the largest level of those rows (0 without any). All rows of a level are independent and
// are computed in parallel, the levels one after the other; each row is computed exactly as in the
// serial sweep, so the result has the same bits. The backward sweep likewise with U, from the
// last row. For the DVR Hamiltonian the level of the row (K block b, i, j, l) is i + j + b·np + l
// (the kinetic energy couples i, j and l within a block, the Coriolis terms the blocks): about
// 2·ns1 + nb·np levels of thousands of rows each. Not used (serial sweeps) for small matrices or
// when the levels hold too few rows to share.
void Csr::build_schedules() {
    lower = Schedule{};
    upper = Schedule{};
    if (threads <= 1 || n < kParallelMin) return;
    std::vector<int> level(n, 0);
    // cost(i): the non-zero elements of row i in the triangle of the sweep (+ 1 for the division)
    auto make = [&](Schedule& s, int levels, auto cost) {
        if (static_cast<double>(n) / std::max(1, levels) < 64.0 * threads) return;  // too few rows per level
        s.start.assign(static_cast<std::size_t>(levels) + 1, 0);
        for (std::size_t i = 0; i < n; ++i) ++s.start[static_cast<std::size_t>(level[i]) + 1];
        for (int l = 0; l < levels; ++l) s.start[static_cast<std::size_t>(l) + 1] += s.start[static_cast<std::size_t>(l)];
        std::vector<std::size_t> next(s.start.begin(), s.start.end() - 1);
        s.rows.resize(n);
        for (std::size_t i = 0; i < n; ++i) s.rows[next[static_cast<std::size_t>(level[i])]++] = static_cast<int>(i);
        const std::size_t t = static_cast<std::size_t>(threads);
        s.split.resize(static_cast<std::size_t>(levels) * (t + 1));
        std::vector<std::size_t> prefix;
        for (std::size_t l = 0; l < static_cast<std::size_t>(levels); ++l) {
            const std::size_t a0 = s.start[l], a1 = s.start[l + 1];
            prefix.assign(a1 - a0 + 1, 0);
            for (std::size_t p = a0; p < a1; ++p) prefix[p - a0 + 1] = prefix[p - a0] + cost(static_cast<std::size_t>(s.rows[p]));
            std::size_t* sp = &s.split[l * (t + 1)];
            for (std::size_t k = 0; k <= t; ++k) {
                const std::size_t target = prefix.back() * k / t;
                sp[k] = a0 + static_cast<std::size_t>(std::lower_bound(prefix.begin(), prefix.end(), target) - prefix.begin());
                if (sp[k] > a1) sp[k] = a1;
            }
            sp[0] = a0;
            sp[t] = a1;
        }
    };
    int levels = 0;
    for (std::size_t i = 0; i < n; ++i) {
        int l = 0;
        for (std::size_t q = row[i]; q < diag_pos[i]; ++q) l = std::max(l, level[static_cast<std::size_t>(col[q])] + 1);
        level[i] = l;
        levels = std::max(levels, l + 1);
    }
    make(lower, levels, [&](std::size_t i) { return diag_pos[i] - row[i] + 1; });
    levels = 0;
    for (std::size_t i = n; i-- > 0;) {
        int l = 0;
        for (std::size_t q = diag_pos[i] + 1; q < row[i + 1]; ++q) l = std::max(l, level[static_cast<std::size_t>(col[q])] + 1);
        level[i] = l;
        levels = std::max(levels, l + 1);
    }
    make(upper, levels, [&](std::size_t i) { return row[i + 1] - diag_pos[i]; });
}

// ---------------------------------------------------------------------------------------------
// Preconditioners (original: CGM with precondtype 1, 2, 3; ILUprecond; 21.0 also
// ILUprecondfordavidson and ILUprecondforjacobidavidson, i.e. the same factors of H - theta)

enum class Precond { None, Jacobi, Ilu };

Precond parse_precond(const std::string& s) {
    if (s == "none") return Precond::None;
    if (s == "jacobi" || s == "diagonal") return Precond::Jacobi;
    if (s == "ilu" || s == "sgs") return Precond::Ilu;
    throw std::invalid_argument("preconditioner must be none, jacobi or ilu");
}

// M ~ H - shift. ILU: the factors of the original, M = (D' + L) D'^-1 (D' + U) with the strict
// triangles L, U of H and the diagonal D' = D - shift (symmetric Gauss-Seidel); Jacobi: M = D'.
// absolute: D' = |D - shift| (floored), which keeps M symmetric positive definite, as conjugate
// gradients, MINRES and the Chebyshev iteration require; for shift = 0 both are D (H is positive
// definite), the preconditioner of the original.
struct Preconditioner {
    const Csr* a = nullptr;
    Precond kind = Precond::None;
    std::vector<double> d;

    void setup(const Csr& m, Precond k, double shift, bool absolute);
    void apply(const std::vector<double>& r, std::vector<double>& z) const;
};

void Preconditioner::setup(const Csr& m, Precond k, double shift, bool absolute) {
    a = &m;
    kind = k;
    if (k == Precond::None) return;
    d.resize(m.n);
    for (std::size_t i = 0; i < m.n; ++i) {
        double v = m.diag[i] - shift;
        if (absolute) v = std::fabs(v);
        if (std::fabs(v) < 1e-8) v = v < 0 ? -1e-8 : 1e-8;
        d[i] = v;
    }
}

void Preconditioner::apply(const std::vector<double>& r, std::vector<double>& z) const {
    switch (kind) {
    case Precond::None:
        z = r;
        return;
    case Precond::Jacobi: {
        const std::size_t n = r.size();
        z.resize(n);
        for_chunks(n, [&](std::size_t lo, std::size_t hi, std::size_t) {
            for (std::size_t i = lo; i < hi; ++i) z[i] = r[i] / d[i];
        });
        return;
    }
    case Precond::Ilu: {
        const Csr& m = *a;
        const std::size_t n = m.n;
        z.resize(n);
        std::vector<double> w(n);
        auto forward = [&](std::size_t i) {
            double s = 0.0;
            for (std::size_t q = m.row[i]; q < m.diag_pos[i]; ++q) s += m.val[q] * w[static_cast<std::size_t>(m.col[q])];
            w[i] = (r[i] - s) / d[i];
        };
        auto backward = [&](std::size_t ii) {
            double s = 0.0;
            for (std::size_t q = m.diag_pos[ii] + 1; q < m.row[ii + 1]; ++q) s += m.val[q] * z[static_cast<std::size_t>(m.col[q])];
            z[ii] = w[ii] - s / d[ii];
        };
        // 23.0: the levels of a sweep in parallel (Csr::build_schedules), a barrier after each
        auto sweep = [&](const Csr::Schedule& sc, auto&& row_op) {
            const int t = m.threads;
            const std::size_t levels = sc.start.size() - 1;
            SpinBarrier barrier(t);
            run_parallel(t, [&](int k) {
                const std::size_t stride = static_cast<std::size_t>(t) + 1;
                for (std::size_t l = 0; l < levels; ++l) {
                    const std::size_t* sp = &sc.split[l * stride + static_cast<std::size_t>(k)];
                    for (std::size_t p = sp[0]; p < sp[1]; ++p) row_op(static_cast<std::size_t>(sc.rows[p]));
                    barrier.wait();
                }
            });
        };
        if (!m.lower.rows.empty()) {
            sweep(m.lower, forward);
        } else {
            for (std::size_t i = 0; i < n; ++i) forward(i);
        }
        if (!m.upper.rows.empty()) {
            sweep(m.upper, backward);
        } else {
            for (std::size_t ii = n; ii-- > 0;) backward(ii);
        }
        return;
    }
    }
}

// ---------------------------------------------------------------------------------------------
// Linear solvers for A x = b, A symmetric (H, H - theta, or that projected onto the complement of
// converged eigenvectors), x0 = 0 (original: CGM, minres, minresfordavidson,
// minresforjacobidavidson, CGMfordavidson, chebyshev, BiCGM). `op(v, y)`: y = A v; `prec(r, z)`:
// z = M^-1 r. A trace receives ||r|| (MINRES: its estimate of the preconditioned residual) after
// every iteration, from the start. floor > 0 (21.0): also converged when the residual reaches
// floor * ||x||, the rounding level of a solution of large norm (Rayleigh-quotient iteration: the
// system is singular to machine precision near convergence, and an absolute tolerance cannot be
// reached).

enum class Linear { Pcg, Minres, Chebyshev, Bicg };

Linear parse_linear(const std::string& s) {
    if (s == "pcg" || s == "cg") return Linear::Pcg;
    if (s == "minres") return Linear::Minres;
    if (s == "chebyshev") return Linear::Chebyshev;
    if (s == "bicg" || s == "bicgm") return Linear::Bicg;
    throw std::invalid_argument("the linear solver must be pcg, minres, chebyshev or bicg");
}

using VecOp = std::function<void(const std::vector<double>&, std::vector<double>&)>;

struct LinearStats {
    int iterations = 0;
    double residual = 0.0;
    bool converged = false;
    bool breakdown = false;  // conjugate gradients met p^T A p <= 0 (A not positive definite) or BiCG a zero
};

// Preconditioned conjugate gradients; stops when ||b - A x|| <= tol. strict: A must be positive
// definite (H); otherwise (a shifted A) a breakdown ends the solve with the current iterate.
LinearStats pcg(std::size_t n, const VecOp& op, const VecOp& prec, const std::vector<double>& b, std::vector<double>& x,
                double tol, int maxit, bool strict, std::vector<double>* trace, double floor = 0.0) {
    LinearStats st;
    x.assign(n, 0.0);
    std::vector<double> r = b, z, p, q(n);
    prec(r, z);
    p = z;
    double rho = dot(r, z);
    st.residual = norm(r);
    if (trace) trace->push_back(st.residual);
    if (st.residual <= tol) {
        st.converged = true;
        return st;
    }
    for (int it = 1; it <= maxit; ++it) {
        if ((it & 63) == 0) check_cancelled();
        op(p, q);
        const double pq = dot(p, q);
        if (!(pq > 0.0)) {
            if (strict) throw std::runtime_error("conjugate gradients: the Hamiltonian is not positive definite");
            st.breakdown = true;
            return st;
        }
        const double alpha = rho / pq;
        axpy(alpha, p, x);
        axpy(-alpha, q, r);
        st.iterations = it;
        st.residual = norm(r);
        if (trace) trace->push_back(st.residual);
        if (st.residual <= tol || (floor > 0.0 && st.residual <= floor * norm(x))) {
            st.converged = true;
            return st;
        }
        prec(r, z);
        const double rho_new = dot(r, z);
        if (!(std::fabs(rho) > 0.0)) {
            st.breakdown = true;
            return st;
        }
        const double beta = rho_new / rho;
        rho = rho_new;
        xpby(z, beta, p);
    }
    return st;
}

// MINRES (Paige and Saunders, SIAM J. Numer. Anal. 12, 617 (1975)) for a symmetric operator,
// indefinite allowed, with a symmetric positive definite preconditioner. Stops when the
// preconditioned residual estimate falls below tol.
LinearStats minres(std::size_t n, const VecOp& op, const VecOp& prec, const std::vector<double>& b, std::vector<double>& x,
                   double tol, int maxit, std::vector<double>* trace, double floor = 0.0) {
    LinearStats st;
    x.assign(n, 0.0);
    std::vector<double> r1 = b, y, r2, v, w(n, 0.0), w1(n, 0.0), w2(n, 0.0);
    prec(r1, y);
    double beta1 = dot(r1, y);
    if (beta1 < 0.0) throw std::runtime_error("MINRES: the preconditioner is not positive definite");
    beta1 = std::sqrt(beta1);
    st.residual = beta1;
    if (trace) trace->push_back(beta1);
    if (beta1 <= tol || beta1 == 0.0) {
        st.converged = true;
        return st;
    }
    r2 = r1;
    double oldb = 0.0, beta = beta1, dbar = 0.0, epsln = 0.0, phibar = beta1, cs = -1.0, sn = 0.0;
    for (int it = 1; it <= maxit; ++it) {
        if ((it & 63) == 0) check_cancelled();
        const double s = 1.0 / beta;
        v = y;
        scale(v, s);
        op(v, y);
        if (it >= 2) axpy(-beta / oldb, r1, y);
        const double alfa = dot(v, y);
        axpy(-alfa / beta, r2, y);
        r1 = r2;
        r2 = y;
        prec(r2, y);
        oldb = beta;
        double b2 = dot(r2, y);
        if (b2 < 0.0) throw std::runtime_error("MINRES: the preconditioner is not positive definite");
        beta = std::sqrt(b2);
        const double oldeps = epsln;
        const double delta = cs * dbar + sn * alfa;
        const double gbar = sn * dbar - cs * alfa;
        epsln = sn * beta;
        dbar = -cs * beta;
        const double gamma = std::max(std::sqrt(gbar * gbar + beta * beta), std::numeric_limits<double>::min());
        cs = gbar / gamma;
        sn = beta / gamma;
        const double phi = cs * phibar;
        phibar = sn * phibar;
        const double denom = 1.0 / gamma;
        std::swap(w1, w2);  // w1 <- w2, w2 <- w (w is overwritten below)
        std::swap(w2, w);
        for_chunks(n, [&](std::size_t lo, std::size_t hi, std::size_t) {
            for (std::size_t i = lo; i < hi; ++i) w[i] = (v[i] - oldeps * w1[i] - delta * w2[i]) * denom;
        });
        axpy(phi, w, x);
        st.iterations = it;
        st.residual = phibar;
        if (trace) trace->push_back(phibar);
        if (phibar <= tol || (floor > 0.0 && phibar <= floor * norm(x))) {
            st.converged = true;
            return st;
        }
        if (beta == 0.0) break;
    }
    return st;
}

// Preconditioned Chebyshev iteration (Saad, Iterative Methods for Sparse Linear Systems, 2nd ed.,
// Algorithm 12.1) for the eigenvalues of M^-1 A in [lo, hi], 0 < lo < hi: no inner products but the
// residual norm. The original's chebyshev without the misprint of its first step (alpha = 2/d).
LinearStats chebyshev(std::size_t n, const VecOp& op, const VecOp& prec, const std::vector<double>& b, std::vector<double>& x,
                      double tol, int maxit, double lo, double hi, std::vector<double>* trace, double floor = 0.0) {
    LinearStats st;
    x.assign(n, 0.0);
    std::vector<double> r = b, z, d, q;
    st.residual = norm(r);
    if (trace) trace->push_back(st.residual);
    if (st.residual <= tol) {
        st.converged = true;
        return st;
    }
    const double theta = 0.5 * (hi + lo), delta = 0.5 * (hi - lo);
    const double sigma1 = theta / delta;
    double rho = 1.0 / sigma1;
    prec(r, z);
    d = z;
    scale(d, 1.0 / theta);
    for (int it = 1; it <= maxit; ++it) {
        if ((it & 63) == 0) check_cancelled();
        axpy(1.0, d, x);
        op(d, q);
        axpy(-1.0, q, r);
        st.iterations = it;
        st.residual = norm(r);
        if (trace) trace->push_back(st.residual);
        if (!std::isfinite(st.residual)) {
            st.breakdown = true;
            return st;
        }
        if (st.residual <= tol || (floor > 0.0 && st.residual <= floor * norm(x))) {
            st.converged = true;
            return st;
        }
        const double rho_new = 1.0 / (2.0 * sigma1 - rho);
        prec(r, z);
        for_chunks(n, [&](std::size_t lo, std::size_t hi, std::size_t) {
            for (std::size_t i = lo; i < hi; ++i) d[i] = rho_new * rho * d[i] + (2.0 * rho_new / delta) * z[i];
        });
        rho = rho_new;
    }
    return st;
}

// Preconditioned biconjugate gradients (the original's BiCGM, there without its preconditioner),
// shadow residual r~0 = r0. For a symmetric A and M this reproduces the iterates of conjugate
// gradients at twice the products A v (r~ = r throughout), but it does not need A to be positive
// definite.
LinearStats bicg(std::size_t n, const VecOp& op, const VecOp& prec, const std::vector<double>& b, std::vector<double>& x,
                 double tol, int maxit, std::vector<double>* trace, double floor = 0.0) {
    LinearStats st;
    x.assign(n, 0.0);
    std::vector<double> r = b, rt = b, z, zt, p, pt, q, qt;
    st.residual = norm(r);
    if (trace) trace->push_back(st.residual);
    if (st.residual <= tol) {
        st.converged = true;
        return st;
    }
    double rho_old = 0.0;
    for (int it = 1; it <= maxit; ++it) {
        if ((it & 63) == 0) check_cancelled();
        prec(r, z);
        prec(rt, zt);  // M^-T = M^-1
        const double rho = dot(z, rt);
        if (!(std::fabs(rho) > 0.0)) {
            st.breakdown = true;
            return st;
        }
        if (it == 1) {
            p = z;
            pt = zt;
        } else {
            const double beta = rho / rho_old;
            xpby(z, beta, p);
            xpby(zt, beta, pt);
        }
        op(p, q);
        op(pt, qt);  // A^T = A
        const double ptq = dot(pt, q);
        if (!(std::fabs(ptq) > 0.0)) {
            st.breakdown = true;
            return st;
        }
        const double alpha = rho / ptq;
        axpy(alpha, p, x);
        axpy(-alpha, q, r);
        axpy(-alpha, qt, rt);
        rho_old = rho;
        st.iterations = it;
        st.residual = norm(r);
        if (trace) trace->push_back(st.residual);
        if (st.residual <= tol || (floor > 0.0 && st.residual <= floor * norm(x))) {
            st.converged = true;
            return st;
        }
    }
    return st;
}

// ---------------------------------------------------------------------------------------------
// Symmetric tridiagonal eigenproblem: implicit QL (the algorithm of tqli in the original);
// eigenvalues ascending, optionally the eigenvectors (columns of z, z = identity on entry).

void tridiagonal_eigen(std::vector<double> d, std::vector<double> e, std::vector<double>& values, Matrix* z) {
    const int n = static_cast<int>(d.size());
    e.resize(static_cast<std::size_t>(n), 0.0);
    if (z) {
        *z = Matrix(static_cast<std::size_t>(n), static_cast<std::size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) (*z)(static_cast<std::size_t>(i), static_cast<std::size_t>(i)) = 1.0;
    }
    // e[i] couples d[i] and d[i+1]
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        int m;
        do {
            for (m = l; m < n - 1; ++m) {
                const double dd = std::fabs(d[m]) + std::fabs(d[m + 1]);
                if (std::fabs(e[m]) <= std::numeric_limits<double>::epsilon() * dd) break;
            }
            if (m != l) {
                if (++iter > 60) throw std::runtime_error("tridiagonal eigenproblem: no convergence");
                double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                double r = std::hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + (g >= 0 ? std::fabs(r) : -std::fabs(r)));
                double s = 1.0, c = 1.0, p = 0.0;
                int i;
                for (i = m - 1; i >= l; --i) {
                    double f = s * e[i];
                    const double b = c * e[i];
                    r = std::hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    if (z) {
                        for (int k = 0; k < n; ++k) {
                            const std::size_t kk = static_cast<std::size_t>(k);
                            f = (*z)(kk, static_cast<std::size_t>(i + 1));
                            (*z)(kk, static_cast<std::size_t>(i + 1)) = s * (*z)(kk, static_cast<std::size_t>(i)) + c * f;
                            (*z)(kk, static_cast<std::size_t>(i)) = c * (*z)(kk, static_cast<std::size_t>(i)) - s * f;
                        }
                    }
                }
                if (r == 0.0 && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }
    // sort ascending
    std::vector<int> order(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) order[static_cast<std::size_t>(i)] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return d[static_cast<std::size_t>(a)] < d[static_cast<std::size_t>(b)]; });
    values.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) values[static_cast<std::size_t>(i)] = d[static_cast<std::size_t>(order[static_cast<std::size_t>(i)])];
    if (z) {
        Matrix s(static_cast<std::size_t>(n), static_cast<std::size_t>(n));
        for (int k = 0; k < n; ++k)
            for (int i = 0; i < n; ++i)
                s(static_cast<std::size_t>(k), static_cast<std::size_t>(i)) = (*z)(static_cast<std::size_t>(k), static_cast<std::size_t>(order[static_cast<std::size_t>(i)]));
        *z = s;
    }
}

// ---------------------------------------------------------------------------------------------
// DVR (original: main, legmat, legmat2, jacbolbelso2)

struct LegendreDvr {
    std::vector<double> q;  // cos(theta) points, ascending
    Matrix t;               // FBR -> DVR: t(i, k) = component of P_{K+i}^K in DVR function k
    Matrix l2;              // j^2 in the DVR
    std::vector<double> w;  // 21.0: quadrature weights (in cos theta) of the DVR functions
    std::vector<double> s;  // 21.0: their signs at their own points (+1 or -1)
};

LegendreDvr legendre_dvr(int np, int K) {
    Matrix c(static_cast<std::size_t>(np), static_cast<std::size_t>(np), 0.0);
    for (int i = 0; i + 1 < np; ++i) {
        const double a = i + K;
        const double x = std::sqrt((a + 1.0 - K) * (a + 1.0 + K) / (4.0 * (a + 1.0) * (a + 1.0) - 1.0));
        c(static_cast<std::size_t>(i), static_cast<std::size_t>(i + 1)) = x;
        c(static_cast<std::size_t>(i + 1), static_cast<std::size_t>(i)) = x;
    }
    EigenResult e = symmetric_eigen(c);
    LegendreDvr d;
    d.q = e.values;
    d.t = e.vectors;
    d.l2 = Matrix(static_cast<std::size_t>(np), static_cast<std::size_t>(np), 0.0);
    for (int k = 0; k < np; ++k)
        for (int l = 0; l < np; ++l) {
            double s = 0.0;
            for (int i = 0; i < np; ++i) {
                const double a = i + K;
                s += d.t(static_cast<std::size_t>(i), static_cast<std::size_t>(k)) * (a + 1.0) * a *
                     d.t(static_cast<std::size_t>(i), static_cast<std::size_t>(l));
            }
            d.l2(static_cast<std::size_t>(k), static_cast<std::size_t>(l)) = s;
        }
    // 21.0: t(0, k) = s_k w_k^1/2 phi_0(q_k), phi_0 the normalised P_K^K = (1 - x^2)^(K/2) / N_K^1/2,
    // N_K = 2^(2K+1) (K!)^2 / (2K+1)!, positive inside (-1, 1)
    const double log_norm = (2.0 * K + 1.0) * std::log(2.0) + 2.0 * std::lgamma(K + 1.0) - std::lgamma(2.0 * K + 2.0);
    d.w.resize(static_cast<std::size_t>(np));
    d.s.resize(static_cast<std::size_t>(np));
    for (int k = 0; k < np; ++k) {
        const double x = d.q[static_cast<std::size_t>(k)];
        const double phi0 = std::exp(0.5 * K * std::log(std::max(1e-300, 1.0 - x * x)) - 0.5 * log_norm);
        const double t0 = d.t(0, static_cast<std::size_t>(k));
        d.s[static_cast<std::size_t>(k)] = t0 >= 0.0 ? 1.0 : -1.0;
        d.w[static_cast<std::size_t>(k)] = (t0 / phi0) * (t0 / phi0);
    }
    return d;
}

// Coriolis block between K = k (rows) and K = k + 1 (columns), without the radial factor
// (original: legmat2): T_k^T e T_{k+1} sqrt(J(J+1) - k(k+1)), e the matrix of j_+ in the
// associated Legendre functions, with the factor sqrt(2) of the Wang functions for k = 0.
Matrix coriolis_block(const LegendreDvr& dk, const LegendreDvr& dk1, int np, int k, int J) {
    Matrix e(static_cast<std::size_t>(np), static_cast<std::size_t>(np), 0.0);
    const double coef = (k == 0) ? -std::sqrt(2.0) : -1.0;
    for (int i = 1; i < np; ++i) {
        const double a = i + 1 + k;
        e(static_cast<std::size_t>(i), static_cast<std::size_t>(i - 1)) = coef * std::sqrt((a - 1.0) * a - k * (k + 1.0));
    }
    Matrix tmp = matmul(dk.t.transposed(), e);
    Matrix h = matmul(tmp, dk1.t);
    const double f = std::sqrt(J * (J + 1.0) - k * (k + 1.0));
    for (std::size_t i = 0; i < h.rows(); ++i)
        for (std::size_t j = 0; j < h.cols(); ++j) h(i, j) *= f;
    return h;
}

// The coordinates and their bond lengths and angle (original: jacbolbelso2). The atoms in the
// notation of the thesis (Fig. 3.2, Table 3.1): A = O, B = H1 (the end of R1), C = H2 (the end
// of R2); g1 = r(A-P)/r(A-B), g2 = r(A-S)/r(A-C) of Sutcliffe and Tennyson.
//   Jacobi: R1 = r(O-H1), R2 from the centre of mass of O-H1 to H2: g1 = m(H1)/(m(O) + m(H1)), g2 = 0.
//   Radau: R1 = r(K-H1), R2 = r(K-H2), K = alpha O + (1 - alpha)(m(H1) H1 + m(H2) H2)/(m(H1) + m(H2)),
//     alpha = (m(O)/M)^1/2, beta = m(H1)/(m(H1) + m(H2)): g1 = 1 - alpha/(alpha + beta - alpha beta),
//     g2 = 1 - alpha/(1 - beta + alpha beta). The vectors of Sutcliffe and Tennyson are
//     H1 - S = (H1 - K)/k1 and H2 - P = (H2 - K)/k2 with k1 = 1 - beta + alpha beta,
//     k2 = alpha + beta - alpha beta: the same angle, distances scaled by constants. The distances
//     from K have the reduced masses m(H1) and m(H2) (and no kinetic coupling).
struct Coordinates {
    bool radau = false;
    double g1 = 0.0, g2 = 0.0, k1 = 1.0, k2 = 1.0;

    // r1 = r(O-H1), r2 = r(O-H2), cb = cos(H1-O-H2)
    void to_bond(double R1, double R2, double c, double& r1, double& r2, double& cb) const {
        if (!radau) {
            r1 = R1;
            r2 = std::sqrt(g1 * g1 * R1 * R1 + R2 * R2 + 2.0 * g1 * R1 * R2 * c);
            cb = R2 / r2 * c + g1 * R1 / r2;
            return;
        }
        const double a = R1 / k1, b = R2 / k2, den = 1.0 - g1 * g2;
        const double bb = (a * a + g2 * g2 * b * b + 2.0 * g2 * a * b * c) / (den * den);
        const double cc = (b * b + g1 * g1 * a * a + 2.0 * g1 * a * b * c) / (den * den);
        const double bc = (g1 * a * a + g2 * b * b + (1.0 + g1 * g2) * a * b * c) / (den * den);
        r1 = std::sqrt(bb);
        r2 = std::sqrt(cc);
        cb = bc / (r1 * r2);
    }
};

struct Problem {
    int ns = 0, np = 0, nb = 0;
    std::size_t nx = 0, n = 0;
    std::vector<int> K;
    std::vector<double> R;              // radial points (bohr)
    std::vector<double> wr;             // 21.0: their quadrature weights (bohr)
    std::vector<double> sr;             // 21.0: the signs of the radial DVR functions, (-1)^i
    Matrix t1, t2;                      // radial kinetic energy
    std::vector<double> r1, r2;         // 1 / (2 mu R^2)
    std::vector<LegendreDvr> leg;       // per block
    std::vector<Matrix> coriolis;       // between blocks b and b + 1
    Coordinates coords;                 // 21.0: Jacobi or Radau
    std::size_t index(int b, int i, int j, int l) const {
        return ((static_cast<std::size_t>(b) * static_cast<std::size_t>(ns) + static_cast<std::size_t>(i)) *
                    static_cast<std::size_t>(ns) + static_cast<std::size_t>(j)) * static_cast<std::size_t>(np) +
               static_cast<std::size_t>(l);
    }
};

std::vector<int> k_values(int J, int parity_block) {
    std::vector<int> k;
    if (J == 0) return {0};
    for (int K = (parity_block == 0 ? 0 : 1); K <= J; ++K) k.push_back(K);
    return k;
}

// The coordinates of an input and the reduced masses of R1 and R2 (m_e). 28.0: also used by
// validate (the range of the grid in r(O-H)).
Coordinates make_coordinates(const NuclearMotionInput& in, const IsotopologueData& iso, double& tred1, double& tred2) {
    // masses: xmass = {H, H, O} as in the original: atom C = xmass[0] (H2), B = xmass[1] (H1),
    // A = xmass[2] (O)
    const double m0 = iso.hydrogen, m1 = iso.hydrogen, m2 = iso.oxygen;
    Coordinates co;
    co.radau = in.coordinates == "radau";
    if (!co.radau) {
        // R1 joins atoms 2 and 3 (O-H), R2 joins atom 1 to their centre of mass (original: nkoord = 1)
        co.g1 = m1 / (m1 + m2);
        co.g2 = 0.0;
        tred1 = kAmuToMe / (1.0 / m1 + 1.0 / m2);
        tred2 = kAmuToMe / (1.0 / m0 + co.g1 * co.g1 / m1 + (1.0 - co.g1) * (1.0 - co.g1) / m2);
    } else {
        // original: nkoord = 2 (a, b, g1, g2); the distances from the canonical point K
        const double alpha = std::sqrt(m2 / (m0 + m1 + m2)), beta = m1 / (m0 + m1);
        co.g1 = 1.0 - alpha / (alpha + beta - alpha * beta);
        co.g2 = 1.0 - alpha / (1.0 - beta + alpha * beta);
        co.k1 = 1.0 - beta + alpha * beta;
        co.k2 = alpha + beta - alpha * beta;
        tred1 = kAmuToMe * m1;
        tred2 = kAmuToMe * m0;
    }
    return co;
}

// 28.0 (R-04): the range of the CVRQD surfaces in r(O-H). The surface code evaluates its Breit
// term (BREITB3lin) at min(r, 3.5 bohr) and, because Fortran passes the distances by reference,
// every term computed after it as well (see cvrqd.cpp); beyond 3.5 bohr the potential decreases
// with r(O-H) along every O-H stretch (H2(16)O, r(O-H2) = 1.81 bohr, 104.5 deg: from 34045 cm-1
// at 3.5 bohr to 33346 cm-1 at 5.0 bohr, 4425 cm-1 at 7.0 bohr and below its own minimum beyond
// 7.10 bohr), so that a grid reaching there supports spurious states localised at large r(O-H).
constexpr double kCvrqdMaxOH = 3.5;  // bohr

// The largest root of the Legendre polynomial P_np: the outermost cos(theta) point of the DVR of
// the block K = 0 (the blocks K > 0 have their points inside it).
double largest_legendre_root(int np) {
    double x = std::cos(kPi * 0.75 / (np + 0.5));
    for (int it = 0; it < 100; ++it) {
        double p0 = 1.0, p1 = x;
        for (int k = 2; k <= np; ++k) {
            const double p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
            p0 = p1;
            p1 = p2;
        }
        const double dp = np * (x * p1 - p0) / (x * x - 1.0);
        const double dx = p1 / dp;
        x -= dx;
        if (std::fabs(dx) < 1e-15) break;
    }
    return x;
}

// 28.0 (R-04): the largest O-H distance at the points of the grid. r(O-H) is a norm of a linear
// function of (R1, R2) for a fixed angle, so convex: its largest value on the grid is at
// R = Re +- Rmax; and r(O-H)^2 is linear in cos(theta): the largest value is at the outermost
// Legendre points.
double grid_max_oh(const NuclearMotionInput& in) {
    double tred1, tred2;
    const Coordinates co = make_coordinates(in, isotopologue_data(in.isotopologue), tred1, tred2);
    const double q = largest_legendre_root(in.angular_points);
    const double R[2] = {in.r_centre - in.r_half_width, in.r_centre + in.r_half_width};
    double largest = 0.0;
    for (double R1 : R)
        for (double R2 : R)
            for (double c : {-q, q}) {
                double r1, r2, cb;
                co.to_bond(R1, R2, c, r1, r2, cb);
                largest = std::max(largest, std::max(r1, r2));
            }
    return largest;
}

void validate(const NuclearMotionInput& in) {
    if (in.J < 0 || in.J > 30) throw std::invalid_argument("J must be from 0 to 30");
    if (in.parity_block != 0 && in.parity_block != 1) throw std::invalid_argument("the parity block must be 0 (K = 0 ... J) or 1 (K = 1 ... J)");
    // 21.0: J = 0 has only the block K = 0, whatever parity_block says (the app keeps the block of
    // the last J > 0 when J goes back to 0; 20.0 refused that input and the Run button stayed off)
    if (in.radial_points < 2 || in.radial_points > 200) throw std::invalid_argument("the radial DVR needs 2 to 200 points");
    if (in.angular_points < 2 || in.angular_points > 400) throw std::invalid_argument("the angular DVR needs 2 to 400 points");
    if (!(in.r_half_width > 0.0) || !(in.r_centre > in.r_half_width))
        throw std::invalid_argument("the radial grid must lie at positive distances: 0 < Rmax < Re");
    if (in.levels < 1 || in.levels > 500) throw std::invalid_argument("the number of levels must be from 1 to 500");
    if (in.max_iterations < 1) throw std::invalid_argument("the maximum number of iterations must be positive");
    if (!(in.eigenvalue_tolerance > 0.0) || !(in.residual_tolerance > 0.0) || !(in.linear_tolerance > 0.0))
        throw std::invalid_argument("the tolerances must be positive");
    const std::string& s = in.eigensolver;
    if (s != "lanczos" && s != "jacobi-davidson" && s != "davidson" && s != "inverse-power" && s != "rayleigh-quotient" &&
        s != "dense")
        throw std::invalid_argument(
            "eigensolver must be lanczos, jacobi-davidson, davidson, inverse-power, rayleigh-quotient or dense");
    if (in.coordinates != "jacobi" && in.coordinates != "radau")
        throw std::invalid_argument("the coordinates must be jacobi or radau");
    if (in.jd_inner_iterations < 0 || in.jd_inner_iterations > 1000 || in.davidson_inner_iterations < 0 ||
        in.davidson_inner_iterations > 1000)
        throw std::invalid_argument("the inner iterations must be from 0 to 1000");
    if (in.max_linear_iterations < 1) throw std::invalid_argument("the maximum number of linear-solver iterations must be positive");
    parse_linear(in.linear_solver);
    parse_precond(in.preconditioner);
    // 28.0 (R-19): Lanczos finds at most as many levels as it takes steps (27.0: 0 levels and
    // "NOT converged" for max_iterations < levels); (Jacobi-)Davidson keeps the wanted Ritz
    // vectors at a restart and needs room for a correction vector (27.0: subspace_size <= levels
    // did not converge)
    if (s == "lanczos" && in.max_iterations < in.levels)
        throw std::invalid_argument(strprintf_cut(1024, "Lanczos finds at most one level per step: max_iterations (%d) must be at least the "
                                        "number of levels (%d)",
                                        in.max_iterations, in.levels));
    if ((s == "davidson" || s == "jacobi-davidson") && (in.subspace_size < 0 || (in.subspace_size > 0 && in.subspace_size < in.levels + 1)))
        throw std::invalid_argument(strprintf_cut(1024, "the (Jacobi-)Davidson subspace holds the %d wanted levels and a correction vector: "
                                        "subspace_size must be 0 (automatic) or at least levels + 1 = %d (here %d)",
                                        in.levels, in.levels + 1, in.subspace_size));
    // 28.0 (R-04): the grid must stay inside the range of the surface
    const double reach = grid_max_oh(in);
    if (reach > kCvrqdMaxOH)
        throw std::invalid_argument(strprintf_cut(1024, "the grid reaches r(O-H) = %.4f bohr, beyond the range of the CVRQD surface, r(O-H) <= "
                                        "3.5 bohr: there the surface evaluates part of its terms at 3.5 bohr and decreases with "
                                        "r(O-H) (below its minimum beyond 7.1 bohr), which gives spurious levels localised at large "
                                        "r(O-H); lower Re + Rmax (here %.4f + %.4f bohr)",
                                        reach, in.r_centre, in.r_half_width));
}

// Every hardware thread of the processor by default (as resolve_threads, at most 256).
int thread_count(int requested) {
    if (requested > 0) return std::min(requested, 256);
    const unsigned h = std::thread::hardware_concurrency();
    return h == 0 ? 1 : static_cast<int>(std::min(h, 256u));
}

Problem build_problem(const NuclearMotionInput& in, const IsotopologueData& iso, NuclearMotionResult& res) {
    Problem p;
    p.ns = in.radial_points;
    p.np = in.angular_points;
    p.K = k_values(in.J, in.parity_block);
    p.nb = static_cast<int>(p.K.size());
    p.nx = static_cast<std::size_t>(p.ns) * static_cast<std::size_t>(p.ns) * static_cast<std::size_t>(p.np);
    p.n = p.nx * static_cast<std::size_t>(p.nb);

    // masses: xmass = {H, H, O} as in the original: atom C = xmass[0] (H2), B = xmass[1] (H1),
    // A = xmass[2] (O)
    const double m0 = iso.hydrogen, m1 = iso.hydrogen, m2 = iso.oxygen;
    double tred1, tred2;
    Coordinates& co = p.coords;
    co = make_coordinates(in, iso, tred1, tred2);
    res.g1 = co.g1;
    res.g2 = co.g2;
    res.masses[0] = m0;
    res.masses[1] = m1;
    res.masses[2] = m2;
    res.mu1 = tred1;
    res.mu2 = tred2;

    // Hermite DVR: the roots of H_ns (eigenvalues of the coordinate matrix)
    const int ns = p.ns;
    Matrix hx(static_cast<std::size_t>(ns), static_cast<std::size_t>(ns), 0.0);
    for (int i = 0; i + 1 < ns; ++i) {
        const double x = std::sqrt((i + 1.0) / 2.0);
        hx(static_cast<std::size_t>(i), static_cast<std::size_t>(i + 1)) = x;
        hx(static_cast<std::size_t>(i + 1), static_cast<std::size_t>(i)) = x;
    }
    const EigenResult hx_eigen = symmetric_eigen(hx);
    const std::vector<double>& x = hx_eigen.values;
    const double allk = x.back() / in.r_half_width;
    p.R.resize(static_cast<std::size_t>(ns));
    for (int i = 0; i < ns; ++i) p.R[static_cast<std::size_t>(i)] = x[static_cast<std::size_t>(i)] / allk + in.r_centre;
    // 21.0: weights and signs of the radial DVR functions. T(0, i) = w_i^1/2 h_0(x_i) for the
    // functions positive at their own points (h_0 = pi^-1/4 exp(-x^2/2)); the kinetic-energy
    // formula below (original: hr1) belongs to the functions of sign (-1)^i.
    p.wr.resize(static_cast<std::size_t>(ns));
    p.sr.resize(static_cast<std::size_t>(ns));
    for (int i = 0; i < ns; ++i) {
        const double xi = x[static_cast<std::size_t>(i)];
        const double h0 = std::pow(kPi, -0.25) * std::exp(-0.5 * xi * xi);
        const double t0 = hx_eigen.vectors(0, static_cast<std::size_t>(i)) / h0;
        p.wr[static_cast<std::size_t>(i)] = t0 * t0 / allk;
        p.sr[static_cast<std::size_t>(i)] = (i % 2 == 0) ? 1.0 : -1.0;
    }
    auto kinetic = [&](double tred) {
        Matrix t(static_cast<std::size_t>(ns), static_cast<std::size_t>(ns), 0.0);
        const double coef = allk * allk / (2.0 * tred);
        for (int j = 0; j < ns; ++j)
            for (int k = 0; k < ns; ++k) {
                const double xj = x[static_cast<std::size_t>(j)], xk = x[static_cast<std::size_t>(k)];
                t(static_cast<std::size_t>(j), static_cast<std::size_t>(k)) =
                    j == k ? coef * (2.0 * (ns - 1.0) / 3.0 + 0.5 - xj * xj / 3.0)
                           : (-0.5 + 2.0 / ((xj - xk) * (xj - xk))) * coef;
            }
        return t;
    };
    p.t1 = kinetic(tred1);
    p.t2 = kinetic(tred2);
    p.r1.resize(static_cast<std::size_t>(ns));
    p.r2.resize(static_cast<std::size_t>(ns));
    for (int i = 0; i < ns; ++i) {
        const double r = p.R[static_cast<std::size_t>(i)];
        p.r1[static_cast<std::size_t>(i)] = (1.0 / (2.0 * tred1)) / (r * r);
        p.r2[static_cast<std::size_t>(i)] = (1.0 / (2.0 * tred2)) / (r * r);
    }
    for (int K : p.K) p.leg.push_back(legendre_dvr(p.np, K));
    for (int b = 0; b + 1 < p.nb; ++b)
        p.coriolis.push_back(coriolis_block(p.leg[static_cast<std::size_t>(b)], p.leg[static_cast<std::size_t>(b + 1)], p.np, p.K[static_cast<std::size_t>(b)], in.J));

    res.r_grid = p.R;
    res.r_weights = p.wr;
    res.k_values = p.K;
    for (const LegendreDvr& d : p.leg) res.cos_grid.push_back(d.q);
    return p;
}

Csr build_hamiltonian(const Problem& p, const NuclearMotionInput& in, const IsotopologueData& iso, int threads) {
    const int ns = p.ns, np = p.np, nb = p.nb;
    // the potential at every DVR point (measured from the minimum of the surface)
    std::vector<double> V(p.n);
    std::atomic<long long> done{0};
    const long long blocks = static_cast<long long>(nb) * ns;
    run_parallel(threads, [&](int t) {
        for (long long bi = t; bi < blocks; bi += threads) {
            check_cancelled();
            const int b = static_cast<int>(bi / ns), i = static_cast<int>(bi % ns);
            for (int j = 0; j < ns; ++j)
                for (int l = 0; l < np; ++l) {
                    double r1, r2, cb;
                    p.coords.to_bond(p.R[static_cast<std::size_t>(i)], p.R[static_cast<std::size_t>(j)],
                                     p.leg[static_cast<std::size_t>(b)].q[static_cast<std::size_t>(l)], r1, r2, cb);
                    cb = std::max(-1.0, std::min(1.0, cb));
                    V[p.index(b, i, j, l)] = cvrqd_potential(in.isotopologue, r1, r2, cb) - iso.vmin;
                }
            const long long d = ++done;
            if (t == 0) report_progress_text(strprintf_cut(1024, "Potential energy at the DVR points: %lld of %lld", d, blocks));
        }
    });

    Csr a;
    a.n = p.n;
    a.threads = threads;
    // 23.0: the length of every row is known (the K - 1 block, R1, R2, theta, the K + 1 block), so
    // the row offsets come first and the rows are filled in parallel (22.0: one after the other)
    a.row.resize(p.n + 1);
    a.diag_pos.resize(p.n);
    a.diag.resize(p.n);
    a.row[0] = 0;
    for (int b = 0; b < nb; ++b) {
        const std::size_t len = static_cast<std::size_t>((b > 0 ? np : 0) + 2 * (ns - 1) + np + (b + 1 < nb ? np : 0));
        const std::size_t first = p.index(b, 0, 0, 0);
        for (std::size_t r = first; r < first + p.nx; ++r) a.row[r + 1] = a.row[r] + len;
    }
    a.col.resize(a.row[p.n]);
    a.val.resize(a.row[p.n]);
    const double JJ = in.J * (in.J + 1.0);
    run_parallel(threads, [&](int t) {
        for (long long bi = t; bi < blocks; bi += threads) {
            check_cancelled();
            const int b = static_cast<int>(bi / ns), i = static_cast<int>(bi % ns);
            const int K = p.K[static_cast<std::size_t>(b)];
            const Matrix& l2 = p.leg[static_cast<std::size_t>(b)].l2;
            for (int j = 0; j < ns; ++j)
                for (int l = 0; l < np; ++l) {
                    const std::size_t rowi = p.index(b, i, j, l);
                    const double ri = p.r1[static_cast<std::size_t>(i)];
                    const double rsum = ri + p.r2[static_cast<std::size_t>(j)];
                    std::size_t pos = a.row[rowi];
                    auto push = [&](std::size_t c, double v) {
                        a.col[pos] = static_cast<int>(c);
                        a.val[pos] = v;
                        ++pos;
                    };
                    if (b > 0) {  // K - 1: the transpose of the block (K - 1, K)
                        const Matrix& c = p.coriolis[static_cast<std::size_t>(b - 1)];
                        for (int lv = 0; lv < np; ++lv)
                            push(p.index(b - 1, i, j, lv), c(static_cast<std::size_t>(lv), static_cast<std::size_t>(l)) * ri);
                    }
                    for (int iv = 0; iv < i; ++iv)
                        push(p.index(b, iv, j, l), p.t1(static_cast<std::size_t>(i), static_cast<std::size_t>(iv)));
                    for (int jv = 0; jv < j; ++jv)
                        push(p.index(b, i, jv, l), p.t2(static_cast<std::size_t>(j), static_cast<std::size_t>(jv)));
                    for (int lv = 0; lv < np; ++lv) {
                        double v = l2(static_cast<std::size_t>(l), static_cast<std::size_t>(lv)) * rsum;
                        if (lv == l) {
                            v += p.t1(static_cast<std::size_t>(i), static_cast<std::size_t>(i)) +
                                 p.t2(static_cast<std::size_t>(j), static_cast<std::size_t>(j)) + V[rowi];
                            if (in.J > 0) v += (JJ - 2.0 * K * K) * ri;
                            a.diag_pos[rowi] = pos;
                            a.diag[rowi] = v;
                        }
                        push(p.index(b, i, j, lv), v);
                    }
                    for (int jv = j + 1; jv < ns; ++jv)
                        push(p.index(b, i, jv, l), p.t2(static_cast<std::size_t>(j), static_cast<std::size_t>(jv)));
                    for (int iv = i + 1; iv < ns; ++iv)
                        push(p.index(b, iv, j, l), p.t1(static_cast<std::size_t>(i), static_cast<std::size_t>(iv)));
                    if (b + 1 < nb) {  // K + 1
                        const Matrix& c = p.coriolis[static_cast<std::size_t>(b)];
                        for (int lv = 0; lv < np; ++lv)
                            push(p.index(b + 1, i, j, lv), c(static_cast<std::size_t>(l), static_cast<std::size_t>(lv)) * ri);
                    }
                    if (pos != a.row[rowi + 1]) throw std::logic_error("Hamiltonian: a row of unexpected length");
                }
        }
    });
    for (double d : a.diag)
        if (!(d > 0.0)) throw std::runtime_error("the Hamiltonian has a diagonal element that is not positive");
    if (parse_precond(in.preconditioner) == Precond::Ilu) {
        report_progress_text("Level schedule of the ILU preconditioner");
        a.build_schedules();
    }
    return a;
}

// The reproducible start vector of the iterative solvers: pseudo-random numbers (or, 21.0, the
// Gaussian of Algorithm 5, see gaussian_start_vector).
std::vector<double> start_vector(std::size_t n, unsigned seed) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<double> v(n);
    for (double& x : v) x = u(rng);
    scale(v, 1.0 / norm(v));
    return v;
}

struct Eigenpairs {
    std::vector<double> values;
    std::vector<std::vector<double>> vectors;  // empty: eigenvalues only (Lanczos)
    std::vector<double> residuals;
};

void emit(const NuclearOutputSink& sink, std::ostringstream& os, const std::string& text) {
    os << text;
    if (sink) sink(text);
}

// The state of an iterative eigensolver: the matrix, the input, the result being filled, the
// linear solver and its preconditioner.
struct Solver {
    const Csr& a;
    const NuclearMotionInput& in;
    NuclearMotionResult& res;
    const NuclearOutputSink& sink;
    std::ostringstream& os;
    Precond pc;
    Linear lin;
    std::vector<double> guess;  // 21.0: the Gaussian start vector (empty: none)
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    Preconditioner unshifted;   // M ~ H
    bool have_interval = false; // Chebyshev: the interval of M^-1 H
    double lo = 0.0, hi = 0.0;
    bool noted_indefinite = false;
    double h_norm = 0.0;        // ||H||_inf (largest absolute row sum)

    Solver(const Csr& a_, const NuclearMotionInput& in_, NuclearMotionResult& res_, const NuclearOutputSink& sink_,
           std::ostringstream& os_)
        : a(a_), in(in_), res(res_), sink(sink_), os(os_), pc(parse_precond(in_.preconditioner)),
          lin(parse_linear(in_.linear_solver)) {
        unshifted.setup(a, pc, 0.0, true);
        for (std::size_t i = 0; i < a.n; ++i) {
            double row = 0.0;
            for (std::size_t q = a.row[i]; q < a.row[i + 1]; ++q) row += std::fabs(a.val[q]);
            h_norm = std::max(h_norm, row);
        }
    }

    std::size_t n() const { return a.n; }

    void H(const std::vector<double>& x, std::vector<double>& y) {
        a.multiply(x, y);
        ++res.matrix_vector_products;
    }

    double elapsed() const { return seconds_since(t0); }

    void record(int step, std::vector<double>&& trace) {
        if (res.first_solve.step == 0) res.first_solve = LinearSolveTrace{step, trace};
        res.last_solve = LinearSolveTrace{step, std::move(trace)};
    }

    // The interval of the eigenvalues of M^-1 A for the Chebyshev iteration: Lanczos in the
    // M inner product (`steps` steps from a fixed random vector); [smallest Ritz value, 1.05 x
    // the largest]. The smallest Ritz value lies above the smallest eigenvalue, which slows the
    // iteration for those components but keeps it stable (their factor stays below 1). For an
    // indefinite A (a shifted matrix) the iteration only filters: [0.01 hi, hi].
    void interval(const VecOp& op, const VecOp& prec, int steps, double& lo_out, double& hi_out) {
        const std::size_t nn = n();
        steps = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(steps), nn));
        std::vector<double> r = start_vector(nn, 7u), z, v, vprev(nn, 0.0), w, y;
        prec(r, z);
        double beta = std::sqrt(std::max(0.0, dot(r, z)));
        std::vector<double> alpha_t, beta_t;
        for (int j = 0; j < steps && beta > 1e-300; ++j) {
            v = r;
            scale(v, 1.0 / beta);
            w = z;
            scale(w, 1.0 / beta);
            op(w, y);
            if (j > 0) axpy(-beta, vprev, y);
            const double al = dot(w, y);
            axpy(-al, v, y);
            alpha_t.push_back(al);
            vprev = v;
            r = y;
            prec(r, z);
            beta = std::sqrt(std::max(0.0, dot(r, z)));
            if (j + 1 < steps) beta_t.push_back(beta);
        }
        beta_t.resize(alpha_t.empty() ? 0 : alpha_t.size() - 1);
        std::vector<double> theta;
        tridiagonal_eigen(alpha_t, beta_t, theta, nullptr);
        hi_out = 1.05 * theta.back();
        lo_out = theta.front();
        if (!(lo_out > 0.0) || lo_out > 0.5 * hi_out) {
            if (!(lo_out > 0.0) && !noted_indefinite) {
                noted_indefinite = true;
                res.notes.push_back("Chebyshev iteration on an indefinite shifted matrix: it acts as a polynomial filter on [0.01 hi, hi]");
            }
            lo_out = 0.01 * hi_out;
        }
    }

    // One linear solve of A x = b with the chosen method. strict: A is H (positive definite).
    LinearStats solve(const VecOp& op, const VecOp& prec, const std::vector<double>& b, std::vector<double>& x, double tol,
                      int maxit, bool strict, bool cached_interval, int step, double floor = 0.0) {
        std::vector<double> trace;
        LinearStats st;
        switch (lin) {
        case Linear::Pcg:
            st = pcg(n(), op, prec, b, x, tol, maxit, strict, &trace, floor);
            break;
        case Linear::Minres:
            st = minres(n(), op, prec, b, x, tol, maxit, &trace, floor);
            break;
        case Linear::Bicg:
            st = bicg(n(), op, prec, b, x, tol, maxit, &trace, floor);
            break;
        case Linear::Chebyshev: {
            double l = 0.0, h = 0.0;
            if (cached_interval) {
                if (!have_interval) {
                    interval(op, prec, 40, lo, hi);
                    have_interval = true;
                    res.chebyshev_min = lo;
                    res.chebyshev_max = hi;
                }
                l = lo;
                h = hi;
            } else {
                interval(op, prec, 10, l, h);
                if (res.chebyshev_max == 0.0) {
                    res.chebyshev_min = l;
                    res.chebyshev_max = h;
                }
            }
            st = chebyshev(n(), op, prec, b, x, tol, maxit, l, h, &trace, floor);
            break;
        }
        }
        res.linear_iterations += st.iterations;
        record(step, std::move(trace));
        return st;
    }

    // H x = b (Lanczos, inverse iteration)
    LinearStats solve_h(const std::vector<double>& b, std::vector<double>& x, int step) {
        VecOp op = [this](const std::vector<double>& v, std::vector<double>& y) { H(v, y); };
        VecOp prec = [this](const std::vector<double>& r, std::vector<double>& z) { unshifted.apply(r, z); };
        return solve(op, prec, b, x, in.linear_tolerance, in.max_linear_iterations, true, true, step);
    }

    // (I - QQ^T)(H - theta)(I - QQ^T) x = b on the complement of the orthonormal columns Q
    // (Jacobi-Davidson, Rayleigh-quotient iteration; Q empty: Davidson); the preconditioner
    // (I - QQ^T) M^-1 (I - QQ^T), M ~ H - theta (absolute diagonal: positive definite).
    LinearStats solve_shifted(double theta, const std::vector<const std::vector<double>*>& Q, const std::vector<double>& b,
                              std::vector<double>& x, double tol, int maxit, int step, double floor = 0.0) {
        Preconditioner m;
        m.setup(a, pc, theta, true);
        auto project = [&Q](std::vector<double>& v) {
            for (const std::vector<double>* q : Q) axpy(-dot(v, *q), *q, v);
        };
        VecOp op = [&, theta](const std::vector<double>& v, std::vector<double>& y) {
            std::vector<double> pv = v;
            project(pv);
            H(pv, y);
            axpy(-theta, pv, y);
            project(y);
        };
        VecOp prec = [&](const std::vector<double>& r, std::vector<double>& z) {
            if (Q.empty()) {
                m.apply(r, z);
                return;
            }
            std::vector<double> pr = r;
            project(pr);
            m.apply(pr, z);
            project(z);
        };
        LinearStats st = solve(op, prec, b, x, tol, maxit, false, false, step, floor);
        project(x);
        return st;
    }

    void step_line(const NuclearSolverStep& s, int third) {
        emit(sink, os, strprintf_cut(1024, "  %5d  %18.10f  %12.3e  %8d  %5d\n", s.iteration, s.lowest * kHartreeToCm, s.change, third, s.converged));
    }
};

std::vector<double> residuals_of(Solver& sv, const std::vector<double>& values, const std::vector<std::vector<double>>& vectors) {
    std::vector<double> res(values.size());
    std::vector<double> hy;
    for (std::size_t k = 0; k < values.size(); ++k) {
        sv.H(vectors[k], hy);
        axpy(-values[k], vectors[k], hy);
        res[k] = norm(hy);
    }
    return res;
}

// The start vector: the Gaussian (21.0, with a little of the random vector when more than one level
// is wanted: the Gaussian alone has hardly any component of the antisymmetric levels) or random.
std::vector<double> first_vector(const Solver& sv, int want, double admixture) {
    if (sv.guess.empty()) return start_vector(sv.n(), 20u);
    std::vector<double> v = sv.guess;
    if (want > 1 && admixture > 0.0) {
        axpy(admixture, start_vector(sv.n(), 20u), v);
        scale(v, 1.0 / norm(v));
    }
    return v;
}

// Shift-invert Lanczos (original: lanczos): the Krylov space of H^-1, every step a linear solve,
// full reorthogonalisation; the eigenvalues E = 1/theta of the largest Ritz values theta. With the
// eigenvalues only (the original's bsvektor = 0), converged when the wanted eigenvalues change
// by less than the tolerance; otherwise also every Ritz vector's residual below its tolerance.
Eigenpairs lanczos(Solver& sv) {
    const NuclearMotionInput& in = sv.in;
    NuclearMotionResult& res = sv.res;
    const std::size_t n = sv.n();
    const int want = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(in.levels), n));
    const int mmax = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(in.max_iterations), n));
    std::vector<std::vector<double>> V;
    V.reserve(static_cast<std::size_t>(mmax) + 1);
    V.push_back(first_vector(sv, want, 1e-2));
    std::vector<double> alpha, beta, prev, w;
    Eigenpairs out;
    for (int j = 0; j < mmax; ++j) {
        check_cancelled();
        const LinearStats ls = sv.solve_h(V[static_cast<std::size_t>(j)], w, j + 1);
        if (!ls.converged)
            res.notes.push_back(strprintf_cut(1024, "Lanczos step %d: the linear solve stopped after %d iterations (residual %.2e)", j + 1,
                                    ls.iterations, ls.residual));
        const double al = dot(w, V[static_cast<std::size_t>(j)]);
        alpha.push_back(al);
        axpy(-al, V[static_cast<std::size_t>(j)], w);
        if (j > 0) axpy(-beta.back(), V[static_cast<std::size_t>(j - 1)], w);
        orthogonalize(w, V);
        const double be = norm(w);
        res.iterations = j + 1;

        const int m = j + 1;
        NuclearSolverStep step;
        step.iteration = m;
        step.linear_iterations = ls.iterations;
        step.linear_residual = ls.residual;
        bool done = false;
        if (m >= want || be < 1e-14) {
            std::vector<double> theta;
            std::vector<double> e(beta);
            tridiagonal_eigen(alpha, e, theta, nullptr);
            std::vector<double> E;
            for (int k = 0; k < std::min(want, m); ++k) E.push_back(1.0 / theta[static_cast<std::size_t>(m - 1 - k)]);
            double change = std::numeric_limits<double>::infinity();
            if (prev.size() == E.size()) {
                change = 0.0;
                for (std::size_t k = 0; k < E.size(); ++k) change = std::max(change, std::fabs(E[k] - prev[k]));
            }
            prev = E;
            step.lowest = E.front();
            step.change = change;
            const bool values_converged = change < in.eigenvalue_tolerance && static_cast<int>(E.size()) == want;
            if (!in.eigenvectors) {
                int conv = 0;
                for (std::size_t k = 0; k < E.size(); ++k)
                    if (std::isfinite(change) && change < in.eigenvalue_tolerance) ++conv;
                step.converged = conv;
                out.values = E;
                out.vectors.clear();
                out.residuals.assign(E.size(), std::numeric_limits<double>::quiet_NaN());
                if (values_converged || be < 1e-14 || m == mmax) done = true;
                res.converged = values_converged;
            } else if (values_converged || be < 1e-14 || m == mmax) {
                // Ritz vectors and their residuals
                Matrix s;
                std::vector<double> th;
                std::vector<double> e2(beta);
                tridiagonal_eigen(alpha, e2, th, &s);
                out.values.clear();
                // 23.0: all Ritz vectors in one parallel pass over the Lanczos vectors
                const int nk = std::min(want, m);
                out.vectors = combine(V, m, nk, [&](int q, int k) {
                    return s(static_cast<std::size_t>(q), static_cast<std::size_t>(m - 1 - k));
                });
                for (int k = 0; k < nk; ++k) {
                    std::vector<double>& y = out.vectors[static_cast<std::size_t>(k)];
                    scale(y, 1.0 / norm(y));
                    out.values.push_back(1.0 / th[static_cast<std::size_t>(m - 1 - k)]);
                }
                out.residuals = residuals_of(sv, out.values, out.vectors);
                int conv = 0;
                for (double r : out.residuals)
                    if (r < in.residual_tolerance) ++conv;
                step.converged = conv;
                if (conv == static_cast<int>(out.values.size()) && static_cast<int>(out.values.size()) == want) done = true;
                if (be < 1e-14 || m == mmax) done = true;
                res.converged = conv == want && static_cast<int>(out.values.size()) == want;
            }
            report_progress(JobStage::NuclearEigen, m, E.front(), std::isfinite(change) ? change : 0.0);
            report_progress_text(strprintf_cut(1024, "Lanczos step %d · E1 = %.6f cm-1 · change %.1e E_h · %d linear-solver iterations", m,
                                     E.front() * kHartreeToCm, std::isfinite(change) ? change : 0.0, ls.iterations));
        } else {
            report_progress(JobStage::NuclearEigen, m, 0.0, 0.0);
            report_progress_text(strprintf_cut(1024, "Lanczos step %d of at least %d · %d linear-solver iterations", m, want, ls.iterations));
        }
        step.seconds = sv.elapsed();
        res.history.push_back(step);
        sv.step_line(step, ls.iterations);
        if (done) break;
        beta.push_back(be);
        scale(w, 1.0 / be);
        V.push_back(w);
    }
    return out;
}

// Davidson and Jacobi-Davidson for the lowest eigenpairs (original: davidson, jacobidavidson).
//   Davidson: the correction t = -M^-1 r (M ~ H - theta: the preconditioner; "none": t = -r),
//     or (21.0, davidson_inner_iterations > 0) a few steps of the linear solver on
//     (H - theta) t = -r with that preconditioner (an exact solve would give t = -u, nothing new).
//   Jacobi-Davidson: t = -(M^-1 r - mu M^-1 u), mu such that t is orthogonal to u (original:
//     jdcorrectionequation_tuti), refined by jd_inner_iterations steps of the linear solver on the
//     projected correction equation (I - QQ^T)(H - sigma)(I - QQ^T) d = -r - (...) t, Q = the
//     converged eigenvectors and u, sigma = theta near convergence (see below).
Eigenpairs davidson(Solver& sv, bool jacobi_davidson) {
    const NuclearMotionInput& in = sv.in;
    NuclearMotionResult& res = sv.res;
    const Csr& a = sv.a;
    const std::size_t n = sv.n();
    const int want = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(in.levels), n));
    const int maxdim = static_cast<int>(std::min<std::size_t>(
        static_cast<std::size_t>(in.subspace_size > 0 ? in.subspace_size : std::max(2 * want + 20, 40)), n));
    const int keep = std::min(maxdim - 1, std::max(want + 5, want * 3 / 2));
    std::vector<std::vector<double>> V, AV;
    // start: the reproducible (or Gaussian) vector and unit vectors at the smallest diagonal elements
    {
        std::vector<std::size_t> order(n);
        for (std::size_t i = 0; i < n; ++i) order[i] = i;
        const std::size_t m0 = std::min<std::size_t>(static_cast<std::size_t>(want), n);
        std::partial_sort(order.begin(), order.begin() + static_cast<long>(m0), order.end(),
                          [&](std::size_t x, std::size_t y) { return a.diag[x] < a.diag[y]; });
        std::vector<std::vector<double>> init;
        init.push_back(sv.guess.empty() ? start_vector(n, 20u) : sv.guess);
        for (std::size_t k = 0; k < m0 && init.size() < static_cast<std::size_t>(want); ++k) {
            std::vector<double> e(n, 0.0);
            e[order[k]] = 1.0;
            init.push_back(e);
        }
        for (auto& v : init) {
            orthogonalize(v, V);
            const double nv = norm(v);
            if (nv < 1e-10) continue;
            scale(v, 1.0 / nv);
            V.push_back(v);
            std::vector<double> hv;
            sv.H(v, hv);
            AV.push_back(hv);
        }
    }
    Eigenpairs out;
    std::vector<double> u, au, r, t;
    for (int it = 1; it <= in.max_iterations; ++it) {
        check_cancelled();
        const int k = static_cast<int>(V.size());
        Matrix G(static_cast<std::size_t>(k), static_cast<std::size_t>(k));
        for (int i = 0; i < k; ++i)
            for (int j = i; j < k; ++j) {
                const double s = dot(V[static_cast<std::size_t>(i)], AV[static_cast<std::size_t>(j)]);
                G(static_cast<std::size_t>(i), static_cast<std::size_t>(j)) = s;
                G(static_cast<std::size_t>(j), static_cast<std::size_t>(i)) = s;
            }
        const EigenResult ev = symmetric_eigen(G);
        auto ritz = [&](int idx, std::vector<double>& x, std::vector<double>& ax) {
            x.assign(n, 0.0);
            ax.assign(n, 0.0);
            for (int q = 0; q < k; ++q) {
                const double c = ev.vectors(static_cast<std::size_t>(q), static_cast<std::size_t>(idx));
                axpy(c, V[static_cast<std::size_t>(q)], x);
                axpy(c, AV[static_cast<std::size_t>(q)], ax);
            }
        };
        // the leading converged Ritz pairs and the first unconverged one
        int conv = 0;
        double rnorm = 0.0, theta = 0.0;
        std::vector<std::vector<double>> locked;
        out.values.clear();
        out.vectors.clear();
        out.residuals.clear();
        for (int idx = 0; idx < std::min(want, k); ++idx) {
            ritz(idx, u, au);
            theta = ev.values[static_cast<std::size_t>(idx)];
            r = au;
            axpy(-theta, u, r);
            rnorm = norm(r);
            out.values.push_back(theta);
            out.vectors.push_back(u);
            out.residuals.push_back(rnorm);
            if (rnorm < in.residual_tolerance) {
                ++conv;
                locked.push_back(u);
                continue;
            }
            break;
        }
        res.iterations = it;
        NuclearSolverStep step;
        step.iteration = it;
        step.lowest = ev.values.front();
        step.change = conv < want ? rnorm : 0.0;
        step.converged = conv;
        report_progress(JobStage::NuclearEigen, it, ev.values.front(), step.change);
        report_progress_text(strprintf_cut(1024, "%s iteration %d · %d of %d levels converged · residual %.1e E_h",
                                 jacobi_davidson ? "Jacobi-Davidson" : "Davidson", it, conv, want, step.change));
        auto finish_step = [&](const LinearStats* ls) {
            if (ls) {
                step.linear_iterations = ls->iterations;
                step.linear_residual = ls->residual;
            }
            step.seconds = sv.elapsed();
            res.history.push_back(step);
            sv.step_line(step, k);
        };
        if (conv >= want) {
            res.converged = true;
            finish_step(nullptr);
            break;
        }
        if (k >= static_cast<int>(n)) {
            finish_step(nullptr);
            break;
        }
        // correction vector for the target pair (theta, u, r); the direct preconditioner with the
        // signed diagonal D - theta, as the original's transform2 and ILUprecondfordavidson
        Preconditioner m;
        m.setup(a, sv.pc, theta, false);
        t.assign(n, 0.0);
        LinearStats inner;
        bool have_inner = false;
        // the shift of the inner solves: the target 0 (below the spectrum of H, so that they steer
        // towards the lowest remaining level) while the residual is large, the Ritz value theta
        // once ||r|| < 0.01 theta (Fokkema, Sleijpen and van der Vorst, SIAM J. Sci. Comput. 20,
        // 94 (1998)); from a random start with theta far up in the spectrum, accurate solves with
        // theta converge to an excited level instead
        const double sigma = rnorm < 1e-2 * std::fabs(theta) ? theta : 0.0;
        if (!jacobi_davidson) {
            if (in.davidson_inner_iterations > 0) {
                std::vector<double> rhs = r;
                scale(rhs, -1.0);
                inner = sv.solve_shifted(sigma, {}, rhs, t, in.linear_tolerance, in.davidson_inner_iterations, it);
                have_inner = true;
                if (!(norm(t) > 0.0)) {
                    m.apply(r, t);
                    scale(t, -1.0);
                }
            } else {
                m.apply(r, t);
                scale(t, -1.0);
            }
        } else {
            std::vector<double> y, rh;
            m.apply(u, y);
            m.apply(r, rh);
            const double uy = dot(u, y);
            const double mu = std::fabs(uy) > 0.0 ? dot(u, rh) / uy : 0.0;
            for_chunks(n, [&](std::size_t lo, std::size_t hi, std::size_t) {
                for (std::size_t i = lo; i < hi; ++i) t[i] = -(rh[i] - mu * y[i]);
            });
            if (in.jd_inner_iterations > 0) {
                std::vector<const std::vector<double>*> Q;
                for (const auto& q : locked) Q.push_back(&q);
                Q.push_back(&u);
                auto project = [&Q](std::vector<double>& x) {
                    for (const std::vector<double>* q : Q) axpy(-dot(x, *q), *q, x);
                };
                project(t);
                // rhs = -r - A t with A = (I - QQ^T)(H - sigma)(I - QQ^T)
                std::vector<double> rhs = r, at;
                scale(rhs, -1.0);
                sv.H(t, at);
                axpy(-sigma, t, at);
                project(at);
                axpy(-1.0, at, rhs);
                project(rhs);
                std::vector<double> d;
                inner = sv.solve_shifted(sigma, Q, rhs, d, in.linear_tolerance, in.jd_inner_iterations, it);
                have_inner = true;
                axpy(1.0, d, t);
                project(t);
            }
        }
        finish_step(have_inner ? &inner : nullptr);
        // restart: keep the lowest Ritz vectors
        if (k + 1 > maxdim) {
            std::vector<std::vector<double>> V2, AV2;
            for (int idx = 0; idx < keep; ++idx) {
                std::vector<double> x, ax;
                ritz(idx, x, ax);
                V2.push_back(std::move(x));
                AV2.push_back(std::move(ax));
            }
            V.swap(V2);
            AV.swap(AV2);
        }
        orthogonalize(t, V);
        double nt = norm(t);
        if (!(nt >= 1e-12)) {
            // stagnation: add the residual instead
            t = r;
            orthogonalize(t, V);
            nt = norm(t);
            if (nt < 1e-14) break;
        }
        scale(t, 1.0 / nt);
        std::vector<double> ht;
        sv.H(t, ht);
        V.push_back(t);
        AV.push_back(ht);
    }
    // the residuals of the final vectors (all wanted pairs)
    if (static_cast<int>(out.values.size()) < want) {
        const int k = static_cast<int>(V.size());
        Matrix G(static_cast<std::size_t>(k), static_cast<std::size_t>(k));
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) G(static_cast<std::size_t>(i), static_cast<std::size_t>(j)) = dot(V[static_cast<std::size_t>(i)], AV[static_cast<std::size_t>(j)]);
        const EigenResult ev = symmetric_eigen(G);
        out.values.clear();
        const int nk = std::min(want, k);
        out.vectors = combine(V, k, nk, [&](int q, int idx) {
            return ev.vectors(static_cast<std::size_t>(q), static_cast<std::size_t>(idx));
        });
        for (int idx = 0; idx < nk; ++idx) out.values.push_back(ev.values[static_cast<std::size_t>(idx)]);
        out.residuals = residuals_of(sv, out.values, out.vectors);
    }
    return out;
}

// Orthonormalise the columns in order (modified Gram-Schmidt, twice); a column that vanishes is
// replaced by a random vector.
void orthonormalize(std::vector<std::vector<double>>& X, unsigned seed) {
    for (std::size_t k = 0; k < X.size(); ++k) {
        for (int pass = 0; pass < 2; ++pass)
            for (std::size_t q = 0; q < k; ++q) axpy(-dot(X[k], X[q]), X[q], X[k]);
        double nk = norm(X[k]);
        if (!(nk > 1e-12)) {
            X[k] = start_vector(X[k].size(), seed + static_cast<unsigned>(k));
            for (int pass = 0; pass < 2; ++pass)
                for (std::size_t q = 0; q < k; ++q) axpy(-dot(X[k], X[q]), X[q], X[k]);
            nk = norm(X[k]);
        }
        scale(X[k], 1.0 / nk);
    }
}

// 21.0: inverse iteration (original: invpower): x <- H^-1 x / ||H^-1 x||, the Rayleigh quotient
// theta = x^T H x, until ||H x - theta x|| is below the tolerance; converges to the lowest level
// with the factor E1/E2 per step. For several levels, inverse subspace iteration: a block of
// p = levels + guard vectors (guard: max(2, levels/2)), each solved with H, orthonormalised and
// rotated to the Ritz vectors of H in their span (Rayleigh-Ritz); level k converges with the
// factor E_k/E_(p+1). Converged leading vectors are no longer solved for.
Eigenpairs inverse_power(Solver& sv) {
    const NuclearMotionInput& in = sv.in;
    NuclearMotionResult& res = sv.res;
    const std::size_t n = sv.n();
    const int want = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(in.levels), n));
    const int p = want == 1 ? 1 : static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(want + std::max(2, want / 2)), n));
    std::vector<std::vector<double>> X(static_cast<std::size_t>(p)), HX(static_cast<std::size_t>(p));
    X[0] = first_vector(sv, want, 0.0);
    for (int k = 1; k < p; ++k) X[static_cast<std::size_t>(k)] = start_vector(n, 100u + static_cast<unsigned>(k));
    orthonormalize(X, 300u);
    int nl = 0;  // converged (locked) leading vectors
    std::vector<double> theta(static_cast<std::size_t>(p), 0.0), resid(static_cast<std::size_t>(p), 0.0);
    std::vector<double> prev_theta;
    Eigenpairs out;
    for (int it = 1; it <= in.max_iterations; ++it) {
        check_cancelled();
        std::vector<std::vector<double>> Y(static_cast<std::size_t>(p));
        int lin_its = 0;
        double lin_res = 0.0;
        for (int k = 0; k < p; ++k) {
            if (k < nl) {
                Y[static_cast<std::size_t>(k)] = X[static_cast<std::size_t>(k)];
                continue;
            }
            const LinearStats ls = sv.solve_h(X[static_cast<std::size_t>(k)], Y[static_cast<std::size_t>(k)], it);
            lin_its += ls.iterations;
            lin_res = std::max(lin_res, ls.residual);
        }
        orthonormalize(Y, 500u + static_cast<unsigned>(it));
        std::vector<std::vector<double>> HY(static_cast<std::size_t>(p));
        for (int k = 0; k < p; ++k) sv.H(Y[static_cast<std::size_t>(k)], HY[static_cast<std::size_t>(k)]);
        if (p == 1) {
            X[0] = Y[0];
            HX[0] = HY[0];
            theta[0] = dot(X[0], HX[0]);
        } else {
            Matrix G(static_cast<std::size_t>(p), static_cast<std::size_t>(p));
            for (int i = 0; i < p; ++i)
                for (int j = i; j < p; ++j) {
                    const double s = dot(Y[static_cast<std::size_t>(i)], HY[static_cast<std::size_t>(j)]);
                    G(static_cast<std::size_t>(i), static_cast<std::size_t>(j)) = s;
                    G(static_cast<std::size_t>(j), static_cast<std::size_t>(i)) = s;
                }
            const EigenResult ev = symmetric_eigen(G);
            for (int k = 0; k < p; ++k) {
                std::vector<double> x(n, 0.0), hx(n, 0.0);
                for (int q = 0; q < p; ++q) {
                    const double c = ev.vectors(static_cast<std::size_t>(q), static_cast<std::size_t>(k));
                    axpy(c, Y[static_cast<std::size_t>(q)], x);
                    axpy(c, HY[static_cast<std::size_t>(q)], hx);
                }
                X[static_cast<std::size_t>(k)] = std::move(x);
                HX[static_cast<std::size_t>(k)] = std::move(hx);
                theta[static_cast<std::size_t>(k)] = ev.values[static_cast<std::size_t>(k)];
            }
        }
        for (int k = 0; k < want; ++k) {
            std::vector<double> r = HX[static_cast<std::size_t>(k)];
            axpy(-theta[static_cast<std::size_t>(k)], X[static_cast<std::size_t>(k)], r);
            resid[static_cast<std::size_t>(k)] = norm(r);
        }
        while (nl < want && resid[static_cast<std::size_t>(nl)] < in.residual_tolerance) ++nl;
        res.iterations = it;
        NuclearSolverStep step;
        step.iteration = it;
        step.lowest = theta[0];
        step.change = nl < want ? resid[static_cast<std::size_t>(nl)] : 0.0;
        step.converged = nl;
        step.level = want == 1 ? 1 : 0;
        step.linear_iterations = lin_its;
        step.linear_residual = lin_res;
        step.seconds = sv.elapsed();
        res.history.push_back(step);
        sv.step_line(step, lin_its);
        report_progress(JobStage::NuclearEigen, it, theta[0], step.change);
        report_progress_text(strprintf_cut(1024, "Inverse iteration %d · %d of %d levels converged · residual %.1e E_h · %d linear-solver iterations",
                                 it, nl, want, step.change, lin_its));
        if (nl >= want) {
            res.converged = true;
            break;
        }
    }
    for (int k = 0; k < want; ++k) {
        out.values.push_back(theta[static_cast<std::size_t>(k)]);
        out.vectors.push_back(X[static_cast<std::size_t>(k)]);
        out.residuals.push_back(resid[static_cast<std::size_t>(k)]);
    }
    return out;
}

// 21.0: Rayleigh-quotient iteration (original: RQiteration): (H - theta) y = x with the Rayleigh
// quotient theta = x^T H x as the shift, x <- y/||y||; cubic convergence to the level nearest to
// theta. The levels one after the other, on the complement of the converged ones (deflation);
// each from inverse-iteration steps (H y = x) until ||H x - theta x|| < 0.01 theta, so that the
// shift is near the lowest remaining level (from the Gaussian start vector, the first level
// directly). The levels are sorted at the end. With conjugate gradients or the Chebyshev
// iteration the shift is theta - ||r|| (see below).
Eigenpairs rayleigh_quotient(Solver& sv) {
    const NuclearMotionInput& in = sv.in;
    NuclearMotionResult& res = sv.res;
    const std::size_t n = sv.n();
    const int want = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(in.levels), n));
    std::vector<std::vector<double>> locked;
    std::vector<double> values, residuals;
    int it_total = 0;
    bool all_converged = true;
    // conjugate gradients and the Chebyshev iteration need a positive definite matrix: the shift
    // theta - ||r||, below the level when ||r|| is below its gap (Kato-Temple: theta - E <=
    // ||r||^2 / gap), so that (H - shift) is positive definite on the complement of the converged
    // levels; quadratic instead of cubic convergence. MINRES and BiCG: the shift theta.
    const bool spd = sv.lin == Linear::Pcg || sv.lin == Linear::Chebyshev;
    for (int lev = 0; lev < want; ++lev) {
        std::vector<double> x = (lev == 0 && !sv.guess.empty()) ? sv.guess : start_vector(n, 20u + static_cast<unsigned>(lev));
        orthogonalize(x, locked);
        scale(x, 1.0 / norm(x));
        std::vector<double> hx, r, y;
        sv.H(x, hx);
        double theta = dot(x, hx);
        r = hx;
        axpy(-theta, x, r);
        double rho = norm(r);
        bool rqi = lev == 0 && !sv.guess.empty();
        int warm = 0, rejected = 0;
        bool converged = rho < in.residual_tolerance;
        auto inverse_step = [&](const std::vector<double>& from, std::vector<double>& out) {
            const LinearStats st = sv.solve_h(from, out, it_total);
            orthogonalize(out, locked);
            return st;
        };
        for (int it = 1; it <= in.max_iterations && !converged; ++it) {
            check_cancelled();
            ++it_total;
            LinearStats ls;
            const bool shifted = rqi && rejected < 2;
            if (!shifted) {
                ls = inverse_step(x, y);
                ++warm;
            } else {
                std::vector<const std::vector<double>*> Q;
                for (const auto& q : locked) Q.push_back(&q);
                // stop at the rounding level 100 eps ||H|| ||y|| as well: near convergence the system is
                // singular to machine precision and ||y|| ~ 1/|E - shift|
                ls = sv.solve_shifted(spd ? theta - rho : theta, Q, x, y, in.linear_tolerance, in.max_linear_iterations, it_total,
                                      100.0 * std::numeric_limits<double>::epsilon() * sv.h_norm);
            }
            double ny = norm(y);
            if (!(ny > 0.0) || !std::isfinite(ny)) {
                // the shifted solve gave nothing (a breakdown at its first step): an inverse-iteration step
                ls = inverse_step(x, y);
                ny = norm(y);
            }
            std::vector<double> xn = y, hxn;
            scale(xn, 1.0 / ny);
            sv.H(xn, hxn);
            double theta_n = dot(xn, hxn);
            std::vector<double> rn = hxn;
            axpy(-theta_n, xn, rn);
            double rho_n = norm(rn);
            if (shifted && !(rho_n < rho)) {
                // safeguard: a shifted step that does not lower the residual (an inaccurate solve of
                // the nearly singular system, e.g. by the Chebyshev iteration) is replaced by an
                // inverse-iteration step from the previous vector; after two, the level is finished
                // by inverse iteration
                ++rejected;
                ls = inverse_step(x, y);
                xn = y;
                scale(xn, 1.0 / norm(xn));
                sv.H(xn, hxn);
                theta_n = dot(xn, hxn);
                rn = hxn;
                axpy(-theta_n, xn, rn);
                rho_n = norm(rn);
                if (rejected == 2)
                    res.notes.push_back(strprintf_cut(1024, "Rayleigh-quotient iteration, level %d: the shifted solves stopped lowering the residual; "
                                            "finished by inverse iteration",
                                            lev + 1));
            }
            x = std::move(xn);
            hx = std::move(hxn);
            theta = theta_n;
            r = std::move(rn);
            rho = rho_n;
            converged = rho < in.residual_tolerance;
            if (!rqi && (rho < 1e-2 * theta || warm >= 50)) rqi = true;
            NuclearSolverStep step;
            step.iteration = it_total;
            step.lowest = theta;
            step.change = rho;
            step.converged = lev + (converged ? 1 : 0);
            step.level = lev + 1;
            step.linear_iterations = ls.iterations;
            step.linear_residual = ls.residual;
            step.seconds = sv.elapsed();
            res.history.push_back(step);
            sv.step_line(step, ls.iterations);
            report_progress(JobStage::NuclearEigen, it_total, theta, rho);
            report_progress_text(strprintf_cut(1024, "Rayleigh-quotient iteration %d · level %d of %d · %s · E = %.6f cm-1 · residual %.1e E_h",
                                     it_total, lev + 1, want, shifted ? "shifted" : "inverse step", theta * kHartreeToCm, rho));
        }
        if (!converged) all_converged = false;
        locked.push_back(x);
        values.push_back(theta);
        residuals.push_back(rho);
    }
    res.iterations = it_total;
    res.converged = all_converged;
    // 28.0 (R-19): a final Rayleigh-Ritz step over the vectors of all levels: H in the space they
    // span, its eigenvalues and the rotated vectors. Levels found one after the other on the
    // complement of the previous ones can be left as mixtures of nearly degenerate pairs (27.0: 40
    // levels of the example grid, pairs off by up to 0.26 cm-1 and levels by up to 14 cm-1); the
    // Ritz pairs of the whole space are the best approximations it contains. The levels are then
    // judged by the residuals of the Ritz vectors.
    if (locked.size() > 1) {
        report_progress_text("Rayleigh-quotient iteration: Rayleigh-Ritz step over the levels");
        orthonormalize(locked, 40u);
        const std::size_t k = locked.size();
        std::vector<std::vector<double>> hl(k);
        for (std::size_t i = 0; i < k; ++i) {
            check_cancelled();
            sv.H(locked[i], hl[i]);
        }
        Matrix G(k, k);
        for (std::size_t i = 0; i < k; ++i)
            for (std::size_t j = i; j < k; ++j) {
                const double g = 0.5 * (dot(locked[i], hl[j]) + dot(locked[j], hl[i]));
                G(i, j) = g;
                G(j, i) = g;
            }
        const EigenResult ev = symmetric_eigen(G);
        std::vector<std::vector<double>> x(k, std::vector<double>(n, 0.0)), hx(k, std::vector<double>(n, 0.0));
        for (std::size_t c = 0; c < k; ++c)
            for (std::size_t q = 0; q < k; ++q) {
                axpy(ev.vectors(q, c), locked[q], x[c]);
                axpy(ev.vectors(q, c), hl[q], hx[c]);
            }
        bool converged = true;
        for (std::size_t c = 0; c < k; ++c) {
            values[c] = ev.values[c];
            std::vector<double> r = hx[c];
            axpy(-values[c], x[c], r);
            residuals[c] = norm(r);
            if (!(residuals[c] < in.residual_tolerance)) converged = false;
        }
        locked = std::move(x);
        res.converged = converged;
        if (converged && !all_converged)
            res.notes.push_back("Rayleigh-quotient iteration: the final Rayleigh-Ritz step over all levels converged them");
    }
    // sorted by energy
    std::vector<std::size_t> order(values.size());
    for (std::size_t k = 0; k < order.size(); ++k) order[k] = k;
    std::sort(order.begin(), order.end(), [&](std::size_t p, std::size_t q) { return values[p] < values[q]; });
    bool reordered = false;
    Eigenpairs out;
    for (std::size_t k = 0; k < order.size(); ++k) {
        if (order[k] != k) reordered = true;
        out.values.push_back(values[order[k]]);
        out.vectors.push_back(std::move(locked[order[k]]));
        out.residuals.push_back(residuals[order[k]]);
    }
    if (reordered) res.notes.push_back("Rayleigh-quotient iteration found the levels out of order; they are sorted");
    return out;
}

Eigenpairs dense(Solver& sv) {
    const Csr& a = sv.a;
    const NuclearMotionInput& in = sv.in;
    NuclearMotionResult& res = sv.res;
    const std::size_t n = a.n;
    if (n > 4000) throw std::invalid_argument(strprintf_cut(1024, "dense diagonalisation is limited to 4000 basis functions (here %zu)", n));
    Matrix h(n, n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t p = a.row[i]; p < a.row[i + 1]; ++p) h(i, static_cast<std::size_t>(a.col[p])) = a.val[p];
    report_progress_text(strprintf_cut(1024, "Dense diagonalisation of the %zu x %zu Hamiltonian", n, n));
    // 28.0 (R-19): cancellable (27.0: 117 s for 2304 functions on one thread without a way out)
    const EigenResult e = symmetric_eigen_cancellable(h);
    Eigenpairs out;
    const std::size_t want = std::min<std::size_t>(static_cast<std::size_t>(in.levels), n);
    for (std::size_t k = 0; k < want; ++k) {
        out.values.push_back(e.values[k]);
        std::vector<double> v(n);
        for (std::size_t i = 0; i < n; ++i) v[i] = e.vectors(i, k);
        out.vectors.push_back(std::move(v));
    }
    out.residuals = residuals_of(sv, out.values, out.vectors);
    res.iterations = 1;
    res.converged = true;
    return out;
}

// 21.0: the Gaussian start vector of the thesis's Algorithm 5 (the original's psikiind): at every
// grid point the bond lengths r1, r2 and the angle a of the bond coordinates (step 1), the product
// f(r1) f(r2) f(a) of Gaussians (steps 2, 3) and the normalisation (step 4).
//   sigma (Eq. 6.36): the standard deviation of the harmonic ground state of a bond and of the
//     angle, sigma^2 = (G/k)^1/2 / 2, with the curvature k of the surface at its minimum and
//     Wilson's G (G_r = 1/m(H) + 1/m(O); G_a = 2/(m(H) r^2) + (2 - 2 cos a)/(m(O) r^2)).
//   mu: the vibrationally averaged values, as the thesis prescribes, estimated from the minimum
//     by the first-order shift of a cubic oscillator, <x - x_e> = -f3 sigma^2/(2 k) (f3 the third
//     derivative); for H2(16)O 1.844 bohr, the original program's averaged 1.8437 bohr.
//   f: the amplitude whose square has the standard deviation sigma, exp(-(x - mu)^2/(4 sigma^2)),
//     i.e. the normal distribution of Eq. 6.33 with the width 2^1/2 sigma (with the width sigma
//     itself the vector is too narrow: overlap 0.89 instead of 0.98-0.99 with the ground state).
// The DVR coefficient of the function is c = s w^1/2 f at the point (s the sign of the DVR
// function, w its weight); the original alternated the sign from point to point instead. For
// J > 0 the K blocks are combined by the lowest eigenvector of H in their span (Rayleigh-Ritz).
std::vector<double> gaussian_start_vector(const Problem& p, const IsotopologueData& iso, const NuclearMotionInput& in,
                                          Solver& sv, NuclearMotionResult& res) {
    const double rq = iso.rmin, aq = iso.amin * kPi / 180.0;
    auto V = [&](double r1, double r2, double a) { return cvrqd_potential(in.isotopologue, r1, r2, std::cos(a)); };
    // second derivatives (h = 1e-3) and third derivatives (h = 1e-2) along a bond and the angle
    const double h = 1e-3, h3 = 1e-2;
    const double v0 = V(rq, rq, aq);
    const double kr = (V(rq + h, rq, aq) - 2.0 * v0 + V(rq - h, rq, aq)) / (h * h);
    const double ka = (V(rq, rq, aq + h) - 2.0 * v0 + V(rq, rq, aq - h)) / (h * h);
    const double fr = (V(rq + 2 * h3, rq, aq) - 2.0 * V(rq + h3, rq, aq) + 2.0 * V(rq - h3, rq, aq) - V(rq - 2 * h3, rq, aq)) /
                      (2.0 * h3 * h3 * h3);
    const double fa = (V(rq, rq, aq + 2 * h3) - 2.0 * V(rq, rq, aq + h3) + 2.0 * V(rq, rq, aq - h3) - V(rq, rq, aq - 2 * h3)) /
                      (2.0 * h3 * h3 * h3);
    const double mh = iso.hydrogen * kAmuToMe, mo = iso.oxygen * kAmuToMe;
    const double gr = 1.0 / mh + 1.0 / mo;
    const double ga = 2.0 / (mh * rq * rq) + (2.0 - 2.0 * std::cos(aq)) / (mo * rq * rq);
    const double sr = std::sqrt(0.5 * std::sqrt(gr / kr)), sa = std::sqrt(0.5 * std::sqrt(ga / ka));
    const double re = rq - fr * sr * sr / (2.0 * kr), ae = aq - fa * sa * sa / (2.0 * ka);
    res.start_mu[0] = res.start_mu[1] = re;
    res.start_mu[2] = ae;
    res.start_sigma[0] = res.start_sigma[1] = sr;
    res.start_sigma[2] = sa;
    std::vector<std::vector<double>> blocks;
    for (int b = 0; b < p.nb; ++b) {
        std::vector<double> g(p.n, 0.0);
        const LegendreDvr& leg = p.leg[static_cast<std::size_t>(b)];
        for (int i = 0; i < p.ns; ++i)
            for (int j = 0; j < p.ns; ++j)
                for (int l = 0; l < p.np; ++l) {
                    double r1, r2, cb;
                    p.coords.to_bond(p.R[static_cast<std::size_t>(i)], p.R[static_cast<std::size_t>(j)], leg.q[static_cast<std::size_t>(l)], r1, r2, cb);
                    const double a = std::acos(std::max(-1.0, std::min(1.0, cb)));
                    const double f = std::exp(-0.25 * ((r1 - re) * (r1 - re) + (r2 - re) * (r2 - re)) / (sr * sr)) *
                                     std::exp(-0.25 * (a - ae) * (a - ae) / (sa * sa));
                    const double s = p.sr[static_cast<std::size_t>(i)] * p.sr[static_cast<std::size_t>(j)] * leg.s[static_cast<std::size_t>(l)];
                    const double w = p.wr[static_cast<std::size_t>(i)] * p.wr[static_cast<std::size_t>(j)] * leg.w[static_cast<std::size_t>(l)];
                    g[p.index(b, i, j, l)] = s * std::sqrt(w) * f;
                }
        const double ng = norm(g);
        if (ng > 0.0) {
            scale(g, 1.0 / ng);
            blocks.push_back(std::move(g));
        }
    }
    if (blocks.empty()) throw std::runtime_error("the Gaussian start vector vanishes on the grid");
    std::vector<double> q;
    if (blocks.size() == 1) {
        q = std::move(blocks[0]);
    } else {
        const std::size_t m = blocks.size();
        std::vector<std::vector<double>> hb(m);
        for (std::size_t k = 0; k < m; ++k) sv.H(blocks[k], hb[k]);
        Matrix G(m, m);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < m; ++j) G(i, j) = 0.5 * (dot(blocks[i], hb[j]) + dot(blocks[j], hb[i]));
        const EigenResult ev = symmetric_eigen(G);
        q.assign(p.n, 0.0);
        for (std::size_t k = 0; k < m; ++k) axpy(ev.vectors(k, 0), blocks[k], q);
        scale(q, 1.0 / norm(q));
    }
    std::vector<double> hq;
    sv.H(q, hq);
    res.start_rayleigh = dot(q, hq);
    return q;
}

// 21.0: the cuts and densities of an eigenvector (WavefunctionPlot).
WavefunctionPlot wavefunction_plot(const Problem& p, const std::vector<double>& x) {
    WavefunctionPlot w;
    const int ns = p.ns, np = p.np;
    auto psi = [&](int b, int i, int j, int l) {
        const LegendreDvr& leg = p.leg[static_cast<std::size_t>(b)];
        const double s = p.sr[static_cast<std::size_t>(i)] * p.sr[static_cast<std::size_t>(j)] * leg.s[static_cast<std::size_t>(l)];
        const double wt = p.wr[static_cast<std::size_t>(i)] * p.wr[static_cast<std::size_t>(j)] * leg.w[static_cast<std::size_t>(l)];
        return x[p.index(b, i, j, l)] * s / std::sqrt(wt);
    };
    double best = -1.0, top = 1.0;
    for (int b = 0; b < p.nb; ++b)
        for (int i = 0; i < ns; ++i)
            for (int j = 0; j < ns; ++j)
                for (int l = 0; l < np; ++l) {
                    const double v = psi(b, i, j, l);
                    if (std::fabs(v) > best) {
                        best = std::fabs(v);
                        top = v;
                        w.block = b;
                        w.i = i;
                        w.j = j;
                        w.l = l;
                    }
                }
    if (!(best > 0.0)) return w;
    const std::size_t uns = static_cast<std::size_t>(ns), unp = static_cast<std::size_t>(np);
    w.psi_r1r2.resize(uns * uns);
    w.psi_r1t.resize(uns * unp);
    w.psi_r2t.resize(uns * unp);
    w.rho_r1r2.assign(uns * uns, 0.0f);
    w.rho_r1t.assign(uns * unp, 0.0f);
    w.rho_r2t.assign(uns * unp, 0.0f);
    for (int i = 0; i < ns; ++i)
        for (int j = 0; j < ns; ++j) w.psi_r1r2[static_cast<std::size_t>(i) * uns + static_cast<std::size_t>(j)] = static_cast<float>(psi(w.block, i, j, w.l) / top);
    for (int i = 0; i < ns; ++i)
        for (int l = 0; l < np; ++l) {
            w.psi_r1t[static_cast<std::size_t>(i) * unp + static_cast<std::size_t>(l)] = static_cast<float>(psi(w.block, i, w.j, l) / top);
            w.psi_r2t[static_cast<std::size_t>(i) * unp + static_cast<std::size_t>(l)] = static_cast<float>(psi(w.block, w.i, i, l) / top);
        }
    // densities: |c|^2 / (weights); theta weights w(cos) / sin(theta)
    std::vector<double> d12(uns * uns, 0.0), d1t(uns * unp, 0.0), d2t(uns * unp, 0.0);
    for (int b = 0; b < p.nb; ++b) {
        const LegendreDvr& leg = p.leg[static_cast<std::size_t>(b)];
        for (int i = 0; i < ns; ++i)
            for (int j = 0; j < ns; ++j)
                for (int l = 0; l < np; ++l) {
                    const double c = x[p.index(b, i, j, l)];
                    const double c2 = c * c;
                    d12[static_cast<std::size_t>(i) * uns + static_cast<std::size_t>(j)] += c2;
                    if (b != w.block) continue;
                    const double ql = leg.q[static_cast<std::size_t>(l)];
                    const double wt = leg.w[static_cast<std::size_t>(l)] / std::sqrt(std::max(1e-300, 1.0 - ql * ql));
                    d1t[static_cast<std::size_t>(i) * unp + static_cast<std::size_t>(l)] += c2 / wt;
                    d2t[static_cast<std::size_t>(j) * unp + static_cast<std::size_t>(l)] += c2 / wt;
                }
    }
    for (int i = 0; i < ns; ++i) {
        const double wi = p.wr[static_cast<std::size_t>(i)];
        for (int j = 0; j < ns; ++j)
            w.rho_r1r2[static_cast<std::size_t>(i) * uns + static_cast<std::size_t>(j)] =
                static_cast<float>(d12[static_cast<std::size_t>(i) * uns + static_cast<std::size_t>(j)] / (wi * p.wr[static_cast<std::size_t>(j)]));
        for (int l = 0; l < np; ++l) {
            w.rho_r1t[static_cast<std::size_t>(i) * unp + static_cast<std::size_t>(l)] = static_cast<float>(d1t[static_cast<std::size_t>(i) * unp + static_cast<std::size_t>(l)] / wi);
            w.rho_r2t[static_cast<std::size_t>(i) * unp + static_cast<std::size_t>(l)] = static_cast<float>(d2t[static_cast<std::size_t>(i) * unp + static_cast<std::size_t>(l)] / wi);
        }
    }
    return w;
}

// 23.0: the levels in parallel (each level on one thread: the same numbers as one after the other).
void expectation_values(const Problem& p, const Eigenpairs& e, NuclearMotionResult& res, bool moments) {
    const bool vectors = !e.vectors.empty();
    const std::size_t count = e.values.size();
    res.levels.assign(count, NuclearLevel{});
    const int threads = vectors ? static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(tl_threads), count)) : 1;
    std::atomic<std::size_t> next{0};
    run_parallel(std::max(1, threads), [&](int) {
    for (std::size_t k = next++; k < count; k = next++) {
        check_cancelled();
        NuclearLevel& lv = res.levels[k];
        lv.energy = e.values[k];
        lv.residual = k < e.residuals.size() ? e.residuals[k] : std::numeric_limits<double>::quiet_NaN();
        if (!vectors) continue;
        const std::vector<double>& x = e.vectors[k];
        double nrm = 0.0;
        for (double c : x) nrm += c * c;
        lv.k_weights.assign(static_cast<std::size_t>(p.nb), 0.0);
        double s1[6] = {0, 0, 0, 0, 0, 0}, s2[6] = {0, 0, 0, 0, 0, 0}, th = 0.0, ct = 0.0;
        double ss = 0.0, ss2 = 0.0, aa = 0.0, aa2 = 0.0, th2 = 0.0;  // 28.0 (R-20): the spreads
        for (int b = 0; b < p.nb; ++b)
            for (int i = 0; i < p.ns; ++i)
                for (int j = 0; j < p.ns; ++j)
                    for (int l = 0; l < p.np; ++l) {
                        const double w = x[p.index(b, i, j, l)] * x[p.index(b, i, j, l)] / nrm;
                        lv.k_weights[static_cast<std::size_t>(b)] += w;
                        if (!moments) continue;
                        double r1, r2, cb;
                        p.coords.to_bond(p.R[static_cast<std::size_t>(i)], p.R[static_cast<std::size_t>(j)],
                                         p.leg[static_cast<std::size_t>(b)].q[static_cast<std::size_t>(l)], r1, r2, cb);
                        cb = std::max(-1.0, std::min(1.0, cb));
                        const double a1[6] = {r1, r1 * r1, r1 * r1 * r1, 1.0 / r1, 1.0 / (r1 * r1), 1.0 / (r1 * r1 * r1)};
                        const double a2[6] = {r2, r2 * r2, r2 * r2 * r2, 1.0 / r2, 1.0 / (r2 * r2), 1.0 / (r2 * r2 * r2)};
                        for (int q = 0; q < 6; ++q) {
                            s1[q] += w * a1[q];
                            s2[q] += w * a2[q];
                        }
                        const double angle = std::acos(cb);
                        th += w * angle;
                        th2 += w * angle * angle;
                        ct += w * cb;
                        const double s = (r1 + r2) / std::sqrt(2.0), a = (r1 - r2) / std::sqrt(2.0);
                        ss += w * s;
                        ss2 += w * s * s;
                        aa += w * a;
                        aa2 += w * a * a;
                    }
        if (moments) {
            auto fill = [](const double* s, DistanceMoments& m) {
                m.mean = s[0];
                m.rms = std::sqrt(s[1]);
                m.cubic = std::cbrt(s[2]);
                m.inverse = 1.0 / s[3];
                m.inverse2 = 1.0 / std::sqrt(s[4]);
                m.inverse3 = 1.0 / std::cbrt(s[5]);
            };
            fill(s1, lv.r1);
            fill(s2, lv.r2);
            lv.theta = th;
            lv.cos_theta = ct;
            lv.var_s = std::max(0.0, ss2 - ss * ss);
            lv.var_a = std::max(0.0, aa2 - aa * aa);
            lv.var_theta = std::max(0.0, th2 - th * th);
            if (p.coords.radau && p.nb == 1) {
                double ex = 0.0;
                for (int i = 0; i < p.ns; ++i)
                    for (int j = 0; j < p.ns; ++j)
                        for (int l = 0; l < p.np; ++l) ex += x[p.index(0, i, j, l)] * x[p.index(0, j, i, l)];
                lv.exchange = ex / nrm;
            }
        }
        // 22.0: the pictures of every level (21.0: the first 60) up to 8 million numbers in all
        // (32 MB; all 500 levels up to ns1 = np = 50, fewer only for larger grids)
        const std::size_t per_level = 2 * static_cast<std::size_t>(p.ns) * static_cast<std::size_t>(p.ns) +
                                      4 * static_cast<std::size_t>(p.ns) * static_cast<std::size_t>(p.np);
        if (k < 60 || (k + 1) * per_level <= 8000000) lv.plot = wavefunction_plot(p, x);
    }
    });
}

std::string solver_description(const NuclearMotionInput& in) {
    const std::string pc = in.preconditioner == "ilu" ? "ILU (symmetric Gauss-Seidel factors)"
                           : in.preconditioner == "jacobi" ? "Jacobi (diagonal)"
                                                           : "none";
    const std::string lin = in.linear_solver == "minres" ? "MINRES"
                            : in.linear_solver == "chebyshev" ? "Chebyshev iteration"
                            : in.linear_solver == "bicg" ? "BiCG"
                                                         : "preconditioned conjugate gradients";
    if (in.eigensolver == "lanczos")
        return "shift-invert Lanczos with full reorthogonalisation; H x = q by " + lin + ", preconditioner " + pc;
    if (in.eigensolver == "jacobi-davidson")
        return strprintf_cut(1024, "Jacobi-Davidson; correction equation: the preconditioner (%s), then %d steps of %s on the projected equation",
                   pc.c_str(), in.jd_inner_iterations, lin.c_str());
    if (in.eigensolver == "davidson") {
        if (in.davidson_inner_iterations > 0)
            return strprintf_cut(1024, "Davidson; correction: %d steps of %s on (H - theta) t = -r, preconditioner %s", in.davidson_inner_iterations,
                       lin.c_str(), pc.c_str());
        return "Davidson; correction: the preconditioner " + pc + " of H - theta";
    }
    if (in.eigensolver == "inverse-power")
        return std::string(in.levels == 1 ? "inverse iteration" : "inverse subspace iteration with Rayleigh-Ritz") + "; H y = x by " +
               lin + ", preconditioner " + pc;
    if (in.eigensolver == "rayleigh-quotient")
        return "Rayleigh-quotient iteration with deflation; (H - theta) y = x by " + lin + ", preconditioner " + pc +
               " (of H - theta); inverse-iteration steps first";
    return "dense diagonalisation (Householder tridiagonalisation and implicit QL)";
}

// 20.0: the picture of the sparsity of rows and columns first ... first + span - 1 (see
// MatrixPicture); bins = min(span, max_bins).
MatrixPicture matrix_picture(const Csr& a, std::size_t first, std::size_t span, int max_bins) {
    MatrixPicture m;
    if (span == 0) return m;
    const int bins = static_cast<int>(std::min<std::size_t>(span, static_cast<std::size_t>(max_bins)));
    m.bins = bins;
    m.first = static_cast<long long>(first);
    m.span = static_cast<long long>(span);
    const std::size_t nb = static_cast<std::size_t>(bins);
    std::vector<unsigned> count(nb * nb, 0);
    std::vector<float> largest(nb * nb, 0.0f);
    auto bin = [&](std::size_t k) { return k * nb / span; };
    // 23.0: in parallel over the rows of bins (thread t: the rows of the bins [nb·t/T, nb·(t+1)/T),
    // which no other thread writes); the first row of bin B is ceil(B·span/nb)
    const int threads = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(vector_threads(span)), nb));
    auto first_row_of_bin = [&](std::size_t bb) { return (bb * span + nb - 1) / nb; };
    run_parallel(std::max(1, threads), [&](int t) {
        const std::size_t tt = static_cast<std::size_t>(std::max(1, threads));
        const std::size_t r0 = first_row_of_bin(nb * static_cast<std::size_t>(t) / tt);
        const std::size_t r1 = first_row_of_bin(nb * static_cast<std::size_t>(t + 1) / tt);
        for (std::size_t r = first + r0; r < first + r1; ++r) {
            const std::size_t br = bin(r - first);
            for (std::size_t p = a.row[r]; p < a.row[r + 1]; ++p) {
                const std::size_t c = static_cast<std::size_t>(a.col[p]);
                if (c < first || c >= first + span || a.val[p] == 0.0) continue;
                const std::size_t q = br * nb + bin(c - first);
                ++count[q];
                largest[q] = std::max(largest[q], static_cast<float>(std::fabs(a.val[p])));
            }
        }
    });
    // elements of each bin row/column: the k with bin(k) = b
    std::vector<std::size_t> width(nb, 0);
    for (std::size_t k = 0; k < span; ++k) ++width[bin(k)];
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (std::size_t q = 0; q < nb * nb; ++q)
        if (count[q] > 0) {
            const double l = std::log10(static_cast<double>(largest[q]));
            lo = std::min(lo, l);
            hi = std::max(hi, l);
        }
    if (!(hi >= lo)) lo = hi = 0.0;
    if (hi - lo < 1e-6) hi = lo + 1.0;
    m.log_min = lo;
    m.log_max = hi;
    m.density.assign(nb * nb, 0);
    m.magnitude.assign(nb * nb, 0);
    for (std::size_t i = 0; i < nb; ++i)
        for (std::size_t j = 0; j < nb; ++j) {
            const std::size_t q = i * nb + j;
            if (count[q] == 0) continue;
            const double frac = static_cast<double>(count[q]) / static_cast<double>(width[i] * width[j]);
            m.density[q] = static_cast<unsigned char>(std::max(1.0, std::min(255.0, std::round(255.0 * frac))));
            const double t = (std::log10(static_cast<double>(largest[q])) - lo) / (hi - lo);
            m.magnitude[q] = static_cast<unsigned char>(1 + std::lround(254.0 * std::max(0.0, std::min(1.0, t))));
        }
    return m;
}

}  // namespace

std::string isotopologue_name(CvrqdIsotopologue iso) { return isotopologue_data(iso).name; }

CvrqdIsotopologue isotopologue_from_name(const std::string& s) {
    std::string t;
    for (char c : s)
        if (c != '(' && c != ')' && c != ' ' && c != '_' && c != '-') t += static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    if (t == "H216O" || t == "H2O" || t == "1") return CvrqdIsotopologue::H2_16O;
    if (t == "H217O" || t == "2") return CvrqdIsotopologue::H2_17O;
    if (t == "D216O" || t == "D2O" || t == "3") return CvrqdIsotopologue::D2_16O;
    if (t == "H218O" || t == "4") return CvrqdIsotopologue::H2_18O;
    throw std::invalid_argument("isotopologue must be H2(16)O, H2(17)O, H2(18)O or D2(16)O");
}

std::string nuclear_vibrational_label(const NuclearAssignment& a) {
    return a.known ? strprintf_cut(1024, "(%d %d %d)", a.v1, a.v2, a.v3) : std::string();
}

std::string nuclear_rotational_label(const NuclearAssignment& a) {
    if (!a.known || a.Ka < 0 || a.Kc < 0) return "";
    if (a.Ka > 9 || a.Kc > 9) return strprintf_cut(1024, "%d_%d,%d", a.J, a.Ka, a.Kc);
    return strprintf_cut(1024, "%d_%d%d", a.J, a.Ka, a.Kc);
}

// 28.0 (review of 27.0, R-20): the assignment of the levels (see NuclearAssignment in the header).
//  - Vibration: q = (var / var(lowest level) - 1) / 2 along s = (r1 + r2)/sqrt(2), a = (r1 - r2)/sqrt(2)
//    and the angle; the polyad v1 + v3 = round(q_s + q_a) (local-mode mixing of v1 and v3 keeps the
//    sum), v2 = round(q_angle), v3 = round(q_a) (at most v1 + v3). J = 0: refined by the energy
//    order of the polyads and bending ladders and by the exchange symmetry (below).
//  - Rotation: a level of a planar molecule has the parity (-1)^Kc; the K block K = 0 ... J holds
//    the J + 1 levels with Kc = J (mod 2), the block K = 1 ... J the J levels with Kc = J + 1
//    (mod 2). The levels of one vibrational state in one block, in the order of increasing energy,
//    take the labels J_KaKc of that Kc parity in the order of increasing tau = Ka - Kc (the energy
//    order of an asymmetric top).
//  - Nuclear spin: the exchange of the two H (or D) nuclei multiplies the rovibrational function
//    by (-1)^(Ka + Kc + v3); H2O (all oxygen isotopes) ortho: Ka + Kc + v3 odd; D2O ortho: even.
void assign_nuclear_levels(NuclearMotionResult& res) {
    for (NuclearLevel& l : res.levels) l.assignment = NuclearAssignment{};
    if (res.levels.empty() || !res.has_vectors || !res.input.expectation_values) return;
    const NuclearLevel& g = res.levels.front();
    if (!(g.var_s > 0.0 && g.var_a > 0.0 && g.var_theta > 0.0)) return;
    const std::size_t n = res.levels.size();
    const int J = res.input.J;
    std::vector<double> qa(n);
    for (std::size_t k = 0; k < n; ++k) {
        NuclearLevel& l = res.levels[k];
        const double qs = 0.5 * (l.var_s / g.var_s - 1.0);
        qa[k] = 0.5 * (l.var_a / g.var_a - 1.0);
        const double qb = 0.5 * (l.var_theta / g.var_theta - 1.0);
        NuclearAssignment& a = l.assignment;
        a.known = true;
        a.J = J;
        const int polyad = std::max(0, static_cast<int>(std::lround(qs + qa[k])));
        a.v2 = std::max(0, static_cast<int>(std::lround(qb)));
        a.v3 = std::min(polyad, std::max(0, static_cast<int>(std::lround(qa[k]))));
        a.v1 = polyad - a.v3;
    }
    // J = 0: the vibrational labels are refined in turns, (b) then (a), until they no longer change:
    //  (a) the levels of one bending state v2, in the order of increasing energy, fill the polyads
    //      v1 + v3 = 0, 1, 2, ... (1, 2, 3, ... levels); within a polyad, the levels of exchange
    //      symmetry A1 take v3 = 0, 2, 4, ... and those of B2 v3 = 1, 3, 5, ... in energy order (Radau
    //      coordinates), else the levels take v3 = 0, 1, 2, ... in the order of increasing q_a;
    //  (b) the levels of one stretching state (v1, v3), in the order of increasing energy, are its
    //      bending ladder v2 = 0, 1, 2, ...
    // A run has every level below its highest one, so no member of a polyad or of a ladder is
    // missing below a present one. (The spreads alone give v1 + v3 and v2 too large from about
    // v1 + v3 = 3 and v2 = 5 on, where the stretch and the bend are strongly anharmonic.)
    if (J == 0) {
        for (int round = 0; round < 8; ++round) {
            std::vector<NuclearAssignment> before;
            for (const NuclearLevel& l : res.levels) before.push_back(l.assignment);
            // (b) the bending ladders
            std::vector<bool> seen(n, false);
            for (std::size_t k = 0; k < n; ++k) {
                if (seen[k]) continue;
                int v2 = 0;
                for (std::size_t m = k; m < n; ++m) {
                    NuclearAssignment& b = res.levels[m].assignment;
                    if (seen[m] || b.v1 != res.levels[k].assignment.v1 || b.v3 != res.levels[k].assignment.v3) continue;
                    seen[m] = true;
                    b.v2 = v2++;
                }
            }
            // (a) the polyads
            std::fill(seen.begin(), seen.end(), false);
            for (std::size_t k = 0; k < n; ++k) {
                if (seen[k]) continue;
                const int v2 = res.levels[k].assignment.v2;
                std::vector<std::size_t> family;
                for (std::size_t m = k; m < n; ++m)
                    if (!seen[m] && res.levels[m].assignment.v2 == v2) {
                        seen[m] = true;
                        family.push_back(m);
                    }
                bool symmetric = true;  // every level of the family has a known exchange symmetry
                for (std::size_t m : family) symmetric = symmetric && std::isfinite(res.levels[m].exchange) && std::fabs(res.levels[m].exchange) > 0.5;
                if (symmetric) {
                    // polyad N has floor(N/2) + 1 levels of A1 (v3 even) and floor((N + 1)/2) of B2 (v3
                    // odd); each level goes to the lowest polyad from the current one with a free place
                    // of its symmetry and takes the next v3 of that symmetry there
                    int polyad = 0, even = 0, odd = 1;
                    for (std::size_t m : family) {
                        const bool a1 = res.levels[m].exchange > 0.0;
                        while ((a1 ? even : odd) > polyad) {
                            ++polyad;
                            even = 0;
                            odd = 1;
                        }
                        NuclearAssignment& b = res.levels[m].assignment;
                        b.v3 = a1 ? even : odd;
                        (a1 ? even : odd) += 2;
                        b.v1 = polyad - b.v3;
                    }
                } else {
                    // polyad N has N + 1 levels: v3 = 0 ... N in the order of increasing q_a
                    std::size_t at = 0;
                    for (int polyad = 0; at < family.size(); ++polyad) {
                        std::vector<std::size_t> members(family.begin() + static_cast<std::ptrdiff_t>(at),
                                                         family.begin() + static_cast<std::ptrdiff_t>(std::min(family.size(), at + static_cast<std::size_t>(polyad) + 1)));
                        at += members.size();
                        std::stable_sort(members.begin(), members.end(), [&](std::size_t x, std::size_t y) { return qa[x] < qa[y]; });
                        for (std::size_t r = 0; r < members.size(); ++r) {
                            NuclearAssignment& b = res.levels[members[r]].assignment;
                            b.v3 = static_cast<int>(r);
                            b.v1 = polyad - b.v3;
                        }
                    }
                }
            }
            bool changed = false;
            for (std::size_t k = 0; k < n; ++k) {
                const NuclearAssignment &a = before[k], &b = res.levels[k].assignment;
                changed = changed || a.v1 != b.v1 || a.v2 != b.v2 || a.v3 != b.v3;
            }
            if (!changed) break;
        }
    }
    // the rotational labels
    std::vector<std::pair<int, int>> rotations;  // (Ka, Kc) of the block, tau increasing
    const int kc_parity = J == 0 ? 0 : (J + res.input.parity_block) % 2;
    for (int ka = 0; ka <= J; ++ka)
        for (int kc : {J - ka, J + 1 - ka})
            if (kc >= 0 && kc <= J && kc % 2 == kc_parity) rotations.emplace_back(ka, kc);
    std::stable_sort(rotations.begin(), rotations.end(),
                     [](const std::pair<int, int>& x, const std::pair<int, int>& y) { return x.first - x.second < y.first - y.second; });
    std::vector<std::size_t> used;  // levels already labelled, by vibrational state
    for (std::size_t k = 0; k < n; ++k) {
        NuclearAssignment& a = res.levels[k].assignment;
        std::size_t before = 0;
        for (std::size_t m = 0; m < k; ++m) {
            const NuclearAssignment& b = res.levels[m].assignment;
            if (b.v1 == a.v1 && b.v2 == a.v2 && b.v3 == a.v3) ++before;
        }
        if (before < rotations.size()) {
            a.Ka = rotations[before].first;
            a.Kc = rotations[before].second;
            const bool odd = (a.Ka + a.Kc + a.v3) % 2 == 1;
            const bool deuterium = res.input.isotopologue == CvrqdIsotopologue::D2_16O;
            a.spin = (odd != deuterium) ? "ortho" : "para";
        }
    }
}

std::string nuclear_level_table(const NuclearMotionResult& res) {
    bool assigned = false;
    for (const NuclearLevel& lv : res.levels) assigned = assigned || lv.assignment.known;
    std::string out = "Energy levels (from the minimum of the potential; E - E1 from the lowest level of this run)\n\n";
    out += std::string("     n          E (E_h)            E (cm-1)       E - E1 (cm-1)   ||Hx-Ex|| (E_h)") +
           (assigned ? "   (v1 v2 v3)  J_KaKc   spin" : "") + "\n";
    const double e1 = res.levels.empty() ? 0.0 : res.levels.front().energy;
    for (std::size_t k = 0; k < res.levels.size(); ++k) {
        const NuclearLevel& lv = res.levels[k];
        out += strprintf_cut(1024, "  %4zu  %16.12f  %18.6f  %16.6f   %12s", k + 1, lv.energy, lv.energy * kHartreeToCm,
                   (lv.energy - e1) * kHartreeToCm, std::isfinite(lv.residual) ? strprintf_cut(1024, "%.2e", lv.residual).c_str() : "-");
        if (assigned) {
            const NuclearAssignment& a = lv.assignment;
            const std::string rot = nuclear_rotational_label(a);
            out += strprintf_cut(1024, "    %-10s  %-7s  %s", nuclear_vibrational_label(a).c_str(), rot.empty() ? "?" : rot.c_str(),
                       a.spin.c_str());
            while (!out.empty() && out.back() == ' ') out.pop_back();
        }
        out += "\n";
    }
    if (assigned)
        out += "\nAssignment: approximate; (v1 v2 v3) from the spreads of each level along the symmetric stretch,\n"
               "the bend and the antisymmetric stretch relative to the lowest level of this run, J_KaKc from the\n"
               "K block (the parity of Kc) and the energy order, ortho/para from the nuclear-spin statistics.\n";
    return out;
}

void write_nuclear_export(const NuclearMotionResult& res, const std::string& path, bool eigenvalues, bool eigenvectors,
                          bool start) {
    if (!eigenvalues && !eigenvectors && !start) throw std::invalid_argument("nothing to export: choose the eigenvalues, the eigenvectors or the start vector");
    if (eigenvectors && res.vectors.empty())
        throw std::invalid_argument("this result has no eigenvectors (the eigenvalues only were computed)");
    if (start && res.start_vector.empty())
        throw std::invalid_argument("this result has no Gaussian start vector (it was not used)");
    const NuclearMotionInput& in = res.input;
    const std::size_t n = static_cast<std::size_t>(res.dimension);
    const int ns = in.radial_points, np = in.angular_points;
    const int nb = static_cast<int>(res.k_values.size());
    if ((eigenvectors || start) && (static_cast<std::size_t>(nb) * ns * ns * np != n || res.cos_grid.size() != static_cast<std::size_t>(nb) ||
                                    res.cos_weights.size() != static_cast<std::size_t>(nb) || res.r_grid.size() != static_cast<std::size_t>(ns)))
        throw std::invalid_argument("the grid of this result is incomplete");
    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("cannot write " + path);
    auto put = [&](const std::string& t) { std::fputs(t.c_str(), f); };
    const bool radau = in.coordinates == "radau";
    put(std::string("# ΨLab ") + kProgramVersion + " · nuclear motion · ");
    std::string parts;
    if (eigenvalues) parts += "eigenvalues";
    if (eigenvectors) parts += std::string(parts.empty() ? "" : ", ") + "eigenvectors";
    if (start) parts += std::string(parts.empty() ? "" : ", ") + "Gaussian start vector";
    put(parts + "\n");
    put(strprintf_cut(1024, "# %s on the CVRQD surface; %s coordinates; J = %d, K = %s; ns1 = %d, np = %d; %zu basis functions\n",
            res.isotopologue_name.c_str(), radau ? "Radau" : "Jacobi", in.J,
            in.J == 0 ? "0" : (in.parity_block == 0 ? strprintf_cut(1024, "0 ... %d", in.J).c_str() : strprintf_cut(1024, "1 ... %d", in.J).c_str()), ns, np, n));
    put("# Eigensolver: " + res.solver_description + (res.converged ? "" : " (NOT CONVERGED)") + "\n\n");
    if (eigenvalues) put(nuclear_level_table(res));
    if (eigenvectors || start) {
        if (eigenvalues) put("\n");
        put(std::string("# ") + (eigenvectors ? "Eigenvectors" : "Gaussian start vector") +
            ": the coefficients c of the DVR functions (normalised: sum of c^2 = 1).\n");
        put(strprintf_cut(1024, "# Row = basis function n = ((b ns1 + i) ns1 + j) np + l + 1, b the K block, i the R1 point, j the R2 point,\n"
                "# l the angular point (i, j, l from 1). R1, R2 (bohr): %s; theta (deg): its angular DVR point in block b.\n",
                radau ? "distances of H1, H2 from the canonical point K" : "R1 = r(O-H1), R2 = H2 to the centre of mass of O-H1"));
        put("# s, w: the sign and the quadrature weight (bohr^2, of R1 R2 and cos theta) of the DVR function; the wavefunction\n"
            "# at the grid point is psi = c / (s w^1/2).\n");
        if (start)
            put(strprintf_cut(1024, "# q1: the Gaussian start vector of Algorithm 5 (Rayleigh quotient %.6f cm-1%s).\n", res.start_rayleigh * kHartreeToCm,
                    res.start_overlap >= 0.0 ? strprintf_cut(1024, ", overlap |<q1|x1>| = %.6f with the lowest eigenvector", res.start_overlap).c_str() : ""));
        if (eigenvectors) {
            put("# c_k: the eigenvector of level k:\n");
            for (std::size_t k = 0; k < res.vectors.size() && k < res.levels.size(); ++k)
                put(strprintf_cut(1024, "#   c_%zu: E = %.12f E_h = %.6f cm-1\n", k + 1, res.levels[k].energy, res.levels[k].energy * kHartreeToCm));
        }
        put("#        n   K    i    j    l      R1 (bohr)     R2 (bohr)  theta (deg)   s             w");
        if (start) put("                     q1");
        if (eigenvectors)
            for (std::size_t k = 0; k < res.vectors.size(); ++k) put(strprintf_cut(1024, "  %21s", strprintf_cut(1024, "c_%zu", k + 1).c_str()));
        put("\n");
        std::string line;
        std::size_t row = 0;
        for (int b = 0; b < nb; ++b)
            for (int i = 0; i < ns; ++i)
                for (int j = 0; j < ns; ++j)
                    for (int l = 0; l < np; ++l, ++row) {
                        if ((row & 4095) == 0) check_cancelled();
                        const std::size_t bl = static_cast<std::size_t>(b), ll = static_cast<std::size_t>(l);
                        const double q = res.cos_grid[bl][ll];
                        const double theta = std::acos(std::max(-1.0, std::min(1.0, q))) * 180.0 / kPi;
                        const int sign = ((i + j) % 2 == 0 ? 1 : -1) * (res.cos_signs[bl][ll] < 0.0 ? -1 : 1);
                        const double w = res.r_weights[static_cast<std::size_t>(i)] * res.r_weights[static_cast<std::size_t>(j)] * res.cos_weights[bl][ll];
                        line = strprintf_cut(1024, "  %8zu %3d %4d %4d %4d %13.8f %13.8f %12.6f %3d %13.6e", row + 1, res.k_values[bl], i + 1, j + 1, l + 1,
                                   res.r_grid[static_cast<std::size_t>(i)], res.r_grid[static_cast<std::size_t>(j)], theta, sign, w);
                        if (start) line += strprintf_cut(1024, "  %21.14e", res.start_vector[row]);
                        if (eigenvectors)
                            for (const std::vector<double>& v : res.vectors) line += strprintf_cut(1024, "  %21.14e", v[row]);
                        line += '\n';
                        std::fputs(line.c_str(), f);
                    }
    }
    const bool ok = std::ferror(f) == 0;
    if (std::fclose(f) != 0 || !ok) throw std::runtime_error("writing " + path + " failed");
}

NuclearMotionEstimate estimate_nuclear_motion(const NuclearMotionInput& in) {
    NuclearMotionEstimate e;
    try {
        validate(in);
    } catch (const std::exception& ex) {
        e.refusal = ex.what();
        return e;
    }
    const long long nb = static_cast<long long>(k_values(in.J, in.parity_block).size());
    const long long ns = in.radial_points, np = in.angular_points;
    e.dimension = nb * ns * ns * np;
    // every row: R1 and R2 (ns - 1 each), theta (np), and np for each neighbouring K block; the first
    // and the last block have one neighbour only (22.0 counted two for every row: 4 % too many for
    // J = 10, K = 1 ... 10)
    e.nonzeros = e.dimension * (2 * ns + np - 2) + 2 * (nb - 1) * ns * ns * np * np;
    double vectors = 0.0;
    const double n = static_cast<double>(e.dimension);
    // 28.0 (R-19): Lanczos: the Lanczos vectors of the steps it takes (full reorthogonalisation)
    // and the Ritz vectors; it converged in about 4 levels + 20 steps on the grids measured (Radau
    // ns1 = 24, np = 30: 63 steps for 10 levels, 173 for 40), so 4 levels + 30, at most
    // max_iterations (27.0 counted max_iterations vectors: 148.7 MB estimated, 27.0 MB measured).
    // (Jacobi-)Davidson: the basis and its products with H (2 x subspace), the vectors kept at a
    // restart and their products while the old ones still exist (2 x keep) and the Ritz vectors
    // (27.0: 2 x subspace + 10; 40 levels: 43.5 MB estimated, 66.6 MB measured).
    if (in.eigensolver == "lanczos") vectors = std::min<double>(std::min(in.max_iterations, 4 * in.levels + 30), n) + in.levels + 8;
    else if (in.eigensolver == "dense") vectors = 0.0;
    else if (in.eigensolver == "inverse-power")
        vectors = 3.0 * (in.levels == 1 ? 1 : in.levels + std::max(2, in.levels / 2)) + 12;
    // B9 (OI-36): Rayleigh-quotient iteration: the final Rayleigh-Ritz step over the levels holds the
    // levels, their products with H, the rotated vectors and their products (4 x levels) at once; until
    // B9 levels + 14 (10 levels, ns1 = 24, np = 30: 23.0 MB estimated, 29.0 MB measured on macOS)
    else if (in.eigensolver == "rayleigh-quotient") vectors = (in.levels > 1 ? 4.0 * in.levels : 1.0) + 14.0;
    else {
        const int sub = in.subspace_size > 0 ? in.subspace_size : std::max(2 * in.levels + 20, 40);
        const int keep = std::min(sub - 1, std::max(in.levels + 5, in.levels * 3 / 2));
        vectors = 2.0 * sub + 2.0 * keep + in.levels + 10;
    }
    // per non-zero element: the value and the column (12 bytes); per row: the vectors, the row
    // offsets, diagonals, preconditioner and potential (40 bytes) and (23.0) the ILU level schedule (8);
    // 28.0: the two pictures of the matrix (2 x 2 bytes per pixel, at most 1024 x 1024 pixels)
    const double pixels = std::min(n, 1024.0) * std::min(n, 1024.0);
    // B9 (OI-36): plus 4 MB that no term above counts: the allocator's free memory and work arrays of
    // the size of the grid. The same program and case measured 2 MB more on the Linux runners than on
    // another Linux machine (the baseline of a tiny grid differs: 13.2 against 14.4 MB), and macOS
    // without the allocator's cache of freed large blocks (MallocLargeCache=0) 2.6 MB more than Linux
    // for Lanczos, 10 levels; until B9 the estimates had no such term (RQI and dense measured up to
    // 1 % above them on Linux).
    e.memory_mb = (static_cast<double>(e.nonzeros) * 12.0 + n * (8.0 * vectors + 48.0) + 4.0 * pixels) / 1048576.0 + 4.0;
    // 28.0 (R-19): dense: four n x n matrices (the Hamiltonian, the working copy and the
    // transposed eigenvectors of symmetric_eigen, the eigenvectors it returns); 27.0 counted one
    // (2304 functions: 41.6 MB estimated, 168.0 MB measured)
    if (in.eigensolver == "dense") e.memory_mb += 4.0 * 8.0 * n * n / 1048576.0;
    if (in.eigensolver == "dense" && e.dimension > 4000)
        e.refusal = strprintf_cut(1024, "dense diagonalisation is limited to 4000 basis functions (here %lld); choose Lanczos or (Jacobi-)Davidson",
                        e.dimension);
    if (e.dimension > 20000000) e.refusal = strprintf_cut(1024, "the basis has %lld functions; the limit is 20 million", e.dimension);
    return e;
}

NuclearMotionResult run_nuclear_motion(const NuclearMotionInput& in, const NuclearOutputSink& sink,
                                       const NuclearAppendixWriter& appendix) {
    validate(in);
    const NuclearMotionEstimate est = estimate_nuclear_motion(in);
    if (!est.refusal.empty()) throw std::invalid_argument(est.refusal);
    const auto t0 = std::chrono::steady_clock::now();
    NuclearMotionResult res;
    res.input = in;
    if (in.J == 0) res.input.parity_block = 0;
    const IsotopologueData iso = isotopologue_data(in.isotopologue);
    res.isotopologue_name = iso.name;
    res.potential_minimum = iso.vmin;
    res.minimum_r = iso.rmin;
    res.minimum_angle = iso.amin * kPi / 180.0;
    res.solver_description = solver_description(in);
    const int threads = thread_count(in.threads);
    const VectorThreads vector_threads_scope(threads);  // 23.0: the vector operations on all threads
    std::ostringstream os;
    const bool radau = in.coordinates == "radau";

    // 22.0: the banner of the electronic-structure output files: the program name centred, the
    // started time, and the input as a psilab input file (it runs the same calculation)
    const std::string rule(88, '=');
    emit(sink, os, rule + "\n");
    emit(sink, os, centred_line(std::string("ΨLab ") + kProgramVersion) + "\n");
    emit(sink, os, centred_line("Nuclear motion: rovibrational energy levels of water on the CVRQD surfaces") + "\n");
    emit(sink, os, rule + "\n");
    emit(sink, os, std::string("  Program      ΨLab ") + kProgramVersion + " (C++17 backend; discrete variable representation)\n");
    emit(sink, os, "  Started      " + local_time_string() + "\n");
    emit(sink, os, "\n---- Input -----------------------------------------------------------------------------\n");
    {
        std::istringstream lines(nuclear_input_text(in));
        for (std::string l; std::getline(lines, l);) emit(sink, os, "  " + l + "\n");
    }
    emit(sink, os, "\n---- Calculation -----------------------------------------------------------------------\n");
    emit(sink, os, strprintf_cut(1024, "Molecule          %s on the CVRQD potential energy surface\n", iso.name));
    emit(sink, os, "                  (Barletta, Shirin, Zobov, Polyansky, Tennyson, Valeev and Csaszar,\n"
                   "                  J. Chem. Phys. 125, 204307 (2006)); energies from its minimum\n");
    emit(sink, os, strprintf_cut(1024, "Minimum           V = %.12f E_h at r(OH) = %.6f bohr (%.6f A), angle HOH = %.4f deg\n", iso.vmin,
                       iso.rmin, iso.rmin * kBohrToAngstrom, iso.amin));
    report_progress(JobStage::NuclearHamiltonian);
    report_progress_text("Discrete variable representation");
    Problem p = build_problem(in, iso, res);
    const char* hname = iso.hydrogen > 1.5 ? "D" : "H";
    emit(sink, os, strprintf_cut(1024, "Nuclear masses    %.9f u (%s), %.9f u (%s), %.7f u (O)\n", res.masses[0], hname, res.masses[1], hname,
                       res.masses[2]));
    if (!radau) {
        emit(sink, os, strprintf_cut(1024, "Coordinates       Jacobi: R1 = r(O-H1), R2 = H2 to the centre of mass of O-H1, theta;\n"
                           "                  g1 = %.8f, g2 = 0 (Sutcliffe-Tennyson);\n"
                           "                  reduced masses mu1 = %.6f, mu2 = %.6f m_e (1 u = %.4f m_e)\n",
                           res.g1, res.mu1, res.mu2, kAmuToMe));
    } else {
        const double alpha = std::sqrt(res.masses[2] / (res.masses[0] + res.masses[1] + res.masses[2]));
        emit(sink, os, strprintf_cut(1024, "Coordinates       Radau: R1 = r(K-H1), R2 = r(K-H2), theta = angle H1-K-H2, K the canonical point\n"
                           "                  K = alpha O + (1 - alpha) (centre of mass of H1, H2), alpha = (m(O)/M)^1/2 = %.8f;\n"
                           "                  g1 = %.8f, g2 = %.8f (Sutcliffe-Tennyson, thesis Table 3.1);\n"
                           "                  reduced masses mu1 = m(H1) = %.6f, mu2 = m(H2) = %.6f m_e (1 u = %.4f m_e)\n",
                           alpha, res.g1, res.g2, res.mu1, res.mu2, kAmuToMe));
    }
    emit(sink, os, strprintf_cut(1024, "Rotation          J = %d, K = %s (%s)\n", in.J,
                       in.J == 0 ? "0" : (in.parity_block == 0 ? strprintf_cut(1024, "0 ... %d", in.J).c_str() : strprintf_cut(1024, "1 ... %d", in.J).c_str()),
                       in.J == 0 ? "no rotation" : "parity-adapted Wang functions; body-fixed z axis along R1"));
    emit(sink, os, strprintf_cut(1024, "Radial DVR        %d Hermite points in R1 and in R2, %.4f ... %.4f bohr (Re = %.4f, Rmax = %.4f bohr)\n",
                       in.radial_points, p.R.front(), p.R.back(), in.r_centre, in.r_half_width));
    emit(sink, os, strprintf_cut(1024, "Angular DVR       %d (associated) Legendre points in cos(theta)\n", in.angular_points));
    res.dimension = static_cast<long long>(p.n);
    const auto th0 = std::chrono::steady_clock::now();
    Csr a = build_hamiltonian(p, in, iso, threads);
    res.hamiltonian_seconds = seconds_since(th0);
    res.nonzeros = static_cast<long long>(a.val.size());
    res.matrix_whole = matrix_picture(a, 0, p.n, 1024);
    res.matrix_detail = matrix_picture(a, 0, std::min<std::size_t>(p.n, 1024), 1024);
    emit(sink, os, strprintf_cut(1024, "Hamiltonian       %lld x %lld, %lld non-zero elements (%.2f per row), built in %.2f s\n",
                       res.dimension, res.dimension, res.nonzeros, static_cast<double>(res.nonzeros) / static_cast<double>(res.dimension),
                       res.hamiltonian_seconds));
    emit(sink, os, strprintf_cut(1024, "Eigensolver       %s\n", res.solver_description.c_str()));
    emit(sink, os, strprintf_cut(1024, "Eigenvectors      %s\n", in.eigenvectors ? "computed (expectation values, Eigenvectors tab)"
                                                  : (in.eigensolver == "lanczos"
                                                         ? "not computed: the eigenvalues only (no Ritz vectors; no residual check)"
                                                         : (in.eigensolver == "dense" ? "not kept: the eigenvalues only"
                                                                                       : "not kept: the eigenvalues only (the method needs them internally)"))));
    emit(sink, os, strprintf_cut(1024, "Convergence       eigenvalues %.1e E_h, eigenvector residual ||Hx - Ex|| %.1e E_h", in.eigenvalue_tolerance,
                       in.residual_tolerance));
    if (in.eigensolver != "dense") emit(sink, os, strprintf_cut(1024, ", linear solves %.1e", in.linear_tolerance));
    emit(sink, os, strprintf_cut(1024, "\nThreads           %d\n", threads));

    Solver sv(a, in, res, sink, os);
    if (in.gaussian_start && in.eigensolver != "dense") {
        report_progress_text("Gaussian start vector (Algorithm 5)");
        sv.guess = gaussian_start_vector(p, iso, in, sv, res);
        emit(sink, os, strprintf_cut(1024, "Start vector      Gaussian of Algorithm 5 (psikiind): mu = %.5f bohr, %.5f bohr, %.3f deg (averaged:\n"
                           "                  minimum + cubic anharmonic shift); sigma = %.5f bohr, %.5f bohr, %.3f deg (harmonic\n"
                           "                  ground state; amplitude exp(-(x - mu)^2/(4 sigma^2))); Rayleigh quotient %.4f cm-1\n",
                           res.start_mu[0], res.start_mu[1], res.start_mu[2] * 180.0 / kPi, res.start_sigma[0], res.start_sigma[1],
                           res.start_sigma[2] * 180.0 / kPi, res.start_rayleigh * kHartreeToCm));
    } else if (in.eigensolver != "dense") {
        emit(sink, os, "Start vector      pseudo-random (reproducible)\n");
    }
    emit(sink, os, "\n");

    const auto ts0 = std::chrono::steady_clock::now();
    sv.t0 = ts0;
    Eigenpairs e;
    if (in.eigensolver == "dense") {
        e = dense(sv);
    } else {
        if (in.eigensolver == "lanczos")
            emit(sink, os, "  Lanczos  lowest level (cm-1)   change (E_h)  lin.it.  conv.\n");
        else if (in.eigensolver == "inverse-power" || in.eigensolver == "rayleigh-quotient")
            emit(sink, os, strprintf_cut(1024, "     Iter  %s (cm-1)  residual (E_h)  lin.it.  conv.\n",
                               in.eigensolver == "inverse-power" ? "lowest level" : " this level "));
        else
            emit(sink, os, "     Iter  lowest level (cm-1)  residual (E_h)  subspace  conv.\n");
        if (in.eigensolver == "lanczos") e = lanczos(sv);
        else if (in.eigensolver == "inverse-power") e = inverse_power(sv);
        else if (in.eigensolver == "rayleigh-quotient") e = rayleigh_quotient(sv);
        else e = davidson(sv, in.eigensolver == "jacobi-davidson");
        emit(sink, os, "\n");
    }
    res.solver_seconds = seconds_since(ts0);
    if (!sv.guess.empty() && !e.vectors.empty()) res.start_overlap = std::fabs(dot(sv.guess, e.vectors.front()));
    if (!in.eigenvectors) e.vectors.clear();
    res.has_vectors = !e.vectors.empty();
    report_progress_text(res.has_vectors ? "Expectation values" : "Energy levels");
    expectation_values(p, e, res, in.expectation_values);
    assign_nuclear_levels(res);  // 28.0 (R-20)
    // 21.0: kept for the export (normalised)
    for (std::vector<double>& v : e.vectors) {
        const double nv = norm(v);
        if (nv > 0.0) scale(v, 1.0 / nv);
    }
    res.vectors = std::move(e.vectors);
    res.start_vector = sv.guess;
    for (const LegendreDvr& d : p.leg) {
        res.cos_weights.push_back(d.w);
        res.cos_signs.push_back(d.s);
    }

    const bool lanczos_like = in.eigensolver == "lanczos";
    const bool linear = in.eigensolver != "dense";
    emit(sink, os, strprintf_cut(1024, "%s after %d %s, %lld products H x%s, %.2f s\n", res.converged ? "Converged" : "NOT CONVERGED",
                       res.iterations, lanczos_like ? "Lanczos steps" : "iterations", res.matrix_vector_products,
                       linear ? strprintf_cut(1024, " (%lld linear-solver iterations)", res.linear_iterations).c_str() : "",
                       res.solver_seconds));
    if (in.linear_solver == "chebyshev" && res.chebyshev_max > 0.0)
        emit(sink, os, strprintf_cut(1024, "Chebyshev         eigenvalues of M^-1 A estimated in [%.4e, %.4e]\n", res.chebyshev_min, res.chebyshev_max));
    if (res.start_overlap >= 0.0)
        emit(sink, os, strprintf_cut(1024, "Start vector      overlap with the lowest eigenvector |<q1|x1>| = %.6f\n", res.start_overlap));
    emit(sink, os, "\n");
    // levels
    emit(sink, os, nuclear_level_table(res));
    if (res.has_vectors && in.expectation_values && !res.levels.empty()) {
        // 22.0: the level number right-aligned in a column as wide as the largest one (at least 3:
        // "  1 r1", " 10 r1", "100 r1"), so that r1 and r2 stay in one column from level 10 on
        // (21.0 shifted "10 r1" right by one and "100 r1" by two)
        const int width = std::max(3, static_cast<int>(std::to_string(res.levels.size()).size()));
        emit(sink, os, "\nExpectation values (angstrom, degrees): r1 = r(O-H1), r2 = r(O-H2)\n\n");
        emit(sink, os, std::string(static_cast<std::size_t>(width + 2), ' ') +
                           "n  <r1>     <r1^2>^1/2  <r1^3>^1/3  <r1^-1>^-1  <r1^-2>^-1/2  <r1^-3>^-1/3   <HOH>\n");
        const std::string r2_label = std::string(static_cast<std::size_t>(width + 1), ' ') + "r2";
        for (std::size_t k = 0; k < res.levels.size(); ++k) {
            const NuclearLevel& lv = res.levels[k];
            auto row = [&](const char* label, const DistanceMoments& m, bool angle) {
                emit(sink, os, strprintf_cut(1024, "%s  %8.5f  %10.5f  %10.5f  %10.5f  %12.5f  %12.5f", label, m.mean * kBohrToAngstrom,
                                   m.rms * kBohrToAngstrom, m.cubic * kBohrToAngstrom, m.inverse * kBohrToAngstrom,
                                   m.inverse2 * kBohrToAngstrom, m.inverse3 * kBohrToAngstrom));
                emit(sink, os, angle ? strprintf_cut(1024, "  %8.3f\n", lv.theta * 180.0 / kPi) : std::string("\n"));
            };
            row(strprintf_cut(1024, "%*zu r1", width, k + 1).c_str(), lv.r1, true);
            row(r2_label.c_str(), lv.r2, false);
        }
    }
    if (res.has_vectors && in.J > 0 && !res.levels.empty()) {
        emit(sink, os, "\nWeights of the K blocks\n\n     n");
        for (int K : p.K) emit(sink, os, strprintf_cut(1024, "     K=%-3d", K));
        emit(sink, os, "\n");
        for (std::size_t k = 0; k < res.levels.size(); ++k) {
            emit(sink, os, strprintf_cut(1024, "  %4zu", k + 1));
            for (double w : res.levels[k].k_weights) emit(sink, os, strprintf_cut(1024, "  %8.5f", w));
            emit(sink, os, "\n");
        }
    }
    for (const std::string& note : res.notes) emit(sink, os, "\nNote: " + note);
    if (!res.notes.empty()) emit(sink, os, "\n");
    // 22.0: the archive of the results (File > Open Output File... of the app), then the
    // termination banner of the electronic-structure output files
    if (appendix) {
        std::string text;
        try {
            text = appendix(res);
        } catch (const std::exception& ex) {
            text = std::string("\n    (the archive could not be written: ") + ex.what() + ")\n";
        }
        emit(sink, os, text);
    }
    emit(sink, os, nuclear_termination_text(res.converged ? "normal" : "unconverged", seconds_since(t0)));
    res.report = os.str();
    report_progress(JobStage::Done);
    return res;
}

// ---- 22.0: the termination banner and the input files of the terminal version

std::string nuclear_termination_text(const std::string& status, double seconds, const std::string& message) {
    const std::string rule(88, '=');
    const std::string version = std::string("ΨLab ") + kProgramVersion;
    std::string line;
    if (status == "normal")
        line = "  Normal termination of " + version + " at " + local_time_string() + "; total time " + duration_string(seconds) + ".";
    else if (status == "unconverged")
        line = "  Termination of " + version + " at " + local_time_string() + ": the eigensolver did NOT converge; total time " +
               duration_string(seconds) + ".";
    else if (status == "cancelled")
        line = "  Calculation cancelled at " + local_time_string() + " after " + duration_string(seconds) + ".";
    else
        line = "  Error termination of " + version + " at " + local_time_string() + ": " + message;
    return "\n" + rule + "\n" + line + "\n" + rule + "\n";
}

namespace {

std::string lower_trimmed(const std::string& v) {
    const std::size_t a = v.find_first_not_of(" \t\r");
    if (a == std::string::npos) return "";
    const std::size_t b = v.find_last_not_of(" \t\r");
    std::string t = v.substr(a, b - a + 1);
    for (char& c : t) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return t;
}

// "key = value" of a line without its comment; false for an empty line
bool key_value(const std::string& raw, std::string& key, std::string& value) {
    std::string line = raw.substr(0, raw.find('#'));
    if (lower_trimmed(line).empty()) return false;
    const std::size_t eq = line.find('=');
    if (eq == std::string::npos) throw std::runtime_error("expected 'key = value', found '" + lower_trimmed(line) + "'");
    key = lower_trimmed(line.substr(0, eq));
    const std::size_t a = line.find_first_not_of(" \t\r", eq + 1);
    const std::size_t b = line.find_last_not_of(" \t\r");
    value = a == std::string::npos ? std::string() : line.substr(a, b - a + 1);
    if (key.empty()) throw std::runtime_error("a line without a key");
    if (value.empty()) throw std::runtime_error("no value for " + key);
    return true;
}

bool is_isotopologue_value(const std::string& v) {
    try {
        std::string t;
        for (char c : v)
            if (c != '(' && c != ')' && c != ' ' && c != '_' && c != '-') t += static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        if (t == "H2O") return false;  // the electronic-structure molecule
        isotopologue_from_name(v);
        return true;
    } catch (const std::exception&) {
        return false;
    }
}

const char* kNuclearCalculationValues[] = {"nuclear", "nuclear-motion", "nuclear_motion", "nuclearmotion", "nuclear motion"};

bool is_nuclear_calculation(const std::string& v) {
    const std::string t = lower_trimmed(v);
    for (const char* n : kNuclearCalculationValues)
        if (t == n) return true;
    return false;
}

}  // namespace

bool is_nuclear_input_text(const std::string& text) {
    std::istringstream lines(text);
    for (std::string raw; std::getline(lines, raw);) {
        std::string key, value;
        try {
            if (!key_value(raw, key, value)) continue;
        } catch (const std::exception&) {
            continue;
        }
        if (key == "calculation" && is_nuclear_calculation(value)) return true;
        if (key == "isotopologue") return true;
        if (key == "molecule" && is_isotopologue_value(value)) return true;
    }
    return false;
}

NuclearMotionInput parse_nuclear_input_text(const std::string& text) {
    NuclearMotionInput in;
    std::istringstream lines(text);
    std::vector<std::string> seen;
    int number = 0;
    for (std::string raw; std::getline(lines, raw);) {
        ++number;
        try {
            std::string key, value;
            if (!key_value(raw, key, value)) continue;
            // the spellings of the app and of the original program
            static const std::pair<const char*, const char*> aliases[] = {
                {"isotopologue", "molecule"}, {"j", "jmax"}, {"radial_points", "ns1"}, {"ns", "ns1"},
                {"angular_points", "np"}, {"r_centre", "re"}, {"r_center", "re"}, {"r_half_width", "rmax"},
                {"nmax", "levels"}, {"number_of_levels", "levels"}, {"parity_block", "parity"}, {"npar", "parity"},
                {"nkoord", "coordinates"}, {"method", "eigensolver"}, {"linear", "linear_solver"},
                {"precond", "preconditioner"}, {"psikiind", "gaussian_start"}, {"gaussian_start_vector", "gaussian_start"},
                {"sv", "eigenvectors"}, {"expectation", "expectation_values"}, {"expval", "expectation_values"}};
            for (const auto& a : aliases)
                if (key == a.first) key = a.second;
            if (std::find(seen.begin(), seen.end(), key) != seen.end()) throw std::runtime_error(key + " is given twice");
            seen.push_back(key);
            const std::string v = lower_trimmed(value);
            // 28.0 (review of 27.0, R-34): an integer outside the range of int is refused (27.0 cast the
            // long, so ns1 = 4294967316 became 20)
            auto integer = [&]() {
                char* end = nullptr;
                errno = 0;
                const long x = std::strtol(v.c_str(), &end, 10);
                if (end == v.c_str() || *end != '\0') throw std::runtime_error(key + " must be an integer, not '" + value + "'");
                if (errno == ERANGE || x < std::numeric_limits<int>::min() || x > std::numeric_limits<int>::max())
                    throw std::runtime_error(key + " = " + value + " is out of range");
                return static_cast<int>(x);
            };
            // a length (re, rmax: bohr or angstrom) or, with length = false, a tolerance in E_h, which
            // takes no length unit (28.0, R-34: 27.0 accepted "1e-8 angstrom" and divided by the bohr)
            auto number_value = [&](bool length = true) {
                std::string t = v;
                const std::size_t unit = t.find_first_of(" \t");
                std::string suffix;
                if (unit != std::string::npos) {
                    suffix = lower_trimmed(t.substr(unit));
                    t = t.substr(0, unit);
                }
                if (t.find('.') == std::string::npos) std::replace(t.begin(), t.end(), ',', '.');  // "0,8" as in the app
                char* end = nullptr;
                double x = std::strtod(t.c_str(), &end);
                if (end == t.c_str() || *end != '\0') throw std::runtime_error(key + " must be a number, not '" + value + "'");
                if (!length) {
                    if (!suffix.empty() && suffix != "e_h" && suffix != "hartree")
                        throw std::runtime_error(key + " is an energy in E_h and takes no unit '" + suffix + "'");
                    return x;
                }
                if (suffix == "angstrom" || suffix == "a" || suffix == "\xC3\xA5" || suffix == "ang") x /= kBohrToAngstrom;
                else if (!suffix.empty() && suffix != "bohr") throw std::runtime_error("unknown unit '" + suffix + "' of " + key + " (bohr or angstrom)");
                return x;
            };
            auto boolean = [&]() {
                if (v == "yes" || v == "true" || v == "on" || v == "1") return true;
                if (v == "no" || v == "false" || v == "off" || v == "0") return false;
                throw std::runtime_error(key + " must be yes or no, not '" + value + "'");
            };
            if (key == "calculation") {
                if (!is_nuclear_calculation(value))
                    throw std::runtime_error("calculation must be nuclear here (an electronic-structure input has no calculation key)");
            } else if (key == "molecule") {
                try {
                    in.isotopologue = isotopologue_from_name(value);
                } catch (const std::exception&) {
                    throw std::runtime_error("molecule must be H2(16)O, H2(17)O, H2(18)O or D2(16)O for nuclear motion, not '" + value + "'");
                }
            } else if (key == "coordinates") {
                if (v == "jacobi" || v == "1") in.coordinates = "jacobi";
                else if (v == "radau" || v == "2") in.coordinates = "radau";
                else throw std::runtime_error("coordinates must be jacobi or radau");
            } else if (key == "ns1") {
                in.radial_points = integer();
            } else if (key == "np") {
                in.angular_points = integer();
            } else if (key == "re") {
                in.r_centre = number_value();
            } else if (key == "rmax") {
                in.r_half_width = number_value();
            } else if (key == "jmax") {
                in.J = integer();
            } else if (key == "parity") {
                in.parity_block = integer();
            } else if (key == "levels") {
                in.levels = integer();
            } else if (key == "eigenvectors") {
                in.eigenvectors = boolean();
            } else if (key == "expectation_values") {
                in.expectation_values = boolean();
            } else if (key == "gaussian_start") {
                in.gaussian_start = boolean();
            } else if (key == "eigensolver") {
                std::string e = v;
                std::replace(e.begin(), e.end(), '_', '-');
                if (e == "jd") e = "jacobi-davidson";
                if (e == "invpower" || e == "inverse-power-iteration") e = "inverse-power";
                if (e == "rqi" || e == "rqiteration" || e == "rayleigh-quotient-iteration") e = "rayleigh-quotient";
                if (e == "l\xC3\xA1nczos") e = "lanczos";
                if (e != "lanczos" && e != "jacobi-davidson" && e != "davidson" && e != "inverse-power" && e != "rayleigh-quotient" && e != "dense")
                    throw std::runtime_error("eigensolver must be lanczos, jacobi-davidson, davidson, inverse-power, rayleigh-quotient or dense");
                in.eigensolver = e;
            } else if (key == "linear_solver") {
                std::string l = v == "cg" ? "pcg" : (v == "bicgm" ? "bicg" : v);
                if (l != "pcg" && l != "minres" && l != "chebyshev" && l != "bicg")
                    throw std::runtime_error("linear_solver must be cg, minres, chebyshev or bicg");
                in.linear_solver = l;
            } else if (key == "preconditioner") {
                std::string q = v == "diagonal" ? "jacobi" : v;
                if (q != "ilu" && q != "jacobi" && q != "none") throw std::runtime_error("preconditioner must be ilu, jacobi or none");
                in.preconditioner = q;
            } else if (key == "eigenvalue_tolerance") {
                in.eigenvalue_tolerance = number_value(false);
            } else if (key == "residual_tolerance") {
                in.residual_tolerance = number_value(false);
            } else if (key == "linear_tolerance") {
                in.linear_tolerance = number_value(false);
            } else if (key == "max_iterations") {
                in.max_iterations = integer();
            } else if (key == "max_linear_iterations") {
                in.max_linear_iterations = integer();
            } else if (key == "jd_inner_iterations") {
                in.jd_inner_iterations = integer();
            } else if (key == "davidson_inner_iterations") {
                in.davidson_inner_iterations = integer();
            } else if (key == "subspace_size") {
                in.subspace_size = integer();
            } else if (key == "threads") {
                in.threads = integer();
            } else {
                throw std::runtime_error("unknown key '" + key + "' (psilab --help lists the keys of a nuclear-motion input)");
            }
        } catch (const std::exception& e) {
            throw std::runtime_error("line " + std::to_string(number) + ": " + e.what());
        }
    }
    return in;
}

std::string nuclear_input_text(const NuclearMotionInput& in) {
    std::string t;
    auto line = [&](const char* key, const std::string& value) { t += strprintf_cut(1024, "%-26s= %s\n", key, value.c_str()); };
    auto yes = [](bool b) { return std::string(b ? "yes" : "no"); };
    line("calculation", "nuclear");
    line("molecule", isotopologue_name(in.isotopologue));
    line("coordinates", in.coordinates);
    line("ns1", std::to_string(in.radial_points));
    line("np", std::to_string(in.angular_points));
    line("re", strprintf_cut(1024, "%.10g", in.r_centre) + " bohr");
    line("rmax", strprintf_cut(1024, "%.10g", in.r_half_width) + " bohr");
    line("jmax", std::to_string(in.J));
    if (in.J > 0) line("parity", std::to_string(in.parity_block));
    line("levels", std::to_string(in.levels));
    line("eigenvectors", yes(in.eigenvectors));
    line("expectation_values", yes(in.expectation_values));
    line("eigensolver", in.eigensolver);
    line("linear_solver", in.linear_solver == "pcg" ? "cg" : in.linear_solver);
    line("preconditioner", in.preconditioner);
    line("gaussian_start", yes(in.gaussian_start));
    line("eigenvalue_tolerance", strprintf_cut(1024, "%.3g", in.eigenvalue_tolerance));
    line("residual_tolerance", strprintf_cut(1024, "%.3g", in.residual_tolerance));
    line("linear_tolerance", strprintf_cut(1024, "%.3g", in.linear_tolerance));
    line("max_iterations", std::to_string(in.max_iterations));
    line("max_linear_iterations", std::to_string(in.max_linear_iterations));
    if (in.eigensolver == "jacobi-davidson") line("jd_inner_iterations", std::to_string(in.jd_inner_iterations));
    if (in.eigensolver == "davidson") line("davidson_inner_iterations", std::to_string(in.davidson_inner_iterations));
    if (in.eigensolver == "jacobi-davidson" || in.eigensolver == "davidson") line("subspace_size", std::to_string(in.subspace_size));
    line("threads", std::to_string(in.threads));
    return t;
}

std::string nuclear_example_input() {
    return "# \xCE\xA8Lab nuclear-motion input: the vibrational levels (J = 0) of H2(16)O on the CVRQD surface\n"
           "# Run:  psilab water-levels.inp > water-levels.out\n"
           "calculation        = nuclear        # the nuclear-motion calculation (or molecule = H2(16)O alone)\n"
           "molecule           = H2(16)O        # H2(16)O | H2(17)O | H2(18)O | D2(16)O\n"
           "coordinates        = radau          # jacobi | radau\n"
           "ns1                = 20             # Hermite DVR points in R1 and in R2\n"
           "np                 = 24             # Legendre DVR points in cos(theta)\n"
           "re                 = 2.0 bohr       # centre of the radial grid (bohr or angstrom)\n"
           "rmax               = 0.8 bohr       # the outermost radial points at re +- rmax\n"
           "jmax               = 0              # J (0: the vibrational levels); J > 0: parity = 0 (K = 0...J) | 1 (K = 1...J)\n"
           "levels             = 10             # number of energy levels (1 ... 500)\n"
           "eigenvectors       = yes            # no: the eigenvalues only\n"
           "expectation_values = yes            # <r1>, <r2>, ..., <HOH> of every level (needs the eigenvectors)\n"
           "eigensolver        = lanczos        # lanczos | jacobi-davidson | davidson | inverse-power |\n"
           "                                    # rayleigh-quotient | dense\n"
           "linear_solver      = cg             # cg | minres | chebyshev | bicg\n"
           "preconditioner     = ilu            # ilu | jacobi | none\n"
           "gaussian_start     = yes            # the Gaussian start vector of Algorithm 5\n"
           "# eigenvalue_tolerance = 1e-10   residual_tolerance = 1e-8   linear_tolerance = 1e-12 (E_h)\n"
           "# max_iterations = 1000   max_linear_iterations = 10000   jd_inner_iterations = 15\n"
           "# davidson_inner_iterations = 0   subspace_size = 0 (automatic)   threads = 0 (all cores)\n";
}

}  // namespace psilab
