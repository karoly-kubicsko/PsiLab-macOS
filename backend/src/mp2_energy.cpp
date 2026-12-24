// ΨLab 29.0: MP2 energies with little memory (see mp2_energy.h).
#include "psilab/mp2_energy.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "psilab/gto_integrals.h"
#include "psilab/job.h"
#include "psilab/mo_integrals.h"
#include "psilab/parallel.h"

namespace psilab {

namespace {

// Rates per thread, measured with H2O in cc-pVQZ and cc-pV5Z (2.1 GHz x86-64)
constexpr double kShortSumsPerSecond = 1.0e9;   // integral times occupied orbital
constexpr double kProductsPerSecond = 2.4e9;    // matrix products

constexpr double kProgramBytes = 32.0 * 1048576.0;  // the program itself and the matrices of the SCF

// Work memory of the integral code of one thread, SCF and transformation (measured: 12 MB with h functions, 47 MB with i
// functions): four times its largest array, for the shell quartet with four functions of the highest l.
double engine_bytes(std::size_t largest_pair) {
    const int l = static_cast<int>(std::lround((std::sqrt(static_cast<double>(largest_pair)) - 1.0) / 2.0));
    auto cartesian = [](int k) { return 0.5 * (k + 1) * (k + 2); };
    double values = 0.0;
    for (int e = 0; e <= 2 * l; ++e)
        for (int f = 0; f <= 2 * l; ++f) values += cartesian(e) * cartesian(f) * (4 * l - e - f + 1);
    return 4.0 * 8.0 * values;
}

struct Plan {
    std::size_t per_batch = 0;  // occupied orbitals (of both spins) in one pass
    MP2Size size;
};

// occ, vir: a closed shell has one set
Plan make_plan(const std::vector<std::size_t>& occ, const std::vector<std::size_t>& vir, std::size_t N, std::size_t nab, int threads,
               double limit_mb) {
    const double pairs = 0.5 * static_cast<double>(N) * static_cast<double>(N + 1), t = std::max(1, threads);
    double row = 0.0, products = 0.0, second = 0.0, all = 0.0;
    std::size_t total = 0;
    for (std::size_t s = 0; s < occ.size(); ++s) {
        const double o = static_cast<double>(occ[s]), v = static_cast<double>(vir[s]), n = static_cast<double>(N);
        total += occ[s];
        if (occ[s]) row = std::max(row, 8.0 * v * pairs);  // (ia|mu nu) of one i
        all += 8.0 * o * v * pairs;
        for (std::size_t q = s; q < occ.size(); ++q) {
            products = std::max(products, 8.0 * v * static_cast<double>(occ[q] * vir[q]));  // (ia|jb) of one i
            second += o * v * static_cast<double>(occ[q]) * n * (n + static_cast<double>(vir[q]));
        }
        second += pairs * n * o * v;
    }
    if (occ.size() > 1) products *= 2.0;
    const double n = static_cast<double>(N);
    // per thread: the quarter-transformed integrals of a shell pair, and one unpacked row with its products
    const double buffers = kProgramBytes + t * (engine_bytes(nab) + 8.0 * (2.0 * static_cast<double>(nab) * n * static_cast<double>(total) + 3.0 * n * n));
    Plan p;
    const double limit = limit_mb * 1048576.0, fixed = products + buffers;
    p.per_batch = total;
    double rows = all;
    if (fixed + all > limit && total > 1) {
        p.per_batch = static_cast<std::size_t>(std::max(1.0, std::floor((limit - fixed) / std::max(row, 1.0))));
        p.per_batch = std::min(p.per_batch, total);
        rows = std::min(all, row * static_cast<double>(p.per_batch));
    }
    p.size.passes = p.per_batch ? static_cast<int>((total + p.per_batch - 1) / p.per_batch) : 1;
    p.size.memory_bytes = fixed + rows;
    p.size.seconds = (2.0 * static_cast<double>(total) * pairs * pairs / kShortSumsPerSecond + second / kProductsPerSecond) / t;
    return p;
}

// Semicanonical orbitals of one spin: f_oo and f_vv diagonal.
struct SpinOrbitals {
    std::size_t o = 0, v = 0;
    std::vector<double> Co, Cv;  // N x o, N x v (row-major)
    std::vector<double> eo, ev;
    double singles = 0.0, singles_norm = 0.0;  // sum f_ia^2 / D, sum (f_ia / D)^2
};

SpinOrbitals canonical_orbitals(const Matrix& C, const std::vector<double>& energies, std::size_t o) {
    SpinOrbitals s;
    const std::size_t N = C.rows(), n = C.cols();
    s.o = o;
    s.v = n - o;
    s.Co.resize(N * s.o);
    s.Cv.resize(N * s.v);
    for (std::size_t mu = 0; mu < N; ++mu)
        for (std::size_t p = 0; p < n; ++p) (p < o ? s.Co[mu * s.o + p] : s.Cv[mu * s.v + p - o]) = C(mu, p);
    s.eo.assign(energies.begin(), energies.begin() + static_cast<std::ptrdiff_t>(o));
    s.ev.assign(energies.begin() + static_cast<std::ptrdiff_t>(o), energies.begin() + static_cast<std::ptrdiff_t>(n));
    return s;
}

SpinOrbitals semicanonical_orbitals(const Matrix& C, const Matrix& F, std::size_t o) {
    const std::size_t N = C.rows(), n = C.cols(), v = n - o;
    // f = C^T F C
    std::vector<double> FC(N * n), f(n * n);
    if (n) {
        gemm(false, false, N, n, N, 1.0, F.data(), N, C.data(), n, 0.0, FC.data(), n);
        gemm(true, false, n, n, N, 1.0, C.data(), n, FC.data(), n, 0.0, f.data(), n);
    }
    Matrix U(n, n);
    std::vector<double> energies(n);
    for (int block = 0; block < 2; ++block) {
        const std::size_t first = block ? o : 0, size = block ? v : o;
        if (!size) continue;
        Matrix b(size, size);
        for (std::size_t p = 0; p < size; ++p)
            for (std::size_t q = 0; q < size; ++q) b(p, q) = 0.5 * (f[(first + p) * n + first + q] + f[(first + q) * n + first + p]);
        const EigenResult e = symmetric_eigen(b);
        for (std::size_t k = 0; k < size; ++k) {
            energies[first + k] = e.values[k];
            for (std::size_t p = 0; p < size; ++p) U(first + p, first + k) = e.vectors(p, k);
        }
    }
    Matrix T(N, n);
    if (n) gemm(false, false, N, n, n, 1.0, C.data(), n, U.data(), n, 0.0, T.data(), n);
    SpinOrbitals s = canonical_orbitals(T, energies, o);
    for (std::size_t i = 0; i < o; ++i)
        for (std::size_t a = 0; a < v; ++a) {
            double x = 0.0;
            for (std::size_t p = 0; p < o; ++p) {
                double y = 0.0;
                for (std::size_t q = 0; q < v; ++q) y += f[p * n + o + q] * U(o + q, o + a);
                x += U(p, i) * y;
            }
            const double t = x / (s.eo[i] - s.ev[a]);
            s.singles += x * t;
            s.singles_norm += t * t;
        }
    return s;
}

// Consecutive occupied orbitals of one spin in a pass, and their integrals X[(i a)][mu >= nu].
struct Block {
    int spin = 0;
    std::size_t first = 0, count = 0;
    std::vector<double> X;
};

// (ia|mu nu) of all blocks in one pass over the shell quartets
void half_transform(const BasisSet& basis, const ShellPairList& pairs, const std::vector<SpinOrbitals>& orbitals,
                    std::vector<Block>& blocks, int threads) {
    const std::size_t N = static_cast<std::size_t>(basis.n_functions), npair = N * (N + 1) / 2;
    for (Block& b : blocks) b.X.assign(b.count * orbitals[static_cast<std::size_t>(b.spin)].v * npair, 0.0);
    std::atomic<std::size_t> next{0};
    const std::size_t npairs = pairs.pairs.size();
    run_parallel(threads, [&](int) {
        EriEngine engine(basis);
        std::vector<std::vector<double>> Q(blocks.size());  // [lambda][mu nu][i]
        std::vector<double> R;                               // [a][mu nu][i]
        for (std::size_t k; (k = next++) < npairs;) {
            check_cancelled();
            const ShellPair& bra = pairs.pairs[npairs - 1 - k];
            if (bra.prims.empty()) continue;
            const Shell& A = basis.shells[static_cast<std::size_t>(bra.a)];
            const Shell& B = basis.shells[static_cast<std::size_t>(bra.b)];
            const std::size_t na = static_cast<std::size_t>(A.size()), nb = static_cast<std::size_t>(B.size()), nab = na * nb;
            for (std::size_t q = 0; q < blocks.size(); ++q) Q[q].assign(N * nab * blocks[q].count, 0.0);
            for (const ShellPair& ket : pairs.pairs) {
                if (ket.prims.empty()) continue;
                const Shell& Cs = basis.shells[static_cast<std::size_t>(ket.a)];
                const Shell& Ds = basis.shells[static_cast<std::size_t>(ket.b)];
                const double* v = engine.compute(bra, ket);
                const std::size_t nc = static_cast<std::size_t>(Cs.size()), nd = static_cast<std::size_t>(Ds.size());
                const std::size_t c0 = static_cast<std::size_t>(Cs.first_function), d0 = static_cast<std::size_t>(Ds.first_function);
                for (std::size_t q = 0; q < blocks.size(); ++q) {
                    const SpinOrbitals& s = orbitals[static_cast<std::size_t>(blocks[q].spin)];
                    const std::size_t ni = blocks[q].count, first = blocks[q].first;
                    for (std::size_t c = 0; c < nc; ++c)
                        for (std::size_t d = 0; d < nd; ++d) {
                            const std::size_t l = c0 + c, m = d0 + d;
                            const double *Cl = s.Co.data() + l * s.o + first, *Cm = s.Co.data() + m * s.o + first;
                            double *Ql = Q[q].data() + l * nab * ni, *Qm = Q[q].data() + m * nab * ni;
                            for (std::size_t ab = 0; ab < nab; ++ab) {
                                const double x = v[ab * nc * nd + c * nd + d];
                                for (std::size_t i = 0; i < ni; ++i) Ql[ab * ni + i] += x * Cm[i];
                                if (ket.a != ket.b)
                                    for (std::size_t i = 0; i < ni; ++i) Qm[ab * ni + i] += x * Cl[i];
                            }
                        }
                }
            }
            for (std::size_t q = 0; q < blocks.size(); ++q) {
                const SpinOrbitals& s = orbitals[static_cast<std::size_t>(blocks[q].spin)];
                const std::size_t ni = blocks[q].count;
                R.resize(s.v * nab * ni);
                gemm(true, false, s.v, nab * ni, N, 1.0, s.Cv.data(), s.v, Q[q].data(), nab * ni, 0.0, R.data(), nab * ni);
                for (std::size_t a = 0; a < na; ++a)
                    for (std::size_t b = 0; b < nb; ++b) {
                        const std::size_t mu = static_cast<std::size_t>(A.first_function) + a, nu = static_cast<std::size_t>(B.first_function) + b;
                        if (bra.a == bra.b && mu < nu) continue;
                        const std::size_t column = MOIntegrals::pair(mu, nu), ab = a * nb + b;
                        for (std::size_t e = 0; e < s.v; ++e)
                            for (std::size_t i = 0; i < ni; ++i)
                                blocks[q].X[(i * s.v + e) * npair + column] = R[(e * nab + ab) * ni + i];
                    }
            }
        }
    });
}

struct Sums {
    double energy = 0.0, norm = 0.0;
};

// The pairs (i, all j) of one block and one spin of j: `closed`: both spins in one sum
Sums pair_energies(const Block& block, std::size_t i, const SpinOrbitals& s, const SpinOrbitals& t, bool same, bool closed, std::size_t N,
                   int threads) {
    const std::size_t npair = N * (N + 1) / 2;
    std::vector<double> W(s.v * t.o * t.v);  // (ia|jb) as [a][j][b]
    std::atomic<std::size_t> next{0};
    run_parallel(threads, [&](int) {
        std::vector<double> Y(N * N), T(N * t.o);
        for (std::size_t a; (a = next++) < s.v;) {
            check_cancelled();
            const double* row = block.X.data() + (i * s.v + a) * npair;
            for (std::size_t mu = 0; mu < N; ++mu)
                for (std::size_t nu = 0; nu <= mu; ++nu) Y[mu * N + nu] = Y[nu * N + mu] = row[mu * (mu + 1) / 2 + nu];
            gemm(false, false, N, t.o, N, 1.0, Y.data(), N, t.Co.data(), t.o, 0.0, T.data(), t.o);
            gemm(true, false, t.o, t.v, N, 1.0, T.data(), t.o, t.Cv.data(), t.v, 0.0, W.data() + a * t.o * t.v, t.v);
        }
    });
    std::vector<Sums> part(s.v);
    const double ei = s.eo[block.first + i];
    parallel_chunks(threads, static_cast<int>(s.v), [&](int chunk) {
        const std::size_t a = static_cast<std::size_t>(chunk);
        Sums p;
        for (std::size_t j = 0; j < t.o; ++j)
            for (std::size_t b = 0; b < t.v; ++b) {
                const double D = ei + t.eo[j] - s.ev[a] - t.ev[b], K = W[(a * t.o + j) * t.v + b];
                if (!same) {
                    p.energy += K * K / D;
                    p.norm += K * K / (D * D);
                    continue;
                }
                const double X = W[(b * t.o + j) * t.v + a], A = K - X;  // (ia|jb) - (ib|ja)
                p.energy += closed ? K * (K + A) / D : 0.5 * K * A / D;
                p.norm += (closed ? K * K + 0.5 * A * A : 0.25 * A * A) / (D * D);
            }
        part[a] = p;
    });
    Sums sum;
    for (const Sums& p : part) {
        sum.energy += p.energy;
        sum.norm += p.norm;
    }
    return sum;
}

double choose2(double n) { return 0.5 * n * (n - 1.0); }

}  // namespace

int largest_shell_pair(const BasisSet& basis) {
    int size = 1;
    for (const Shell& s : basis.shells) size = std::max(size, s.size());
    return size * size;
}

MP2Size estimate_mp2_energy(const int occ[2], const int vir[2], bool closed, int n_basis, int largest_pair, int threads,
                            double limit_mb) {
    std::vector<std::size_t> o, v;
    for (int s = 0; s < (closed ? 1 : 2); ++s) {
        o.push_back(static_cast<std::size_t>(std::max(0, occ[s])));
        v.push_back(static_cast<std::size_t>(std::max(0, vir[s])));
    }
    return make_plan(o, v, static_cast<std::size_t>(n_basis), static_cast<std::size_t>(largest_pair), threads, limit_mb).size;
}

SOResult run_mp2_energy(const BasisSet& basis, const RHFResult& scf, const SOOptions& opt, const SOProgress& progress) {
    const auto start = std::chrono::steady_clock::now();
    const int threads = resolve_threads(opt.threads);
    const std::size_t N = static_cast<std::size_t>(basis.n_functions);
    const bool closed = scf.reference == "RHF";
    std::vector<SpinOrbitals> orbitals;
    if (closed) {
        orbitals.push_back(canonical_orbitals(scf.C, scf.orbital_energies, static_cast<std::size_t>(scf.n_occupied)));
    } else {
        orbitals.push_back(semicanonical_orbitals(scf.C, scf.Fa, static_cast<std::size_t>(scf.n_alpha)));
        orbitals.push_back(semicanonical_orbitals(scf.beta_orbitals(), scf.Fb, static_cast<std::size_t>(scf.n_beta)));
    }
    std::vector<std::size_t> occ, vir;
    std::size_t electrons = 0;
    for (const SpinOrbitals& s : orbitals) {
        occ.push_back(s.o);
        vir.push_back(s.v);
        electrons += s.o * (closed ? 2 : 1);
    }
    if (!electrons) throw std::runtime_error("MP2 needs electrons");
    const Plan plan = make_plan(occ, vir, N, static_cast<std::size_t>(largest_shell_pair(basis)), threads, opt.memory_mb);

    Sums doubles;
    double singles = 0.0, singles_norm = 0.0;
    for (const SpinOrbitals& s : orbitals) {
        singles += s.singles;
        singles_norm += s.singles_norm;
    }
    const ShellPairList pairs = make_shell_pairs(basis);
    std::size_t spin = 0, orbital = 0;  // the next occupied orbital
    for (int pass = 0; pass < plan.size.passes; ++pass) {
        std::vector<Block> blocks;
        for (std::size_t left = plan.per_batch; left > 0 && spin < orbitals.size();) {
            Block b;
            b.spin = static_cast<int>(spin);
            b.first = orbital;
            b.count = orbitals[spin].v ? std::min(left, orbitals[spin].o - orbital) : 0;
            left -= b.count;
            orbital += b.count;
            if (orbital == orbitals[spin].o || !orbitals[spin].v) {
                ++spin;
                orbital = 0;
            }
            if (b.count) blocks.push_back(std::move(b));
        }
        if (blocks.empty()) continue;
        report_progress(JobStage::Transformation, pass + 1);
        half_transform(basis, pairs, orbitals, blocks, threads);
        report_progress(JobStage::CoupledCluster, pass + 1, scf.total_energy + singles + doubles.energy);
        for (const Block& b : blocks)
            for (std::size_t i = 0; i < b.count; ++i)
                for (std::size_t t = static_cast<std::size_t>(b.spin); t < orbitals.size(); ++t) {
                    const Sums s = pair_energies(b, i, orbitals[static_cast<std::size_t>(b.spin)], orbitals[t], t == static_cast<std::size_t>(b.spin),
                                                 closed, N, threads);
                    doubles.energy += s.energy;
                    doubles.norm += s.norm;
                }
    }

    SOResult r;
    r.method = "MP2";
    r.reference = scf.reference;
    r.converged = true;
    r.iterations = 1;
    r.reference_energy = scf.total_energy;
    r.correlation_energy = singles + doubles.energy;
    r.total_energy = r.reference_energy + r.correlation_energy;
    r.terms.push_back({"E(2)", r.correlation_energy});
    const double oa = static_cast<double>(occ[0]), ob = static_cast<double>(closed ? occ[0] : occ[1]);
    const double va = static_cast<double>(vir[0]), vb = static_cast<double>(closed ? vir[0] : vir[1]);
    r.amplitudes.push_back({"T1(1)", 1, std::sqrt(singles_norm), oa * va + ob * vb});
    r.amplitudes.push_back({"T2(1)", 2, std::sqrt(doubles.norm), choose2(oa) * choose2(va) + choose2(ob) * choose2(vb) + oa * ob * va * vb});
    r.t1_diagnostic = std::sqrt(singles_norm / static_cast<double>(electrons));
    r.passes = plan.size.passes;
    r.occupied_integrals = true;
    SOIteration it;
    it.iteration = 1;
    it.energy = r.total_energy;
    it.stage = "MP order 1 amplitudes";
    r.history.push_back(it);
    if (progress) progress(it);
    r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return r;
}

}  // namespace psilab
