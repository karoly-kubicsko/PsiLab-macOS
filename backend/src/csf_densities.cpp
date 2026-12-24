// ΨLab 29.0: densities and responses of Full-CI vectors in CSFs (see csf_ci.h).
//
// The vectors are expanded in determinants, and every density is a sum of matrix products of intermediates with one or two
// electrons less, in blocks of the representations:
//   one particle     A(p; K, J) = <K| a_p |I> C(I, J),       D_pq = sum A_x(p) A_y(q)
//   same spin        B(pr; K, J) = <K| a_r a_p |I> C(I, J),  <a+_p a+_r a_s a_q> = sum B_x(pr) B_y(qs)
//   opposite spin    D(K; pr) (opposite_columns),            <a+_pa a+_rb a_sb a_qa> = sum D_x(pr) D_y(qs)
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <list>
#include <memory>
#include <numeric>
#include <stdexcept>

#include "psilab/ci_davidson.h"
#include "psilab/csf_ci.h"
#include "psilab/csf_strings.h"
#include "psilab/gto_integrals.h"
#include "psilab/helpers.h"
#include "psilab/job.h"
#include "psilab/parallel.h"

namespace psilab {

using namespace ci;

namespace {

constexpr double kBatchBytes = 64.0 * 1048576.0;

struct Expanded {  // a part of a vector in determinants
    int irrep;
    std::vector<double> d;
};

std::vector<Expanded> expanded(const CSFState& state, const CSFVector& v, int threads) {
    std::vector<Expanded> e;
    for (const auto& [g, c] : v.parts) {
        e.push_back({g, {}});
        CSFBasis(state.strings, g, threads).to_determinants(c, e.back().d);
    }
    return e;
}

// C(I, J) of the spin s: a row of the vector for alpha, a column for beta; the strings are given by representation and position.
struct Line {
    const double* first;
    std::size_t step;
};
Line line_of(const SymmetricStrings& S, const Expanded& v, int s, int g, std::size_t position) {
    if (s == 0) return {v.d.data() + S.block(v.irrep, g) + position * S.columns(g ^ v.irrep), 1};
    const int a = g ^ v.irrep;
    return {v.d.data() + S.block(v.irrep, a) + position, S.columns(g)};
}

// D += <x| a+_p a_q |y> for one spin
void one_particle(const SymmetricStrings& S, int s, const Expanded& x, const Expanded& y, int threads, Matrix& D) {
    if ((s ? S.nb : S.na) == 0) return;
    const std::size_t h = static_cast<std::size_t>(S.order);
    const StringBlocks& K = *S.minus[static_cast<std::size_t>(s)];
    const Creations& c = *S.creations[static_cast<std::size_t>(s)];
    const StringBlocks& other = *S.full[static_cast<std::size_t>(1 - s)];
    std::vector<double> Ax, Ay, W;
    for (std::size_t k = 0; k < h; ++k)
        for (std::size_t gp = 0; gp < h; ++gp) {
            const int go = static_cast<int>(k ^ gp) ^ x.irrep, gq = static_cast<int>(gp) ^ x.irrep ^ y.irrep;  // the other spin's strings; q
            const auto &p = S.orbitals[gp], &q = S.orbitals[static_cast<std::size_t>(gq)];
            const auto& Ks = K.strings[k];
            const std::size_t length = other.count(go);
            if (p.empty() || q.empty() || Ks.empty() || length == 0) continue;
            const std::size_t batch = std::max<std::size_t>(1, static_cast<std::size_t>(kBatchBytes / (8.0 * static_cast<double>((p.size() + q.size()) * length))));
            for (std::size_t k0 = 0; k0 < Ks.size(); k0 += batch) {
                const std::size_t nk = std::min(batch, Ks.size() - k0), columns = nk * length;
                auto fill = [&](const Expanded& v, std::size_t g, std::size_t n, std::vector<double>& A) {
                    A.assign(n * columns, 0.0);
                    for (std::size_t i = 0; i < nk; ++i) {
                        const std::size_t L = Ks[k0 + i] * h + g;
                        for (std::uint32_t t = c.offset[L]; t < c.offset[L + 1]; ++t) {
                            const Line l = line_of(S, v, s, static_cast<int>(k ^ g), c.items[t].target);
                            double* a = A.data() + (S.local[c.items[t].orbital] * nk + i) * length;
                            for (std::size_t j = 0; j < length; ++j) a[j] = c.items[t].sign * l.first[j * l.step];
                        }
                    }
                };
                fill(x, gp, p.size(), Ax);
                fill(y, static_cast<std::size_t>(gq), q.size(), Ay);
                W.assign(p.size() * q.size(), 0.0);
                gemm(false, true, p.size(), q.size(), columns, 1.0, Ax.data(), columns, Ay.data(), columns, 0.0, W.data(), q.size(), threads);
                for (std::size_t a = 0; a < p.size(); ++a)
                    for (std::size_t b = 0; b < q.size(); ++b) D(p[a], q[b]) += W[a * q.size() + b];
            }
        }
}

struct OrbitalPair {
    std::uint16_t p, r;
};

// f(p, q, r, s, <x| a+_p a+_r a_s a_q |y>) for one spin and all p > r, q > s
template <class F>
void same_spin(const SymmetricStrings& S, int s, const Expanded& x, const Expanded& y, int threads, F f) {
    const int N = s ? S.nb : S.na, h = S.order;
    if (N < 2) return;
    const StringBlocks& K1 = *S.minus[static_cast<std::size_t>(s)];
    const Creations& c1 = *S.creations[static_cast<std::size_t>(s)];
    const StringBlocks K2(S.irrep, h, N - 2);
    const Creations c2 = string_creations(K2, K1, S.irrep, h);
    const StringBlocks& other = *S.full[static_cast<std::size_t>(1 - s)];
    // the pairs p > r of every representation, and their positions
    std::vector<std::vector<OrbitalPair>> pairs(static_cast<std::size_t>(h));
    std::vector<std::uint32_t> at(static_cast<std::size_t>(S.n) * static_cast<std::size_t>(S.n), 0);
    for (int p = 0; p < S.n; ++p)
        for (int r = 0; r < p; ++r) {
            auto& list = pairs[static_cast<std::size_t>(S.irrep[static_cast<std::size_t>(p)] ^ S.irrep[static_cast<std::size_t>(r)])];
            at[static_cast<std::size_t>(p) * static_cast<std::size_t>(S.n) + static_cast<std::size_t>(r)] = static_cast<std::uint32_t>(list.size());
            list.push_back({static_cast<std::uint16_t>(p), static_cast<std::uint16_t>(r)});
        }
    std::vector<std::vector<double>> V(static_cast<std::size_t>(h));
    const int shift = x.irrep ^ y.irrep;
    for (int z = 0; z < h; ++z) V[static_cast<std::size_t>(z)].assign(pairs[static_cast<std::size_t>(z)].size() * pairs[static_cast<std::size_t>(z ^ shift)].size(), 0.0);
    std::vector<double> Bx, By;
    for (int k = 0; k < h; ++k)
        for (int go = 0; go < h; ++go) {  // the strings of the other spin
            const int zx = k ^ go ^ x.irrep, zy = k ^ go ^ y.irrep;
            const std::size_t mx = pairs[static_cast<std::size_t>(zx)].size(), my = pairs[static_cast<std::size_t>(zy)].size(), length = other.count(go);
            const auto& Ks = K2.strings[static_cast<std::size_t>(k)];
            if (mx == 0 || my == 0 || length == 0 || Ks.empty()) continue;
            const std::size_t batch = std::max<std::size_t>(1, static_cast<std::size_t>(kBatchBytes / (8.0 * static_cast<double>((mx + my) * length))));
            for (std::size_t k0 = 0; k0 < Ks.size(); k0 += batch) {
                check_cancelled();
                const std::size_t nk = std::min(batch, Ks.size() - k0), columns = nk * length;
                auto fill = [&](const Expanded& v, int z, std::size_t m, std::vector<double>& B) {
                    B.assign(m * columns, 0.0);
                    parallel_chunks(m * columns < 50000 ? 1 : threads, nk, [&](std::size_t i) {
                        for (int gr = 0; gr < h; ++gr) {
                            const std::size_t L = Ks[k0 + i] * static_cast<std::size_t>(h) + static_cast<std::size_t>(gr);
                            for (std::uint32_t t = c2.offset[L]; t < c2.offset[L + 1]; ++t) {
                                const StringStep& r = c2.items[t];  // a+_r |K2> = |K1>
                                const std::size_t K = K1.strings[static_cast<std::size_t>(k ^ gr)][r.target];
                                const std::size_t M = K * static_cast<std::size_t>(h) + static_cast<std::size_t>(z ^ gr);
                                for (std::uint32_t u = c1.offset[M]; u < c1.offset[M + 1]; ++u) {
                                    const StringStep& p = c1.items[u];
                                    if (p.orbital < r.orbital) continue;
                                    const Line l = line_of(S, v, s, k ^ z, p.target);
                                    double* b = B.data() + (at[static_cast<std::size_t>(p.orbital) * static_cast<std::size_t>(S.n) + r.orbital] * nk + i) * length;
                                    const double sign = p.sign * r.sign;
                                    for (std::size_t j = 0; j < length; ++j) b[j] = sign * l.first[j * l.step];
                                }
                            }
                        }
                    });
                };
                fill(x, zx, mx, Bx);
                fill(y, zy, my, By);
                gemm(false, true, mx, my, columns, 1.0, Bx.data(), columns, By.data(), columns, 1.0, V[static_cast<std::size_t>(zx)].data(), my, threads);
            }
        }
    for (int z = 0; z < h; ++z) {
        const auto &a = pairs[static_cast<std::size_t>(z)], &b = pairs[static_cast<std::size_t>(z ^ shift)];
        for (std::size_t i = 0; i < a.size(); ++i)
            for (std::size_t j = 0; j < b.size(); ++j) f(a[i].p, b[j].p, a[i].r, b[j].r, V[static_cast<std::size_t>(z)][i * b.size() + j]);
    }
}

// f(p, q, r, s, <x| a+_p,alpha a+_r,beta a_s,beta a_q,alpha |y>). With holes as linking states (csf_strings.h) the products
// of the intermediates are <x| a_p,alpha a+_q,alpha a_r,beta a+_s,beta |y>, and a+_q a_p = delta_pq - a_p a+_q.
template <class F>
void opposite_spin(const SymmetricStrings& S, const Expanded& x, const Expanded& y, int threads, F g) {
    if (S.nb == 0) return;
    const auto f = [&](std::size_t p, std::size_t q, std::size_t r, std::size_t s, double w) {
        if (S.holes) g(q, p, s, r, w);
        else g(p, q, r, s, w);
    };
    if (S.holes) {
        const std::size_t n = static_cast<std::size_t>(S.n);
        Matrix D[2] = {Matrix(n, n), Matrix(n, n)};
        for (int s = 0; s < 2; ++s) one_particle(S, s, x, y, threads, D[s]);
        const double overlap = x.irrep == y.irrep ? dot(x.d, y.d) : 0.0;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t r = 0; r < n; ++r) {
                g(p, p, r, r, -overlap);
                for (std::size_t s = 0; s < n; ++s) {
                    g(p, p, r, s, D[1](r, s));
                    g(r, s, p, p, D[0](r, s));
                }
            }
    }
    const int h = S.order, shift = x.irrep ^ y.irrep;
    std::vector<std::vector<double>> W(static_cast<std::size_t>(h));
    for (int z = 0; z < h; ++z) W[static_cast<std::size_t>(z)].assign(S.pairs(z) * S.pairs(z ^ shift), 0.0);
    std::vector<double> Dx, Dy;
    std::vector<std::size_t> column;
    for (int ka = 0; ka < h; ++ka)
        for (int kb = 0; kb < h; ++kb) {
            const int z = x.irrep ^ ka ^ kb;
            const std::size_t nx = S.pairs(z), ny = S.pairs(z ^ shift), As = S.link[0]->count(ka), Bs = S.link[1]->count(kb);
            if (nx == 0 || ny == 0 || As == 0 || Bs == 0) continue;
            const std::size_t batch = std::max<std::size_t>(1, static_cast<std::size_t>(kBatchBytes / (8.0 * static_cast<double>((nx + ny) * Bs))));
            for (std::size_t a0 = 0; a0 < As; a0 += batch) {
                check_cancelled();
                const std::size_t a1 = std::min(As, a0 + batch), columns = (a1 - a0) * Bs;
                column.resize(a1 - a0);
                for (std::size_t a = a0; a < a1; ++a) column[a - a0] = (a - a0) * Bs;
                Dx.assign(columns * nx, 0.0);
                opposite_columns(S, x.irrep, x.d.data(), ka, kb, a0, a1, false, column, Dx.data(), threads);
                const bool same = &x == &y;
                if (!same) {
                    Dy.assign(columns * ny, 0.0);
                    opposite_columns(S, y.irrep, y.d.data(), ka, kb, a0, a1, false, column, Dy.data(), threads);
                }
                gemm(true, false, nx, ny, columns, 1.0, Dx.data(), nx, same ? Dx.data() : Dy.data(), ny, 1.0, W[static_cast<std::size_t>(z)].data(), ny, threads);
            }
        }
    const std::size_t n = static_cast<std::size_t>(S.n);
    for (int z = 0; z < h; ++z) {
        const std::size_t ny = S.pairs(z ^ shift);
        for (std::size_t p = 0; p < n; ++p) {
            const auto& rs = S.orbitals[static_cast<std::size_t>(S.irrep[p] ^ z)];
            for (std::size_t r = 0; r < rs.size(); ++r) {
                const double* w = W[static_cast<std::size_t>(z)].data() + (S.pair_row(z, p) + r) * ny;
                for (std::size_t q = 0; q < n; ++q) {
                    const auto& ss = S.orbitals[static_cast<std::size_t>(S.irrep[q] ^ z ^ shift)];
                    for (std::size_t s = 0; s < ss.size(); ++s) f(p, q, rs[r], ss[s], w[S.pair_row(z ^ shift, q) + s]);
                }
            }
        }
    }
}

// f(part of x, part of y); x and y may be the same vector
template <class F>
void each_pair(const std::vector<Expanded>& x, const std::vector<Expanded>& y, F f) {
    for (const Expanded& a : x)
        for (const Expanded& b : y) f(a, b);
}

void one_particle_densities(const CSFState& state, const std::vector<Expanded>& x, const std::vector<Expanded>& y, int threads, Matrix D[2]) {
    const SymmetricStrings& S = *state.strings;
    const std::size_t n = static_cast<std::size_t>(S.n);
    for (int s = 0; s < 2; ++s) {
        Matrix g(n, n);
        if (s == 1 && S.same()) {
            D[1] = D[0];  // singlets: C = C^T
            continue;
        }
        each_pair(x, y, [&](const Expanded& a, const Expanded& b) { one_particle(S, s, a, b, threads, g); });
        D[s] = Matrix(n, n);
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q) D[s](p, q) = 0.5 * (g(p, q) + g(q, p));
    }
}

}  // namespace

void csf_one_particle_densities(const CSFState& state, const CSFVector& x, const CSFVector& y, int threads, Matrix D[2]) {
    const int nt = resolve_threads(threads);
    const std::vector<Expanded> a = expanded(state, x, nt);
    if (&x == &y) one_particle_densities(state, a, a, nt, D);
    else one_particle_densities(state, a, expanded(state, y, nt), nt, D);
}

CorrelatedDensity csf_densities(const CSFState& state, const CSFVector& x, const CSFVector& y, int threads) {
    const SymmetricStrings& S = *state.strings;
    if (!S.same()) throw std::invalid_argument("csf_densities: closed shell (n_alpha == n_beta) only");
    const int nt = resolve_threads(threads);
    const std::size_t n = static_cast<std::size_t>(S.n);
    const std::vector<Expanded> a = expanded(state, x, nt), other = &x == &y ? std::vector<Expanded>() : expanded(state, y, nt);
    const std::vector<Expanded>& b = &x == &y ? a : other;
    CorrelatedDensity d;
    Matrix D[2];
    one_particle_densities(state, a, b, nt, D);
    d.D = Matrix(n, n);
    for (std::size_t p = 0; p < n; ++p)
        for (std::size_t q = 0; q < n; ++q) d.D(p, q) = D[0](p, q) + D[1](p, q);
    d.G = Packed4(n);  // G = 1/2 sum over spins <a+_p a+_r a_s a_q>; add_raw() sums over the permutations
    each_pair(a, b, [&](const Expanded& u, const Expanded& v) {
        opposite_spin(S, u, v, nt, [&](std::size_t p, std::size_t q, std::size_t r, std::size_t s, double w) { d.G.add_raw(p, q, r, s, w); });
        same_spin(S, 0, u, v, nt, [&](std::size_t p, std::size_t q, std::size_t r, std::size_t s, double w) {
            d.G.add_raw(p, q, r, s, 2.0 * w);
            d.G.add_raw(p, s, r, q, -2.0 * w);
        });
    });
    return d;
}

SODensities csf_spin_densities(const CSFState& state, const CSFVector& x, const CSFVector& y, int threads) {
    const SymmetricStrings& S = *state.strings;
    const int nt = resolve_threads(threads);
    const std::size_t n = static_cast<std::size_t>(S.n), n4 = n * n * n * n;
    const std::vector<Expanded> a = expanded(state, x, nt), other = &x == &y ? std::vector<Expanded>() : expanded(state, y, nt);
    const std::vector<Expanded>& b = &x == &y ? a : other;
    SODensities d;
    d.n[0] = d.n[1] = S.n;
    d.lambda_converged = true;
    one_particle_densities(state, a, b, nt, d.D);
    d.Gaa.assign(n4, 0.0);
    d.Gbb.assign(n4, 0.0);
    d.Gab.assign(n4, 0.0);
    // G[p][q][r][s], symmetrised in x and y
    auto add = [&](std::vector<double>& G, std::size_t p, std::size_t q, std::size_t r, std::size_t s, double w) {
        G[((p * n + q) * n + r) * n + s] += 0.5 * w;
        G[((q * n + p) * n + s) * n + r] += 0.5 * w;
    };
    each_pair(a, b, [&](const Expanded& u, const Expanded& v) {
        opposite_spin(S, u, v, nt, [&](std::size_t p, std::size_t q, std::size_t r, std::size_t s, double w) { add(d.Gab, p, q, r, s, w); });
        for (int spin = 0; spin < 2; ++spin) {
            std::vector<double>& G = spin ? d.Gbb : d.Gaa;
            same_spin(S, spin, u, v, nt, [&](std::size_t p, std::size_t q, std::size_t r, std::size_t s, double w) {
                add(G, p, q, r, s, 0.5 * w);
                add(G, r, s, p, q, 0.5 * w);
                add(G, p, s, r, q, -0.5 * w);
                add(G, r, q, p, s, -0.5 * w);
            });
        }
    });
    return d;
}

// ------------------------------------------------------------------ responses

namespace {

// f(i, t) for i = 0 ... n - 1 in parallel, t: m numbers of its own thread
template <class F>
void for_each_row(int threads, std::size_t n, std::size_t m, F f) {
    const std::size_t parts = 64;
    parallel_chunks(n * m < 50000 ? 1 : threads, parts, [&](std::size_t c) {
        std::vector<double> t(m);
        for (std::size_t i = c * n / parts; i < (c + 1) * n / parts; ++i) f(i, t);
    });
}

}  // namespace

CSFResponse csf_responses(const MOIntegrals& mo, const CSFState& state, std::size_t count, const std::function<MOIntegrals(std::size_t)>& perturbation,
                          int threads, double memory_limit_mb, double tol, int max_iter) {
    const int nt = resolve_threads(threads);
    const SymmetricStrings& S = *state.strings;
    const double limit = memory_limit_mb * 1048576.0, E = state.electronic_energy;
    const bool singlet = S.same();
    const SymmetricOperator H(state.strings, mo, 0, singlet, nt, limit);
    struct Space {
        CSFBasis basis;
        std::vector<double> diagonal;
    };
    std::list<Space> spaces;  // the two used last
    auto space = [&](int g) -> const Space& {
        for (auto it = spaces.begin(); it != spaces.end(); ++it)
            if (it->basis.irrep() == g) {
                spaces.splice(spaces.begin(), spaces, it);
                return spaces.front();
            }
        if (spaces.size() > 1) spaces.pop_back();
        spaces.push_front({CSFBasis(state.strings, g, nt), {}});
        spaces.front().diagonal = spaces.front().basis.diagonal(mo);
        return spaces.front();
    };
    std::vector<double> state_determinants;
    space(state.irrep).basis.to_determinants(state.c, state_determinants);
    const std::size_t n = static_cast<std::size_t>(S.n);
    CSFResponse out;
    out.vectors.resize(count);
    out.energy_derivatives.assign(count, 0.0);
    std::vector<double> d, w;
    // the right-hand sides: for every representation the perturbations that contain it
    struct Side {
        std::size_t k;
        std::vector<double> b;
    };
    std::vector<std::vector<Side>> sides(static_cast<std::size_t>(S.order));
    for (std::size_t k = 0; k < count; ++k) {
        check_cancelled();
        report_progress(JobStage::Hessian, 7, 0.0, static_cast<double>(k + 1));
        const MOIntegrals Hk = perturbation(k);
        // the representations that the perturbation contains
        std::vector<double> size(static_cast<std::size_t>(S.order), 0.0);
        std::vector<int> pair_irrep;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q <= p; ++q) {
                pair_irrep.push_back(S.irrep[p] ^ S.irrep[q]);
                size[static_cast<std::size_t>(pair_irrep.back())] = std::max(size[static_cast<std::size_t>(pair_irrep.back())], std::fabs(Hk.h(p, q)));
            }
        for (std::size_t pq = 0; pq < pair_irrep.size(); ++pq) {
            const double* row = Hk.eri.data() + pq * Hk.stride;
            for (std::size_t rs = 0; rs <= pq; ++rs) {
                double& m = size[static_cast<std::size_t>(pair_irrep[pq] ^ pair_irrep[rs])];
                m = std::max(m, std::fabs(row[rs]));
            }
        }
        for (int g = 0; g < S.order; ++g) {
            if (size[static_cast<std::size_t>(g)] < 1.0e-11) continue;
            SymmetricOperator(state.strings, Hk, g, singlet, nt, limit).apply(state.irrep, state_determinants, w);
            const Space& T = space(state.irrep ^ g);
            if (T.basis.size() == 0) continue;
            Side side{k, {}};
            T.basis.from_determinants(w, side.b);
            if (g == 0) {
                const double e = dot(state.c, side.b);
                out.energy_derivatives[k] = e;
                axpy(-e, state.c, side.b);
            }
            for (double& v : side.b) v = -v;
            sides[static_cast<std::size_t>(g)].push_back(std::move(side));
        }
    }
    for (int g = 0; g < S.order; ++g) {
        std::vector<Side>& of = sides[static_cast<std::size_t>(g)];
        const std::size_t m = of.size();
        if (m == 0) continue;
        const int target = state.irrep ^ g;
        const Space& T = space(target);
        const std::size_t N = T.basis.size();
        // Displacements along arbitrary directions contain every representation, but only as many right-hand sides are linearly
        // independent as there are symmetry-adapted displacements in it: these are solved, the responses are their combinations.
        Matrix gram(m, m);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j <= i; ++j) gram(i, j) = gram(j, i) = dot(of[i].b, of[j].b);
        const Matrix U = symmetric_eigen(gram).vectors;
        auto combine = [&](bool back) {  // the vectors v_a = sum_k U(k, a) v_k, or back
            for_each_row(nt, N, m, [&](std::size_t i, std::vector<double>& t) {
                for (std::size_t a = 0; a < m; ++a) {
                    t[a] = 0.0;
                    for (std::size_t k = 0; k < m; ++k) t[a] += (back ? U(a, k) : U(k, a)) * of[k].b[i];
                }
                for (std::size_t a = 0; a < m; ++a) of[a].b[i] = t[a];
            });
        };
        if (m > 1) combine(false);
        // the part of a vector orthogonal to the state, and A y = (H - E) y in that space
        auto project = [&](std::vector<double>& v) {
            if (g == 0) axpy(-dot(state.c, v), state.c, v);
        };
        auto apply = [&](const std::vector<double>& y, std::vector<double>& Ay, double shift) {
            T.basis.to_determinants(y, d);
            H.apply(target, d, w);
            T.basis.from_determinants(w, Ay);
            axpy(-(E - shift), y, Ay);
            project(Ay);
        };
        std::vector<double> M(N);
        for (std::size_t i = 0; i < N; ++i) M[i] = 1.0 / std::max(std::fabs(T.diagonal[i] - E), state.chosen ? 1.0e-2 : 1.0e-4);
        auto precondition = [&](const std::vector<double>& v, std::vector<double>& u) {
            u.resize(N);
            for (std::size_t i = 0; i < N; ++i) u[i] = M[i] * v[i];
            project(u);
        };
        for (std::size_t a = m; a-- > 0;) {  // the longest first
            check_cancelled();
            std::vector<double>& b = of[a].b;
            const double bn = std::sqrt(dot(b, b));
            if (bn < tol) {  // depends on the others: y = 0 is accurate enough
                std::fill(b.begin(), b.end(), 0.0);
                continue;
            }
            std::vector<double> y, r, z(N), p, Ap;
            double rn = bn;
            int it = 0;
            // (H - E + shift) y = b; false: H - E is not positive
            auto solve = [&](double shift) {
                y.assign(N, 0.0);
                r = b;
                if (!state.chosen) {  // H - E is positive in the complement of the lowest state
                    precondition(r, z);
                    p = z;
                    double rz = dot(r, z);
                    for (it = 1; it <= max_iter; ++it) {
                        check_cancelled();
                        apply(p, Ap, shift);
                        const double pAp = dot(p, Ap);
                        if (!(pAp > 0.0)) return false;  // a state of the same energy
                        const double alpha = rz / pAp;
                        axpy(alpha, p, y);
                        axpy(-alpha, Ap, r);
                        rn = std::sqrt(dot(r, r));
                        if (rn < tol) break;
                        precondition(r, z);
                        const double next = dot(r, z), beta = next / rz;
                        rz = next;
                        for (std::size_t i = 0; i < N; ++i) p[i] = z[i] + beta * p[i];
                    }
                } else {  // MINRES with the positive preconditioner 1 / |H_ii - E|
                    std::vector<double> v0(N, 0.0), v1 = b, z1, z2, w0(N, 0.0), w1(N, 0.0), w2(N), Az;
                    precondition(v1, z1);
                    double g0 = 1.0, g1 = std::sqrt(std::max(dot(z1, v1), 0.0)), eta = g1, c0 = 1.0, c1 = 1.0, s0 = 0.0, s1 = 0.0;
                    const double first = g1;
                    for (it = 1; it <= max_iter && g1 > 0.0; ++it) {
                        check_cancelled();
                        for (double& v : z1) v /= g1;
                        apply(z1, Az, shift);
                        const double delta = dot(Az, z1);
                        std::vector<double> v2(N);
                        for (std::size_t i = 0; i < N; ++i) v2[i] = Az[i] - delta / g1 * v1[i] - (it > 1 ? g1 / g0 : 0.0) * v0[i];
                        precondition(v2, z2);
                        const double g2 = std::sqrt(std::max(dot(z2, v2), 0.0));
                        const double a0 = c1 * delta - c0 * s1 * g1, a1 = std::sqrt(a0 * a0 + g2 * g2), a2 = s1 * delta + c0 * c1 * g1, a3 = s0 * g1;
                        if (!(a1 > 0.0)) break;
                        const double c2 = a0 / a1, s2 = g2 / a1;
                        for (std::size_t i = 0; i < N; ++i) w2[i] = (z1[i] - a3 * w0[i] - a2 * w1[i]) / a1;
                        axpy(c2 * eta, w2, y);
                        eta = -s2 * eta;
                        w0.swap(w1);
                        w1.swap(w2);
                        v0.swap(v1);
                        v1.swap(v2);
                        z1.swap(z2);
                        g0 = g1;
                        g1 = g2;
                        c0 = c1;
                        c1 = c2;
                        s0 = s1;
                        s1 = s2;
                        // the residual itself, once its estimate is small
                        if (std::fabs(eta) * bn / first < tol || it % 25 == 0 || !(g1 > 0.0)) {
                            apply(y, Ap, shift);
                            for (std::size_t i = 0; i < N; ++i) r[i] = b[i] - Ap[i];
                            rn = std::sqrt(dot(r, r));
                            if (rn < tol) break;
                        }
                    }
                }
                return true;
            };
            // y . A y / y . y: if a state of (almost) the same energy dominates the solution, this is its distance (see kResponseShift)
            bool degenerate = false;
            const bool positive = solve(0.0);
            if (!positive || std::fabs(dot(y, b)) < kNearlyDegenerate * dot(y, y)) {
                std::vector<double> first = y;
                degenerate = !solve(kResponseShift) || !resolve_degeneracy(positive, first, y, b);
            }
            project(y);
            out.iterations = std::max(out.iterations, std::min(it, max_iter));
            out.residual = std::max(out.residual, rn);
            if (!(rn < tol)) out.converged = false;
            if (degenerate) {
                out.degenerate = true;
                out.converged = false;
                return out;
            }
            b = std::move(y);
        }
        if (m > 1) combine(true);
        for (Side& side : of) out.vectors[side.k].parts.emplace_back(target, std::move(side.b));
        of.clear();
    }
    return out;
}

// ------------------------------------------------------------------ what the derivative code uses

FCIDerivatives csf_derivatives(const MOIntegrals& mo, const CSFState& state, int threads, double memory_limit_mb) {
    auto responses = std::make_shared<CSFResponse>();
    auto c = std::make_shared<CSFVector>(csf_vector(state));
    const MOIntegrals* H = &mo;
    const CSFState* s = &state;
    FCIDerivatives d;
    d.solve = [=](std::size_t count, const std::function<MOIntegrals(std::size_t)>& perturbation, double tol, int max_iter) {
        *responses = csf_responses(*H, *s, count, perturbation, threads, memory_limit_mb, tol, max_iter);
        return FCIDerivatives::Solution{responses->converged, responses->degenerate, false, responses->iterations, responses->residual};
    };
    d.density = [=] { return csf_densities(*s, *c, *c, threads); };
    d.density_response = [=](std::size_t k) {
        CorrelatedDensity r = csf_densities(*s, *c, responses->vectors[k], threads);
        for (std::size_t p = 0; p < r.D.rows(); ++p)
            for (std::size_t q = 0; q < r.D.cols(); ++q) r.D(p, q) *= 2.0;
        for (double& v : r.G.v) v *= 2.0;
        return r;
    };
    d.spin_density = [=] { return csf_spin_densities(*s, *c, *c, threads); };
    d.spin_density_response = [=](std::size_t k) { return csf_spin_densities(*s, *c, responses->vectors[k], threads); };
    return d;
}

FCIDerivatives determinant_derivatives(const MOIntegrals& mo, int na, int nb, const std::vector<double>& vector, double E,
                                       int threads, double memory_limit_mb) {
    auto responses = std::make_shared<FCIResponse>();
    const MOIntegrals* H = &mo;
    const std::vector<double>* c = &vector;
    const int n = mo.n;
    FCIDerivatives d;
    d.solve = [=](std::size_t count, const std::function<MOIntegrals(std::size_t)>& perturbation, double tol, int max_iter) {
        *responses = fci_vector_responses(*H, na, nb, *c, E, count, perturbation, threads, memory_limit_mb, tol, max_iter);
        return FCIDerivatives::Solution{responses->converged, responses->degenerate, responses->higher, responses->iterations, responses->residual};
    };
    d.density = [=] { return fci_densities(n, na, nb, *c, threads); };
    // [D(c + c^k) - D(c - c^k)] / 2 (exact: the densities are quadratic)
    d.density_response = [=](std::size_t k) {
        const std::vector<double>& y = responses->vectors[k];
        std::vector<double> plus(c->size()), minus(c->size());
        for (std::size_t i = 0; i < c->size(); ++i) {
            plus[i] = (*c)[i] + y[i];
            minus[i] = (*c)[i] - y[i];
        }
        CorrelatedDensity r = fci_densities(n, na, nb, plus, threads);
        const CorrelatedDensity m = fci_densities(n, na, nb, minus, threads);
        for (std::size_t p = 0; p < r.D.rows(); ++p)
            for (std::size_t q = 0; q < r.D.cols(); ++q) r.D(p, q) = 0.5 * (r.D(p, q) - m.D(p, q));
        for (std::size_t i = 0; i < r.G.v.size(); ++i) r.G.v[i] = 0.5 * (r.G.v[i] - m.G.v[i]);
        return r;
    };
    d.spin_density = [=] { return fci_spin_densities(n, na, nb, *c, *c, threads); };
    d.spin_density_response = [=](std::size_t k) { return fci_spin_densities(n, na, nb, *c, responses->vectors[k], threads); };
    return d;
}

namespace {

// A(p q, r s) = sum U(a, p) U(b, q) U(c, r) U(d, s) B(a b, c d), symmetric in every pair; pairs p >= q, full squares of npair^2
std::vector<double> turned_pairs(const std::vector<double>& B, std::size_t n, const Matrix& U, int threads) {
    const std::size_t np = n * (n + 1) / 2;
    std::vector<double> A = B, T(np * np);
    for (int pass = 0; pass < 2; ++pass) {  // the second pair of indices, transpose, the same again
        parallel_chunks(threads, np, [&](std::size_t row) {
            std::vector<double> x(n * n), y(n * n);
            const double* a = A.data() + row * np;
            for (std::size_t r = 0, k = 0; r < n; ++r)
                for (std::size_t s = 0; s <= r; ++s, ++k) x[r * n + s] = x[s * n + r] = a[k];
            gemm(false, false, n, n, n, 1.0, x.data(), n, U.data(), n, 0.0, y.data(), n, 1);
            gemm(true, false, n, n, n, 1.0, U.data(), n, y.data(), n, 0.0, x.data(), n, 1);
            for (std::size_t r = 0, k = 0; r < n; ++r)
                for (std::size_t s = 0; s <= r; ++s, ++k) T[k * np + row] = x[r * n + s];
        });
        A.swap(T);
    }
    return A;
}

Matrix turned_matrix(const Matrix& M, const Matrix& U) {
    const std::size_t n = U.rows();
    Matrix T(n, n), R(n, n);
    gemm(false, false, n, n, n, 1.0, M.data(), n, U.data(), n, 0.0, T.data(), n, 1);
    gemm(true, false, n, n, n, 1.0, U.data(), n, T.data(), n, 0.0, R.data(), n, 1);
    return R;
}

}  // namespace

FCIDerivatives in_other_orbitals(FCIDerivatives d, const Matrix& U, int threads) {
    const std::size_t n = U.rows();
    Matrix back(n, n);  // phi_p = sum_q phi'_q U(p, q)
    for (std::size_t p = 0; p < n; ++p)
        for (std::size_t q = 0; q < n; ++q) back(q, p) = U(p, q);
    auto density = [=](CorrelatedDensity r) {
        r.D = turned_matrix(r.D, U);
        const std::size_t np = n * (n + 1) / 2;
        std::vector<double> G(np * np);
        for (std::size_t i = 0, k = 0; i < np; ++i)
            for (std::size_t j = 0; j <= i; ++j, ++k) G[i * np + j] = G[j * np + i] = r.G.v[k];
        G = turned_pairs(G, n, U, threads);
        for (std::size_t i = 0, k = 0; i < np; ++i)
            for (std::size_t j = 0; j <= i; ++j, ++k) r.G.v[k] = G[i * np + j];
        return r;
    };
    FCIDerivatives t;
    t.solve = [=](std::size_t count, const std::function<MOIntegrals(std::size_t)>& perturbation, double tol, int max_iter) {
        const std::function<MOIntegrals(std::size_t)> turned = [&](std::size_t k) {
            MOIntegrals m = perturbation(k);
            m.h = turned_matrix(m.h, back);
            if (m.stride != m.npair) {
                std::vector<double> square(m.npair * m.npair);
                for (std::size_t i = 0; i < m.npair; ++i) std::copy_n(m.eri.begin() + static_cast<std::ptrdiff_t>(i * m.stride), m.npair, square.begin() + static_cast<std::ptrdiff_t>(i * m.npair));
                m.eri.swap(square);
                m.stride = m.npair;
            }
            m.eri = turned_pairs(m.eri, n, back, threads);
            return m;
        };
        return d.solve(count, turned, tol, max_iter);
    };
    t.density = [=] { return density(d.density()); };
    t.density_response = [=](std::size_t k) { return density(d.density_response(k)); };
    return t;
}

// ------------------------------------------------------------------ memory

double csf_density_bytes(const std::vector<int>& orbitals, int na, int nb, bool spin_resolved) {
    const double n = std::accumulate(orbitals.begin(), orbitals.end(), 0);
    const CSFCounts c = csf_counts(orbitals, na, nb);
    const double det = *std::max_element(c.determinants.begin(), c.determinants.end());
    double pairs = 0.0;
    for (std::size_t x = 0; x < orbitals.size(); ++x) {
        double p = 0.0;
        for (std::size_t g = 0; g < orbitals.size(); ++g) p += static_cast<double>(orbitals[g]) * orbitals[g ^ x];
        pairs += p * p;
    }
    // the intermediates of the two- and one-electron parts, at most a batch each: pairs of orbitals times linking states
    auto total = [](const std::vector<double>& v) { return std::accumulate(v.begin(), v.end(), 0.0); };
    const LinkingStates link = linking_states(orbitals, na, nb);
    const double opposite = 16.0 * n * n * total(link.alpha) * total(link.beta);
    const double same = 8.0 * n * n * std::max(total(strings_per_irrep(orbitals, na - 2)) * total(strings_per_irrep(orbitals, nb)),
                                               total(strings_per_irrep(orbitals, nb - 2)) * total(strings_per_irrep(orbitals, na)));
    // determinant vectors with their tables, blocks of the products, the batches, and the densities themselves
    return 2.0 * 12.0 * det + 8.0 * pairs + std::min(kBatchBytes, opposite) + std::min(kBatchBytes, same) +
           (spin_resolved ? 8.0 * 3.0 * n * n * n * n : n * n * n * n);
}

double csf_response_bytes(const std::vector<int>& orbitals, int na, int nb, int perturbations) {
    const CSFCounts c = csf_counts(orbitals, na, nb);
    const double det = *std::max_element(c.determinants.begin(), c.determinants.end()), csf = *std::max_element(c.csfs.begin(), c.csfs.end());
    // the responses (a perturbation can contain every representation), the vectors of an iteration, determinant vectors and tables
    return 8.0 * (perturbations * c.all_csfs + 12.0 * csf) + (3.0 * 8.0 + 2.0 * 4.0) * det;
}

}  // namespace psilab
