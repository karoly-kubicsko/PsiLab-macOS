#include "psilab/output.h"
#include "psilab/ci.h"
#include "psilab/ci_davidson.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>

#include "psilab/gto_integrals.h"
#include "psilab/helpers.h"
#include "psilab/job.h"
#include "psilab/linalg.h"
#include "psilab/parallel.h"

namespace psilab {

using namespace ci;

std::string count_text(double v) {
    char buf[64];
    if (!std::isfinite(v) || v > 1.0e300) return "more than 10^300";  // 16.0
    if (v >= 1e9) {
        std::snprintf(buf, sizeof buf, "%.2e", v);
        return buf;
    }
    std::snprintf(buf, sizeof buf, "%.0f", v);
    std::string s = buf, out;
    for (std::size_t i = 0; i < s.size(); ++i) {
        if (i && (s.size() - i) % 3 == 0) out += ',';
        out += s[i];
    }
    return out;
}

namespace {

using Clock = std::chrono::steady_clock;


std::string human_bytes(double b) { return estimate_memory_mb(b / (1024.0 * 1024.0)); }

// E_pq |J> = sign |target> (p created, q annihilated; p == q included).
struct Excitation {
    std::uint32_t target;
    std::uint16_t p, q;
    double sign;
};

// a+_orb |K> = sign |target>  (or, read backwards, a_orb |target> = sign |K>).
struct Hop {
    std::uint32_t target;
    std::uint16_t orb;
    double sign;
};

template <class T>
struct Lists {
    std::vector<std::size_t> offset;  // size + 1
    std::vector<T> items;
    const T* begin(std::size_t i) const { return items.data() + offset[i]; }
    const T* end(std::size_t i) const { return items.data() + offset[i + 1]; }
};

// Inserts p into the sorted list o[0..m) -> out, returns the insertion position.
int insert_sorted(const std::uint16_t* o, int m, int p, std::uint16_t* out) {
    int pos = 0;
    while (pos < m && o[pos] < p) ++pos;
    for (int k = 0; k < pos; ++k) out[k] = o[k];
    out[pos] = static_cast<std::uint16_t>(p);
    for (int k = pos; k < m; ++k) out[k + 1] = o[k];
    return pos;
}

Lists<Excitation> single_excitations(const StringSpace& S) {
    const int n = S.orbitals(), N = S.electrons();
    Lists<Excitation> L;
    L.offset.assign(S.size() + 1, 0);
    std::vector<std::uint16_t> R(static_cast<std::size_t>(std::max(N, 1))), I(static_cast<std::size_t>(N) + 1);
    for (std::size_t J = 0; J < S.size(); ++J) {
        const std::uint16_t* o = S.occupation(J);
        for (int t = 0; t < N; ++t) {
            const int q = o[t];
            int m = 0;
            for (int k = 0; k < N; ++k)
                if (k != t) R[static_cast<std::size_t>(m++)] = o[k];
            const double s1 = (t % 2) ? -1.0 : 1.0;
            for (int p = 0; p < n; ++p) {
                if (std::binary_search(R.begin(), R.begin() + m, static_cast<std::uint16_t>(p))) continue;
                const int pos = insert_sorted(R.data(), m, p, I.data());
                const double s2 = (pos % 2) ? -1.0 : 1.0;
                L.items.push_back({static_cast<std::uint32_t>(S.index(I.data())), static_cast<std::uint16_t>(p),
                                   static_cast<std::uint16_t>(q), s1 * s2});
            }
        }
        L.offset[J + 1] = L.items.size();
    }
    return L;
}

// For every (N-1)-string K and orbital j not in K: a+_j |K> = sign |J>, J in `full`.
Lists<Hop> creations(const StringSpace& minus, const StringSpace& full) {
    const int n = minus.orbitals(), m = minus.electrons();
    Lists<Hop> L;
    L.offset.assign(minus.size() + 1, 0);
    std::vector<std::uint16_t> J(static_cast<std::size_t>(m) + 1);
    for (std::size_t K = 0; K < minus.size(); ++K) {
        const std::uint16_t* o = minus.occupation(K);
        for (int j = 0; j < n; ++j) {
            if (std::binary_search(o, o + m, static_cast<std::uint16_t>(j))) continue;
            const int pos = insert_sorted(o, m, j, J.data());
            L.items.push_back({static_cast<std::uint32_t>(full.index(J.data())), static_cast<std::uint16_t>(j),
                               (pos % 2) ? -1.0 : 1.0});
        }
        L.offset[K + 1] = L.items.size();
    }
    return L;
}

// For every N-string I and occupied orbital k: a_k |I> = sign |K>, K in `minus`.
Lists<Hop> annihilations(const StringSpace& full, const StringSpace& minus) {
    const int N = full.electrons();
    Lists<Hop> L;
    L.offset.assign(full.size() + 1, 0);
    std::vector<std::uint16_t> K(static_cast<std::size_t>(std::max(N, 1)));
    for (std::size_t I = 0; I < full.size(); ++I) {
        const std::uint16_t* o = full.occupation(I);
        for (int t = 0; t < N; ++t) {
            int m = 0;
            for (int k = 0; k < N; ++k)
                if (k != t) K[static_cast<std::size_t>(m++)] = o[k];
            L.items.push_back({static_cast<std::uint32_t>(minus.index(K.data())), o[t], (t % 2) ? -1.0 : 1.0});
        }
        L.offset[I + 1] = L.items.size();
    }
    return L;
}

// One-spin string Hamiltonian F(I,J) = <I| sum k_pq E_pq + 1/2 sum (pq|rs) E_pq E_rs |J>,
// k_pq = h_pq - 1/2 sum_r (pr|rq).
std::vector<double> string_hamiltonian(const StringSpace& S, const Lists<Excitation>& E, const MOIntegrals& mo,
                                       int threads) {
    const std::size_t Ns = S.size();
    const int n = mo.n;
    Matrix k(static_cast<std::size_t>(n), static_cast<std::size_t>(n));
    for (int p = 0; p < n; ++p)
        for (int q = 0; q < n; ++q) {
            double v = mo.h(static_cast<std::size_t>(p), static_cast<std::size_t>(q));
            for (int r = 0; r < n; ++r) v -= 0.5 * mo(p, r, r, q);
            k(static_cast<std::size_t>(p), static_cast<std::size_t>(q)) = v;
        }
    std::vector<double> F(Ns * Ns, 0.0);
    std::atomic<std::size_t> next{0};
    run_parallel(threads, [&](int) {
        for (std::size_t J; (J = next++) < Ns;) {
            for (const Excitation* e1 = E.begin(J); e1 != E.end(J); ++e1) {
                const std::size_t K = e1->target;
                F[K * Ns + J] += k(e1->p, e1->q) * e1->sign;
                const std::size_t rs = MOIntegrals::pair(e1->p, e1->q);
                for (const Excitation* e2 = E.begin(K); e2 != E.end(K); ++e2)
                    F[static_cast<std::size_t>(e2->target) * Ns + J] +=
                        0.5 * mo.eri[MOIntegrals::pair(e2->p, e2->q) * mo.stride + rs] * e1->sign * e2->sign;
            }
        }
    });
    return F;
}

// Arrays besides the Davidson subspace: MO integrals, string Hamiltonian(s), (ij|kl) matrix,
// D and E batches, and five work vectors (diagonal, x, sigma x, residual, correction).
double fixed_fci_bytes(double n, double N, double na_strings, double nb_strings, bool same, double ka, double kb,
                       bool dense) {
    const double X = mo_transform_bytes(static_cast<std::size_t>(N), static_cast<std::size_t>(n));
    const double F = 8.0 * (na_strings * na_strings + (same ? 0.0 : nb_strings * nb_strings));
    const double M = dense ? 8.0 * n * n * n * n : 0.0;
    const double DE = std::min(2.0 * 128.0 * 1048576.0, 2.0 * 8.0 * n * n * ka * kb);
    return X + F + M + DE + 5.0 * 8.0 * na_strings * nb_strings;
}

// 29.0: the parity label of every string of S (the labels of its occupied orbitals, orbital_parities, added bitwise)
std::vector<std::uint64_t> string_parities(const StringSpace& S, const std::vector<std::uint64_t>& orbitals) {
    std::vector<std::uint64_t> label(S.size(), 0);
    for (std::size_t I = 0; I < S.size(); ++I)
        for (int k = 0; k < S.electrons(); ++k) label[I] ^= orbitals[S.occupation(I)[k]];
    return label;
}

void make_symmetric(std::vector<double>& v, std::size_t N) {
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < i; ++j) {
            const double a = 0.5 * (v[i * N + j] + v[j * N + i]);
            v[i * N + j] = a;
            v[j * N + i] = a;
        }
}

// The Hamiltonian in the determinant basis (applied, never stored).
class FCIHamiltonian {
public:
    // 29.0: with `parity` (one label for every orbital, orbital_parities) the integrals that connect different
    // parities are left out, so that the symmetry blocks are exactly independent of each other.
    // 28.0 (OI-07): n_alpha = 0 or n_beta = 0 (the H atom, triplet H2) has no opposite-spin term; the
    // (N-1)-electron strings Ka_, Kb_ are then placeholders (0 electrons) and stay unused.
    FCIHamiltonian(const MOIntegrals& mo, int na, int nb, int threads, double memory_limit_bytes,
                   const std::vector<std::uint64_t>& parity = {})
        : mo_(mo), n_(mo.n), threads_(threads), parity_(parity), A_(mo.n, na), B_(mo.n, nb),
          Ka_(mo.n, std::max(na - 1, 0)), Kb_(mo.n, std::max(nb - 1, 0)) {
        same_ = (na == nb);
        opposite_ = na >= 1 && nb >= 1;
        exA_ = single_excitations(A_);
        if (!same_) exB_ = single_excitations(B_);
        Fa_ = string_hamiltonian(A_, exA_, mo, threads);
        if (!same_) Fb_ = string_hamiltonian(B_, exB_, mo, threads);
        if (!parity_.empty()) {
            const auto separate = [&](const StringSpace& S, std::vector<double>& F) {
                const std::vector<std::uint64_t> label = string_parities(S, parity_);
                for (std::size_t I = 0; I < S.size(); ++I)
                    for (std::size_t J = 0; J < S.size(); ++J)
                        if (label[I] != label[J]) F[I * S.size() + J] = 0.0;
            };
            separate(A_, Fa_);
            if (!same_) separate(B_, Fb_);
        }
        if (opposite_) {
            creA_ = creations(Ka_, A_);
            creB_ = creations(Kb_, B_);
            annB_ = annihilations(B_, Kb_);
        }
        // Diagonal.
        const std::size_t Na = A_.size(), Nb = B_.size();
        const std::vector<double>& Fb = same_ ? Fa_ : Fb_;
        diag_.resize(Na * Nb);
        for (std::size_t I = 0; I < Na; ++I) {
            const std::uint16_t* oa = A_.occupation(I);
            for (std::size_t J = 0; J < Nb; ++J) {
                const std::uint16_t* ob = B_.occupation(J);
                double v = Fa_[I * Na + I] + Fb[J * Nb + J];
                for (int i = 0; i < na; ++i)
                    for (int j = 0; j < nb; ++j) v += mo(oa[i], oa[i], ob[j], ob[j]);
                diag_[I * Nb + J] = v;
            }
        }
        // (ij|kl) as the matrix M[(i,k)][(j,l)] when the opposite-spin products are large.
        const double nn = static_cast<double>(n_) * n_;
        dense_ = opposite_ && Ka_.size() * Kb_.size() > 1 && nn * nn * 8.0 <= std::min(1024.0 * 1024.0 * 1024.0, 0.5 * memory_limit_bytes);
        if (dense_) {
            const std::size_t N2 = static_cast<std::size_t>(n_) * n_;
            M_.assign(N2 * N2, 0.0);
            std::atomic<int> next{0};
            run_parallel(threads, [&](int) {
                for (int i; (i = next++) < n_;)
                    for (int k = 0; k < n_; ++k) {
                        double* row = M_.data() + (static_cast<std::size_t>(i) * n_ + k) * N2;
                        for (int j = 0; j < n_; ++j) {
                            const double* src = mo.eri.data() + MOIntegrals::pair(i, j) * mo.stride;
                            for (int l = 0; l < n_; ++l)
                                row[j * n_ + l] = coupled(i, j, k, l) ? src[MOIntegrals::pair(k, l)] : 0.0;
                        }
                    }
            });
        }
        // Batch of K_alpha strings so that D and E stay below ~128 MB each.
        const double per_ka = nn * static_cast<double>(Kb_.size()) * 8.0;
        batch_ = static_cast<std::size_t>(std::max(1.0, std::floor(128.0 * 1024 * 1024 / per_ka)));
        batch_ = std::min(batch_, Ka_.size());
    }

    std::size_t size() const { return A_.size() * B_.size(); }
    std::size_t alpha_strings() const { return A_.size(); }
    std::size_t beta_strings() const { return B_.size(); }
    const std::vector<double>& diagonal() const { return diag_; }
    const StringSpace& alpha() const { return A_; }
    const StringSpace& beta() const { return B_; }
    const Lists<Excitation>& alpha_excitations() const { return exA_; }
    const Lists<Excitation>& beta_excitations() const { return same_ ? exA_ : exB_; }
    bool dense() const { return dense_; }
    bool same_spin_strings() const { return same_; }
    void symmetrize(std::vector<double>& v) const { make_symmetric(v, A_.size()); }  // for ci_davidson.h

    // S = H C (electronic). `symmetric` may be set when C = C^T (n_alpha == n_beta).
    void apply(const std::vector<double>& C, std::vector<double>& S, bool symmetric) const {
        const std::size_t Na = A_.size(), Nb = B_.size();
        S.assign(Na * Nb, 0.0);
        // Same-spin parts: sigma_1 = C F_beta, sigma_2 = F_alpha C (= sigma_1^T for symmetric C).
        const std::vector<double>& Fb = same_ ? Fa_ : Fb_;
        gemm(false, false, Na, Nb, Nb, 1.0, C.data(), Nb, Fb.data(), Nb, 0.0, S.data(), Nb, threads_);
        if (symmetric && same_) {
            // S = T + T^T with T = C F + (half of the opposite-spin part).
            opposite_spin_half(C, S);
            for (std::size_t i = 0; i < Na; ++i) {
                S[i * Nb + i] *= 2.0;
                for (std::size_t j = 0; j < i; ++j) {
                    const double v = S[i * Nb + j] + S[j * Nb + i];
                    S[i * Nb + j] = v;
                    S[j * Nb + i] = v;
                }
            }
        } else {
            gemm(false, false, Na, Nb, Na, 1.0, Fa_.data(), Na, C.data(), Nb, 1.0, S.data(), Nb, threads_);
            if (opposite_) opposite_spin(C, S);
        }
    }

    // 29.0: <Ia Ib| H |Ja Jb> of two determinants, for small model spaces (ModelSpace)
    double element(std::size_t Ia, std::size_t Ib, std::size_t Ja, std::size_t Jb) const {
        const std::size_t Na = A_.size(), Nb = B_.size();
        if (Ia == Ja && Ib == Jb) return diag_[Ia * Nb + Ib];
        double v = 0.0;
        if (Ib == Jb) v += Fa_[Ia * Na + Ja];
        if (Ia == Ja) v += (same_ ? Fa_ : Fb_)[Ib * Nb + Jb];
        const Step a = step(A_, Ia, Ja), b = step(B_, Ib, Jb);
        if (!opposite_ || a.differences > 1 || b.differences > 1) return v;
        auto g = [&](int i, int j, int k, int l) { return coupled(i, j, k, l) ? mo_(i, j, k, l) : 0.0; };
        if (a.differences == 0) {
            const std::uint16_t* o = A_.occupation(Ia);
            for (int k = 0; k < A_.electrons(); ++k) v += b.sign * g(o[k], o[k], b.to, b.from);
        } else if (b.differences == 0) {
            const std::uint16_t* o = B_.occupation(Ib);
            for (int k = 0; k < B_.electrons(); ++k) v += a.sign * g(a.to, a.from, o[k], o[k]);
        } else {
            v += a.sign * b.sign * g(a.to, a.from, b.to, b.from);
        }
        return v;
    }
    // <Ia Ib| S^2 |Ja Jb>, S^2 = M (M + 1) + N_beta - sum_pq E^alpha_qp E^beta_pq
    double spin_element(std::size_t Ia, std::size_t Ib, std::size_t Ja, std::size_t Jb) const {
        const Step a = step(A_, Ia, Ja), b = step(B_, Ib, Jb);
        if (a.differences == 0 && b.differences == 0) {
            const double M = 0.5 * (A_.electrons() - B_.electrons());
            double v = M * (M + 1.0) + B_.electrons();
            const std::uint16_t* oa = A_.occupation(Ia);
            for (int k = 0; k < B_.electrons(); ++k)
                if (std::binary_search(oa, oa + A_.electrons(), B_.occupation(Ib)[k])) v -= 1.0;
            return v;
        }
        const bool exchange = a.differences == 1 && b.differences == 1 && a.to == b.from && a.from == b.to;
        return exchange ? -a.sign * b.sign : 0.0;
    }

private:
    // the single excitation that connects two strings, <I| a+_to a_from |J> = sign (differences: 0, 1, or 2 for more)
    struct Step {
        int differences = 0, to = 0, from = 0;
        double sign = 1.0;
    };
    static Step step(const StringSpace& S, std::size_t I, std::size_t J) {
        Step s;
        if (I == J) return s;
        const int N = S.electrons();
        const std::uint16_t *a = S.occupation(I), *b = S.occupation(J);
        int only_a = 0, only_b = 0, i = 0, j = 0;
        while (i < N || j < N) {
            if (j == N || (i < N && a[i] < b[j])) {
                s.to = a[i++];
                ++only_a;
            } else if (i == N || b[j] < a[i]) {
                s.from = b[j++];
                ++only_b;
            } else {
                ++i;
                ++j;
            }
            if (only_a > 1 || only_b > 1) {
                s.differences = 2;
                return s;
            }
        }
        s.differences = 1;
        for (int k = 0; k < N; ++k)
            if (a[k] > std::min(s.to, s.from) && a[k] < std::max(s.to, s.from)) s.sign = -s.sign;
        return s;
    }

    // E = (ij|kl) D for the column pairs (K_a, K_b) with K_a <= K_b only. For C = C^T,
    // E_(k,i)(K_b,K_a) = E_(i,k)(K_a,K_b), so the opposite-spin sigma is T + T^T with T the
    // scatter of these columns (the K_a = K_b columns with weight 1/2). Adds T to S.
    void opposite_spin_half(const std::vector<double>& C, std::vector<double>& S) const {
        const std::size_t n = static_cast<std::size_t>(n_), nn = n * n;
        const std::size_t Nb = B_.size(), Nk = Ka_.size();
        const std::size_t max_cols = std::max<std::size_t>(Nk, static_cast<std::size_t>(128.0 * 1048576.0 / (8.0 * nn)));
        std::vector<double> D, E;
        std::vector<std::size_t> coff;
        for (std::size_t ka0 = 0; ka0 < Nk;) {
            check_cancelled();
            // Batch of K_a strings whose columns (K_b >= K_a) fit into max_cols.
            std::size_t ka1 = ka0, cols = 0;
            coff.clear();
            while (ka1 < Nk && (ka1 == ka0 || cols + (Nk - ka1) <= max_cols)) {
                coff.push_back(cols);
                cols += Nk - ka1;
                ++ka1;
            }
            const std::size_t nk = ka1 - ka0;
            D.assign(nn * cols, 0.0);
            {
                std::atomic<std::size_t> next{0};
                run_parallel(std::min<int>(threads_, static_cast<int>(nk)), [&](int) {
                    for (std::size_t kl; (kl = next++) < nk;) {
                        const std::size_t ka = ka0 + kl;
                        for (const Hop* a = creA_.begin(ka); a != creA_.end(ka); ++a) {
                            const double* crow = C.data() + static_cast<std::size_t>(a->target) * Nb;
                            for (std::size_t kb = ka; kb < Nk; ++kb)
                                for (const Hop* b = creB_.begin(kb); b != creB_.end(kb); ++b)
                                    D[(a->orb * n + b->orb) * cols + coff[kl] + (kb - ka)] =
                                        a->sign * b->sign * crow[b->target];
                        }
                    }
                });
            }
            E.assign(nn * cols, 0.0);
            contract(D, E, cols);
            std::atomic<std::size_t> next{0};
            run_parallel(threads_, [&](int) {
                for (std::size_t Ib; (Ib = next++) < Nb;)
                    for (const Hop* b = annB_.begin(Ib); b != annB_.end(Ib); ++b) {
                        const std::size_t kb = b->target;
                        const std::size_t last = std::min<std::size_t>(ka1, kb + 1);  // K_a <= K_b
                        for (std::size_t ka = ka0; ka < last; ++ka) {
                            const double w = (ka == kb ? 0.5 : 1.0) * b->sign;
                            const std::size_t col = coff[ka - ka0] + (kb - ka);
                            for (const Hop* a = creA_.begin(ka); a != creA_.end(ka); ++a)
                                S[static_cast<std::size_t>(a->target) * Nb + Ib] +=
                                    w * a->sign * E[(a->orb * n + b->orb) * cols + col];
                        }
                    }
            });
            ka0 = ka1;
        }
    }

    // E = M D: one matrix product, or a direct contraction over the packed MO integrals.
    void contract(const std::vector<double>& D, std::vector<double>& E, std::size_t cols) const {
        const std::size_t n = static_cast<std::size_t>(n_), nn = n * n;
        if (dense_) {
            gemm(false, false, nn, cols, nn, 1.0, M_.data(), nn, D.data(), cols, 0.0, E.data(), cols, threads_);
            return;
        }
        std::atomic<std::size_t> next{0};
        run_parallel(threads_, [&](int) {
            for (std::size_t i; (i = next++) < n;)
                for (std::size_t j = 0; j < n; ++j) {
                    const double* row = mo_.eri.data() + MOIntegrals::pair(i, j) * mo_.stride;
                    for (std::size_t k = 0; k < n; ++k) {
                        double* e = E.data() + (i * n + k) * cols;
                        for (std::size_t l = 0; l < n; ++l) {
                            if (!coupled(i, j, k, l)) continue;
                            const double w = row[MOIntegrals::pair(k, l)];
                            const double* d = D.data() + (j * n + l) * cols;
                            for (std::size_t c = 0; c < cols; ++c) e[c] += w * d[c];
                        }
                    }
                }
        });
    }

    void opposite_spin(const std::vector<double>& C, std::vector<double>& S) const {
        const std::size_t n = static_cast<std::size_t>(n_), nn = n * n;
        const std::size_t Nb = B_.size(), Nka = Ka_.size(), Nkb = Kb_.size();
        std::vector<double> D, E;
        for (std::size_t ka0 = 0; ka0 < Nka; ka0 += batch_) {
            check_cancelled();
            const std::size_t nk = std::min(batch_, Nka - ka0), cols = nk * Nkb;
            D.assign(nn * cols, 0.0);
            {
                std::atomic<std::size_t> next{0};
                run_parallel(std::min<int>(threads_, static_cast<int>(nk)), [&](int) {
                    for (std::size_t kl; (kl = next++) < nk;)
                        for (const Hop* a = creA_.begin(ka0 + kl); a != creA_.end(ka0 + kl); ++a) {
                            const double* crow = C.data() + static_cast<std::size_t>(a->target) * Nb;
                            for (std::size_t kb = 0; kb < Nkb; ++kb)
                                for (const Hop* b = creB_.begin(kb); b != creB_.end(kb); ++b)
                                    D[(a->orb * n + b->orb) * cols + kl * Nkb + kb] = a->sign * b->sign * crow[b->target];
                        }
                });
            }
            E.assign(nn * cols, 0.0);
            contract(D, E, cols);
            std::atomic<std::size_t> next{0};
            run_parallel(threads_, [&](int) {
                for (std::size_t Ib; (Ib = next++) < Nb;)
                    for (const Hop* b = annB_.begin(Ib); b != annB_.end(Ib); ++b)
                        for (std::size_t kl = 0; kl < nk; ++kl)
                            for (const Hop* a = creA_.begin(ka0 + kl); a != creA_.end(ka0 + kl); ++a)
                                S[static_cast<std::size_t>(a->target) * Nb + Ib] +=
                                    a->sign * b->sign * E[(a->orb * n + b->orb) * cols + kl * Nkb + b->target];
            });
        }
    }

    // whether (ij|kl) is kept: always without parities
    bool coupled(std::size_t i, std::size_t j, std::size_t k, std::size_t l) const {
        return parity_.empty() || (parity_[i] ^ parity_[j] ^ parity_[k] ^ parity_[l]) == 0;
    }

    const MOIntegrals& mo_;
    int n_, threads_;
    std::vector<std::uint64_t> parity_;
    bool same_ = true, opposite_ = true, dense_ = false;
    StringSpace A_, B_, Ka_, Kb_;
    Lists<Excitation> exA_, exB_;
    Lists<Hop> creA_, creB_, annB_;
    std::vector<double> Fa_, Fb_, diag_, M_;
    std::size_t batch_ = 1;
};

// S_+ = sum_p a+_p,alpha a_p,beta as lists per orbital p: the alpha strings without p (source,
// (target string with p, sign)) and the beta strings with p (source, (target without p, sign)).
// The global sign (-1)^n_alpha of moving a_p,beta past the alpha electrons is the same for every
// term and cancels in S_- S_+ = S_+^T S_+ and in |S_+ Psi|^2.
struct SpinRaising {
    int n = 0, na = 0, nb = 0;
    std::size_t Nap = 0, Nbm = 0;
    std::vector<std::vector<std::pair<std::size_t, std::pair<std::size_t, double>>>> la, lb;
};

SpinRaising spin_raising(const StringSpace& A, const StringSpace& B) {
    SpinRaising s;
    s.n = A.orbitals();
    s.na = A.electrons();
    s.nb = B.electrons();
    if (s.nb == 0 || s.na == s.n) return s;
    const StringSpace Ap(s.n, s.na + 1), Bm(s.n, s.nb - 1);
    s.Nap = Ap.size();
    s.Nbm = Bm.size();
    s.la.resize(static_cast<std::size_t>(s.n));
    s.lb.resize(static_cast<std::size_t>(s.n));
    std::vector<std::uint16_t> buf(static_cast<std::size_t>(std::max(s.na, s.nb)) + 1);
    for (int p = 0; p < s.n; ++p) {
        auto& la = s.la[static_cast<std::size_t>(p)];
        auto& lb = s.lb[static_cast<std::size_t>(p)];
        for (std::size_t J = 0; J < A.size(); ++J) {
            const std::uint16_t* o = A.occupation(J);
            if (std::binary_search(o, o + s.na, static_cast<std::uint16_t>(p))) continue;
            const int pos = insert_sorted(o, s.na, p, buf.data());
            la.push_back({J, {Ap.index(buf.data()), (pos % 2) ? -1.0 : 1.0}});
        }
        for (std::size_t J = 0; J < B.size(); ++J) {
            const std::uint16_t* o = B.occupation(J);
            const auto it = std::lower_bound(o, o + s.nb, static_cast<std::uint16_t>(p));
            if (it == o + s.nb || *it != p) continue;
            const int t = static_cast<int>(it - o);
            int m = 0;
            for (int k = 0; k < s.nb; ++k)
                if (k != t) buf[static_cast<std::size_t>(m++)] = o[k];
            lb.push_back({J, {Bm.index(buf.data()), (t % 2) ? -1.0 : 1.0}});
        }
    }
    return s;
}

// T = S_+ C (in the (n_alpha + 1, n_beta - 1) space).
std::vector<double> raise(const SpinRaising& s, const std::vector<double>& C, std::size_t Nb) {
    std::vector<double> T(s.Nap * s.Nbm, 0.0);
    for (std::size_t p = 0; p < s.la.size(); ++p)
        for (const auto& a : s.la[p])
            for (const auto& b : s.lb[p])
                T[a.second.first * s.Nbm + b.second.first] += a.second.second * b.second.second * C[a.first * Nb + b.first];
    return T;
}

// S^2 C = S_- S_+ C + M (M + 1) C, M = (n_alpha - n_beta) / 2.
std::vector<double> apply_spin_squared(const SpinRaising& s, const std::vector<double>& C, std::size_t Nb) {
    const double M = 0.5 * (s.na - s.nb);
    std::vector<double> out(C.size());
    for (std::size_t i = 0; i < C.size(); ++i) out[i] = M * (M + 1.0) * C[i];
    if (s.la.empty()) return out;
    const std::vector<double> T = raise(s, C, Nb);
    for (std::size_t p = 0; p < s.la.size(); ++p)
        for (const auto& a : s.la[p])
            for (const auto& b : s.lb[p])
                out[a.first * Nb + b.first] += a.second.second * b.second.second * T[a.second.first * s.Nbm + b.second.first];
    return out;
}

// <S^2> = |S_+ Psi|^2 + M (M + 1) (normalised Psi).
double spin_squared(const std::vector<double>& C, const StringSpace& A, const StringSpace& B) {
    const SpinRaising s = spin_raising(A, B);
    const double M = 0.5 * (s.na - s.nb);
    double nn = 0.0;
    for (double x : C) nn += x * x;
    double t = 0.0;
    if (!s.la.empty())
        for (double x : raise(s, C, B.size())) t += x * x;
    return nn > 0.0 ? t / nn + M * (M + 1.0) : 0.0;
}

// 15.0: Loewdin's spin projector onto S = M (the high-spin component of the requested
// multiplicity): P = prod_{S' != S} (S^2 - S'(S'+1)) / (S(S+1) - S'(S'+1)) over the spins
// S' = M + 1 ... S_max present in the space (only even S' - S for symmetric singlet vectors, whose
// odd-S components C = C^T already removes). Applied to the Davidson vectors, it keeps the CI
// in the space spanned by the configuration state functions of the requested spin.
struct SpinProjector {
    SpinRaising s;
    std::vector<double> contaminants;  // S'
    double target = 0.0;
    std::size_t Nb = 0;

    void apply(std::vector<double>& v) const {
        for (double Sp : contaminants) {
            std::vector<double> w = apply_spin_squared(s, v, Nb);
            const double a = Sp * (Sp + 1.0), den = target * (target + 1.0) - a;
            for (std::size_t i = 0; i < v.size(); ++i) v[i] = (w[i] - a * v[i]) / den;
        }
    }
};

SpinProjector spin_projector(const StringSpace& A, const StringSpace& B, bool symmetric) {
    SpinProjector P;
    P.s = spin_raising(A, B);
    P.Nb = B.size();
    const int n = A.orbitals(), na = A.electrons(), nb = B.electrons();
    P.target = 0.5 * std::abs(na - nb);
    const int N = na + nb;
    const double smax = 0.5 * std::min(N, 2 * n - N);
    for (double Sp = P.target + 1.0; Sp <= smax + 1e-9; Sp += 1.0) {
        if (symmetric && (static_cast<int>(std::lround(Sp - P.target)) % 2 != 0)) continue;
        P.contaminants.push_back(Sp);
    }
    return P;
}

// ---- 29.0: the symmetry blocks of the determinant space (orbital_parities: ci_davidson.h)

// The occupation numbers of the orbitals in a normalised vector of determinants.
std::vector<double> occupation_numbers(const StringSpace& A, const StringSpace& B, const std::vector<double>& x) {
    const std::size_t Nb = B.size();
    std::vector<double> occupation(static_cast<std::size_t>(A.orbitals()), 0.0), beta(Nb, 0.0);
    for (std::size_t I = 0; I < A.size(); ++I) {
        double w = 0.0;
        for (std::size_t J = 0; J < Nb; ++J) {
            const double c2 = x[I * Nb + J] * x[I * Nb + J];
            w += c2;
            beta[J] += c2;
        }
        for (int k = 0; k < A.electrons(); ++k) occupation[A.occupation(I)[k]] += w;
    }
    for (std::size_t J = 0; J < Nb; ++J)
        for (int k = 0; k < B.electrons(); ++k) occupation[B.occupation(J)[k]] += beta[J];
    return occupation;
}

// The blocks of the determinants (I_alpha, I_beta), and block-wise operations on CI vectors.
class SymmetryBlocks {
public:
    // one block: the whole space
    SymmetryBlocks(std::size_t alpha_strings, std::size_t beta_strings, int threads)
        : na_(alpha_strings), nb_(beta_strings), threads_(threads) {}

    // The symmetry of the integrals. The orbitals of a symmetric molecule are symmetric up to rounding errors, those of
    // a nearly symmetric one (rounded coordinates) only approximately: small integrals connect the blocks. They
    // are accepted if they are at least 30 times smaller than the threshold, i.e. if a gap separates them from all
    // others.
    SymmetryBlocks(const MOIntegrals& mo, const StringSpace& A, const StringSpace& B, int threads, const std::vector<int>& irreps = {})
        : na_(A.size()), nb_(B.size()), threads_(threads) {
        for (double tol : {1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7, 1.0e-8, 1.0e-9}) {
            std::vector<std::uint64_t> label = orbital_parities(mo, tol, irreps);
            const std::vector<std::uint64_t> la = string_parities(A, label), lb = string_parities(B, label);
            std::vector<std::uint64_t> ua = la, ub = lb, blocks;
            for (std::vector<std::uint64_t>* u : {&ua, &ub}) {
                std::sort(u->begin(), u->end());
                u->erase(std::unique(u->begin(), u->end()), u->end());
            }
            for (std::uint64_t a : ua)
                for (std::uint64_t b : ub) blocks.push_back(a ^ b);
            std::sort(blocks.begin(), blocks.end());
            blocks.erase(std::unique(blocks.begin(), blocks.end()), blocks.end());
            if (blocks.size() == 1) return;  // no symmetry; a smaller threshold cannot give more
            const double violation = largest_violation(mo, label, irreps);
            if (violation > tol / 30.0) continue;
            count_ = blocks.size();
            coupling_ = violation;
            parity_ = std::move(label);
            row_.resize(na_);
            for (std::size_t I = 0; I < na_; ++I)
                row_[I] = static_cast<std::uint32_t>(std::lower_bound(ua.begin(), ua.end(), la[I]) - ua.begin());
            block_.resize(ua.size() * nb_);
            for (std::size_t a = 0; a < ua.size(); ++a)
                for (std::size_t J = 0; J < nb_; ++J)
                    block_[a * nb_ + J] = static_cast<std::uint32_t>(
                        std::lower_bound(blocks.begin(), blocks.end(), ua[a] ^ lb[J]) - blocks.begin());
            return;
        }
    }

    std::size_t count() const { return count_; }
    double coupling() const { return coupling_; }  // the largest integral that connects two blocks
    const std::vector<std::uint64_t>& parity() const { return parity_; }  // the labels of the orbitals (empty: one block)
    // f(i, k) for every determinant i and its block k, in ascending order of i
    template <class F>
    void each(F f) const {
        each_in(0, na_, f);
    }
    // the same in any order and in parallel: f may change only what belongs to the determinant i
    template <class F>
    void each_parallel(F f) const {
        ranges([&](std::size_t, std::size_t first, std::size_t last) { each_in(first, last, f); });
    }

    // <a|b> of every block
    std::vector<double> dots(const std::vector<double>& a, const std::vector<double>& b) const {
        std::vector<double> sums(kRanges * count_, 0.0), total(count_, 0.0);
        ranges([&](std::size_t r, std::size_t first, std::size_t last) {
            double* s = sums.data() + r * count_;
            for (std::size_t I = first; I < last; ++I) {
                const double *x = a.data() + I * nb_, *y = b.data() + I * nb_;
                if (count_ == 1) {
                    double v = 0.0;
                    for (std::size_t J = 0; J < nb_; ++J) v += x[J] * y[J];
                    s[0] += v;
                } else {
                    const std::uint32_t* k = blocks_of_row(I);
                    for (std::size_t J = 0; J < nb_; ++J) s[k[J]] += x[J] * y[J];
                }
            }
        });
        for (std::size_t r = 0; r < kRanges; ++r)
            for (std::size_t k = 0; k < count_; ++k) total[k] += sums[r * count_ + k];
        return total;
    }
    // y += alpha x with the factor of every block
    void add(const std::vector<double>& alpha, const std::vector<double>& x, std::vector<double>& y) const {
        ranges([&](std::size_t, std::size_t first, std::size_t last) {
            for (std::size_t I = first; I < last; ++I) {
                const double* xi = x.data() + I * nb_;
                double* yi = y.data() + I * nb_;
                if (count_ == 1) {
                    for (std::size_t J = 0; J < nb_; ++J) yi[J] += alpha[0] * xi[J];
                } else {
                    const std::uint32_t* k = blocks_of_row(I);
                    for (std::size_t J = 0; J < nb_; ++J) yi[J] += alpha[k[J]] * xi[J];
                }
            }
        });
    }
    // x divided by the divisor of every block (0: the part of the block is set to zero)
    void divide(std::vector<double>& x, const std::vector<double>& divisor) const {
        each_parallel([&](std::size_t i, std::size_t k) { x[i] = divisor[k] != 0.0 ? x[i] / divisor[k] : 0.0; });
    }
    // The vectors v_j are replaced by the linear combinations sum_j c[q][k][j] v_j (q: new vector, k: block), without
    // memory for further vectors. There are at most as many new vectors as old ones.
    void combine(const std::vector<std::vector<std::vector<double>>>& c, std::vector<std::vector<double>>& v) const {
        const std::size_t n = c.size(), m = v.size();
        std::vector<double> coefficients;  // of the block 0, 1, ...
        for (std::size_t k = 0; k < count_; ++k)
            for (const auto& q : c) coefficients.insert(coefficients.end(), q[k].begin(), q[k].end());
        std::vector<double*> x;
        for (std::vector<double>& u : v) x.push_back(u.data());
        ranges([&](std::size_t, std::size_t first, std::size_t last) {
            std::vector<double> t(n);
            auto f = [&](std::size_t i, std::size_t k) {
                const double* a = coefficients.data() + k * n * m;
                for (double& sum : t) {
                    sum = 0.0;
                    for (std::size_t j = 0; j < m; ++j) sum += *a++ * x[j][i];
                }
                for (std::size_t q = 0; q < n; ++q) x[q][i] = t[q];
            };
            each_in(first, last, f);
        });
        v.resize(n);
    }
    // the part of x in the block k
    std::vector<double> part(const std::vector<double>& x, std::size_t k) const {
        std::vector<double> v(x.size());
        each_parallel([&](std::size_t i, std::size_t l) { v[i] = l == k ? x[i] : 0.0; });
        return v;
    }

private:
    const std::uint32_t* blocks_of_row(std::size_t I) const { return block_.data() + row_[I] * nb_; }
    template <class F>
    void each_in(std::size_t first, std::size_t last, F& f) const {
        for (std::size_t I = first; I < last; ++I) {
            const std::uint32_t* k = count_ > 1 ? blocks_of_row(I) : nullptr;
            for (std::size_t J = 0; J < nb_; ++J) f(I * nb_ + J, k ? static_cast<std::size_t>(k[J]) : std::size_t{0});
        }
    }
    // f(r, first, last) for kRanges ranges of alpha strings, on several threads for long vectors. The ranges, and so the
    // rounding of the sums over them, do not depend on the number of threads.
    static constexpr std::size_t kRanges = 64;
    template <class F>
    void ranges(F f) const {
        parallel_chunks(na_ * nb_ < 100000 ? 1 : threads_, kRanges,
                        [&](std::size_t r) { f(r, r * na_ / kRanges, (r + 1) * na_ / kRanges); });
    }

    std::size_t na_, nb_, count_ = 1;
    int threads_ = 1;
    double coupling_ = 0.0;
    std::vector<std::uint64_t> parity_;
    std::vector<std::uint32_t> row_, block_;  // alpha string -> row of block_; block_[row][I_beta]
};

// ---- 29.0: the search for the lowest state over all symmetry blocks: ci_davidson.h

// The model spaces of the blocks (ModelSpace): the determinants with the lowest diagonal elements.
std::vector<ModelSpace> model_spaces(const FCIHamiltonian& H, const SymmetryBlocks& blocks, double spin) {
    const std::size_t Nb = H.beta_strings();
    const bool symmetric = H.same_spin_strings();
    const std::vector<double>& hd = H.diagonal();
    std::vector<ModelSpace> models(blocks.count());
    std::vector<std::size_t> size(blocks.count(), 0);
    const auto lower = [&](std::size_t a, std::size_t b) { return hd[a] < hd[b] || (hd[a] == hd[b] && a < b); };
    blocks.each([&](std::size_t i, std::size_t k) {  // max-heaps of the lowest determinants
        if (symmetric && i % Nb > i / Nb) return;    // one of C(I, J) = C(J, I)
        ++size[k];
        std::vector<std::size_t>& d = models[k].determinants;
        if (d.size() == kModel && !lower(i, d.front())) return;
        if (d.size() == kModel) {
            std::pop_heap(d.begin(), d.end(), lower);
            d.pop_back();
        }
        d.push_back(i);
        std::push_heap(d.begin(), d.end(), lower);
    });
    for (std::size_t k = 0; k < blocks.count(); ++k) {
        ModelSpace& m = models[k];
        std::sort_heap(m.determinants.begin(), m.determinants.end(), lower);
        m.complete = m.determinants.size() == size[k];
        if (!m.complete) {
            std::size_t cut = kModelMin;
            auto gap = [&](std::size_t i) { return hd[m.determinants[i]] - hd[m.determinants[i - 1]]; };
            for (std::size_t i = kModelMin + 1; i < kModel; ++i)
                if (gap(i) > gap(cut)) cut = i;
            m.determinants.resize(cut);
        }
        const std::size_t n = m.determinants.size();
        if (n == 0) continue;
        Matrix T(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                const std::size_t Ia = m.determinants[i] / Nb, Ib = m.determinants[i] % Nb;
                const std::size_t Ja = m.determinants[j] / Nb, Jb = m.determinants[j] % Nb;
                double h = H.element(Ia, Ib, Ja, Jb), s2 = H.spin_element(Ia, Ib, Ja, Jb);
                if (symmetric) {
                    if (Ja != Jb) {
                        h += H.element(Ia, Ib, Jb, Ja);
                        s2 += H.spin_element(Ia, Ib, Jb, Ja);
                    }
                    const double f = Ia == Ib && Ja != Jb ? std::sqrt(0.5) : (Ia != Ib && Ja == Jb ? std::sqrt(2.0) : 1.0);
                    h *= f;
                    s2 *= f;
                }
                T(i, j) = T(j, i) = h + s2 - (i == j ? spin * (spin + 1.0) : 0.0);  // penalty S^2 - S (S + 1) in E_h
            }
        const EigenResult e = symmetric_eigen(T);
        m.energies = e.values;
        m.vectors = e.vectors;
        if (blocks.count() > 64 && n > kLow && !m.complete) {  // distant atoms: thousands of blocks, so only the low states
            m.energies.resize(kLow);
            m.vectors = Matrix(n, kLow);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < kLow; ++j) m.vectors(i, j) = e.vectors(i, j);
        }
    }
    return models;
}

}  // namespace

// ------------------------------------------------------------------ symmetry of the integrals (ci_davidson.h)

namespace ci {

// A change of sign of some orbitals, psi_p -> (-1)^x_p psi_p (x_p = 0 or 1), leaves the MO integrals unchanged if
//   x_p + x_q = 0 (mod 2) for every h_pq != 0  and  x_p + x_q + x_r + x_s = 0 (mod 2) for every (pq|rs) != 0.
// H then conserves the parity of the number of electrons in the orbitals with x_p = 1, and it does not couple
// determinants of different parities. These sign changes are the operations of the point group that are diagonal
// in the orbitals (at most those of D2h); molecules that dissociate have more. They are found from the integrals
// alone, so no geometry is needed, and symmetry that the orbitals do not have (UHF) is not assumed.

// Bit k of the label of orbital p is x_p of the k-th independent sign change; integrals below `tol` count as zero.
std::vector<std::uint64_t> orbital_parities(const MOIntegrals& mo, double tol, const std::vector<int>& irreps) {
    const std::size_t n = static_cast<std::size_t>(mo.n);
    // representations of the orbitals (CSF code): integrals that connect different ones count as zero
    auto irrep = [&](std::size_t p) { return irreps.empty() ? 0 : irreps[p]; };
    // orbitals connected by h_pr, (qq|pr) or (qp|qr) have equal signs: classes of orbitals (union-find)
    std::vector<std::size_t> root(n);
    for (std::size_t p = 0; p < n; ++p) root[p] = p;
    auto find = [&](std::size_t p) {
        while (root[p] != p) p = root[p] = root[root[p]];
        return p;
    };
    for (std::size_t p = 0; p < n; ++p)
        for (std::size_t r = 0; r < p; ++r) {
            if (irrep(p) != irrep(r)) continue;
            bool connected = std::fabs(mo.h(p, r)) > tol;
            for (std::size_t q = 0; q < n && !connected; ++q)
                connected = std::fabs(mo(q, q, p, r)) > tol || std::fabs(mo(q, p, q, r)) > tol;
            if (connected) root[find(p)] = find(r);
        }
    // one bit for every class (from the 64th class on they share the last bit: fewer blocks, none of them wrong)
    std::vector<std::uint64_t> label(n, 0);
    std::vector<std::size_t> classes;
    for (std::size_t p = 0; p < n; ++p) {
        const std::size_t c = find(p);
        std::size_t k = 0;
        while (k < classes.size() && classes[k] != c) ++k;
        if (k == classes.size()) classes.push_back(c);
        label[p] = std::uint64_t{1} << std::min<std::size_t>(k, 63);
    }
    // every other integral is an equation for the bits; an equation that is not yet fulfilled removes one bit
    std::vector<std::uint64_t> pair_label(mo.npair);
    std::vector<int> pair_irrep(mo.npair, 0);
    for (std::size_t r = 0, rs = 0; r < n; ++r)
        for (std::size_t t = 0; t <= r; ++t, ++rs) pair_irrep[rs] = irrep(r) ^ irrep(t);
    auto relabel = [&]() {
        for (std::size_t r = 0, rs = 0; r < n; ++r)
            for (std::size_t t = 0; t <= r; ++t, ++rs) pair_label[rs] = label[r] ^ label[t];
    };
    relabel();
    for (std::size_t pq = 0; pq < mo.npair; ++pq) {
        const double* row = mo.eri.data() + pq * mo.stride;
        for (std::size_t rs = 0; rs <= pq; ++rs) {
            const std::uint64_t equation = pair_label[pq] ^ pair_label[rs];
            if (equation == 0 || std::fabs(row[rs]) <= tol || pair_irrep[pq] != pair_irrep[rs]) continue;
            const std::uint64_t bit = equation & (~equation + 1);
            for (std::uint64_t& l : label)
                if (l & bit) l ^= equation;
            relabel();
        }
    }
    return label;
}

// The largest integral that connects orbitals of different parity (zero for exact symmetry).
double largest_violation(const MOIntegrals& mo, const std::vector<std::uint64_t>& label, const std::vector<int>& irreps) {
    const std::size_t n = static_cast<std::size_t>(mo.n);
    double v = 0.0;
    std::vector<std::uint64_t> pair_label(mo.npair);
    std::vector<int> pair_irrep(mo.npair, 0);
    for (std::size_t p = 0, pq = 0; p < n; ++p)
        for (std::size_t q = 0; q <= p; ++q, ++pq) {
            pair_label[pq] = label[p] ^ label[q];
            pair_irrep[pq] = irreps.empty() ? 0 : irreps[p] ^ irreps[q];
            if (pair_label[pq] != 0 && pair_irrep[pq] == 0) v = std::max(v, std::fabs(mo.h(p, q)));
        }
    for (std::size_t pq = 0; pq < mo.npair; ++pq) {
        const double* row = mo.eri.data() + pq * mo.stride;
        for (std::size_t rs = 0; rs <= pq; ++rs)
            if (pair_label[pq] != pair_label[rs] && pair_irrep[pq] == pair_irrep[rs]) v = std::max(v, std::fabs(row[rs]));
    }
    return v;
}

// An estimate of |V x| for a CI vector x, V being the integrals that connect different parities and are left out. Every
// integral is weighted with the occupation numbers n of the orbitals that it empties:
//   |V x|^2 = sum_pq h_pq^2 n_q + sum_pqrs (pq|rs)^2 n_q n_s   (each integral with all its permutations).
// Between high virtual orbitals of large basis sets rounding errors reach 1e-8 E_h, but they do not act on x.
double neglected_norm(const MOIntegrals& mo, const std::vector<std::uint64_t>& label, const std::vector<double>& occupation) {
    const std::size_t n = static_cast<std::size_t>(mo.n);
    std::vector<double> pair_occupation(mo.npair);
    std::vector<std::uint64_t> pair_label(mo.npair);
    double sum = 0.0;
    for (std::size_t p = 0, pq = 0; p < n; ++p)
        for (std::size_t q = 0; q <= p; ++q, ++pq) {
            pair_label[pq] = label[p] ^ label[q];
            pair_occupation[pq] = p == q ? occupation[p] : occupation[p] + occupation[q];
            if (pair_label[pq] != 0) sum += mo.h(p, q) * mo.h(p, q) * pair_occupation[pq];
        }
    for (std::size_t pq = 0; pq < mo.npair; ++pq) {
        const double* row = mo.eri.data() + pq * mo.stride;
        for (std::size_t rs = 0; rs <= pq; ++rs)
            if (pair_label[pq] != pair_label[rs]) sum += row[rs] * row[rs] * pair_occupation[pq] * pair_occupation[rs];
    }
    return std::sqrt(sum);
}

}  // namespace ci

// ------------------------------------------------------------------ StringSpace

StringSpace::StringSpace(int n, int N) : n_(n), N_(N) {
    if (n < 1 || n > 65535 || N < 0 || N > n) throw std::invalid_argument("StringSpace: invalid size");
    if (binomial_count(n, N) > 4.0e9) throw std::runtime_error("StringSpace: too many strings");
    binom_.assign(static_cast<std::size_t>(n) + 1, std::vector<std::size_t>(static_cast<std::size_t>(N) + 2, 0));
    for (int i = 0; i <= n; ++i) {
        binom_[static_cast<std::size_t>(i)][0] = 1;
        for (int k = 1; k <= N + 1; ++k)
            binom_[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] =
                i == 0 ? 0
                       : binom_[static_cast<std::size_t>(i) - 1][static_cast<std::size_t>(k) - 1] +
                             binom_[static_cast<std::size_t>(i) - 1][static_cast<std::size_t>(k)];
    }
    count_ = binom_[static_cast<std::size_t>(n)][static_cast<std::size_t>(N)];
    occ_.resize(count_ * static_cast<std::size_t>(N));
    for (std::size_t idx = 0; idx < count_; ++idx) {
        std::size_t rem = idx;
        int hi = n - 1;
        for (int k = N - 1; k >= 0; --k) {
            while (binom_[static_cast<std::size_t>(hi)][static_cast<std::size_t>(k) + 1] > rem) --hi;
            occ_[idx * static_cast<std::size_t>(N) + static_cast<std::size_t>(k)] = static_cast<std::uint16_t>(hi);
            rem -= binom_[static_cast<std::size_t>(hi)][static_cast<std::size_t>(k) + 1];
            --hi;
        }
    }
}

std::size_t StringSpace::index(const std::uint16_t* o) const {
    std::size_t idx = 0;
    for (int k = 0; k < N_; ++k) idx += binom_[o[k]][static_cast<std::size_t>(k) + 1];
    return idx;
}

double csf_count(int n, int N, double S) {
    // Weyl-Paldus: (2S + 1) / (n + 1) * C(n + 1, N/2 - S) * C(n + 1, N/2 + S + 1)
    const double a = 0.5 * N - S, b = 0.5 * N + S + 1.0;
    if (a < -1e-9 || S < -1e-9) return 0.0;
    return (2.0 * S + 1.0) / (n + 1.0) * binomial_count(n + 1, static_cast<int>(std::lround(a))) *
           binomial_count(n + 1, static_cast<int>(std::lround(b)));
}

double binomial_count(int n, int N) {
    if (N < 0 || N > n) return 0.0;
    double r = 1.0;
    for (int i = 1; i <= N; ++i) r = r * (n - N + i) / i;
    return std::round(r);
}

// ------------------------------------------------------------------ estimate

FCISize estimate_fci(int n, int N, int na, int nb, int threads, double memory_limit_mb, double eri_pass_seconds) {
    FCISize s;
    s.orbitals = n;
    s.alpha = na;
    s.beta = nb;
    // 28.0 (OI-07): electrons that do not fit into the orbitals are refused here, before the SCF (27.0:
    // C(n, N) = 0 determinants passed, and the calculation failed after the SCF)
    if (na < 0 || nb < 0 || na + nb < 1 || na > n || nb > n) {
        s.feasible = false;
        char buf[256];
        std::snprintf(buf, sizeof buf,
                      "Full-CI is not possible here: %d alpha and %d beta electrons do not fit into %d orbitals.", na,
                      nb, n);
        s.reason = buf;
        return s;
    }
    s.alpha_strings = binomial_count(n, na);
    s.beta_strings = binomial_count(n, nb);
    s.determinants = s.alpha_strings * s.beta_strings;
    const double t = std::max(1, threads);
    const double nd = n, Nd = N, nn = nd * nd;
    const double ka = binomial_count(n, na - 1), kb = binomial_count(n, nb - 1);
    // Memory: the transformation (half-transformed integrals and per-thread buffers), then
    // the CI arrays and a Davidson subspace of at least three vector pairs.
    const bool dense = ka * kb > 1.0 && nn * nn * 8.0 <= std::min(1024.0 * 1024.0 * 1024.0, 0.5 * memory_limit_mb * 1048576.0);
    const double transform = mo_transform_bytes(static_cast<std::size_t>(N), static_cast<std::size_t>(n)) +
                             t * 4.0 * 81.0 * Nd * Nd * 8.0;
    const double fixed = fixed_fci_bytes(nd, Nd, s.alpha_strings, s.beta_strings, na == nb, ka, kb, dense);
    const int sub = davidson_subspace(s.determinants, fixed, memory_limit_mb * 1048576.0);
    s.memory_bytes = std::max(transform, fixed + 2.0 * sub * 8.0 * s.determinants);
    // Time: matrix products at ~6 GFlop/s per thread, the integral-direct contraction at ~1 GFlop/s.
    const double gemm_rate = 6.0e9 * t, loop_rate = 1.0e9 * t;
    const double transform_flops = (0.5 * Nd * Nd + 0.5 * nd * nd) * 2.0 * (Nd * Nd * nd + Nd * nd * nd);
    // Opposite-spin product: only the columns K_a <= K_b for a symmetric vector (n_alpha == n_beta).
    const double columns = na == nb ? 0.5 * ka * (ka + 1.0) : ka * kb;
    const double sigma_seconds = 2.0 * s.alpha_strings * s.beta_strings * s.beta_strings / gemm_rate +
                                 2.0 * nn * nn * columns / (dense ? gemm_rate : loop_rate);
    s.seconds = 2.0 * eri_pass_seconds + transform_flops / gemm_rate + 14.0 * sigma_seconds;

    if (s.determinants > kMaxFCIDeterminants) {
        s.feasible = false;
        char buf[512];
        std::snprintf(buf, sizeof buf,
                      "Full-CI is not possible here: %d electrons (%d alpha, %d beta) in %d orbitals give %s "
                      "determinants (%s alpha x %s beta strings); one CI vector alone would need %s. "
                      "\xCE\xA8Lab's limit is %s determinants.",
                      na + nb, na, nb, n, count_text(s.determinants).c_str(), count_text(s.alpha_strings).c_str(),
                      count_text(s.beta_strings).c_str(), human_bytes(8.0 * s.determinants).c_str(),
                      count_text(kMaxFCIDeterminants).c_str());
        s.reason = buf;
    } else if (s.memory_bytes > memory_limit_mb * 1048576.0) {
        s.feasible = false;
        char buf[512];
        std::snprintf(buf, sizeof buf,
                      "Full-CI would need about %s of memory (%s determinants, %d orbitals), more than the "
                      "limit of %s.",
                      human_bytes(s.memory_bytes).c_str(), count_text(s.determinants).c_str(), n,
                      human_bytes(memory_limit_mb * 1048576.0).c_str());
        s.reason = buf;
    }
    return s;
}

// ------------------------------------------------------------------ Full-CI

FCIResultGeneral run_fci_determinants(const MOIntegrals& mo, int na, int nb, double nuclear_repulsion, double rhf_energy,
                                      const FCIOptions& opt, const FCIProgress& progress) {
    const auto t0 = Clock::now();
    const int threads = resolve_threads(opt.threads);
    report_progress(JobStage::FullCI);
    // 28.0 (OI-07): n_alpha = 0 or n_beta = 0 is allowed (27.0 required both >= 1)
    if (na < 0 || nb < 0 || na + nb < 1 || na > mo.n || nb > mo.n)
        throw std::runtime_error("Full-CI: invalid number of electrons");
    if (binomial_count(mo.n, na) * binomial_count(mo.n, nb) > kMaxFCIDeterminants)
        throw std::runtime_error("Full-CI: determinant space above the limit");

    // 29.0: the symmetry blocks; while they are searched, H leaves out the (tiny) integrals that connect them
    const SymmetryBlocks blocks(mo, StringSpace(mo.n, na), StringSpace(mo.n, nb), threads, opt.orbital_irreps);
    auto hamiltonian = std::make_unique<FCIHamiltonian>(mo, na, nb, threads, opt.memory_limit_mb * 1048576.0, blocks.parity());
    const std::size_t Na = hamiltonian->alpha_strings(), Nb = hamiltonian->beta_strings(), Nd = hamiltonian->size();
    const bool symmetric = hamiltonian->same_spin_strings();

    FCIResultGeneral r;
    r.orbitals = mo.n;
    r.alpha = na;
    r.beta = nb;
    r.alpha_strings = Na;
    r.beta_strings = Nb;
    r.determinants = Nd;
    r.dense_integrals = hamiltonian->dense();
    r.residual_tol = opt.residual_tol;
    r.energy_tol = opt.energy_tol;

    // Davidson. Subspace size from the memory that is left for vectors.
    const double ka = binomial_count(mo.n, na - 1), kb = binomial_count(mo.n, nb - 1);
    const int max_sub = davidson_subspace(
        static_cast<double>(Nd),
        fixed_fci_bytes(mo.n, static_cast<double>(mo.stride > 0 ? 0.5 * (std::sqrt(8.0 * mo.stride + 1.0) - 1.0) : mo.n),
                        static_cast<double>(Na), static_cast<double>(Nb), symmetric, ka, kb, hamiltonian->dense()),
        opt.memory_limit_mb * 1048576.0);
    // 15.0: spin adaptation (Loewdin projection onto the requested spin, i.e. the CSF space)
    const SpinProjector projector = spin_projector(hamiltonian->alpha(), hamiltonian->beta(), symmetric);
    r.spin_adapted = true;
    r.spin = projector.target;
    r.csfs = csf_count(mo.n, na + nb, projector.target);
    // 29.0: the lowest state over all symmetry blocks
    std::vector<ModelSpace> models = model_spaces(*hamiltonian, blocks, projector.target);
    if (!opt.orbital_irreps.empty()) {  // no trial vectors in the blocks of other representations
        const auto irrep_of = [&](const StringSpace& S, std::size_t I) {
            int g = 0;
            for (int k = 0; k < S.electrons(); ++k) g ^= opt.orbital_irreps[S.occupation(I)[k]];
            return g;
        };
        bool any = false;
        for (ModelSpace& m : models) {
            if (!m.determinants.empty() && (irrep_of(hamiltonian->alpha(), m.determinants[0] / Nb) ^ irrep_of(hamiltonian->beta(), m.determinants[0] % Nb)) != opt.irrep) {
                m = ModelSpace();
                m.complete = true;
            }
            any = any || !m.energies.empty();
        }
        if (!any) throw std::runtime_error("Full-CI: no state of this spin in the representation");
    }
    const StringSpace strings_a(mo.n, na), strings_b(mo.n, nb);
    SearchSpace<FCIHamiltonian> space;
    space.occupations = [&](const std::vector<double>& v) { return occupation_numbers(strings_a, strings_b, v); };
    space.neglected = [&](const std::vector<double>& v) {
        return blocks.parity().empty() ? 0.0 : neglected_norm(mo, blocks.parity(), space.occupations(v));
    };
    space.complete = [&] { return std::make_unique<FCIHamiltonian>(mo, na, nb, threads, opt.memory_limit_mb * 1048576.0); };
    // the SCF determinant: the lowest orbitals (UHF: closed shells of the alpha orbitals, which are used for both spins)
    space.scf = [Nd] {
        std::vector<double> v(Nd, 0.0);
        v[0] = 1.0;
        return v;
    };
    space.open = std::abs(na - nb);
    if (opt.irrep < 0) space.known = opt.known_energy - nuclear_repulsion;
    space.subspace = static_cast<std::size_t>(max_sub);
    space.group_subspace = group_subspace(static_cast<double>(Nd),
        fixed_fci_bytes(mo.n, static_cast<double>(mo.stride > 0 ? 0.5 * (std::sqrt(8.0 * mo.stride + 1.0) - 1.0) : mo.n),
                        static_cast<double>(Na), static_cast<double>(Nb), symmetric, ka, kb, hamiltonian->dense()),
        opt.memory_limit_mb * 1048576.0);
    std::vector<double> x = lowest_state(hamiltonian, blocks, models, projector, space, nuclear_repulsion, opt, progress, r);
    r.above_known = std::max(0.0, r.electronic_energy - space.known);

    r.total_energy = r.electronic_energy + nuclear_repulsion;
    r.correlation_energy = r.total_energy - rhf_energy;
    const FCIHamiltonian& H = *hamiltonian;

    // Normalise the final vector and analyse it.
    const double xn = std::sqrt(dot(x, x));
    for (double& v : x) v /= xn;
    r.hf_weight = x[0] * x[0];
    r.s2 = spin_squared(x, H.alpha(), H.beta());

    // Leading determinants.
    {
        std::vector<std::pair<double, std::size_t>> top;
        const std::size_t keep = 10;
        for (std::size_t i = 0; i < Nd; ++i) {
            const double a = std::fabs(x[i]);
            if (top.size() < keep || a > top.back().first) {
                top.emplace_back(a, i);
                std::sort(top.begin(), top.end(), [](const auto& u, const auto& v) {
                    return u.first > v.first || (u.first == v.first && u.second < v.second);
                });
                if (top.size() > keep) top.pop_back();
            }
        }
        for (const auto& [a, i] : top) {
            if (a < 1e-12) break;
            FCIDeterminant d;
            d.coefficient = x[i];
            const std::uint16_t* oa = H.alpha().occupation(i / Nb);
            const std::uint16_t* ob = H.beta().occupation(i % Nb);
            for (int k = 0; k < na; ++k) {
                d.alpha.push_back(oa[k] + 1);
                if (oa[k] >= na) ++d.excitation;
            }
            for (int k = 0; k < nb; ++k) {
                d.beta.push_back(ob[k] + 1);
                if (ob[k] >= nb) ++d.excitation;
            }
            r.leading.push_back(d);
        }
    }

    // One-particle density matrix and natural occupation numbers.
    {
        const std::size_t n = static_cast<std::size_t>(mo.n);
        std::vector<Matrix> parts(static_cast<std::size_t>(threads), Matrix(n, n));
        const auto& ex = H.alpha_excitations();
        std::atomic<std::size_t> next{0};
        run_parallel(threads, [&](int th) {
            Matrix& g = parts[static_cast<std::size_t>(th)];
            for (std::size_t J; (J = next++) < Na;) {
                const double* cj = x.data() + J * Nb;
                for (const Excitation* e = ex.begin(J); e != ex.end(J); ++e) {
                    const double* ci = x.data() + static_cast<std::size_t>(e->target) * Nb;
                    double s = 0.0;
                    for (std::size_t b = 0; b < Nb; ++b) s += ci[b] * cj[b];
                    g(e->p, e->q) += e->sign * s;
                }
            }
        });
        Matrix gamma(n, n);
        for (const Matrix& g : parts)
            for (std::size_t p = 0; p < n; ++p)
                for (std::size_t q = 0; q < n; ++q) gamma(p, q) += g(p, q);
        // beta part: equal to the alpha part for a symmetric vector (n_alpha == n_beta); 28.0 (OI-01):
        // computed for n_alpha != n_beta (27.0 took 2 gamma_alpha there, so the occupations summed to
        // 2 n_alpha instead of the number of electrons)
        Matrix gamma_b(n, n);
        if (symmetric) {
            gamma_b = gamma;
        } else {
            const auto& exb = H.beta_excitations();
            for (std::size_t J = 0; J < Nb; ++J)
                for (const Excitation* e = exb.begin(J); e != exb.end(J); ++e) {
                    double s = 0.0;
                    for (std::size_t a = 0; a < Na; ++a) s += x[a * Nb + e->target] * x[a * Nb + J];
                    gamma_b(e->p, e->q) += e->sign * s;
                }
        }
        Matrix total(n, n);
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q)
                total(p, q) = 0.5 * (gamma(p, q) + gamma(q, p)) + 0.5 * (gamma_b(p, q) + gamma_b(q, p));
        const EigenResult ne = symmetric_eigen(total);
        r.natural_occupations.assign(ne.values.rbegin(), ne.values.rend());
        r.natural_orbitals = Matrix(n, n);
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t p = 0; p < n; ++p) r.natural_orbitals(p, k) = ne.vectors(p, n - 1 - k);
    }
    if (opt.keep_vector) r.vector = x;
    r.ci_seconds = seconds_since(t0);
    return r;
}

double fci_density_bytes(int n, int na) {
    const double n2 = static_cast<double>(n) * n;
    const double m1 = na >= 1 ? binomial_count(n, na - 1) : 0.0;
    const double m2 = na >= 2 ? binomial_count(n, na - 2) : 0.0;
    const double full = binomial_count(n, na);
    const double a = n2 * m1 * m1, b = n2 * m2 * full;
    return 8.0 * (std::max(a, b) + n2 * n2 + static_cast<double>(Packed4::size_for(static_cast<std::size_t>(n))));
}

CorrelatedDensity fci_densities(int n_orbitals, int na, int nb, const std::vector<double>& x, int threads) {
    if (na != nb) throw std::invalid_argument("fci_densities: closed shell (n_alpha == n_beta) only");
    const int nt = resolve_threads(threads);
    const std::size_t n = static_cast<std::size_t>(n_orbitals), n2 = n * n;
    const StringSpace S(n_orbitals, na);
    const std::size_t Ns = S.size();
    if (x.size() != Ns * Ns) throw std::invalid_argument("fci_densities: CI vector has the wrong length");
    CorrelatedDensity d;
    d.D = Matrix(n, n);
    d.G = Packed4(n);
    // ---- one-particle density: D = <E_pq> = 2 <a+_p,alpha a_q,alpha>
    {
        const Lists<Excitation> ex = single_excitations(S);
        Matrix g(n, n);
        for (std::size_t J = 0; J < Ns; ++J) {
            const double* cj = x.data() + J * Ns;
            for (const Excitation* e = ex.begin(J); e != ex.end(J); ++e) {
                const double* ci = x.data() + static_cast<std::size_t>(e->target) * Ns;
                double s = 0.0;
                for (std::size_t b = 0; b < Ns; ++b) s += ci[b] * cj[b];
                g(e->p, e->q) += e->sign * s;
            }
        }
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q) d.D(p, q) = g(p, q) + g(q, p);
    }
    if (na == 0) return d;
    // dm2 (spin-summed) accumulated as G = dm2 / 2 into the packed array.
    auto add_block = [&](const std::vector<double>& M, double f, bool swap_pairs) {
        // M[(p n + r)][(q n + s)]; term f * M_pq,rs (or M_rs,pq)
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q)
                for (std::size_t r = 0; r < n; ++r)
                    for (std::size_t s = 0; s < n; ++s) {
                        const double val = swap_pairs ? M[(r * n + p) * n2 + s * n + q] : M[(p * n + r) * n2 + q * n + s];
                        if (val != 0.0) d.G.add_raw(p, q, r, s, 0.5 * f * val);
                    }
    };
    const StringSpace S1(n_orbitals, na - 1);
    const std::size_t M1 = S1.size();
    const Lists<Hop> ann = annihilations(S, S1);
    // ---- opposite spin: A_xy(Ka, Kb) = <Ka Kb| a_y,beta a_x,alpha |Psi>
    {
        std::vector<double> A(n2 * M1 * M1, 0.0);
        for (std::size_t Ia = 0; Ia < Ns; ++Ia) {
            check_cancelled();
            for (const Hop* ha = ann.begin(Ia); ha != ann.end(Ia); ++ha)
                for (std::size_t Ib = 0; Ib < Ns; ++Ib) {
                    const double c = x[Ia * Ns + Ib];
                    if (c == 0.0) continue;
                    for (const Hop* hb = ann.begin(Ib); hb != ann.end(Ib); ++hb)
                        A[((static_cast<std::size_t>(ha->orb) * n + hb->orb) * M1 + ha->target) * M1 + hb->target] +=
                            ha->sign * hb->sign * c;
                }
        }
        std::vector<double> Gab(n2 * n2, 0.0);
        gemm(false, true, n2, n2, M1 * M1, 1.0, A.data(), M1 * M1, A.data(), M1 * M1, 0.0, Gab.data(), n2, nt);
        // Gamma^ab_pqrs = Gab[(p,r)][(q,s)]; Gamma^ba_pqrs = Gamma^ab_rspq
        add_block(Gab, 1.0, false);
        add_block(Gab, 1.0, true);
    }
    // ---- same spin: B_xy(K2, Ib) = <K2| a_y a_x |Ia> C(Ia, Ib) (alpha; beta is equal)
    if (na >= 2) {
        const StringSpace S2(n_orbitals, na - 2);
        const std::size_t M2 = S2.size();
        const Lists<Hop> ann2 = annihilations(S1, S2);
        std::vector<double> B(n2 * M2 * Ns, 0.0);
        for (std::size_t Ia = 0; Ia < Ns; ++Ia) {
            check_cancelled();
            const double* c = x.data() + Ia * Ns;
            for (const Hop* h1 = ann.begin(Ia); h1 != ann.end(Ia); ++h1)
                for (const Hop* h2 = ann2.begin(h1->target); h2 != ann2.end(h1->target); ++h2) {
                    const double sg = h1->sign * h2->sign;
                    double* row = B.data() + ((static_cast<std::size_t>(h1->orb) * n + h2->orb) * M2 + h2->target) * Ns;
                    for (std::size_t Ib = 0; Ib < Ns; ++Ib) row[Ib] += sg * c[Ib];
                }
        }
        std::vector<double> Gaa(n2 * n2, 0.0);
        gemm(false, true, n2, n2, M2 * Ns, 1.0, B.data(), M2 * Ns, B.data(), M2 * Ns, 0.0, Gaa.data(), n2, nt);
        add_block(Gaa, 2.0, false);  // alpha-alpha + beta-beta
    }
    return d;
}

SODensities fci_spin_densities(int n_orbitals, int na, int nb, const std::vector<double>& x, const std::vector<double>& y,
                               int threads) {
    const int nt = resolve_threads(threads);
    const std::size_t n = static_cast<std::size_t>(n_orbitals), n2 = n * n;
    const StringSpace Sa(n_orbitals, na), Sb(n_orbitals, nb);
    const std::size_t Na = Sa.size(), Nb = Sb.size();
    if (x.size() != Na * Nb || y.size() != Na * Nb) throw std::invalid_argument("fci_spin_densities: CI vector has the wrong length");
    SODensities d;
    d.n[0] = d.n[1] = n_orbitals;
    d.lambda_converged = true;
    // ---- one-particle: D^s_pq = 1/2 (<x|a+_ps a_qs|y> + <y|a+_ps a_qs|x>)
    {
        Matrix ga(n, n), gb(n, n);
        const Lists<Excitation> exa = single_excitations(Sa);
        for (std::size_t J = 0; J < Na; ++J) {
            const double* yj = y.data() + J * Nb;
            for (const Excitation* e = exa.begin(J); e != exa.end(J); ++e) {
                const double* xi = x.data() + static_cast<std::size_t>(e->target) * Nb;
                double s = 0.0;
                for (std::size_t b = 0; b < Nb; ++b) s += xi[b] * yj[b];
                ga(e->p, e->q) += e->sign * s;
            }
        }
        const Lists<Excitation> exb = single_excitations(Sb);
        for (std::size_t J = 0; J < Nb; ++J)
            for (const Excitation* e = exb.begin(J); e != exb.end(J); ++e) {
                double s = 0.0;
                for (std::size_t a = 0; a < Na; ++a) s += x[a * Nb + e->target] * y[a * Nb + J];
                gb(e->p, e->q) += e->sign * s;
            }
        d.D[0] = Matrix(n, n);
        d.D[1] = Matrix(n, n);
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q) {
                d.D[0](p, q) = 0.5 * (ga(p, q) + ga(q, p));
                d.D[1](p, q) = 0.5 * (gb(p, q) + gb(q, p));
            }
    }
    d.Gaa.assign(n2 * n2, 0.0);
    d.Gbb.assign(n2 * n2, 0.0);
    d.Gab.assign(n2 * n2, 0.0);
    // M[(p n + r)][(q n + s)] -> G[p][q][r][s] with factor f
    auto store = [&](const std::vector<double>& M, double f, std::vector<double>& G) {
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t r = 0; r < n; ++r)
                for (std::size_t q = 0; q < n; ++q)
                    for (std::size_t s = 0; s < n; ++s) G[((p * n + q) * n + r) * n + s] += f * M[(p * n + r) * n2 + q * n + s];
    };
    // symmetric bilinear product sum_K (A_x[i][K] A_y[j][K] + A_y[i][K] A_x[j][K]) / 2
    auto bilinear = [&](const std::vector<double>& Ax, const std::vector<double>& Ay, std::size_t cols) {
        std::vector<double> M(n2 * n2, 0.0);
        if (cols == 0) return M;
        gemm(false, true, n2, n2, cols, 0.5, Ax.data(), cols, Ay.data(), cols, 0.0, M.data(), n2, nt);
        gemm(false, true, n2, n2, cols, 0.5, Ay.data(), cols, Ax.data(), cols, 1.0, M.data(), n2, nt);
        return M;
    };
    // ---- alpha-beta: G_ab,pqrs = <a+_pa a+_rb a_sb a_qa>, A_xy(Ka, Kb) = <Ka Kb| a_yb a_xa |Psi>
    if (na >= 1 && nb >= 1) {
        const StringSpace Sa1(n_orbitals, na - 1), Sb1(n_orbitals, nb - 1);
        const std::size_t Ma = Sa1.size(), Mb = Sb1.size();
        const Lists<Hop> anna = annihilations(Sa, Sa1), annb = annihilations(Sb, Sb1);
        auto inter = [&](const std::vector<double>& c) {
            std::vector<double> A(n2 * Ma * Mb, 0.0);
            for (std::size_t Ia = 0; Ia < Na; ++Ia) {
                check_cancelled();
                for (const Hop* ha = anna.begin(Ia); ha != anna.end(Ia); ++ha)
                    for (std::size_t Ib = 0; Ib < Nb; ++Ib) {
                        const double v = c[Ia * Nb + Ib];
                        if (v == 0.0) continue;
                        for (const Hop* hb = annb.begin(Ib); hb != annb.end(Ib); ++hb)
                            A[((static_cast<std::size_t>(ha->orb) * n + hb->orb) * Ma + ha->target) * Mb + hb->target] +=
                                ha->sign * hb->sign * v;
                    }
            }
            return A;
        };
        const std::vector<double> Ax = inter(x), Ay = inter(y);
        store(bilinear(Ax, Ay, Ma * Mb), 1.0, d.Gab);
    }
    // ---- same spin: G_ss,pqrs = 1/2 <a+_ps a+_rs a_ss a_qs>, B_xy(K2, J) = <K2| a_y a_x |I> C
    for (int sp = 0; sp < 2; ++sp) {
        const int ne = sp ? nb : na;
        if (ne < 2) continue;
        const StringSpace& S = sp ? Sb : Sa;
        const StringSpace S1(n_orbitals, ne - 1), S2(n_orbitals, ne - 2);
        const std::size_t M2 = S2.size(), No = sp ? Na : Nb;  // the other spin's strings
        const Lists<Hop> ann1 = annihilations(S, S1), ann2 = annihilations(S1, S2);
        auto inter = [&](const std::vector<double>& c) {
            std::vector<double> B(n2 * M2 * No, 0.0);
            for (std::size_t I = 0; I < S.size(); ++I) {
                check_cancelled();
                for (const Hop* h1 = ann1.begin(I); h1 != ann1.end(I); ++h1)
                    for (const Hop* h2 = ann2.begin(h1->target); h2 != ann2.end(h1->target); ++h2) {
                        const double sg = h1->sign * h2->sign;
                        double* row = B.data() + ((static_cast<std::size_t>(h1->orb) * n + h2->orb) * M2 + h2->target) * No;
                        if (sp == 0)
                            for (std::size_t J = 0; J < No; ++J) row[J] += sg * c[I * Nb + J];
                        else
                            for (std::size_t J = 0; J < No; ++J) row[J] += sg * c[J * Nb + I];
                    }
            }
            return B;
        };
        const std::vector<double> Bx = inter(x), By = inter(y);
        store(bilinear(Bx, By, M2 * No), 0.5, sp ? d.Gbb : d.Gaa);
    }
    return d;
}

bool resolve_degeneracy(bool positive, std::vector<double>& first, std::vector<double>& y, const std::vector<double>& b) {
    const double yy = dot(y, y);
    if (kResponseShift * yy > kStateMixing) return false;
    if (!positive) return true;
    if (std::fabs(dot(first, b) - dot(y, b)) > kStateMixing) return false;
    if (std::sqrt(yy) > 1.0e-3 * std::sqrt(dot(first, first))) y.swap(first);  // the energy difference is resolved
    return true;
}

FCIResponse fci_vector_responses(const MOIntegrals& mo, int na, int nb, const std::vector<double>& c,
                                 double E, std::size_t count, const std::function<MOIntegrals(std::size_t)>& perturbation,
                                 int threads, double memory_limit_mb, double tol, int max_iter) {
    const int nt = resolve_threads(threads);
    const FCIHamiltonian H(mo, na, nb, nt, memory_limit_mb * 1048576.0);
    const std::size_t Nd = H.size(), Na = H.alpha_strings();
    if (c.size() != Nd) throw std::invalid_argument("fci_vector_responses: CI vector has the wrong length");
    const bool symmetric = H.same_spin_strings();
    const std::vector<double>& hd = H.diagonal();
    std::vector<double> prec(Nd);
    for (std::size_t i = 0; i < Nd; ++i) {
        double d = hd[i] - E;
        if (d < 1.0e-4) d = 1.0e-4;  // the ground state lies below every diagonal element
        prec[i] = 1.0 / d;
    }
    // 15.0: the responses stay in the space of the requested spin (Loewdin projector, as the Davidson
    // vectors): an open-shell state need not be the lowest of its M_S space
    const SpinProjector projector = spin_projector(H.alpha(), H.beta(), symmetric);
    auto project = [&](std::vector<double>& w) {
        if (symmetric) make_symmetric(w, Na);
        projector.apply(w);
        axpy(-dot(c, w), c, w);
    };
    FCIResponse out;
    out.vectors.resize(count);
    out.energy_derivatives.assign(count, 0.0);
    std::vector<double> s, b, r(Nd), z(Nd), p(Nd), Ap;
    for (std::size_t x = 0; x < count; ++x) {
        check_cancelled();
        report_progress(JobStage::Hessian, 7, 0.0, static_cast<double>(x + 1));
        {
            const MOIntegrals Hx_ints = perturbation(x);
            const FCIHamiltonian Hx(Hx_ints, na, nb, nt, memory_limit_mb * 1048576.0);
            Hx.apply(c, s, symmetric);
        }
        const double Ex = dot(c, s);
        out.energy_derivatives[x] = Ex;
        for (std::size_t i = 0; i < Nd; ++i) r[i] = -(s[i] - Ex * c[i]);
        project(r);
        std::vector<double> y;
        b = r;
        double bn = std::sqrt(dot(r, r));
        if (bn < 1.0e-14) {
            out.vectors[x].assign(Nd, 0.0);
            continue;
        }
        double rn = bn;
        int it = 0;
        // (H - E + shift) y = b; false: H - E is not positive (29.0; until 28.0 an exception)
        auto solve = [&](double shift) {
            y.assign(Nd, 0.0);
            r = b;
            for (std::size_t i = 0; i < Nd; ++i) z[i] = prec[i] * r[i];
            project(z);
            p = z;
            double rz = dot(r, z);
            for (it = 1; it <= max_iter; ++it) {
                check_cancelled();
                H.apply(p, Ap, symmetric);
                axpy(-(E - shift), p, Ap);
                project(Ap);
                const double pAp = dot(p, Ap);
                if (!(pAp > 0.0)) {
                    out.higher = pAp < -1.0e-6 * dot(p, p);  // c is not the lowest state
                    return false;
                }
                const double alpha = rz / pAp;
                axpy(alpha, p, y);
                axpy(-alpha, Ap, r);
                rn = std::sqrt(dot(r, r));
                if (rn < tol) break;
                for (std::size_t i = 0; i < Nd; ++i) z[i] = prec[i] * r[i];
                project(z);
                const double rz_new = dot(r, z);
                const double beta = rz_new / rz;
                rz = rz_new;
                for (std::size_t i = 0; i < Nd; ++i) p[i] = z[i] + beta * p[i];
            }
            return true;
        };
        // 29.0: y.(H - E).y / y.y: if a state of (almost) the same energy dominates the response, this is its distance. Until 28.0
        // such responses (Jahn-Teller) gave Hessians without a meaning.
        const bool positive = solve(0.0);
        if (!positive || std::fabs(dot(y, b)) < kNearlyDegenerate * dot(y, y)) {
            std::vector<double> first = y;
            if (out.higher || !solve(kResponseShift) || !resolve_degeneracy(positive, first, y, b)) {
                out.degenerate = true;
                out.converged = false;
                return out;
            }
        }
        project(y);
        out.vectors[x] = std::move(y);
        out.iterations = std::max(out.iterations, std::min(it, max_iter));
        out.residual = std::max(out.residual, rn);
        if (!(rn < tol)) out.converged = false;
    }
    return out;
}

}  // namespace psilab
