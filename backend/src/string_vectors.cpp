// ΨLab 29.0: vectors over determinants sorted by excitation level (see string_vectors.h).
#include "psilab/string_vectors.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <stdexcept>

#include "psilab/job.h"
#include "psilab/parallel.h"

namespace psilab {
namespace strings {

namespace {

std::size_t pair_index(std::size_t p, std::size_t q) { return q * (q - 1) / 2 + p; }  // p < q
double parity(int k) { return (k & 1) ? -1.0 : 1.0; }

double choose(double n, int k) {
    if (k < 0 || n < k) return 0.0;
    double c = 1.0;
    for (int i = 0; i < k; ++i) c *= (n - i) / (i + 1);
    return std::round(c);
}

// f(task) for 0 ... tasks - 1, taken one after the other by the threads; every task writes its own part of the
// result, so that the result does not depend on the number of threads. Stops soon after a cancellation of the job.
template <class F>
void parallel_tasks(int threads, std::size_t tasks, F f) {
    const int t = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(std::max(1, threads)), tasks));
    std::atomic<std::size_t> next{0};
    auto work = [&](int) {
        for (std::size_t k = next.fetch_add(1); k < tasks; k = next.fetch_add(1)) {
            check_cancelled();
            f(k);
        }
    };
    if (t <= 1) work(0);
    else run_parallel(t, work);
}

}  // namespace

// ---- subsets --------------------------------------------------------------------------------------------------

SetFamily::SetFamily(int m, int kmax) : m_(m), kmax_(std::min(m, kmax)) {
    const std::size_t K = static_cast<std::size_t>(kmax_) + 1;
    binom_.assign(static_cast<std::size_t>(m) + 1, std::vector<std::size_t>(K + 1, 0));
    for (std::size_t i = 0; i < binom_.size(); ++i) {
        binom_[i][0] = 1;
        for (std::size_t k = 1; k <= K; ++k) binom_[i][k] = i == 0 ? 0 : binom_[i - 1][k - 1] + binom_[i - 1][k];
    }
    count_.resize(K);
    elem_.resize(K);
    rem_.resize(K);
    add_.resize(K);
    for (std::size_t k = 0; k < K; ++k) {
        count_[k] = binom_[static_cast<std::size_t>(m)][k];
        if (count_[k] > 0xfffffff0u) throw std::length_error("too many strings");
        elem_[k].resize(count_[k] * k);
        // colexicographic order: index = sum of C(e_x, x + 1)
        std::vector<std::uint16_t> s(k);
        for (std::size_t x = 0; x < k; ++x) s[x] = static_cast<std::uint16_t>(x);
        for (std::size_t i = 0; i < count_[k]; ++i) {
            std::copy(s.begin(), s.end(), elem_[k].begin() + static_cast<std::ptrdiff_t>(i * k));
            for (std::size_t x = 0; x < k; ++x) {
                if (x + 1 == k || s[x] + 1 < s[x + 1]) {
                    ++s[x];
                    for (std::size_t y = 0; y < x; ++y) s[y] = static_cast<std::uint16_t>(y);
                    break;
                }
            }
        }
    }
    std::vector<std::uint16_t> t;
    for (int k = 0; k <= kmax_; ++k) {
        const std::size_t kk = static_cast<std::size_t>(k);
        rem_[kk].resize(count_[kk] * kk);
        const std::size_t free = static_cast<std::size_t>(m - k);
        if (k < kmax_) add_[kk].resize(count_[kk] * free);
        for (std::size_t i = 0; i < count_[kk]; ++i) {
            const std::uint16_t* e = elements(k, i);
            for (std::size_t x = 0; x < kk; ++x) {
                t.assign(e, e + k);
                t.erase(t.begin() + static_cast<std::ptrdiff_t>(x));
                rem_[kk][i * kk + x] = static_cast<std::uint32_t>(index(t.data(), k - 1));
            }
            if (k == kmax_) continue;
            std::size_t n = i * free;
            int pos = 0;
            for (int v = 0; v < m; ++v) {
                if (pos < k && e[pos] == v) {
                    ++pos;
                    continue;
                }
                t.assign(e, e + k);
                t.insert(t.begin() + pos, static_cast<std::uint16_t>(v));
                Added& a = add_[kk][n++];
                a.set = static_cast<std::uint32_t>(index(t.data(), k + 1));
                a.e = static_cast<std::uint16_t>(v);
                a.pos = static_cast<std::uint16_t>(pos);
            }
        }
    }
}

std::size_t SetFamily::index(const std::uint16_t* s, int k) const {
    std::size_t i = 0;
    for (int x = 0; x < k; ++x) i += binom_[s[x]][static_cast<std::size_t>(x) + 1];
    return i;
}

const SetFamily::Table& SetFamily::splits(int a, int ax) const {
    const auto key = std::make_pair(a, ax);
    const auto it = splits_.find(key);
    if (it != splits_.end()) return it->second;
    Table& T = splits_[key];
    const int ay = a - ax;
    // the choices of ax positions among a
    std::vector<std::vector<int>> choice;
    for (unsigned mask = 0; mask < (1u << a); ++mask) {
        std::vector<int> c;
        for (int x = 0; x < a; ++x)
            if (mask >> x & 1u) c.push_back(x);
        if (static_cast<int>(c.size()) == ax) choice.push_back(c);
    }
    T.per_set = choice.size();
    T.t.resize(count(a) * T.per_set);
    std::vector<std::uint16_t> X(static_cast<std::size_t>(ax)), Y(static_cast<std::size_t>(ay));
    for (std::size_t i = 0; i < count(a); ++i) {
        const std::uint16_t* e = elements(a, i);
        for (std::size_t c = 0; c < choice.size(); ++c) {
            std::size_t nx = 0, ny = 0;
            int inversions = 0;  // elements of Y before an element of X
            for (int x = 0; x < a; ++x) {
                if (nx < choice[c].size() && choice[c][nx] == x) {
                    X[nx++] = e[x];
                    inversions += static_cast<int>(ny);
                } else {
                    Y[ny++] = e[x];
                }
            }
            Triple& t = T.t[i * T.per_set + c];
            t.x = static_cast<std::uint32_t>(index(X.data(), ax));
            t.y = static_cast<std::uint32_t>(index(Y.data(), ay));
            t.sign = parity(inversions);
        }
    }
    return T;
}

const SetFamily::Table& SetFamily::unions(int ax, int ay) const {
    const auto key = std::make_pair(ax, ay);
    const auto it = unions_.find(key);
    if (it != unions_.end()) return it->second;
    const Table& S = splits(ax + ay, ax);
    Table& T = unions_[key];
    const std::size_t nx = count(ax);
    T.per_set = nx ? S.t.size() / nx : 0;
    T.t.resize(nx * T.per_set);
    std::vector<std::size_t> used(nx, 0);
    for (std::size_t s = 0; s < count(ax + ay); ++s)
        for (std::size_t c = 0; c < S.per_set; ++c) {
            const Triple& t = S.t[s * S.per_set + c];
            T.t[t.x * T.per_set + used[t.x]++] = {static_cast<std::uint32_t>(s), t.y, t.sign};
        }
    return T;
}

// ---- strings of one spin ----------------------------------------------------------------------------------------

SpinStrings::SpinStrings(int N, int V, int highest)
    : holes(N, std::min({N, V, highest}) + 2), parts(V, std::min({N, V, highest})), N_(N), V_(V),
      A_(std::min({N, V, highest})) {
    for (int a = 0; a <= A_; ++a) {
        eta_.emplace_back(holes.count(a));
        for (std::size_t H = 0; H < holes.count(a); ++H) {
            const std::uint16_t* h = holes.elements(a, H);
            int k = 0;
            for (int x = 0; x < a; ++x) k += N_ - 1 - h[x] - (a - 1 - x);
            eta_.back()[H] = parity(k);
        }
        if (holes.count(a) * parts.count(a) > 0xfffffff0u) throw std::length_error("too many strings");
    }
    for (int v = 0; v < 2; ++v) links_[v].resize(static_cast<std::size_t>(classes1()) + 1);
    for (int c = 1; c <= classes1(); ++c) {
        const std::size_t cc = static_cast<std::size_t>(c), np = parts.count(c - 1);
        links_[0][cc].resize(static_cast<std::size_t>(N_));
        links_[1][cc].resize(static_cast<std::size_t>(V_));
        for (std::size_t H = 0; H < holes.count(c); ++H) {
            const std::uint16_t* h = holes.elements(c, H);
            // occupied orbital j: from the string (H \ j, P) of level c - 1
            for (int x = 0; x < c; ++x) {
                const std::size_t Hj = holes.without(c, H, x);
                const double s = eta(c - 1, Hj) * parity(h[x] - x);
                for (std::size_t P = 0; P < np; ++P)
                    links_[0][cc][h[x]].push_back({static_cast<std::uint32_t>(H * np + P), static_cast<std::uint32_t>(Hj * np + P), s});
            }
            if (c > A_) continue;
            // virtual orbital v: from the string (H, P u v) of level c
            const double s = eta(c, H) * parity(N_ - c);
            for (std::size_t P = 0; P < np; ++P) {
                const SetFamily::Added* w = parts.with(c - 1, P);
                for (int x = 0; x < V_ - c + 1; ++x)
                    links_[1][cc][w[x].e].push_back({static_cast<std::uint32_t>(H * np + P),
                                                     static_cast<std::uint32_t>(H * parts.count(c) + w[x].set), s * parity(w[x].pos)});
            }
        }
    }
}

StringSpaces::StringSpaces(const int nocc[2], const int nvir[2], int highest, bool sym, int nthreads)
    : a(nocc[0], nvir[0], highest), b(nocc[1], nvir[1], highest), highest_rank(highest), symmetric(sym), threads(nthreads) {
    if (sym && (nocc[0] != nocc[1] || nvir[0] != nvir[1])) throw std::logic_error("StringSpaces: not a closed shell");
}

// ---- vectors ----------------------------------------------------------------------------------------------------

StringVector::StringVector(const StringSpaces& sp, int lo, int hi) : sp_(&sp), lo_(lo), hi_(std::min(hi, sp.max_rank())) {
    na_ = std::max(0, std::min(sp.a.levels(), hi_));
    nb_ = std::max(0, std::min(sp.b.levels(), hi_));
    offset_.assign(static_cast<std::size_t>((na_ + 1) * (nb_ + 1)), 0);
    std::size_t n = 0;
    for (int r = lo_; r <= hi_; ++r)
        for (int a = std::max(0, r - nb_); a <= std::min(r, na_); ++a) {
            offset_[index(a, r - a)] = n;
            n += sp.a.size(a) * sp.b.size(r - a);
        }
    data_.assign(n, 0.0);
}

void StringVector::zero() { std::fill(data_.begin(), data_.end(), 0.0); }

void StringVector::add(double f, const StringVector& x) {
    for (int r = std::max(lo_, x.lo_); r <= std::min(hi_, x.hi_); ++r)
        for (int a = std::max(0, r - nb_); a <= std::min(r, na_); ++a) {
            const std::size_t n = sp_->a.size(a) * sp_->b.size(r - a);
            double* y = block(a, r - a);
            const double* p = x.block(a, r - a);
            for (std::size_t i = 0; i < n; ++i) y[i] += f * p[i];
        }
}

double StringVector::dot(const StringVector& x) const {
    double s = 0.0;
    for (int r = std::max(lo_, x.lo_); r <= std::min(hi_, x.hi_); ++r)
        for (int a = std::max(0, r - nb_); a <= std::min(r, na_); ++a) {
            const std::size_t n = sp_->a.size(a) * sp_->b.size(r - a);
            const double *y = block(a, r - a), *p = x.block(a, r - a);
            double t = 0.0;
            for (std::size_t i = 0; i < n; ++i) t += y[i] * p[i];
            s += t;
        }
    return s;
}

double StringVector::rank_norm(int r) const {
    double s = 0.0;
    if (r < lo_ || r > hi_) return 0.0;
    for (int a = std::max(0, r - nb_); a <= std::min(r, na_); ++a) {
        const std::size_t n = sp_->a.size(a) * sp_->b.size(r - a);
        const double* y = block(a, r - a);
        for (std::size_t i = 0; i < n; ++i) s += y[i] * y[i];
    }
    return std::sqrt(s);
}

void StringVector::mirror() {
    for (int r = lo_; r <= hi_; ++r)
        for (int a = std::max(0, r - nb_); a <= std::min(r, na_); ++a) {
            const int b = r - a;
            if (a > b) continue;
            const std::size_t m = sp_->a.size(a), n = sp_->b.size(b);
            double* to = block(a, b);
            const double* from = block(b, a);
            constexpr std::size_t B = 32;
            for (std::size_t i0 = 0; i0 < m; i0 += B)
                for (std::size_t j0 = a == b ? i0 : 0; j0 < n; j0 += B)
                    for (std::size_t i = i0; i < std::min(m, i0 + B); ++i)
                        for (std::size_t j = a == b ? std::max(j0, i + 1) : j0; j < std::min(n, j0 + B); ++j)
                            to[i * n + j] = from[j * m + i];
        }
}

// ---- products -----------------------------------------------------------------------------------------------------

namespace {

// out(o) += w sum over (p, q) of sign p(.) q(.), the rows and columns of p and q from tables of the rows and columns
// of the output block
struct Combination {
    const SetFamily::Table *ha, *pa, *hb, *pb;  // holes and particles, alpha and beta
    const double *p, *q;
    std::size_t p_parts_a, q_parts_a, p_parts_b, q_parts_b;  // particle sets per hole set of p and q
    std::size_t p_cols, q_cols, p_rows, q_rows;
    double w;
};

struct ProductTask {
    double* out;
    std::size_t parts_a, parts_b, cols, r0, r1, c0, c1;
    const std::vector<Combination>* terms;
};

void run_product_task(const ProductTask& T) {
    static thread_local std::vector<double> P, Q;
    static thread_local std::vector<std::uint32_t> pc, qc;
    static thread_local std::vector<double> sg;
    const std::size_t m = T.c1 - T.c0;
    for (const Combination& c : *T.terms) {
        const std::size_t nh = c.hb->per_set, np = c.pb->per_set, nk = nh * np, len = nk * m;
        if (!nk) continue;
        pc.resize(len);
        qc.resize(len);
        sg.resize(len);
        for (std::size_t J = T.c0; J < T.c1; ++J) {
            const std::size_t H = J / T.parts_b, S = J % T.parts_b;
            for (std::size_t kh = 0; kh < nh; ++kh) {
                const SetFamily::Triple& h = c.hb->t[H * nh + kh];
                for (std::size_t kp = 0; kp < np; ++kp) {
                    const SetFamily::Triple& s = c.pb->t[S * np + kp];
                    const std::size_t pos = (kh * np + kp) * m + (J - T.c0);
                    pc[pos] = static_cast<std::uint32_t>(h.x * c.p_parts_b + s.x);
                    qc[pos] = static_cast<std::uint32_t>(h.y * c.q_parts_b + s.y);
                    sg[pos] = c.w * h.sign * s.sign;
                }
            }
        }
        P.resize(c.p_rows * len);
        Q.resize(c.q_rows * len);
        for (std::size_t r = 0; r < c.p_rows; ++r) {
            const double* x = c.p + r * c.p_cols;
            double* y = P.data() + r * len;
            for (std::size_t k = 0; k < len; ++k) y[k] = sg[k] * x[pc[k]];
        }
        for (std::size_t r = 0; r < c.q_rows; ++r) {
            const double* x = c.q + r * c.q_cols;
            double* y = Q.data() + r * len;
            for (std::size_t k = 0; k < len; ++k) y[k] = x[qc[k]];
        }
        const std::size_t ah = c.ha->per_set, ap = c.pa->per_set;
        for (std::size_t I = T.r0; I < T.r1; ++I) {
            const std::size_t H = I / T.parts_a, S = I % T.parts_a;
            double* out = T.out + I * T.cols + T.c0;
            for (std::size_t kh = 0; kh < ah; ++kh) {
                const SetFamily::Triple& h = c.ha->t[H * ah + kh];
                for (std::size_t kp = 0; kp < ap; ++kp) {
                    const SetFamily::Triple& s = c.pa->t[S * ap + kp];
                    const double* x = P.data() + (h.x * c.p_parts_a + s.x) * len;
                    const double* y = Q.data() + (h.y * c.q_parts_a + s.y) * len;
                    if (h.sign * s.sign > 0.0) {
                        for (std::size_t k = 0; k < len; k += m)
                            for (std::size_t j = 0; j < m; ++j) out[j] += x[k + j] * y[k + j];
                    } else {
                        for (std::size_t k = 0; k < len; k += m)
                            for (std::size_t j = 0; j < m; ++j) out[j] -= x[k + j] * y[k + j];
                    }
                }
            }
        }
    }
}

bool all_zero(const double* x, std::size_t n) {
    for (std::size_t i = 0; i < n; ++i)
        if (x[i] != 0.0) return false;
    return true;
}

// Product (unions = false: out = z, p = x, q = y) or contraction (out = x, p = z, q = y).
void combine(StringVector& out, const StringVector& p, const StringVector& q, const RankWeight& w, int lo, int hi, bool contraction) {
    const StringSpaces& sp = out.spaces();
    const SpinStrings &A = sp.a, &B = sp.b;
    // blocks of q without contribution
    std::map<std::pair<int, int>, bool> q_zero;
    for (int a = 0; a <= A.levels(); ++a)
        for (int b = 0; b <= B.levels(); ++b)
            if (q.has(a, b)) q_zero[{a, b}] = all_zero(q.block(a, b), A.size(a) * B.size(b));
    std::vector<std::unique_ptr<std::vector<Combination>>> lists;
    std::vector<ProductTask> tasks;
    for (int r = std::max(lo, out.lo()); r <= std::min(hi, out.hi()); ++r)
        for (int a = 0; a <= A.levels(); ++a) {
            const int b = r - a;
            if (!out.has(a, b) || (sp.symmetric && a < b)) continue;
            auto list = std::make_unique<std::vector<Combination>>();
            std::size_t kmax = 1, rows_max = 1;
            for (int qa = 0; qa <= A.levels(); ++qa)
                for (int qb = 0; qb <= B.levels(); ++qb) {
                    const int xa = contraction ? a + qa : a - qa, xb = contraction ? b + qb : b - qb;
                    if (!q.has(qa, qb) || !p.has(xa, xb) || q_zero[{qa, qb}]) continue;
                    const double f = contraction ? w(xa + xb, r) : w(r, xa + xb);
                    if (f == 0.0) continue;
                    Combination c;
                    c.ha = contraction ? &A.holes.unions(a, qa) : &A.holes.splits(a, xa);
                    c.pa = contraction ? &A.parts.unions(a, qa) : &A.parts.splits(a, xa);
                    c.hb = contraction ? &B.holes.unions(b, qb) : &B.holes.splits(b, xb);
                    c.pb = contraction ? &B.parts.unions(b, qb) : &B.parts.splits(b, xb);
                    c.p = p.block(xa, xb);
                    c.q = q.block(qa, qb);
                    c.p_parts_a = A.parts.count(xa);
                    c.q_parts_a = A.parts.count(qa);
                    c.p_parts_b = B.parts.count(xb);
                    c.q_parts_b = B.parts.count(qb);
                    c.p_rows = A.size(xa);
                    c.q_rows = A.size(qa);
                    c.p_cols = B.size(xb);
                    c.q_cols = B.size(qb);
                    c.w = f;
                    kmax = std::max(kmax, c.hb->per_set * c.pb->per_set);
                    rows_max = std::max({rows_max, c.p_rows, c.q_rows});
                    list->push_back(c);
                }
            if (list->empty()) continue;
            ProductTask t;
            t.out = out.block(a, b);
            t.parts_a = A.parts.count(a);
            t.parts_b = B.parts.count(b);
            t.cols = B.size(b);
            t.terms = list.get();
            const std::size_t rows = A.size(a);
            // columns per task: the gathered rows of p and q stay below 16 MB
            const std::size_t fit = (std::size_t{1} << 20) / (kmax * rows_max);
            const std::size_t mc = std::min<std::size_t>(64, std::max<std::size_t>(8, fit));
            const std::size_t mr = t.cols >= 8 * mc ? rows : std::max<std::size_t>(256, rows / 16 + 1);
            for (t.c0 = 0; t.c0 < t.cols; t.c0 += mc) {
                t.c1 = std::min(t.cols, t.c0 + mc);
                for (t.r0 = sp.symmetric && a == b ? t.c0 : 0; t.r0 < rows; t.r0 += mr) {
                    t.r1 = std::min(rows, t.r0 + mr);
                    tasks.push_back(t);
                }
            }
            lists.push_back(std::move(list));
        }
    parallel_tasks(sp.threads, tasks.size(), [&](std::size_t k) { run_product_task(tasks[k]); });
    if (sp.symmetric && !tasks.empty()) out.mirror();
}

}  // namespace

void add_product(StringVector& z, const StringVector& x, const StringVector& y, const RankWeight& w, int zlo, int zhi) {
    combine(z, x, y, w, zlo, zhi, false);
}

void add_contraction(StringVector& x, const StringVector& y, const StringVector& z, const RankWeight& w, int xlo, int xhi) {
    combine(x, z, y, w, xlo, xhi, true);
}

// ---- integrals ------------------------------------------------------------------------------------------------------

namespace {
// pairs i < k of the types oo, ov, vv: (i, k) counted within their spaces
std::size_t same_pairs(int type, int N, int V) {
    const std::size_t n = static_cast<std::size_t>(N), v = static_cast<std::size_t>(V);
    return type == 0 ? n * (n - (n > 0)) / 2 : (type == 1 ? n * v : v * (v - (v > 0)) / 2);
}
template <class F>
void for_same_pairs(int type, std::size_t N, std::size_t V, F f) {  // f(row, orbital i, orbital k)
    if (type == 1) {
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t a = 0; a < V; ++a) f(i * V + a, i, N + a);
    } else {
        const std::size_t n = type == 0 ? N : V, off = type == 0 ? 0 : N;
        for (std::size_t q = 1; q < n; ++q)
            for (std::size_t p = 0; p < q; ++p) f(pair_index(p, q), off + p, off + q);
    }
}
std::size_t opposite_pairs(int type, const std::size_t N[2], const std::size_t V[2]) {
    return (type & 2 ? V[0] : N[0]) * (type & 1 ? V[1] : N[1]);
}
}  // namespace

StringIntegrals string_integrals(const StringSpaces& sp, const Matrix h[2], const IntegralFunction& g) {
    StringIntegrals I;
    const std::size_t N[2] = {static_cast<std::size_t>(sp.a.occupied()), static_cast<std::size_t>(sp.b.occupied())};
    const std::size_t V[2] = {static_cast<std::size_t>(sp.a.virtuals()), static_cast<std::size_t>(sp.b.virtuals())};
    for (int s = 0; s < 2; ++s) {
        const std::size_t n = N[s] + V[s];
        I.h[s] = h[s];
        I.f[s] = Matrix(n, n);
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q) {
                double v = h[s](p, q);
                if (g) {
                    for (std::size_t j = 0; j < N[s]; ++j) v += g(s, s, p, q, j, j) - g(s, s, p, j, j, q);
                    for (std::size_t j = 0; j < N[1 - s]; ++j) v += g(s, 1 - s, p, q, j, j);
                }
                I.f[s](p, q) = v;
            }
        for (std::size_t i = 0; i < N[s]; ++i) I.reference += 0.5 * (h[s](i, i) + I.f[s](i, i));
    }
    if (!g) return I;
    I.two_electron = true;
    for (int s = 0; s < (sp.symmetric ? 1 : 2); ++s)
        for (int to = 0; to < 3; ++to)
            for (int ti = 0; ti < 3; ++ti) {
                const std::size_t cols = same_pairs(ti, static_cast<int>(N[s]), static_cast<int>(V[s]));
                I.same[s][to][ti].resize(same_pairs(to, static_cast<int>(N[s]), static_cast<int>(V[s])) * cols);
                for_same_pairs(to, N[s], V[s], [&](std::size_t r, std::size_t i, std::size_t k) {
                    double* row = I.same[s][to][ti].data() + r * cols;
                    for_same_pairs(ti, N[s], V[s], [&](std::size_t c, std::size_t j, std::size_t l) {
                        row[c] = g(s, s, i, j, k, l) - g(s, s, i, l, k, j);
                    });
                });
            }
    for (int to = 0; to < 4; ++to)
        for (int ti = 0; ti < 4; ++ti) {
            const std::size_t cols = opposite_pairs(ti, N, V), nk = to & 1 ? V[1] : N[1], nl = ti & 1 ? V[1] : N[1];
            I.opposite[to][ti].resize(opposite_pairs(to, N, V) * cols);
            const std::size_t oi = to & 2 ? N[0] : 0, ok = to & 1 ? N[1] : 0, oj = ti & 2 ? N[0] : 0, ol = ti & 1 ? N[1] : 0;
            const std::size_t ni = to & 2 ? V[0] : N[0], nj = ti & 2 ? V[0] : N[0];
            double* x = I.opposite[to][ti].data();
            for (std::size_t i = 0; i < ni; ++i)
                for (std::size_t k = 0; k < nk; ++k)
                    for (std::size_t j = 0; j < nj; ++j)
                        for (std::size_t l = 0; l < nl; ++l) *x++ = g(0, 1, oi + i, oj + j, ok + k, ol + l);
        }
    return I;
}

double string_integral_bytes(const int nocc[2], const int nvir[2], bool symmetric) {
    double s = 0.0;
    for (int k = 0; k < (symmetric ? 1 : 2); ++k) {
        const double n = nocc[k] + nvir[k];
        s += 0.25 * n * n * (n - 1) * (n - 1);
    }
    const double a = nocc[0] + nvir[0], b = nocc[1] + nvir[1];
    return 8.0 * (s + a * a * b * b);
}

// ---- H x ------------------------------------------------------------------------------------------------------------

Part transposed(Part p) { return p == Part::Lowering ? Part::Raising : (p == Part::Raising ? Part::Lowering : p); }

namespace {

// Blocks with the strings of one spin as rows; absent blocks are null.
struct Blocks {
    const SpinStrings *rows = nullptr, *cols = nullptr;
    std::vector<double*> p;
    double* at(int a, int b) const {
        if (a < 0 || b < 0 || a > rows->levels() || b > cols->levels()) return nullptr;
        return p[static_cast<std::size_t>(a * (cols->levels() + 1) + b)];
    }
};

Blocks alpha_rows(StringVector& x) {
    const StringSpaces& sp = x.spaces();
    Blocks B;
    B.rows = &sp.a;
    B.cols = &sp.b;
    for (int a = 0; a <= sp.a.levels(); ++a)
        for (int b = 0; b <= sp.b.levels(); ++b) B.p.push_back(x.has(a, b) ? x.block(a, b) : nullptr);
    return B;
}

// The transposed blocks (beta strings as rows) in `store`.
Blocks beta_rows(const StringVector& x, std::vector<double>& store, bool copy) {
    const StringSpaces& sp = x.spaces();
    Blocks B;
    B.rows = &sp.b;
    B.cols = &sp.a;
    store.assign(x.size(), 0.0);
    std::size_t pos = 0;
    for (int b = 0; b <= sp.b.levels(); ++b)
        for (int a = 0; a <= sp.a.levels(); ++a) {
            if (!x.has(a, b)) {
                B.p.push_back(nullptr);
                continue;
            }
            double* t = store.data() + pos;
            B.p.push_back(t);
            const std::size_t m = sp.a.size(a), n = sp.b.size(b);
            pos += m * n;
            if (!copy) continue;
            const double* s = x.block(a, b);
            constexpr std::size_t K = 32;
            for (std::size_t i0 = 0; i0 < m; i0 += K)
                for (std::size_t j0 = 0; j0 < n; j0 += K)
                    for (std::size_t i = i0; i < std::min(m, i0 + K); ++i)
                        for (std::size_t j = j0; j < std::min(n, j0 + K); ++j) t[j * m + i] = s[i * n + j];
        }
    return B;
}

void add_transposed(StringVector& y, const Blocks& t) {
    const StringSpaces& sp = y.spaces();
    for (int a = 0; a <= sp.a.levels(); ++a)
        for (int b = 0; b <= sp.b.levels(); ++b) {
            if (!y.has(a, b)) continue;
            const std::size_t m = sp.a.size(a), n = sp.b.size(b);
            double* s = y.block(a, b);
            const double* p = t.at(b, a);
            constexpr std::size_t K = 32;
            for (std::size_t i0 = 0; i0 < m; i0 += K)
                for (std::size_t j0 = 0; j0 < n; j0 += K)
                    for (std::size_t i = i0; i < std::min(m, i0 + K); ++i)
                        for (std::size_t j = j0; j < std::min(n, j0 + K); ++j) s[i * n + j] += p[j * m + i];
        }
}

// The strings of the states with one electron less: f(virtual?, orbital, level, string, sign)
template <class F>
void annihilated1(const SpinStrings& S, int c, std::size_t K, F f) {
    const std::size_t np = S.parts.count(c - 1), H = K / np, P = K % np;
    const std::uint16_t* h = S.holes.elements(c, H);
    for (int x = 0; x < c; ++x) {
        const std::size_t Hj = S.holes.without(c, H, x);
        f(false, static_cast<std::size_t>(h[x]), c - 1, Hj * np + P, S.eta(c - 1, Hj) * parity(h[x] - x));
    }
    if (c > S.levels()) return;
    const double s = S.eta(c, H) * parity(S.occupied() - c);
    const SetFamily::Added* w = S.parts.with(c - 1, P);
    for (int x = 0; x < S.virtuals() - c + 1; ++x)
        f(true, static_cast<std::size_t>(w[x].e), c, H * S.parts.count(c) + w[x].set, s * parity(w[x].pos));
}

// ... with two electrons less, a_l a_j with j < l: f(type of the pair, row of the pair, level, string, sign)
template <class F>
void annihilated2(const SpinStrings& S, int e, std::size_t K, F f) {
    const std::size_t np = S.parts.count(e - 2), H = K / np, P = K % np;
    const int N = S.occupied(), V = S.virtuals(), A = S.levels();
    const std::uint16_t* h = S.holes.elements(e, H);
    if (e - 2 <= A)
        for (int y = 1; y < e; ++y) {
            const std::size_t Hy = S.holes.without(e, H, y);
            for (int x = 0; x < y; ++x) {
                const std::size_t Hxy = S.holes.without(e - 1, Hy, x);
                f(0, pair_index(h[x], h[y]), e - 2, Hxy * np + P, S.eta(e - 2, Hxy) * parity(h[x] + h[y] - x - y));
            }
        }
    if (e - 1 > A) return;
    const SetFamily::Added* w = S.parts.with(e - 2, P);
    const int nw = V - e + 2;
    const std::size_t np1 = S.parts.count(e - 1);
    for (int x = 0; x < e; ++x) {
        const std::size_t Hx = S.holes.without(e, H, x);
        const double s = S.eta(e - 1, Hx) * parity(h[x] - x + N - e);
        for (int y = 0; y < nw; ++y)
            f(1, static_cast<std::size_t>(h[x]) * static_cast<std::size_t>(V) + w[y].e, e - 1, Hx * np1 + w[y].set, s * parity(w[y].pos));
    }
    if (e > A) return;
    const std::size_t np2 = S.parts.count(e);
    const double s = S.eta(e, H);
    for (int x = 0; x < nw; ++x) {
        const SetFamily::Added* u = S.parts.with(e - 1, w[x].set);
        for (int y = x + 1; y < nw; ++y)
            f(2, pair_index(w[x].e, w[y].e), e, H * np2 + u[y - 1].set, s * parity(w[x].pos + w[y].pos));
    }
}

bool allowed(Part part, int change) {
    if (part == Part::Lowering) return change == -2;
    if (part == Part::Raising) return change == 2;
    return true;
}

// The one-electron operator and the constant of a part.
void one_electron(Part part, const StringIntegrals& H, const StringSpaces& sp, Matrix h[2], double& constant) {
    constant = part == Part::Fock ? 0.0 : -H.reference;
    for (int s = 0; s < 2; ++s) {
        const std::size_t N = static_cast<std::size_t>(s ? sp.b.occupied() : sp.a.occupied()), n = H.h[s].rows();
        h[s] = part == Part::Fock ? Matrix(n, n) : H.h[s];
        if (part == Part::Full) continue;
        const double f = part == Part::Fock ? 1.0 : -1.0;
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q)
                if ((p < N) == (q < N)) h[s](p, q) += f * H.f[s](p, q);
        for (std::size_t i = 0; i < N; ++i) constant -= f * H.f[s](i, i);
    }
}

// y += (h + 1/4 <ik||jl> a+_i a+_k a_l a_j) x on the strings of the rows
void same_spin(const Blocks& y, const Blocks& x, const Matrix* h, const std::vector<double> (*g)[3], Part part, int threads) {
    const SpinStrings &S = *x.rows, &C = *x.cols;
    const std::size_t N = static_cast<std::size_t>(S.occupied()), V = static_cast<std::size_t>(S.virtuals());
    struct Task {
        int b;
        std::size_t c0, c1;
    };
    std::vector<Task> tasks;
    for (int b = 0; b <= C.levels(); ++b) {
        bool in = false, out = false;
        for (int a = 0; a <= S.levels(); ++a) {
            in = in || x.at(a, b);
            out = out || y.at(a, b);
        }
        if (!in || !out) continue;
        const std::size_t n = C.size(b), w = 64;
        for (std::size_t c = 0; c < n; c += w) tasks.push_back({b, c, std::min(n, c + w)});
    }
    std::size_t pairs[3];
    for (int t = 0; t < 3; ++t) pairs[t] = same_pairs(t, S.occupied(), S.virtuals());
    parallel_tasks(threads, tasks.size(), [&](std::size_t it) {
        static thread_local std::vector<double> D, E;
        const Task& T = tasks[it];
        const std::size_t w = T.c1 - T.c0, nc = C.size(T.b);
        if (h) {
            struct In {
                std::size_t orbital;
                const double* p;
                double s;
            };
            std::vector<In> in;
            for (int c = 1; c <= S.classes1(); ++c) {
                // the states of a class connect the levels c - 1 and c only
                if (!(x.at(c - 1, T.b) || x.at(c, T.b)) || !(y.at(c - 1, T.b) || y.at(c, T.b))) continue;
                for (std::size_t K = 0; K < S.states1(c); ++K) {
                    in.clear();
                    annihilated1(S, c, K, [&](bool v, std::size_t o, int a, std::size_t I, double s) {
                        if (const double* p = x.at(a, T.b)) in.push_back({v ? N + o : o, p + I * nc + T.c0, s});
                    });
                    if (in.empty()) continue;
                    annihilated1(S, c, K, [&](bool v, std::size_t o, int a, std::size_t I, double s) {
                        double* q = y.at(a, T.b);
                        if (!q) return;
                        q += I * nc + T.c0;
                        const std::size_t i = v ? N + o : o;
                        for (const In& j : in) {
                            const double f = (*h)(i, j.orbital) * s * j.s;
                            if (f == 0.0) continue;
                            for (std::size_t k = 0; k < w; ++k) q[k] += f * j.p[k];
                        }
                    });
                }
            }
        }
        if (!g) return;
        for (int e = 2; e <= S.classes2(); ++e) {
            const std::size_t ns = S.states2(e), group = std::max<std::size_t>(1, 512 / w);
            for (int ti = 0; ti < 3; ++ti) {
                const double* xb = x.at(e - 2 + ti, T.b);
                if (!xb || !pairs[ti]) continue;
                bool any = false;
                for (int to = 0; to < 3; ++to) any = any || (allowed(part, to - ti) && y.at(e - 2 + to, T.b) && pairs[to]);
                if (!any) continue;
                for (std::size_t K0 = 0; K0 < ns; K0 += group) {
                    const std::size_t K1 = std::min(ns, K0 + group), cols = (K1 - K0) * w;
                    D.assign(pairs[ti] * cols, 0.0);
                    for (std::size_t K = K0; K < K1; ++K)
                        annihilated2(S, e, K, [&](int t, std::size_t row, int, std::size_t I, double s) {
                            if (t != ti) return;
                            const double* p = xb + I * nc + T.c0;
                            double* d = D.data() + row * cols + (K - K0) * w;
                            for (std::size_t k = 0; k < w; ++k) d[k] = s * p[k];
                        });
                    for (int to = 0; to < 3; ++to) {
                        double* yb = y.at(e - 2 + to, T.b);
                        if (!yb || !pairs[to] || !allowed(part, to - ti)) continue;
                        E.resize(pairs[to] * cols);
                        gemm(false, false, pairs[to], cols, pairs[ti], 1.0, g[to][ti].data(), pairs[ti], D.data(), cols, 0.0, E.data(), cols, 1);
                        for (std::size_t K = K0; K < K1; ++K)
                            annihilated2(S, e, K, [&](int t, std::size_t row, int, std::size_t I, double s) {
                                if (t != to) return;
                                double* q = yb + I * nc + T.c0;
                                const double* d = E.data() + row * cols + (K - K0) * w;
                                for (std::size_t k = 0; k < w; ++k) q[k] += s * d[k];
                            });
                    }
                }
            }
        }
        (void)V;
    });
}

// The pair types (alpha, beta) of a class (c, d) that a vector has: type 2 (alpha virtual) + (beta virtual), blocks
// [c - 1 + alpha virtual][d - 1 + beta virtual].
struct PairRows {
    bool has[4];
    std::size_t offset[4], rows = 0;
    PairRows(const StringVector& v, int c, int d, const std::size_t n[4], int lowest, int highest) {
        for (int t = 0; t < 4; ++t) {
            has[t] = n[t] && v.has(c - 1 + (t >> 1), d - 1 + (t & 1)) && c - 1 + (t >> 1) <= v.spaces().a.levels() &&
                     d - 1 + (t & 1) <= v.spaces().b.levels() && (t >> 1) + (t & 1) >= lowest && (t >> 1) + (t & 1) <= highest;
            offset[t] = rows;
            if (has[t]) rows += n[t];
        }
    }
};

// D(j l, K_a K_b) = <K_a K_b| a_(l beta) a_(j alpha) |x>, for K_a in [K0, K1) and K_b in [B0, states)
void opposite_intermediate(const StringVector& x, int c, int d, const PairRows& R, std::size_t K0, std::size_t K1, std::size_t B0,
                           bool triangular, double* D, std::size_t cols) {
    const SpinStrings &A = x.spaces().a, &B = x.spaces().b;
    const std::size_t nb = B.states1(d) - B0;
    for (std::size_t K = K0; K < K1; ++K)
        annihilated1(A, c, K, [&](bool av, std::size_t j, int a, std::size_t I, double sa) {
            for (int bv = 0; bv < 2; ++bv) {
                const int t = 2 * (av ? 1 : 0) + bv;
                if (!R.has[t]) continue;
                const int b = d - 1 + bv;
                const double* row = x.block(a, b) + I * B.size(b);
                const std::size_t nl = static_cast<std::size_t>(bv ? B.virtuals() : B.occupied());
                for (std::size_t l = 0; l < nl; ++l) {
                    double* to = D + (R.offset[t] + j * nl + l) * cols + (K - K0) * nb;
                    const auto& links = B.links(bv != 0, d, static_cast<int>(l));
                    auto it = links.begin();
                    if (triangular)
                        it = std::lower_bound(links.begin(), links.end(), K, [](const SpinStrings::Link& u, std::size_t v) { return u.state < v; });
                    for (; it != links.end(); ++it) {
                        // closed shell, c = d: half of K_a = K_b and all of K_a < K_b
                        const double f = triangular && it->state == K ? 0.5 * sa : sa;
                        to[it->state - B0] = f * it->sign * row[it->string];
                    }
                }
            }
        });
}

struct OppositeSizes {
    std::size_t n[4];
    explicit OppositeSizes(const StringSpaces& sp) {
        const std::size_t N[2] = {static_cast<std::size_t>(sp.a.occupied()), static_cast<std::size_t>(sp.b.occupied())};
        const std::size_t V[2] = {static_cast<std::size_t>(sp.a.virtuals()), static_cast<std::size_t>(sp.b.virtuals())};
        for (int t = 0; t < 4; ++t) n[t] = opposite_pairs(t, N, V);
    }
};

// y += sum (ij|kl) a+_i a_j (alpha) a+_k a_l (beta) x. Closed shells: only half of the states; the other half is the
// transpose, which the caller adds.
void opposite_spin(StringVector& y, const StringIntegrals& H, const StringVector& x, Part part) {
    const StringSpaces& sp = x.spaces();
    const SpinStrings &A = sp.a, &B = sp.b;
    const OppositeSizes Z(sp);
    const int in_lo = part == Part::Lowering ? 2 : 0, in_hi = part == Part::Raising ? 0 : 2;
    const int out_lo = part == Part::Raising ? 2 : 0, out_hi = part == Part::Lowering ? 0 : 2;
    std::vector<double> E;
    for (int c = 1; c <= A.classes1(); ++c)
        for (int d = 1; d <= (sp.symmetric ? c : B.classes1()); ++d) {
            const PairRows in(x, c, d, Z.n, in_lo, in_hi), out(y, c, d, Z.n, out_lo, out_hi);
            const std::size_t na = A.states1(c), nb = B.states1(d);
            if (!in.rows || !out.rows || !na || !nb) continue;
            check_cancelled();
            const bool tri = sp.symmetric && c == d;
            const std::size_t group = std::max<std::size_t>(1, 1024 / nb);
            const std::size_t groups = std::max<std::size_t>(1, (std::size_t{6} << 20) / (out.rows * group * nb));
            for (std::size_t A0 = 0; A0 < na; A0 += group * groups) {
                const std::size_t A1 = std::min(na, A0 + group * groups), ng = (A1 - A0 + group - 1) / group;
                E.resize(out.rows * (A1 - A0) * nb);
                auto region = [&](std::size_t g) { return E.data() + g * group * out.rows * nb; };
                parallel_tasks(sp.threads, ng, [&](std::size_t g) {
                    static thread_local std::vector<double> D;
                    const std::size_t K0 = A0 + g * group, K1 = std::min(A1, K0 + group), B0 = tri ? K0 : 0;
                    const std::size_t cols = (K1 - K0) * (nb - B0);
                    D.assign(in.rows * cols, 0.0);
                    opposite_intermediate(x, c, d, in, K0, K1, B0, tri, D.data(), cols);
                    for (int to = 0; to < 4; ++to) {
                        if (!out.has[to]) continue;
                        double beta = 0.0;
                        for (int ti = 0; ti < 4; ++ti) {
                            if (!in.has[ti]) continue;
                            gemm(false, false, Z.n[to], cols, Z.n[ti], 1.0, H.opposite[to][ti].data(), Z.n[ti],
                                 D.data() + in.offset[ti] * cols, cols, beta, region(g) + out.offset[to] * cols, cols, 1);
                            beta = 1.0;
                        }
                    }
                });
                // into the rows of y
                struct Rows {
                    int type;
                    std::size_t r0, r1;
                };
                std::vector<Rows> rows;
                for (int to = 0; to < 4; ++to) {
                    if (!out.has[to]) continue;
                    const std::size_t n = A.size(c - 1 + (to >> 1)), w = std::max<std::size_t>(8, n / 64 + 1);
                    for (std::size_t r = 0; r < n; r += w) rows.push_back({to, r, std::min(n, r + w)});
                }
                parallel_tasks(sp.threads, rows.size(), [&](std::size_t k) {
                    const Rows& R = rows[k];
                    const bool av = R.type >> 1, bv = R.type & 1;
                    const int a = c - 1 + (av ? 1 : 0), b = d - 1 + (bv ? 1 : 0);
                    const std::size_t npa = A.parts.count(a), npk = A.parts.count(c - 1), width = B.size(b);
                    const std::size_t nk = static_cast<std::size_t>(bv ? B.virtuals() : B.occupied());
                    double* yb = y.block(a, b);
                    for (std::size_t I = R.r0; I < R.r1; ++I) {
                        const std::size_t Hs = I / npa, Ps = I % npa;
                        double* to = yb + I * width;
                        auto one = [&](std::size_t i, std::size_t K, double s) {
                            if (K < A0 || K >= A1) return;
                            const std::size_t g = (K - A0) / group, K0 = A0 + g * group, K1 = std::min(A1, K0 + group), B0 = tri ? K0 : 0;
                            const std::size_t cols = (K1 - K0) * (nb - B0);
                            for (std::size_t l = 0; l < nk; ++l) {
                                const double* e = region(g) + (out.offset[R.type] + i * nk + l) * cols + (K - K0) * (nb - B0);
                                const auto& links = B.links(bv, d, static_cast<int>(l));
                                auto it = links.begin();
                                if (tri)
                                    it = std::lower_bound(links.begin(), links.end(), K,
                                                          [](const SpinStrings::Link& u, std::size_t v) { return u.state < v; });
                                for (; it != links.end(); ++it) to[it->string] += s * it->sign * e[it->state - B0];
                            }
                        };
                        if (av) {
                            const std::uint16_t* p = A.parts.elements(a, Ps);
                            const double s = A.eta(a, Hs) * parity(A.occupied() - a);
                            for (int q = 0; q < a; ++q) one(p[q], Hs * npk + A.parts.without(a, Ps, q), s * parity(q));
                        } else {
                            const SetFamily::Added* w = A.holes.with(a, Hs);
                            const double s = A.eta(a, Hs);
                            for (int q = 0; q < A.occupied() - a; ++q) one(w[q].e, w[q].set * npk + Ps, s * parity(w[q].e - w[q].pos));
                        }
                    }
                });
            }
        }
}

}  // namespace

void add_apply(StringVector& y, Part part, const StringIntegrals& H, const StringVector& x) {
    const StringSpaces& sp = x.spaces();
    const bool one = part != Part::Lowering && part != Part::Raising;
    const bool two = part != Part::Fock && H.two_electron;
    Matrix h[2];
    double constant = 0.0;
    if (one) one_electron(part, H, sp, h, constant);
    StringVector& xv = const_cast<StringVector&>(x);  // read only
    if (sp.symmetric) {
        StringVector half(sp, y.lo(), y.hi());
        same_spin(alpha_rows(half), alpha_rows(xv), one ? &h[0] : nullptr, two ? H.same[0] : nullptr, part, sp.threads);
        if (two) opposite_spin(half, H, x, part);
        // The beta part and the other half of the opposite-spin part are the transpose. The constant is added before, so
        // that the result is symmetric to the last bit: a rounding error of x without this symmetry would grow with
        // <0|H|0> in every iteration.
        if (one) half.add(0.5 * constant, x);
        for (int a = 0; a <= sp.a.levels(); ++a)
            for (int b = 0; b <= a; ++b) {
                if (!half.has(a, b)) continue;
                const std::size_t m = sp.a.size(a), n = sp.b.size(b);
                double *u = half.block(a, b), *v = half.block(b, a);
                constexpr std::size_t K = 32;
                for (std::size_t i0 = 0; i0 < m; i0 += K)
                    for (std::size_t j0 = 0; j0 < n; j0 += K)
                        for (std::size_t i = i0; i < std::min(m, i0 + K); ++i)
                            for (std::size_t j = j0; j < std::min(n, j0 + K); ++j) {
                                if (a == b && j > i) continue;
                                const double s = u[i * n + j] + v[j * m + i];
                                u[i * n + j] = v[j * m + i] = s;
                            }
            }
        y.add(1.0, half);
    } else {
        same_spin(alpha_rows(y), alpha_rows(xv), one ? &h[0] : nullptr, two ? H.same[0] : nullptr, part, sp.threads);
        std::vector<double> xs, ys;
        const Blocks xt = beta_rows(x, xs, true), yt = beta_rows(y, ys, false);
        same_spin(yt, xt, one ? &h[1] : nullptr, two ? H.same[1] : nullptr, part, sp.threads);
        add_transposed(y, yt);
        if (two) opposite_spin(y, H, x, part);
        if (one) y.add(constant, x);
    }
}

// ---- densities --------------------------------------------------------------------------------------------------------

StringDensity::StringDensity(const StringSpaces& sp) : sp_(&sp) {
    const std::size_t N[2] = {static_cast<std::size_t>(sp.a.occupied()), static_cast<std::size_t>(sp.b.occupied())};
    const std::size_t V[2] = {static_cast<std::size_t>(sp.a.virtuals()), static_cast<std::size_t>(sp.b.virtuals())};
    for (int s = 0; s < 2; ++s) {
        d1_[s] = Matrix(N[s] + V[s], N[s] + V[s]);
        f1_[s] = Matrix(N[s] + V[s], N[s] + V[s]);
        if (s == 1 && sp.symmetric) continue;
        for (int to = 0; to < 3; ++to)
            for (int ti = 0; ti < 3; ++ti)
                same_[s][to][ti].assign(same_pairs(to, static_cast<int>(N[s]), static_cast<int>(V[s])) *
                                            same_pairs(ti, static_cast<int>(N[s]), static_cast<int>(V[s])), 0.0);
    }
    for (int to = 0; to < 4; ++to)
        for (int ti = 0; ti < 4; ++ti) opposite_[to][ti].assign(opposite_pairs(to, N, V) * opposite_pairs(ti, N, V), 0.0);
}

void StringDensity::add(Part part, const StringVector& x, const StringVector& y, double factor) {
    const StringSpaces& sp = *sp_;
    StringVector &xv = const_cast<StringVector&>(x), &yv = const_cast<StringVector&>(y);  // read only
    const bool one = part != Part::Lowering && part != Part::Raising;
    const bool two = part != Part::Fock;
    for (int spin = 0; spin < (sp.symmetric ? 1 : 2); ++spin) {
        std::vector<double> xs, ys;
        const Blocks X = spin ? beta_rows(x, xs, true) : alpha_rows(xv), Y = spin ? beta_rows(y, ys, true) : alpha_rows(yv);
        const SpinStrings &S = *X.rows, &C = *X.cols;
        const std::size_t N = static_cast<std::size_t>(S.occupied()), n = N + static_cast<std::size_t>(S.virtuals());
        Matrix gamma(n, n);
        std::vector<double> DX, DY;
        std::size_t pairs[3];
        for (int t = 0; t < 3; ++t) pairs[t] = same_pairs(t, S.occupied(), S.virtuals());
        for (int b = 0; b <= C.levels(); ++b) {
            const std::size_t nc = C.size(b);
            bool in = false, out = false;
            for (int a = 0; a <= S.levels(); ++a) {
                in = in || Y.at(a, b);
                out = out || X.at(a, b);
            }
            if (!in || !out) continue;
            check_cancelled();
            // states K with one or two electrons less; columns (K, string of the other spin), in batches
            if (one)
                for (int c = 1; c <= S.classes1(); ++c) {
                    const std::size_t ns = S.states1(c), step = std::max<std::size_t>(1, (std::size_t{1} << 20) / (n * nc));
                    for (std::size_t K0 = 0; K0 < ns; K0 += step) {
                        const std::size_t K1 = std::min(ns, K0 + step), cols = (K1 - K0) * nc;
                        auto fill = [&](const Blocks& Z, std::vector<double>& D) {
                            D.assign(n * cols, 0.0);
                            parallel_chunks(sp.threads, K1 - K0, [&](std::size_t k) {
                                annihilated1(S, c, K0 + k, [&](bool v, std::size_t o, int a, std::size_t I, double s) {
                                    const double* p = Z.at(a, b);
                                    if (!p) return;
                                    double* d = D.data() + (v ? N + o : o) * cols + k * nc;
                                    for (std::size_t j = 0; j < nc; ++j) d[j] = s * p[I * nc + j];
                                });
                            });
                        };
                        fill(X, DX);
                        fill(Y, DY);
                        gemm(false, true, n, n, cols, factor, DX.data(), cols, DY.data(), cols, 1.0, gamma.data(), n, sp.threads);
                    }
                }
            if (!two) continue;
            for (int e = 2; e <= S.classes2(); ++e)
                for (int to = 0; to < 3; ++to)
                    for (int ti = 0; ti < 3; ++ti) {
                        if (!allowed(part, to - ti) || !X.at(e - 2 + to, b) || !Y.at(e - 2 + ti, b) || !pairs[to] || !pairs[ti]) continue;
                        const std::size_t ns = S.states2(e);
                        const std::size_t step = std::max<std::size_t>(1, (std::size_t{2} << 20) / (std::max(pairs[to], pairs[ti]) * nc));
                        for (std::size_t K0 = 0; K0 < ns; K0 += step) {
                            const std::size_t K1 = std::min(ns, K0 + step), cols = (K1 - K0) * nc;
                            auto fill = [&](const Blocks& Z, int type, std::vector<double>& D) {
                                D.assign(pairs[type] * cols, 0.0);
                                const double* p = Z.at(e - 2 + type, b);
                                parallel_chunks(sp.threads, K1 - K0, [&](std::size_t k) {
                                    annihilated2(S, e, K0 + k, [&](int t, std::size_t row, int, std::size_t I, double s) {
                                        if (t != type) return;
                                        double* d = D.data() + row * cols + k * nc;
                                        for (std::size_t j = 0; j < nc; ++j) d[j] = s * p[I * nc + j];
                                    });
                                });
                            };
                            fill(X, to, DX);
                            fill(Y, ti, DY);
                            gemm(false, true, pairs[to], pairs[ti], cols, factor, DX.data(), cols, DY.data(), cols, 1.0,
                                 same_[spin][to][ti].data(), pairs[ti], sp.threads);
                        }
                    }
        }
        if (one)
            for (int s = spin; s < (sp.symmetric ? 2 : spin + 1); ++s)
                for (std::size_t p = 0; p < n; ++p)
                    for (std::size_t q = 0; q < n; ++q) {
                        if (part != Part::Fock) d1_[s](p, q) += gamma(p, q);
                        if (part != Part::Full && (p < N) == (q < N)) f1_[s](p, q) += (part == Part::Fock ? 1.0 : -1.0) * gamma(p, q);
                    }
    }
    if (one) {
        const double o = factor * x.dot(y);
        if (part != Part::Fock) reference_ -= o;
        if (part != Part::Full)
            for (int s = 0; s < 2; ++s)
                for (std::size_t i = 0; i < static_cast<std::size_t>(s ? sp.b.occupied() : sp.a.occupied()); ++i)
                    f1_[s](i, i) -= (part == Part::Fock ? 1.0 : -1.0) * o;
    }
    if (!two) return;
    const SpinStrings &A = sp.a, &B = sp.b;
    const OppositeSizes Z(sp);
    const int in_lo = part == Part::Lowering ? 2 : 0, in_hi = part == Part::Raising ? 0 : 2;
    const int out_lo = part == Part::Raising ? 2 : 0, out_hi = part == Part::Lowering ? 0 : 2;
    std::vector<double> DX, DY;
    for (int c = 1; c <= A.classes1(); ++c)
        for (int d = 1; d <= (sp.symmetric ? c : B.classes1()); ++d) {
            const PairRows in(y, c, d, Z.n, in_lo, in_hi), out(x, c, d, Z.n, out_lo, out_hi);
            const std::size_t na = A.states1(c), nb = B.states1(d);
            if (!in.rows || !out.rows || !na || !nb) continue;
            check_cancelled();
            const bool tri = sp.symmetric && c == d;
            const std::size_t step = std::max<std::size_t>(1, (std::size_t{4} << 20) / (std::max(in.rows, out.rows) * nb));
            for (std::size_t A0 = 0; A0 < na; A0 += step) {
                const std::size_t A1 = std::min(na, A0 + step), cols = (A1 - A0) * nb;
                auto fill = [&](const StringVector& v, const PairRows& R, bool half, std::vector<double>& D) {
                    D.assign(R.rows * cols, 0.0);
                    parallel_chunks(sp.threads, A1 - A0, [&](std::size_t k) {
                        opposite_intermediate(v, c, d, R, A0 + k, A0 + k + 1, 0, half, D.data() + k * nb, cols);
                    });
                };
                fill(x, out, tri, DX);
                fill(y, in, false, DY);
                for (int to = 0; to < 4; ++to)
                    for (int ti = 0; ti < 4; ++ti)
                        if (out.has[to] && in.has[ti])
                            gemm(false, true, Z.n[to], Z.n[ti], cols, factor, DX.data() + out.offset[to] * cols, cols,
                                 DY.data() + in.offset[ti] * cols, cols, 1.0, opposite_[to][ti].data(), Z.n[ti], sp.threads);
            }
        }
}

void StringDensity::collect(SODensities& d) const {
    const StringSpaces& sp = *sp_;
    const std::size_t N[2] = {static_cast<std::size_t>(sp.a.occupied()), static_cast<std::size_t>(sp.b.occupied())};
    const std::size_t V[2] = {static_cast<std::size_t>(sp.a.virtuals()), static_cast<std::size_t>(sp.b.virtuals())};
    const std::size_t n[2] = {N[0] + V[0], N[1] + V[1]};
    std::vector<double>* G[2] = {&d.Gaa, &d.Gbb};
    for (int s = 0; s < 2; ++s) {
        d.n[s] = static_cast<int>(n[s]);
        d.D[s] = Matrix(n[s], n[s]);
        G[s]->assign(n[s] * n[s] * n[s] * n[s], 0.0);
    }
    d.Gab.assign(n[0] * n[0] * n[1] * n[1], 0.0);
    auto same = [&](int s, std::size_t p, std::size_t q, std::size_t r, std::size_t t) -> double& {
        return (*G[s])[((p * n[s] + q) * n[s] + r) * n[s] + t];
    };
    auto opposite = [&](std::size_t p, std::size_t q, std::size_t r, std::size_t t) -> double& {
        return d.Gab[((p * n[0] + q) * n[1] + r) * n[1] + t];
    };
    for (int s = 0; s < 2; ++s) {
        const int from = sp.symmetric ? 0 : s;
        for (int to = 0; to < 3; ++to)
            for (int ti = 0; ti < 3; ++ti) {
                const std::size_t cols = same_pairs(ti, static_cast<int>(N[s]), static_cast<int>(V[s]));
                for_same_pairs(to, N[s], V[s], [&](std::size_t r, std::size_t i, std::size_t k) {
                    const double* row = same_[from][to][ti].data() + r * cols;
                    for_same_pairs(ti, N[s], V[s], [&](std::size_t c, std::size_t j, std::size_t l) {
                        same(s, i, j, k, l) += row[c];
                        same(s, i, l, k, j) -= row[c];
                    });
                });
            }
        for (std::size_t p = 0; p < n[s]; ++p)
            for (std::size_t q = 0; q < n[s]; ++q) {
                d.D[s](p, q) += d1_[s](p, q) + f1_[s](p, q);
                const double f = f1_[s](p, q);
                if (f == 0.0) continue;
                for (std::size_t j = 0; j < N[s]; ++j) {
                    same(s, p, q, j, j) += f;
                    same(s, p, j, j, q) -= f;
                }
                for (std::size_t j = 0; j < N[1 - s]; ++j) (s == 0 ? opposite(p, q, j, j) : opposite(j, j, p, q)) += f;
            }
        for (std::size_t i = 0; i < N[s]; ++i) {
            d.D[s](i, i) += reference_;
            for (std::size_t j = 0; j < N[s]; ++j) {
                same(s, i, i, j, j) += 0.5 * reference_;
                same(s, i, j, j, i) -= 0.5 * reference_;
            }
        }
    }
    for (std::size_t i = 0; i < N[0]; ++i)
        for (std::size_t j = 0; j < N[1]; ++j) opposite(i, i, j, j) += reference_;
    for (int to = 0; to < 4; ++to)
        for (int ti = 0; ti < 4; ++ti) {
            const std::size_t nk = to & 1 ? V[1] : N[1], nl = ti & 1 ? V[1] : N[1];
            const std::size_t oi = to & 2 ? N[0] : 0, ok = to & 1 ? N[1] : 0, oj = ti & 2 ? N[0] : 0, ol = ti & 1 ? N[1] : 0;
            const std::size_t ni = to & 2 ? V[0] : N[0], nj = ti & 2 ? V[0] : N[0];
            const double* x = opposite_[to][ti].data();
            for (std::size_t i = 0; i < ni; ++i)
                for (std::size_t k = 0; k < nk; ++k)
                    for (std::size_t j = 0; j < nj; ++j)
                        for (std::size_t l = 0; l < nl; ++l, ++x) {
                            opposite(oi + i, oj + j, ok + k, ol + l) += *x;
                            if (sp.symmetric) opposite(ok + k, ol + l, oi + i, oj + j) += *x;
                        }
        }
}

// ---- work -----------------------------------------------------------------------------------------------------------------

namespace {
struct Counts {
    double N, V;
    int A;
    Counts(int n, int v, int highest) : N(n), V(v), A(std::min({n, v, highest})) {}
    double size(int a) const { return a < 0 || a > A ? 0.0 : choose(N, a) * choose(V, a); }
};
}  // namespace

double vector_length(const int nocc[2], const int nvir[2], int lo, int hi) {
    const Counts a(nocc[0], nvir[0], hi), b(nocc[1], nvir[1], hi);
    double s = 0.0;
    for (int i = 0; i <= a.A; ++i)
        for (int j = 0; j <= b.A; ++j)
            if (i + j >= lo && i + j <= hi) s += a.size(i) * b.size(j);
    return s;
}

double apply_flops(const int nocc[2], const int nvir[2], int xlo, int xhi, int ylo, int yhi, bool symmetric) {
    const int top = std::max(xhi, yhi);
    const Counts S[2] = {Counts(nocc[0], nvir[0], top), Counts(nocc[1], nvir[1], top)};
    double f = 0.0;
    for (int s = 0; s < (symmetric ? 1 : 2); ++s) {
        const Counts &R = S[s], &C = S[1 - s];
        const double pairs[3] = {R.N * (R.N - 1) / 2, R.N * R.V, R.V * (R.V - 1) / 2};
        for (int b = 0; b <= C.A; ++b)
            for (int e = 2; e <= R.A + 2; ++e)
                for (int to = 0; to < 3; ++to)
                    for (int ti = 0; ti < 3; ++ti) {
                        const int x = e - 2 + ti, y = e - 2 + to;
                        if (x > R.A || y > R.A || x + b < xlo || x + b > xhi || y + b < ylo || y + b > yhi) continue;
                        f += 2.0 * pairs[to] * pairs[ti] * choose(R.N, e) * choose(R.V, e - 2) * C.size(b);
                    }
    }
    const double n[2][2] = {{S[0].N, S[0].V}, {S[1].N, S[1].V}};
    double g = 0.0;
    for (int c = 1; c <= S[0].A + 1; ++c)
        for (int d = 1; d <= S[1].A + 1; ++d) {
            double in = 0.0, out = 0.0;
            for (int t = 0; t < 4; ++t) {
                const int a = c - 1 + (t >> 1), b = d - 1 + (t & 1);
                if (a > S[0].A || b > S[1].A) continue;
                const double r = n[0][t >> 1] * n[1][t & 1];
                if (a + b >= xlo && a + b <= xhi) in += r;
                if (a + b >= ylo && a + b <= yhi) out += r;
            }
            g += 2.0 * in * out * choose(S[0].N, c) * choose(S[0].V, c - 1) * choose(S[1].N, d) * choose(S[1].V, d - 1);
        }
    return f + (symmetric ? 0.5 : 1.0) * g;
}

double product_operations(const int nocc[2], const int nvir[2], int xlo, int xhi, int zlo, int zhi, bool symmetric) {
    const Counts A(nocc[0], nvir[0], zhi), B(nocc[1], nvir[1], zhi);
    double f = 0.0;
    for (int a = 0; a <= A.A; ++a)
        for (int b = 0; b <= B.A; ++b) {
            if (a + b < zlo || a + b > zhi) continue;
            double k = 0.0;
            for (int x = 0; x <= a; ++x)
                for (int y = 0; y <= b; ++y)
                    if (x + y >= xlo && x + y <= xhi) k += choose(a, x) * choose(a, x) * choose(b, y) * choose(b, y);
            f += k * A.size(a) * B.size(b);
        }
    return symmetric ? 0.5 * f : f;
}

}  // namespace strings
}  // namespace psilab
