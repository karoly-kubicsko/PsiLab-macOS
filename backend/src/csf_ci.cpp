// ΨLab 29.0: Full-CI in a basis of configuration state functions (see csf_ci.h).
#include "psilab/csf_ci.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <tuple>

#include "psilab/ci_davidson.h"
#include "psilab/csf_strings.h"
#include "psilab/gto_integrals.h"
#include "psilab/helpers.h"
#include "psilab/job.h"
#include "psilab/output.h"
#include "psilab/parallel.h"

namespace psilab {

using namespace ci;

namespace {

using Clock = std::chrono::steady_clock;

constexpr std::uint32_t kNegative = 0x80000000u;  // the sign of a determinant in the tables of CSFBasis

double seconds_from(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

// f(first, last) for ranges of 0 ... count - 1 on the threads; the ranges do not depend on the number of threads.
template <class F>
void for_ranges(int threads, std::size_t count, std::size_t work_per_item, F f) {
    const std::size_t chunks = std::min<std::size_t>(count, 256);
    if (chunks == 0) return;
    parallel_chunks(count * work_per_item < 20000 ? 1 : threads, chunks,
                    [&](std::size_t c) { f(c * count / chunks, (c + 1) * count / chunks); });
}

}  // namespace

// ------------------------------------------------------------------ counts

std::vector<double> strings_per_irrep(const std::vector<int>& orbitals, int electrons) {
    const std::size_t h = orbitals.size();
    if (electrons < 0) return std::vector<double>(h, 0.0);
    std::vector<std::vector<double>> count(static_cast<std::size_t>(electrons) + 1, std::vector<double>(h, 0.0));
    count[0][0] = 1.0;
    for (std::size_t g = 0; g < h; ++g)
        for (int k = 0; k < orbitals[g]; ++k)
            for (std::size_t N = static_cast<std::size_t>(electrons); N > 0; --N)
                for (std::size_t a = 0; a < h; ++a) count[N][a] += count[N - 1][a ^ g];
    return count.back();
}

namespace {

std::vector<double> determinants_per_irrep(const std::vector<int>& orbitals, int na, int nb) {
    const std::size_t h = orbitals.size();
    std::vector<double> d(h, 0.0);
    if (na < 0 || nb < 0) return d;
    const std::vector<double> A = strings_per_irrep(orbitals, na), B = strings_per_irrep(orbitals, nb);
    for (std::size_t g = 0; g < h; ++g)
        for (std::size_t a = 0; a < h; ++a) d[g] += A[a] * B[a ^ g];
    return d;
}

}  // namespace

CSFCounts csf_counts(const std::vector<int>& orbitals, int na, int nb) {
    CSFCounts c;
    c.determinants = determinants_per_irrep(orbitals, na, nb);
    // CSFs of S = M_S: the determinants of M_S less those of M_S + 1 (each multiplet of higher spin has one in both)
    const std::vector<double> higher = determinants_per_irrep(orbitals, na + 1, nb - 1);
    c.all_determinants = std::accumulate(c.determinants.begin(), c.determinants.end(), 0.0);
    for (std::size_t g = 0; g < orbitals.size(); ++g) {
        // above 2^53 the difference would only be approximate; such spaces are far beyond every limit
        c.csfs.push_back(c.all_determinants < 9.0e15 ? c.determinants[g] - higher[g] : c.determinants[g]);
        c.all_csfs += c.csfs.back();
    }
    if (!(c.all_determinants < 9.0e15)) {
        const int n = std::accumulate(orbitals.begin(), orbitals.end(), 0);
        c.all_csfs = csf_count(n, na + nb, 0.5 * (na - nb));
    }
    return c;
}

// ------------------------------------------------------------------ spin functions

SpinFunctions spin_functions(int open, int twice_s) {
    if (open < 0 || open > 30 || twice_s < 0 || twice_s > open || (open - twice_s) % 2)
        throw std::invalid_argument("spin_functions: impossible spin");
    SpinFunctions f;
    f.open = open;
    f.twice_s = twice_s;
    const int alpha = (open + twice_s) / 2;
    for (std::uint32_t p = 0; p < (1u << open); ++p) {
        int k = 0;
        for (int i = 0; i < open; ++i) k += static_cast<int>((p >> i) & 1u);
        if (k == alpha) f.patterns.push_back(p);
    }
    // The paths of the coupling: bit k of a path is 1 if electron k raises the spin by 1/2 (S >= 0 after every electron).
    std::vector<std::uint32_t> paths;
    for (std::uint32_t p = 0; p < (1u << open); ++p) {
        int s = 0;
        bool possible = true;
        for (int i = 0; i < open && possible; ++i) {
            s += (p >> i) & 1u ? 1 : -1;
            possible = s >= 0;
        }
        if (possible && s == twice_s) paths.push_back(p);
    }
    f.functions = paths.size();
    f.T.assign(f.patterns.size() * f.functions, 0.0);
    for (std::size_t d = 0; d < f.patterns.size(); ++d)
        for (std::size_t t = 0; t < f.functions; ++t) {
            double c = 1.0;
            int s2 = 0, m2 = 0;
            for (int k = 0; k < open && c != 0.0; ++k) {
                const int sigma = (f.patterns[d] >> k) & 1u ? 1 : -1, step = (paths[t] >> k) & 1u ? 1 : -1;
                s2 += step;
                m2 += sigma;
                if (std::abs(m2) > s2) c = 0.0;
                else if (step == 1) c *= std::sqrt(0.5 * (s2 + sigma * m2) / s2);                // S = s2 / 2, M = m2 / 2
                else c *= -sigma * std::sqrt(0.5 * (s2 + 2 - sigma * m2) / (s2 + 2));
            }
            f.T[d * f.functions + t] = c;
        }
    // <t| P_kl |t>
    std::map<std::uint32_t, std::size_t> row;
    for (std::size_t d = 0; d < f.patterns.size(); ++d) row[f.patterns[d]] = d;
    const std::size_t pairs = static_cast<std::size_t>(open * (open - 1) / 2);
    f.exchange.assign(f.functions * pairs, 0.0);
    for (int k = 1, kl = 0; k < open; ++k)
        for (int l = 0; l < k; ++l, ++kl)
            for (std::size_t d = 0; d < f.patterns.size(); ++d) {
                const std::uint32_t p = f.patterns[d], a = (p >> k) & 1u, b = (p >> l) & 1u;
                const std::size_t e = a == b ? d : row.at(p ^ (1u << k) ^ (1u << l));
                for (std::size_t t = 0; t < f.functions; ++t)
                    f.exchange[t * pairs + static_cast<std::size_t>(kl)] += f.T[d * f.functions + t] * f.T[e * f.functions + t];
            }
    return f;
}

// ------------------------------------------------------------------ strings

StringBlocks::StringBlocks(const std::vector<int>& g, int order, int electrons)
    : space(static_cast<int>(g.size()), electrons), irrep(space.size()), position(space.size()), strings(static_cast<std::size_t>(order)) {
    for (std::size_t I = 0; I < space.size(); ++I) {
        int x = 0;
        for (int k = 0; k < electrons; ++k) x ^= g[space.occupation(I)[k]];
        irrep[I] = static_cast<std::uint8_t>(x);
        auto& s = strings[static_cast<std::size_t>(x)];
        position[I] = static_cast<std::uint32_t>(s.size());
        s.push_back(static_cast<std::uint32_t>(I));
    }
}

Creations string_creations(const StringBlocks& minus, const StringBlocks& full, const std::vector<int>& g, int order) {
    const int n = minus.space.orbitals(), m = minus.space.electrons();
    Creations c;
    c.offset.reserve(minus.space.size() * static_cast<std::size_t>(order) + 1);
    c.offset.push_back(0);
    std::vector<std::uint16_t> J(static_cast<std::size_t>(m) + 1);
    for (std::size_t K = 0; K < minus.space.size(); ++K) {
        const std::uint16_t* o = minus.space.occupation(K);
        for (int x = 0; x < order; ++x) {
            for (int p = 0; p < n; ++p) {
                if (g[static_cast<std::size_t>(p)] != x || std::binary_search(o, o + m, static_cast<std::uint16_t>(p))) continue;
                int pos = 0;
                while (pos < m && o[pos] < p) ++pos;
                std::copy(o, o + pos, J.begin());
                J[static_cast<std::size_t>(pos)] = static_cast<std::uint16_t>(p);
                std::copy(o + pos, o + m, J.begin() + pos + 1);
                c.items.push_back({full.position[full.space.index(J.data())], static_cast<std::uint16_t>(p),
                                   static_cast<std::int16_t>(pos % 2 ? -1 : 1)});
            }
            c.offset.push_back(static_cast<std::uint32_t>(c.items.size()));
        }
    }
    return c;
}

std::vector<StringStep> reverse_steps(const Creations& steps, const StringBlocks& from, const StringBlocks& to) {
    const std::size_t h = (steps.offset.size() - 1) / std::max<std::size_t>(1, from.space.size()), per = steps.items.size() / std::max<std::size_t>(1, to.space.size());
    std::vector<StringStep> back(steps.items.size());
    std::vector<std::uint32_t> filled(to.space.size(), 0);
    // the target of a step is a position in its representation: that of K times that of the orbital
    for (std::size_t K = 0; K < from.space.size(); ++K)
        for (std::size_t x = 0; x < h; ++x)
            for (std::uint32_t t = steps.offset[K * h + x]; t < steps.offset[K * h + x + 1]; ++t) {
                const StringStep& p = steps.items[t];
                const std::size_t J = to.strings[from.irrep[K] ^ x][p.target];
                back[J * per + filled[J]++] = {from.position[K], p.orbital, p.sign};
            }
    return back;
}

Creations string_annihilations(const StringBlocks& plus, const StringBlocks& full, const std::vector<int>& g, int order) {
    const int m = plus.space.electrons();
    Creations c;
    c.offset.reserve(plus.space.size() * static_cast<std::size_t>(order) + 1);
    c.offset.push_back(0);
    std::vector<std::uint16_t> J(static_cast<std::size_t>(m));
    for (std::size_t K = 0; K < plus.space.size(); ++K) {
        const std::uint16_t* o = plus.space.occupation(K);
        for (int x = 0; x < order; ++x) {
            for (int t = 0; t < m; ++t) {
                if (g[o[t]] != x) continue;
                std::copy(o, o + t, J.begin());
                std::copy(o + t + 1, o + m, J.begin() + t);
                c.items.push_back({full.position[full.space.index(J.data())], o[t], static_cast<std::int16_t>(t % 2 ? -1 : 1)});
            }
            c.offset.push_back(static_cast<std::uint32_t>(c.items.size()));
        }
    }
    return c;
}

LinkingStates linking_states(const std::vector<int>& orbitals, int na, int nb) {
    const int n = std::accumulate(orbitals.begin(), orbitals.end(), 0);
    auto total = [](const std::vector<double>& v) { return std::accumulate(v.begin(), v.end(), 0.0); };
    LinkingStates r;
    r.alpha = strings_per_irrep(orbitals, na - 1);
    r.beta = strings_per_irrep(orbitals, nb - 1);
    if (nb < 1 || na >= n) return r;
    std::vector<double> a = strings_per_irrep(orbitals, na + 1), b = strings_per_irrep(orbitals, nb + 1);
    if (total(a) * total(b) < total(r.alpha) * total(r.beta)) r = {true, std::move(a), std::move(b)};
    return r;
}

SymmetricStrings::SymmetricStrings(const std::vector<int>& g, int h, int alpha, int beta)
    : n(static_cast<int>(g.size())), order(h), na(alpha), nb(beta), irrep(g), orbitals(static_cast<std::size_t>(h)), local(g.size()) {
    if (alpha < beta || beta < 0 || alpha > n) throw std::invalid_argument("SymmetricStrings: invalid number of electrons");
    for (std::size_t p = 0; p < g.size(); ++p) {
        auto& of = orbitals.at(static_cast<std::size_t>(g[p]));
        local[p] = static_cast<std::uint16_t>(of.size());
        of.push_back(static_cast<std::uint16_t>(p));
    }
    for (std::size_t s = 0; s < 2; ++s) {
        if (s == 1 && same()) {
            full[1] = full[0];
            minus[1] = minus[0];
            creations[1] = creations[0];
            break;
        }
        const int N = s ? nb : na;
        full[s] = std::make_shared<StringBlocks>(g, h, N);
        if (N == 0) continue;
        minus[s] = std::make_shared<StringBlocks>(g, h, N - 1);
        creations[s] = std::make_shared<Creations>(string_creations(*minus[s], *full[s], g, h));
    }
    if (nb > 0) {
        std::vector<int> count;
        for (const auto& of : orbitals) count.push_back(static_cast<int>(of.size()));
        holes = linking_states(count, na, nb).holes;
        for (std::size_t s = 0; s < 2; ++s) {
            if (s == 1 && same()) {
                link[1] = link[0];
                from_link[1] = from_link[0];
                to_link[1] = to_link[0];
                break;
            }
            link[s] = holes ? std::make_shared<StringBlocks>(g, h, (s ? nb : na) + 1) : minus[s];
            from_link[s] = holes ? std::make_shared<Creations>(string_annihilations(*link[s], *full[s], g, h)) : creations[s];
            to_link[s] = std::make_shared<std::vector<StringStep>>(reverse_steps(*from_link[s], *link[s], *full[s]));
        }
    }
    for (int x = 0; x < h; ++x) {
        std::size_t o = 0;
        for (int a = 0; a <= h; ++a) {
            offsets.push_back(o);
            if (a < h) o += rows(a) * columns(a ^ x);
        }
    }
    for (int x = 0; x < h; ++x) {
        std::size_t count = 0;
        for (std::size_t j = 0; j < g.size(); ++j) {
            pair_base.push_back(count);
            count += orbitals[static_cast<std::size_t>(x ^ g[j])].size();
        }
        pair_count.push_back(count);
    }
}

std::shared_ptr<const SymmetricStrings> symmetric_strings(const std::vector<int>& g, int order, int na, int nb) {
    return std::make_shared<SymmetricStrings>(g, order, na, nb);
}

// ------------------------------------------------------------------ CSFs

struct CSFBasis::Data {
    struct Shells {                          // the configurations with the same number of open shells
        SpinFunctions spin;
        int doubly = 0;                      // number of doubly occupied orbitals
        std::vector<std::uint16_t> open;     // the sets of open shells of this representation
        std::size_t sets = 0;                // their number
        std::size_t choices = 0;             // of the doubly occupied orbitals for one set
        std::size_t first = 0;               // number of the first CSF
        std::vector<std::uint32_t> address;  // configuration x pattern: determinant, with the sign in the highest bit
        std::size_t configurations() const { return sets * choices; }
    };
    std::shared_ptr<const SymmetricStrings> strings;
    int irrep = 0, threads = 1;
    std::size_t size = 0, determinants = 0;
    std::vector<Shells> shells;

    // f(configuration, open shells, doubly occupied orbitals), all sorted, for the configurations of the sets first ... last - 1
    template <class F>
    void configurations(const Shells& s, std::size_t first, std::size_t last, F f) const {
        const std::size_t k = static_cast<std::size_t>(s.spin.open), d = static_cast<std::size_t>(s.doubly), n = static_cast<std::size_t>(strings->n);
        std::vector<std::uint16_t> rest(n), doubly(d + 1);
        std::vector<std::size_t> pick(d);
        for (std::size_t set = first; set < last; ++set) {
            const std::uint16_t* open = s.open.data() + set * k;
            std::size_t m = 0;
            for (std::size_t p = 0, o = 0; p < n; ++p) {
                if (o < k && open[o] == p) ++o;
                else rest[m++] = static_cast<std::uint16_t>(p);
            }
            std::iota(pick.begin(), pick.end(), std::size_t{0});
            for (std::size_t c = 0; c < s.choices; ++c) {
                for (std::size_t i = 0; i < d; ++i) doubly[i] = rest[pick[i]];
                f(set * s.choices + c, open, doubly.data());
                std::size_t i = d;  // the next combination
                while (i > 0 && pick[i - 1] == m - d + i - 1) --i;
                if (i == 0) break;
                ++pick[i - 1];
                for (std::size_t j = i; j < d; ++j) pick[j] = pick[j - 1] + 1;
            }
        }
    }
};

CSFBasis::~CSFBasis() = default;
CSFBasis::CSFBasis(CSFBasis&&) noexcept = default;
std::size_t CSFBasis::size() const { return data_->size; }
std::size_t CSFBasis::determinants() const { return data_->determinants; }
int CSFBasis::irrep() const { return data_->irrep; }
const SymmetricStrings& CSFBasis::strings() const { return *data_->strings; }

CSFBasis::CSFBasis(std::shared_ptr<const SymmetricStrings> strings, int irrep, int threads) : data_(std::make_unique<Data>()) {
    Data& D = *data_;
    D.strings = std::move(strings);
    D.irrep = irrep;
    D.threads = threads;
    const SymmetricStrings& S = *D.strings;
    D.determinants = S.determinants(irrep);
    if (D.determinants >= kNegative) throw std::runtime_error("CSFs: too many determinants");
    const int n = S.n, N = S.na + S.nb, twice_s = S.na - S.nb;
    // binomials for the numbers of the strings: index = sum_k C(o_k, k + 1) (StringSpace)
    const std::size_t width = static_cast<std::size_t>(S.na) + 2;
    std::vector<std::size_t> binomial(static_cast<std::size_t>(n + 1) * width, 0);
    for (std::size_t i = 0; i <= static_cast<std::size_t>(n); ++i) {
        binomial[i * width] = 1;
        for (std::size_t k = 1; i > 0 && k < width; ++k) binomial[i * width + k] = binomial[(i - 1) * width + k - 1] + binomial[(i - 1) * width + k];
    }
    for (int open = twice_s; open <= std::min(N, 2 * n - N); open += 2) {
        Data::Shells s;
        s.doubly = (N - open) / 2;
        s.spin = spin_functions(open, twice_s);
        s.first = D.size;
        const std::size_t k = static_cast<std::size_t>(open);
        // the sets of open shells whose product is this representation
        std::vector<std::uint16_t> o(k);
        std::iota(o.begin(), o.end(), static_cast<std::uint16_t>(0));
        for (;;) {
            int x = 0;
            for (std::uint16_t p : o) x ^= S.irrep[p];
            if (x == irrep) {
                s.open.insert(s.open.end(), o.begin(), o.end());
                ++s.sets;
            }
            std::size_t i = k;
            while (i > 0 && o[i - 1] == static_cast<std::size_t>(n) - k + i - 1) --i;
            if (i == 0) break;
            ++o[i - 1];
            for (std::size_t j = i; j < k; ++j) o[j] = static_cast<std::uint16_t>(o[j - 1] + 1);
        }
        s.choices = static_cast<std::size_t>(binomial_count(n - open, s.doubly));
        if (s.sets == 0 || s.choices == 0) continue;
        const std::size_t patterns = s.spin.patterns.size();
        s.address.resize(s.configurations() * patterns);
        const StringBlocks &A = *S.full[0], &B = *S.full[1];
        for_ranges(threads, s.sets, s.choices * patterns, [&](std::size_t first, std::size_t last) {
            // occupied orbitals in ascending order: orbital and open shell (or -1)
            std::vector<std::pair<std::uint16_t, int>> occupied(k + static_cast<std::size_t>(s.doubly));
            D.configurations(s, first, last, [&](std::size_t c, const std::uint16_t* os, const std::uint16_t* ds) {
                for (std::size_t i = 0, a = 0, b = 0; i < occupied.size(); ++i) {
                    if (b == static_cast<std::size_t>(s.doubly) || (a < k && os[a] < ds[b])) {
                        occupied[i] = {os[a], static_cast<int>(a)};
                        ++a;
                    } else {
                        occupied[i] = {ds[b++], -1};
                    }
                }
                for (std::size_t p = 0; p < patterns; ++p) {
                    // The determinant with its orbitals in ascending order (alpha before beta in one orbital) differs from the
                    // product of the alpha and the beta string by the sign of the exchange of every beta electron with the
                    // alpha electrons behind it.
                    std::size_t ia = 0, ib = 0, ca = 0, cb = 0;
                    unsigned swaps = 0;
                    for (const auto& [q, shell] : occupied) {
                        const bool alpha = shell < 0 || ((s.spin.patterns[p] >> shell) & 1u);
                        if (alpha) {
                            ia += binomial[q * width + ++ca];
                            swaps += static_cast<unsigned>(cb);
                        }
                        if (shell < 0 || !alpha) ib += binomial[q * width + ++cb];
                    }
                    const int g = A.irrep[ia];
                    const std::size_t at = S.block(irrep, g) + A.position[ia] * S.columns(g ^ irrep) + B.position[ib];
                    s.address[c * patterns + p] = static_cast<std::uint32_t>(at) | (swaps % 2 ? kNegative : 0u);
                }
            });
        });
        D.size += s.configurations() * s.spin.functions;
        D.shells.push_back(std::move(s));
    }
}

void CSFBasis::to_determinants(const std::vector<double>& c, std::vector<double>& d) const {
    const Data& D = *data_;
    d.resize(D.determinants);  // every determinant belongs to one configuration
    for (const Data::Shells& s : D.shells) {
        const std::size_t f = s.spin.functions, p = s.spin.patterns.size();
        for_ranges(D.threads, s.configurations(), f * p, [&](std::size_t first, std::size_t last) {
            std::vector<double> X(std::min<std::size_t>(last - first, 256) * p);
            for (std::size_t c0 = first; c0 < last; c0 += 256) {
                const std::size_t m = std::min<std::size_t>(256, last - c0);
                gemm(false, true, m, p, f, 1.0, c.data() + s.first + c0 * f, f, s.spin.T.data(), f, 0.0, X.data(), p);
                const std::uint32_t* at = s.address.data() + c0 * p;
                for (std::size_t i = 0; i < m * p; ++i) d[at[i] & ~kNegative] = at[i] & kNegative ? -X[i] : X[i];
            }
        });
    }
}

void CSFBasis::from_determinants(const std::vector<double>& d, std::vector<double>& c) const {
    const Data& D = *data_;
    c.resize(D.size);
    for (const Data::Shells& s : D.shells) {
        const std::size_t f = s.spin.functions, p = s.spin.patterns.size();
        for_ranges(D.threads, s.configurations(), f * p, [&](std::size_t first, std::size_t last) {
            std::vector<double> X(std::min<std::size_t>(last - first, 256) * p);
            for (std::size_t c0 = first; c0 < last; c0 += 256) {
                const std::size_t m = std::min<std::size_t>(256, last - c0);
                const std::uint32_t* at = s.address.data() + c0 * p;
                for (std::size_t i = 0; i < m * p; ++i) X[i] = at[i] & kNegative ? -d[at[i] & ~kNegative] : d[at[i] & ~kNegative];
                gemm(false, false, m, f, p, 1.0, X.data(), p, s.spin.T.data(), f, 0.0, c.data() + s.first + c0 * f, f);
            }
        });
    }
}

std::vector<double> CSFBasis::diagonal(const MOIntegrals& mo) const {
    const Data& D = *data_;
    const std::size_t n = static_cast<std::size_t>(D.strings->n);
    Matrix J(n, n), K(n, n);
    for (std::size_t p = 0; p < n; ++p)
        for (std::size_t q = 0; q < n; ++q) {
            J(p, q) = mo(p, p, q, q);
            K(p, q) = mo(p, q, q, p);
        }
    std::vector<double> h(D.size);
    for (const Data::Shells& s : D.shells) {
        const std::size_t k = static_cast<std::size_t>(s.spin.open), nd = static_cast<std::size_t>(s.doubly), f = s.spin.functions, pairs = k * (k - (k > 0)) / 2;
        for_ranges(D.threads, s.sets, s.choices * (f * (pairs + 1) + nd * (nd + k)), [&](std::size_t first, std::size_t last) {
            std::vector<double> exchange(pairs);
            D.configurations(s, first, last, [&](std::size_t c, const std::uint16_t* os, const std::uint16_t* ds) {
                // E = sum n_p h_pp + sum_d J_dd + sum_d>e (4 J - 2 K) + sum_do (2 J - K) + sum_o>u (J - K <P>)
                double e = 0.0;
                for (std::size_t i = 0; i < nd; ++i) {
                    e += 2.0 * mo.h(ds[i], ds[i]) + J(ds[i], ds[i]);
                    for (std::size_t j = 0; j < i; ++j) e += 4.0 * J(ds[i], ds[j]) - 2.0 * K(ds[i], ds[j]);
                    for (std::size_t j = 0; j < k; ++j) e += 2.0 * J(ds[i], os[j]) - K(ds[i], os[j]);
                }
                for (std::size_t i = 0, ij = 0; i < k; ++i) {
                    e += mo.h(os[i], os[i]);
                    for (std::size_t j = 0; j < i; ++j, ++ij) {
                        e += J(os[i], os[j]);
                        exchange[ij] = K(os[i], os[j]);
                    }
                }
                for (std::size_t t = 0; t < f; ++t) {
                    double x = 0.0;
                    for (std::size_t ij = 0; ij < pairs; ++ij) x += exchange[ij] * s.spin.exchange[t * pairs + ij];
                    h[s.first + c * f + t] = e - x;
                }
            });
        });
    }
    return h;
}

std::vector<double> CSFBasis::occupations(const std::vector<double>& c) const {
    const Data& D = *data_;
    std::vector<double> occupation(static_cast<std::size_t>(D.strings->n), 0.0);
    for (const Data::Shells& s : D.shells) {
        const std::size_t f = s.spin.functions;
        D.configurations(s, 0, s.sets, [&](std::size_t k, const std::uint16_t* os, const std::uint16_t* ds) {
            double w = 0.0;
            for (std::size_t t = 0; t < f; ++t) w += c[s.first + k * f + t] * c[s.first + k * f + t];
            for (int i = 0; i < s.spin.open; ++i) occupation[os[i]] += w;
            for (int i = 0; i < s.doubly; ++i) occupation[ds[i]] += 2.0 * w;
        });
    }
    return occupation;
}

std::vector<double> CSFBasis::full_vector(const std::vector<double>& d) const {
    const SymmetricStrings& S = *data_->strings;
    const StringBlocks &A = *S.full[0], &B = *S.full[1];
    const std::size_t Nb = B.space.size();
    std::vector<double> v(A.space.size() * Nb, 0.0);
    for (std::size_t I = 0; I < A.space.size(); ++I) {
        const int a = A.irrep[I], b = a ^ data_->irrep;
        const double* row = d.data() + S.block(data_->irrep, a) + A.position[I] * S.columns(b);
        const auto& J = B.strings[static_cast<std::size_t>(b)];
        for (std::size_t k = 0; k < J.size(); ++k) v[I * Nb + J[k]] = row[k];
    }
    return v;
}

// ------------------------------------------------------------------ operators in the determinants

struct SymmetricOperator::Data {
    std::shared_ptr<const SymmetricStrings> strings;
    const MOIntegrals* mo = nullptr;
    int irrep = 0, threads = 1;
    bool singlet = false, dense = false;
    std::vector<std::uint64_t> parity;
    std::array<std::vector<std::vector<double>>, 2> F;  // one-spin operators: F[s][g]: strings of g ^ irrep x strings of g
    std::vector<std::vector<double>> M;                 // M[x]: (ij|kl), rows (j, l) of x, columns (i, k) of x ^ irrep

    bool coupled(std::size_t i, std::size_t j, std::size_t k, std::size_t l) const {
        return parity.empty() || (parity[i] ^ parity[j] ^ parity[k] ^ parity[l]) == 0;
    }
    std::vector<std::vector<double>> one_spin(const StringBlocks& S) const;
    void contract(int x, std::size_t columns, const double* D, double* E) const;
    void opposite(int in, const double* C, double* S, bool half) const;
};

// F(I, J) = <I| sum k_pq E_pq + 1/2 sum (pq|rs) E_pq E_rs |J>, k_pq = h_pq - 1/2 sum_r (pr|rq), in blocks.
// With holes as linking states (csf_strings.h) the opposite-spin part is
//   sum (ij|kl) E_ij(alpha) E_kl(beta) = sum (ij|kl) (a_j a+_i)(alpha) (a_l a+_k)(beta) + sum_kl J_kl [E_kl(alpha) + E_kl(beta)] - sum_k J_kk
// with J_kl = sum_i (ii|kl): the last two terms belong to F.
std::vector<std::vector<double>> SymmetricOperator::Data::one_spin(const StringBlocks& S) const {
    const int n = strings->n, N = S.space.electrons(), h = strings->order;
    const std::vector<int>& g = strings->irrep;
    std::vector<std::vector<double>> blocks(static_cast<std::size_t>(h));
    for (int x = 0; x < h; ++x) blocks[static_cast<std::size_t>(x)].assign(S.count(x ^ irrep) * S.count(x), 0.0);
    if (N == 0) return blocks;
    Matrix k(static_cast<std::size_t>(n), static_cast<std::size_t>(n));
    for (std::size_t p = 0; p < static_cast<std::size_t>(n); ++p)
        for (std::size_t q = 0; q < static_cast<std::size_t>(n); ++q) {
            if ((g[p] ^ g[q]) != irrep || !(parity.empty() || parity[p] == parity[q])) continue;
            double v = mo->h(p, q);
            for (std::size_t r = 0; r < static_cast<std::size_t>(n); ++r)
                if (coupled(p, r, r, q)) v -= 0.5 * (*mo)(p, r, r, q);
            for (std::size_t r = 0; strings->holes && r < static_cast<std::size_t>(n); ++r) v += (*mo)(r, r, p, q);
            k(p, q) = v;
        }
    double constant = 0.0;
    for (std::size_t r = 0; strings->holes && irrep == 0 && r < static_cast<std::size_t>(n); ++r)
        for (std::size_t p = 0; p < static_cast<std::size_t>(n); ++p) constant -= 0.5 * (*mo)(r, r, p, p);  // half for each spin
    // the single excitations E_pq |J> = sign |K> of a string, p in the representation that is asked for
    struct Single {
        std::uint32_t target;
        std::uint16_t p, q;
        double sign;
    };
    std::vector<std::size_t> offset(S.space.size() + 1, 0);
    std::vector<Single> singles;
    {
        std::vector<std::uint16_t> R(static_cast<std::size_t>(N)), I(static_cast<std::size_t>(N) + 1);
        for (std::size_t J = 0; J < S.space.size(); ++J) {
            const std::uint16_t* o = S.space.occupation(J);
            for (int t = 0; t < N; ++t) {
                int m = 0;
                for (int i = 0; i < N; ++i)
                    if (i != t) R[static_cast<std::size_t>(m++)] = o[i];
                for (int p = 0; p < n; ++p) {
                    if (std::binary_search(R.begin(), R.begin() + m, static_cast<std::uint16_t>(p))) continue;
                    int pos = 0;
                    while (pos < m && R[static_cast<std::size_t>(pos)] < p) ++pos;
                    std::copy(R.begin(), R.begin() + pos, I.begin());
                    I[static_cast<std::size_t>(pos)] = static_cast<std::uint16_t>(p);
                    std::copy(R.begin() + pos, R.begin() + m, I.begin() + pos + 1);
                    singles.push_back({static_cast<std::uint32_t>(S.space.index(I.data())), static_cast<std::uint16_t>(p), o[t],
                                       (t + pos) % 2 ? -1.0 : 1.0});
                }
            }
            offset[J + 1] = singles.size();
        }
    }
    for_ranges(threads, S.space.size(), static_cast<std::size_t>(N * n) * static_cast<std::size_t>(N * n), [&](std::size_t first, std::size_t last) {
        for (std::size_t J = first; J < last; ++J) {
            const int gj = S.irrep[J], gi = gj ^ irrep;
            const std::size_t cols = S.count(gj);
            double* F = blocks[static_cast<std::size_t>(gj)].data() + S.position[J];
            if (irrep == 0) F[S.position[J] * cols] += constant;
            for (std::size_t a = offset[J]; a < offset[J + 1]; ++a) {
                const Single& e = singles[a];
                const int step = g[e.p] ^ g[e.q];
                if (step == irrep) F[S.position[e.target] * cols] += k(e.p, e.q) * e.sign;
                const double* row = mo->eri.data() + MOIntegrals::pair(e.p, e.q) * mo->stride;
                for (std::size_t b = offset[e.target]; b < offset[e.target + 1]; ++b) {
                    const Single& f = singles[b];
                    if (S.irrep[f.target] != gi || !coupled(e.p, e.q, f.p, f.q)) continue;
                    F[S.position[f.target] * cols] += 0.5 * row[MOIntegrals::pair(f.p, f.q)] * e.sign * f.sign;
                }
            }
        }
    });
    return blocks;
}

SymmetricOperator::~SymmetricOperator() = default;
bool SymmetricOperator::dense() const { return data_->dense; }

SymmetricOperator::SymmetricOperator(std::shared_ptr<const SymmetricStrings> strings, const MOIntegrals& mo, int irrep, bool singlet,
                                     int threads, double memory_limit_bytes, const std::vector<std::uint64_t>& parity)
    : data_(std::make_unique<Data>()) {
    Data& D = *data_;
    D.strings = std::move(strings);
    D.mo = &mo;
    D.irrep = irrep;
    D.threads = threads;
    D.singlet = singlet && D.strings->same();
    D.parity = parity;
    const SymmetricStrings& S = *D.strings;
    D.F[0] = D.one_spin(*S.full[0]);
    if (!S.same()) D.F[1] = D.one_spin(*S.full[1]);
    if (S.nb == 0) return;
    // (ij|kl) in blocks for the matrix products, if there is more than one column and enough memory
    double bytes = 0.0;
    for (int x = 0; x < S.order; ++x) bytes += 8.0 * static_cast<double>(S.pairs(x)) * static_cast<double>(S.pairs(x ^ irrep));
    D.dense = S.link[0]->space.size() * S.link[1]->space.size() > 1 && bytes <= std::min(1024.0 * 1024.0 * 1024.0, 0.5 * memory_limit_bytes);
    if (!D.dense) return;
    D.M.resize(static_cast<std::size_t>(S.order));
    const std::size_t n = static_cast<std::size_t>(S.n);
    for (int x = 0; x < S.order; ++x) {
        const int y = x ^ irrep;
        const std::size_t cols = S.pairs(y);
        std::vector<double>& M = D.M[static_cast<std::size_t>(x)];
        M.assign(S.pairs(x) * cols, 0.0);
        for_ranges(threads, n, S.pairs(x) * cols / n + 1, [&](std::size_t first, std::size_t last) {
            for (std::size_t j = first; j < last; ++j)
                for (std::size_t i = 0; i < n; ++i) {
                    const double* row = mo.eri.data() + MOIntegrals::pair(i, j) * mo.stride;
                    const auto &ls = S.orbitals[static_cast<std::size_t>(S.irrep[j] ^ x)], &ks = S.orbitals[static_cast<std::size_t>(S.irrep[i] ^ y)];
                    for (std::size_t l = 0; l < ls.size(); ++l) {
                        double* m = M.data() + (S.pair_row(x, j) + l) * cols + S.pair_row(y, i);
                        for (std::size_t k = 0; k < ks.size(); ++k)
                            if (D.coupled(i, j, ks[k], ls[l])) m[k] = row[MOIntegrals::pair(ks[k], ls[l])];
                    }
                }
        });
    }
}

// E(c, ik) = sum_jl D(c, jl) (ij|kl) for the pairs (j, l) of x and (i, k) of x ^ irrep
void SymmetricOperator::Data::contract(int x, std::size_t columns, const double* D, double* E) const {
    const SymmetricStrings& S = *strings;
    const int y = x ^ irrep;
    const std::size_t nx = S.pairs(x), ny = S.pairs(y);
    if (nx == 0 || ny == 0) return;
    if (dense) {
        gemm(false, false, columns, ny, nx, 1.0, D, nx, M[static_cast<std::size_t>(x)].data(), ny, 0.0, E, ny, threads);
        return;
    }
    std::fill(E, E + columns * ny, 0.0);
    const std::size_t n = static_cast<std::size_t>(S.n);
    for_ranges(threads, n, nx * ny * columns / n + 1, [&](std::size_t first, std::size_t last) {
        for (std::size_t i = first; i < last; ++i) {
            const auto& ks = S.orbitals[static_cast<std::size_t>(S.irrep[i] ^ y)];
            for (std::size_t j = 0; j < n; ++j) {
                const double* row = mo->eri.data() + MOIntegrals::pair(i, j) * mo->stride;
                const auto& ls = S.orbitals[static_cast<std::size_t>(S.irrep[j] ^ x)];
                for (std::size_t k = 0; k < ks.size(); ++k)
                    for (std::size_t l = 0; l < ls.size(); ++l) {
                        if (!coupled(i, j, ks[k], ls[l])) continue;
                        const double v = row[MOIntegrals::pair(ks[k], ls[l])];
                        const double* d = D + S.pair_row(x, j) + l;
                        double* e = E + S.pair_row(y, i) + k;
                        for (std::size_t c = 0; c < columns; ++c) e[c * ny] += v * d[c * nx];
                    }
            }
        }
    });
}

// D(K, jl) = <K_a| a_j |J_a> <K_b| a_l |J_b> C(J_a, J_b), for holes with a+_j and a+_l (see csf_strings.h).
void opposite_columns(const SymmetricStrings& T, int in, const double* C, int ka, int kb, std::size_t a0, std::size_t a1, bool triangle,
                      const std::vector<std::size_t>& column, double* D, int threads) {
    const std::size_t h = static_cast<std::size_t>(T.order);
    const int x = in ^ ka ^ kb;
    const auto &As = T.link[0]->strings[static_cast<std::size_t>(ka)], &Bs = T.link[1]->strings[static_cast<std::size_t>(kb)];
    const Creations &ca = *T.from_link[0], &cb = *T.from_link[1];
    const std::size_t nx = T.pairs(x);
    for_ranges(threads, a1 - a0, Bs.size() * static_cast<std::size_t>(T.n) * 4, [&](std::size_t first, std::size_t last) {
        for (std::size_t a = a0 + first; a < a0 + last; ++a) {
            const std::size_t K = As[a], b0 = triangle ? a : 0;
            for (std::size_t gj = 0; gj < h; ++gj) {
                const int ga = ka ^ static_cast<int>(gj);
                const std::size_t gl = static_cast<std::size_t>(x) ^ gj, cols = T.columns(ga ^ in);
                const double* block = C + T.block(in, ga);
                for (std::uint32_t s = ca.offset[K * h + gj]; s < ca.offset[K * h + gj + 1]; ++s) {
                    const StringStep& p = ca.items[s];
                    const double* row = block + p.target * cols;
                    double* d = D + column[a - a0] * nx + T.pair_row(x, p.orbital);
                    for (std::size_t b = b0; b < Bs.size(); ++b, d += nx) {
                        const std::size_t L = Bs[b] * h + gl;
                        for (std::uint32_t t = cb.offset[L]; t < cb.offset[L + 1]; ++t) {
                            const StringStep& q = cb.items[t];
                            d[T.local[q.orbital]] = p.sign * q.sign * row[q.target];
                        }
                    }
                }
            }
        }
    });
}

// The opposite-spin part: D(K, jl) = <K_a| a_j |J_a> <K_b| a_l |J_b> C(J_a, J_b), E = D (ij|kl), then the creation
// (holes: annihilation) of i and k.
// `half` (C = C^T): only the columns K_a <= K_b (K_a = K_b with the weight 1/2); the whole part is S + S^T.
void SymmetricOperator::Data::opposite(int in, const double* C, double* S, bool half) const {
    const SymmetricStrings& T = *strings;
    const int h = T.order, out = in ^ irrep;
    const StringBlocks &Ka = *T.link[0], &Kb = *T.link[1];
    const Creations& cb = *T.from_link[1];
    const std::vector<StringStep>& aa = *T.to_link[0];
    const std::size_t links = T.links(0);
    std::vector<double> D, E;
    std::vector<std::size_t> column;  // first column of every K_a of the batch
    for (int ka = 0; ka < h; ++ka)
        for (int kb = 0; kb < h; ++kb) {
            if (half && kb < ka) continue;
            const bool triangle = half && ka == kb;
            const int x = in ^ ka ^ kb, y = x ^ irrep;
            const auto &As = Ka.strings[static_cast<std::size_t>(ka)], &Bs = Kb.strings[static_cast<std::size_t>(kb)];
            const std::size_t nx = T.pairs(x), ny = T.pairs(y);
            if (As.empty() || Bs.empty() || nx == 0 || ny == 0) continue;
            const std::size_t limit = std::max<std::size_t>(Bs.size(), static_cast<std::size_t>(32.0 * 1048576.0 / (8.0 * static_cast<double>(nx + ny))));
            for (std::size_t a0 = 0; a0 < As.size();) {
                check_cancelled();
                std::size_t a1 = a0, columns = 0;
                column.clear();
                while (a1 < As.size() && (a1 == a0 || columns + Bs.size() - (triangle ? a1 : 0) <= limit)) {
                    column.push_back(columns);
                    columns += Bs.size() - (triangle ? a1 : 0);
                    ++a1;
                }
                D.assign(columns * nx, 0.0);
                E.resize(columns * ny);
                opposite_columns(T, in, C, ka, kb, a0, a1, triangle, column, D.data(), threads);
                contract(x, columns, D.data(), E.data());
                // the rows of S belong to one thread each
                for (int gi = 0; gi < h; ++gi) {
                    const int ga = ka ^ gi, gk = y ^ gi;
                    const auto& targets = T.full[0]->strings[static_cast<std::size_t>(ga)];
                    const std::size_t cols = T.columns(ga ^ out);
                    if (cols == 0 || T.orbitals[static_cast<std::size_t>(gi)].empty() || T.orbitals[static_cast<std::size_t>(gk)].empty()) continue;
                    double* block = S + T.block(out, ga);
                    for_ranges(threads, targets.size(), columns, [&](std::size_t first, std::size_t last) {
                        for (std::size_t r = first; r < last; ++r) {
                            double* row = block + r * cols;
                            const StringStep* steps = aa.data() + static_cast<std::size_t>(targets[r]) * links;
                            for (std::size_t t = 0; t < links; ++t) {
                                const StringStep& p = steps[t];
                                if (T.irrep[p.orbital] != gi || p.target < a0 || p.target >= a1) continue;
                                const std::size_t a = p.target, b0 = triangle ? a : 0;
                                const double* e = E.data() + column[a - a0] * ny + T.pair_row(y, p.orbital);
                                for (std::size_t b = b0; b < Bs.size(); ++b, e += ny) {
                                    const double w = triangle && b == a ? 0.5 * p.sign : p.sign;
                                    const std::size_t L = Bs[b] * static_cast<std::size_t>(h) + static_cast<std::size_t>(gk);
                                    for (std::uint32_t u = cb.offset[L]; u < cb.offset[L + 1]; ++u) {
                                        const StringStep& q = cb.items[u];
                                        row[q.target] += w * q.sign * e[T.local[q.orbital]];
                                    }
                                }
                            }
                        }
                    });
                }
                a0 = a1;
            }
        }
}

void SymmetricOperator::apply(int in, const std::vector<double>& C, std::vector<double>& S) const {
    const Data& D = *data_;
    const SymmetricStrings& T = *D.strings;
    const int h = T.order, out = in ^ D.irrep;
    if (C.size() != T.determinants(in)) throw std::invalid_argument("SymmetricOperator: vector of the wrong length");
    S.assign(T.determinants(out), 0.0);
    // same spin: S = C F_beta^T + F_alpha C; for C = C^T the second term is the transpose of the first
    for (int a = 0; a < h; ++a) {
        const int b = a ^ in, b_out = b ^ D.irrep;
        const std::size_t rows = T.rows(a), cols = T.columns(b), cols_out = T.columns(b_out);
        const std::vector<double>& F = D.F[T.same() ? 0 : 1][static_cast<std::size_t>(b)];
        if (rows && cols && cols_out)
            gemm(false, true, rows, cols_out, cols, 1.0, C.data() + T.block(in, a), cols, F.data(), cols, 1.0, S.data() + T.block(out, a), cols_out, D.threads);
        if (D.singlet) continue;
        const int a_out = a ^ D.irrep;
        const std::vector<double>& G = D.F[0][static_cast<std::size_t>(a)];
        if (rows && cols && T.rows(a_out))
            gemm(false, false, T.rows(a_out), cols, rows, 1.0, G.data(), rows, C.data() + T.block(in, a), cols, 1.0, S.data() + T.block(out, a_out), cols, D.threads);
    }
    if (T.nb > 0) D.opposite(in, C.data(), S.data(), D.singlet);
    if (!D.singlet) return;
    // S + S^T: the block (a, b) and the block (b, a)
    for (int a = 0; a < h; ++a) {
        const int b = a ^ out;
        if (b < a) continue;
        const std::size_t rows = T.rows(a), cols = T.columns(b);
        double *x = S.data() + T.block(out, a), *y = S.data() + T.block(out, b);
        for_ranges(D.threads, rows, cols, [&](std::size_t first, std::size_t last) {
            for (std::size_t i = first; i < last; ++i)
                for (std::size_t j = a == b ? i : 0; j < cols; ++j) {
                    const double v = x[i * cols + j] + y[j * rows + i];
                    x[i * cols + j] = v;
                    y[j * rows + i] = v;
                }
        });
    }
}

// ------------------------------------------------------------------ the search for the lowest state

namespace {

// Block-wise operations on vectors of CSFs (as SymmetryBlocks of ci.cpp for determinants). A block: the CSFs with the same
// label, the product of the labels of their open shells (orbital_parities): symmetry that the group does not contain, e.g. of
// distant atoms.
class CSFBlocks {
public:
    CSFBlocks(std::size_t rows, std::size_t columns, int threads) : n_(rows * columns), threads_(threads) {}
    CSFBlocks(const CSFBasis& basis, const std::vector<std::uint64_t>& parity, double coupling, int threads)
        : n_(basis.size()), threads_(threads) {
        if (parity.empty()) return;
        std::vector<std::uint64_t> labels, distinct;
        for (const auto& s : basis.data().shells)
            for (std::size_t set = 0; set < s.sets; ++set) {
                std::uint64_t x = 0;
                for (int k = 0; k < s.spin.open; ++k) x ^= parity[s.open[set * static_cast<std::size_t>(s.spin.open) + static_cast<std::size_t>(k)]];
                labels.push_back(x);
            }
        distinct = labels;
        std::sort(distinct.begin(), distinct.end());
        distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
        if (distinct.size() < 2) return;
        count_ = distinct.size();
        coupling_ = coupling;
        block_.reserve(n_);
        std::size_t set = 0;
        for (const auto& s : basis.data().shells)
            for (std::size_t k = 0; k < s.sets; ++k, ++set)
                block_.insert(block_.end(), s.choices * s.spin.functions,
                              static_cast<std::uint32_t>(std::lower_bound(distinct.begin(), distinct.end(), labels[set]) - distinct.begin()));
    }

    std::size_t count() const { return count_; }
    double coupling() const { return coupling_; }
    template <class F>
    void each(F f) const {
        for (std::size_t i = 0; i < n_; ++i) f(i, of(i));
    }
    template <class F>
    void each_parallel(F f) const {
        ranges([&](std::size_t, std::size_t first, std::size_t last) {
            for (std::size_t i = first; i < last; ++i) f(i, of(i));
        });
    }
    std::vector<double> dots(const std::vector<double>& a, const std::vector<double>& b) const {
        std::vector<double> sums(kRanges * count_, 0.0), total(count_, 0.0);
        ranges([&](std::size_t r, std::size_t first, std::size_t last) {
            double* s = sums.data() + r * count_;
            if (count_ == 1) {
                double v = 0.0;
                for (std::size_t i = first; i < last; ++i) v += a[i] * b[i];
                s[0] = v;
            } else {
                for (std::size_t i = first; i < last; ++i) s[block_[i]] += a[i] * b[i];
            }
        });
        for (std::size_t r = 0; r < kRanges; ++r)
            for (std::size_t k = 0; k < count_; ++k) total[k] += sums[r * count_ + k];
        return total;
    }
    void add(const std::vector<double>& alpha, const std::vector<double>& x, std::vector<double>& y) const {
        ranges([&](std::size_t, std::size_t first, std::size_t last) {
            for (std::size_t i = first; i < last; ++i) y[i] += alpha[of(i)] * x[i];
        });
    }
    void divide(std::vector<double>& x, const std::vector<double>& divisor) const {
        each_parallel([&](std::size_t i, std::size_t k) { x[i] = divisor[k] != 0.0 ? x[i] / divisor[k] : 0.0; });
    }
    void combine(const std::vector<std::vector<std::vector<double>>>& c, std::vector<std::vector<double>>& v) const {
        const std::size_t m = v.size(), n = c.size();
        ranges([&](std::size_t, std::size_t first, std::size_t last) {
            std::vector<double> t(n);
            for (std::size_t i = first; i < last; ++i) {
                const std::size_t k = of(i);
                for (std::size_t q = 0; q < n; ++q) {
                    t[q] = 0.0;
                    for (std::size_t j = 0; j < m; ++j) t[q] += c[q][k][j] * v[j][i];
                }
                for (std::size_t q = 0; q < n; ++q) v[q][i] = t[q];
            }
        });
        v.resize(n);
    }
    std::vector<double> part(const std::vector<double>& x, std::size_t k) const {
        std::vector<double> v(x.size());
        each_parallel([&](std::size_t i, std::size_t l) { v[i] = l == k ? x[i] : 0.0; });
        return v;
    }

private:
    std::size_t of(std::size_t i) const { return block_.empty() ? 0 : block_[i]; }
    static constexpr std::size_t kRanges = 64;  // so that sums do not depend on the number of threads
    template <class F>
    void ranges(F f) const {
        parallel_chunks(n_ < 50000 ? 1 : threads_, kRanges, [&](std::size_t r) { f(r, r * n_ / kRanges, (r + 1) * n_ / kRanges); });
    }
    std::size_t n_, count_ = 1;
    int threads_;
    double coupling_ = 0.0;
    std::vector<std::uint32_t> block_;
};

struct NoProjector {  // the spin of CSFs is exact
    std::vector<double> contaminants;
    void apply(std::vector<double>&) const {}
};

// H in the CSFs of one representation, for ci_davidson.h.
class CSFHamiltonian {
public:
    CSFHamiltonian(const CSFBasis& basis, std::shared_ptr<const SymmetricOperator> H, const std::vector<double>& diagonal, int* products)
        : basis_(basis), H_(std::move(H)), diagonal_(diagonal), products_(products) {}
    std::size_t size() const { return basis_.size(); }
    const std::vector<double>& diagonal() const { return diagonal_; }
    bool same_spin_strings() const { return false; }  // C = C^T is built into the CSFs
    std::size_t alpha_strings() const { return 1; }
    std::size_t beta_strings() const { return basis_.size(); }
    void symmetrize(std::vector<double>&) const {}
    void apply(const std::vector<double>& c, std::vector<double>& s, bool) const {
        basis_.to_determinants(c, d_);
        H_->apply(basis_.irrep(), d_, w_);
        basis_.from_determinants(w_, s);
        if (products_) ++*products_;
    }

private:
    const CSFBasis& basis_;
    std::shared_ptr<const SymmetricOperator> H_;
    const std::vector<double>& diagonal_;
    int* products_;
    mutable std::vector<double> d_, w_;
};

// <I|H|J> of two determinants given by their occupied orbitals (Slater-Condon rules).
struct Occupation {
    std::vector<std::uint16_t> spin[2];
};
double determinant_element(const MOIntegrals& mo, const Occupation& I, const Occupation& J) {
    // orbitals of I that J does not have and the reverse, with the sign of bringing them to the front
    std::vector<std::uint16_t> to[2], from[2];
    int sign = 0;
    for (int s = 0; s < 2; ++s) {
        const auto &a = I.spin[s], &b = J.spin[s];
        for (std::size_t i = 0; i < a.size(); ++i)
            if (!std::binary_search(b.begin(), b.end(), a[i])) {
                to[s].push_back(a[i]);
                sign += static_cast<int>(i);
            }
        for (std::size_t i = 0; i < b.size(); ++i)
            if (!std::binary_search(a.begin(), a.end(), b[i])) {
                from[s].push_back(b[i]);
                sign += static_cast<int>(i);
            }
    }
    const std::size_t changes = to[0].size() + to[1].size();
    if (changes > 2) return 0.0;
    double v = 0.0;
    if (changes == 0) {
        for (int s = 0; s < 2; ++s)
            for (std::size_t i = 0; i < I.spin[s].size(); ++i) {
                const std::size_t p = I.spin[s][i];
                v += mo.h(p, p);
                for (std::size_t j = 0; j < i; ++j) v += mo(p, p, I.spin[s][j], I.spin[s][j]) - mo(p, I.spin[s][j], I.spin[s][j], p);
                if (s == 1)
                    for (std::uint16_t q : I.spin[0]) v += mo(p, p, q, q);
            }
        return v;
    }
    if (changes == 1) {
        const int s = to[0].empty() ? 1 : 0;
        const std::size_t p = to[s][0], q = from[s][0];
        v = mo.h(p, q);
        for (std::uint16_t r : I.spin[s])
            if (r != p) v += mo(p, q, r, r) - mo(p, r, r, q);
        for (std::uint16_t r : I.spin[1 - s]) v += mo(p, q, r, r);
    } else if (to[0].size() == 1) {
        v = mo(to[0][0], from[0][0], to[1][0], from[1][0]);
    } else {
        const int s = to[0].empty() ? 1 : 0;
        v = mo(to[s][0], from[s][0], to[s][1], from[s][1]) - mo(to[s][0], from[s][1], to[s][1], from[s][0]);
    }
    return sign % 2 ? -v : v;
}

// The model spaces (ModelSpace, ci_davidson.h) of the blocks of one representation: the CSFs with the lowest diagonal elements.
std::vector<ModelSpace> csf_model_spaces(const CSFBasis& basis, const CSFBlocks& blocks, const MOIntegrals& mo, const std::vector<double>& hd) {
    const CSFBasis::Data& D = basis.data();
    std::vector<ModelSpace> models(blocks.count());
    std::vector<std::size_t> size(blocks.count(), 0);
    const auto lower = [&](std::size_t a, std::size_t b) { return hd[a] < hd[b] || (hd[a] == hd[b] && a < b); };
    blocks.each([&](std::size_t i, std::size_t k) {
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
    struct Expansion {  // the determinants of a configuration
        std::vector<Occupation> determinants;
        std::vector<double> sign;
        const CSFBasis::Data::Shells* shells = nullptr;
    };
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
        std::map<std::pair<std::size_t, std::size_t>, Expansion> configurations;  // (shells, configuration)
        std::vector<std::pair<const Expansion*, std::size_t>> functions;          // configuration and spin function of every CSF
        for (std::size_t i : m.determinants) {
            std::size_t t = D.shells.size() - 1;
            while (D.shells[t].first > i) --t;
            const auto& s = D.shells[t];
            const std::size_t c = (i - s.first) / s.spin.functions, f = (i - s.first) % s.spin.functions;
            auto [it, isnew] = configurations.try_emplace({t, c});
            if (isnew) {
                it->second.shells = &s;
                const std::size_t set = c / s.choices;
                D.configurations(s, set, set + 1, [&](std::size_t here, const std::uint16_t* os, const std::uint16_t* ds) {
                    if (here != c) return;
                    for (std::uint32_t pattern : s.spin.patterns) {
                        Occupation o;
                        for (int spin = 0; spin < 2; ++spin) {
                            o.spin[spin].assign(ds, ds + s.doubly);
                            for (int q = 0; q < s.spin.open; ++q)
                                if (((pattern >> q) & 1u) == (spin == 0 ? 1u : 0u)) o.spin[spin].push_back(os[q]);
                            std::sort(o.spin[spin].begin(), o.spin[spin].end());
                        }
                        std::size_t swaps = 0;
                        for (std::uint16_t a : o.spin[0])
                            swaps += static_cast<std::size_t>(std::lower_bound(o.spin[1].begin(), o.spin[1].end(), a) - o.spin[1].begin());
                        it->second.determinants.push_back(std::move(o));
                        it->second.sign.push_back(swaps % 2 ? -1.0 : 1.0);
                    }
                });
            }
            functions.emplace_back(&it->second, f);
        }
        // H between two configurations in determinants, then in their spin functions
        std::map<std::pair<const Expansion*, const Expansion*>, std::vector<double>> pairs;
        Matrix T(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                const Expansion &a = *functions[i].first, &b = *functions[j].first;
                auto [it, isnew] = pairs.try_emplace({&a, &b});
                if (isnew) {
                    it->second.resize(a.determinants.size() * b.determinants.size());
                    for (std::size_t p = 0; p < a.determinants.size(); ++p)
                        for (std::size_t q = 0; q < b.determinants.size(); ++q)
                            it->second[p * b.determinants.size() + q] = a.sign[p] * b.sign[q] * determinant_element(mo, a.determinants[p], b.determinants[q]);
                }
                const std::vector<double> &Ta = a.shells->spin.T, &Tb = b.shells->spin.T;
                const std::size_t fa = a.shells->spin.functions, fb = b.shells->spin.functions;
                double v = 0.0;
                for (std::size_t p = 0; p < a.determinants.size(); ++p) {
                    const double t = Ta[p * fa + functions[i].second];
                    if (t == 0.0) continue;
                    double w = 0.0;
                    for (std::size_t q = 0; q < b.determinants.size(); ++q) w += it->second[p * b.determinants.size() + q] * Tb[q * fb + functions[j].second];
                    v += t * w;
                }
                T(i, j) = T(j, i) = v;
            }
        const EigenResult e = symmetric_eigen(T);
        m.energies = e.values;
        m.vectors = e.vectors;
        if (blocks.count() > 64 && n > kLow && !m.complete) {
            m.energies.resize(kLow);
            m.vectors = Matrix(n, kLow);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < kLow; ++j) m.vectors(i, j) = e.vectors(i, j);
        }
    }
    return models;
}

// The vector of a representation in the CSFs of the representation of a smaller group that contains it.
std::vector<double> embedded(const CSFBasis& from, const std::vector<double>& c, const CSFBasis& to) {
    std::vector<double> v(to.size(), 0.0);
    for (const auto& a : from.data().shells)
        for (const auto& b : to.data().shells) {
            if (a.spin.open != b.spin.open) continue;
            const std::size_t k = static_cast<std::size_t>(a.spin.open), length = a.choices * a.spin.functions;
            for (std::size_t i = 0, j = 0; i < a.sets; ++i, ++j) {
                while (!std::equal(a.open.begin() + static_cast<std::ptrdiff_t>(i * k), a.open.begin() + static_cast<std::ptrdiff_t>((i + 1) * k), b.open.begin() + static_cast<std::ptrdiff_t>(j * k))) ++j;
                std::copy_n(c.begin() + static_cast<std::ptrdiff_t>(a.first + i * length), length, v.begin() + static_cast<std::ptrdiff_t>(b.first + j * length));
            }
        }
    return v;
}

// Memory besides the vectors of the iteration: MO integrals, one-spin operators, (ij|kl) in blocks, batches, two determinant
// vectors, the table of the determinants and the diagonal.
double fixed_csf_bytes(const std::vector<int>& orbitals, int n_basis, int na, int nb, double memory_limit_bytes, double determinants, double csfs) {
    const std::size_t h = orbitals.size();
    const int n = std::accumulate(orbitals.begin(), orbitals.end(), 0);
    double bytes = mo_transform_bytes(static_cast<std::size_t>(n_basis), static_cast<std::size_t>(n));
    const std::vector<double> A = strings_per_irrep(orbitals, na), B = strings_per_irrep(orbitals, nb);
    const LinkingStates link = linking_states(orbitals, na, nb);
    const std::vector<double> &K = link.alpha, &L = link.beta;
    double blocks = 0.0, columns = 0.0, largest = 0.0, Ls = 0.0, Ks = 0.0;
    for (std::size_t x = 0; x < h; ++x) {
        bytes += 8.0 * (A[x] * A[x] + (na == nb ? 0.0 : B[x] * B[x]));
        double pairs = 0.0;
        for (std::size_t g = 0; g < h; ++g) pairs += static_cast<double>(orbitals[g]) * orbitals[g ^ x];
        blocks += 8.0 * pairs * pairs;
        largest = std::max(largest, pairs);
        columns = std::max(columns, L[x]);
        Ks += K[x];
        Ls += L[x];
    }
    // tables of the strings: occupations, creation and annihilation operators
    const double steps = 12.0;
    bytes += 2.0 * steps * (Ks * (link.holes ? na + 1 : n - na + 1) + (na == nb ? 0.0 : Ls * (link.holes ? nb + 1 : n - nb + 1)));
    if (Ks * Ls > 1.0 && blocks <= std::min(1024.0 * 1024.0 * 1024.0, 0.5 * memory_limit_bytes)) bytes += blocks;
    if (Ks * Ls > 0.0) bytes += std::min(2.0 * std::max(32.0 * 1048576.0, 8.0 * largest * columns), 16.0 * largest * Ks * Ls);
    return bytes + (2.0 * 8.0 + 4.0) * determinants + 6.0 * 8.0 * csfs;
}

}  // namespace

std::vector<double> string_minors(const StringSpace& strings, const Matrix& U, int threads) {
    const std::size_t N = static_cast<std::size_t>(strings.electrons());
    std::vector<double> m(strings.size(), 1.0);
    for_ranges(threads, strings.size(), N * N * N, [&](std::size_t first, std::size_t last) {
        std::vector<double> M(N * N);
        for (std::size_t I = first; I < last; ++I) {
            for (std::size_t i = 0; i < N; ++i)
                for (std::size_t j = 0; j < N; ++j) M[i * N + j] = U(strings.occupation(I)[i], j);
            double det = 1.0;
            for (std::size_t c = 0; c < N && det != 0.0; ++c) {
                std::size_t p = c;
                for (std::size_t i = c + 1; i < N; ++i)
                    if (std::fabs(M[i * N + c]) > std::fabs(M[p * N + c])) p = i;
                if (M[p * N + c] == 0.0) {
                    det = 0.0;
                    break;
                }
                if (p != c) {
                    for (std::size_t j = 0; j < N; ++j) std::swap(M[p * N + j], M[c * N + j]);
                    det = -det;
                }
                det *= M[c * N + c];
                for (std::size_t i = c + 1; i < N; ++i) {
                    const double q = M[i * N + c] / M[c * N + c];
                    for (std::size_t j = c; j < N; ++j) M[i * N + j] -= q * M[c * N + j];
                }
            }
            m[I] = det;
        }
    });
    return m;
}

namespace {

// The part of the SCF determinant (occupied orbitals: `minors` of all strings, string_minors()) in the CSFs of a representation.
std::vector<double> scf_part(const CSFBasis& basis, const std::vector<double> (&minors)[2]) {
    if (minors[0].empty()) return {};
    const SymmetricStrings& S = basis.strings();
    std::vector<double> d(basis.determinants(), 0.0), c;
    for (int a = 0; a < S.order; ++a) {
        const auto &rows = S.full[0]->strings[static_cast<std::size_t>(a)], &cols = S.full[1]->strings[static_cast<std::size_t>(a ^ basis.irrep())];
        double* block = d.data() + S.block(basis.irrep(), a);
        for (std::size_t i = 0; i < rows.size(); ++i)
            for (std::size_t j = 0; j < cols.size(); ++j) block[i * cols.size() + j] = minors[0][rows[i]] * minors[1][cols[j]];
    }
    basis.from_determinants(d, c);
    return dot(c, c) > 1.0e-4 ? c : std::vector<double>();
}

}  // namespace

CSFResult run_fci_csf(const MOIntegrals& mo, const CSFSymmetry& symmetry, int na, int nb, double nuclear_repulsion, double scf_energy,
                      const Matrix* occupied, const FCIOptions& opt, const FCIProgress& progress) {
    const auto t0 = Clock::now();
    const int threads = resolve_threads(opt.threads), h = static_cast<int>(symmetry.names.size());
    report_progress(JobStage::FullCI);
    if (nb < 0 || na < nb || na + nb < 1 || na > mo.n) throw std::runtime_error("Full-CI: invalid number of electrons");
    if (symmetry.irrep.size() != static_cast<std::size_t>(mo.n)) throw std::invalid_argument("run_fci_csf: representations of the orbitals");
    std::vector<int> per_irrep(static_cast<std::size_t>(h), 0);
    for (int g : symmetry.irrep) ++per_irrep[static_cast<std::size_t>(g)];
    const CSFCounts counts = csf_counts(per_irrep, na, nb);
    const double limit_bytes = opt.memory_limit_mb * 1048576.0;
    const int n_basis = mo.n;

    CSFResult out;
    FCIResultGeneral& r = out.fci;
    r.csf_vectors = r.spin_adapted = true;
    r.orbitals = mo.n;
    r.alpha = na;
    r.beta = nb;
    r.spin = 0.5 * (na - nb);
    r.csfs = counts.all_csfs;
    r.residual_tol = opt.residual_tol;
    r.energy_tol = opt.energy_tol;
    for (int g = 0; g < h; ++g) {
        FCIRepresentation p;
        p.name = symmetry.names[static_cast<std::size_t>(g)];
        p.determinants = counts.determinants[static_cast<std::size_t>(g)];
        p.csfs = counts.csfs[static_cast<std::size_t>(g)];
        r.representations.push_back(p);
    }
    std::vector<int> wanted;
    for (int g = 0; g < h; ++g)
        if (r.representations[static_cast<std::size_t>(g)].csfs > 0.0 && (symmetry.chosen < 0 || symmetry.chosen == g)) wanted.push_back(g);
    if (wanted.empty()) throw std::runtime_error(no_state_text(symmetry.names[static_cast<std::size_t>(std::max(symmetry.chosen, 0))], na, nb));
    for (int g : wanted)
        if (r.representations[static_cast<std::size_t>(g)].determinants > kMaxFCIDeterminants) throw std::runtime_error("Full-CI: determinant space above the limit");

    const std::shared_ptr<const SymmetricStrings> strings = symmetric_strings(symmetry.irrep, h, na, nb);
    r.alpha_strings = strings->full[0]->space.size();
    r.beta_strings = strings->full[1]->space.size();
    r.determinants = r.alpha_strings * r.beta_strings;

    // Symmetry that the group does not contain (distant atoms, planes of single atoms ...): labels from the integrals, as in
    // ci.cpp. The integrals between the labels are left out during the search.
    std::vector<std::uint64_t> parity;
    double coupling = 0.0;
    for (double tol : {1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7, 1.0e-8, 1.0e-9}) {
        std::vector<std::uint64_t> label = orbital_parities(mo, tol, symmetry.irrep);
        // labels that only repeat the representations are of no use
        std::map<int, std::uint64_t> of_irrep;
        bool more = false;
        for (std::size_t p = 0; p < label.size() && !more; ++p) {
            const auto [it, isnew] = of_irrep.try_emplace(symmetry.irrep[p], label[p]);
            more = !isnew && it->second != label[p];
        }
        if (!more) break;
        const double violation = largest_violation(mo, label, symmetry.irrep);
        if (violation > tol / 30.0) continue;
        parity = std::move(label);
        coupling = violation;
        break;
    }
    std::shared_ptr<const SymmetricOperator> H = std::make_shared<SymmetricOperator>(strings, mo, 0, na == nb, threads, limit_bytes, parity);
    r.dense_integrals = H->dense();
    bool H_complete = parity.empty();
    auto hamiltonian = [&](bool complete) {
        if (H_complete != complete && !parity.empty()) {
            H.reset();
            H = std::make_shared<SymmetricOperator>(strings, mo, 0, na == nb, threads, limit_bytes, complete ? std::vector<std::uint64_t>{} : parity);
            H_complete = complete;
        }
        return H;
    };

    // the order of the representations: the lowest state in the model spaces first
    std::vector<double> lowest(static_cast<std::size_t>(h), kInfinity);
    if (wanted.size() > 1)
        for (int g : wanted) {
            const CSFBasis basis(strings, g, threads);
            const std::vector<double> diagonal = basis.diagonal(mo);
            const CSFBlocks blocks(basis, parity, coupling, threads);
            for (const ModelSpace& m : csf_model_spaces(basis, blocks, mo, diagonal))
                if (!m.energies.empty()) lowest[static_cast<std::size_t>(g)] = std::min(lowest[static_cast<std::size_t>(g)], m.energies[0]);
            check_cancelled();
        }
    std::stable_sort(wanted.begin(), wanted.end(), [&](int a, int b) { return lowest[static_cast<std::size_t>(a)] < lowest[static_cast<std::size_t>(b)] - kDegenerate; });

    struct Found {
        int irrep = 0;
        double energy = kInfinity, model = kInfinity;
        bool repeated = false, group = false;
        std::vector<double> c;
        FCIResultGeneral r;
    };
    std::vector<char> checked(static_cast<std::size_t>(h), 1);  // the search for several states ended (or was not needed)
    std::vector<Found> best;  // the lowest state and its partners in other representations
    std::vector<double> bound(static_cast<std::size_t>(h), kInfinity);  // no state of the representation lies below
    std::vector<double> minors[2];  // of the occupied SCF orbitals in all strings: the SCF determinant
    if (occupied)
        for (std::size_t s = 0; s < 2; ++s) minors[s] = string_minors(strings->full[s]->space, occupied[s], threads);
    const double known = symmetry.chosen < 0 ? opt.known_energy - nuclear_repulsion : kInfinity;
    // The search in one representation, compared with the lowest state so far. `group`: for several states at once.
    auto search = [&](int g, bool group) {
        const std::size_t ig = static_cast<std::size_t>(g);
        FCIRepresentation& line = r.representations[ig];
        const CSFBasis basis(strings, g, threads);
        const std::vector<double> diagonal = basis.diagonal(mo);
        const CSFBlocks blocks(basis, parity, coupling, threads);
        const std::vector<ModelSpace> models = csf_model_spaces(basis, blocks, mo, diagonal);
        const double fixed = fixed_csf_bytes(per_irrep, n_basis, na, nb, limit_bytes, line.determinants, line.csfs);
        Found f;
        f.irrep = g;
        f.group = group;
        FCIProgress named;
        if (progress)
            named = [&](const FCIIteration& it) {
                FCIIteration i = it;
                i.representation = line.name;
                progress(i);
            };
        SearchCeiling ceiling;
        if (!best.empty()) {
            ceiling.energy = best[0].energy;
            ceiling.model_energy = best[0].model;
        }
        auto matrix = std::make_unique<CSFHamiltonian>(basis, hamiltonian(false), diagonal, &r.products);
        SearchSpace<CSFHamiltonian> space;
        space.occupations = [&](const std::vector<double>& c) { return basis.occupations(c); };
        space.neglected = [&](const std::vector<double>& c) { return parity.empty() ? 0.0 : neglected_norm(mo, parity, basis.occupations(c)); };
        space.complete = [&] { return std::make_unique<CSFHamiltonian>(basis, hamiltonian(true), diagonal, &r.products); };
        space.scf = [&] { return scf_part(basis, minors); };
        space.open = na - nb;
        space.subspace = static_cast<std::size_t>(davidson_subspace(line.csfs, fixed, limit_bytes));
        space.group_subspace = group_subspace(line.csfs, fixed, limit_bytes);
        space.group = group;
        f.c = lowest_state(matrix, blocks, models, NoProjector(), space, nuclear_repulsion, opt, named, f.r, &ceiling);
        f.group = f.r.group_last > 0;
        line.searched = true;
        line.iterations = f.r.iterations;
        line.excluded = ceiling.excluded;
        line.converged = f.r.converged && !ceiling.excluded;
        line.residual = ceiling.residual_here;
        line.energy = (ceiling.excluded ? ceiling.energy_here : f.r.electronic_energy) + nuclear_repulsion;
        bound[ig] = ceiling.excluded ? std::max(ceiling.energy_here - 5.0 * ceiling.residual_here, ceiling.energy) : f.r.electronic_energy;
        if (f.group) checked[ig] = f.r.check_complete;
        if (ceiling.excluded) return true;
        f.energy = f.r.electronic_energy;
        f.model = ceiling.model_here;
        f.repeated = ceiling.repeated;
        if (!best.empty() && f.energy < best[0].energy - kDegenerate) best.clear();
        best.push_back(std::move(f));
        return best.back().r.converged;  // false: reported as not converged
    };
    // Ordinary molecules: one search per representation, which ends as soon as its model space and its residual exclude a lower state.
    // This does not hold if the lowest state has several broken bonds, or if a determinant of lower energy is known: then every
    // representation is searched for several states at once, from the first such state on, and those before it once more.
    std::vector<int> ordinary;  // searched without the group
    bool group = false, converged = true;
    for (std::size_t i = 0; i < wanted.size() && converged; ++i) {
        converged = search(wanted[i], group);
        if (group) continue;
        group = converged && several_broken_bonds(best[0].r.unpaired, na - nb);
        if (!group || !best.back().group || best.back().irrep != wanted[i]) ordinary.push_back(wanted[i]);
    }
    if (converged && !group && best[0].energy > known + kAboveKnown) group = true;
    for (std::size_t i = 0; group && i < ordinary.size() && converged; ++i) {
        const int g = ordinary[i];
        // a state of this representation that is already known is the ceiling of its own search
        std::vector<Found> own, others;
        for (Found& f : best) (f.irrep == g ? own : others).push_back(std::move(f));
        best = std::move(others);
        const Found before = own.empty() ? Found() : std::move(own[0]);
        converged = search(g, true);
        const bool again = !best.empty() && best.back().irrep == g;
        if (before.r.converged && (!again || !converged || best.back().energy > before.energy + kDegenerate)) {
            // the search for several states ended without the state that is known: this one stays
            if (again) best.pop_back();
            best.push_back(before);
            checked[static_cast<std::size_t>(g)] = false;
            converged = true;
        }
    }
    r.above_known = best.empty() ? 0.0 : std::max(0.0, best[0].energy - known);
    for (std::size_t g = 0; g < checked.size(); ++g) r.check_complete = r.check_complete && checked[g];
    // The state reported among degenerate ones: that of the reference determinant, else the first of the table; one that occurs
    // once in its representation before one that occurs more often (there the vector is an arbitrary mixture).
    std::size_t chosen = 0;
    auto rank = [&](const Found& f) { return std::make_tuple(!f.r.converged ? 0 : 1, f.repeated ? 1 : 0, f.irrep == symmetry.reference ? 0 : 1, f.irrep); };
    for (std::size_t i = 1; i < best.size(); ++i)
        if (rank(best[i]) < rank(best[chosen])) chosen = i;
    for (std::size_t i = 0; i < best.size(); ++i)
        if (i != chosen) r.representations[static_cast<std::size_t>(best[i].irrep)].degenerate = true;
    Found& state = best[chosen];
    r.converged = state.r.converged;
    r.iterations = state.r.iterations;
    r.history = state.r.history;
    r.symmetry_blocks = state.r.symmetry_blocks;
    r.search_first = state.r.search_first;
    r.search_last = state.r.search_last;
    r.unpaired = state.r.unpaired;
    r.group_first = state.r.group_first;
    r.group_last = state.r.group_last;
    r.group_states = state.r.group_states;
    r.electronic_energy = state.energy;
    r.representation = symmetry.names[static_cast<std::size_t>(state.irrep)];
    r.chosen = symmetry.chosen >= 0;
    r.other_symmetry = symmetry.reference >= 0 && state.irrep != symmetry.reference;

    out.state.strings = strings;
    out.state.names = symmetry.names;
    out.state.irrep = state.irrep;
    out.state.c = std::move(state.c);
    out.state.chosen = r.chosen;

    // A molecule that is symmetric only approximately: the integrals between the representations.
    if (!symmetry.exact.empty() && r.converged) {
        const CSFBasis basis(strings, state.irrep, threads);
        std::vector<std::uint64_t> label;
        for (int g : symmetry.irrep) label.push_back(static_cast<std::uint64_t>(g));
        const double v = neglected_norm(mo, label, basis.occupations(out.state.c));
        auto exact_irrep = [&](int g) { return symmetry.exact[static_cast<std::size_t>(g)]; };
        double gap = 0.5;  // to the lowest state that can mix
        for (int g = 0; g < h; ++g)
            if (g != state.irrep && exact_irrep(g) == exact_irrep(state.irrep)) gap = std::min(gap, bound[static_cast<std::size_t>(g)] - state.energy);
        r.neglected_energy = gap > 0.0 ? v * v / gap : kInfinity;
        const bool needed = symmetry.all_integrals ? v > 0.1 * opt.residual_tol : !(r.neglected_energy < 1.0e-10);
        std::vector<int> coarse;
        for (int g : symmetry.irrep) coarse.push_back(exact_irrep(g));
        const int order = static_cast<int>(symmetry.exact_names.size());
        if (needed) {
            H.reset();
            const std::shared_ptr<const SymmetricStrings> all = symmetric_strings(coarse, order, na, nb);
            std::vector<int> count(static_cast<std::size_t>(order), 0);
            for (int g : coarse) ++count[static_cast<std::size_t>(g)];
            state.c = std::move(out.state.c);
            // The representations of the smaller group: that of the state, and for derivatives those of partners of the same energy (the
            // components of a Pi state in a slightly bent molecule), of which the lowest one is kept.
            std::vector<int> targets{exact_irrep(state.irrep)};
            for (const Found& f : best)
                if (symmetry.all_integrals && std::find(targets.begin(), targets.end(), exact_irrep(f.irrep)) == targets.end())
                    targets.push_back(exact_irrep(f.irrep));
            for (std::size_t t = 0; t < targets.size() && r.converged; ++t) {
                const int target = targets[t];
                if (static_cast<double>(all->determinants(target)) > kMaxFCIDeterminants)
                    throw std::runtime_error("Full-CI: the geometry is only approximately symmetric, and the smaller group that holds exactly gives a determinant space above the limit");
                const CSFBasis larger(all, target, threads);
                const std::vector<double> diagonal = larger.diagonal(mo);
                const double fixed = fixed_csf_bytes(count, n_basis, na, nb, limit_bytes, static_cast<double>(larger.determinants()), static_cast<double>(larger.size()));
                const auto subspace = static_cast<std::size_t>(davidson_subspace(static_cast<double>(larger.size()), fixed, limit_bytes));
                const CSFHamiltonian full(larger, std::make_shared<SymmetricOperator>(all, mo, 0, na == nb, threads, limit_bytes), diagonal, &r.products);
                using Davidson = BlockDavidson<CSFHamiltonian, CSFBlocks, NoProjector>;
                const NoProjector projector;
                FCIProgress named;
                if (progress)
                    named = [&](const FCIIteration& it) {
                        FCIIteration i = it;
                        i.representation = symmetry.exact_names[static_cast<std::size_t>(target)] + " (all integrals)";
                        progress(i);
                    };
                Davidson::Search last;
                std::size_t first = best.size();
                for (std::size_t k = 0; k <= best.size(); ++k) {  // the state first; partners of the same energy can mix
                    const std::size_t i = k ? k - 1 : chosen;
                    if ((k && i == chosen) || exact_irrep(best[i].irrep) != target) continue;
                    std::vector<double> c = embedded(CSFBasis(strings, best[i].irrep, threads), best[i].c, larger);
                    if (first == best.size()) {
                        first = i;
                        last.start = std::move(c);
                    } else {
                        last.more.push_back(std::move(c));
                    }
                }
                // a state at a small distance `gap` mixes in with residual^2 / gap: below 1e-10 E_h
                last.tol = std::min(opt.residual_tol, std::max(1.0e-9, std::sqrt(1.0e-10 * std::max(gap, 0.0))));
                last.subspace = subspace;
                last.energy = best[first].energy;
                FCIResultGeneral other = best[first].r;  // the iterations of a partner count only if it is the lower one
                Davidson davidson(projector, opt, nuclear_repulsion, named, t ? other : r);
                const bool converged = davidson.run(full, CSFBlocks(1, larger.size(), threads), std::move(last));
                if (t && converged && !(davidson.energy(0) < r.electronic_energy - 1.0e-12)) continue;
                if (t) {
                    r.representations[static_cast<std::size_t>(best[chosen].irrep)].degenerate = true;
                    r.representations[static_cast<std::size_t>(best[first].irrep)].degenerate = false;
                    r.representation = symmetry.names[static_cast<std::size_t>(best[first].irrep)];
                    r.other_symmetry = symmetry.reference >= 0 && best[first].irrep != symmetry.reference;
                    r.iterations = other.iterations;
                    r.history = std::move(other.history);
                    r.symmetry_blocks = other.symmetry_blocks;
                    r.search_first = other.search_first;
                    r.search_last = other.search_last;
                    r.group_first = other.group_first;
                    r.group_last = other.group_last;
                    r.group_states = other.group_states;
                    chosen = first;
                }
                r.converged = converged;
                r.electronic_energy = davidson.energy(0);
                out.state.c = davidson.states();
                out.state.strings = all;
                out.state.names = symmetry.exact_names;
                out.state.irrep = target;
                r.exact_group = symmetry.exact_names[static_cast<std::size_t>(target)];
            }
        }
    }
    H.reset();
    r.total_energy = r.electronic_energy + nuclear_repulsion;
    r.correlation_energy = r.total_energy - scf_energy;
    out.state.electronic_energy = r.electronic_energy;
    r.s2 = r.spin * (r.spin + 1.0);
    {
        const double norm = std::sqrt(dot(out.state.c, out.state.c));
        for (double& v : out.state.c) v /= norm;
    }

    // ---- the state in determinants: the largest ones, and the weight of the SCF determinant
    {
        const SymmetricStrings& S = *out.state.strings;
        const CSFBasis basis(out.state.strings, out.state.irrep, threads);
        std::vector<double> d;
        basis.to_determinants(out.state.c, d);
        const StringBlocks &A = *S.full[0], &B = *S.full[1];
        std::vector<std::tuple<double, std::size_t, std::size_t, double>> top;  // -|C|, I_alpha, I_beta, C
        for (int a = 0; a < S.order; ++a) {
            const auto &rows = A.strings[static_cast<std::size_t>(a)], &cols = B.strings[static_cast<std::size_t>(a ^ out.state.irrep)];
            const double* block = d.data() + S.block(out.state.irrep, a);
            for (std::size_t i = 0; i < rows.size(); ++i)
                for (std::size_t j = 0; j < cols.size(); ++j) {
                    const double c = block[i * cols.size() + j];
                    if (top.size() == 10 && std::fabs(c) < -std::get<0>(top.back())) continue;
                    top.emplace_back(-std::fabs(c), rows[i], cols[j], c);
                    std::sort(top.begin(), top.end());
                    if (top.size() > 10) top.pop_back();
                }
        }
        // sign: the largest coefficient positive
        const double sign = !top.empty() && std::get<3>(top[0]) < 0.0 ? -1.0 : 1.0;
        for (double& v : out.state.c) v *= sign;
        for (const auto& [size, I, J, c] : top) {
            if (-size < 1.0e-12) break;
            FCIDeterminant t;
            t.coefficient = sign * c;
            for (int k = 0; k < na; ++k) {
                t.alpha.push_back(A.space.occupation(I)[k] + 1);
                if (A.space.occupation(I)[k] >= na) ++t.excitation;
            }
            for (int k = 0; k < nb; ++k) {
                t.beta.push_back(B.space.occupation(J)[k] + 1);
                if (B.space.occupation(J)[k] >= nb) ++t.excitation;
            }
            r.leading.push_back(std::move(t));
        }
        if (occupied) {
            // <SCF|Full-CI> = sum C(I, J) det U_alpha(I) det U_beta(J): the rows of the occupied orbitals of every string
            const std::vector<double> &ma = minors[0], &mb = minors[1];
            double overlap = 0.0;
            for (int a = 0; a < S.order; ++a) {
                const auto &rows = A.strings[static_cast<std::size_t>(a)], &cols = B.strings[static_cast<std::size_t>(a ^ out.state.irrep)];
                const double* block = d.data() + S.block(out.state.irrep, a);
                for (std::size_t i = 0; i < rows.size(); ++i) {
                    double v = 0.0;
                    for (std::size_t j = 0; j < cols.size(); ++j) v += block[i * cols.size() + j] * mb[cols[j]];
                    overlap += ma[rows[i]] * v;
                }
            }
            r.hf_weight = overlap * overlap;
        }
    }
    // ---- natural orbitals
    {
        const std::size_t n = static_cast<std::size_t>(mo.n);
        const CSFVector x = csf_vector(out.state);
        Matrix D[2];
        csf_one_particle_densities(out.state, x, x, threads, D);
        Matrix total(n, n);
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q) total(p, q) = D[0](p, q) + D[1](p, q);
        const EigenResult e = symmetric_eigen(total);
        r.natural_occupations.assign(e.values.rbegin(), e.values.rend());
        r.natural_orbitals = Matrix(n, n);
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t p = 0; p < n; ++p) r.natural_orbitals(p, k) = e.vectors(p, n - 1 - k);
    }
    r.ci_seconds = seconds_from(t0);
    return out;
}

CSFVector csf_vector(const CSFState& state) {
    CSFVector v;
    v.parts.emplace_back(state.irrep, state.c);
    return v;
}

// ------------------------------------------------------------------ estimate

std::string no_state_text(const std::string& irrep, int na, int nb) {
    return strprintf("Full-CI: no configuration state function of this spin (S = %g) in the representation %s: %d electrons in this basis set have no "
                     "such state.", 0.5 * (na - nb), irrep.c_str(), na + nb);
}

FCISize estimate_csf(const std::vector<int>& orbitals, const std::vector<std::string>& names, int N, int na, int nb, int threads,
                     double memory_limit_mb, double eri_pass_seconds, int irrep) {
    const int n = std::accumulate(orbitals.begin(), orbitals.end(), 0);
    // the electrons that do not fit into the orbitals, and the numbers of strings and determinants of the whole space
    FCISize s = estimate_fci(n, N, na, nb, threads, 1.0e300, eri_pass_seconds);
    if (na < 0 || nb < 0 || na + nb < 1 || na > n || nb > n) return s;
    s.feasible = true;
    s.reason.clear();
    const std::size_t h = orbitals.size();
    const CSFCounts c = csf_counts(orbitals, na, nb);
    s.csfs = c.all_csfs;
    std::size_t largest = 0;
    for (std::size_t g = 0; g < h; ++g) {
        FCIRepresentation p;
        p.name = names[g];
        p.determinants = c.determinants[g];
        p.csfs = c.csfs[g];
        s.representations.push_back(p);
        if (irrep < 0 ? c.determinants[g] > c.determinants[largest] : static_cast<int>(g) == irrep) largest = g;
    }
    s.largest = c.determinants[largest];
    const double t = std::max(1, threads), limit = memory_limit_mb * 1048576.0, nd = n, Nd = N;
    const double fixed = fixed_csf_bytes(orbitals, N, na, nb, limit, s.largest, c.csfs[largest]);
    const int sub = davidson_subspace(c.csfs[largest], fixed, limit);
    const double transform = mo_transform_bytes(static_cast<std::size_t>(N), static_cast<std::size_t>(n)) + t * 4.0 * 81.0 * Nd * Nd * 8.0;
    s.memory_bytes = std::max(transform, fixed + 2.0 * sub * 8.0 * c.csfs[largest]);
    // One product H c of a representation: matrix products (about 6 GFlop/s per thread) and the lists of the intermediates
    // (about 0.6e9 numbers per second and thread). About 14 products for the lowest state, 5 for each other representation.
    const std::vector<double> A = strings_per_irrep(orbitals, na), B = strings_per_irrep(orbitals, nb);
    const LinkingStates link = linking_states(orbitals, na, nb);
    const std::vector<double> &K = link.alpha, &L = link.beta;
    std::vector<double> pairs(h, 0.0);
    double blocks = 0.0, columns_all = 0.0;
    for (std::size_t x = 0; x < h; ++x) {
        for (std::size_t g = 0; g < h; ++g) pairs[x] += static_cast<double>(orbitals[g]) * orbitals[g ^ x];
        blocks += 8.0 * pairs[x] * pairs[x];
        columns_all += K[x];
    }
    double Ls = 0.0;
    for (double v : L) Ls += v;
    const bool dense = columns_all * Ls > 1.0 && blocks <= std::min(1024.0 * 1024.0 * 1024.0, 0.5 * limit);
    auto product_seconds = [&](std::size_t g) {
        double opposite = 0.0, same = 0.0, lists = 0.0;
        for (std::size_t x = 0; x < h; ++x) {
            double columns = 0.0;
            for (std::size_t a = 0; a < h; ++a) columns += K[a] * L[a ^ x ^ g];
            opposite += 2.0 * pairs[x] * (pairs[x] + 40.0) * columns;  // small matrices are multiplied more slowly
            lists += 2.0 * pairs[x] * columns;
            const double cols = B[x ^ g];
            same += 2.0 * A[x] * cols * (na == nb ? cols : cols + A[x]);
        }
        if (na == nb) {
            opposite *= 0.5;
            lists *= 0.5;
        }
        return (opposite / (dense ? 6.0e9 : 1.0e9) + same / 6.0e9 + lists / 0.6e9 + 4.0e-9 * c.determinants[g]) / t;
    };
    const double transform_flops = (0.5 * Nd * Nd + 0.5 * nd * nd) * 2.0 * (Nd * Nd * nd + Nd * nd * nd);
    s.seconds = 2.0 * eri_pass_seconds + transform_flops / (6.0e9 * t);
    for (std::size_t g = 0; g < h; ++g)
        if (irrep < 0 || static_cast<int>(g) == irrep) s.seconds += (g == largest ? 14.0 : 5.0) * product_seconds(g);

    const std::string where = h <= 1 ? "" : strprintf(irrep < 0 ? " in the largest representation (%s)" : " in the representation %s", names[largest].c_str());
    if (irrep >= 0 && !(c.csfs[largest] > 0.0)) {
        s.feasible = false;
        s.reason = no_state_text(names[largest], na, nb);
    } else if (!(s.largest <= kMaxFCIDeterminants)) {
        s.feasible = false;
        const std::string whole = estimate_fci(n, N, na, nb, threads, memory_limit_mb, eri_pass_seconds).reason;
        // the beginning of the text is that of the determinant code
        const std::size_t cut = whole.find("; one CI vector alone would need");
        s.reason = (cut == std::string::npos ? std::string("Full-CI is not possible here: too many determinants") : whole.substr(0, cut)) +
                   (h > 1 ? strprintf(", %s of them%s", count_text(s.largest).c_str(), where.c_str()) : std::string()) +
                   strprintf(". One vector of determinants alone would need %s. ΨLab's limit is %s determinants in one representation.",
                             estimate_memory_mb(8.0 * s.largest / 1048576.0).c_str(), count_text(kMaxFCIDeterminants).c_str());
    } else if (!(s.memory_bytes <= limit)) {
        s.feasible = false;
        s.reason = strprintf("Full-CI would need about %s of memory (%s determinants%s, %d orbitals), more than the limit of %s.",
                             estimate_memory_mb(s.memory_bytes / 1048576.0).c_str(), count_text(s.largest).c_str(), where.c_str(), n,
                             estimate_memory_mb(memory_limit_mb).c_str());
    }
    return s;
}

}  // namespace psilab
