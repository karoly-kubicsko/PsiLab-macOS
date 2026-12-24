// ΨLab 29.0: the string-based correlated methods (see string_methods.h).
#include "psilab/string_methods.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

#include "psilab/amplitude_diis.h"
#include "psilab/gto_integrals.h"
#include "psilab/helpers.h"
#include "psilab/job.h"
#include "psilab/string_vectors.h"

namespace psilab {

namespace {

using Clock = std::chrono::steady_clock;
using strings::Part;
using strings::StringIntegrals;
using strings::StringSpaces;
using strings::StringVector;

// Rates of one thread for the estimates (measured with the portable matrix products on x86-64)
constexpr double kFlopsPerSecond = 5.5e9, kProductsPerSecond = 1.4e9;

struct Family {
    enum Kind { CI, QCI, CC, MP } kind = CC;
    int n = 0;  // highest excitation, or the order of MPn
};

bool parse(const std::string& m, Family& f) {
    if (m.size() == 3 && m.compare(0, 2, "MP") == 0 && m[2] >= '2' && m[2] <= '6') {
        f.kind = Family::MP;
        f.n = m[2] - '0';
        return true;
    }
    static const char* rank[] = {"SD", "SDT", "SDTQ", "SDTQ5", "SDTQ56"};
    static const std::pair<const char*, Family::Kind> prefix[] = {{"QCI", Family::QCI}, {"CI", Family::CI}, {"CC", Family::CC}};
    for (const auto& p : prefix)
        for (int k = 0; k < 5; ++k)
            if (m == std::string(p.first) + rank[k]) {
                f.kind = p.second;
                f.n = k + 2;
                return true;
            }
    return false;
}

// MPn: highest rank of the amplitudes of every order 1 ... n - 1 (index 0: not used), as in so_methods.cpp
std::vector<int> mp_ranks(int n) {
    std::vector<int> top(static_cast<std::size_t>(n), 0);
    top[static_cast<std::size_t>(n - 1)] = 2;
    for (int j = n - 2; j >= 1; --j)
        top[static_cast<std::size_t>(j)] = std::min({j + 1, top[static_cast<std::size_t>(j + 1)] + 2, 4});
    return top;
}

// MPn: highest ranks of the intermediates. Y(m) = (e^(-T) V e^T)(m), C(m) = (e^T)(m), m = 0 ... n - 1
void mp_intermediates(int n, const std::vector<int>& top, std::vector<int>& y, std::vector<int>& c) {
    y.assign(static_cast<std::size_t>(n), 0);
    c.assign(static_cast<std::size_t>(n), 0);
    for (int m = n - 1; m >= 0; --m) {
        const std::size_t k = static_cast<std::size_t>(m);
        // the residual of order m + 1; the energy of order n needs rank 0 of Y(n - 1)
        y[k] = m + 1 <= n - 1 ? top[k + 1] : 0;
        for (int j = m + 1; j < n; ++j) y[k] = std::max(y[k], y[static_cast<std::size_t>(j)] - 1);
    }
    for (int m = n - 1; m >= 0; --m) {
        const std::size_t k = static_cast<std::size_t>(m);
        c[k] = y[k] + 2;                                                            // Y(m) = V C(m) - ...
        for (int j = m + 1; j < n; ++j) c[k] = std::max(c[k], c[static_cast<std::size_t>(j)] - 1);  // C(j) = ... T C(m)
        c[k] = std::min(c[k], 2 * m);
    }
}

// ---- operations on vectors with their derivatives ---------------------------------------------------------------

// Nodes in the order of their computation. For every node: value, tangent (first derivative along a direction of the
// inputs and of the Hamiltonian), adjoint (derivative of a scalar with respect to the node) and tangent of the adjoint.
class VectorGraph {
public:
    // Without spaces the graph is only a plan (for the estimates): nothing is allocated or computed.
    explicit VectorGraph(const StringSpaces* sp) : sp_(sp) {}

    int reference() {  // |0>
        const int k = node(Kind::Unit, 0, 0);
        if (sp_) n_[at(k)].value = StringVector(*sp_, 0, 0);
        if (sp_) n_[at(k)].value.set_scalar(1.0);
        n_[at(k)].valid = true;
        return k;
    }
    int input(int lo, int hi) {
        const int k = node(Kind::Input, lo, hi);
        if (sp_) n_[at(k)].value = StringVector(*sp_, lo, hi);
        n_[at(k)].valid = true;
        return k;
    }
    struct Product {
        double coef;
        int a, b;
    };
    // sum of vectors and of products of two excitation operators; the products are added into the same vector, so that
    // they need no memory of their own
    int sum(const std::vector<std::pair<double, int>>& terms, const std::vector<Product>& products, int lo, int hi) {
        const int k = node(Kind::Sum, lo, hi);
        n_[at(k)].terms = terms;
        n_[at(k)].products = products;
        return k;
    }
    int sum(const std::vector<std::pair<double, int>>& terms, int lo, int hi) { return sum(terms, {}, lo, hi); }
    int exponential(int t, int hi) {  // e^T|0>
        const int k = node(Kind::Exponential, 0, hi);
        n_[at(k)].a = t;
        return k;
    }
    int quotient(int c, int z, int hi) {  // R with C R = Z, C = e^T
        const int k = node(Kind::Quotient, 0, hi);
        n_[at(k)].a = c;
        n_[at(k)].b = z;
        return k;
    }
    int apply(Part part, int x, int lo, int hi) {  // part(H) x
        const int k = node(Kind::Apply, lo, hi);
        n_[at(k)].a = x;
        n_[at(k)].part = part;
        return k;
    }

    void set_hamiltonian(StringIntegrals H) { H_ = std::move(H); }
    const StringIntegrals& hamiltonian() const { return H_; }
    // the direction of the Hamiltonian for the tangents (nullptr: none)
    void set_perturbation(const StringIntegrals* Hx) {
        Hx_ = Hx;
        for (Node& n : n_) {
            n.tangent_valid = false;
            n.fixed = StringVector();
        }
    }

    StringVector& input_value(int k) {  // for changes; everything that depends on it is computed again
        invalidate(k, false);
        return n_[at(k)].value;
    }
    void set_tangent(int k, const StringVector& t) {
        invalidate(k, true);
        n_[at(k)].tangent = t;
        n_[at(k)].tangent_valid = true;
    }
    const StringVector& value(int k) const { return n_[at(k)].value; }
    const StringVector& tangent(int k) const { return n_[at(k)].tangent; }
    const StringVector& adjoint(int k) const { return n_[at(k)].adjoint; }
    const StringVector& adjoint_tangent(int k) const { return n_[at(k)].adjoint_tangent; }

    void forward(const std::vector<int>& outs) {
        const std::vector<bool> need = needed(outs, false);
        for (std::size_t k = 0; k < n_.size(); ++k) {
            if (!need[k] || n_[k].valid) continue;
            check_cancelled();
            compute(n_[k]);
            n_[k].valid = true;
        }
    }

    // tangents of the inputs that were not set are zero
    void forward_tangent(const std::vector<int>& outs) {
        const std::vector<bool> need = needed(outs, true);
        for (std::size_t k = 0; k < n_.size(); ++k) {
            if (!need[k] || n_[k].tangent_valid) continue;
            check_cancelled();
            compute_tangent(n_[k]);
            n_[k].tangent_valid = true;
        }
    }

    // Adjoints for the scalar sum over seeds <s|node>, for the nodes that depend on one of `targets` (all if empty);
    // with `second`, also their tangents (the seeds are constant). Values (and tangents) must be up to date.
    void reverse(const std::vector<std::pair<int, const StringVector*>>& seeds, const std::vector<int>& targets, bool second) {
        std::vector<bool> wanted(n_.size(), targets.empty());
        for (int t : targets) wanted[at(t)] = true;
        if (!targets.empty())
            for (std::size_t k = 0; k < n_.size(); ++k)
                for (int o : operands(n_[k]))
                    if (wanted[at(o)]) wanted[k] = true;
        for (Node& n : n_) n.adjoint = n.adjoint_tangent = n.solution = n.solution_tangent = StringVector();
        for (const auto& s : seeds)
            if (wanted[at(s.first)]) add_adjoint(s.first, *s.second, 1.0);
        for (std::size_t k = n_.size(); k-- > 0;) {
            Node& n = n_[k];
            if (!wanted[k] || (!n.adjoint.allocated() && !n.adjoint_tangent.allocated())) continue;
            check_cancelled();
            back(n, wanted, second);
            // only the adjoints of the inputs and of H x (for the densities) are used later
            if (n.kind != Kind::Input && n.kind != Kind::Apply) n.adjoint = n.adjoint_tangent = n.solution = n.solution_tangent = StringVector();
        }
    }

    // d<adjoints|...>/dH after reverse(); `second`: its tangent
    void density(SODensities& d, bool second) const {
        strings::StringDensity D(*sp_);
        for (const Node& n : n_) {
            if (n.kind != Kind::Apply) continue;
            if (!second) {
                if (n.adjoint.allocated()) D.add(n.part, n.adjoint, value(n.a));
            } else {
                if (n.adjoint_tangent.allocated()) D.add(n.part, n.adjoint_tangent, value(n.a));
                if (n.adjoint.allocated() && has_tangent(n.a)) D.add(n.part, n.adjoint, tangent(n.a));
            }
        }
        if (!second) D.add_reference(1.0);
        D.collect(d);
    }
    void drop_adjoints() {
        for (Node& n : n_) n.adjoint = n.adjoint_tangent = n.solution = n.solution_tangent = StringVector();
    }

    // Lengths of the vectors and work of one pass over the graph, for the estimates.
    struct Work {
        double all = 0.0, inputs = 0.0, longest_input = 0.0, applied = 0.0;  // numbers: all nodes, inputs, H x
        double longest = 0.0, longest_applied = 0.0, quotients = 0.0;
        double flops = 0.0;       // of the matrix products in H x
        double operations = 0.0;  // multiplications and additions of the products of vectors
        double density_flops = 0.0;
    };
    Work work(const int nocc[2], const int nvir[2], bool closed) const {
        Work w;
        for (const Node& n : n_) {
            const double length = strings::vector_length(nocc, nvir, n.lo, n.hi);
            w.all += length;
            w.longest = std::max(w.longest, length);
            auto product = [&](int x, int lo, int hi) {
                return strings::product_operations(nocc, nvir, std::max(1, n_[at(x)].lo), n_[at(x)].hi, lo, hi, closed);
            };
            switch (n.kind) {
                case Kind::Unit: break;
                case Kind::Sum:
                    for (const Product& p : n.products) w.operations += product(p.a, n.lo, n.hi);
                    break;
                case Kind::Input:
                    w.inputs += length;
                    w.longest_input = std::max(w.longest_input, length);
                    break;
                case Kind::Exponential: w.operations += product(n.a, 1, n.hi); break;
                case Kind::Quotient:
                    w.operations += product(n.a, 1, n.hi);
                    w.quotients += length;
                    break;
                case Kind::Apply: {
                    const Node& x = n_[at(n.a)];
                    w.applied += length;
                    w.longest_applied = std::max(w.longest_applied, length);
                    if (n.part == Part::Fock) break;
                    const double f = strings::apply_flops(nocc, nvir, x.lo, x.hi, n.lo, n.hi, closed);
                    // the raising and lowering parts use the blocks oo x vv of the integrals only
                    const double o = nocc[0], v = nvir[0], all = (o + v) * (o + v);
                    const double part = n.part == Part::Lowering || n.part == Part::Raising ? std::max(0.01, o * o * v * v / (all * all)) : 1.0;
                    w.flops += part * f;
                    break;
                }
            }
        }
        return w;
    }

private:
    enum class Kind { Unit, Input, Sum, Exponential, Quotient, Apply };
    struct Node {
        Kind kind = Kind::Input;
        int lo = 0, hi = 0, a = -1, b = -1;
        Part part = Part::Full;
        std::vector<std::pair<double, int>> terms;
        std::vector<Product> products;
        bool valid = false, tangent_valid = false;
        StringVector value, tangent, adjoint, adjoint_tangent;
        StringVector fixed;                       // Apply: Hx x, the same for every tangent of x
        StringVector solution, solution_tangent;  // Quotient: (C^-1)+ adjoint, and its tangent
    };
    static std::size_t at(int k) { return static_cast<std::size_t>(k); }
    int node(Kind kind, int lo, int hi) {
        Node n;
        n.kind = kind;
        n.lo = lo;
        n.hi = hi;
        n_.push_back(std::move(n));
        return static_cast<int>(n_.size()) - 1;
    }
    static std::vector<int> operands(const Node& n) {
        std::vector<int> o;
        if (n.a >= 0) o.push_back(n.a);
        if (n.b >= 0) o.push_back(n.b);
        for (const auto& t : n.terms) o.push_back(t.second);
        for (const Product& p : n.products) {
            o.push_back(p.a);
            o.push_back(p.b);
        }
        return o;
    }
    void invalidate(int k, bool only_tangents) {
        std::vector<bool> bad(n_.size(), false);
        bad[at(k)] = true;
        for (std::size_t j = at(k) + 1; j < n_.size(); ++j)
            for (int o : operands(n_[j]))
                if (bad[at(o)]) bad[j] = true;
        for (std::size_t j = 0; j < n_.size(); ++j) {
            if (!bad[j]) continue;
            n_[j].tangent_valid = false;
            if (only_tangents) continue;
            if (static_cast<int>(j) != k) n_[j].valid = false;
            n_[j].fixed = StringVector();
        }
    }
    std::vector<bool> needed(const std::vector<int>& outs, bool tangents) const {
        std::vector<bool> need(n_.size(), false);
        for (int o : outs) need[at(o)] = true;
        for (std::size_t k = n_.size(); k-- > 0;) {
            if (!need[k] || (tangents ? n_[k].tangent_valid : n_[k].valid)) continue;
            for (int o : operands(n_[k])) need[at(o)] = true;
        }
        return need;
    }
    bool has_tangent(int k) const { return n_[at(k)].tangent.allocated(); }

    static double one(int, int) { return 1.0; }
    static strings::RankWeight constant(double f) {
        return [f](int, int) { return f; };
    }

    // R(k) = Z(k) - sum_(j > 0) C(j) R(k - j), in place
    static void divide(StringVector& r, const StringVector& c) {
        for (int k = std::max(1, r.lo()); k <= r.hi(); ++k)
            strings::add_product(r, c, r, [](int, int x) { return x ? -1.0 : 0.0; }, k, k);
    }
    // the transpose: W(k) = X(k) - sum_(j > 0) C(j)+ W(k + j), in place
    static void divide_transposed(StringVector& w, const StringVector& c) {
        for (int k = w.hi() - 1; k >= 0; --k)
            strings::add_contraction(w, c, w, [](int z, int x) { return z > x ? -1.0 : 0.0; }, k, k);
    }

    void compute(Node& n) {
        StringVector& y = n.value;
        if (!y.allocated()) y = StringVector(*sp_, n.lo, n.hi);
        else y.zero();
        switch (n.kind) {
            case Kind::Unit:
            case Kind::Input: break;
            case Kind::Sum:
                for (const auto& t : n.terms) y.add(t.first, value(t.second));
                for (const Product& p : n.products) strings::add_product(y, value(p.a), value(p.b), constant(p.coef), n.lo, n.hi);
                break;
            case Kind::Exponential:
                y.set_scalar(1.0);
                for (int k = 1; k <= y.hi(); ++k)
                    strings::add_product(y, value(n.a), y, [](int z, int x) { return static_cast<double>(x) / z; }, k, k);
                break;
            case Kind::Quotient:
                y.add(1.0, value(n.b));
                divide(y, value(n.a));
                break;
            case Kind::Apply: strings::add_apply(y, n.part, H_, value(n.a)); break;
        }
    }

    void compute_tangent(Node& n) {
        StringVector& y = n.tangent;
        if (n.kind == Kind::Unit) return;
        if (n.kind == Kind::Input) {
            if (!y.allocated()) y = StringVector(*sp_, n.lo, n.hi);
            return;
        }
        if (!y.allocated()) y = StringVector(*sp_, n.lo, n.hi);
        else y.zero();
        switch (n.kind) {
            case Kind::Unit:
            case Kind::Input: break;
            case Kind::Sum:
                for (const auto& t : n.terms)
                    if (has_tangent(t.second)) y.add(t.first, tangent(t.second));
                for (const Product& p : n.products) {
                    if (has_tangent(p.a)) strings::add_product(y, tangent(p.a), value(p.b), constant(p.coef), n.lo, n.hi);
                    if (has_tangent(p.b)) strings::add_product(y, value(p.a), tangent(p.b), constant(p.coef), n.lo, n.hi);
                }
                break;
            case Kind::Exponential:  // T' e^T
                if (has_tangent(n.a)) strings::add_product(y, tangent(n.a), n.value, one, 1, n.hi);
                break;
            case Kind::Quotient:  // C R' = Z' - C' R
                if (has_tangent(n.b)) y.add(1.0, tangent(n.b));
                if (has_tangent(n.a))
                    strings::add_product(y, tangent(n.a), n.value, [](int, int) { return -1.0; }, 0, n.hi);
                divide(y, value(n.a));
                break;
            case Kind::Apply:
                if (has_tangent(n.a)) strings::add_apply(y, n.part, H_, tangent(n.a));
                if (Hx_) {
                    if (!n.fixed.allocated()) {
                        n.fixed = StringVector(*sp_, n.lo, n.hi);
                        strings::add_apply(n.fixed, n.part, *Hx_, value(n.a));
                    }
                    y.add(1.0, n.fixed);
                }
                break;
        }
    }

    StringVector& adjoint_of(int k, bool second) {
        Node& n = n_[at(k)];
        StringVector& a = second ? n.adjoint_tangent : n.adjoint;
        if (!a.allocated()) a = StringVector(*sp_, n.lo, n.hi);
        return a;
    }
    void add_adjoint(int k, const StringVector& x, double f, bool second = false) { adjoint_of(k, second).add(f, x); }

    void back(Node& n, const std::vector<bool>& wanted, bool second) {
        const bool A = n.a >= 0 && wanted[at(n.a)], B = n.b >= 0 && wanted[at(n.b)];
        const StringVector &z = n.adjoint, &zt = n.adjoint_tangent;
        const bool Z = z.allocated(), T = second && zt.allocated();
        switch (n.kind) {
            case Kind::Unit:
            case Kind::Input: break;
            case Kind::Sum:
                for (const auto& t : n.terms) {
                    if (!wanted[at(t.second)]) continue;
                    if (Z) add_adjoint(t.second, z, t.first);
                    if (T) add_adjoint(t.second, zt, t.first, true);
                }
                for (const Product& p : n.products) {
                    const auto w = constant(p.coef);
                    auto side = [&](int to, int other) {
                        if (!wanted[at(to)]) return;
                        const int lo = n_[at(to)].lo, hi = n_[at(to)].hi;
                        if (Z) strings::add_contraction(adjoint_of(to, false), value(other), z, w, lo, hi);
                        if (T) strings::add_contraction(adjoint_of(to, true), value(other), zt, w, lo, hi);
                        if (second && Z && has_tangent(other)) strings::add_contraction(adjoint_of(to, true), tangent(other), z, w, lo, hi);
                    };
                    side(p.a, p.b);
                    side(p.b, p.a);
                }
                break;
            case Kind::Exponential: {  // d e^T = dT e^T
                if (!A) break;
                const int lo = n_[at(n.a)].lo, hi = n_[at(n.a)].hi;
                if (Z) strings::add_contraction(adjoint_of(n.a, false), n.value, z, one, lo, hi);
                if (T) strings::add_contraction(adjoint_of(n.a, true), n.value, zt, one, lo, hi);
                if (second && Z && has_tangent(n.a)) strings::add_contraction(adjoint_of(n.a, true), n.tangent, z, one, lo, hi);
                break;
            }
            case Kind::Quotient: {  // C dR = dZ - dC R; w = (C^-1)+ z
                const auto minus = [](int, int) { return -1.0; };
                if (Z) {
                    n.solution = z;
                    divide_transposed(n.solution, value(n.a));
                }
                if (second) {  // C+ w' = z' - C'+ w
                    n.solution_tangent = T ? zt : StringVector(*sp_, n.lo, n.hi);
                    if (Z && has_tangent(n.a))
                        strings::add_contraction(n.solution_tangent, tangent(n.a), n.solution, minus, 0, n.hi);
                    divide_transposed(n.solution_tangent, value(n.a));
                }
                if (B) {
                    if (Z) add_adjoint(n.b, n.solution, 1.0);
                    if (second) add_adjoint(n.b, n.solution_tangent, 1.0, true);
                }
                if (A) {
                    if (Z) strings::add_contraction(adjoint_of(n.a, false), n.value, n.solution, minus, 0, n.hi);
                    if (second) {
                        strings::add_contraction(adjoint_of(n.a, true), n.value, n.solution_tangent, minus, 0, n.hi);
                        if (Z && n.tangent.allocated())
                            strings::add_contraction(adjoint_of(n.a, true), n.tangent, n.solution, minus, 0, n.hi);
                    }
                }
                break;
            }
            case Kind::Apply:
                if (!A) break;
                if (Z) strings::add_apply(adjoint_of(n.a, false), strings::transposed(n.part), H_, z);
                if (T) strings::add_apply(adjoint_of(n.a, true), strings::transposed(n.part), H_, zt);
                break;
        }
    }

    const StringSpaces* sp_;
    StringIntegrals H_;
    const StringIntegrals* Hx_ = nullptr;
    std::vector<Node> n_;
};

}  // namespace

// ---- a method -------------------------------------------------------------------------------------------------------

class StringMethodState {
public:
    // One set of equations: the amplitudes of ranks 1 ... top (all of them, or those of one order of MPn).
    struct Stage {
        int input = -1, residual = -1, top = 0;
        std::string prefix, suffix, label;
        StringVector lambda;
    };
    Family family;
    std::string method, reference;
    std::unique_ptr<StringSpaces> sp;
    std::unique_ptr<VectorGraph> g;
    std::vector<Stage> stages;
    int max_rank = 0;                        // of the determinants
    std::vector<int> energy;                 // nodes; the energy is the sum of their components of rank 0
    std::vector<std::string> energy_labels;
    std::vector<std::size_t> energy_stage;   // the stage that completes the term
    std::vector<double> denominator[2];      // per spin: orbital-energy sums of the strings of all levels
    std::vector<std::size_t> level_offset[2];
    double shift = 0.0;                      // CI: the correlation energy
    bool lambda_done = false;
    int nocc[2] = {0, 0}, nvir[2] = {0, 0};
};

namespace {

using State = StringMethodState;

void build_cluster(State& s) {
    VectorGraph& g = *s.g;
    const int n = s.family.n, top = std::min(n, s.max_rank);
    State::Stage st;
    st.top = n;
    st.prefix = s.family.kind == Family::CI ? "C" : "T";
    st.label = "amplitudes";
    st.input = g.input(1, top);
    const int t = st.input;
    int e = -1;
    if (s.family.kind == Family::CC) {
        const int c = g.exponential(t, n + 2);
        const int z = g.apply(Part::Full, c, 0, n);
        st.residual = e = g.quotient(c, z, n);
    } else if (s.family.kind == Family::CI) {
        const int one = g.reference();
        const int v = g.sum({{1.0, one}, {1.0, t}}, 0, n);
        const int z = g.apply(Part::Full, v, 0, n);
        e = g.sum({{1.0, z}}, 0, 0);
        st.residual = g.sum({{1.0, z}}, {{-1.0, e, t}}, 1, n);
    } else {
        const int one = g.reference();
        const int y = g.apply(Part::Full, t, 0, n);
        const int h0 = g.apply(Part::Full, one, 1, 2);
        const int t2 = g.sum({{1.0, t}}, 2, 2);
        // quadratic terms: T1 T2, T2^2 / 2, T2 T3, ... T2 Tn
        const int q = g.sum({}, {{1.0, t2, g.sum({{1.0, t}, {-0.5, t2}}, 1, n)}}, 3, n + 2);
        const int w = g.apply(Part::Lowering, q, 1, n);
        const int u = g.apply(Part::Lowering, t, 0, std::max(0, n - 2));
        std::vector<VectorGraph::Product> r = {{-1.0, t, h0}, {-1.0, g.sum({{1.0, u}}, 0, 0), t}};
        if (n > 2) r.push_back({-1.0, t2, g.sum({{1.0, u}}, 1, n - 2)});
        st.residual = g.sum({{1.0, y}, {1.0, h0}, {1.0, w}}, r, 1, n);
        e = g.sum({{1.0, y}}, 0, 0);
    }
    s.stages.push_back(std::move(st));
    s.energy.push_back(e);
    s.energy_labels.push_back(s.family.kind == Family::CI ? "E_c (CI correlation)" : "correlation");
    s.energy_stage.push_back(0);
}

void build_mp(State& s) {
    VectorGraph& g = *s.g;
    const int n = s.family.n;
    const std::vector<int> top = mp_ranks(n);
    std::vector<int> ytop, ctop;
    mp_intermediates(n, top, ytop, ctop);
    std::vector<int> T(static_cast<std::size_t>(n), -1), C(static_cast<std::size_t>(n), -1), Y(static_cast<std::size_t>(n), -1);
    C[0] = g.reference();
    Y[0] = g.apply(Part::Fluctuation, C[0], 0, ytop[0]);
    for (int m = 1; m < n; ++m) {
        const std::size_t k = static_cast<std::size_t>(m);
        State::Stage st;
        st.top = top[k];
        st.prefix = "T";
        st.suffix = "(" + std::to_string(m) + ")";
        st.label = "MP order " + std::to_string(m) + " amplitudes";
        st.input = T[k] = g.input(1, top[k]);
        st.residual = g.sum({{1.0, g.apply(Part::Fock, T[k], 1, top[k])}, {1.0, Y[k - 1]}}, 1, top[k]);
        s.stages.push_back(std::move(st));
        std::vector<VectorGraph::Product> c, y;
        for (int j = 1; j <= m; ++j) c.push_back({static_cast<double>(j) / m, T[static_cast<std::size_t>(j)], C[static_cast<std::size_t>(m - j)]});
        C[k] = g.sum({}, c, 1, ctop[k]);
        if (ytop[k] > 0)
            for (int j = 1; j <= m; ++j) y.push_back({-1.0, C[static_cast<std::size_t>(j)], Y[static_cast<std::size_t>(m - j)]});
        Y[k] = g.sum({{1.0, g.apply(Part::Fluctuation, C[k], 0, ytop[k])}}, y, 0, ytop[k]);
        s.energy.push_back(Y[k]);
        s.energy_labels.push_back("E(" + std::to_string(m + 1) + ")");
        s.energy_stage.push_back(static_cast<std::size_t>(m - 1));
    }
}

void build_denominators(State& s, const StringIntegrals& H) {
    const strings::SpinStrings* S[2] = {&s.sp->a, &s.sp->b};
    for (int k = 0; k < 2; ++k) {
        const std::size_t N = static_cast<std::size_t>(S[k]->occupied());
        for (int a = 0; a <= S[k]->levels(); ++a) {
            s.level_offset[k].push_back(s.denominator[k].size());
            for (std::size_t h = 0; h < S[k]->holes.count(a); ++h)
                for (std::size_t p = 0; p < S[k]->parts.count(a); ++p) {
                    double d = 0.0;
                    for (int x = 0; x < a; ++x) {
                        const std::size_t i = S[k]->holes.elements(a, h)[x], v = N + S[k]->parts.elements(a, p)[x];
                        d += H.f[k](v, v) - H.f[k](i, i);
                    }
                    s.denominator[k].push_back(d);
                }
        }
    }
}

// step = -r / (D - shift); returns the largest element, infinity if one is not finite
double jacobi_step(const State& s, const StringVector& r, StringVector& step) {
    double largest = 0.0;
    bool finite = true;
    for (int a = 0; a <= s.sp->a.levels(); ++a)
        for (int b = 0; b <= s.sp->b.levels(); ++b) {
            if (!step.has(a, b)) continue;
            const std::size_t m = s.sp->a.size(a), n = s.sp->b.size(b);
            const double *da = s.denominator[0].data() + s.level_offset[0][static_cast<std::size_t>(a)],
                         *db = s.denominator[1].data() + s.level_offset[1][static_cast<std::size_t>(b)];
            const double* x = r.block(a, b);
            double* y = step.block(a, b);
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t j = 0; j < n; ++j) {
                    double d = da[i] + db[j] - s.shift;
                    if (std::fabs(d) < 1.0e-8) d = d < 0 ? -1.0e-8 : 1.0e-8;
                    const double v = -x[i * n + j] / d;
                    y[i * n + j] = v;
                    largest = std::max(largest, std::fabs(v));
                    finite = finite && std::isfinite(v);
                }
        }
    return finite ? largest : std::numeric_limits<double>::infinity();
}

int diis_vectors(const SOOptions& opt, std::size_t length) {
    return std::min(opt.diis_size, static_cast<int>(std::min(1000.0, 0.25 * opt.memory_mb * 1048576.0 / (16.0 * std::max(1.0, static_cast<double>(length))))));
}

// x += step with DIIS
void update(StringVector& x, const StringVector& step, Diis& diis, int size) {
    x.add(1.0, step);
    if (size >= 2) x.data() = diis.extrapolate(x.data(), step.data());
}

// Highest excitation rank in any vector of the method.
int highest_rank(const Family& f) {
    if (f.kind == Family::CI) return f.n;
    if (f.kind != Family::MP) return f.n + 2;
    std::vector<int> y, c;
    const std::vector<int> top = mp_ranks(f.n);
    mp_intermediates(f.n, top, y, c);
    return std::max({2, *std::max_element(c.begin(), c.end()), *std::max_element(top.begin(), top.end())});
}

void build(State& s) {
    s.max_rank = std::min(highest_rank(s.family), std::min(s.nocc[0], s.nvir[0]) + std::min(s.nocc[1], s.nvir[1]));
    s.g = std::make_unique<VectorGraph>(s.sp.get());
    if (s.family.kind == Family::MP) build_mp(s);
    else build_cluster(s);
}

double energy_of(const State& s, std::size_t stage) {
    double e = s.g->hamiltonian().reference;
    for (std::size_t k = 0; k < s.energy.size(); ++k)
        if (s.energy_stage[k] <= stage) e += s.g->value(s.energy[k]).scalar();
    return e;
}

std::vector<int> all_nodes(const State& s) {
    std::vector<int> outs = s.energy;
    for (const State::Stage& st : s.stages) outs.push_back(st.residual);
    return outs;
}

}  // namespace

bool string_method(const std::string& m) {
    Family f;
    return parse(m, f);
}

int string_method_max_rank(const std::string& m) {
    Family f;
    if (!parse(m, f)) return 0;
    if (f.kind != Family::MP) return f.n;
    const std::vector<int> top = mp_ranks(f.n);
    return *std::max_element(top.begin(), top.end());
}

StringSize estimate_string_method(const std::string& method, const int nocc[2], const int nvir[2], bool closed) {
    StringSize z;
    State s;
    if (!parse(method, s.family)) return z;
    for (int k = 0; k < 2; ++k) {
        s.nocc[k] = nocc[k];
        s.nvir[k] = std::max(0, nvir[k]);
    }
    build(s);
    const VectorGraph::Work w = s.g->work(s.nocc, s.nvir, closed);
    z.amplitudes = w.inputs;
    z.determinants = strings::vector_length(s.nocc, s.nvir, 0, highest_rank(s.family));
    // tables of the strings: the links of opposite_spin() and the subsets
    double tables = 0.0;
    for (int k = 0; k < 2; ++k) {
        const int A = std::min({s.nocc[k], s.nvir[k], highest_rank(s.family)});
        const double n = s.nocc[k] + s.nvir[k];
        const int one[2] = {s.nocc[k], 0}, none[2] = {s.nvir[k], 0};
        // the strings with one electron less: as many as strings of level c - 1 with c holes instead of c - 1
        for (int c = 1; c <= std::min(s.nocc[k], A + 1); ++c) {
            const double states = strings::vector_length(one, none, c - 1, c - 1) * (s.nocc[k] - c + 1) / c;
            tables += 32.0 * states * (c <= A ? s.nvir[k] + 1 : c);  // vectors of links, up to twice their size
        }
        tables += 2.0e5 * n;
    }
    const double integrals = strings::string_integral_bytes(s.nocc, s.nvir, closed);
    double full = 0.0;  // the density arrays of SODensities
    {
        const double a = s.nocc[0] + s.nvir[0], b = s.nocc[1] + s.nvir[1];
        full = 8.0 * (a * a * a * a + b * b * b * b + a * a * b * b);
    }
    // DIIS vectors, step and buffers; H x works with a copy of the result (closed shells), or with transposed copies of x
    // and of the result (open shells); in the derivatives H acts from the shorter to the longer vector as well
    const double solver = 8.0 * 17.0 * w.longest_input + 1.3e8;
    const double copies = 8.0 * (closed ? w.longest_applied : w.longest + w.longest_applied);
    const double copies_back = 8.0 * (closed ? w.longest : w.longest + w.longest_applied);
    z.memory_bytes[0] = 8.0 * w.all + solver + copies + tables + integrals;
    z.memory_bytes[1] = 8.0 * (2.0 * w.all + 2.0 * w.inputs + w.quotients) + solver + copies_back + 1.0e8 + tables + 2.0 * integrals + 2.0 * full;
    z.memory_bytes[2] = 8.0 * (4.0 * w.all + w.applied + 2.0 * w.quotients + 2.0 * w.inputs) + solver + copies_back + 1.0e8 + tables + 3.0 * integrals + 2.0 * full;
    // Work on one thread, from measured times (portable matrix products, x86-64): seconds of one pass over the graph
    const double pass = w.flops / kFlopsPerSecond + w.operations / kProductsPerSecond + 8.0 * w.all / 4.0e9;
    const double density = w.flops / kFlopsPerSecond;
    if (s.family.kind == Family::MP) {
        // every order once; multipliers: a reverse pass per order; response: products twice, then the second-order pass
        const double orders = static_cast<double>(s.stages.size());
        z.seconds[0] = pass;
        z.seconds[1] = (orders + 1.0) * pass + density;
        z.seconds[2] = 8.0 * pass + 2.0 * density;
    } else {
        const double iterations = 17.0;
        z.seconds[0] = iterations * pass;
        z.seconds[1] = (s.family.kind == Family::CI ? 4.0 : 21.0) * pass + density;
        z.seconds[2] = 20.0 * pass + 2.0 * density;
    }
    return z;
}

SOResult run_string_method(const std::string& method, const SpatialHamiltonian& H, const std::string& reference,
                           const SOOptions& opt, const SOProgress& progress) {
    const auto t0 = Clock::now();
    auto state = std::make_shared<StringMethodState>();
    State& s = *state;
    if (!parse(method, s.family)) throw std::invalid_argument("no string-based method " + method);
    s.method = method;
    s.reference = reference;
    for (int k = 0; k < 2; ++k) {
        s.nocc[k] = H.nocc[k];
        s.nvir[k] = H.n[k] - H.nocc[k];
    }
    if (s.nocc[0] + s.nocc[1] == 0) throw std::runtime_error(method + " needs electrons");
    report_progress(JobStage::Transformation);
    const bool closed = H.restricted && reference == "RHF" && H.nocc[0] == H.nocc[1];
    s.sp = std::make_unique<StringSpaces>(s.nocc, s.nvir, highest_rank(s.family), closed, resolve_threads(opt.threads));
    build(s);
    s.g->set_hamiltonian(strings::string_integrals(*s.sp, H.h, [&H](int a, int b, std::size_t p, std::size_t q, std::size_t r, std::size_t x) {
        return H.g(a, b, p, q, r, x);
    }));
    build_denominators(s, s.g->hamiltonian());

    SOResult res;
    res.method = method;
    res.reference = reference;
    const double vnn = H.nuclear_repulsion;
    res.reference_energy = s.g->hamiltonian().reference + vnn;
    report_progress(JobStage::CoupledCluster);
    res.converged = true;
    for (std::size_t stage = 0; stage < s.stages.size(); ++stage) {
        State::Stage& st = s.stages[stage];
        std::vector<int> outs = {st.residual};
        for (std::size_t k = 0; k < s.energy.size(); ++k)
            if (s.energy_stage[k] == stage && (s.family.kind != Family::MP)) outs.push_back(s.energy[k]);
        const std::size_t length = s.g->value(st.input).size();
        const int size = diis_vectors(opt, length);
        Diis diis(size, true);
        StringVector step(*s.sp, 1, st.top);
        double before = 0.0;
        bool converged = false;
        for (int it = 1; it <= opt.max_iter; ++it) {
            check_cancelled();
            s.g->forward(outs);
            // MPn: the energy of the order that the stage completes is computed once, after the stage
            const double e = s.family.kind == Family::MP ? (stage ? energy_of(s, stage - 1) : s.g->hamiltonian().reference) + vnn
                                                         : energy_of(s, stage) + vnn;
            if (s.family.kind == Family::CI) s.shift = e - vnn - s.g->hamiltonian().reference;
            const double largest = jacobi_step(s, s.g->value(st.residual), step);
            SOIteration rec;
            rec.iteration = it;
            rec.energy = e;
            rec.delta_e = it == 1 ? 0.0 : e - before;
            rec.residual = largest;
            rec.stage = st.label;
            converged = largest < opt.amplitude_tol && (it > 1 || largest == 0.0) && (it == 1 || std::fabs(e - before) < opt.energy_tol);
            if (s.family.kind == Family::MP && converged) {
                s.g->forward({s.energy[stage]});
                rec.energy = energy_of(s, stage) + vnn;
                rec.delta_e = rec.energy - e;
            }
            res.history.push_back(rec);
            res.iterations += 1;
            report_progress(JobStage::CoupledCluster, it, rec.energy, largest);
            if (progress) progress(rec);
            if (converged || !std::isfinite(largest)) break;
            before = e;
            update(s.g->input_value(st.input), step, diis, size);
        }
        if (!converged) res.converged = false;
    }
    s.g->forward(s.energy);
    res.total_energy = energy_of(s, s.stages.size()) + vnn;
    res.correlation_energy = res.total_energy - res.reference_energy;
    for (std::size_t k = 0; k < s.energy.size(); ++k) res.terms.push_back({s.energy_labels[k], s.g->value(s.energy[k]).scalar()});
    for (const State::Stage& st : s.stages)
        for (int r = 1; r <= st.top; ++r) {
            SOAmplitudeInfo a;
            a.name = st.prefix + std::to_string(r) + st.suffix;
            a.rank = r;
            a.norm = s.g->value(st.input).rank_norm(r);
            a.count = strings::vector_length(s.nocc, s.nvir, r, r);
            res.amplitudes.push_back(a);
            if (r == 1 && &st == &s.stages.front()) res.t1_diagnostic = a.norm / std::sqrt(static_cast<double>(s.nocc[0] + s.nocc[1]));
        }
    res.seconds = seconds_since(t0);
    res.strings = state;
    res.string_based = true;
    return res;
}

CCResult string_coupled_cluster(const SOResult& r, const SOOptions& opt) {
    if (!r.strings || r.strings->family.kind != Family::CC || !r.strings->sp->symmetric)
        throw std::logic_error("string_coupled_cluster: not a closed-shell coupled-cluster result");
    const State& s = *r.strings;
    const strings::SpinStrings& S = s.sp->a;
    const int o = s.nocc[0];
    CCResult c;
    c.method = r.method;
    c.engine = "spin-orbital, string-based";
    c.converged = r.converged;
    c.iterations = r.iterations;
    c.occupied = o;
    c.virtuals = s.nvir[0];
    c.reference_energy = r.reference_energy;
    c.correlation_energy = r.correlation_energy;
    c.cc_energy = c.total_energy = r.total_energy;
    c.amplitude_counts.push_back(0.0);
    c.rank_norms.push_back(0.0);
    for (const SOAmplitudeInfo& a : r.amplitudes) {
        c.amplitude_counts.push_back(a.count);
        c.rank_norms.push_back(a.norm);
    }
    c.t1_diagnostic = c.rank_norms.size() > 1 ? c.rank_norms[1] / std::sqrt(4.0 * o) : 0.0;  // spatial amplitudes, as in cc.h
    for (const SOIteration& it : r.history) c.history.push_back({it.iteration, it.energy, it.energy - r.reference_energy, it.delta_e, it.residual});
    c.amplitude_tol = opt.amplitude_tol;
    c.energy_tol = opt.energy_tol;
    c.cc_seconds = r.seconds;
    // The twelve largest amplitudes, one of each set that differs in the spins only (as run_cc_spin_orbital()): at most 36
    // spin arrangements share the spatial orbitals of a quadruple excitation.
    struct Candidate {
        double value;
        int a, b;
        std::size_t I, J;
    };
    const auto larger = [](const Candidate& x, const Candidate& y) { return std::fabs(x.value) > std::fabs(y.value); };
    std::vector<Candidate> top;
    const std::size_t keep = 1000;
    const StringVector& t = s.g->value(s.stages[0].input);
    for (int a = 0; a <= S.levels(); ++a)
        for (int b = 0; b <= a; ++b) {
            if (!t.has(a, b)) continue;
            const double* x = t.block(a, b);
            const std::size_t m = S.size(a), n = S.size(b);
            for (std::size_t I = 0; I < m; ++I)
                for (std::size_t J = 0; J < n; ++J) {
                    const double v = x[I * n + J];
                    if (std::fabs(v) <= 1e-6 || (top.size() == keep && std::fabs(v) <= std::fabs(top.front().value))) continue;
                    if (top.size() == keep) {
                        std::pop_heap(top.begin(), top.end(), larger);
                        top.pop_back();
                    }
                    top.push_back({v, a, b, I, J});
                    std::push_heap(top.begin(), top.end(), larger);
                }
        }
    std::stable_sort(top.begin(), top.end(), larger);
    std::vector<std::string> seen;
    for (const Candidate& x : top) {
        if (c.leading.size() >= 12) break;
        CCAmplitude amplitude;
        amplitude.value = x.value;
        amplitude.rank = x.a + x.b;
        for (int spin = 0; spin < 2; ++spin) {
            const int level = spin ? x.b : x.a;
            const std::size_t string = spin ? x.J : x.I, np = S.parts.count(level);
            for (int k = 0; k < level; ++k) {
                amplitude.occupied.push_back(S.holes.elements(level, string / np)[k] + 1);
                amplitude.virtuals.push_back(o + S.parts.elements(level, string % np)[k] + 1);
                amplitude.spins.push_back(spin ? 'b' : 'a');
            }
        }
        std::vector<int> pattern = amplitude.occupied, particles = amplitude.virtuals;
        std::sort(pattern.begin(), pattern.end());
        std::sort(particles.begin(), particles.end());
        std::string key = std::to_string(amplitude.rank) + ":";
        for (int k : pattern) key += std::to_string(k) + ",";
        for (int k : particles) key += std::to_string(k) + ",";
        key += strprintf("%.8f", std::fabs(x.value));
        if (std::find(seen.begin(), seen.end(), key) != seen.end()) continue;
        seen.push_back(key);
        c.leading.push_back(amplitude);
    }
    return c;
}

// ---- multipliers and densities -----------------------------------------------------------------------------------------

namespace {

// L = E + sum over the stages <lambda|R>
std::vector<std::pair<int, const StringVector*>> lagrangian(const State& s, const StringVector& one, bool energy, std::size_t from, std::size_t to) {
    std::vector<std::pair<int, const StringVector*>> seeds;
    if (energy)
        for (int e : s.energy) seeds.emplace_back(e, &one);
    for (std::size_t k = from; k < to; ++k) seeds.emplace_back(s.stages[k].residual, &s.stages[k].lambda);
    return seeds;
}

StringVector unit(const State& s) {
    StringVector one(*s.sp, 0, 0);
    one.set_scalar(1.0);
    return one;
}

}  // namespace

SODensities string_densities(SOResult& result, const SOOptions& opt, const SOProgress& progress) {
    State& s = *result.strings;
    VectorGraph& g = *s.g;
    g.forward(all_nodes(s));
    const StringVector one = unit(s);
    SODensities d;
    d.lambda_converged = true;
    report_progress(JobStage::Lambda);
    for (std::size_t stage = s.stages.size(); stage-- > 0;) {
        State::Stage& st = s.stages[stage];
        const StringVector& t = g.value(st.input);
        st.lambda = StringVector(*s.sp, 1, st.top);
        // first guess: CI: the solution itself, c / <v|v>; QCI and CC: the amplitudes
        if (s.family.kind == Family::CI) st.lambda.add(1.0 / (1.0 + t.dot(t)), t);
        else if (s.family.kind != Family::MP) st.lambda.add(1.0, t);
        // the constant part: the energy and the later stages
        g.reverse(lagrangian(s, one, true, stage + 1, s.stages.size()), {st.input}, false);
        const StringVector base = g.adjoint(st.input).allocated() ? g.adjoint(st.input) : StringVector(*s.sp, 1, st.top);
        const int size = diis_vectors(opt, st.lambda.size());
        Diis diis(size, true);
        StringVector step(*s.sp, 1, st.top);
        bool converged = false;
        double worst = 0.0;
        for (int it = 1; it <= opt.max_iter; ++it) {
            check_cancelled();
            g.reverse(lagrangian(s, one, false, stage, stage + 1), {st.input}, false);
            StringVector r = g.adjoint(st.input);
            r.add(1.0, base);
            worst = jacobi_step(s, r, step);
            SOIteration rec;
            rec.iteration = it;
            rec.residual = worst;
            rec.stage = "Lambda";
            report_progress(JobStage::Lambda, it, 0.0, worst);
            if (progress) progress(rec);
            d.lambda_iterations += 1;
            if (worst < opt.amplitude_tol && it > 1) {
                converged = true;
                break;
            }
            if (!std::isfinite(worst)) break;
            update(st.lambda, step, diis, size);
        }
        d.lambda_residual = std::max(d.lambda_residual, worst);
        if (!converged) d.lambda_converged = false;
    }
    s.lambda_done = true;
    g.reverse(lagrangian(s, one, true, 0, s.stages.size()), {}, false);
    g.density(d, false);
    g.drop_adjoints();
    d.energy = energy_of(s, s.stages.size());
    return d;
}

SOSecondOrder string_second_order(SOResult& result, const std::vector<HamiltonianDerivative>& pert, const SOOptions& opt,
                                  const SOProgress& progress) {
    State& s = *result.strings;
    if (!s.lambda_done) throw std::logic_error("string_second_order: the Lambda equations have not been solved");
    VectorGraph& g = *s.g;
    g.forward(all_nodes(s));
    const StringVector one = unit(s);
    const std::size_t np = pert.size(), ns = s.stages.size();
    SOSecondOrder out;
    out.dD.resize(np);
    out.pair = Matrix(np, np);
    std::vector<std::vector<StringVector>> tx(np), ltt(np);
    report_progress(JobStage::Hessian, 3);
    for (std::size_t x = 0; x < np; ++x) {
        const StringIntegrals Hx = strings::string_integrals(*s.sp, pert[x].h, pert[x].g);
        g.set_perturbation(&Hx);
        for (const State::Stage& st : s.stages) g.set_tangent(st.input, StringVector(*s.sp, 1, st.top));
        for (std::size_t stage = 0; stage < ns; ++stage) {
            const State::Stage& st = s.stages[stage];
            StringVector t(*s.sp, 1, st.top), step(*s.sp, 1, st.top);
            const int size = diis_vectors(opt, t.size());
            Diis diis(size, true);
            bool converged = false;
            double worst = 0.0;
            for (int it = 1; it <= opt.max_iter; ++it) {
                check_cancelled();
                g.forward_tangent({st.residual});
                worst = jacobi_step(s, g.tangent(st.residual), step);
                ++out.iterations;
                SOIteration rec;
                rec.iteration = it;
                rec.residual = worst;
                rec.stage = "amplitude response " + std::to_string(x + 1) + " of " + std::to_string(np);
                report_progress(JobStage::Hessian, static_cast<int>(x + 1), 0.0, worst);
                if (progress) progress(rec);
                if (worst < opt.amplitude_tol && it > 1) {
                    converged = true;
                    break;
                }
                if (!std::isfinite(worst)) break;
                update(t, step, diis, size);
                g.set_tangent(st.input, t);
            }
            out.residual = std::max(out.residual, worst);
            if (!converged) out.converged = false;
            tx[x].push_back(std::move(t));
        }
        // the amplitude response alone: dD[t^x] and L_tt t^x
        g.set_perturbation(nullptr);
        for (std::size_t k = 0; k < ns; ++k) g.set_tangent(s.stages[k].input, tx[x][k]);
        g.forward_tangent(all_nodes(s));
        g.reverse(lagrangian(s, one, true, 0, ns), {}, true);
        g.density(out.dD[x], true);
        for (std::size_t k = 0; k < ns; ++k) {
            const StringVector& a = g.adjoint_tangent(s.stages[k].input);
            ltt[x].push_back(a.allocated() ? a : StringVector(*s.sp, 1, s.stages[k].top));
        }
        g.drop_adjoints();
    }
    for (std::size_t x = 0; x < np; ++x)
        for (std::size_t y = 0; y < np; ++y)
            for (std::size_t k = 0; k < ns; ++k) out.pair(x, y) += tx[y][k].dot(ltt[x][k]);
    for (std::size_t x = 0; x < np; ++x)
        for (std::size_t y = 0; y < x; ++y) out.pair(x, y) = out.pair(y, x) = 0.5 * (out.pair(x, y) + out.pair(y, x));
    return out;
}

}  // namespace psilab
