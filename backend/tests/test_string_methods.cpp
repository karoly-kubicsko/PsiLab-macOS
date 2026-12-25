// ΨLab 29.0: tests of the string-based methods (string_vectors.h, string_methods.h), of the choice between them and
// the spin-orbital engine (method_choice.h), of all their derivatives, and of the Hessian from energies (hessian.h).
// Groups of psilab_so_tests: "strings" (all of these) and "strings-long" (CTest label long).
//  - the operations on random vectors: transpose of the product, <x|H|y> from H y and from the densities, the parts
//    of H, closed-shell and general kernels, 1 and 3 threads;
//  - energies, Moller-Plesset orders and norms of the amplitudes of every rank against the determinant-space references
//    of reference/so_brute_force.py (string_reference.json): MP2 ... MP6, CI-n, QCI-n, CC-n for n = 2 ... 6, RHF, UHF,
//    ROHF; CI-n = CC-n = Full-CI for 5 and 6 electrons;
//  - energies, components, norms, densities and second-order responses against the spin-orbital engine;
//  - size consistency at 100 Å;
//  - analytic gradients and Hessians of the new methods against finite differences;
//  - the Hessian from energies against the analytic one;
//  - equations that converge slowly (stretched H2, singlet atoms), where linearly dependent residuals stopped the DIIS;
//  - the choice of the code, the notes and refusals; cancellation; every job type;
//  - the estimates of memory and time against the memory (all allocations of this program are counted) and the time used.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <map>
#include <new>
#include <random>
#include <set>

#include "psilab/constants.h"
#include "psilab/gradient.h"
#include "psilab/helpers.h"
#include "psilab/hessian.h"
#include "psilab/job.h"
#include "psilab/method_choice.h"
#include "psilab/psilab_api.h"
#include "psilab/string_methods.h"
#include "psilab/amplitude_diis.h"
#include "psilab/string_vectors.h"
#include "so_test_helpers.h"

#include <thread>

// ---- memory in use, counted by the global operator new of this program (portable, unlike the resident memory) --------
// The sanitizers have their own operator new; with them the memory is not counted.
#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
#define PSILAB_COUNT_MEMORY 0
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer)
#define PSILAB_COUNT_MEMORY 0
#endif
#endif
#ifndef PSILAB_COUNT_MEMORY
#define PSILAB_COUNT_MEMORY 1
#endif

static std::atomic<std::size_t> g_bytes{0}, g_peak{0};

#if PSILAB_COUNT_MEMORY
static constexpr std::size_t kHeader = 16;  // keeps the alignment of malloc

// not inlined: otherwise GCC sees the shifted pointer and warns about it
__attribute__((noinline)) void* operator new(std::size_t n) {
    char* p = static_cast<char*>(std::malloc(n + kHeader));
    if (!p) throw std::bad_alloc();
    *reinterpret_cast<std::size_t*>(p) = n;
    const std::size_t now = g_bytes.fetch_add(n) + n;
    std::size_t peak = g_peak.load();
    while (now > peak && !g_peak.compare_exchange_weak(peak, now)) {
    }
    return p + kHeader;
}
__attribute__((noinline)) void operator delete(void* q) noexcept {
    if (!q) return;
    char* p = static_cast<char*>(q) - kHeader;
    g_bytes.fetch_sub(*reinterpret_cast<std::size_t*>(p));
    std::free(p);
}
__attribute__((noinline)) void operator delete(void* q, std::size_t) noexcept { operator delete(q); }
#endif

namespace {

using namespace psilab::strings;

void check(const std::string& name, bool ok) {
    ++g_checks;
    if (!ok) ++g_failures;
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", name.c_str());
}

bool contains(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

using Clock = std::chrono::steady_clock;
double seconds_of(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

// ---- operations ---------------------------------------------------------------------------------------------------

// Symmetric in p <-> q, r <-> s; (pq|rs) of one spin also in pq <-> rs
double model_integral(int a, int b, std::size_t p, std::size_t q, std::size_t r, std::size_t s) {
    auto pair = [](int spin, std::size_t x, std::size_t y) {
        const double u = static_cast<double>(std::min(x, y)), v = static_cast<double>(std::max(x, y));
        return std::cos(1.3 * u + 0.7 * v * v + 0.4 * spin) + 0.2 * u;
    };
    return pair(a, p, q) * pair(b, r, s);
}

void test_operations() {
    std::printf("-- operations on vectors of determinants\n");
    std::mt19937 rng(29);
    std::normal_distribution<double> normal;
    struct Case {
        int occ[2], vir[2];
        bool closed;
    };
    for (const Case& c : {Case{{3, 2}, {3, 4}, false}, Case{{3, 3}, {3, 3}, true}, Case{{2, 0}, {3, 4}, false}, Case{{4, 1}, {2, 5}, false}}) {
        const std::string label = strprintf("%d+%d electrons, %d+%d virtual%s: ", c.occ[0], c.occ[1], c.vir[0], c.vir[1], c.closed ? ", closed shell" : "");
        const StringSpaces sp(c.occ, c.vir, 6, c.closed, 3), one(c.occ, c.vir, 6, c.closed, 1), general(c.occ, c.vir, 6, false, 2);
        const int top = sp.max_rank();
        auto random = [&](int lo, int hi) {
            StringVector v(sp, lo, hi);
            for (double& x : v.data()) x = normal(rng);
            if (c.closed) v.mirror();
            return v;
        };
        auto in = [&](const StringSpaces& other, const StringVector& v) {
            StringVector u(other, v.lo(), v.hi());
            u.data() = v.data();
            return u;
        };
        auto difference = [](const StringVector& x, const StringVector& y) {
            double d = 0.0;
            for (std::size_t i = 0; i < x.size(); ++i) d = std::max(d, std::fabs(x.data()[i] - y.data()[i]));
            return d;
        };
        Matrix h[2];
        for (int s = 0; s < 2; ++s) {
            const std::size_t n = static_cast<std::size_t>(c.occ[s] + c.vir[s]);
            h[s] = Matrix(n, n);
            for (std::size_t p = 0; p < n; ++p)
                for (std::size_t q = 0; q < n; ++q) h[s](p, q) = std::sin(0.9 * static_cast<double>((p + 1) * (q + 1)) + (c.closed ? 0 : s));
        }
        const bool closed = c.closed;
        const IntegralFunction g = [closed](int a, int b, std::size_t p, std::size_t q, std::size_t r, std::size_t s) {
            return closed ? model_integral(0, 0, p, q, r, s) : model_integral(a, b, p, q, r, s);
        };
        const StringIntegrals I = string_integrals(sp, h, g), I1 = string_integrals(one, h, g), IG = string_integrals(general, h, g);
        const auto unit = [](int, int) { return 1.0; };
        // <z|x y> = <y+ z|x>
        double worst = 0.0, threads = 0.0, kernels = 0.0;
        for (int lo = 0; lo <= std::min(2, top); ++lo)
            for (int hi = std::max(lo, 1); hi <= top; ++hi) {
                const StringVector x = random(lo, hi), y = random(0, top), z = random(0, top);
                StringVector p(sp, 0, top), q(sp, lo, hi);
                add_product(p, x, y, unit, 0, top);
                add_contraction(q, y, z, unit, lo, hi);
                worst = std::max(worst, std::fabs(p.dot(z) - q.dot(x)) / (1.0 + std::fabs(p.dot(z))));
                StringVector p1(one, 0, top), pg(general, 0, top), qg(general, lo, hi);
                add_product(p1, in(one, x), in(one, y), unit, 0, top);
                threads = std::max(threads, difference(p, p1));
                add_product(pg, in(general, x), in(general, y), unit, 0, top);
                add_contraction(qg, in(general, y), in(general, z), unit, lo, hi);
                kernels = std::max({kernels, difference(p, pg), difference(q, qg)});
            }
        check_small(label + "<z|x y> - <y+ z|x>", worst, 1e-12);
        // H and its parts
        double energy = 0.0, parts = 0.0;
        for (const Part part : {Part::Full, Part::Fock, Part::Fluctuation, Part::Lowering, Part::Raising})
            for (int xhi = 1; xhi <= top; ++xhi)
                for (int yhi = 1; yhi <= top; ++yhi) {
                    const StringVector x = random(xhi / 2, xhi), y = random(0, yhi);
                    StringVector hx(sp, 0, yhi), h1(one, 0, yhi), hg(general, 0, yhi), ty(sp, xhi / 2, xhi);
                    add_apply(hx, part, I, x);
                    add_apply(h1, part, I1, in(one, x));
                    add_apply(hg, part, IG, in(general, x));
                    threads = std::max(threads, difference(hx, h1));
                    kernels = std::max(kernels, difference(hx, hg));
                    add_apply(ty, transposed(part), I, y);
                    const double e = hx.dot(y);
                    parts = std::max(parts, std::fabs(e - ty.dot(x)) / (1.0 + std::fabs(e)));
                    if (xhi + yhi < top && xhi != yhi) continue;  // the densities of some combinations
                    StringDensity D(sp);
                    D.add(part, y, x);
                    SODensities d;
                    D.collect(d);
                    double t = 0.0;
                    for (int s = 0; s < 2; ++s)
                        for (std::size_t a = 0; a < d.D[s].rows(); ++a)
                            for (std::size_t b = 0; b < d.D[s].cols(); ++b) t += d.D[s](a, b) * h[s](a, b);
                    const std::size_t na = static_cast<std::size_t>(d.n[0]), nb = static_cast<std::size_t>(d.n[1]);
                    auto contract = [&](const std::vector<double>& G, std::size_t n, std::size_t m, int s1, int s2) {
                        for (std::size_t a = 0; a < n; ++a)
                            for (std::size_t b = 0; b < n; ++b)
                                for (std::size_t r = 0; r < m; ++r)
                                    for (std::size_t s = 0; s < m; ++s) t += G[((a * n + b) * m + r) * m + s] * g(s1, s2, a, b, r, s);
                    };
                    contract(d.Gaa, na, na, 0, 0);
                    contract(d.Gbb, nb, nb, 1, 1);
                    contract(d.Gab, na, nb, 0, 1);
                    energy = std::max(energy, std::fabs(t - e) / (1.0 + std::fabs(e)));
                }
        check_small(label + "<y|H x> - <H+ y|x>, every part of H", parts, 1e-12);
        check_small(label + "<y|H|x> - Tr(D h) - Tr(G g), every part of H", energy, 1e-11);
        {
            const StringVector x = random(0, top);
            StringVector full(sp, 0, top), sum(sp, 0, top);
            add_apply(full, Part::Full, I, x);
            add_apply(sum, Part::Fock, I, x);
            add_apply(sum, Part::Fluctuation, I, x);
            check_small(label + "H = H0 + V", difference(full, sum), 1e-11);
            double low = 0.0;
            for (int r = 2; r <= top; ++r) {
                StringVector xr(sp, r, r), a(sp, r - 2, r - 2), b(sp, r - 2, r - 2);
                xr.add(1.0, x);
                add_apply(a, Part::Full, I, xr);
                add_apply(b, Part::Lowering, I, xr);
                low = std::max(low, difference(a, b));
            }
            check_small(label + "the lowering part of H", low, 1e-11);
        }
        check(label + "the same bits with 1 and 3 threads", threads == 0.0);
        if (c.closed) check_small(label + "closed-shell kernels - general kernels", kernels, 1e-11);
    }
}

// ---- references ------------------------------------------------------------------------------------------------------

// Tolerances: E 1e-10 E_h (the plan of 29.0); norms 1e-8 (first order in the amplitudes, which converge to 1e-11).
void test_references() {
    std::printf("-- energies and amplitudes against the determinant-space references (string_reference.json)\n");
    const json data = json::parse(read_file(std::string(PSILAB_TEST_DATA_DIR) + "/string_reference.json"));
    std::set<std::string> seen;
    double worst = 0.0;
    for (const auto& c : data["cases"]) {
        const std::string name = c["name"], ref = c["reference"], label = name + " " + ref + " ";
        Molecule mol = molecule_from(c["atoms"], c["charge"].get<int>());
        const BasisSet b = build_basis(mol, basis_name(c["basis_file"].get<std::string>()), "");
        Reference r;
        build_reference(r, mol, b, ref, c["multiplicity"].get<int>(), nullptr);
        check_near(label + "SCF", r.scf.total_energy, c["scf"].get<double>(), 1e-9);
        const double full = c["energies"]["Full-CI"].get<double>();
        const int electrons = c["electrons"].get<int>();
        for (auto it = c["energies"].begin(); it != c["energies"].end(); ++it) {
            const std::string m = it.key();
            if (m == "Full-CI") continue;
            const SOResult x = run_string_method(m, r.H, ref, tight());
            check_near(label + m, x.total_energy, it.value().get<double>(), 1e-10);
            worst = std::max(worst, std::fabs(x.total_energy - it.value().get<double>()));
            if (!x.converged) check(label + m + " converged", false);
            seen.insert(m);
            if (m == "MP6") {
                double d = 0.0;
                for (const auto& t : x.terms) d = std::max(d, std::fabs(t.value - c["mp_orders"][t.label].get<double>()));
                check_small(label + "MP orders E(2) ... E(6)", d, 1e-10);
            }
            if (c["amplitude_norms"].contains(m)) {
                double d = 0.0;
                const auto& norms = c["amplitude_norms"][m];
                for (std::size_t k = 0; k < norms.size(); ++k) d = std::max(d, std::fabs(x.amplitudes[k].norm - norms[k].get<double>()));
                check_small(label + m + ": norms of the amplitudes of every rank", d, 1e-8);
            }
            const std::string family = m.substr(0, 2), excitations = m.substr(2);
            const int n = excitations == "SDTQ56" ? 6 : (excitations == "SDTQ5" ? 5 : 0);
            if ((family == "CI" || family == "CC") && n >= electrons)
                check_near(label + m + " = Full-CI", x.total_energy, full, 1e-10);
            if (m.rfind("QCISDTQ5", 0) == 0) std::printf("info %s%s - Full-CI %+.3e E_h (QCI is not exact)\n", label.c_str(), m.c_str(), x.total_energy - full);
        }
    }
    std::printf("info largest deviation from a reference energy %.1e E_h\n", worst);
    check("all 20 methods are compared", seen.size() == 20);
}

// ---- the spin-orbital engine --------------------------------------------------------------------------------------------

// (pq|rs) symmetrised in p <-> q, r <-> s and, for one spin, pq <-> rs, minus its exchange counterpart (the same-spin
// density is defined up to the antisymmetry of the integrals)
double density_difference(const SODensities& a, const SODensities& b) {
    double worst = 0.0;
    auto at = [](std::size_t n, std::size_t m, std::size_t p, std::size_t q, std::size_t r, std::size_t s) { return ((p * n + q) * m + r) * m + s; };
    auto symmetrised = [&](const std::vector<double>& G, std::size_t n, std::size_t m, bool same) {
        std::vector<double> S(G.size());
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q)
                for (std::size_t r = 0; r < m; ++r)
                    for (std::size_t s = 0; s < m; ++s) {
                        double v = G[at(n, m, p, q, r, s)] + G[at(n, m, q, p, r, s)] + G[at(n, m, p, q, s, r)] + G[at(n, m, q, p, s, r)];
                        if (same) v = 0.5 * (v + G[at(n, m, r, s, p, q)] + G[at(n, m, s, r, p, q)] + G[at(n, m, r, s, q, p)] + G[at(n, m, s, r, q, p)]);
                        S[at(n, m, p, q, r, s)] = 0.25 * v;
                    }
        return S;
    };
    for (int k = 0; k < 2; ++k) {
        const std::size_t n = static_cast<std::size_t>(a.n[k]);
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q) worst = std::max(worst, 0.5 * std::fabs(a.D[k](p, q) + a.D[k](q, p) - b.D[k](p, q) - b.D[k](q, p)));
        const std::vector<double> A = symmetrised(k ? a.Gbb : a.Gaa, n, n, true), B = symmetrised(k ? b.Gbb : b.Gaa, n, n, true);
        for (std::size_t p = 0; p < n; ++p)
            for (std::size_t q = 0; q < n; ++q)
                for (std::size_t r = 0; r < n; ++r)
                    for (std::size_t s = 0; s < n; ++s)
                        worst = std::max(worst, std::fabs(A[at(n, n, p, q, r, s)] - A[at(n, n, p, s, r, q)] - B[at(n, n, p, q, r, s)] + B[at(n, n, p, s, r, q)]));
    }
    const std::size_t n = static_cast<std::size_t>(a.n[0]), m = static_cast<std::size_t>(a.n[1]);
    const std::vector<double> A = symmetrised(a.Gab, n, m, false), B = symmetrised(b.Gab, n, m, false);
    for (std::size_t i = 0; i < A.size(); ++i) worst = std::max(worst, std::fabs(A[i] - B[i]));
    return worst;
}

// The densities and responses of the methods with quadruples take the spin-orbital engine about 2 minutes: long group.
void test_engines(bool long_group) {
    std::printf("-- the string-based code against the spin-orbital engine%s\n", long_group ? ": derivatives with quadruples" : "");
    struct Case {
        std::vector<Atom> atoms;
        std::string name, ref;
        int mult;
        std::vector<std::string> methods;
    };
    auto atom = [](int Z, double x, double y, double z) {
        Atom a;
        a.Z = Z;
        a.position = {x, y, z};
        return a;
    };
    const std::vector<Atom> lih = {atom(3, 0, 0, 0), atom(1, 0, 0, 3.0)}, nh2 = {atom(7, 0, 0, 0.1), atom(1, 1.9, 0.1, 1.2), atom(1, -1.8, 0, 1.3)};
    const std::vector<Case> cases = {
        {lih, "LiH", "RHF", 1, {"MP2", "MP3", "MP4", "MP5", "MP6", "CISD", "CISDT", "CISDTQ", "QCISD", "QCISDT", "QCISDTQ", "CCSD", "CCSDT", "CCSDTQ"}},
        {lih, "LiH", "UHF", 3, {"MP3", "MP5", "CISDTQ", "QCISDT", "CCSDT"}},
        {lih, "LiH", "ROHF", 3, {"MP4", "MP5", "CISDT", "QCISDTQ", "CCSDT"}},
        {nh2, "NH2", "UHF", 2, {"MP4", "CISDT", "QCISD", "CCSD"}},
        {nh2, "NH2", "ROHF", 2, {"MP4", "CISD", "QCISDT", "CCSD"}},
    };
    for (const Case& c : cases) {
        const Molecule mol = make_custom_molecule(c.atoms, 0, c.name);
        const BasisSet b = build_basis(mol, "STO-3G", "");
        Reference r;
        build_reference(r, mol, b, c.ref, c.mult, nullptr);
        const std::size_t n = static_cast<std::size_t>(r.H.n[0]);
        // two perturbations of the integrals: a displacement-like one with a two-electron part, and a one-electron one
        std::vector<HamiltonianDerivative> P(2);
        for (int k = 0; k < 2; ++k)
            for (int s = 0; s < 2; ++s) {
                P[static_cast<std::size_t>(k)].h[s] = Matrix(n, n);
                for (std::size_t p = 0; p < n; ++p)
                    for (std::size_t q = 0; q < n; ++q)
                        P[static_cast<std::size_t>(k)].h[s](p, q) = 0.05 * std::cos(1.0 + static_cast<double>((p + 1) * (q + 1)) * (k + 1) * (c.ref == "RHF" ? 1 : 1 + s));
            }
        const SpatialHamiltonian* H = &r.H;
        P[0].g = [H](int a, int e, std::size_t p, std::size_t q, std::size_t s, std::size_t t) { return 0.1 * H->g(a, e, p, q, s, t); };
        for (const std::string& m : c.methods) {
            const std::string label = c.name + " " + c.ref + " " + m;
            const bool with_response = c.name != "NH2" || m == "CCSD" || m == "MP4", quadruples = so_method_max_rank(m) > 3;
            if (long_group && !quadruples) continue;
            SOResult x = run_string_method(m, r.H, c.ref, tight()), y = run_so_method(m, r.H, c.ref, tight());
            double d = std::fabs(x.total_energy - y.total_energy), norms = 0.0;
            bool same = x.terms.size() == y.terms.size() && x.amplitudes.size() == y.amplitudes.size();
            for (std::size_t k = 0; same && k < x.terms.size(); ++k) {
                same = same && x.terms[k].label == y.terms[k].label;
                d = std::max(d, std::fabs(x.terms[k].value - y.terms[k].value));
            }
            for (std::size_t k = 0; same && k < x.amplitudes.size(); ++k) {
                same = same && x.amplitudes[k].name == y.amplitudes[k].name && x.amplitudes[k].count == y.amplitudes[k].count;
                norms = std::max(norms, std::fabs(x.amplitudes[k].norm - y.amplitudes[k].norm));
            }
            check(label + ": the same components and amplitudes", same && x.string_based && !y.string_based);
            check_small(label + ": energy and components", d, 1e-11);
            check_small(label + ": norms of the amplitudes, T1 diagnostic", std::max(norms, std::fabs(x.t1_diagnostic - y.t1_diagnostic)), 1e-9);
            if (!with_response || quadruples != long_group) continue;
            const SODensities dx = so_densities(x, tight()), dy = so_densities(y, tight());
            check_small(label + ": densities", dx.lambda_converged && dy.lambda_converged ? density_difference(dx, dy) : 1.0, 1e-9);
            const SOSecondOrder sx = so_second_order(x, P, tight()), sy = so_second_order(y, P, tight());
            double e = 0.0;
            for (std::size_t k = 0; k < 2; ++k) {
                e = std::max(e, density_difference(sx.dD[k], sy.dD[k]));
                for (std::size_t l = 0; l < 2; ++l) e = std::max(e, std::fabs(sx.pair(k, l) - sy.pair(k, l)));
            }
            check_small(label + ": density responses and pair terms", sx.converged && sy.converged ? e : 1.0, 1e-8);
        }
    }
}

// ---- size consistency -------------------------------------------------------------------------------------------------------

Atom bohr_atom(int Z, double x, double y, double z) {
    Atom a;
    a.Z = Z;
    a.position = {x, y, z};
    return a;
}
Atom angstrom_atom(int Z, double x, double y, double z) {
    return bohr_atom(Z, x / kBohrInAngstrom, y / kBohrInAngstrom, z / kBohrInAngstrom);
}

// E(A...H2) - E(A) - E(H2) at 100 Å, less the same of the SCF energy (1e-10 E_h, rounding of the integrals between
// charges 100 Å apart). H2 is perpendicular to the axis and A is chosen so that no multipole interaction is left.
void test_size(bool long_group) {
    std::printf("-- size consistency at 100 angstrom\n");
    const std::vector<Atom> h2 = {angstrom_atom(1, 100.0, 0, 0), angstrom_atom(1, 100.0, 0, 0.74)};
    std::vector<Atom> ch3 = {angstrom_atom(6, 0, 0, 0.12)};
    for (int k = 0; k < 3; ++k) ch3.push_back(angstrom_atom(1, 1.6 * std::cos(2 * codata2018::kPi * k / 3), 1.6 * std::sin(2 * codata2018::kPi * k / 3), 0));
    struct Case {
        std::string name, ref;
        std::vector<Atom> a;
        int mult;
        bool is_long;
    };
    const std::vector<Case> cases = {
        {"BH...H2", "RHF", {angstrom_atom(5, 0, 0, 0), angstrom_atom(1, 0, 0, 1.4)}, 1, false},
        {"BeH...H2", "UHF", {angstrom_atom(4, 0, 0, 0), angstrom_atom(1, 0, 0, 1.5)}, 2, false},
        {"BeH...H2", "ROHF", {angstrom_atom(4, 0, 0, 0), angstrom_atom(1, 0, 0, 1.5)}, 2, false},
        {"CH3...H2", "UHF", ch3, 2, true},
        {"CH3...H2", "ROHF", ch3, 2, true},
    };
    for (const Case& c : cases) {
        if (c.is_long != long_group) continue;
        std::vector<Atom> all = c.a;
        all.insert(all.end(), h2.begin(), h2.end());
        Reference r[3];
        const std::vector<Atom>* atoms[3] = {&all, &c.a, &h2};
        for (int k = 0; k < 3; ++k) {
            const Molecule m = make_custom_molecule(*atoms[k], 0, "x");
            build_reference(r[k], m, build_basis(m, "STO-3G", ""), k == 2 ? "RHF" : c.ref, k == 2 ? 1 : c.mult, nullptr);
        }
        const double scf = r[0].scf.total_energy - r[1].scf.total_energy - r[2].scf.total_energy;
        std::printf("info %s %s SCF: %+.1e E_h\n", c.name.c_str(), c.ref.c_str(), scf);
        for (const char* m : {"MP6", "QCISDTQ5", "QCISDTQ56", "CCSDTQ5", "CCSDTQ56", "CISDTQ5", "CISDTQ56"}) {
            double e[3];
            for (int k = 0; k < 3; ++k) e[k] = run_string_method(m, r[k].H, k == 2 ? "RHF" : c.ref, tight()).total_energy;
            const double d = e[0] - e[1] - e[2] - scf;
            if (std::string(m).rfind("CI", 0) == 0) std::printf("info %s %s %s: %+.2e E_h (CI is not size-consistent)\n", c.name.c_str(), c.ref.c_str(), m, d);
            else check_small(c.name + " " + c.ref + " " + m + ": E(AB) - E(A) - E(B)", d, 5e-10);
        }
    }
}

// ---- derivatives ----------------------------------------------------------------------------------------------------------------

ElectronicOptions tight_electronic(const std::string& ref, int mult) {
    ElectronicOptions o;
    o.reference = ref;
    o.multiplicity = mult;
    o.scf_energy_tol = 1e-13;
    o.scf_gradient_tol = 1e-11;
    o.scf_max_iter = 300;
    o.cc_amplitude_tol = 1e-11;
    o.cc_energy_tol = 1e-13;
    return o;
}

Molecule moved(const Molecule& mol, const std::vector<double>& direction, double f) {
    Molecule m = mol;
    for (std::size_t x = 0; x < direction.size(); ++x) m.atoms[x / 3].position[x % 3] += f * direction[x];
    return m;
}

struct TestMolecule {
    std::string name;
    std::vector<Atom> atoms;
    int charge, mult;
};

const std::map<std::string, TestMolecule>& test_molecules() {
    // distorted, without symmetry; CH3 stretched, so that five- and six-fold excitations matter
    static const std::map<std::string, TestMolecule> m = {
        {"H2O", {"H2O", {bohr_atom(8, 0, 0, 0.1), bohr_atom(1, 1.9, 0.1, 1.2), bohr_atom(1, -1.7, 0, 1.3)}, 0, 1}},
        {"BH", {"BH", {bohr_atom(5, 0, 0, 0), bohr_atom(1, 0.4, 0, 3.2)}, 0, 1}},
        {"NH2", {"NH2", {bohr_atom(7, 0, 0, 0.1), bohr_atom(1, 2.2, 0.1, 1.3), bohr_atom(1, -2.1, 0, 1.4)}, 0, 2}},
        {"NH2 near its minimum", {"NH2", {bohr_atom(7, 0, 0, 0.1), bohr_atom(1, 1.6, 0.1, 1.25), bohr_atom(1, -1.55, 0, 1.3)}, 0, 2}},
        {"CH3", {"CH3", {bohr_atom(6, 0, 0, 0.2), bohr_atom(1, 3.0, 0, 0), bohr_atom(1, -1.5, 2.7, 0.1), bohr_atom(1, -1.4, -2.6, 0)}, 0, 2}},
        {"NH3", {"NH3", {bohr_atom(7, 0, 0, 0.3), bohr_atom(1, 1.9, 0, -0.3), bohr_atom(1, -0.9, 1.6, -0.4), bohr_atom(1, -0.95, -1.7, -0.3)}, 0, 1}},
        {"BeH2", {"BeH2", {bohr_atom(4, 0, 0, 0), bohr_atom(1, 0, 0, 2.6), bohr_atom(1, 0, 0, -2.4)}, 0, 1}},
    };
    return m;
}

// Along one direction that moves every atom: g d against four-point differences of energies, H d and the dipole
// derivatives against differences of analytic gradients and their dipole moments.
void check_derivatives(const std::string& molecule, const std::string& ref, const std::string& method, double tol_g, double tol_h, double h = 0.005) {
    const TestMolecule& t = test_molecules().at(molecule);
    const Molecule mol = make_custom_molecule(t.atoms, t.charge, t.name);
    const BasisSet b = build_basis(mol, "STO-3G", "");
    const ElectronicOptions o = tight_electronic(ref, t.mult);
    const std::string label = molecule + " " + ref + " " + method;
    const std::size_t n3 = 3 * mol.atoms.size();
    std::vector<double> d(n3);
    for (std::size_t x = 0; x < n3; ++x) d[x] = std::cos(1.0 + 2.3 * static_cast<double>(x));
    const GradientResult g = run_gradient(mol, b, method, o);
    check(label + ": analytic gradient by the string-based code",
          g.analytic && contains(g.description, "string-based code") && g.point.warnings.empty() &&
              (method == "CCSDT" || method == "CCSDTQ" ? g.point.cc && !g.point.so && g.amplitudes : g.point.so && g.point.so->string_based));
    HessianOptions ho;
    ho.reference = &g;
    ho.response_tol = 1e-10;
    const HessianResult H = run_hessian(mol, b, method, o, ho);
    check(label + ": analytic Hessian", H.analytic && H.has_dipole_derivatives && contains(H.description, "string-based code"));
    if (!g.analytic || !H.analytic) return;
    double gd = 0.0, fd = 0.0;
    std::vector<double> hd(n3, 0.0), fg(n3, 0.0);
    double md[3] = {0, 0, 0}, fm[3] = {0, 0, 0};
    for (std::size_t x = 0; x < n3; ++x) {
        gd += g.gradient[x] * d[x];
        for (std::size_t y = 0; y < n3; ++y) hd[x] += H.hessian(x, y) * d[y];
        for (std::size_t c = 0; c < 3; ++c) md[c] += H.dipole_derivatives[x][c] * d[x];
    }
    const double steps[4] = {1, -1, 2, -2}, weights[4] = {8, -8, -1, 1};
    for (int k = 0; k < 4; ++k) {
        const Molecule m = moved(mol, d, steps[k] * h);
        const GradientResult p = run_gradient(m, basis_at_geometry(b, m), method, o, &g.point.rhf.C, ElectronicCallbacks(), false, &g.point.rhf.Cb);
        const double w = weights[k] / (12.0 * h);
        fd += w * p.point.energy;
        for (std::size_t x = 0; x < n3; ++x) fg[x] += w * p.gradient[x];
        for (std::size_t c = 0; c < 3; ++c) fm[c] += w * p.dipole[c];
    }
    double wh = 0.0, wm = 0.0;
    for (std::size_t x = 0; x < n3; ++x) wh = std::max(wh, std::fabs(hd[x] - fg[x]));
    for (std::size_t c = 0; c < 3; ++c) wm = std::max(wm, std::fabs(md[c] - fm[c]));
    check_small(label + ": gradient against differences of energies", gd - fd, tol_g);
    check_small(label + ": Hessian against differences of gradients", wh, tol_h);
    check_small(label + ": dipole derivatives against differences of dipoles", wm, tol_h);
}

void test_derivatives() {
    std::printf("-- analytic gradients and Hessians against finite differences\n");
    for (const char* m : {"MP6", "CCSDT", "CCSDTQ"}) check_derivatives("H2O", "RHF", m, 1e-7, 1e-6);
    for (const char* m : {"MP6", "CISDTQ5", "CISDTQ56", "QCISDTQ5", "QCISDTQ56", "CCSDTQ5", "CCSDTQ56"}) check_derivatives("BH", "RHF", m, 1e-7, 1e-6);
    for (const char* ref : {"UHF", "ROHF"})
        for (const char* m : {"MP6", "CISDTQ5", "QCISDTQ5", "CCSDTQ5"}) check_derivatives("NH2", ref, m, 1e-7, 5e-6, 0.003);
    for (const char* ref : {"UHF", "ROHF"})
        for (const char* m : {"CISDTQ56", "QCISDTQ56", "CCSDTQ56"}) check_derivatives("CH3", ref, m, 1e-7, 5e-6, 0.003);
}

// The Hessian from energies (second differences) against the analytic one, away from the stationary points: the error is
// that of the differences, so it must fall by about a factor of four with half the step.
void test_energy_hessian() {
    std::printf("-- the Hessian from energies against the analytic Hessian\n");
    struct Case {
        const char *molecule, *ref, *method;
        int energies, field_energies;
    };
    for (const Case& c : {Case{"H2O", "RHF", "CCSDTQ5", 13, 24}, Case{"NH3", "RHF", "MP2", 43, 42}, Case{"NH3", "RHF", "RHF", 43, 42},
                          Case{"BeH2", "RHF", "CISDTQ5", 21, 30}, Case{"NH2 near its minimum", "UHF", "MP3", 13, 24},
                          Case{"NH2 near its minimum", "ROHF", "QCISDTQ5", 13, 24}}) {
        const TestMolecule& t = test_molecules().at(c.molecule);
        const Molecule mol = make_custom_molecule(t.atoms, t.charge, t.name);
        const BasisSet b = build_basis(mol, "STO-3G", "");
        ElectronicOptions o;
        o.reference = c.ref;
        o.multiplicity = t.mult;
        const std::string label = strprintf("%s %s %s", c.molecule, c.ref, c.method);
        const GradientResult g = run_gradient(mol, b, c.method, o);
        HessianOptions ho;
        ho.reference = &g;
        const HessianResult A = run_hessian(mol, b, c.method, o, ho);
        ho.from_energies = true;
        double error[2] = {0, 0}, dipole[2] = {0, 0};
        for (int k = 0; k < 2; ++k) {
            ho.step = k ? 0.01 : 0.02;
            const HessianResult E = run_hessian(mol, b, c.method, o, ho);
            for (std::size_t x = 0; x < A.hessian.rows(); ++x) {
                for (std::size_t y = 0; y < A.hessian.rows(); ++y) error[k] = std::max(error[k], std::fabs(A.hessian(x, y) - E.hessian(x, y)));
                for (std::size_t q = 0; q < 3; ++q) dipole[k] = std::max(dipole[k], std::fabs(A.dipole_derivatives[x][q] - E.dipole_derivatives[x][q]));
            }
            if (k) check(label + ": number of energies", E.energy_evaluations == c.energies + c.field_energies);
        }
        const NumericalHessianCost cost = numerical_hessian_cost(mol, false, true);
        check(label + ": the announced number of energies", A.analytic && cost.energies == c.energies && cost.field_energies == c.field_energies);
        check_small(label + ": Hessian, step 0.01 bohr", error[1], 1.5e-4);
        check_small(label + ": Hessian, error(0.01) / error(0.02) - 1/4", error[1] / error[0] - 0.25, 0.03);
        check_small(label + ": dipole derivatives, step 0.01 bohr", dipole[1], 1.5e-4);
        check_small(label + ": dipole derivatives, error(0.01) / error(0.02) - 1/4", dipole[1] / dipole[0] - 0.25, 0.08);
    }
}

// ---- the choice of the code, estimates, cancellation ------------------------------------------------------------------------------

json run_json(const json& input, const char* label = nullptr) {
    const auto t0 = Clock::now();
    char* r = psilab_run_job(input.dump().c_str(), nullptr);
    const json j = json::parse(r);
    psilab_free(r);
    if (label) std::printf("     %-60s %5.1f s%s\n", label, seconds_of(t0), j["error"].is_null() ? "" : (" error: " + j["error"].get<std::string>()).c_str());
    return j;
}

void test_choice() {
    std::printf("-- the choice of the code, estimates and refusals\n");
    auto choice = [](const char* m, const char* ref, int na, int nb, int n, int derivative, double limit) {
        return choose_method_code(m, ref, na, nb, n, n, 3, derivative, limit);
    };
    // doubles and triples: the spin-orbital engine while it fits
    check("H2O/6-31G MP2: energies from the integrals (ia|jb), derivatives with the spin-orbital engine",
          choice("MP2", "RHF", 5, 5, 13, 0, 4096).code == MethodCode::OccupiedIntegrals &&
              choice("MP2", "RHF", 5, 5, 13, 1, 4096).code == MethodCode::SpinOrbital && choice("MP2", "RHF", 5, 5, 13, 2, 4096).code == MethodCode::SpinOrbital);
    check("H2O/6-31G MP3, CISD, QCISDT: spin-orbital engine",
          choice("MP3", "RHF", 5, 5, 13, 0, 4096).code == MethodCode::SpinOrbital && choice("CISD", "RHF", 5, 5, 13, 2, 4096).code == MethodCode::SpinOrbital &&
              choice("QCISDT", "RHF", 5, 5, 13, 0, 4096).code == MethodCode::SpinOrbital);
    for (int d = 0; d < 3; ++d)
        for (const char* m : {"MP5", "CISDTQ", "QCISDTQ"}) {
            const MethodChoice c = choice(m, "RHF", 5, 5, 13, d, 4096);
            check(strprintf("H2O/6-31G %s, derivative %d: string-based code, %.0f MB", m, d, c.memory_mb), c.code == MethodCode::Strings && c.fits);
        }
    // MP5 and quadruples: always the string-based code; the spin-orbital engine only where nothing else fits
    for (const char* m : {"MP5", "CISDTQ", "QCISDTQ", "CCSDTQ"}) {
        const std::string name = m;
        const bool open = name == "CCSDTQ";
        const int nb = open ? 4 : 5;
        const char* ref = open ? "UHF" : "RHF";
        const MethodChoice large = choice(m, ref, 5, nb, 7, 0, 1e6), tiny = choice(m, open ? "UHF" : "RHF", open ? 2 : 1, 1, open ? 3 : 4, 0, 60);
        check(name + ": string-based code with much memory", large.code == MethodCode::Strings && large.fits);
        check(strprintf("%s, 3 or 4 functions with 60 MB: spin-orbital engine, %.0f MB", m, tiny.memory_mb), tiny.code == MethodCode::SpinOrbital && tiny.fits);
    }
    check("MP6 and five-fold excitations: string-based code, also with much memory",
          choice("MP6", "RHF", 5, 5, 7, 0, 1e6).code == MethodCode::Strings && choice("CCSDTQ5", "UHF", 5, 4, 7, 2, 1e6).code == MethodCode::Strings);
    check("closed-shell CCSDT and CCSDTQ: derivatives by the string-based code",
          lagrangian_method("CCSDT", "RHF") && !uses_so_engine("CCSDT", "RHF") && choice("CCSDTQ", "RHF", 5, 5, 13, 1, 4096).code == MethodCode::Strings);
    check("(T) stays with the spin-orbital engine", choice("QCISD(T)", "RHF", 5, 5, 60, 0, 100).code == MethodCode::SpinOrbital && !choice("QCISD(T)", "RHF", 5, 5, 60, 0, 100).fits);
    const MethodChoice big = choice("CCSDTQ56", "RHF", 5, 5, 24, 0, 4096);
    check(strprintf("H2O/cc-pVDZ CCSDTQ56 does not fit into 4 GB (%.0f GB)", big.memory_mb / 1024), !big.fits && big.memory_mb > 4096);

    // The same calculation with both codes, chosen by the memory limit (fciMemoryMB). With 400 MB the gradient of
    // H2O/6-31G MP4 fits with the spin-orbital engine (about 320 MB), its Hessian (520 MB) only with the string-based code
    // (250 MB), which then computes the amplitudes again.
    const json h2o = {{"molecule", "H2O"}, {"basis", "6-31G"}, {"method", "MP4"}, {"job", "freq"}};
    json small = h2o;
    small["fciMemoryMB"] = 400;
    const json a = run_json(h2o, "H2O/6-31G MP4 frequencies, 4096 MB"), b = run_json(small, "H2O/6-31G MP4 frequencies, 400 MB");
    check("MP4 frequencies with 4096 MB and with 400 MB", a["error"].is_null() && b["error"].is_null() && !b["correlated"].contains("stringBased"));
    if (a["error"].is_null() && b["error"].is_null()) {
        check_near("the same energy", b["correlated"]["totalEnergy"].get<double>(), a["correlated"]["totalEnergy"].get<double>(), 1e-9);
        double w = 0.0, i = 0.0;
        const auto &ma = a["frequencies"]["modes"], &mb = b["frequencies"]["modes"];
        for (std::size_t k = 0; k < ma.size(); ++k) {
            w = std::max(w, std::fabs(ma[k]["wavenumber"].get<double>() - mb[k]["wavenumber"].get<double>()));
            i = std::max(i, std::fabs(ma[k]["irIntensity"].get<double>() - mb[k]["irIntensity"].get<double>()));
        }
        check_small("the same wavenumbers (cm-1)", w, 1e-3);
        check_small("the same IR intensities (km/mol)", i, 1e-3);
        check("both Hessians are analytic, by the two codes", contains(b["output"].get<std::string>(), "string-based code (2n+2 rule)") &&
                                                contains(a["output"].get<std::string>(), "spin-orbital engine (2n+2 rule)"));
    }
    // MP5: the string-based code (130 MB); with 120 MB the spin-orbital engine (111 MB)
    json mp5 = {{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", "MP5"}};
    const json s5 = run_json(mp5);
    mp5["fciMemoryMB"] = 120;
    const json d5 = run_json(mp5);
    check("MP5 with 4096 MB and with 120 MB: one energy by each code",
          s5["error"].is_null() && d5["error"].is_null() && s5["correlated"]["stringBased"] == true && !d5["correlated"].contains("stringBased"));
    check_near("the same MP5 energy", d5["correlated"]["totalEnergy"].get<double>(), s5["correlated"]["totalEnergy"].get<double>(), 1e-9);
    // too little memory for the analytic derivatives: the estimate says so, and the job runs from energies
    json tiny = {{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", "MP6"}, {"job", "freq"}, {"fciMemoryMB", 180}, {"estimateOnly", true}};
    const json e = run_json(tiny);
    check("MP6 with 180 MB: numerical derivatives announced",
          e["error"].is_null() && e["job"]["estimate"]["steps"][0]["analytic"] == false && contains(e["job"]["estimate"]["steps"][0]["how"], "MP6 energies"));
    tiny.erase("estimateOnly");
    const json f = run_json(tiny, "H2O/STO-3G MP6 frequencies from energies, 180 MB");
    json full = tiny;
    full.erase("fciMemoryMB");
    const json n = run_json(full, "H2O/STO-3G MP6 frequencies");
    check("both run", f["error"].is_null() && n["error"].is_null());
    if (f["error"].is_null() && n["error"].is_null()) {
        double w = 0.0;
        for (std::size_t k = 0; k < 3; ++k)
            w = std::max(w, std::fabs(f["frequencies"]["modes"][k]["wavenumber"].get<double>() - n["frequencies"]["modes"][k]["wavenumber"].get<double>()));
        check_small("wavenumbers from energies and analytic (cm-1)", w, 0.5);
    }
    // refusal, estimate, notes
    const json r = run_json({{"molecule", "H2O"}, {"basis", "cc-pVDZ"}, {"method", "CCSDTQ56"}});
    check("CCSDTQ56 of H2O/cc-pVDZ is refused with the memory", !r["error"].is_null() && contains(r["error"], "CCSDTQ56 would need about") && contains(r["error"], "determinants"));
    const json x = run_json({{"molecule", "H2O"}, {"basis", "6-31G"}, {"method", "CISDTQ"}, {"estimateOnly", true}});
    check("CISDTQ of H2O/6-31G is possible now", x["error"].is_null() && x["estimate"]["correlated"]["feasible"] == true &&
                                                   x["estimate"]["correlated"]["engine"] == "string-based" && x["estimate"]["correlated"]["determinants"].get<double>() > 1e5);
    const json y = run_json({{"molecule", "LiH"}, {"basis", "STO-3G"}, {"method", "CCSDTQ56"}});
    check("CCSDTQ56 of LiH: the note says that at most quadruple excitations are possible",
          y["error"].is_null() && contains(y.dump(), "At most quadruple excitations are possible") && contains(y.dump(), "identical to Full-CI"));
    const json z = run_json({{"molecule", "LiH"}, {"basis", "STO-3G"}, {"method", "FCI"}});
    check_near("LiH/STO-3G CCSDTQ56 = Full-CI", y["correlated"]["totalEnergy"].get<double>(), z["fullCI"]["totalEnergy"].get<double>(), 1e-9);
    const json q = run_json({{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", "MP7"}});
    check("an unknown method: the message names every method", contains(q["error"], "MP6") && contains(q["error"], "CISDTQ56") && contains(q["error"], "QCISDTQ5") && contains(q["error"], "CCSDTQ56 or FCI"));
    // cancellation during the amplitude equations
    {
        const TestMolecule& t = test_molecules().at("CH3");
        const Molecule mol = make_custom_molecule(t.atoms, 0, "CH3");
        Reference s;
        build_reference(s, mol, build_basis(mol, "STO-3G", ""), "UHF", 2, nullptr);
        Job job;
        bool cancelled = false;
        int iterations = 0;
        try {
            JobScope scope(&job);
            run_string_method("CCSDTQ56", s.H, "UHF", tight(), [&](const SOIteration& it) {
                iterations = it.iteration;
                if (it.iteration == 3) job.cancelled = true;
            });
        } catch (const Cancelled&) {
            cancelled = true;
        }
        check("cancellation in iteration 3", cancelled && iterations == 3);
    }
}

// Equations that converge slowly. The residuals become linearly dependent, and until the review of 29.0 the DIIS stopped
// for good then: QCISDTQ5 of H2 at 4 angstrom diverged, the singlet atoms stopped after 150 iterations.
void test_difficult() {
    std::printf("-- slowly converging equations\n");
    auto energy = [](const std::vector<Atom>& atoms, const char* basis, const char* ref, const std::string& m, bool strings) {
        const Molecule mol = make_custom_molecule(atoms, 0, "x");
        Reference r;
        build_reference(r, mol, build_basis(mol, basis, ""), ref, 1, nullptr);
        SOOptions o;  // the thresholds of the program
        return strings ? run_string_method(m, r.H, ref, o) : run_so_method(m, r.H, ref, o);
    };
    for (double R : {3.5, 4.0, 6.0, 8.0}) {  // two electrons: every method is exact
        const std::vector<Atom> h2 = {angstrom_atom(1, 0, 0, 0), angstrom_atom(1, 0, 0, R)};
        const SOResult ci = energy(h2, "6-31G", "RHF", "CISDTQ5", true);
        for (const char* m : {"QCISDTQ5", "CCSDTQ56", "QCISD"}) {
            const SOResult x = energy(h2, "6-31G", "RHF", m, true);
            check(strprintf("H2 at %.1f A, %s: converged in %d iterations", R, m, x.iterations), x.converged && ci.converged && x.iterations < 30);
            check_near(strprintf("H2 at %.1f A, %s = CISDTQ5", R, m), x.total_energy, ci.total_energy, 1e-9);
        }
        // the spin-orbital engine (until 28.0 "the calculation gave a non-finite number" at 3.5 and 8 A)
        const SOResult q = energy(h2, "6-31G", "RHF", "QCISD", false);
        check(strprintf("H2 at %.1f A, QCISD, spin-orbital engine: converged", R), q.converged);
        // it stops at the usual thresholds where the equations are nearly singular: an error of 3.8e-8 E_h at 3.5 A
        check_near(strprintf("H2 at %.1f A, QCISD, spin-orbital engine = CISDTQ5", R), q.total_energy, ci.total_energy, 1e-7);
    }
    {
        // The DIIS with linearly dependent residuals: x -> x + e with e = -(x - 1) / 2 for two equal components. The residuals are
        // multiples of one vector, so three of them are always dependent. Without `reduce` the last vector comes back; with it
        // two vectors remain, and they give the solution (1, 1).
        for (const bool reduce : {false, true}) {
            Diis diis(8, reduce);
            std::vector<double> x = {0.0, 0.0}, last;
            for (double start : {3.0, -1.0, 2.0}) {
                x = {start, start};
                const std::vector<double> e = {-0.5 * (start - 1.0), -0.5 * (start - 1.0)};
                last = diis.extrapolate(x, e);
            }
            check(strprintf("DIIS with dependent residuals, %s: %.12f", reduce ? "reduced" : "unchanged engine", last[0]),
                  diis.dependent() && std::fabs(last[0] - (reduce ? 1.0 : 2.0)) < 1e-12 && last[0] == last[1]);
        }
        // The output says that the equations were solved twice. Whether the first attempt fails depends on the rounding, and so on
        // the processor (at 9 angstrom in about half of the cases): the distance is changed in tiny steps until it does. Every
        // calculation must give the same energy.
        int runs = 0;
        bool announced = false, right = true;
        while (runs < 100 && !announced) {
            const double R = 9.0 + 1.0e-6 * runs++;
            const json r = run_json({{"molecule", "H2"}, {"R", R / kBohrInAngstrom}, {"basis", "6-31G"}, {"method", "QCISD"}, {"job", "freq"}});
            const std::string text = r["error"].is_null() ? r["output"].get<std::string>() : "";
            announced = r["error"].is_null() && r["correlated"].contains("note");
            const bool table = contains(text, "not converged; second attempt without the linearly dependent residuals of the DIIS:");
            const bool result = contains(text, "DIIS met linearly dependent residuals and did not converge in");
            right = right && r["error"].is_null() && table == announced && result == announced &&
                    (!announced || contains(r["correlated"]["note"], "without the dependent ones: converged in")) &&
                    std::fabs(r["correlated"]["totalEnergy"].get<double>() + 0.9964658159) < 1e-7;
            if (!right) break;
        }
        check(strprintf("H2 at 9 A, QCISD: the second attempt is announced in the iteration table, the result and the JSON (run %d)", runs), announced && right);
        // without dependent residuals the equations are not solved again: water, stopped after five iterations
        const std::vector<Atom> water = {bohr_atom(8, 0, 0, 0), bohr_atom(1, 1.43, 0, 1.11), bohr_atom(1, -1.43, 0, 1.11)};
        const Molecule mol = make_custom_molecule(water, 0, "H2O");
        Reference w;
        build_reference(w, mol, build_basis(mol, "STO-3G", ""), "RHF", 1, nullptr);
        SOOptions five;
        five.max_iter = 5;
        int calls = 0;
        const SOResult x = run_so_method("QCISD", w.H, "RHF", five, [&](const SOIteration&) { ++calls; });
        check(strprintf("H2O, QCISD, at most 5 iterations: one attempt, %d iterations", calls), !x.converged && calls == 5 && x.restart_note.empty());
    }
    const std::vector<Atom> oxygen = {bohr_atom(8, 0, 0, 0)};
    const SOResult a = energy(oxygen, "STO-3G", "RHF", "CISDTQ5", true), b = energy(oxygen, "STO-3G", "RHF", "CCSDTQ5", true);
    check("O atom, singlet: CISDTQ5 and CCSDTQ5 converged", a.converged && b.converged);
    check_near("O atom, singlet: CCSDTQ5 = CISDTQ5 (all excitations)", b.total_energy, a.total_energy, 1e-9);
}

// The estimates before a calculation against what it uses. The memory is counted from the start of the method (after the SCF
// and the transformation of the integrals); two iterations are enough, because the DIIS vectors are counted separately.
void test_estimates() {
    std::printf("-- estimates of memory and time against the calculation\n");
    struct Case {
        const char *name, *basis, *ref, *method;
        std::vector<Atom> atoms;
        int mult;
    };
    const std::vector<Atom> n2 = {angstrom_atom(7, 0, 0, 0), angstrom_atom(7, 0, 0, 1.1)}, c = {bohr_atom(6, 0, 0, 0)};
    const std::vector<Atom> water = {bohr_atom(8, 0, 0, 0), bohr_atom(1, 1.43, 0, 1.11), bohr_atom(1, -1.43, 0, 1.11)};
    for (const Case& k : {Case{"N2", "cc-pVTZ", "RHF", "MP2", n2, 1}, Case{"C", "cc-pVTZ", "UHF", "CCSDT", c, 3}, Case{"H2O", "6-31G", "RHF", "CCSDTQ", water, 1},
                          Case{"H2O", "cc-pVDZ", "RHF", "CISDT", water, 1}}) {
        const Molecule mol = make_custom_molecule(k.atoms, 0, k.name);
        const BasisSet b = build_basis(mol, k.basis, "");
        Reference r;
        build_reference(r, mol, b, k.ref, k.mult, nullptr);
        const int occ[2] = {r.H.nocc[0], r.H.nocc[1]}, vir[2] = {r.H.n[0] - r.H.nocc[0], r.H.n[1] - r.H.nocc[1]};
        const StringSize z = estimate_string_method(k.method, occ, vir, std::string(k.ref) == "RHF");
        SOOptions o;
        o.max_iter = 2;
        const std::size_t before = g_bytes.load();
        g_peak.store(before);
        const auto t0 = Clock::now();
        const SOResult x = run_string_method(k.method, r.H, k.ref, o);
        const double seconds = seconds_of(t0) / x.iterations * (std::string(k.method) == "MP2" ? 2.0 : 17.0);
        const int length_vectors = std::string(k.method) == "MP2" ? 0 : 2 * (o.diis_size - 2);  // DIIS vectors not yet stored
        double used = static_cast<double>(g_peak.load() - before);
        for (const auto& a : x.amplitudes) used += 8.0 * length_vectors * a.count;
        const std::string label = strprintf("%s/%s %s %s", k.name, k.basis, k.ref, k.method);
        if (PSILAB_COUNT_MEMORY)
            check(strprintf("%s: memory %.0f MB, estimated %.0f MB", label.c_str(), used / 1048576, z.memory_bytes[0] / 1048576),
                  used < 1.05 * z.memory_bytes[0] && z.memory_bytes[0] < 2.5 * used + 2.5e8);
        const double estimated = z.seconds[0] / std::max(1u, std::thread::hardware_concurrency());
        std::printf("info %s: about %.2f s, estimated %.2f s\n", label.c_str(), seconds, estimated);
        if (PSILAB_COUNT_MEMORY && seconds > 1.0) check(label + ": time within a factor of 15", estimated > seconds / 15 && estimated < 15 * seconds);
    }
    // the analytic Hessian: the density responses need the most
    {
        const std::vector<Atom> h2 = {bohr_atom(1, 0, 0, 0), bohr_atom(1, 0, 0, 1.4)};
        const Molecule mol = make_custom_molecule(h2, 0, "H2");
        const BasisSet b = build_basis(mol, "cc-pVTZ", "");
        ElectronicOptions o;
        const std::size_t before = g_bytes.load();
        g_peak.store(before);
        HessianResult H = run_hessian(mol, b, "CCSDT", o);
        const double used = static_cast<double>(g_peak.load() - before) / 1048576;
        const double estimated = analytic_hessian_mb("CCSDT", "RHF", 1, 1, b.n_functions, b.n_functions, 2, o.fci_memory_mb);
        check("H2/cc-pVTZ CCSDT Hessian: analytic", H.analytic);
        if (PSILAB_COUNT_MEMORY)
            check(strprintf("H2/cc-pVTZ CCSDT Hessian: memory %.0f MB, estimated %.0f MB", used, estimated), used < 1.05 * estimated && estimated < 2.5 * used + 250);
    }
    // the job estimates: every number that the output announces
    const json linear = run_json({{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", "MP6"}, {"angle", 180.0}, {"job", "freq"}, {"hessian", "numerical"}});
    check("linear H2O, numerical Hessian: 18 gradients announced and computed",
          linear["error"].is_null() && linear["frequencies"]["gradientEvaluations"] == 18 && linear["job"]["estimate"]["steps"][0]["evaluations"] == 18);
    const json ts = run_json({{"molecule", "NH3"}, {"basis", "STO-3G"}, {"method", "MP6"}, {"job", "ts"}, {"fciMemoryMB", 180}, {"estimateOnly", true}});
    check("NH3 MP6 transition state with 180 MB: a Hessian from 43 energies, without electric fields",
          contains(ts["job"]["estimate"]["steps"][0]["how"], "43 MP6 energies") && !contains(ts["job"]["estimate"]["steps"][0]["how"], "finite-field"));
    const json sp = run_json({{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", "HF"}, {"job", "opt+freq+sp"}, {"spMethod", "CCSDTQ56"}, {"spBasis", "6-31G"}, {"estimateOnly", true}});
    check("the memory of a CCSDTQ56 single-point step is announced", sp["job"]["estimate"]["memoryMB"].get<double>() > 200.0);
    // announced: the largest memory of all steps, for every code (until the second review of 29.0 without the Hessians of the
    // present methods), and no electric fields for the Hessians of a transition-state search
    for (const json& in : {json{{"molecule", "H2O"}, {"basis", "cc-pVTZ"}, {"method", "CCSD(T)"}, {"job", "freq"}},
                           json{{"molecule", "H2O"}, {"basis", "6-31G"}, {"method", "MP4"}, {"job", "opt+freq"}},
                           json{{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", "HF"}, {"job", "opt+freq+sp"}, {"spMethod", "MP4"}, {"spBasis", "cc-pVDZ"}},
                           json{{"molecule", "H2"}, {"basis", "cc-pVTZ"}, {"method", "CCSDT"}, {"job", "opt+freq"}}}) {
        json j = in;
        j["estimateOnly"] = true;
        const json e = run_json(j)["job"]["estimate"];
        double largest = 0.0;
        for (const json& step : e["steps"]) largest = std::max(largest, step["memoryMB"].get<double>());
        check(in["method"].get<std::string>() + " " + in["job"].get<std::string>() + ": the job needs the memory of its largest step",
              largest > 30.0 && std::fabs(e["memoryMB"].get<double>() - largest) < 1e-6);
    }
    const json search = run_json({{"molecule", "H2O"}, {"basis", "6-31G"}, {"method", "MP2"}, {"job", "ts"}, {"estimateOnly", true}});
    check("MP2 transition state: no electric fields announced",
          contains(search["job"]["estimate"]["steps"][0]["how"], "3 internal directions, CPHF") && !contains(search["job"]["estimate"]["steps"][0]["how"], "electric-field"));
    const json hf = run_json({{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", "HF"}, {"job", "freq"}, {"hessian", "numerical"}});
    check("HF, numerical Hessian: 6 gradients announced and computed",
          hf["job"]["estimate"]["steps"][0]["evaluations"] == 6 && hf["frequencies"]["gradientEvaluations"] == 6 && hf["job"]["estimate"]["steps"][0]["analytic"] == false);
    // quadruples: minutes where the spin-orbital engine would need days
    json ch3 = {{"molecule", "custom"}, {"multiplicity", 2}, {"basis", "STO-3G"}, {"method", "CCSDTQ"}, {"estimateOnly", true},
                {"atoms", {{{"symbol", "C"}, {"x", 0.0}, {"y", 0.0}, {"z", 0.1}}, {{"symbol", "H"}, {"x", 1.08}, {"y", 0.0}, {"z", 0.0}},
                           {{"symbol", "H"}, {"x", -0.54}, {"y", 0.935}, {"z", 0.0}}, {{"symbol", "H"}, {"x", -0.54}, {"y", -0.935}, {"z", 0.0}}}}};
    json scan = ch3;
    scan["job"] = "scan";
    scan["scan"] = "1 2 S 36 0.02";
    const json announced = run_json(scan)["job"]["estimate"];
    check("CH3 UCCSDTQ scan of 37 points: not refused, minutes instead of days", announced["refusal"].is_null() && announced["totalSeconds"].get<double>() < 600.0);
    ch3["estimateOnly"] = false;
    const json radical = run_json(ch3);
    ch3["fciMemoryMB"] = 200;  // the spin-orbital engine does not fit
    const json same = run_json(ch3);
    check("CH3 UCCSDTQ: string-based code in both cases, the same energy",
          radical["error"].is_null() && same["error"].is_null() && radical["correlated"]["stringBased"] == true && same["correlated"]["stringBased"] == true &&
              std::fabs(radical["correlated"]["totalEnergy"].get<double>() - same["correlated"]["totalEnergy"].get<double>()) < 1e-10);
    // the spin-orbital engine needs minutes for one UCCSDTQ energy of H2O+/STO-3G (until 28.0 0.1 s were announced)
    const int occ[2] = {5, 4}, vir[2] = {2, 3};
    const double engine = so_method_seconds("CCSDTQ", estimate_so_method("CCSDTQ", occ, vir), 1);
    check(strprintf("H2O+/STO-3G UCCSDTQ, spin-orbital engine: %.0f s per energy estimated", engine), engine > 100.0 && engine < 600.0);
    const json quick = run_json({{"molecule", "H2O"}, {"charge", 1}, {"multiplicity", 2}, {"basis", "STO-3G"}, {"method", "CCSDTQ"}, {"job", "freq"}});
    check("H2O+ UCCSDTQ frequencies: string-based code, less than a minute announced and needed",
          quick["error"].is_null() && quick["correlated"]["stringBased"] == true && quick["frequencies"]["analytic"] == true &&
              quick["job"]["estimate"]["totalSeconds"].get<double>() < 60.0 && quick["job"]["seconds"].get<double>() < 60.0);
}

// Every job type with every new method (and closed-shell CCSDT, CCSDTQ), RHF, UHF and ROHF.
void test_jobs() {
    std::printf("-- job types\n");
    const std::vector<std::string> methods = {"MP6", "CISDTQ5", "CISDTQ56", "QCISDTQ5", "QCISDTQ56", "CCSDTQ5", "CCSDTQ56"};
    auto good = [](const json& r) { return r["error"].is_null() && r["job"]["termination"] == "normal"; };
    auto wavenumbers = [](const json& r) {
        std::vector<double> w;
        for (const auto& m : r["frequencies"]["modes"]) w.push_back(m["wavenumber"].get<double>());
        return w;
    };
    auto imaginary = [](const json& r) {
        int n = 0;
        for (const auto& m : r["frequencies"]["modes"]) n += m["imaginary"] == true;
        return n;
    };
    std::map<std::string, std::vector<double>> w;
    std::vector<std::string> closed = methods;
    closed.push_back("CCSDT");
    closed.push_back("CCSDTQ");
    closed.push_back("FCI");
    for (const std::string& m : closed) {
        const json r = run_json({{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", m}, {"job", "opt+freq"}}, ("H2O " + m + " opt+freq").c_str());
        check("H2O " + m + ": optimised, analytic Hessian, three real vibrations",
              good(r) && r["optimization"]["converged"] == true && wavenumbers(r).size() == 3 && wavenumbers(r)[0] > 1000.0 &&
                  contains(r["output"], "analytic (" ) && r["frequencies"]["energyEvaluations"] == 0);
        if (good(r)) w[m] = wavenumbers(r);
    }
    // four excitations are all of H2O/STO-3G: CI-n and CC-n with n >= 4 are Full-CI
    for (const char* m : {"CISDTQ5", "CISDTQ56", "CCSDTQ", "CCSDTQ5", "CCSDTQ56"}) {
        double d = 1.0;
        if (w[m].size() == 3 && w["FCI"].size() == 3) d = std::max({std::fabs(w[m][0] - w["FCI"][0]), std::fabs(w[m][1] - w["FCI"][1]), std::fabs(w[m][2] - w["FCI"][2])});
        check_small(std::string("H2O ") + m + ": wavenumbers = Full-CI (cm-1)", d, 0.05);
    }
    for (const char* ref : {"UHF", "ROHF"})
        for (const std::string& m : methods) {
            const json r = run_json({{"molecule", "H2O"}, {"charge", 1}, {"multiplicity", 2}, {"basis", "STO-3G"}, {"method", m}, {"reference", ref}, {"job", "opt+freq"}},
                                    ("H2O+ " + std::string(ref) + " " + m + " opt+freq").c_str());
            check("H2O+ " + std::string(ref) + " " + m + ": optimised, three real vibrations",
                  good(r) && r["optimization"]["converged"] == true && wavenumbers(r).size() == 3 && wavenumbers(r)[0] > 500.0);
        }
    // 29.0: closed-shell CCSDT and CCSDTQ of custom and four-atom molecules (refused until 28.0), wrongly refused
    // open-shell ones (NH3+, a custom H2O+), and an atom
    const json atoms = json::array({{{"symbol", "O"}, {"x", 0}, {"y", 0}, {"z", 0}}, {{"symbol", "H"}, {"x", 0.76}, {"y", 0}, {"z", 0.59}}, {{"symbol", "H"}, {"x", -0.76}, {"y", 0}, {"z", 0.59}}});
    for (const char* m : {"CCSDT", "CCSDTQ"}) {
        const json r = run_json({{"molecule", "custom"}, {"atoms", atoms}, {"basis", "STO-3G"}, {"method", m}, {"job", "freq"}}, (std::string("custom H2O ") + m + " freq").c_str());
        check(std::string("custom H2O ") + m + ": three vibrations", good(r) && wavenumbers(r).size() == 3);
        // the open shell with the spin-orbital engine: CCSDTQ takes minutes there, so the estimate alone
        json input = {{"molecule", "custom"}, {"atoms", atoms}, {"charge", 1}, {"multiplicity", 2}, {"basis", "STO-3G"}, {"method", m}, {"job", "freq"}};
        if (std::string(m) == "CCSDTQ") input["estimateOnly"] = true;
        const json q = run_json(input, (std::string("custom H2O+ UHF ") + m + " freq").c_str());
        if (std::string(m) == "CCSDTQ") check("custom H2O+ UHF CCSDTQ: possible, analytic", q["error"].is_null() && q["job"]["estimate"]["refusal"].is_null() && q["job"]["estimate"]["steps"][0]["analytic"] == true);
        else check(std::string("custom H2O+ UHF ") + m + ": three vibrations", good(q) && wavenumbers(q).size() == 3);
    }
    {
        const json r = run_json({{"molecule", "NH3"}, {"basis", "STO-3G"}, {"method", "CCSDT"}, {"job", "ts+freq"}, {"angle", 119.0}}, "NH3 CCSDT ts+freq (inversion)");
        check("NH3 CCSDT: planar transition state with one imaginary frequency",
              good(r) && imaginary(r) == 1);
        const json t = run_json({{"molecule", "NH3"}, {"basis", "STO-3G"}, {"method", "MP6"}, {"job", "ts+freq"}, {"angle", 119.0}}, "NH3 MP6 ts+freq (inversion)");
        check("NH3 MP6: planar transition state with one imaginary frequency", good(t) && imaginary(t) == 1);
        const json s = run_json({{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", "CCSDTQ5"}, {"job", "scan"}, {"scan", "1 2 S 2 0.05"}}, "H2O CCSDTQ5 relaxed scan");
        check("H2O CCSDTQ5: relaxed scan of three points", good(s) && s["scan"]["points"].size() == 3);
        const json u = run_json({{"molecule", "H2O"}, {"basis", "STO-3G"}, {"method", "HF"}, {"job", "opt+freq+sp"}, {"spMethod", "QCISDTQ56"}, {"spBasis", "STO-3G"}}, "H2O HF opt+freq, QCISDTQ56 single point");
        check("H2O: single point QCISDTQ56 at the HF geometry", good(u) && u["correlated"]["label"] == "QCISDTQ56");
        const json v = run_json({{"molecule", "LiH"}, {"basis", "6-31G"}, {"method", "CCSDTQ56"}, {"job", "opt"}}, "LiH/6-31G CCSDTQ56 opt");
        check("LiH/6-31G CCSDTQ56: optimised", good(v) && v["optimization"]["converged"] == true);
        const json be = run_json({{"molecule", "custom"}, {"atoms", json::array({{{"symbol", "Be"}, {"x", 0}, {"y", 0}, {"z", 0}}})}, {"basis", "STO-3G"}, {"method", "CCSDT"}, {"job", "freq"}});
        check("Be atom CCSDT freq: the usual message", !be["error"].is_null() && contains(be["error"], "A single atom has no geometry"));
    }
}

// H2O/6-31G: every level against reference/string_levels.py (1,656,369 determinants), and the table of the README.
void test_levels() {
    std::printf("-- H2O/6-31G: all levels\n");
    const json data = json::parse(read_file(std::string(PSILAB_TEST_DATA_DIR) + "/string_levels_reference.json"));
    std::vector<Atom> atoms;
    for (const auto& a : data["atoms_bohr"])
        atoms.push_back(bohr_atom(atomic_number(a[0].get<std::string>()), a[1][0].get<double>(), a[1][1].get<double>(), a[1][2].get<double>()));
    const Molecule mol = make_custom_molecule(atoms, 0, "H2O");
    Reference r;
    build_reference(r, mol, build_basis(mol, "6-31G", ""), "RHF", 1, nullptr);
    check_near("H2O/6-31G SCF", r.scf.total_energy, data["energies"]["SCF"].get<double>(), 1e-9);
    const double full = data["energies"]["Full-CI"].get<double>();
    for (auto it = data["energies"].begin(); it != data["energies"].end(); ++it) {
        const std::string m = it.key();
        if (!string_method(m)) continue;
        SOOptions o = tight();
        o.amplitude_tol = 1e-10;
        const SOResult x = run_string_method(m, r.H, "RHF", o);
        check_near("H2O/6-31G " + m, x.total_energy, it.value().get<double>(), 2e-9);
        std::printf("info H2O/6-31G %-9s - Full-CI %+11.3f uE_h, %d iterations, %.1f s\n", m.c_str(), (x.total_energy - full) * 1e6, x.iterations, x.seconds);
    }
}

}  // namespace

void run_string_tests(const std::function<bool(const char*)>& run) {
    const bool all = run("strings");
    if (all || run("strings-operations")) test_operations();
    if (all || run("strings-references")) test_references();
    if (all || run("strings-engines")) test_engines(false);
    if (all || run("strings-size")) test_size(false);
    if (all || run("strings-derivatives")) test_derivatives();
    if (all || run("strings-hessian")) test_energy_hessian();
    if (all || run("strings-difficult")) test_difficult();
    if (all || run("strings-choice")) test_choice();
    if (all || run("strings-estimates")) test_estimates();
    if (all || run("strings-jobs")) test_jobs();
    if (run("strings-long")) {
        test_levels();
        test_engines(true);
        test_size(true);
    }
}
