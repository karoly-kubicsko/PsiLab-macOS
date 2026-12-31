// Tests of the Full-CI in configuration state functions (29.0, csf_ci.h, abelian_symmetry.h, full_ci.h) (CTest):
//  - spin functions: orthonormal eigenfunctions of S^2; their number; the exchange matrix elements;
//  - the CSFs of all representations sum to the Weyl-Paldus formula, for every number of orbitals, electrons and spin;
//  - random vectors: S^2, H c, the diagonal and transition densities against the determinant code;
//  - energies of every representation against PySCF (backend/tests/data/csf_reference.json) for molecules of the eight groups,
//    for Td, D3h, C3v and linear molecules and atoms, with RHF, UHF and ROHF orbitals, in any orientation;
//  - gradients, Hessians, dipole moments and derivatives of chosen higher states against PySCF, also from rounded coordinates;
//  - nearly symmetric geometries, electric fields and degenerate states (Jahn-Teller) against the determinant code;
//  - jobs, estimates, limits, errors and the JSON interface.
// Argument "long": H2O/6-31G (every representation) and LiH/aug-cc-pCVTZ.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iterator>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "psilab/abelian_symmetry.h"
#include "psilab/ci.h"
#include "psilab/constants.h"
#include "psilab/csf_ci.h"
#include "psilab/frequencies.h"
#include "psilab/full_ci.h"
#include "psilab/gradient.h"
#include "psilab/hessian.h"
#include "psilab/linalg.h"
#include "psilab/mo_integrals.h"
#include "psilab/molecular.h"
#include "psilab/optimizer.h"
#include "psilab/psilab_api.h"
#include "psilab/symmetry.h"
#include "nlohmann/json.hpp"

using nlohmann::json;
using namespace psilab;

static int g_checks = 0, g_failures = 0;

#define CHECK(cond)                                                             \
    do {                                                                        \
        ++g_checks;                                                             \
        if (!(cond)) {                                                          \
            ++g_failures;                                                       \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);         \
        }                                                                       \
    } while (0)

static void check_near(const std::string& name, double got, double want, double tol) {
    ++g_checks;
    if (!(std::fabs(got - want) <= tol)) {
        ++g_failures;
        std::printf("FAIL %s: got %.12f, expected %.12f (|diff| %.2e > %.1e)\n", name.c_str(), got, want, std::fabs(got - want), tol);
    }
}

static json read_json(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    return json::parse(std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>()));
}

static json run_json(const json& input) {
    char* p = psilab_run(input.dump().c_str());
    json j = json::parse(p);
    psilab_free(p);
    return j;
}
static bool contains(const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; }
static std::string error_of(const json& out) { return out["error"].is_null() ? std::string() : out["error"].get<std::string>(); }

static std::mt19937 g_random(29);

// ---- spin functions

// <S^2> - M_S (M_S + 1) - n_beta = sum_kl <a+_k,beta a+_l,alpha a_k,alpha a_l,beta>: exchanges the spins of two open shells
static void test_spin_functions() {
    for (int open = 0; open <= 10; ++open)
        for (int twice_s = open % 2; twice_s <= open; twice_s += 2) {
            const SpinFunctions f = spin_functions(open, twice_s);
            const std::size_t rows = f.patterns.size(), n = f.functions;
            // C(N, N/2 - S) - C(N, N/2 - S - 1)
            auto binomial = [](int a, int b) {
                double c = b < 0 ? 0.0 : 1.0;
                for (int i = 0; i < b; ++i) c = c * (a - i) / (i + 1);
                return c;
            };
            const int beta = (open - twice_s) / 2;
            check_near("number of spin functions", static_cast<double>(n), binomial(open, beta) - binomial(open, beta - 1), 1e-9);
            check_near("number of determinants", static_cast<double>(rows), binomial(open, beta), 1e-9);
            double orthonormal = 0.0, spin = 0.0, exchange = 0.0;
            auto row_of = [&](std::uint32_t p) {
                return static_cast<std::size_t>(std::find(f.patterns.begin(), f.patterns.end(), p) - f.patterns.begin());
            };
            for (std::size_t a = 0; a < n; ++a)
                for (std::size_t b = 0; b <= a; ++b) {
                    double s = 0.0;
                    for (std::size_t r = 0; r < rows; ++r) s += f.T[r * n + a] * f.T[r * n + b];
                    orthonormal = std::max(orthonormal, std::fabs(s - (a == b ? 1.0 : 0.0)));
                }
            const double S = 0.5 * twice_s, diagonal = 0.25 * twice_s * twice_s + 0.5 * open;  // S^2 = M^2 + N/2 + sum of exchanges
            for (std::size_t t = 0; t < n; ++t) {
                std::vector<double> x(rows, 0.0);
                std::size_t pair = 0;
                for (int k = 1; k < open; ++k)
                    for (int l = 0; l < k; ++l, ++pair) {
                        double p = 0.0;
                        for (std::size_t r = 0; r < rows; ++r) {
                            const std::uint32_t bits = f.patterns[r], bk = bits >> k & 1u, bl = bits >> l & 1u;
                            const std::uint32_t exchanged = bk == bl ? bits : bits ^ (1u << k) ^ (1u << l);
                            const double v = f.T[row_of(exchanged) * n + t];
                            p += f.T[r * n + t] * v;
                            if (bk != bl) x[r] += v;
                        }
                        exchange = std::max(exchange, std::fabs(p - f.exchange[t * (static_cast<std::size_t>(open) * static_cast<std::size_t>(open - 1) / 2) + pair]));
                    }
                for (std::size_t r = 0; r < rows; ++r)
                    spin = std::max(spin, std::fabs(x[r] + (diagonal - S * (S + 1.0)) * f.T[r * n + t]));
            }
            check_near("spin functions orthonormal", orthonormal, 0.0, 1e-13);
            check_near("spin functions: S^2", spin, 0.0, 1e-12);
            check_near("spin functions: exchange", exchange, 0.0, 1e-13);
        }
}

// ---- numbers of CSFs

static void test_counts() {
    int cases = 0;
    for (int n = 1; n <= 12; ++n)
        for (int na = 0; na <= n; ++na)
            for (int nb = 0; nb <= na; ++nb) {
                if (na + nb == 0) continue;
                for (int order : {1, 2, 4, 8}) {
                    std::vector<int> per(static_cast<std::size_t>(order), 0);
                    for (int p = 0; p < n; ++p) ++per[g_random() % static_cast<unsigned>(order)];
                    const CSFCounts c = csf_counts(per, na, nb);
                    const double weyl = csf_count(n, na + nb, 0.5 * (na - nb));
                    const double sum = std::accumulate(c.csfs.begin(), c.csfs.end(), 0.0);
                    if (std::fabs(sum - weyl) > 1e-9 * weyl || std::fabs(c.all_csfs - weyl) > 1e-9 * weyl)
                        check_near("sum of the CSFs", sum, weyl, 1e-9 * weyl);
                    ++cases;
                    // the CSFs themselves
                    if (n <= 7 && na >= 1) {
                        std::vector<int> irreps;
                        for (std::size_t g = 0; g < per.size(); ++g) irreps.insert(irreps.end(), static_cast<std::size_t>(per[g]), static_cast<int>(g));
                        std::shuffle(irreps.begin(), irreps.end(), g_random);
                        const auto strings = symmetric_strings(irreps, order, na, nb);
                        for (int g = 0; g < order; ++g) {
                            const CSFBasis b(strings, g, 1);
                            if (static_cast<double>(b.size()) != c.csfs[static_cast<std::size_t>(g)] || static_cast<double>(b.determinants()) != c.determinants[static_cast<std::size_t>(g)]) {
                                CHECK(static_cast<double>(b.size()) == c.csfs[static_cast<std::size_t>(g)]);
                                CHECK(static_cast<double>(b.determinants()) == c.determinants[static_cast<std::size_t>(g)]);
                            }
                        }
                    }
                }
            }
    CHECK(cases > 1000);
    std::printf("Weyl-Paldus sums: %d cases\n", cases);
    // H2O/6-31G (13 orbitals, singlets) and huge spaces: finite or infinite, never an error
    const CSFCounts water = csf_counts({7, 0, 2, 4}, 5, 5);
    CHECK(water.csfs == std::vector<double>({109857.0, 105120.0, 105420.0, 109032.0}) && water.all_csfs == 429429.0);
    const CSFCounts huge = csf_counts({500, 300, 300, 100}, 200, 200);
    CHECK(!std::isnan(huge.all_csfs) && huge.all_csfs > 1e200);
    const FCISize size = estimate_csf({500, 300, 300, 100}, {"A1", "A2", "B1", "B2"}, 1200, 200, 200, 4, 4096, 1.0);
    CHECK(!size.feasible && contains(size.reason, "Full-CI is not possible here: 400 electrons"));
}

// ---- random vectors against the determinant code

static Molecule molecule_of(const json& atoms, int charge, const std::string& name) {
    std::vector<Atom> at;
    for (const auto& a : atoms) {
        Atom b;
        b.symbol = a[0].get<std::string>();
        b.Z = atomic_number(b.symbol);
        for (std::size_t k = 0; k < 3; ++k) b.position[k] = a[k + 1].get<double>() / kBohrInAngstrom;
        at.push_back(b);
    }
    return make_custom_molecule(at, charge, name);
}

static BasisSet basis_of(const Molecule& mol, const std::string& name) { return build_basis(mol, name, default_basis_directory()); }

static ElectronicOptions options_of(const std::string& reference, int multiplicity) {
    ElectronicOptions o;
    o.reference = reference;
    o.multiplicity = multiplicity;
    o.fci_residual_tol = 1e-9;
    return o;
}

// rotation about an axis by an angle, applied to all atoms
static Molecule turned(Molecule mol) {
    const double u[3] = {0.36, 0.48, 0.8}, angle = 0.77, c = std::cos(angle), s = std::sin(angle);
    for (Atom& a : mol.atoms) {
        const std::array<double, 3> r = a.position;
        const double d = u[0] * r[0] + u[1] * r[1] + u[2] * r[2];
        const double x[3] = {u[1] * r[2] - u[2] * r[1], u[2] * r[0] - u[0] * r[2], u[0] * r[1] - u[1] * r[0]};
        for (std::size_t k = 0; k < 3; ++k) a.position[k] = c * r[k] + s * x[k] + (1.0 - c) * d * u[k] + 0.3;
    }
    return mol;
}

static double contract(const SODensities& d, const MOIntegrals& mo) {
    double e = 0.0;
    const std::size_t n = static_cast<std::size_t>(mo.n);
    for (std::size_t p = 0; p < n; ++p)
        for (std::size_t q = 0; q < n; ++q) e += (d.D[0](p, q) + d.D[1](p, q)) * mo.h(p, q);
    for (std::size_t p = 0, k = 0; p < n; ++p)
        for (std::size_t q = 0; q < n; ++q)
            for (std::size_t r = 0; r < n; ++r)
                for (std::size_t s = 0; s < n; ++s, ++k) e += (d.Gaa[k] + d.Gbb[k] + d.Gab[k]) * mo(p, q, r, s);
    return e;
}

static void test_random_vectors() {
    std::normal_distribution<double> normal;
    struct Case {
        int na, nb, order;
        std::vector<int> irreps;
    };
    const std::vector<Case> cases = {{1, 0, 2, {0, 1, 0}},          {1, 1, 4, {0, 1, 2, 3, 0}},       {2, 0, 4, {0, 1, 2, 3, 0}},
                                     {3, 3, 8, {0, 1, 2, 4, 7, 5}}, {3, 2, 4, {0, 0, 1, 2, 3, 1, 0}}, {4, 1, 2, {0, 1, 0, 1, 1, 0}},
                                     {4, 4, 4, {0, 3, 1, 2, 0, 1}}, {5, 3, 4, {2, 0, 1, 0, 3, 1}},    {3, 3, 1, {0, 0, 0, 0, 0, 0}},
                                     {6, 4, 2, {1, 0, 1, 0, 0, 1, 0}}};
    double hc = 0.0, spin = 0.0, diagonal = 0.0, there_and_back = 0.0, densities = 0.0, perturbed = 0.0;
    for (const Case& c : cases) {
        const std::size_t n = c.irreps.size(), pairs = n * (n + 1) / 2;
        // random integrals: totally symmetric, and (operator) of one representation
        auto integrals = [&](int g) {
            MOIntegrals m;
            m.n = static_cast<int>(n);
            m.h = Matrix(n, n);
            m.npair = m.stride = pairs;
            m.eri.assign(pairs * pairs, 0.0);
            for (std::size_t p = 0; p < n; ++p)
                for (std::size_t q = 0; q <= p; ++q) {
                    if ((c.irreps[p] ^ c.irreps[q]) == g) m.h(p, q) = m.h(q, p) = normal(g_random);
                    for (std::size_t r = 0; r < n; ++r)
                        for (std::size_t s = 0; s <= r; ++s) {
                            const std::size_t i = MOIntegrals::pair(p, q), j = MOIntegrals::pair(r, s);
                            if (j <= i && (c.irreps[p] ^ c.irreps[q] ^ c.irreps[r] ^ c.irreps[s]) == g) m.eri[i * pairs + j] = m.eri[j * pairs + i] = normal(g_random);
                        }
                }
            return m;
        };
        const auto strings = symmetric_strings(c.irreps, c.order, c.na, c.nb);
        const MOIntegrals H = integrals(0);
        const double S = 0.5 * (c.na - c.nb);
        CSFState state;
        state.strings = strings;
        for (int g = 0; g < c.order; ++g) state.names.push_back("g" + std::to_string(g));
        auto random = [&](int g) {
            std::vector<double> v(CSFBasis(strings, g, 1).size());
            for (double& x : v) x = normal(g_random);
            return v;
        };
        auto full = [&](int g, const std::vector<double>& v) {
            const CSFBasis b(strings, g, 1);
            std::vector<double> d;
            b.to_determinants(v, d);
            return b.full_vector(d);
        };
        for (int g = 0; g < c.order; ++g) {
            const CSFBasis basis(strings, g, 2);
            if (basis.size() == 0) continue;
            const std::vector<double> x = random(g), y = random(g);
            std::vector<double> d, back, w, Hy;
            basis.to_determinants(y, d);
            basis.from_determinants(d, back);
            for (std::size_t i = 0; i < y.size(); ++i) there_and_back = std::max(there_and_back, std::fabs(back[i] - y[i]));
            SymmetricOperator(strings, H, 0, c.na == c.nb, 2, 4e9).apply(g, d, w);
            basis.from_determinants(w, Hy);
            const std::vector<double> fx = full(g, x), fy = full(g, y);
            // <x|H|y> with the densities of the determinant code; S^2 of x; H of single CSFs
            const double by_determinants = contract(fci_spin_densities(static_cast<int>(n), c.na, c.nb, fx, fy, 1), H);
            hc = std::max(hc, std::fabs(std::inner_product(x.begin(), x.end(), Hy.begin(), 0.0) - by_determinants));
            const SODensities dx = fci_spin_densities(static_cast<int>(n), c.na, c.nb, fx, fx, 1);
            double exchange = 0.0;
            for (std::size_t p = 0; p < n; ++p)
                for (std::size_t q = 0; q < n; ++q) exchange += dx.Gab[((p * n + q) * n + q) * n + p];
            const double norm = std::inner_product(x.begin(), x.end(), x.begin(), 0.0);
            spin = std::max(spin, std::fabs(S * (S + 1.0) + c.nb - exchange / norm - S * (S + 1.0)));
            const std::vector<double> hd = basis.diagonal(H);
            for (std::size_t i = 0; i < basis.size(); i += 1 + basis.size() / 5) {
                std::vector<double> e(basis.size(), 0.0);
                e[i] = 1.0;
                const std::vector<double> fe = full(g, e);
                diagonal = std::max(diagonal, std::fabs(hd[i] - contract(fci_spin_densities(static_cast<int>(n), c.na, c.nb, fe, fe, 1), H)));
            }
            // an operator of another representation, and the transition densities
            const int o = static_cast<int>(g_random() % static_cast<unsigned>(c.order)), t = g ^ o;
            const CSFBasis target(strings, t, 1);
            if (target.size() == 0) continue;
            const MOIntegrals O = integrals(o);
            const std::vector<double> z = random(t), fz = full(t, z);
            SymmetricOperator(strings, O, o, c.na == c.nb, 1, 4e9).apply(g, d, w);
            target.from_determinants(w, Hy);
            const SODensities reference = fci_spin_densities(static_cast<int>(n), c.na, c.nb, fz, fy, 1);
            perturbed = std::max(perturbed, std::fabs(std::inner_product(z.begin(), z.end(), Hy.begin(), 0.0) - contract(reference, O)));
            CSFVector a, b;
            a.parts = {{t, z}};
            b.parts = {{g, y}};
            const SODensities mine = csf_spin_densities(state, a, b, 2);
            const std::vector<double>*const blocks[3][2] = {{&mine.Gaa, &reference.Gaa}, {&mine.Gbb, &reference.Gbb}, {&mine.Gab, &reference.Gab}};
            for (const auto& [u, v] : blocks)
                for (std::size_t i = 0; i < u->size(); ++i) densities = std::max(densities, std::fabs((*u)[i] - (*v)[i]));
        }
    }
    check_near("CSFs -> determinants -> CSFs", there_and_back, 0.0, 1e-12);
    check_near("S^2 of random CSF vectors", spin, 0.0, 1e-10);
    check_near("<x|H|y>, CSFs - determinants", hc, 0.0, 1e-9);
    check_near("<x|O|y>, operator of another representation", perturbed, 0.0, 1e-9);
    check_near("diagonal elements", diagonal, 0.0, 1e-10);
    check_near("transition densities", densities, 0.0, 1e-10);
    std::printf("Random vectors: round trip %.1e, S^2 %.1e, H c %.1e, other operators %.1e, diagonal %.1e, densities %.1e\n", there_and_back, spin, hc,
                perturbed, diagonal, densities);
}

// ---- groups

static void test_groups(const json& ref) {
    // every molecule of the reference data in its own and in a turned orientation: group, numbers of functions
    for (const json& c : ref["states"]) {
        if (c["multiplicity"] != c["multiplicity"]) continue;
        const Molecule mol = molecule_of(c["atoms_angstrom"], c["charge"], c["name"]);
        for (const Molecule& m : {mol, turned(mol)}) {
            const AbelianGroup g = abelian_group(m);
            if (g.name != c["group"]) std::printf("FAIL %s: group %s\n", c["name"].get<std::string>().c_str(), g.name.c_str());
            CHECK(g.name == c["group"] && g.deviation() < 1e-9);
            std::vector<std::string> names;
            for (const auto& [name, e] : c["energies"].items()) {
                (void)e;
                CHECK(g.index(name) >= 0);
            }
            CHECK(g.irreps.size() == c["energies"].size());
            const BasisSet b = basis_of(m, c["basis"]);
            const std::vector<int> f = functions_per_irrep(g, m, b);
            CHECK(std::accumulate(f.begin(), f.end(), 0) == b.n_functions);
        }
    }
    auto custom = [](const json& atoms) { return molecule_of(atoms, 0, "test"); };
    const json water = {{"O", 0, 0, 0.1173}, {"H", 0, 0.7572, -0.4692}, {"H", 0, -0.7572, -0.4692}};
    // tolerance: coordinates rounded to four decimals are symmetric within 1e-3 bohr, not within 1e-8
    json rounded = water;
    rounded[1][2] = 0.7573;
    const Molecule near = custom(rounded);
    CHECK(abelian_group(near).name == "C2v" && abelian_group(near, 1e-8).name == "Cs");
    double shift = 0.0;
    const Molecule exact = symmetrised(near, abelian_group(near), &shift);
    CHECK(abelian_group(exact, 1e-8).name == "C2v");
    CHECK(shift > 1e-5 && shift < 2e-4);
    json far = water;
    far[1][2] = 0.76;
    CHECK(abelian_group(custom(far)).name == "Cs");
    // names of representations in any case; the double prime
    const AbelianGroup cs = abelian_group(custom(far));
    CHECK(cs.index("A''") == 1 && cs.index("a\"") == 1 && cs.index("A'") == 0 && cs.index("B1") == -1);
    // an electric field keeps the operations that leave it as it is
    const Axis3 along{0.0, 0.0, 0.01}, across{0.01, 0.0, 0.0}, any{0.01, 0.02, 0.03};
    CHECK(abelian_group(custom(water), 1e-3, &along).name == "C2v");
    CHECK(abelian_group(custom(water), 1e-3, &across).name == "Cs" && abelian_group(custom(water), 1e-3, &any).name == "C1");
    // restriction to a subgroup: B1u of D2h (z) is A1 of C2v with the same axis
    const Molecule n2 = custom(json{{"N", 0, 0, 0}, {"N", 0, 0, 1.1}});
    const AbelianGroup d2h = abelian_group(n2);
    CHECK(d2h.name == "D2h" && d2h.linear && d2h.linear_species(d2h.index("B1g")) == "Σg⁻ or Δg");
    const AbelianGroup c2v = abelian_group(n2, 1e-3, &along);
    CHECK(c2v.name == "C2v");
    const std::vector<int> r = restriction(d2h, subgroup(d2h, n2, 1e-3, &along));
    CHECK(r[static_cast<std::size_t>(d2h.index("B1u"))] == 0 && r[static_cast<std::size_t>(d2h.index("Ag"))] == 0 && r[static_cast<std::size_t>(d2h.index("Au"))] == 1);
    // Mulliken's axes: planar molecules have x perpendicular to the plane; ethylene: z along C=C
    const json ethylene = {{"C", 0.665, 0, 0}, {"C", -0.665, 0, 0}, {"H", 1.23, 0.92, 0}, {"H", 1.23, -0.92, 0}, {"H", -1.23, 0.92, 0}, {"H", -1.23, -0.92, 0}};
    const AbelianGroup e = abelian_group(custom(ethylene));
    CHECK(e.name == "D2h" && std::fabs(std::fabs(e.axes[2][0]) - 1.0) < 1e-9 && std::fabs(std::fabs(e.axes[0][2]) - 1.0) < 1e-9);
    // Full-CI states and normal modes have the same axes, also where Mulliken's rules leave a tie (CH2F2)
    const json ch2f2 = {{"C", 0, 0, 0.503}, {"F", 0, 1.11, -0.29}, {"F", 0, -1.11, -0.29}, {"H", 0.908, 0, 1.106}, {"H", -0.908, 0, 1.106}};
    const Molecule f2 = custom(ch2f2);
    const AbelianGroup gf = abelian_group(f2);
    const PointGroup pg = point_group(f2);
    CHECK(gf.name == "C2v" && pg.name == "C2v");
    for (const auto& op : pg.operations)
        if (op.symmetry_class == "sigma_v'") {
            const Axis3 x = gf.axes[0];  // sigma_v'(yz) changes the sign of x
            double image = 0.0;
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j) image += x[i] * op.R[i][j] * x[j];
            check_near("sigma_v'(yz) of the normal modes", image, -1.0, 1e-9);
        }
}

// ---- energies of every representation

static std::vector<std::string> references_of(int multiplicity) {
    return multiplicity == 1 ? std::vector<std::string>{"RHF", "UHF"} : std::vector<std::string>{"ROHF", "UHF"};
}

static void test_states(const json& ref, bool larger) {
    int energies = 0;
    double worst = 0.0;
    for (const json& c : ref["states"]) {
        if ((c["determinants"].get<double>() > 200000.0) != larger) continue;
        const int multiplicity = c["multiplicity"];
        const std::string name = c["name"].get<std::string>() + " (multiplicity " + std::to_string(multiplicity) + ")";
        const Molecule mol = molecule_of(c["atoms_angstrom"], c["charge"], c["name"]);
        const bool stretched = contains(name, "stretched");
        double lowest = 0.0;
        for (const auto& [irrep, e] : c["energies"].items())
            if (!e.is_null()) lowest = std::min(lowest, e.get<double>());
        const std::vector<std::string> references = references_of(multiplicity);
        for (std::size_t k = 0; k < references.size(); ++k) {
            if (larger && k > 0) break;
            const Molecule m = k == 0 ? mol : turned(mol);
            const BasisSet b = basis_of(m, c["basis"]);
            ElectronicOptions o = options_of(references[k], multiplicity);
            // the lowest state of all representations
            const SinglePoint sp = run_single_point(m, b, "FCI", o);
            CHECK(sp.converged && sp.fci->csf_vectors && sp.fci->group == c["group"]);
            check_near(name + " " + references[k] + ", lowest state", sp.energy, lowest, 1e-9);
            worst = std::max(worst, std::fabs(sp.energy - lowest));
            ++energies;
            // several stretched bonds (F29-01, F29-05): both codes also with the threshold of a single point of psilab. Their
            // representations can be only 1e-8 E_h apart.
            for (const char* algorithm : {"csf", "determinants"}) {
                if (!stretched) break;
                ElectronicOptions s = o;
                s.fci_residual_tol = 1e-6;
                s.full_ci.algorithm = algorithm;
                const SinglePoint one = run_single_point(m, b, "FCI", s);
                CHECK(one.converged);
                check_near(name + " " + references[k] + ", lowest state, residual 1e-6, " + algorithm, one.energy, lowest, 1e-9);
            }
            CHECK(std::fabs(c["energies"][sp.fci->representation].get<double>() - lowest) < 1e-7);  // also of a degenerate level
            double csfs = 0.0;
            for (const FCIRepresentation& r : sp.fci->representations) {
                csfs += r.csfs;
                CHECK(r.determinants == c["representation_determinants"][r.name].get<double>());
                const json& e = c["energies"][r.name];
                CHECK((r.csfs == 0.0) == e.is_null());
                if (e.is_null()) continue;
                CHECK(r.searched && (r.converged || r.excluded));
                if (r.converged) check_near(name + " " + r.name, r.energy, e.get<double>(), 1e-8);
                else CHECK(r.energy > e.get<double>() - 1e-9 && e.get<double>() > lowest + (stretched ? 1e-9 : 1e-7));  // from above; really higher
            }
            check_near(name + ": Weyl-Paldus", csfs, csf_count(sp.fci->orbitals, sp.fci->alpha + sp.fci->beta, sp.fci->spin), 1e-10 * csfs);
            CHECK(sp.fci->history.size() == static_cast<std::size_t>(sp.fci->iterations));
            check_near(name + " natural occupations", std::accumulate(sp.fci->natural_occupations.begin(), sp.fci->natural_occupations.end(), 0.0),
                       sp.fci->alpha + sp.fci->beta, 1e-9);
            // every representation by itself; the determinant code restricted to it
            for (const auto& [irrep, e] : c["energies"].items()) {
                o.full_ci.irrep = irrep;
                if (e.is_null()) {
                    bool refused = false;
                    try {
                        run_single_point(m, b, "FCI", o);
                    } catch (const std::exception& x) {
                        refused = contains(x.what(), "in the representation " + irrep);
                    }
                    CHECK(refused);
                    continue;
                }
                const SinglePoint one = run_single_point(m, b, "FCI", o);
                CHECK(one.converged && one.fci->chosen && one.fci->representation == irrep);
                check_near(name + " " + references[k] + " " + irrep, one.energy, e.get<double>(), 1e-9);
                worst = std::max(worst, std::fabs(one.energy - e.get<double>()));
                ++energies;
                if (k == 0 && c["determinants"].get<double>() < 5000.0) {
                    ElectronicOptions d = o;
                    d.full_ci.algorithm = "determinants";
                    const SinglePoint det = run_single_point(m, b, "FCI", d);
                    CHECK(!det.fci->csf_vectors && det.fci->representation == irrep);
                    check_near(name + " " + irrep + ", determinants", det.energy, e.get<double>(), 1e-9);
                }
                if (stretched) {
                    ElectronicOptions s = o;
                    s.fci_residual_tol = 1e-6;
                    const SinglePoint rough = run_single_point(m, b, "FCI", s);
                    CHECK(rough.converged);
                    check_near(name + " " + references[k] + " " + irrep + ", residual 1e-6", rough.energy, e.get<double>(), 1e-9);
                }
            }
        }
    }
    std::printf("Representations against PySCF: %d energies, largest difference %.1e E_h\n", energies, worst);
    CHECK(energies > (larger ? 3 : 200));
}

// ---- derivatives of chosen states

static void test_derivatives(const json& ref) {
    for (const json& c : ref["derivatives"]) {
        const std::string name = c["name"];
        const int multiplicity = c["multiplicity"];
        const Molecule mol = molecule_of(c["atoms_angstrom"], c["charge"], name);
        const std::vector<std::string> references = references_of(multiplicity);
        for (std::size_t k = 0; k < references.size(); ++k) {
            // the second time from coordinates rounded to four decimals (Å): made symmetric before the calculation
            Molecule m = mol;
            if (k == 1)
                for (Atom& a : m.atoms)
                    for (double& x : a.position) x = std::round(x * kBohrInAngstrom * 1e4) / 1e4 / kBohrInAngstrom + (a.Z == 1 ? 0.0 : 3e-5);
            ElectronicOptions o = options_of(references[k], multiplicity);
            o.full_ci.irrep = c["irrep"];
            m = symmetric_geometry(m, o.full_ci);
            const HessianResult h = run_hessian(m, basis_of(m, c["basis"]), "FCI", o);
            const GradientResult& g = h.reference;
            CHECK(h.analytic && g.analytic && g.point.fci->representation == c["irrep"] && g.point.fci->chosen);
            // the shift of rounded coordinates changes the derivatives by up to 1e-4
            const double loose = k == 0 ? 1.0 : 200.0;
            check_near(name + " energy", g.point.energy, c["energy"], 1e-9 * (k == 0 ? 1.0 : 1e5));
            double dg = 0.0, dh = 0.0, dm = 0.0;
            const auto Q = c["directions"].get<std::vector<std::vector<double>>>();
            const auto want = c["second_derivatives"].get<std::vector<std::vector<double>>>();
            for (std::size_t i = 0; i < Q.size(); ++i) {
                dg = std::max(dg, std::fabs(std::inner_product(Q[i].begin(), Q[i].end(), g.gradient.begin(), 0.0) - c["gradient"][i].get<double>()));
                for (std::size_t j = 0; j < Q.size(); ++j) {
                    double v = 0.0;
                    for (std::size_t x = 0; x < Q[i].size(); ++x)
                        for (std::size_t y = 0; y < Q[j].size(); ++y) v += Q[i][x] * h.hessian(x, y) * Q[j][y];
                    dh = std::max(dh, std::fabs(v - want[i][j]));
                }
            }
            for (std::size_t x = 0; x < 3; ++x) dm = std::max(dm, std::fabs(g.dipole[x] - c["dipole"][x].get<double>()));
            check_near(name + " " + references[k] + " gradient", dg, 0.0, 1e-7 * (k == 0 ? 1.0 : 5e3));
            check_near(name + " " + references[k] + " Hessian", dh, 0.0, 1e-5 * loose);
            check_near(name + " " + references[k] + " dipole moment", dm, 0.0, 1e-7 * (k == 0 ? 1.0 : 5e3));
            // dipole derivatives against differences of dipole moments along the totally symmetric directions
            double dd = 0.0;
            int symmetric_directions = 0;
            const AbelianGroup group = abelian_group(m);
            for (std::vector<double> q : vibrational_directions(m)) {
                symmetrise_gradient(group, q);
                const double norm = std::sqrt(std::inner_product(q.begin(), q.end(), q.begin(), 0.0));
                if (norm < 0.3) continue;
                ++symmetric_directions;
                std::array<double, 3> mu[2];
                for (int s = 0; s < 2; ++s) {
                    Molecule moved = m;
                    for (std::size_t x = 0; x < q.size(); ++x) moved.atoms[x / 3].position[x % 3] += (s ? -0.002 : 0.002) * q[x] / norm;
                    mu[s] = run_gradient(moved, basis_of(moved, c["basis"]), "FCI", o).dipole;
                }
                for (std::size_t x = 0; x < 3; ++x) {
                    double v = 0.0;
                    for (std::size_t i = 0; i < q.size(); ++i) v += h.dipole_derivatives[i][x] * q[i] / norm;
                    dd = std::max(dd, std::fabs(v - (mu[0][x] - mu[1][x]) / 0.004));
                }
            }
            CHECK(symmetric_directions > 0);
            check_near(name + " " + references[k] + " dipole derivatives", dd, 0.0, 2e-4);
            std::printf("  %-10s %-4s %s of %s: gradient %.1e, Hessian %.1e, dipole moment %.1e, derivatives %.1e\n", name.c_str(), references[k].c_str(),
                        g.point.fci->representation.c_str(), g.point.fci->group.c_str(), dg, dh, dm, dd);
        }
    }
}

// ---- nearly symmetric geometries, fields, degenerate states

static void test_near_symmetry() {
    const json water = {{"O", 0, 0, 0.1173}, {"H", 0, 0.7572, -0.4692}, {"H", 0, -0.7572, -0.4692}};
    for (int multiplicity : {1, 3})
        for (double moved : {1e-8, 1e-6, 1e-5, 1e-4, 5e-4}) {
            Molecule m = molecule_of(water, 0, "H2O");
            m.atoms[1].position[1] += moved;
            m.atoms[2].position[0] += 0.5 * moved;
            ElectronicOptions o = options_of(multiplicity == 1 ? "RHF" : "UHF", multiplicity);
            const BasisSet b = basis_of(m, "STO-3G");
            const GradientResult g = run_gradient(m, b, "FCI", o);
            const SinglePoint sp = run_single_point(m, b, "FCI", o);
            ElectronicOptions od = o;
            od.full_ci.algorithm = "determinants";
            const GradientResult d = run_gradient(m, b, "FCI", od);
            const std::string name = "H2O moved by " + std::to_string(moved * 1e6) + "e-6 bohr";
            check_near(name + " energy", sp.energy, d.point.energy, 1e-9);
            check_near(name + " energy with all integrals", g.point.energy, d.point.energy, 1e-10);
            double dg = 0.0;
            for (std::size_t i = 0; i < g.gradient.size(); ++i) dg = std::max(dg, std::fabs(g.gradient[i] - d.gradient[i]));
            check_near(name + " gradient", dg, 0.0, 2e-8);
            CHECK(sp.fci->group == "C2v" && (moved < 1e-7 || sp.fci->asymmetry > 0.4 * moved));
            if (moved > 1e-5) CHECK(!g.point.fci->exact_group.empty());
        }
    // Rounded coordinates of rings in degenerate states: a partner 2e-8 to 2e-7 E_h higher in another representation of C2v (H3 with
    // 4 A, H5+ with 1.5 A and H5 with 3 A), with which the rounding mixes the state. Charge, multiplicity, reference; atoms
    const json rings = json::parse(R"([
        [[0, 2, "ROHF"], [["H", 1.525, -0.417, 1.383], ["H", -1.785, 1.601, 0.398], ["H", -1.181, -2.078, -1.05]]],
        [[1, 1, "RHF"], [["H", -0.73608, 0.06166, 2.07307], ["H", 0.13816, -0.73198, 1.14795], ["H", -0.29793, -0.44844, -0.25897], ["H", -1.44169, 0.52044, -0.20338], ["H", -1.71248, 0.83569, 1.2379]]],
        [[0, 2, "UHF"], [["H", -0.43414, -0.58454, 1.71045], ["H", 2.41967, -0.02418, 0.9744], ["H", 2.80388, -0.79314, -1.89981], ["H", 0.18753, -1.82874, -2.94012], ["H", -1.81368, -1.69982, -0.70885]]]
    ])");
    for (const json& c : rings) {
        const Molecule ring = molecule_of(c[1], c[0][0], "ring");
        ElectronicOptions r = options_of(c[0][2], c[0][1]);
        // The UHF iterations of the ring of H5 depend on the last bits of the Fock matrices (threads, matrix library) and find one of
        // several solutions (with DIIS alone often after more than 100 iterations, at most 749 in 2100 runs with atoms moved by 1e-13
        // bohr; since 29.0 run_scf switches to the quadratically convergent SCF). Full-CI gives the same energy from each of them.
        r.threads = 1;
        const SinglePoint csf = run_single_point(ring, basis_of(ring, "STO-3G"), "FCI", r);
        r.full_ci.algorithm = "determinants";
        const SinglePoint determinants = run_single_point(ring, basis_of(ring, "STO-3G"), "FCI", r);
        CHECK(csf.converged && determinants.converged);
        check_near("ring of " + std::to_string(ring.atoms.size()) + " H atoms, rounded", csf.energy, determinants.energy, 1e-9);
    }
    // a chosen representation needs an exactly symmetric geometry; a wrong name lists the right ones
    Molecule m = molecule_of(water, 0, "H2O");
    m.atoms[1].position[1] += 1e-4;
    ElectronicOptions o = options_of("RHF", 1);
    o.full_ci.irrep = "B1";
    for (const char* irrep : {"B1", "B1u"}) {
        o.full_ci.irrep = irrep;
        std::string why;
        try {
            run_single_point(m, basis_of(m, "STO-3G"), "FCI", o);
        } catch (const std::exception& e) {
            why = e.what();
        }
        CHECK(contains(why, irrep == std::string("B1") ? "exact symmetry C2v" : "C2v: A1, A2, B1, B2"));
    }
}

static void test_fields() {
    const json atoms = {{"Li", 0, 0, 0}, {"H", 0, 0, 1.6}};
    const Molecule m = molecule_of(atoms, 0, "LiH");
    const BasisSet b = basis_of(m, "6-31G");
    for (const std::array<double, 3>& field : {std::array<double, 3>{0, 0, 0.01}, std::array<double, 3>{0.01, 0, 0}, std::array<double, 3>{0.01, 0.005, -0.02}}) {
        ElectronicOptions o = options_of("RHF", 1);
        o.field = field;
        const SinglePoint csf = run_single_point(m, b, "FCI", o);
        o.full_ci.algorithm = "determinants";
        check_near("LiH in a field", csf.energy, run_single_point(m, b, "FCI", o).energy, 1e-10);
        CHECK(csf.fci->group == (field[0] == 0.0 ? "C2v" : "Cs"));
    }
}

static json triangle(double side) {
    return {{"H", 0.0, 0.0, 0.0}, {"H", side, 0.0, 0.0}, {"H", 0.5 * side, std::sqrt(0.75) * side, 0.0}};
}

// 29.0: until 28.0 the Hessian of a Jahn-Teller state was a set of meaningless numbers (6.8e10i cm-1 for H3)
static void test_degenerate_states() {
    const Molecule h3 = molecule_of(triangle(0.9), 0, "H3");
    for (const char* algorithm : {"csf", "determinants"})
        for (const char* reference : {"UHF", "ROHF"}) {
            ElectronicOptions o = options_of(reference, 2);
            o.full_ci.algorithm = algorithm;
            const BasisSet b = basis_of(h3, "STO-3G");
            std::string why;
            try {
                run_hessian(h3, b, "FCI", o);
            } catch (const std::exception& e) {
                why = e.what();
            }
            CHECK(contains(why, "Jahn–Teller effect") && contains(why, "no harmonic wavenumbers"));
            HessianOptions ho;
            ho.analytic_only = true;
            const HessianResult r = run_hessian(h3, b, "FCI", o, ho);  // the initial Hessian of an optimisation: a model Hessian
            CHECK(!r.analytic && contains(r.numerical_reason, "Jahn–Teller effect"));
        }
    // a degenerate state whose partner no displacement reaches: 2Pi of NO
    const Molecule no = molecule_of(json{{"N", 0, 0, 0}, {"O", 0, 0, 1.15}}, 0, "NO");
    double csf = 0.0;
    for (const char* algorithm : {"csf", "determinants"}) {
        ElectronicOptions o = options_of("ROHF", 2);  // the UHF iterations do not converge here
        o.full_ci.algorithm = algorithm;
        const HessianResult r = run_hessian(no, basis_of(no, "STO-3G"), "FCI", o);
        CHECK(r.analytic);
        if (csf == 0.0) {
            csf = r.hessian(2, 2);
            const FCIResultGeneral& f = *r.reference.point.fci;
            CHECK(f.representation[0] == 'B' && f.species == "Π or Φ");
            CHECK(std::count_if(f.representations.begin(), f.representations.end(), [](const auto& p) { return p.degenerate; }) == 1);
        } else {
            check_near("NO Hessian", csf, r.hessian(2, 2), 1e-7);
        }
    }
    // 1D of an atom: two components in Ag; one of B1g, B2g, B3g is reported, which contains the level once
    const Molecule c = molecule_of(json{{"C", 0, 0, 0}}, 0, "C");
    for (const char* basis : {"STO-3G", "6-31G"}) {
        const SinglePoint sp = run_single_point(c, basis_of(c, basis), "FCI", options_of("RHF", 1));
        CHECK(sp.fci->representation.size() == 3 && sp.fci->representation[0] == 'B' && sp.fci->representation[2] == 'g');
        CHECK(std::count_if(sp.fci->representations.begin(), sp.fci->representations.end(), [](const auto& p) { return p.degenerate; }) == 3);
    }
}

// Slightly bent linear molecules: the gradient has the symmetry of the nuclei only, also if no integral shows it (H4 with s
// functions); the two components of a Pi state (BeH2, 3Pi) are split by less than the rounding errors or just above them
static void test_almost_linear() {
    const json chain = {{"H", 0, 0, -1.2}, {"H", 0, 0, -0.3}, {"H", 0, 0, 0.5}, {"H", 0, 0, 1.2}};
    for (double bend : {2e-4, 1e-6}) {
        Molecule m = molecule_of(chain, 0, "H4");
        m.atoms[1].position[0] += bend;
        m.atoms[2].position[1] += 1.5 * bend;
        ElectronicOptions o = options_of("RHF", 1);
        const BasisSet b = basis_of(m, "STO-3G");
        const GradientResult csf = run_gradient(m, b, "FCI", o);
        o.full_ci.algorithm = "determinants";
        const GradientResult det = run_gradient(m, b, "FCI", o);
        double d = 0.0;
        for (std::size_t i = 0; i < csf.gradient.size(); ++i) d = std::max(d, std::fabs(csf.gradient[i] - det.gradient[i]));
        check_near("H4 chain bent by " + std::to_string(bend * 1e6) + "e-6 bohr, gradient", d, 0.0, 1e-8);
        CHECK(std::fabs(det.gradient[3]) > 1e-3 * bend && std::fabs(det.gradient[7]) > 1e-3 * bend);  // forces that the linear molecule does not have
    }
    auto wavenumbers = [](const json& atoms, int multiplicity, const char* algorithm, const char* hessian) {
        const json r = run_json({{"method", "FCI"}, {"basis", "STO-3G"}, {"printLevel", 1}, {"molecule", "custom"}, {"atoms", atoms}, {"job", "freq"}, {"reference", multiplicity == 1 ? "RHF" : "ROHF"},
                                 {"multiplicity", multiplicity}, {"scfStability", "off"}, {"fciAlgorithm", algorithm}, {"hessian", hessian}});
        std::vector<double> w;
        CHECK(r["error"].is_null());
        if (r["error"].is_null())
            for (const auto& mode : r["frequencies"]["modes"]) w.push_back(mode["wavenumber"]);
        return w;
    };
    auto atoms = [](const std::vector<std::pair<const char*, std::array<double, 3>>>& list) {
        json j = json::array();
        for (const auto& [symbol, x] : list) j.push_back({{"symbol", symbol}, {"x", x[0]}, {"y", x[1]}, {"z", x[2]}});
        return j;
    };
    const json bent = atoms({{"H", {0.1, -0.2, 0.3}}, {"H", {-0.70539, -0.6266, 0.29788}}, {"H", {-1.38494, -0.98656, 0.29608}}, {"H", {-2.00771, -1.31643, 0.29444}}});
    const std::vector<double> analytic = wavenumbers(bent, 1, "csf", "analytic");
    for (const char* algorithm : {"csf", "determinants"}) {
        const std::vector<double> numerical = wavenumbers(bent, 1, algorithm, "numerical");
        CHECK(numerical.size() == 7 && analytic.size() == 7);
        for (std::size_t k = 0; k < std::min(numerical.size(), analytic.size()); ++k)
            check_near(std::string("H4 chain, numerical Hessian, ") + algorithm, numerical[k], analytic[k], 0.5);
    }
    const double R = 1.324;
    const std::vector<double> linear = wavenumbers(atoms({{"H", {0, 0, R}}, {"Be", {0, 0, 0}}, {"H", {0, 0, -R}}}), 3, "csf", "analytic");
    CHECK(linear.size() == 4 && linear[0] < -1000.0 && linear[1] < 0.0 && linear[1] > -1000.0);
    for (const char* algorithm : {"csf", "determinants"})
        for (double bend : {1e-4, 1e-5, 1e-6, 1e-7}) {
            // resolved: the lower surface, on which both bends have the lower curvature; not resolved: the linear molecule
            const std::vector<double> w = wavenumbers(atoms({{"H", {0.6 * bend, 0.8 * bend, R}}, {"Be", {0, 0, 0}}, {"H", {0, 0, -R}}}), 3, algorithm, "analytic");
            CHECK(w.size() == 4);
            for (std::size_t k = 0; k < std::min(w.size(), linear.size()); ++k)
                check_near("BeH2 bent by " + std::to_string(bend * 1e7) + "e-7, " + algorithm, w[k], linear[k == 1 && bend > 5e-6 ? 0 : k], 0.5);
        }
    // two components of a Pi state that no displacement and no field mixes, in orbitals that mix them (rounding errors)
    const json beh = atoms({{"Be", {0.38080100243428583, -0.33693447271750676, -0.491326827354615}}, {"H", {-0.1808010024342858, -0.06306552728249329, 1.091326827354615}}});
    const std::vector<double> first = wavenumbers(beh, 4, "csf", "analytic"), second = wavenumbers(beh, 4, "determinants", "analytic");
    CHECK(first.size() == 1 && second.size() == 1);
    if (first.size() == 1 && second.size() == 1) check_near("BeH quartet, both codes", second[0], first[0], 1e-3);
}

// ---- jobs, estimates and the interface

static json input(const json& more) {
    json j = {{"method", "FCI"}, {"basis", "STO-3G"}, {"printLevel", 1}};
    j.update(more);
    return j;
}
static json atoms_json(const json& atoms) {
    json list = json::array();
    for (const auto& a : atoms)
        list.push_back({{"symbol", a[0]}, {"Z", atomic_number(a[0].get<std::string>())}, {"x", a[1]}, {"y", a[2]}, {"z", a[3]}});
    return list;
}

static void test_jobs() {
    // keys of the result; the input repeats the new keys only if they are given
    const json water = run_json(input({{"molecule", "H2O"}}));
    const json& f = water["fullCI"];
    CHECK(water["error"].is_null() && f["algorithm"] == "csf" && f["representation"] == "A1" && f["group"] == "C2v" && !f["representationChosen"].get<bool>());
    CHECK(!water["input"].contains("fciIrrep") && !water["input"].contains("fciAlgorithm"));
    CHECK(f["representations"].size() == 4 && f["ciOrbitals"].size() == 7 && f["history"].size() == f["iterations"].get<std::size_t>());
    CHECK(water["estimate"]["fci"]["representations"].size() == 4 && water["estimate"]["fci"]["largestDeterminants"] == 133.0);
    CHECK(contains(water["output"].get<std::string>(), "    representation A1\n") && contains(water["output"].get<std::string>(), "    representation B2\n"));
    // optimisation and wavenumbers of the lowest 1B1 state: linear within C2v, so a saddle point
    const json b1 = run_json(input({{"molecule", "H2O"}, {"job", "opt+freq"}, {"fciIrrep", "b1"}}));
    CHECK(b1["error"].is_null() && b1["fullCI"]["representation"] == "B1" && b1["input"]["fciIrrep"] == "b1");
    // scans: the group is that of all points. One O-H bond: Cs; the angle: C2v; H2O2, dihedral angle: C2
    const json wrong = run_json(input({{"molecule", "H2O"}, {"job", "scan"}, {"scan", "1 2 S 2 0.1"}, {"fciIrrep", "B1"}}));
    CHECK(contains(error_of(wrong), "of the group Cs that all points of the scan have") && contains(error_of(wrong), "Cs: A', A''"));
    const json bond = run_json(input({{"molecule", "H2O"}, {"job", "scan"}, {"scan", "1 2 S 2 0.1"}, {"fciIrrep", "A''"}, {"scfStability", "off"}}));
    CHECK(bond["error"].is_null() && bond["scan"]["points"].size() == 3 && bond["fullCI"]["group"] == "Cs" && bond["estimate"]["fci"]["group"] == "Cs");
    const json angle = run_json(input({{"molecule", "H2O"}, {"job", "scan"}, {"scan", "2 1 3 S 1 5"}, {"fciIrrep", "B1"}, {"scfStability", "off"}}));
    CHECK(angle["error"].is_null() && angle["fullCI"]["group"] == "C2v");
    const json h2o2 = run_json(input({{"molecule", "H2O2"}, {"job", "scan"}, {"scan", "3 1 2 4 S 1 5"}, {"fciIrrep", "B"}, {"estimateOnly", true}}));
    CHECK(h2o2["refusal"].is_null() && h2o2["estimate"]["fci"]["group"] == "C2" && h2o2["estimate"]["fci"]["representations"][1]["name"] == "B");
    // numerical derivatives: only for the lowest state
    const json numerical = run_json(input({{"molecule", "H2O"}, {"job", "freq"}, {"fciIrrep", "B1"}, {"hessian", "numerical"}}));
    CHECK(contains(error_of(numerical), "numerical derivatives are possible for the lowest state only"));
    const json lowest = run_json(input({{"molecule", "H2O"}, {"job", "freq"}, {"fciIrrep", "A1"}, {"hessian", "numerical"}}));
    const json analytic = run_json(input({{"molecule", "H2O"}, {"job", "freq"}}));
    CHECK(lowest["error"].is_null() && analytic["error"].is_null());
    for (std::size_t k = 0; k < 3; ++k)
        check_near("H2O wavenumbers, numerical - analytic", lowest["frequencies"]["modes"][k]["wavenumber"].get<double>(),
                   analytic["frequencies"]["modes"][k]["wavenumber"].get<double>(), 0.2);
    // Full-CI as the single-point method of another optimisation
    const json single = run_json(input({{"molecule", "H2O"}, {"method", "HF"}, {"job", "opt+freq+sp"}, {"spMethod", "FCI"}, {"fciIrrep", "B1"}}));
    CHECK(single["error"].is_null() && single["fullCI"]["representation"] == "B1" && single["fullCI"]["representationChosen"].get<bool>());
    // a representation without a state of this spin is refused before the SCF and not offered
    for (const char* algorithm : {"csf", "determinants"}) {
        const json none = run_json(input({{"molecule", "H2"}, {"fciIrrep", "B1g"}, {"fciAlgorithm", algorithm}}));
        CHECK(contains(error_of(none), "no configuration state function of this spin (S = 0) in the representation B1g") && none["rhf"].is_null());
    }
    const json h2 = run_json(input({{"molecule", "H2"}, {"estimateOnly", true}}));
    CHECK(h2["job"]["estimate"]["fciGroup"] == "D2h" && h2["job"]["estimate"]["fciRepresentations"] == json({"Ag", "B1u"}));
    CHECK(contains(h2["report"].get<std::string>(), "representations of D2h to choose from (fci_irrep): Ag, B1u\n"));
    CHECK(!run_json({{"molecule", "H2"}, {"estimateOnly", true}})["job"]["estimate"].contains("fciRepresentations"));
    // the determinant code: the same weight of the UHF determinant; Hessians of the lowest state only
    const json weights = {{"molecule", "H2O"}, {"multiplicity", 3}, {"reference", "UHF"}, {"fciIrrep", "B1"}};
    json by_determinants = weights;
    by_determinants["fciAlgorithm"] = "determinants";
    const json csf = run_json(input(weights)), det = run_json(input(by_determinants));
    check_near("weight of the UHF determinant, both codes", csf["fullCI"]["hfWeight"].get<double>(), det["fullCI"]["hfWeight"].get<double>(), 1e-7);
    by_determinants = {{"molecule", "H2O"}, {"job", "freq"}, {"fciIrrep", "B1"}, {"fciAlgorithm", "determinants"}};
    CHECK(contains(error_of(run_json(input(by_determinants))), "use fci_algorithm = csf"));
    // rounded coordinates: the shift is reported
    const json rounded = run_json(input({{"molecule", "custom"}, {"fciIrrep", "B1"},
                                         {"atoms", atoms_json({{"O", 0, 0, 0.1178}, {"H", 0, 0.7555, -0.4712}, {"H", 0, -0.7554, -0.4712}})}}));
    CHECK(rounded["error"].is_null() && rounded["notes"].size() == 1 && contains(rounded["notes"][0].get<std::string>(), "the exact symmetry C2v"));
    // errors
    CHECK(contains(error_of(run_json(input({{"molecule", "H2O"}, {"fciAlgorithm", "guga"}}))), "fciAlgorithm must be csf or determinants"));
    CHECK(contains(error_of(run_json(input({{"molecule", "H2O"}, {"fciIrrep", "E"}}))), "C2v: A1, A2, B1, B2"));
    CHECK(contains(error_of(run_json(input({{"molecule", "custom"}, {"atoms", atoms_json(triangle(0.9))}, {"multiplicity", 2}, {"job", "freq"}}))), "Jahn–Teller effect"));
}

// Coordinates (symbol, x, y, z in Angstrom) turned by random angles, moved and rounded.
static json turned_atoms(const json& atoms, int decimals) {
    std::uniform_real_distribution<double> angle(0.0, 6.0);
    double t[3] = {angle(g_random), angle(g_random), angle(g_random)};
    const double shift[3] = {0.3, -0.2, 0.5}, unit = std::pow(10.0, decimals);
    json out = json::array();
    for (const auto& a : atoms) {
        double v[3] = {a[1], a[2], a[3]};
        for (int k = 0; k < 3; ++k) {  // about z, x, y
            const std::size_t i = static_cast<std::size_t>(k), j = (i + 1) % 3;
            const double c = std::cos(t[k]), d = std::sin(t[k]), x = v[i], y = v[j];
            v[i] = c * x - d * y;
            v[j] = d * x + c * y;
        }
        json atom = {a[0]};
        for (int k = 0; k < 3; ++k) atom.push_back(std::round((v[k] + shift[k]) * unit) / unit);
        out.push_back(atom);
    }
    return out;
}

// Symmetric molecules in any orientation, and the group that optimisations and scans keep (found by an independent review)
static void test_symmetry_in_jobs() {
    auto job = [](const json& atoms, const json& more) {
        json j = input({{"molecule", "custom"}, {"atoms", atoms_json(atoms)}, {"scfStability", "off"}});
        j.update(more);
        return run_json(j);
    };
    auto possible = [](const json& r) { return r["error"].is_null() && r["refusal"].is_null() && r["job"]["estimate"]["refusal"].is_null(); };
    const json hcn = {{"H", 0, 0, -1.066}, {"C", 0, 0, 0}, {"N", 0, 0, 1.153}};
    const json c2h2 = {{"C", 0, 0, 0.6}, {"C", 0, 0, -0.6}, {"H", 0, 0, 1.66}, {"H", 0, 0, -1.66}};
    const double a = 1.09 / std::sqrt(3.0), pi = 3.14159265358979323846;
    const json ch4 = {{"C", 0, 0, 0}, {"H", a, a, a}, {"H", a, -a, -a}, {"H", -a, a, -a}, {"H", -a, -a, a}};
    json nh3 = {{"N", 0, 0, 0.38}}, bh3 = {{"B", 0, 0, 0}};
    for (int k = 0; k < 3; ++k) {
        nh3.push_back({"H", 0.94 * std::cos(2.0 * pi * k / 3.0), 0.94 * std::sin(2.0 * pi * k / 3.0), 0.0});
        bh3.push_back({"H", 1.19 * std::cos(2.0 * pi * k / 3.0), 1.19 * std::sin(2.0 * pi * k / 3.0), 0.0});
    }
    const json only = {{"estimateOnly", true}};
    for (int k = 0; k < 12; ++k) {
        const int decimals = 6 + k % 3 * 2;
        const json x = job(turned_atoms(hcn, decimals), only), y = job(turned_atoms(c2h2, decimals), only);
        CHECK(possible(x) && x["job"]["estimate"]["fciGroup"] == "C2v");
        CHECK(possible(y) && y["job"]["estimate"]["fciGroup"] == "D2h");
        CHECK(possible(job(turned_atoms(ch4, decimals), {{"estimateOnly", true}, {"fciIrrep", "B1"}})));
        CHECK(possible(job(turned_atoms(bh3, decimals), {{"estimateOnly", true}, {"fciIrrep", "A2"}})));
    }
    // steps in internal coordinates that are not symmetric themselves: H3+ (two bonds and an angle), H4 as a rectangle
    const json h3 = {{"H", 0.5, 0, 0}, {"H", -0.25, 0.4330127019, 0}, {"H", -0.25, -0.4330127019, 0}};
    json h4 = json::array();
    for (int k = 0; k < 4; ++k) h4.push_back({"H", 0.0, k < 2 ? 0.37 : -0.37, k % 2 ? -0.6 : 0.6});
    double auto_energy[2] = {0.0, 0.0};
    for (const char* irrep : {"", "A1"}) {
        json more = {{"job", "opt"}, {"charge", 1}};
        if (*irrep) more["fciIrrep"] = irrep;
        const json r = job(h3, more);
        CHECK(r["error"].is_null() && r["optimization"]["converged"].get<bool>());
        auto_energy[*irrep ? 1 : 0] = r["optimization"]["finalEnergy"];
    }
    check_near("H3+ optimised with a chosen representation", auto_energy[1], auto_energy[0], 1e-6);
    for (int k = 0; k < 2; ++k) {
        const json r = job(k ? turned_atoms(h4, 8) : h4, {{"job", "opt"}, {"fciIrrep", "Ag"}});
        CHECK(r["error"].is_null() && r["optimization"]["converged"].get<bool>() && r["fullCI"]["group"] == "D2h");
    }
    // a scan has the symmetry of all its points, whichever of the equivalent bonds is scanned
    for (int k = 2; k <= 4; ++k) {
        const std::string scan = "B 1 " + std::to_string(k) + " S 2 0.1";
        const json n = job(nh3, {{"job", "scan"}, {"scan", scan}, {"estimateOnly", true}}), b = job(bh3, {{"job", "scan"}, {"scan", scan}, {"estimateOnly", true}});
        CHECK(n["job"]["estimate"]["fciGroup"] == "Cs" && b["job"]["estimate"]["fciGroup"] == "C2v");
        const json c = job(ch4, {{"basis", "6-31G"}, {"job", "scan"}, {"scan", scan}, {"estimateOnly", true}});
        CHECK(possible(c) && c["job"]["estimate"]["fciGroup"] == "Cs");
    }
    // the names of the representations are those of a single point at the same geometry (planar C2v: x perpendicular to the plane)
    const json scanned = job(h4, {{"job", "scan"}, {"scan", "B 1 3 S 1 0.1"}, {"fciIrrep", "B2"}});
    CHECK(scanned["error"].is_null() && scanned["fullCI"]["group"] == "C2v");
    if (scanned["error"].is_null()) {
        json last = json::array();
        for (const auto& p : scanned["scan"]["points"].back()["geometry"]["atoms"]) last.push_back({p["symbol"], p["position"][0].get<double>() * kBohrInAngstrom, p["position"][1].get<double>() * kBohrInAngstrom,
                            p["position"][2].get<double>() * kBohrInAngstrom});
        const json single = job(last, {{"fciIrrep", "B2"}});
        CHECK(single["error"].is_null() && single["fullCI"]["group"] == "C2v");
        check_near("H4, B2: scan and single point", scanned["scan"]["points"].back()["energy"], single["fullCI"]["totalEnergy"], 1e-7);
    }
    // a relaxed scan in which the molecule becomes linear within 1e-6 bohr: the operations beyond C2v do not matter
    for (int k = 0; k < 3; ++k) {
        const json r = job(turned_atoms(h4, 8), {{"job", "scan"}, {"scan", "B 1 3 S 2 0.1"}, {"fciIrrep", "A1"}, {"optConvergence", "tight"}});
        CHECK(r["error"].is_null() && r["scan"]["points"].size() == 3);
        if (r["error"].is_null()) check_near("H4, A1: last point of the scan", r["scan"]["points"].back()["energy"], -2.25057977, 1e-6);
    }
    // an angle at exactly 180 degrees cannot be scanned (no displacement changes it), with any method; the atoms stay where they are
    const json stuck = job({{"Be", 0, 0, 0}, {"H", 0, 0, 1.33}, {"H", 0, 0, -1.33}}, {{"job", "scan"}, {"scan", "A 2 1 3 S 1 -10"}});
    CHECK(contains(error_of(stuck), "did not converge within 50 steps at point 2") && stuck["scan"]["points"].size() == 2);
    for (const auto& p : stuck["scan"]["points"].back()["geometry"]["atoms"]) CHECK(std::fabs(p["position"][2].get<double>()) < 3.0);
    // the displaced geometries of numerical derivatives: a diatomic molecule keeps its group, others need more determinants
    const json h2 = job({{"H", 0, 0, 0}, {"H", 0, 0, 1.0}}, {{"basis", "aug-cc-pVDZ"}, {"job", "freq"}, {"fciIrrep", "B1u"}, {"hessian", "numerical"}});
    const json h2a = job({{"H", 0, 0, 0}, {"H", 0, 0, 1.0}}, {{"basis", "aug-cc-pVDZ"}, {"job", "freq"}, {"fciIrrep", "B1u"}});
    CHECK(h2["error"].is_null() && h2a["error"].is_null());
    if (h2["error"].is_null() && h2a["error"].is_null())
        check_near("H2 B1u wavenumber, numerical - analytic", h2["frequencies"]["modes"][0]["wavenumber"], h2a["frequencies"]["modes"][0]["wavenumber"], 0.5);
    const json beh2 = {{"Be", 0, 0, 0}, {"H", 1.33, 0, 0}, {"H", -1.33, 0, 0}};
    const json numerical = job(beh2, {{"basis", "aug-cc-pVDZ"}, {"job", "freq"}, {"hessian", "numerical"}, {"estimateOnly", true}});
    CHECK(numerical["job"]["estimate"]["refusal"].is_string() &&
          contains(numerical["job"]["estimate"]["refusal"].get<std::string>(), "The numerical derivatives are not possible: at the displaced geometries"));
}

static void test_limits() {
    // the limit counts the determinants of one representation, for the group that all geometries of a job have
    auto estimate = [](const json& more) {
        json j = {{"method", "FCI"}, {"estimateOnly", true}, {"threads", 4}};
        j.update(more);
        return run_json(j);
    };
    auto beh2 = [&](double left, const json& more) {
        json j = {{"molecule", "custom"}, {"basis", "aug-cc-pVDZ"}, {"atoms", atoms_json({{"Be", 0, 0, 0}, {"H", 1.33, 0, 0}, {"H", -left, 0, 0}})}};
        j.update(more);
        return estimate(j);
    };
    const json symmetric = beh2(1.33, json::object()), unequal = beh2(1.34, json::object());
    CHECK(symmetric["refusal"].is_null() && symmetric["estimate"]["fci"]["group"] == "D2h");
    check_near("BeH2: determinants of a representation", symmetric["estimate"]["fci"]["largestDeterminants"], 14351684.0, 0.0);
    CHECK(unequal["refusal"].is_string() && contains(unequal["refusal"].get<std::string>(), "28,699,300 of them in the largest representation (A1)"));
    CHECK(beh2(1.33, {{"job", "scan"}, {"scan", "1 2 S 2 0.1"}})["refusal"].is_string());  // unequal bonds at the next point
    CHECK(beh2(1.33, {{"fciAlgorithm", "determinants"}})["refusal"].is_string());           // 113,635,600 determinants
    // nearly symmetric: the last iterations may need all determinants of the smaller group
    const json nearly = beh2(1.33001, json::object());
    CHECK(nearly["refusal"].is_string() && contains(nearly["refusal"].get<std::string>(), "The geometry is symmetric (D2h: Ag, B1g"));
    CHECK(beh2(1.33001, {{"fciIrrep", "Ag"}})["refusal"].is_null());
    CHECK(estimate({{"molecule", "LiH"}, {"basis", "aug-cc-pVQZ"}})["refusal"].is_null());
    CHECK(estimate({{"molecule", "LiH"}, {"basis", "aug-cc-pCVQZ"}})["refusal"].is_string());
    CHECK(estimate({{"molecule", "LiH"}, {"basis", "aug-cc-pVQZ"}, {"fciMemoryMB", 1000}})["refusal"].is_string());
}

static void test_threads() {
    const Molecule m = molecule_of(json{{"C", 0, 0, 0}, {"O", 0, 0, 1.128}}, 1, "CO+");
    const BasisSet b = basis_of(m, "STO-3G");
    double energy[2], gradient[2];
    std::vector<double> occupations[2];
    for (int k = 0; k < 2; ++k) {
        ElectronicOptions o = options_of("UHF", 2);
        o.threads = k == 0 ? 1 : 4;
        const GradientResult g = run_gradient(m, b, "FCI", o);
        energy[k] = g.point.energy;
        gradient[k] = g.gradient[2];
        occupations[k] = g.point.fci->natural_occupations;
    }
    check_near("CO+ with 1 and 4 threads", energy[0], energy[1], 1e-11);
    check_near("CO+ gradient with 1 and 4 threads", gradient[0], gradient[1], 1e-8);
    for (std::size_t i = 0; i < occupations[0].size(); ++i) check_near("CO+ occupations with 1 and 4 threads", occupations[0][i], occupations[1][i], 1e-7);
}

int main(int argc, char** argv) {
    const bool larger = argc > 1 && std::string(argv[1]) == "long";
    try {
        const json ref = read_json(std::string(PSILAB_TEST_DATA_DIR) + "/csf_reference.json");
        if (!larger) {
            test_spin_functions();
            test_counts();
            test_random_vectors();
            test_groups(ref);
            test_derivatives(ref);
            test_near_symmetry();
            test_fields();
            test_degenerate_states();
            test_almost_linear();
            test_jobs();
            test_symmetry_in_jobs();
            test_limits();
            test_threads();
        } else {
            // LiH in the largest basis set of the determinant code (PySCF, fci_reference.json)
            const json old = read_json(std::string(PSILAB_TEST_DATA_DIR) + "/fci_reference.json");
            for (const json& c : old["cases"]) {
                if (c["molecule"] != "LiH") continue;
                const Molecule m = make_molecule("LiH", c["R_bohr"], 0.0);
                const SinglePoint sp = run_single_point(m, basis_of(m, c["basis"]), "FCI", options_of("RHF", 1));
                check_near("LiH/" + c["basis"].get<std::string>(), sp.energy, c["fci_energy"], 1e-8);
                std::printf("  LiH/%-13s E = %.10f E_h (PySCF %.10f), %.1f s\n", c["basis"].get<std::string>().c_str(), sp.energy, c["fci_energy"].get<double>(),
                            sp.fci->ci_seconds);
            }
        }
        test_states(ref, larger);
    } catch (const std::exception& e) {
        std::printf("FAIL exception: %s\n", e.what());
        ++g_failures;
    }
    std::printf("%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
