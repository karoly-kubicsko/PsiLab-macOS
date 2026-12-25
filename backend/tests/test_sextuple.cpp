// Tests of the sextuple-zeta basis sets and of the MP2 energy code (ΨLab 29.0, CTest):
//  - the files: cc-pV6Z, aug-cc-pV6Z, cc-pCV6Z and aug-cc-pCV6Z (elements, contractions, numbers of functions, the rule
//    for the diffuse functions, H and He in the core-valence sets), Sc-Zn in the 5Z sets; sources, notes and refusals;
//  - energies (HF, MP2, CCSD; RHF, UHF, ROHF), gradients, Hessians and basis-function values with i functions against
//    PySCF (backend/tests/data/sextuple_reference.json from reference/pyscf_sextuple_reference.py);
//  - Hartree-Fock energies fall from 5Z to 6Z;
//  - MP2 energies (mp2_energy.h) against the two other codes, in one and in several passes over the integrals;
//  - jobs with 6Z sets, time and memory estimates.
// "psilab_sextuple_tests long" runs the larger cases (CTest label long); by hand, "psilab_sextuple_tests long Zn" only those whose
// key in the reference file contains "Zn" ("series", "jobs": these groups).
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "psilab/basis.h"
#include "psilab/gradient.h"
#include "psilab/gto_integrals.h"
#include "psilab/helpers.h"
#include "psilab/hessian.h"
#include "psilab/method_choice.h"
#include "psilab/mo_integrals.h"
#include "psilab/molecule.h"
#include "psilab/mp2_energy.h"
#include "psilab/orbitals.h"
#include "psilab/psilab_api.h"
#include "psilab/rhf.h"
#include "psilab/so_methods.h"
#include "psilab/string_methods.h"
#include "nlohmann/json.hpp"

using nlohmann::json;
using namespace psilab;

static int g_checks = 0, g_failures = 0;
static std::string g_only;  // empty: every case
static bool selected(const std::string& key) { return key.find(g_only) != std::string::npos; }

static void check_max(const std::string& name, double worst, double tol) {
    ++g_checks;
    const bool ok = worst <= tol;
    if (!ok) ++g_failures;
    std::printf("%s %-92s %.2e (tol %.0e)\n", ok ? "ok  " : "FAIL", name.c_str(), worst, tol);
    std::fflush(stdout);
}

#define CHECK(cond)                                                     \
    do {                                                                \
        ++g_checks;                                                     \
        if (!(cond)) {                                                  \
            ++g_failures;                                               \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
        }                                                               \
    } while (0)

using Clock = std::chrono::steady_clock;
static bool contains(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

static std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

static json run(const json& input) {
    char* r = psilab_run(input.dump().c_str());
    const json j = json::parse(r);
    psilab_free(r);
    return j;
}

static BasisFile basis_file(const std::string& name) {
    return parse_gaussian94(read_file(default_basis_directory() + "/" + basis_file_name(name)));
}

struct System {
    int charge = 0, multiplicity = 1;
    std::vector<std::pair<const char*, std::array<double, 3>>> atoms;  // angstrom
};

// the molecules of the reference script
static const std::map<std::string, System>& systems() {
    static const std::map<std::string, System> s = {
        {"He", {0, 1, {{"He", {0, 0, 0}}}}}, {"Be", {0, 1, {{"Be", {0, 0, 0}}}}}, {"B", {0, 2, {{"B", {0, 0, 0}}}}},
        {"N", {0, 4, {{"N", {0, 0, 0}}}}}, {"Ne", {0, 1, {{"Ne", {0, 0, 0}}}}}, {"S", {0, 3, {{"S", {0, 0, 0}}}}},
        {"Ar", {0, 1, {{"Ar", {0, 0, 0}}}}}, {"Sc3+", {3, 1, {{"Sc", {0, 0, 0}}}}}, {"Zn", {0, 1, {{"Zn", {0, 0, 0}}}}},
        {"H", {0, 2, {{"H", {0, 0, 0}}}}},
        {"H2", {0, 1, {{"H", {0, 0, 0}}, {"H", {0, 0, 0.74144}}}}},
        {"H2-stretched", {0, 1, {{"H", {0.1, 0, 0}}, {"H", {0, 0.2, 0.9}}}}},
        {"BH", {0, 1, {{"B", {0, 0, 0}}, {"H", {0, 0, 1.2324}}}}},
        {"HF", {0, 1, {{"F", {0, 0, 0}}, {"H", {0, 0, 0.9168}}}}},
        {"HCl", {0, 1, {{"Cl", {0, 0, 0}}, {"H", {0, 0, 1.2746}}}}},
        {"N2", {0, 1, {{"N", {0, 0, 0}}, {"N", {0, 0, 1.0977}}}}},
        {"H2O", {0, 1, {{"O", {0, 0, 0}}, {"H", {0.75695033, 0, 0.58588228}}, {"H", {-0.75695033, 0, 0.58588228}}}}},
        {"NH2", {0, 2, {{"N", {0, 0, 0}}, {"H", {0, 0.8, 0.6}}, {"H", {0, -0.8, 0.6}}}}},
        {"NH", {0, 3, {{"N", {0, 0, 0}}, {"H", {0, 0, 1.0362}}}}},
        {"LiH", {0, 1, {{"Li", {0, 0, 0}}, {"H", {0, 0, 1.5949}}}}},
    };
    return s;
}

static Molecule molecule(const System& s) {
    std::vector<Atom> atoms;
    for (const auto& a : s.atoms) {
        Atom at;
        at.symbol = a.first;
        at.Z = atomic_number(a.first);
        for (std::size_t k = 0; k < 3; ++k) at.position[k] = a.second[k] / kBohrInAngstrom;
        atoms.push_back(at);
    }
    return make_custom_molecule(atoms, s.charge, "test");
}

static json input_of(const std::string& system, const std::string& basis, const std::string& method, const std::string& reference = "") {
    const System& s = systems().at(system);
    json atoms = json::array();
    for (const auto& a : s.atoms) atoms.push_back({{"symbol", a.first}, {"x", a.second[0]}, {"y", a.second[1]}, {"z", a.second[2]}});
    json j = {{"molecule", "custom"}, {"atoms", atoms}, {"charge", s.charge}, {"multiplicity", s.multiplicity}, {"basis", basis},
              {"method", method}, {"printLevel", 1}, {"scfStability", "off"}, {"memoryMB", 2048}, {"fciMemoryMB", 6000}};
    if (!reference.empty()) j["reference"] = reference;
    return j;
}

static ElectronicOptions tight(const System& s, const std::string& reference = "") {
    ElectronicOptions o;
    o.scf_energy_tol = 1e-12;
    o.scf_gradient_tol = 1e-9;
    o.cc_amplitude_tol = 1e-10;
    o.cc_energy_tol = 1e-12;
    o.memory_mb = 2048;
    o.fci_memory_mb = 6000;
    o.reference = reference.empty() ? (s.multiplicity == 1 ? "RHF" : "UHF") : reference;
    o.multiplicity = s.multiplicity;
    return o;
}

static double final_energy(const json& r) {
    if (!r["correlated"].is_null()) return r["correlated"]["totalEnergy"];
    if (!r["coupledCluster"].is_null()) return r["coupledCluster"]["totalEnergy"];
    if (!r["fullCI"].is_null()) return r["fullCI"]["totalEnergy"];
    return r["rhf"]["totalEnergy"];
}

// ---------------------------------------------------------------------------------------------

static std::string contraction(const ElementBasis& e, int* functions) {
    int count[8] = {0};
    *functions = 0;
    for (const auto& sh : e.shells) {
        ++count[sh.l];
        *functions += 2 * sh.l + 1;
    }
    std::string s = "[";
    for (int l = 0; l < 8; ++l)
        if (count[l]) s += std::to_string(count[l]) + angular_letter(l);
    return s + "]";
}

static void test_files() {
    std::printf("-- the files of the sextuple-zeta sets\n");
    struct Row {
        const char* basis;
        const char* first_row;   // B-Ne
        int first;
        const char* second_row;  // Al-Ar
        int second;
        const char* hydrogen;    // "": not in the file
        int elements;
    };
    const Row rows[] = {{"cc-pV6Z", "[7s6p5d4f3g2h1i]", 140, "[8s7p5d4f3g2h1i]", 144, "[6s5p4d3f2g1h]", 15},
                        {"aug-cc-pV6Z", "[8s7p6d5f4g3h2i]", 189, "[9s8p6d5f4g3h2i]", 193, "[7s6p5d4f3g2h]", 14},
                        {"cc-pCV6Z", "[12s11p9d7f5g3h1i]", 230, "[12s11p10d8f6g4h2i]", 275, "", 12},
                        {"aug-cc-pCV6Z", "[13s12p10d8f6g4h2i]", 279, "[13s12p11d9f7g5h3i]", 324, "", 12}};
    for (const Row& r : rows) {
        const BasisFile f = basis_file(r.basis);
        CHECK(static_cast<int>(f.elements.size()) == r.elements);
        CHECK(contains(f.header, r.basis));
        int n = 0;
        for (int Z = 5; Z <= 18; ++Z) {
            const auto it = f.elements.find(Z);
            if (Z == 11 || Z == 12) {
                CHECK(it == f.elements.end());
                continue;
            }
            CHECK(it != f.elements.end());
            if (it == f.elements.end()) continue;
            const std::string c = contraction(it->second, &n);
            CHECK(c == (Z <= 10 ? r.first_row : r.second_row) && n == (Z <= 10 ? r.first : r.second));
        }
        for (int Z : {1, 2}) {
            const auto it = f.elements.find(Z);
            CHECK((it != f.elements.end()) == (*r.hydrogen != 0));
            if (it != f.elements.end()) CHECK(contraction(it->second, &n) == r.hydrogen);
        }
        CHECK((f.elements.count(4) == 1) == (std::string(r.basis) == "cc-pV6Z"));
        CHECK(f.elements.count(3) == 0);
    }

    // aug-cc-pCV6Z = cc-pCV6Z and the diffuse functions of aug-cc-pV6Z: the same shells, counted
    auto shells = [](const ElementBasis& e) {
        std::map<std::pair<int, std::vector<double>>, int> m;
        for (const auto& s : e.shells) {
            std::vector<double> key = s.exponents;
            key.insert(key.end(), s.coefficients.begin(), s.coefficients.end());
            ++m[{s.l, key}];
        }
        return m;
    };
    const BasisFile v = basis_file("cc-pV6Z"), av = basis_file("aug-cc-pV6Z"), cv = basis_file("cc-pCV6Z"), acv = basis_file("aug-cc-pCV6Z");
    for (const auto& [Z, e] : acv.elements) {
        auto expected = shells(cv.elements.at(Z));
        auto diffuse = shells(av.elements.at(Z));
        for (const auto& [k, n] : shells(v.elements.at(Z))) diffuse[k] -= n;
        for (const auto& [k, n] : diffuse) {
            CHECK(n >= 0);
            if (n > 0) expected[k] += n;
        }
        CHECK(shells(e) == expected);
        // B-Ne: the valence functions are those of cc-pV6Z
        if (Z <= 10)
            for (const auto& [k, n] : shells(v.elements.at(Z))) CHECK(shells(cv.elements.at(Z)).count(k) == 1 && n == 1);
    }
    CHECK(contains(cv.header, "EMSL") && contains(cv.header, "ccRepo"));

    // Sc-Zn in the 5Z sets
    int n = 0;
    for (int Z = 21; Z <= 30; ++Z) {
        CHECK(contraction(basis_file("cc-pV5Z").elements.at(Z), &n) == "[9s8p6d4f3g2h1i]" && n == 153);
        CHECK(contraction(basis_file("aug-cc-pV5Z").elements.at(Z), &n) == "[10s9p7d5f4g3h2i]" && n == 202);
    }

    // sizes of molecules; H takes the valence functions in the core-valence sets
    const std::map<std::string, int> water = {{"cc-pV6Z", 322}, {"aug-cc-pV6Z", 443}, {"cc-pCV6Z", 412}, {"aug-cc-pCV6Z", 533}};
    const Molecule h2o = molecule(systems().at("H2O"));
    for (const auto& [name, functions] : water) {
        const BasisSet b = build_basis(h2o, name, "");
        CHECK(b.n_functions == functions && b.max_l == 6);
        CHECK(canonical_basis_name(name) == name);
        const bool core = contains(name, "pCV");
        CHECK(contains(basis_set_source(name), core ? "EMSL" : "basissetexchange.org"));
        CHECK(b.atoms[0].note.empty() == !core && b.atoms[1].note.empty() == !core);
        if (core) CHECK(contains(b.atoms[0].note, "to be published") && b.atoms[1].basis == (name[0] == 'a' ? "aug-cc-pV6Z" : "cc-pV6Z"));
        const Matrix S = overlap_matrix(b);
        double worst = 0.0;
        for (int i = 0; i < b.n_functions; ++i) worst = std::max(worst, std::fabs(S(i, i) - 1.0));
        check_max("H2O/" + name + ": unit diagonal of S", worst, 1e-12);
    }
    CHECK(basis_set_source("cc-pV5Z") == "basissetexchange.org");

    // elements without a sextuple-zeta set: a clear message with the set to use instead
    auto refusal = [](const char* symbol, const char* basis) {
        const json r = run({{"molecule", "custom"}, {"atoms", {{{"symbol", symbol}, {"x", 0}, {"y", 0}, {"z", 0}}}}, {"basis", basis},
                            {"estimateOnly", true}, {"multiplicity", atomic_number(symbol) % 2 + 1}});
        return r["error"].is_null() ? std::string() : r["error"].get<std::string>();
    };
    CHECK(contains(refusal("Li", "cc-pV6Z"), "not available for Li") && contains(refusal("Li", "cc-pV6Z"), "use cc-pV5Z"));
    CHECK(refusal("Be", "cc-pV6Z").empty());
    CHECK(contains(refusal("Be", "aug-cc-pV6Z"), "use cc-pV6Z or aug-cc-pV5Z"));
    CHECK(contains(refusal("Na", "aug-cc-pCV6Z"), "use aug-cc-pCV5Z"));
    CHECK(contains(refusal("Mg", "cc-pV6Z"), "H–He, Be, B–Ne, Al–Ar") || contains(refusal("Mg", "cc-pV6Z"), "Al–Ar"));
    CHECK(contains(refusal("Zn", "cc-pV6Z"), "use cc-pV5Z"));
    CHECK(refusal("Zn", "cc-pV5Z").empty() && refusal("Sc", "aug-cc-pV5Z").empty());
}

static void test_energies(const json& cases, bool long_cases) {
    std::printf("-- energies against PySCF (%s cases)\n", long_cases ? "long" : "short");
    std::map<std::string, double> worst;
    for (const auto& [key, r] : cases.items()) {
        if (r["kind"] != "energy" || r["long"] != long_cases || !selected(key)) continue;
        const std::string method = r["method"], reference = r["reference"];
        const auto t0 = Clock::now();
        json in = input_of(r["system"], r["basis"], method, reference);
        if (method == "MP2") {
            in["fciMemoryMB"] = 2000;  // with the code of mp2_energy.h
            // the MP2 energy is linear in the error of the orbitals: N2 differs by 8e-9 E_h with the default 1e-7, by 1e-10 with 1e-9
            in["gradientConvergence"] = 1e-9;
            in["energyConvergence"] = 1e-12;
        }
        const json out = run(in);
        if (!out["error"].is_null() || out["rhf"].is_null()) {
            ++g_checks;
            ++g_failures;
            std::printf("FAIL %s: %s\n", key.c_str(), out["error"].dump().c_str());
            continue;
        }
        CHECK(out["basis"]["functions"] == r["functions"] && out["basis"]["maxL"].get<int>() == (contains(r["system"], "H2") && r["system"] == "H2" ? 5 : r["system"] == "He" ? 5 : 6));
        const double scf = std::fabs(out["rhf"]["totalEnergy"].get<double>() - r["scf"].get<double>());
        const double diff = std::fabs(final_energy(out) - r["energy"].get<double>());
        std::printf("     %-34s %3d functions %18.10f  diff %.1e  %5.1f s\n", key.c_str() + 7, r["functions"].get<int>(), final_energy(out), diff,
                    psilab::seconds_since(t0));
        std::fflush(stdout);
        worst["HF"] = std::max(worst["HF"], scf);
        worst[method] = std::max(worst[method], diff);
        CHECK(!contains(out["report"].get<std::string>(), " nan"));
    }
    for (const auto& [method, w] : worst) check_max(method + " energies with i functions vs PySCF", w, method == "HF" ? 1e-9 : method == "MP2" ? 2e-9 : 1e-8);
}

static void test_derivatives(const json& cases, bool long_cases) {
    std::printf("-- gradients and Hessians against PySCF\n");
    for (const auto& [key, r] : cases.items()) {
        if ((r["kind"] != "gradient" && r["kind"] != "hessian") || r["long"] != long_cases || !selected(key)) continue;
        const System& s = systems().at(r["system"]);
        const Molecule m = molecule(s);
        const BasisSet b = build_basis(m, r["basis"], "");
        const auto t0 = Clock::now();
        double worst = 0.0;
        if (r["kind"] == "gradient") {
            const GradientResult g = run_gradient(m, b, r["method"] == "HF" ? "RHF" : r["method"].get<std::string>(), tight(s));
            // the densities of the analytic MP2 gradient (182^4 numbers) do not fit into 6 GB: numerical, from the energies
            CHECK(g.analytic == (r["method"] != "MP2"));
            CHECK(std::fabs(g.point.energy - r["energy"].get<double>()) < 1e-8);
            for (std::size_t x = 0; x < g.gradient.size(); ++x) worst = std::max(worst, std::fabs(g.gradient[x] - r["gradient"][x].get<double>()));
        } else {
            const HessianResult h = run_hessian(m, b, "RHF", tight(s), HessianOptions());
            CHECK(h.analytic);
            const std::size_t n = 3 * m.atoms.size();
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) worst = std::max(worst, std::fabs(h.hessian(i, j) - r["hessian"][i][j].get<double>()));
        }
        // PySCF solves the response equations of MP2 and CCSD gradients and of Hessians to about 1e-7
        check_max(key + " vs PySCF (" + std::to_string(static_cast<int>(psilab::seconds_since(t0))) + " s)", worst,
                  r["kind"] != "gradient" ? 3e-7 : r["method"] == "HF" ? 2e-8 : r["method"] == "MP2" ? 5e-6 : 3e-7);
    }
}

static void test_function_values(const json& r) {
    std::printf("-- values of the basis functions up to l = 6 (the viewer's code)\n");
    const Molecule m = molecule(systems().at("N"));
    const BasisSet b = build_basis(m, r["basis"], "");
    CHECK(b.shells.size() == r["l"].size());
    // the sums over m do not depend on the order of the functions; PySCF sorts the shells by l, too
    std::map<int, std::vector<double>> mine, theirs;
    for (std::size_t p = 0; p < r["points"].size(); ++p) {
        const std::array<double, 3> x{r["points"][p][0].get<double>(), r["points"][p][1].get<double>(), r["points"][p][2].get<double>()};
        std::vector<double> v(static_cast<std::size_t>(b.n_functions));
        basis_function_values(b.shells, b.n_functions, x, v.data());
        for (std::size_t s = 0; s < b.shells.size(); ++s) {
            double sum = 0.0;
            for (int k = 0; k < b.shells[s].size(); ++k) sum += std::pow(v[static_cast<std::size_t>(b.shells[s].first_function + k)], 2);
            mine[b.shells[s].l * 10 + static_cast<int>(p)].push_back(sum);
            theirs[r["l"][s].get<int>() * 10 + static_cast<int>(p)].push_back(r["squares"][s][p].get<double>());
        }
    }
    double worst = 0.0;
    CHECK(mine.size() == theirs.size() && mine.rbegin()->first / 10 == 6);
    for (auto& [key, a] : mine) {
        auto& t = theirs[key];
        std::sort(a.begin(), a.end());
        std::sort(t.begin(), t.end());
        CHECK(a.size() == t.size());
        for (std::size_t k = 0; k < std::min(a.size(), t.size()); ++k) worst = std::max(worst, std::fabs(a[k] - t[k]) / std::max(1.0, std::fabs(t[k])));
    }
    check_max("N/aug-cc-pV6Z: sum over m of chi^2 of every shell at 4 points vs PySCF", worst, 1e-12);
}

// Hartree-Fock energies fall from 5Z to 6Z: PySCF's energies of all atoms (core-valence sets: B and Ne), and ΨLab's of some
static void test_series(const json& cases, bool long_cases) {
    std::printf("-- Hartree-Fock energies from 5Z to 6Z\n");
    int families = 0;
    double worst = 0.0;
    for (const auto& [key, r] : cases.items()) {
        if (r["kind"] != "series" || !selected(key)) continue;
        const std::string symbol = r["system"];
        for (const auto& [family, e] : r["energies"].items()) {
            ++families;
            CHECK(e[1].get<double>() < e[0].get<double>());
            const bool small = symbol == "H" || symbol == "He" || (family == "cc-pVXZ" && (symbol == "B" || symbol == "O"));
            if (long_cases ? small || family != "cc-pVXZ" : !small) continue;
            for (std::size_t x : {std::size_t(0), std::size_t(1)}) {
                std::string basis = family;
                basis.replace(basis.find('X'), 1, x ? "6" : "5");
                json in = {{"molecule", "custom"}, {"atoms", {{{"symbol", symbol}, {"x", 0}, {"y", 0}, {"z", 0}}}}, {"basis", basis}, {"method", "HF"},
                           {"reference", "UHF"}, {"multiplicity", r["multiplicity"]}, {"scfStability", "off"}, {"memoryMB", 2048}, {"printLevel", 0}};
                const json out = run(in);
                CHECK(out["error"].is_null() && out["rhf"]["converged"] == true);
                if (!out["rhf"].is_null()) worst = std::max(worst, std::fabs(out["rhf"]["totalEnergy"].get<double>() - e[x].get<double>()));
            }
        }
    }
    if (g_only.empty()) CHECK(families == 14 * 2 + 2 * 2);
    check_max("UHF energies of the atoms vs PySCF", worst, 1e-9);
}

// ---------------------------------------------------------------------------------------------

// The MP2 energies of the two codes that keep all molecular integrals: the spin-orbital engine and the string-based code
static std::array<SOResult, 2> other_codes(const BasisSet& b, const RHFResult& scf) {
    const MOIntegrals aa = transform_to_mo(b, scf.H, scf.C, 0);
    MOIntegrals bb, ab;
    SpatialHamiltonian H;
    H.aa = H.bb = H.ab = &aa;
    H.n[0] = H.n[1] = aa.n;
    H.nocc[0] = scf.n_alpha;
    H.nocc[1] = scf.n_beta;
    H.h[0] = H.h[1] = aa.h;
    H.nuclear_repulsion = scf.nuclear_repulsion;
    if (scf.reference == "UHF") {
        bb = transform_to_mo(b, scf.H, scf.Cb, 0);
        ab = transform_to_mo_mixed(b, scf.C, scf.Cb, 0);
        H.h[1] = bb.h;
        H.bb = &bb;
        H.ab = &ab;
        H.restricted = false;
    }
    SOOptions o;
    o.amplitude_tol = 1e-11;
    o.energy_tol = 1e-13;
    return {run_so_method("MP2", H, scf.reference, o), run_string_method("MP2", H, scf.reference, o)};
}

static void test_mp2_code() {
    std::printf("-- the MP2 energy code against the two other codes\n");
    double worst = 0.0, worst_norm = 0.0;
    struct Case {
        const char* system;
        const char* basis;
        const char* reference;
        int multiplicity;
    };
    for (const Case& c : {Case{"H2O", "cc-pVDZ", "RHF", 1}, Case{"H2O", "6-31G*", "UHF", 3}, Case{"NH2", "cc-pVDZ", "UHF", 2}, Case{"NH2", "6-31+G**", "ROHF", 2},
                          Case{"N", "cc-pVTZ", "ROHF", 4}, Case{"H2O", "cc-pVDZ", "ROHF", 3}, Case{"H2", "cc-pVDZ", "RHF", 1}, Case{"H", "cc-pVTZ", "UHF", 2}, Case{"He", "STO-3G", "RHF", 1}}) {
        System s = systems().at(c.system);
        s.multiplicity = c.multiplicity;
        const Molecule m = molecule(s);
        const BasisSet b = build_basis(m, c.basis, "");
        ElectronicOptions o = tight(s, c.reference);
        const SinglePoint p = run_single_point(m, b, "MP2", o);
        CHECK(p.so->occupied_integrals && p.so->converged && p.so->passes == 1);  // the default
        const std::array<SOResult, 2> others = other_codes(b, p.rhf);
        SOOptions so;
        so.memory_mb = 6000;
        const SOResult one = run_mp2_energy(b, p.rhf, so);
        so.memory_mb = 1.0;  // as many passes as possible: one occupied orbital each
        const SOResult many = run_mp2_energy(b, p.rhf, so);
        so.threads = 1;
        const SOResult single = run_mp2_energy(b, p.rhf, so);
        CHECK(one.passes == 1 && one.occupied_integrals && many.passes >= (c.system[0] == 'H' && std::strcmp(c.system, "H2O") != 0 ? 1 : 3));
        for (const SOResult& other : others) {
            CHECK(other.converged && !other.occupied_integrals);
            CHECK(one.amplitudes.size() == other.amplitudes.size() && one.terms.size() == 1 && one.terms[0].label == other.terms[0].label);
            for (const SOResult* r : {&one, &many, &single, &*p.so}) {
                worst = std::max(worst, std::fabs(r->total_energy - other.total_energy));
                for (std::size_t k = 0; k < r->amplitudes.size(); ++k) {
                    worst_norm = std::max(worst_norm, std::fabs(r->amplitudes[k].norm - other.amplitudes[k].norm));
                    CHECK(r->amplitudes[k].count == other.amplitudes[k].count && r->amplitudes[k].name == other.amplitudes[k].name);
                }
            }
        }
    }
    check_max("MP2 energies: 9 cases, RHF, UHF, ROHF; one pass, several passes, one thread; two other codes", worst, 1e-10);
    check_max("norms of the first-order amplitudes", worst_norm, 1e-8);

    // the choice: every MP2 energy; its gradients and Hessians, and the other methods, use the two other codes
    for (int n : {7, 24, 322})
        for (double limit : {1000.0, 6000.0}) {
            const MethodChoice c = choose_method_code("MP2", "RHF", 5, 5, n, n, 3, 0, limit, 169, 4);
            CHECK(c.code == MethodCode::OccupiedIntegrals && c.fits && c.memory_mb <= limit);
        }
    CHECK(choose_method_code("MP2", "RHF", 5, 5, 24, 24, 3, 1, 4096, 25, 4).code == MethodCode::SpinOrbital);
    CHECK(choose_method_code("MP3", "RHF", 5, 5, 24, 24, 3, 0, 4096, 25, 4).code == MethodCode::SpinOrbital);
    CHECK(choose_method_code("MP2", "RHF", 5, 5, 322, 322, 3, 1, 6000, 169, 4).code != MethodCode::OccupiedIntegrals);  // gradients
    CHECK(choose_method_code("MP3", "RHF", 5, 5, 322, 322, 3, 0, 6000, 169, 4).code != MethodCode::OccupiedIntegrals);
    CHECK(!choose_method_code("MP2", "RHF", 5, 5, 322, 322, 3, 0, 40, 169, 4).fits);

    // jobs: an energy, and an optimisation with frequencies from energies, against the analytic derivatives
    json in = input_of("NH2", "cc-pVTZ", "MP2", "ROHF");
    in["fciMemoryMB"] = 100;
    const json low = run(in);
    CHECK(low["error"].is_null() && low["correlated"]["integralPasses"] == 1 && low["estimate"]["correlated"]["integralPasses"] == 1);
    CHECK(low["estimate"]["correlated"]["feasible"] == true && low["estimate"]["correlated"]["memoryMB"].get<double>() < 100);
    CHECK(contains(low["report"], "from the integrals (ia|jb), without iterations") && low["estimate"]["correlated"]["engine"] == "integrals (ia|jb)");
    CHECK(!low["correlated"].is_null() && low["correlated"]["method"] == "MP2");
    in["fciMemoryMB"] = 6000;
    const json full = run(in);
    CHECK(full["correlated"]["integralPasses"] == 1);
    check_max("NH2 ROMP2/cc-pVTZ with 100 MB and with 6 GB", std::fabs(final_energy(low) - final_energy(full)), 1e-10);
    const std::string how_full = "analytic gradient", how_low = "numerical gradient";
    in = input_of("NH", "cc-pVTZ", "MP2", "ROHF");
    in["job"] = "opt";
    const json opt_full = run(in);
    in["fciMemoryMB"] = 100;
    const json opt_low = run(in);
    CHECK(contains(opt_low["job"]["estimate"]["steps"][0]["how"], how_low) && contains(opt_full["job"]["estimate"]["steps"][0]["how"], how_full));
    CHECK(opt_full["error"].is_null() && opt_low["error"].is_null());
    if (opt_low["error"].is_null() && opt_full["error"].is_null())
        check_max("NH ROMP2/cc-pVTZ optimised with numerical gradients (100 MB) and analytic ones",
                  std::fabs(opt_low["job"]["finalEnergy"].get<double>() - opt_full["job"]["finalEnergy"].get<double>()), 2e-7);
}

static void test_estimates() {
    std::printf("-- estimates and refusals\n");
    auto estimate = [](const std::string& system, const std::string& basis, const std::string& method, const std::string& job = "energy") {
        json in = input_of(system, basis, method);
        in["estimateOnly"] = true;
        in["job"] = job;
        in["fciMemoryMB"] = 8000;
        return run(in);
    };
    const json mp2 = estimate("H2O", "cc-pV6Z", "MP2"), cc = estimate("H2O", "aug-cc-pV6Z", "CCSD"), hf = estimate("H2O", "aug-cc-pV6Z", "HF");
    CHECK(mp2["error"].is_null() && mp2["refusal"].is_null() && mp2["estimate"]["basisFunctions"] == 322);
    CHECK(mp2["estimate"]["correlated"]["integralPasses"] == 1);
    const double mb = mp2["estimate"]["correlated"]["memoryMB"];
    CHECK(mb > 500 && mb < 1500);  // measured: see README
    CHECK(cc["error"].is_null() && cc["refusal"].is_null() && cc["estimate"]["basisFunctions"] == 443);
    CHECK(hf["error"].is_null() && hf["estimate"]["rhfSeconds"].get<double>() > mp2["estimate"]["rhfSeconds"].get<double>());
    // every job type is accepted with the methods that have it
    for (const char* job : {"opt", "freq", "opt+freq", "scan"})
        for (const char* method : {"HF", "MP2", "CCSD", "FCI"}) {
            json in = input_of("H2", "cc-pV6Z", method);
            in["estimateOnly"] = true;
            in["job"] = job;
            if (std::string(job) == "scan") in["scan"] = {{"coordinates", {{{"type", "bond"}, {"atoms", {1, 2}}, {"start", 1.2}, {"end", 1.6}, {"steps", 2}}}}};
            const json r = run(in);
            if (std::string(job) != "scan") CHECK(r["error"].is_null() && r["refusal"].is_null());
        }
    CHECK(!estimate("H2O", "cc-pV6Z", "MP4")["refusal"].is_null());  // too much memory: refused, not started
}

static void test_jobs(bool long_cases) {
    std::printf("-- jobs with sextuple-zeta sets\n");
    // H2/cc-pV6Z, R_e and wavenumber against the 5Z values and the Hartree-Fock limit (R_e = 1.386 bohr, 4580 cm^-1)
    json in = input_of("H2", "cc-pV6Z", long_cases ? "CCSD" : "HF");
    in["job"] = long_cases ? "opt+freq" : "opt";
    const json r = run(in);
    CHECK(r["error"].is_null());
    if (r["error"].is_null()) {
        CHECK(r["optimization"]["converged"] == true && r["job"]["termination"] == "normal");
        in["basis"] = "cc-pV5Z";
        const json five = run(in);
        CHECK(r["job"]["finalEnergy"].get<double>() < five["job"]["finalEnergy"].get<double>());
        CHECK(std::fabs(r["job"]["finalEnergy"].get<double>() - five["job"]["finalEnergy"].get<double>()) < (long_cases ? 1e-3 : 1e-4));
    }
    if (!long_cases) return;
    // two electrons: Full-CI, and CCSD, which is exact for them, in aug-cc-pV6Z (the integrals of Full-CI would need 8.4 GB)
    constexpr double kExact = -1.1744757142;  // at 1.4 bohr; Pachucki, Phys. Rev. A 82, 032509 (2010), as in test_fci.cpp
    double previous = 0.0;
    for (const char* basis : {"cc-pVQZ", "cc-pV5Z", "cc-pV6Z", "aug-cc-pV6Z"}) {
        const std::string method = basis[0] == 'a' ? "CCSD" : "FCI";
        json f = input_of("H2", basis, method);
        f["atoms"][1]["z"] = 1.4 * kBohrInAngstrom;
        const json e = run(f);
        CHECK(e["error"].is_null() && e["refusal"].is_null());
        if (!e["error"].is_null() || !e["refusal"].is_null()) continue;
        const double x = final_energy(e);
        std::printf("     %-4s/%-12s %.10f  above the exact energy: %.1e\n", method.c_str(), basis, x, x - kExact);
        CHECK(x < previous && x > kExact);
        previous = x;
    }
    check_max("CCSD/aug-cc-pV6Z of H2 at 1.4 bohr vs the exact energy", std::fabs(previous - kExact), 1.5e-4);
}

int main(int argc, char** argv) {
    const bool long_cases = argc > 1 && std::strcmp(argv[1], "long") == 0;
    if (long_cases && argc > 2) g_only = argv[2];
    try {
        const json cases = json::parse(read_file(std::string(PSILAB_TEST_DATA_DIR) + "/sextuple_reference.json"))["cases"];
        const auto start = Clock::now();
        // the numbers of cases of the reference script: a missing case must not be passed over
        std::map<std::string, int> count;
        for (const auto& item : cases.items()) ++count[item.value()["kind"].get<std::string>() + (item.value().value("long", false) ? " long" : "")];
        CHECK((count == std::map<std::string, int>{{"energy", 10}, {"energy long", 17}, {"gradient", 1}, {"gradient long", 4}, {"hessian long", 2},
                                                   {"orbitals", 1}, {"series", 14}}));
        if (!long_cases) {
            test_files();
            test_function_values(cases["orbitals N aug-cc-pV6Z"]);
            test_mp2_code();
            test_estimates();
        }
        test_energies(cases, long_cases);
        test_derivatives(cases, long_cases);
        test_series(cases, long_cases);
        if (selected("jobs")) test_jobs(long_cases);
        if (!g_only.empty()) std::printf("only the cases with \"%s\"\n", g_only.c_str());
        std::printf("%.0f s\n", psilab::seconds_since(start));
    } catch (const std::exception& e) {
        std::printf("FAIL exception: %s\n", e.what());
        ++g_failures;
    }
    std::printf("%d checks, %d failures\n", g_checks, g_failures);
    return g_failures ? 1 : 0;
}
