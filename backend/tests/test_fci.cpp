// Tests of the general determinant Full-CI (CTest):
//  - occupation-string addressing;
//  - the string-driven sigma algorithm against a brute-force Hamiltonian matrix built with
//    spin-orbital Slater-Condon rules (1, 2 and 5 electrons per spin, truncated orbital spaces);
//  - Full-CI energies against PySCF (backend/tests/data/fci_reference.json) and against
//    exact non-relativistic energies from the literature (variational bound, monotone);
//  - size estimates, refusals and the JSON API;
//  - 28.0 (review of 27.0, R-22): an open-shell Full-CI whose Davidson iterations do not
//    converge reports it as a warning, as the closed-shell one does;
//  - 29.0: the lowest state of a spin over all spatial symmetries, with RHF, UHF and ROHF orbitals (PySCF), in any
//    orientation, for nearly symmetric molecules and in arbitrarily turned orbitals; its gradient and Hessian;
//    the names of the reference in the report;
//  - 29.0 (review of 29.0, F29-01, F29-05, F29-07): the lowest state with several stretched or broken bonds, and of nearly free atoms
//    (up to 14 states within 1e-5 E_h), with both codes and every reference, against complete diagonalisations (PySCF, and
//    the Slater-Condon matrix of this file for random clusters); the warning if a lower energy is known.
// Argument "long": only the larger cases of 29.0 (HCN+, derivatives of CO+, CO and BN, stretched N2 with determinants, H10; ctest
// psilab_fci_long_tests).
// PSILAB_TEST_MAX_DET (default 500000) limits the PySCF comparison; larger cases take minutes.
// 28.0 (R-11): a value that does not parse is an error, and the program fails if the limit skips
// every PySCF case or every exact energy.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "psilab/ci.h"
#include "psilab/full_ci.h"
#include "psilab/gto_integrals.h"
#include "psilab/gradient.h"
#include "psilab/hessian.h"
#include "psilab/linalg.h"
#include "psilab/psilab_api.h"
#include "psilab/molecular.h"
#include "psilab/mo_integrals.h"
#include "psilab/rhf.h"
#include "nlohmann/json.hpp"
#include "test_limits.h"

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
        std::printf("FAIL %s: got %.12f, expected %.12f (|diff| %.2e > %.1e)\n", name.c_str(), got, want,
                    std::fabs(got - want), tol);
    }
}

static std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

using psilab_test::max_det;  // 28.0 (R-11): a value that does not parse is an error

struct Prepared {
    Molecule mol;
    BasisSet basis;
    RHFResult rhf;
    MOIntegrals mo;
};

static Prepared prepare(const std::string& molecule, const std::string& basis, double R) {
    Prepared p;
    p.mol = make_molecule(molecule, R, kDefaultWaterAngle);
    p.basis = build_basis(p.mol, basis, default_basis_directory());
    p.rhf = run_rhf(p.mol, p.basis, RHFOptions());
    p.mo = transform_to_mo(p.basis, p.rhf.H, p.rhf.C, 0);
    return p;
}

// The first n_act orbitals of `mo` (all electrons kept: a truncated orbital space).
static MOIntegrals truncate(const MOIntegrals& mo, int n_act) {
    MOIntegrals t;
    t.n = n_act;
    t.npair = static_cast<std::size_t>(n_act) * (n_act + 1) / 2;
    t.stride = t.npair;
    t.h = Matrix(static_cast<std::size_t>(n_act), static_cast<std::size_t>(n_act));
    t.eri.assign(t.npair * t.npair, 0.0);
    for (int p = 0; p < n_act; ++p)
        for (int q = 0; q < n_act; ++q) {
            t.h(static_cast<std::size_t>(p), static_cast<std::size_t>(q)) =
                mo.h(static_cast<std::size_t>(p), static_cast<std::size_t>(q));
            for (int r = 0; r < n_act; ++r)
                for (int s = 0; s < n_act; ++s)
                    t.eri[MOIntegrals::pair(p, q) * t.stride + MOIntegrals::pair(r, s)] = mo(p, q, r, s);
        }
    return t;
}

// ---------------------------------------------------------------- brute force

// Spin orbitals: alpha p -> p, beta p -> n + p; a determinant is a bit mask, the creators
// in ascending spin-orbital order (alpha string before beta string, as in the CI code).
static int popcount(unsigned long long x) {
    int c = 0;
    for (; x; x &= x - 1) ++c;
    return c;
}

static bool excite(unsigned long long det, int a, int i, unsigned long long& out, int& sign) {
    if (!(det >> i & 1ULL)) return false;
    unsigned long long m = det & ~(1ULL << i);
    if (m >> a & 1ULL) return false;
    const int lo = std::min(i, a), hi = std::max(i, a);
    int between = 0;
    for (int k = lo + 1; k < hi; ++k) between += static_cast<int>(m >> k & 1ULL);
    sign = (between % 2) ? -1 : 1;
    out = m | (1ULL << a);
    return true;
}

// `singlets`: only states of the spin 0 (n_alpha = n_beta): S^2, whose lowest eigenvalue for the other states is 2, is added to H.
static double brute_force_ground_state(const MOIntegrals& mo, int na, int nb, bool singlets = false) {
    const int n = mo.n, nso = 2 * n;
    auto h1 = [&](int s, int t) { return (s < n) == (t < n) ? mo.h(static_cast<std::size_t>(s % n), static_cast<std::size_t>(t % n)) : 0.0; };
    // <st|uv> physicists'
    auto g = [&](int s, int t, int u, int v) {
        if ((s < n) != (u < n) || (t < n) != (v < n)) return 0.0;
        return mo(s % n, u % n, t % n, v % n);
    };
    auto anti = [&](int s, int t, int u, int v) { return g(s, t, u, v) - g(s, t, v, u); };
    std::vector<unsigned long long> dets;
    const StringSpace A(n, na), B(n, nb);
    for (std::size_t I = 0; I < A.size(); ++I)
        for (std::size_t J = 0; J < B.size(); ++J) {
            unsigned long long d = 0;
            for (int k = 0; k < na; ++k) d |= 1ULL << A.occupation(I)[k];
            for (int k = 0; k < nb; ++k) d |= 1ULL << (n + B.occupation(J)[k]);
            dets.push_back(d);
        }
    const std::size_t nd = dets.size();
    Matrix H(nd, nd);
    for (std::size_t x = 0; x < nd; ++x)
        for (std::size_t y = 0; y < nd; ++y) {
            const unsigned long long bra = dets[x], ket = dets[y], diff = bra ^ ket;
            const int nd2 = popcount(diff);
            double v = 0.0;
            if (nd2 == 0) {
                std::vector<int> occ;
                for (int k = 0; k < nso; ++k)
                    if (ket >> k & 1ULL) occ.push_back(k);
                for (int i : occ) v += h1(i, i);
                for (int i : occ)
                    for (int j : occ) v += 0.5 * anti(i, j, i, j);
            } else if (nd2 == 2) {
                int i = 0, a = 0;
                while (!((ket & diff) >> i & 1ULL)) ++i;
                while (!((bra & diff) >> a & 1ULL)) ++a;
                unsigned long long r = 0;
                int sg = 1;
                excite(ket, a, i, r, sg);
                v = h1(a, i);
                for (int k = 0; k < nso; ++k)
                    if ((bra & ket) >> k & 1ULL) v += anti(a, k, i, k);
                v *= sg;
            } else if (nd2 == 4) {
                std::vector<int> from, to;
                for (int k = 0; k < nso; ++k) {
                    if ((ket & diff) >> k & 1ULL) from.push_back(k);
                    if ((bra & diff) >> k & 1ULL) to.push_back(k);
                }
                unsigned long long d1 = 0, d2 = 0;
                int s1 = 1, s2 = 1;
                excite(ket, to[0], from[0], d1, s1);
                excite(d1, to[1], from[1], d2, s2);
                v = s1 * s2 * anti(to[0], to[1], from[0], from[1]);
            }
            if (singlets) {  // S^2 = n_beta + sum_pq a+_p,beta a_p,alpha a+_q,alpha a_q,beta (M_S = 0), p = q: -(alpha and beta in p)
                if (nd2 == 0) v += popcount((ket >> n) & ~ket & ((1ULL << n) - 1ULL));
                const bool exchange = nd2 == 4 && ((diff ^ (diff >> n)) & ((1ULL << n) - 1ULL)) == 0;  // alpha and beta differ in the same orbitals
                for (int p = 0; p < n && exchange; ++p)
                    for (int q = 0; q < n; ++q) {
                        unsigned long long d1 = 0, d2 = 0;
                        int s1 = 1, s2 = 1;
                        if (p != q && excite(ket, q, n + q, d1, s1) && excite(d1, n + p, p, d2, s2) && d2 == bra) v += s1 * s2;
                    }
            }
            H(x, y) = v;
        }
    return symmetric_eigen(H).values[0];
}

// ---------------------------------------------------------------- tests

static void test_strings() {
    const StringSpace S(9, 4);
    CHECK(S.size() == 126);
    bool ok = true;
    for (std::size_t I = 0; I < S.size(); ++I) {
        const std::uint16_t* o = S.occupation(I);
        for (int k = 1; k < 4; ++k) ok = ok && o[k - 1] < o[k];
        ok = ok && S.index(o) == I;
    }
    CHECK(ok);
    CHECK(S.occupation(0)[0] == 0 && S.occupation(0)[3] == 3);  // lowest string first
    const StringSpace E(5, 0);
    CHECK(E.size() == 1);
    CHECK(binomial_count(41, 5) == 749398.0);
    CHECK(binomial_count(160, 1) == 160.0);
}

static void test_brute_force() {
    // H2 (1 alpha, 1 beta) in all 18 orbitals; LiH (2, 2) in 8 and H2O (5, 5) in 7 orbitals.
    struct Case {
        const char* molecule;
        const char* basis;
        int n_act;
    };
    const Case cases[] = {{"H2", "aug-cc-pVDZ", 18}, {"LiH", "aug-cc-pVDZ", 8}, {"H2O", "aug-cc-pVDZ", 7}};
    for (const Case& c : cases) {
        const Prepared p = prepare(c.molecule, c.basis, default_bond_length(c.molecule));
        const MOIntegrals t = truncate(p.mo, c.n_act);
        const int nocc = p.rhf.n_occupied;
        const double e_bf = brute_force_ground_state(t, nocc, nocc) + p.rhf.nuclear_repulsion;
        FCIOptions o;
        o.residual_tol = 1e-8;
        o.energy_tol = 1e-12;
        const FCIResultGeneral r = run_fci_determinants(t, nocc, nocc, p.rhf.nuclear_repulsion, p.rhf.total_energy, o);
        std::printf("  %-3s %d electrons in %2d orbitals (%zu determinants): sigma algorithm %.12f, dense matrix %.12f\n",
                    c.molecule, 2 * nocc, c.n_act, r.determinants, r.total_energy, e_bf);
        CHECK(r.converged);
        check_near(std::string(c.molecule) + " sigma vs dense", r.total_energy, e_bf, 1e-10);
        check_near(std::string(c.molecule) + " <S^2>", r.s2, 0.0, 1e-8);
        double sum = 0.0;
        for (double x : r.natural_occupations) sum += x;
        check_near(std::string(c.molecule) + " occupation sum", sum, 2.0 * nocc, 1e-10);
        CHECK(r.correlation_energy < 0.0);
    }
}

static void test_reference() {
    const json ref = json::parse(read_file(std::string(PSILAB_TEST_DATA_DIR) + "/fci_reference.json"));
    int run = 0, skipped = 0;
    psilab_test::CaseCount cases("Full-CI energies against PySCF", "PSILAB_TEST_MAX_DET", true);
    for (const auto& c : ref["cases"]) {
        const std::string m = c["molecule"].get<std::string>(), b = c["basis"].get<std::string>();
        if (c["determinants"].get<double>() > max_det()) {
            ++skipped;
            ++cases.skipped;
            continue;
        }
        ++cases.run;
        const Prepared p = prepare(m, b, c["R_bohr"].get<double>());
        const int nocc = p.rhf.n_occupied;
        const FCIResultGeneral r =
            run_fci_determinants(p.mo, nocc, nocc, p.rhf.nuclear_repulsion, p.rhf.total_energy, FCIOptions());
        ++run;
        std::printf("  %-4s %-13s %10zu determinants  E_FCI = %.10f (PySCF %.10f)  %d it, %.1f s\n", m.c_str(),
                    b.c_str(), r.determinants, r.total_energy, c["fci_energy"].get<double>(), r.iterations,
                    r.ci_seconds);
        std::fflush(stdout);
        CHECK(r.converged);
        CHECK(static_cast<double>(r.determinants) == c["determinants"].get<double>());
        check_near(m + "/" + b + " E_FCI", r.total_energy, c["fci_energy"].get<double>(), 2e-9);
        check_near(m + "/" + b + " E_RHF", p.rhf.total_energy, c["rhf_energy"].get<double>(), 1e-9);
        check_near(m + "/" + b + " |C0|^2", r.hf_weight, c["hf_weight"].get<double>(), 1e-6);
        check_near(m + "/" + b + " <S^2>", r.s2, 0.0, 1e-8);
    }
    std::printf("Full-CI against PySCF: %d cases run, %d larger cases skipped (PSILAB_TEST_MAX_DET)\n", run, skipped);
    CHECK(cases.report());
    CHECK(run >= 4);
}

// Exact non-relativistic (Born-Oppenheimer) energies: Full-CI in a finite basis lies above
// them and approaches them as the basis grows.
static void test_exact_bounds() {
    struct Exact {
        const char* molecule;
        double R, energy;
        const char* source;
        const char* bases[4];
        bool monotone;  // a hierarchy of nested basis sets
    };
    const Exact cases[] = {
        {"H2", 1.4, -1.1744757142, "Pachucki, Phys. Rev. A 82, 032509 (2010)",
         {"aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ", nullptr}, true},
        {"LiH", 3.015, -8.070548, "explicitly correlated Gaussians, Tung, Pavanello & Adamowicz 2011",
         {"aug-cc-pVDZ", "aug-cc-pCVDZ", nullptr, nullptr}, false},
    };
    psilab_test::CaseCount count("Full-CI energies against exact non-relativistic energies", "PSILAB_TEST_MAX_DET",
                                 true);
    for (const Exact& e : cases) {
        double previous = 0.0;
        for (int k = 0; k < 4 && e.bases[k]; ++k) {
            const Prepared p = prepare(e.molecule, e.bases[k], e.R);
            const int nocc = p.rhf.n_occupied;
            if (binomial_count(p.mo.n, nocc) * binomial_count(p.mo.n, nocc) > max_det()) {
                ++count.skipped;
                continue;
            }
            ++count.run;
            const FCIResultGeneral r =
                run_fci_determinants(p.mo, nocc, nocc, p.rhf.nuclear_repulsion, p.rhf.total_energy, FCIOptions());
            std::printf("  %-3s R = %.3f bohr %-13s E_FCI = %.10f, %.2e E_h above the exact %.10f (%s)\n", e.molecule,
                        e.R, e.bases[k], r.total_energy, r.total_energy - e.energy, e.energy, e.source);
            CHECK(r.total_energy > e.energy);
            if (k > 0 && e.monotone) CHECK(r.total_energy < previous);
            previous = r.total_energy;
        }
    }
    CHECK(count.report());
}

static json run_json(const std::string& text) {
    char* p = psilab_run(text.c_str());
    CHECK(p != nullptr);
    if (!p) return json();
    json j = json::parse(p);
    psilab_free(p);
    return j;
}

static void test_limits_and_api() {
    // Sizes of the determinant code: H2O/aug-cc-pVDZ is not possible, LiH not from aug-cc-pVQZ on. (29.0: the limits of the CSF
    // code, one representation, are in test_csf.cpp.)
    const FCISize h2o = estimate_fci(41, 41, 5, 5, 4, 4096, 1.0);
    CHECK(!h2o.feasible && h2o.determinants > 5.6e11 && h2o.reason.find("not possible") != std::string::npos);
    CHECK(!estimate_fci(126, 126, 2, 2, 4, 4096, 1.0).feasible);  // LiH aug-cc-pVQZ
    CHECK(!estimate_fci(155, 155, 2, 2, 4, 4096, 1.0).feasible);  // LiH aug-cc-pCVQZ
    CHECK(estimate_fci(82, 82, 2, 2, 4, 4096, 1.0).feasible);     // LiH aug-cc-pCVTZ
    CHECK(estimate_fci(160, 160, 1, 1, 4, 4096, 1.0).feasible);   // H2 aug-cc-pV5Z
    CHECK(!estimate_fci(82, 82, 2, 2, 4, 512, 1.0).feasible);     // memory limit
    // 28.0 (OI-07): no beta electrons is possible; electrons that do not fit are refused by the estimate
    CHECK(estimate_fci(4, 4, 2, 0, 4, 4096, 1.0).feasible && estimate_fci(4, 4, 2, 0, 4, 4096, 1.0).determinants == 6.0);
    CHECK(estimate_fci(4, 4, 1, 0, 4, 4096, 1.0).feasible);
    {
        const FCISize no_fit = estimate_fci(1, 1, 2, 0, 4, 4096, 1.0);
        CHECK(!no_fit.feasible && no_fit.reason.find("do not fit") != std::string::npos);
        CHECK(!estimate_fci(4, 4, 0, 0, 4, 4096, 1.0).feasible && !estimate_fci(4, 4, -1, 1, 4, 4096, 1.0).feasible);
    }

    // 28.0 (OI-07): the H atom (one alpha electron, no beta electron) runs; Full-CI = SCF for one electron.
    // 27.0 failed after the SCF ("Full-CI: invalid number of electrons").
    {
        const json h = run_json(R"({"molecule":"H","basis":"6-31G","method":"FCI","printLevel":1})");
        CHECK(h["error"].is_null() && h["refusal"].is_null());
        if (h["error"].is_null() && h["fullCI"].is_object()) {
            CHECK(h["rhf"]["alphaElectrons"] == 1 && h["rhf"]["betaElectrons"] == 0);
            CHECK(h["fullCI"]["converged"].get<bool>());
            check_near("api H atom Full-CI = SCF (one electron)", h["fullCI"]["totalEnergy"].get<double>(),
                       h["rhf"]["totalEnergy"].get<double>(), 1e-10);
            double sum = 0.0;
            for (double x : h["fullCI"]["naturalOccupations"].get<std::vector<double>>()) sum += x;
            check_near("api H atom natural occupations sum", sum, 1.0, 1e-10);
        }
        // the triplet He atom does not fit into STO-3G (one orbital): refused by the estimate, before any SCF
        const json he = run_json(R"({"molecule":"He","basis":"STO-3G","method":"FCI","multiplicity":3,"reference":"UHF","estimateOnly":true})");
        CHECK(he["refusal"].is_string() && he["refusal"].get<std::string>().find("do not fit") != std::string::npos);
        CHECK(he["rhf"].is_null());
        const json he_run = run_json(R"({"molecule":"He","basis":"STO-3G","method":"FCI","multiplicity":3,"reference":"UHF"})");
        CHECK(he_run["error"].is_string() && he_run["error"].get<std::string>().find("do not fit") != std::string::npos);
        CHECK(he_run["rhf"].is_null());
    }

    const json ok = run_json(R"({"molecule":"LiH","basis":"aug-cc-pVDZ","method":"FCI","printLevel":1})");
    CHECK(ok["error"].is_null() && ok["refusal"].is_null());
    CHECK(ok["fullCI"]["converged"].get<bool>());
    CHECK(ok["fullCI"]["determinants"].get<double>() == 246016.0);
    CHECK(ok["fullCI"]["leadingDeterminants"].size() >= 3);
    CHECK(ok["fullCI"]["naturalOccupations"].size() == 32);
    CHECK(ok["estimate"]["fci"]["feasible"].get<bool>());
    CHECK(ok["report"].get<std::string>().find("Full-CI energies") != std::string::npos);
    check_near("api FCI = RHF + correlation", ok["fullCI"]["totalEnergy"].get<double>(),
               ok["rhf"]["totalEnergy"].get<double>() + ok["fullCI"]["correlationEnergy"].get<double>(), 1e-12);

    const json water = run_json(R"({"molecule":"H2O","method":"FCI"})");
    CHECK(water["error"].is_string() && water["refusal"].is_string());
    // 29.0: until 28.0 "impossible in every basis set offered", which is wrong for small ones
    CHECK(water["error"].get<std::string>().find("Full-CI is not possible here: 10 electrons (5 alpha, 5 beta) in 41 orbitals give 5.62e+11 "
                                                 "determinants") == 0);
    CHECK(water["error"].get<std::string>().find("feasible only for few electrons in small basis sets") != std::string::npos);
    CHECK(water["rhf"].is_null() && water["fullCI"].is_null());

    const json est = run_json(R"({"molecule":"LiH","basis":"aug-cc-pV5Z","method":"FCI","estimateOnly":true})");
    CHECK(est["error"].is_null());  // an estimate is not an error
    CHECK(est["refusal"].is_string() && !est["estimate"]["fci"]["feasible"].get<bool>());

    const json big = run_json(R"({"molecule":"LiH","basis":"aug-cc-pCVTZ","method":"FCI","estimateOnly":true,"threads":4})");
    CHECK(big["refusal"].is_null() && big["estimate"]["longCalculation"].get<bool>() && big["warnings"].size() == 1);
    CHECK(run_json(R"({"molecule":"H2","method":"MP9"})")["error"].is_string());
}

// 28.0 (R-22): Davidson non-convergence of the open-shell Full-CI (OH doublet, ROHF and UHF
// orbitals, STO-3G) with an unreachable residual threshold; the closed-shell branch for comparison.
static void test_open_shell_nonconvergence() {
    const double a = 1.0 / kBohrInAngstrom;
    std::vector<Atom> at(2);
    at[0].symbol = "O";
    at[0].Z = 8;
    at[1].symbol = "H";
    at[1].Z = 1;
    at[1].position = {0.0, 0.0, 0.97 * a};
    auto has_warning = [](const SinglePoint& sp) {
        for (const auto& w : sp.warnings)
            if (w.find("did not converge") != std::string::npos) return true;
        return false;
    };
    for (const char* ref : {"ROHF", "UHF"}) {
        const Molecule oh = make_custom_molecule(at, 0, "OH");
        const BasisSet b = build_basis(oh, "STO-3G", default_basis_directory());
        ElectronicOptions o;
        o.reference = ref;
        o.multiplicity = 2;
        const SinglePoint ok = run_single_point(oh, b, "FCI", o);
        CHECK(ok.converged && ok.fci && ok.fci->alpha != ok.fci->beta && !has_warning(ok));
        o.fci_residual_tol = 1.0e-30;  // cannot be reached
        const SinglePoint bad = run_single_point(oh, b, "FCI", o);
        CHECK(!bad.converged && bad.fci && !bad.fci->converged);
        CHECK(has_warning(bad));
        std::printf("     OH %s Full-CI, residual threshold 1e-30: %s\n", ref,
                    bad.warnings.empty() ? "no warning" : bad.warnings.front().c_str());
    }
    // closed shell (unchanged): the same warning
    std::vector<Atom> h2(2);
    h2[0].symbol = h2[1].symbol = "H";
    h2[0].Z = h2[1].Z = 1;
    h2[1].position = {0.0, 0.0, 0.74 * a};
    const Molecule m = make_custom_molecule(h2, 0, "H2");
    ElectronicOptions o;
    o.fci_residual_tol = 1.0e-30;
    const SinglePoint cs = run_single_point(m, build_basis(m, "6-31G", default_basis_directory()), "FCI", o);
    CHECK(!cs.converged && has_warning(cs));
}

// ---------------------------------------------------------------- 29.0: the lowest state over all symmetries

// A case of "lowest_states" in fci_reference.json. `turned`: in a general orientation and position.
struct LowestCase {
    std::string name;
    Molecule mol;
    BasisSet basis;
    int multiplicity = 1;
    double energy = 0.0, determinants = 0.0;
    std::vector<std::string> wrong;  // the references with which 28.0 gave a higher state

    std::vector<std::string> references() const { return {multiplicity == 1 ? "RHF" : "ROHF", "UHF"}; }
    bool difficult_scf() const { return name.rfind("LiH4-", 0) == 0; }  // UHF: 130 iterations, another number elsewhere
    ElectronicOptions options(const std::string& reference) const {
        ElectronicOptions o;
        o.reference = reference;
        o.multiplicity = multiplicity;
        return o;
    }
};

static LowestCase lowest_case(const json& c, bool turned = false, double moved = 0.0) {
    LowestCase l;
    l.multiplicity = c["multiplicity"].get<int>();
    l.name = c["name"].get<std::string>() + " (multiplicity " + std::to_string(l.multiplicity) + ")";
    std::vector<Atom> atoms;
    for (const auto& a : c["atoms_angstrom"]) {
        Atom x;
        x.symbol = a[0].get<std::string>();
        x.Z = atomic_number(x.symbol);
        std::array<double, 3> p{a[1].get<double>(), a[2].get<double>(), a[3].get<double>()};
        if (atoms.empty()) p[0] += moved;
        if (turned) {  // by 0.7 about z, 1.1 about x and -0.4 about z, then shifted
            const std::vector<std::pair<int, double>> rotations = {{2, 0.7}, {0, 1.1}, {2, -0.4}};
            for (const auto& [axis, angle] : rotations) {
                const int i = (axis + 1) % 3, j = (axis + 2) % 3;
                const double u = std::cos(angle) * p[i] - std::sin(angle) * p[j], v = std::sin(angle) * p[i] + std::cos(angle) * p[j];
                p[i] = u;
                p[j] = v;
            }
            p[0] += 0.31;
            p[1] -= 0.17;
            p[2] += 0.52;
        }
        for (int k = 0; k < 3; ++k) x.position[k] = p[k] / kBohrInAngstrom;
        atoms.push_back(x);
    }
    l.mol = make_custom_molecule(atoms, c["charge"].get<int>(), c["name"].get<std::string>());
    l.basis = build_basis(l.mol, c["basis"].get<std::string>(), default_basis_directory());
    l.energy = c["fci_energy"].get<double>();
    l.determinants = c["determinants"].get<double>();
    l.wrong = c["wrong_in_28"].get<std::vector<std::string>>();
    return l;
}

static const json& find_case(const json& ref, const char* name) {
    for (const auto& c : ref["lowest_states"])
        if (c["name"] == name) return c;
    throw std::runtime_error(std::string("fci_reference.json: no lowest state of ") + name);
}

static void check_lowest(const LowestCase& l, const std::string& reference, const std::string& what = "") {
    const SinglePoint sp = run_single_point(l.mol, l.basis, "FCI", l.options(reference));
    CHECK(sp.converged && sp.fci);
    if (!sp.fci) return;
    const FCIResultGeneral& f = *sp.fci;
    std::printf("  %-52s %-4s %7zu determinants  E_FCI = %.10f (PySCF %.10f)  %2d it, %zu blocks, %.1f s%s\n",
                (l.name + what).c_str(), reference.c_str(), f.determinants, f.total_energy, l.energy, f.iterations,
                f.symmetry_blocks, f.ci_seconds, f.other_symmetry ? ", another symmetry than the start" : "");
    std::fflush(stdout);
    const std::string label = l.name + what + " " + reference;
    const double S = 0.5 * (l.multiplicity - 1);
    CHECK(f.converged && static_cast<double>(f.determinants) == l.determinants);
    check_near(label + " E_FCI", f.total_energy, l.energy, 1e-9);
    check_near(label + " <S^2>", f.s2, S * (S + 1.0), 1e-8);
    CHECK(f.history.size() == static_cast<std::size_t>(f.iterations));
    if (!f.history.empty()) check_near(label + " last line of the table", f.history.back().energy, f.total_energy, 1e-11);
}

// The energies of all references against PySCF, and so against each other. In the two cases with 6-31G the two lowest states
// are only 2.5e-7 and 1.1e-7 E_h apart, less than the threshold of the residual (1e-6) resolves in the ordinary iteration.
// In C2 at 1.8 A (1Sigma_g+ and 1Delta_g) they are 4.8e-4 E_h apart, and 28.0 converged to the higher one.
static void test_lowest_states(const json& ref, bool larger) {
    int run = 0, corrected = 0;
    for (const auto& c : ref["lowest_states"]) {
        const LowestCase l = lowest_case(c);
        if ((l.determinants > 60000.0) != larger || l.difficult_scf()) continue;
        for (const std::string& reference : l.references()) {
            check_lowest(l, reference);
            ++run;
        }
        corrected += static_cast<int>(l.wrong.size());
        // one atom moved by 1e-6 A: symmetric in all printed digits, but not in the integrals
        if (l.name.rfind("HCN+, linear", 0) == 0)
            for (const std::string& reference : l.references()) check_lowest(lowest_case(c, false, 1.0e-6), reference, ", H moved by 1e-6 A");
    }
    std::printf("Lowest states against PySCF: %d energies (28.0: %d of them too high)\n", run, corrected);
    CHECK(run >= (larger ? 4 : 44) && corrected >= (larger ? 3 : 23));
}

// The energy does not depend on the orientation of the molecule (symmetry elements in no coordinate plane).
static void test_lowest_states_turned(const json& ref) {
    for (const char* name : {"CO+", "N2", "LiH2, linear", "NH2+"}) {
        const LowestCase l = lowest_case(find_case(ref, name), true);
        for (const std::string& reference : l.references()) check_lowest(l, reference, ", turned");
    }
}

// The energy does not depend on the orbitals: those of the SCF (UHF: the alpha orbitals), multiplied by rotations of all
// pairs of orbitals by up to `strength` (rad). Between 1e-9 and 1e-3 the determinants are nearly symmetric, at 0.1 they
// have no symmetry. (Much larger rotations make the iteration slow: single determinants are then a bad approximation.)
static void test_orbital_independence(const json& ref) {
    int run = 0, most = 0;
    for (const auto& c : ref["lowest_states"]) {
        const LowestCase l = lowest_case(c);
        if (l.determinants > 1500.0) continue;
        double worst = 0.0;
        for (const std::string& reference : l.references()) {
            RHFOptions so;
            so.reference = reference;
            so.multiplicity = l.multiplicity;
            const RHFResult scf = run_scf(l.mol, l.basis, so);
            CHECK(scf.converged);
            for (double strength : {0.0, 1.0e-9, 1.0e-7, 1.0e-5, 1.0e-3, 0.1}) {
                Matrix C = scf.C;
                std::uint64_t seed = 29;
                for (std::size_t p = 0; p < C.cols(); ++p)
                    for (std::size_t q = 0; q < p; ++q) {
                        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
                        const double angle = strength * (static_cast<double>(seed >> 11) / 9007199254740992.0 * 2.0 - 1.0);
                        for (std::size_t m = 0; m < C.rows(); ++m) {
                            const double a = C(m, p), b = C(m, q);
                            C(m, p) = std::cos(angle) * a - std::sin(angle) * b;
                            C(m, q) = std::sin(angle) * a + std::cos(angle) * b;
                        }
                    }
                const MOIntegrals mo = transform_to_mo(l.basis, scf.H, C, 0);
                FCIOptions o;
                o.residual_tol = ElectronicOptions().fci_residual_tol;
                o.max_iter = 200;
                const FCIResultGeneral r =
                    run_fci_determinants(mo, scf.n_alpha, scf.n_beta, scf.nuclear_repulsion, scf.total_energy, o);
                char label[160];
                std::snprintf(label, sizeof label, "%s, %s orbitals turned by up to %.0e rad", l.name.c_str(), reference.c_str(), strength);
                CHECK(r.converged);
                check_near(label, r.total_energy, l.energy, 1e-9);
                worst = std::max(worst, std::fabs(r.total_energy - l.energy));
                most = std::max(most, r.iterations);
                ++run;
            }
        }
        std::printf("  %-52s turned orbitals: largest deviation from PySCF %.1e E_h\n", l.name.c_str(), worst);
    }
    std::printf("Turned orbitals: %d energies, at most %d iterations\n", run, most);
    CHECK(run >= 156);
}

// The orbitals of the one-electron Hamiltonian H alone, with their energies: no SCF is needed.
static EigenResult core_orbitals(const LowestCase& l, Matrix& H) {
    const Matrix V = nuclear_attraction_matrix(l.basis, l.mol);
    const EigenResult s = symmetric_eigen(overlap_matrix(l.basis));
    H = kinetic_matrix(l.basis);
    const std::size_t n = H.rows();
    Matrix X(n, n);  // S^-1/2
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            H(i, j) += V(i, j);
            for (std::size_t k = 0; k < n; ++k) X(i, j) += s.vectors(i, k) * s.vectors(j, k) / std::sqrt(s.values[k]);
        }
    EigenResult e = symmetric_eigen(matmul(X, matmul(H, X)));
    e.vectors = matmul(X, e.vectors);
    return e;
}

// Degenerate orbitals (e.g. pi_x and pi_y) are defined only up to a rotation, and it depends on rounding errors which ones the
// SCF gives. Here they are turned. Fewer symmetries of the molecule are then changes of signs of orbitals, and the ground
// state can be hidden in the block of a higher state. LiH4- (the SCF is difficult, so core orbitals are used): 28.0 gave a
// state 2.9e-5 E_h higher or did not converge.
static void test_turned_degenerate_orbitals(const json& ref) {
    int run = 0, most = 0;
    double worst = 0.0;
    for (const auto& c : ref["lowest_states"]) {
        const LowestCase l = lowest_case(c);
        if (l.determinants > 30000.0) continue;
        const std::vector<std::string> references = l.difficult_scf() ? std::vector<std::string>{"core"} : l.references();
        for (const std::string& reference : references) {
            Matrix H, orbitals;
            std::vector<double> energies;
            if (reference == "core") {
                const EigenResult core = core_orbitals(l, H);
                orbitals = core.vectors;
                energies = core.values;
            } else {
                RHFOptions so;
                so.reference = reference;
                so.multiplicity = l.multiplicity;
                const RHFResult scf = run_scf(l.mol, l.basis, so);
                CHECK(scf.converged);
                H = scf.H;
                orbitals = scf.C;
                energies = scf.orbital_energies;
            }
            for (double angle : {0.0, 0.3, std::acos(-1.0) / 4.0}) {
                Matrix C = orbitals;
                int pairs = 0;
                for (std::size_t p = 1; p < C.cols(); ++p) {
                    if (std::fabs(energies[p] - energies[p - 1]) > 1.0e-6) continue;
                    ++pairs;
                    for (std::size_t m = 0; m < C.rows(); ++m) {
                        const double a = C(m, p - 1), b = C(m, p);
                        C(m, p - 1) = std::cos(angle) * a - std::sin(angle) * b;
                        C(m, p) = std::sin(angle) * a + std::cos(angle) * b;
                    }
                }
                if (pairs == 0) continue;
                const MOIntegrals mo = transform_to_mo(l.basis, H, C, 0);
                FCIOptions o;
                o.residual_tol = ElectronicOptions().fci_residual_tol;
                o.max_iter = 200;
                const int electrons = l.mol.electrons(), alpha = (electrons + l.multiplicity - 1) / 2;
                const FCIResultGeneral r =
                    run_fci_determinants(mo, alpha, electrons - alpha, l.mol.nuclear_repulsion(), 0.0, o);
                char label[200];
                std::snprintf(label, sizeof label, "%s, %d degenerate pairs of %s orbitals turned by %.2f rad", l.name.c_str(), pairs,
                              reference.c_str(), angle);
                CHECK(r.converged);
                check_near(label, r.total_energy, l.energy, 1e-9);
                worst = std::max(worst, std::fabs(r.total_energy - l.energy));
                most = std::max(most, r.iterations);
                ++run;
            }
        }
    }
    std::printf("Turned degenerate orbitals: %d energies, largest deviation from PySCF %.1e E_h, at most %d iterations\n", run,
                worst, most);
    CHECK(run >= 39);
}

static double largest_difference(const std::vector<double>& a, const std::vector<double>& b) {
    double d = a.size() == b.size() ? 0.0 : 1.0e9;
    for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) d = std::max(d, std::fabs(a[i] - b[i]));
    return d;
}

// Two equal fragments of three orbitals without coupling, turned into each other, and a seventh orbital, with
// pseudo-random integrals. In the second search the new trial vectors lie almost completely in the space of the old ones. The
// iteration must not enlarge their tiny parts of other spins; otherwise it diverges after it had almost converged.
static MOIntegrals two_fragments(std::uint64_t seed) {
    auto random = [&]() {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        return static_cast<double>(seed >> 11) / 9007199254740992.0 * 2.0 - 1.0;
    };
    for (int i = 0; i < 5; ++i) random();
    const int f = 3, n = 7;
    MOIntegrals mo;
    mo.n = n;
    mo.npair = mo.stride = n * (n + 1) / 2;
    mo.h = Matrix(n, n);
    mo.eri.assign(mo.npair * mo.stride, 0.0);
    const double off = std::pow(10.0, -0.5 - std::fabs(random()));
    const double gap = std::pow(10.0, -1.5 * std::fabs(random()));
    for (int p = 0; p < f; ++p)
        for (int q = 0; q <= p; ++q) {
            const double v = p == q ? -2.0 + gap * p : 0.2 * off * random();
            for (int z : {0, f}) mo.h(p + z, q + z) = mo.h(q + z, p + z) = v;
        }
    mo.h(6, 6) = -2.0 + 6.0 * gap;
    std::vector<Matrix> factors;  // (pq|rs) = sum_k L^k_pq L^k_rs
    for (int k = 0; k < 6; ++k) {
        Matrix a(n, n), b(n, n);
        for (int p = 0; p < f; ++p)
            for (int q = 0; q <= p; ++q) {
                const double r = random(), v = 0.35 * r * (p == q ? 1.0 : off);
                a(p, q) = a(q, p) = b(p + f, q + f) = b(q + f, p + f) = v;
            }
        factors.push_back(a);
        factors.push_back(b);
    }
    Matrix repulsion(n, n);
    for (int p = 0; p < n; ++p) repulsion(p, p) = 0.3;
    factors.push_back(repulsion);
    for (int p = 0; p < f; ++p) {
        const double angle = 0.7 * random(), c = std::cos(angle), t = std::sin(angle);
        auto turn = [&](Matrix& m) {
            for (int i = 0; i < n; ++i) {
                const double x = m(i, p), y = m(i, p + f);
                m(i, p) = c * x - t * y;
                m(i, p + f) = t * x + c * y;
            }
            for (int i = 0; i < n; ++i) {
                const double x = m(p, i), y = m(p + f, i);
                m(p, i) = c * x - t * y;
                m(p + f, i) = t * x + c * y;
            }
        };
        turn(mo.h);
        for (Matrix& m : factors) turn(m);
    }
    for (int p = 0; p < n; ++p)
        for (int q = 0; q <= p; ++q)
            for (int r = 0; r < n; ++r)
                for (int u = 0; u <= r; ++u) {
                    double v = 0.0;
                    for (const Matrix& m : factors) v += m(p, q) * m(r, u);
                    mo.eri[MOIntegrals::pair(p, q) * mo.stride + MOIntegrals::pair(r, u)] = v;
                }
    return mo;
}

static void test_spin_of_the_trial_vectors() {
    FCIOptions o;
    o.max_iter = 200;
    o.residual_tol = 1e-9;
    o.energy_tol = 1e-12;
    for (std::uint64_t seed : {406, 440}) {
        const FCIResultGeneral r = run_fci_determinants(two_fragments(seed), 2, 2, 0.0, 0.0, o);
        std::printf("  two fragments, seed %d: E = %.10f, %d iterations\n", static_cast<int>(seed), r.total_energy, r.iterations);
        CHECK(r.converged && r.search_first > 0);
        check_near("two fragments, energy", r.total_energy, seed == 406 ? -7.405652011671 : -7.399841488768, 1e-9);
        check_near("two fragments, <S^2>", r.s2, 0.0, 1e-8);
    }
    // more beta than alpha electrons: the same energy as with the spins exchanged
    const MOIntegrals mo = two_fragments(1);
    for (const auto& [a, b] : std::vector<std::pair<int, int>>{{1, 0}, {2, 1}, {3, 1}, {3, 0}}) {
        const FCIResultGeneral r = run_fci_determinants(mo, a, b, 0.0, 0.0, o), t = run_fci_determinants(mo, b, a, 0.0, 0.0, o);
        CHECK(r.converged && t.converged);
        check_near("spins exchanged", t.total_energy, r.total_energy, 1e-10);
    }
}

// ---------------------------------------------------------------- 29.0 (F29-01, F29-05, F29-07): several stretched or broken bonds

static ElectronicOptions with_code(ElectronicOptions o, const char* algorithm) {
    o.full_ci.algorithm = algorithm;
    return o;
}

// The Full-CI as psilab and the app run it. Closed shells have their own path there, with a residual threshold of 1e-6 (derivative jobs
// and run_single_point(): 1e-8), and a search that ends too early does so there most often.
static json run_as_psilab(const Molecule& m, const std::string& basis, int multiplicity, const std::string& reference, const char* algorithm) {
    json atoms = json::array();
    for (const Atom& a : m.atoms)
        atoms.push_back({{"symbol", a.symbol}, {"Z", a.Z}, {"x", a.position[0] * kBohrInAngstrom}, {"y", a.position[1] * kBohrInAngstrom}, {"z", a.position[2] * kBohrInAngstrom}});
    return run_json(json({{"molecule", "custom"}, {"atoms", atoms}, {"charge", m.charge}, {"multiplicity", multiplicity}, {"basis", basis},
                          {"method", "FCI"}, {"reference", reference}, {"fciAlgorithm", algorithm}, {"threads", 1}}).dump());
}
static bool warns_about_full_ci(const json& out) {
    for (const auto& w : out["warnings"])
        if (w.get<std::string>().find("Full-CI") != std::string::npos) return true;
    return false;
}

// "stretched_states" in fci_reference.json. Before the correction 29 of the 60 energies of psilab were wrong (up to 68 mE_h too high) or not
// converged. The ground state of such molecules has no part in common with the determinants of lowest energy, in which bonds are coupled
// to triplets, and nearly free atoms have many states of almost the same energy.
static void test_stretched_states(const json& ref, bool larger) {
    int run = 0, corrected = 0;
    double worst = 0.0;
    for (json c : ref["stretched_states"]) {
        c["wrong_in_28"] = c["wrong_before_correction"];
        const LowestCase l = lowest_case(c);
        corrected += static_cast<int>(l.wrong.size());
        for (const std::string& reference : l.references())
            for (const char* algorithm : {"csf", "determinants"}) {
                if ((l.determinants > 10000.0 && algorithm == std::string("determinants")) != larger) continue;
                const std::string label = l.name + " " + reference + " " + algorithm;
                const json out = run_as_psilab(l.mol, "STO-3G", l.multiplicity, reference, algorithm);
                CHECK(out["error"].is_null() && out["fullCI"].is_object());
                if (!out["fullCI"].is_object()) continue;
                const json& f = out["fullCI"];
                const double e = f["totalEnergy"];
                std::printf("  %-58s %-4s %-12s E_FCI = %.10f (PySCF %.10f, %2d states within 1e-5)  %3d it, %.2f s\n", l.name.c_str(), reference.c_str(),
                            algorithm, e, l.energy, c["states_within_1e_5"].get<int>(), f["iterations"].get<int>(), f["ciSeconds"].get<double>());
                std::fflush(stdout);
                CHECK(f["converged"].get<bool>() && !warns_about_full_ci(out));
                check_near(label, e, l.energy, 1e-9);
                check_near(label + " <S^2>", f["S2"], 0.25 * (l.multiplicity * l.multiplicity - 1), 1e-8);
                CHECK(f["history"].size() == f["iterations"].get<std::size_t>());
                if (!f["history"].empty()) check_near(label + " last line of the table", f["history"].back()["totalEnergy"], e, 1e-11);
                worst = std::max(worst, std::fabs(e - l.energy));
                ++run;
                if (reference == "UHF") continue;
                const SinglePoint sp = run_single_point(l.mol, l.basis, "FCI", with_code(l.options(reference), algorithm));  // residual 1e-8
                CHECK(sp.converged);
                check_near(label + ", residual 1e-8", sp.energy, l.energy, 1e-9);
            }
    }
    std::printf("Stretched molecules against PySCF: %d energies, largest deviation %.1e E_h (before the correction %d were wrong)\n", run, worst, corrected);
    CHECK(run == (larger ? 2 : 58) && corrected == 29);
}

// Clusters of `pairs` H2 molecules without symmetry: bonds of low to high (angstrom), distances between them of 3.5 to 6.
static Molecule random_cluster(std::uint64_t& seed, int pairs, double low, double high) {
    auto random = [&](double a, double b) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        return a + (b - a) * (static_cast<double>(seed >> 11) / 9007199254740992.0);
    };
    std::vector<Atom> atoms;
    double z = 0.0;
    for (int k = 0; k < pairs; ++k) {
        const double r = random(low, high), x = random(-0.5, 0.5), y = random(-0.5, 0.5), angle = random(-3.0, 3.0);
        for (int i = 0; i < 2; ++i) {
            Atom a;
            a.symbol = "H";
            a.Z = 1;
            a.position = {(x + i * r * std::cos(angle)) / kBohrInAngstrom, (y + i * r * std::sin(angle)) / kBohrInAngstrom, z / kBohrInAngstrom};
            atoms.push_back(a);
        }
        z += random(3.5, 6.0);
    }
    return make_custom_molecule(atoms, 0, "H" + std::to_string(2 * pairs));
}

// The lowest singlet of an H cluster with 400 determinants: the whole matrix, in the orbitals of the one-electron Hamiltonian.
static double exact_singlet(const Molecule& m) {
    LowestCase l;
    l.mol = m;
    l.basis = build_basis(m, "STO-3G", default_basis_directory());
    Matrix H;
    const EigenResult core = core_orbitals(l, H);
    return brute_force_ground_state(transform_to_mo(l.basis, H, core.vectors, 0), 3, 3, true) + m.nuclear_repulsion();
}

static void test_random_clusters(bool larger) {
    std::uint64_t seed = 2901;
    double worst = 0.0;
    int run = 0;
    auto energies = [&](const Molecule& m) {
        std::vector<double> e;
        for (const char* algorithm : {"csf", "determinants"}) {
            const json out = run_as_psilab(m, "STO-3G", 1, "RHF", algorithm);
            CHECK(out["error"].is_null() && out["fullCI"]["converged"].get<bool>() && !warns_about_full_ci(out));
            e.push_back(out["fullCI"]["totalEnergy"]);
            ++run;
        }
        return e;
    };
    // H6: the whole matrix of 400 determinants
    for (int i = 0; i < 40 && !larger; ++i) {
        const Molecule m = random_cluster(seed, 3, 1.4, 3.6);
        const double exact = exact_singlet(m);
        for (double e : energies(m)) {
            check_near("random H6 cluster " + std::to_string(i), e, exact, 1e-9);
            worst = std::max(worst, std::fabs(e - exact));
        }
    }
    // H8 (4,900 determinants) and H10 (63,504): both codes, whose orbitals, vectors and searches differ
    for (int i = 0; i < (larger ? 3 : 12); ++i) {
        const std::vector<double> e = energies(random_cluster(seed, larger ? 5 : 4, 1.5, 3.2));
        const std::string name = std::string("random ") + (larger ? "H10" : "H8") + " cluster " + std::to_string(i);
        check_near(name + ", CSFs - determinants", e[0], e[1], 1e-9);
        worst = std::max(worst, std::fabs(e[0] - e[1]));
        std::printf("  %s: %.10f, %.10f\n", name.c_str(), e[0], e[1]);
        std::fflush(stdout);
    }
    std::printf("Random clusters: %d energies, largest deviation %.1e E_h\n", run, worst);
}

// Three stretched H2, or six nearly free atoms, with rounded coordinates: the search uses a group that holds only approximately, and the last iterations all
// integrals. States that the exact symmetry would separate then mix, and hidden ones can lie below them in the smaller group.
static void test_nearly_symmetric_clusters() {
    std::uint64_t seed = 77;
    auto random = [&](double a, double b) {
        seed = seed * 6364136223846793005ull + 1442695040888963407ull;
        return a + (b - a) * (static_cast<double>(seed >> 11) / 9007199254740992.0);
    };
    double worst = 0.0;
    for (int i = 0; i < 18; ++i) {
        const bool atoms_only = i % 3 == 2;
        const double noise = std::pow(10.0, -3.5 - (i % 4)), bond = atoms_only ? random(4.2, 5.2) : random(1.9, 3.0),
                     distance = atoms_only ? random(4.6, 6.0) : random(3.4, 5.0);
        std::vector<Atom> atoms;
        for (int k = -1; k <= 1; ++k)
            for (int s : {-1, 1}) {
                Atom a;
                a.symbol = "H";
                a.Z = 1;
                a.position = {(0.5 * s * bond + noise * random(-1.0, 1.0)) / kBohrInAngstrom, noise * random(-1.0, 1.0) / kBohrInAngstrom,
                              (k * distance + noise * random(-1.0, 1.0)) / kBohrInAngstrom};
                atoms.push_back(a);
            }
        const Molecule m = make_custom_molecule(atoms, 0, "H6");
        const double exact = exact_singlet(m);
        const std::string name = "nearly symmetric H6 " + std::to_string(i);
        for (const char* algorithm : {"csf", "determinants"}) {
            const json out = run_as_psilab(m, "STO-3G", 1, "RHF", algorithm);
            CHECK(out["fullCI"]["converged"].get<bool>() && !warns_about_full_ci(out));
            check_near(name + ", " + algorithm, out["fullCI"]["totalEnergy"], exact, 1e-9);
            worst = std::max(worst, std::fabs(out["fullCI"]["totalEnergy"].get<double>() - exact));
        }
        // derivatives need the group that holds exactly
        const GradientResult g = run_gradient(m, build_basis(m, "STO-3G", default_basis_directory()), "FCI", ElectronicOptions());
        check_near(name + ", energy of the gradient", g.point.energy, exact, 1e-9);
    }
    std::printf("Nearly symmetric clusters: largest deviation %.1e E_h\n", worst);
}

// If the search for several states does not end within the iterations allowed, a converged state stays converged, with a warning.
static void test_incomplete_check(const json& ref) {
    for (json c : ref["stretched_states"]) {
        if (c["name"] != "H8, nearly free atoms") continue;
        c["wrong_in_28"] = json::array();
        const LowestCase l = lowest_case(c);
        const RHFResult scf = run_scf(l.mol, l.basis, RHFOptions());
        for (const char* algorithm : {"csf", "determinants"}) {
            FCISettings settings;
            settings.algorithm = algorithm;
            FCIOptions o;
            int warned = 0;
            for (o.max_iter = 10; o.max_iter <= 22; ++o.max_iter) {  // the first search needs up to 10 iterations, the group about 40
                const FCIResultGeneral f = run_full_ci(l.mol, l.basis, scf, settings, o).result;
                const std::vector<std::string> w = full_ci_warnings(f, scf, std::nullopt);
                CHECK(f.total_energy > l.energy - 1e-9);
                if (!f.converged) continue;
                CHECK(f.total_energy < l.energy + (f.check_complete ? 1e-9 : 1e-5));
                CHECK(w.size() == (f.check_complete ? 0 : 1));
                if (f.check_complete || w.empty()) continue;
                CHECK(w[0].find("did not end") != std::string::npos);
                CHECK(fci_report_section(f, scf.total_energy, "RHF", 1).find("; the search did not end") != std::string::npos);
                ++warned;
            }
            CHECK(warned > 0);
            o.max_iter = 100;
            const FCIResultGeneral all = run_full_ci(l.mol, l.basis, scf, settings, o).result;
            CHECK(all.converged && all.check_complete && all.group_states >= 14 && full_ci_warnings(all, scf, std::nullopt).empty());
        }
    }
}

// The gradient belongs to the lower state too: both codes against differences of energies.
static void test_stretched_gradient(const json& ref) {
    for (json c : ref["stretched_states"]) {
        if (c["name"] != "H6, three stretched H2") continue;
        c["wrong_in_28"] = json::array();
        const LowestCase l = lowest_case(c);
        ElectronicOptions o = l.options("RHF");
        o.fci_residual_tol = 1.0e-10;
        const std::vector<double> n = run_gradient(l.mol, l.basis, "FCI", o, nullptr, ElectronicCallbacks(), true).gradient;
        for (const char* algorithm : {"csf", "determinants"}) {
            const GradientResult g = run_gradient(l.mol, l.basis, "FCI", with_code(o, algorithm));
            CHECK(g.analytic);
            check_near(std::string("stretched H6, energy of the gradient, ") + algorithm, g.point.energy, l.energy, 1e-9);
            check_near(std::string("stretched H6, gradient - differences of energies, ") + algorithm, largest_difference(g.gradient, n), 0.0, 1e-6);
        }
    }
}

// The energy of a UHF determinant is an upper bound of the lowest energy of its M_S. Singlet C atom: the UHF solution of the stability
// analysis is half a triplet, and the 3P state lies lower than 1D, so there is a warning; none for ordinary molecules.
static void test_lower_energy_known() {
    auto warning = [](const Molecule& m, const char* algorithm) {
        const json out = run_as_psilab(m, "STO-3G", 1, "RHF", algorithm);
        CHECK(out["error"].is_null() && out["fullCI"]["converged"].get<bool>());
        for (const auto& w : out["warnings"])
            if (w.get<std::string>().find("The Full-CI energy lies") == 0) return w.get<std::string>();
        return std::string();
    };
    Atom c;
    c.symbol = "C";
    c.Z = 6;
    const Molecule carbon = make_custom_molecule({c}, 0, "C"), water = make_molecule("H2O", 0.9572 / kBohrInAngstrom, 104.52);
    for (const char* algorithm : {"csf", "determinants"}) {
        const std::string w = warning(carbon, algorithm);
        CHECK(w.find("a state of higher spin") != std::string::npos && w.find("UHF") != std::string::npos);
        CHECK(warning(water, algorithm).empty());
        if (algorithm == std::string("csf")) std::printf("  C atom, singlet: %s\n", w.c_str());
    }
}

// Gradient, Hessian, dipole moment and natural occupations are the same with both references, and the gradient equals
// the central differences of the energies. 28.0: another state with one of them, or "Full-CI response: H - E is
// not positive in the complement of the ground state". A spatially degenerate state (CO, 3Pi) can be another
// component with the other reference, so only its energy and gradient are compared.
static void test_lowest_state_derivatives(const json& ref, bool larger) {
    struct Case {
        const char* name;
        bool hessian;
    };
    const std::vector<Case> cases = larger ? std::vector<Case>{{"CO+", true}, {"BN", true}, {"CO", false}}
                                           : std::vector<Case>{{"LiH2, linear", true}, {"NH2+", true}, {"H2O2+", true}};
    for (const Case& c : cases) {
        const LowestCase l = lowest_case(find_case(ref, c.name));
        std::vector<GradientResult> g;
        std::vector<HessianResult> h;
        for (const std::string& reference : l.references()) {
            ElectronicOptions o = l.options(reference);
            o.fci_residual_tol = 1.0e-10;
            g.push_back(run_gradient(l.mol, l.basis, "FCI", o));
            check_near(l.name + " " + reference + " energy of the gradient", g.back().point.energy, l.energy, 1e-9);
            CHECK(g.back().analytic);
            if (c.hessian) {
                h.push_back(run_hessian(l.mol, l.basis, "FCI", o));
                CHECK(h.back().analytic);
            }
        }
        std::vector<double> n;  // central differences of the energies with two steps, extrapolated (error of fourth order)
        for (double step : {0.004, 0.002}) {
            ElectronicOptions o = l.options("UHF");
            o.fci_residual_tol = 1.0e-10;
            o.numerical_step = step;
            const std::vector<double> d = run_gradient(l.mol, l.basis, "FCI", o, nullptr, ElectronicCallbacks(), true).gradient;
            if (n.empty()) n = d;
            else for (std::size_t i = 0; i < n.size(); ++i) n[i] = (4.0 * d[i] - n[i]) / 3.0;
        }
        const double dg = largest_difference(g[0].gradient, g[1].gradient), dn = largest_difference(g[1].gradient, n);
        double dh = 0.0, dd = 0.0, dm = 0.0;
        if (c.hessian) {
            for (std::size_t i = 0; i < h[0].hessian.rows(); ++i)
                for (std::size_t j = 0; j < h[0].hessian.cols(); ++j) dh = std::max(dh, std::fabs(h[0].hessian(i, j) - h[1].hessian(i, j)));
            for (std::size_t i = 0; i < h[0].dipole_derivatives.size(); ++i)
                for (int k = 0; k < 3; ++k) dd = std::max(dd, std::fabs(h[0].dipole_derivatives[i][k] - h[1].dipole_derivatives[i][k]));
            for (int k = 0; k < 3; ++k) dm = std::max(dm, std::fabs(g[0].dipole[k] - g[1].dipole[k]));
        }
        const double dq = largest_difference(g[0].point.fci->natural_occupations, g[1].point.fci->natural_occupations);
        std::printf("  %-28s %s - UHF orbitals: gradient %.1e, Hessian %.1e, dipole moment %.1e and derivatives %.1e, natural "
                    "occupations %.1e; gradient - differences %.1e\n",
                    l.name.c_str(), l.references()[0].c_str(), dg, dh, dm, dd, dq, dn);
        check_near(l.name + " gradient, both references", dg, 0.0, 1e-7);
        check_near(l.name + " gradient - differences of energies", dn, 0.0, 1e-7);
        check_near(l.name + " Hessian, both references", dh, 0.0, 1e-6);
        check_near(l.name + " dipole moment, both references", dm, 0.0, 1e-7);
        check_near(l.name + " dipole derivatives, both references", dd, 0.0, 1e-6);
        check_near(l.name + " natural occupations, both references", dq, 0.0, 1e-7);
    }
}

// The same through the JSON interface of the app and of psilab, whose closed-shell energies have their own path (residual
// 1e-6): 28.0 gave a higher state for all three molecules with RHF orbitals.
static void test_lowest_states_api(const json& ref) {
    for (const char* name : {"H2O2+", "NH2+", "H4, square"}) {
        const json& c = find_case(ref, name);
        const std::string irrep = name == std::string("H4, square") ? "B3g" : "A1", group = irrep == "A1" ? "C2v" : "D2h";
        json atoms = json::array();
        for (const auto& a : c["atoms_angstrom"])
            atoms.push_back({{"symbol", a[0]}, {"Z", atomic_number(a[0].get<std::string>())}, {"x", a[1]}, {"y", a[2]}, {"z", a[3]}});
        for (const char* reference : {"RHF", "UHF"}) {
            const json input = {{"molecule", "custom"}, {"atoms", atoms}, {"charge", c["charge"]}, {"multiplicity", 1}, {"basis", "STO-3G"},
                                {"method", "FCI"}, {"reference", reference}, {"printLevel", 2}};
            const json out = run_json(input.dump());
            CHECK(out["error"].is_null() && out["fullCI"].is_object());
            if (!out["fullCI"].is_object()) continue;
            CHECK(out["fullCI"]["converged"].get<bool>());
            check_near(std::string("api ") + name + " " + reference + " E_FCI", out["fullCI"]["totalEnergy"].get<double>(),
                       c["fci_energy"].get<double>(), 1e-9);
            // 29.0: the CSF code names the representation; the determinant code says that the symmetry is another one
            CHECK(out["fullCI"]["representation"] == irrep && out["fullCI"]["group"] == group);
            CHECK(out["report"].get<std::string>().find("    state: singlet " + irrep +
                                                        " (the lowest state of all representations)\n") != std::string::npos);
            json determinants = input;
            determinants["fciAlgorithm"] = "determinants";
            const json old = run_json(determinants.dump());
            check_near(std::string("api ") + name + " " + reference + " E_FCI, determinants", old["fullCI"]["totalEnergy"].get<double>(),
                       c["fci_energy"].get<double>(), 1e-9);
            // The start determinant has another symmetry, so the report has a note. Exception: in the square H4 the two highest
            // electrons sit in a degenerate pair of orbitals, whose orientation in the first SCF iteration depends on the last bits
            // of the arithmetic. About 1 UHF calculation in 50 (tiny shifts of the atoms, DIIS or EDIIS) ends in another solution,
            // 76 mE_h higher, whose determinant has the symmetry of the ground state: then there must be no note.
            const double e_scf = old["rhf"]["totalEnergy"];
            const bool other = name == std::string("H4, square") && std::fabs(e_scf + 1.70593124) < 1e-6;
            if (name == std::string("H4, square")) check_near(std::string("api H4, square ") + reference + " E_SCF", e_scf, other ? -1.70593124 : -1.78236132, 1e-6);
            CHECK((old["report"].get<std::string>().find("note: this state has another spatial symmetry") != std::string::npos) == !other);
            CHECK(!old["fullCI"].contains("representation"));
        }
    }
}

// The report names the reference (28.0: "RHF" for UHF and ROHF too, "ROHF orbitals" for UHF) and says when the state has
// another symmetry than the start determinant. The lines of an RHF reference are unchanged. 29.0: the report of the CSF code
// (default) names the UHF natural orbitals and the representation instead.
static void test_report_of_the_reference(const json& ref) {
    auto report = [&](const char* name, const std::string& reference, const char* algorithm = "determinants") {
        const LowestCase l = lowest_case(find_case(ref, name));
        ElectronicOptions options = l.options(reference);
        options.full_ci.algorithm = algorithm;
        const SinglePoint sp = run_single_point(l.mol, l.basis, "FCI", options);
        return fci_report_section(*sp.fci, sp.rhf.total_energy, sp.rhf.reference, 2);
    };
    auto has = [](const std::string& text, const std::string& part) { return text.find(part) != std::string::npos; };
    const std::string note = "    note: this state has another spatial symmetry than the determinant of lowest energy\n";
    const std::string uhf = report("LiH2, linear", "UHF"), rohf = report("LiH2, linear", "ROHF"), rhf = report("H2O2+", "RHF");
    CHECK(has(uhf, "    integral transformation to the UHF alpha orbitals: ") && has(uhf, "\n    UHF energy                "));
    CHECK(has(uhf, "    weight of the determinant of the UHF alpha orbitals |C_0|^2  "));
    CHECK(has(uhf, "excitation level relative to the lowest UHF alpha orbitals)\n") && has(uhf, note));
    CHECK(!has(uhf, "RHF") && !has(uhf, "ROHF"));
    CHECK(has(rohf, "    integral transformation to the ROHF orbitals: ") && has(rohf, "\n    ROHF energy               "));
    CHECK(has(rohf, "    weight of the ROHF determinant |C_0|^2  ") && has(rohf, "excitation level relative to ROHF)\n"));
    CHECK(!has(rohf, " RHF") && !has(rohf, note));
    CHECK(has(rhf, "    integral transformation to the RHF orbitals: ") && has(rhf, "\n    RHF energy                "));
    CHECK(has(rhf, "    weight of the RHF determinant |C_0|^2  ") && has(rhf, "excitation level relative to RHF)\n") && has(rhf, note));
    const std::string uhf_csf = report("LiH2, linear", "UHF", "csf"), rohf_csf = report("LiH2, linear", "ROHF", "csf");
    CHECK(has(uhf_csf, "    integral transformation to the UHF natural orbitals: ") && has(uhf_csf, "\n    UHF energy                "));
    CHECK(has(uhf_csf, "    weight of the UHF determinant |C_0|^2  "));
    CHECK(has(uhf_csf, "excitation level relative to the first orbitals of the CI)\n") && !has(uhf_csf, note));
    CHECK(has(uhf_csf, "Orbitals of the CI (natural orbitals of the UHF density, for both spins; the first "));
    CHECK(has(uhf_csf, "    Abelian point group D2h (subgroup of D∞h); axes in the input frame:\n"));
    CHECK(has(uhf_csf, "    state: doublet B1u, in the linear molecule Σu⁺ or Δu (the lowest state of all representations)\n"));
    CHECK(has(uhf_csf, "      B1u  ") && has(uhf_csf, "  state reported\n") && has(uhf_csf, "  higher (search ended)\n"));
    CHECK(has(rohf_csf, "    integral transformation to the ROHF orbitals: ") && has(rohf_csf, "\n    ROHF energy               "));
    CHECK(has(rohf_csf, "    weight of the ROHF determinant |C_0|^2  ") && has(rohf_csf, "excitation level relative to ROHF)\n"));
    CHECK(has(rohf_csf, "Orbitals of the CI (ROHF orbitals, symmetry-adapted; the first "));
}

int main(int argc, char** argv) {
    psilab_test::print_limits();
    const bool larger = argc > 1 && std::string(argv[1]) == "long";  // only the larger cases of 29.0
    try {
        const json ref = json::parse(read_file(std::string(PSILAB_TEST_DATA_DIR) + "/fci_reference.json"));
        if (!larger) {
            test_strings();
            test_brute_force();
            test_reference();
            test_exact_bounds();
            test_limits_and_api();
            test_open_shell_nonconvergence();
            test_lowest_states_turned(ref);
            test_turned_degenerate_orbitals(ref);
            test_orbital_independence(ref);
            test_spin_of_the_trial_vectors();
            test_report_of_the_reference(ref);
            test_lowest_states_api(ref);
            test_stretched_gradient(ref);
            test_nearly_symmetric_clusters();
            test_incomplete_check(ref);
            test_lower_energy_known();
        }
        test_stretched_states(ref, larger);
        test_random_clusters(larger);
        test_lowest_states(ref, larger);
        test_lowest_state_derivatives(ref, larger);
    } catch (const std::exception& e) {
        std::printf("FAIL exception: %s\n", e.what());
        ++g_failures;
    }
    std::printf("%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
