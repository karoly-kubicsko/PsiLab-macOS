// Tests of the correlated methods of ΨLab 15.0 (CTest):
//  - the energies of MP2-MP5, CISD, CISD(T), CISDT, CISDTQ, QCISD, QCISD(T), QCISDT, QCISDTQ and
//    CCSD ... CCSDTQ of the spin-orbital engine, on RHF, UHF and ROHF references, against brute-force
//    references in the determinant space (backend/tests/data/so_reference.json, written by
//    reference/so_brute_force.py from the published definitions of the methods, independently of the
//    engine's generated equations; 28.0: ROHF cases and ROMPn order by order);
//  - (28.0) exactness: CI-n = CC-n = Full-CI for 2, 3 and 4 electrons (RHF, UHF, ROHF references);
//  - (28.0) size consistency of QCISD, QCISD(T), QCISDT and QCISDTQ at 100 Å (RHF, UHF, ROHF);
//  - closed-shell analytic gradients against differences of energies and an analytic Hessian
//    against differences of analytic gradients;
//  - UHF-based analytic gradients against differences of energies;
//  - (open_shell_correlated.h) the orbital part of the open-shell derivatives against the UHF and
//    ROHF SCF gradients and Hessians, ROHF-based analytic gradients against differences of
//    energies, and UHF- and ROHF-based analytic Hessians and dipole derivatives against
//    differences of analytic gradients and relaxed dipole moments (OH, H2O+);
//  - open-shell Full-CI (ROHF and UHF orbitals): the energy of the spin-resolved densities, the
//    gradient against differences of energies, the Hessian and dipole derivatives against
//    differences of analytic gradients and dipole moments (OH, H2O+).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

#include "psilab/basis.h"
#include "psilab/ci.h"
#include "psilab/gto_derivatives.h"
#include "psilab/molecule.h"
#include "psilab/mo_integrals.h"
#include "psilab/open_shell_correlated.h"
#include "psilab/rhf.h"
#include "psilab/scf_derivatives.h"
#include "psilab/so_derivatives.h"
#include "psilab/so_methods.h"
#include "psilab/uhf_correlated.h"
#include "nlohmann/json.hpp"

using nlohmann::json;
using namespace psilab;

static int g_checks = 0, g_failures = 0;

static void check_near(const std::string& name, double got, double want, double tol) {
    ++g_checks;
    const bool ok = std::fabs(got - want) <= tol;
    if (!ok) ++g_failures;
    std::printf("%s %-44s got %.12f expected %.12f (diff %.1e)\n", ok ? "ok  " : "FAIL", name.c_str(), got, want,
                got - want);
}

static void check_small(const std::string& name, double value, double tol) {
    ++g_checks;
    const bool ok = std::isfinite(value) && std::fabs(value) <= tol;
    if (!ok) ++g_failures;
    std::printf("%s %-44s %.2e (tolerance %.0e)\n", ok ? "ok  " : "FAIL", name.c_str(), value, tol);
}

static std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

static std::string basis_name(const std::string& file) {
    if (file == "sto-3g.gbs") return "STO-3G";
    if (file == "6-31g.gbs") return "6-31G";
    throw std::runtime_error("unexpected basis file " + file);
}

// One SCF reference with its MO integrals and the engine's Hamiltonian.
struct Reference {
    RHFResult scf;
    MOIntegrals aa, bb, ab;
    SpatialHamiltonian H;
};

static void build_reference(Reference& r, const Molecule& mol, const BasisSet& b0, const std::string& ref, int mult,
                            const RHFResult* guess) {
    const BasisSet b = basis_at_geometry(b0, mol);
    RHFOptions o;
    o.reference = ref;
    o.multiplicity = mult;
    o.energy_tol = 1e-13;
    o.gradient_tol = 1e-11;
    o.max_iter = 400;
    if (guess) {
        o.guess_orbitals = &guess->C;
        if (ref == "UHF") o.guess_orbitals_b = &guess->Cb;
    }
    r.scf = run_scf(mol, b, o);
    r.aa = transform_to_mo(b, r.scf.H, r.scf.C, 0);
    if (ref == "UHF") {
        r.bb = transform_to_mo(b, r.scf.H, r.scf.Cb, 0);
        r.ab = transform_to_mo_mixed(b, r.scf.C, r.scf.Cb, 0);
        SpatialHamiltonian& H = r.H;
        H.n[0] = H.n[1] = r.aa.n;
        H.nocc[0] = r.scf.n_alpha;
        H.nocc[1] = r.scf.n_beta;
        H.h[0] = r.aa.h;
        H.h[1] = r.bb.h;
        H.aa = &r.aa;
        H.bb = &r.bb;
        H.ab = &r.ab;
        H.nuclear_repulsion = r.scf.nuclear_repulsion;
        H.restricted = false;
    } else {
        r.H = closed_shell_hamiltonian(r.aa, r.scf.n_occupied, r.scf.nuclear_repulsion);
        if (ref == "ROHF") {  // one set of orbitals, alpha and beta occupations
            r.H.nocc[0] = r.scf.n_alpha;
            r.H.nocc[1] = r.scf.n_beta;
        }
    }
}

static SOOptions tight() {
    SOOptions so;
    so.amplitude_tol = 1e-11;
    so.energy_tol = 1e-13;
    so.max_iter = 300;
    return so;
}

static Molecule molecule_from(const json& atoms, int charge) {
    std::vector<Atom> list;
    for (const auto& a : atoms) {
        Atom at;
        at.Z = atomic_number(a[0].get<std::string>());
        for (int k = 0; k < 3; ++k) at.position[static_cast<std::size_t>(k)] = a[1][static_cast<std::size_t>(k)].get<double>();
        list.push_back(at);
    }
    return make_custom_molecule(list, charge, "test");
}

// 28.0 (review of 27.0, R-07, R-32): the energies of every method against the determinant-space reference
// (reference/so_brute_force.py, written from the published definitions; RHF, UHF and ROHF cases) within
// kEnergyTol, and the Moller-Plesset orders E(2) ... E(5) of MP5 (ROMPn for ROHF) one by one.
// kEnergyTol: the largest deviation measured (Linux, GCC, all 16 cases and the MP orders) is 2.2e-12 E_h; the
// tolerance leaves a factor of about 5 for other compilers and BLAS libraries (27.0: 2e-8).
// 28.0 (B9, OI-34): 2.2e-12 E_h on Linux (GCC, portable GEMM) and on macOS (Apple clang, Accelerate) in every
// CI run since B4 (backend runs 630-642): LiH/6-31G RHF MP2 and its E(2) (next: CH2 UHF MP2, 1.2e-12). It is not
// the SCF energy (LiH: 3.6e-15) but an error of the stored reference. MP2 is not stationary in the orbital
// rotations, so the residual orbital gradient of an SCF enters E(2) linearly; so_brute_force.py stops PySCF's SCF
// at conv_tol_grad = 1e-10. Measured (B9): PsiLab's own SCF threshold 1e-9 ... 1e-13 changes the LiH MP2
// deviation by < 3e-13 (1e-7: 6e-11); PySCF 2.15.1 at conv_tol_grad 1e-11 or 1e-12 gives MP2 within 2.4e-13 of
// PsiLab (LiH) and 1.6e-13 (CH2) and 2.0e-12 and 1.1e-12 away from the stored values. The methods with single
// excitations (CI, QCI, CC) absorb the orbital error in T1/C1 and agree within 8.1e-13. The tolerance stays
// 1e-11 (a factor of 4.5); a regenerated reference (conv_tol_grad 1e-12) is a maintainer decision (B9 PR).
// Each case prints SCF - reference and its largest deviations of E and of the correlation energy E - E_SCF.
static const double kEnergyTol = 1e-11;

static void test_energies(bool long_group) {
    const json data = json::parse(read_file(std::string(PSILAB_TEST_DATA_DIR) + "/so_reference.json"));
    double worst = 0.0, worst_corr = 0.0;
    std::string worst_name, worst_corr_name;
    for (const auto& c : data["cases"]) {
        const std::string name = c["name"].get<std::string>();
        const std::string ref = c["reference"].get<std::string>();
        if (long_group && name != "LiH") continue;
        const int mult = c["multiplicity"].get<int>();
        Molecule mol = molecule_from(c["atoms"], c["charge"].get<int>());
        BasisSet b = build_basis(mol, basis_name(c["basis_file"].get<std::string>()), "");
        mol = attach_ecps(mol, b);
        Reference r;
        build_reference(r, mol, b, ref, mult, nullptr);
        const double scf_ref = c["scf"].get<double>();
        const double dscf = r.scf.total_energy - scf_ref;
        check_near(name + " " + ref + " SCF", r.scf.total_energy, scf_ref, 1e-9);
        double case_worst = 0.0, case_worst_corr = 0.0;
        for (auto it = c["energies"].begin(); it != c["energies"].end(); ++it) {
            const std::string key = it.key();
            if (key == "Full-CI") continue;  // test_exactness
            // 28.0 (B9, OI-35): CCSDTQ of the stretched H2O, CH2 (ROHF) and H2O+ (ROHF) (skipped in WP3 for the
            // 60-min CI limit of the time) runs again, in every run. The quadruples of LiH/6-31G (CISDTQ, CCSDTQ,
            // QCISDTQ; skipped since before WP3) form the group "long" (ctest psilab_so_long_tests, label long),
            // which the weekly job rhf-full runs (LONG_GROUP_NOTE).
            const bool is_long = name == "LiH" && (key == "CISDTQ" || key == "CCSDTQ" || key == "QCISDTQ");
            if (is_long != long_group) {
                if (is_long) std::printf("skip %s %s %s (group long: ctest psilab_so_long_tests, label long, weekly)\n",
                                         name.c_str(), ref.c_str(), key.c_str());
                continue;
            }
            // CI-n and CC-n of the cases with n <= 4 electrons are Full-CI: test_exactness runs them
            const int nel = c["electrons"].get<int>();
            static const char* exact_ci[5] = {nullptr, nullptr, "CISD", "CISDT", "CISDTQ"};
            static const char* exact_cc[5] = {nullptr, nullptr, "CCSD", "CCSDT", "CCSDTQ"};
            if (name != "LiH" && nel >= 2 && nel <= 4 && (key == exact_ci[nel] || key == exact_cc[nel])) continue;
            SOResult res = run_so_method(key, r.H, ref, tight());
            if (res.seconds > 5.0) std::printf("time %s %s %s %.1f s\n", name.c_str(), ref.c_str(), key.c_str(), res.seconds);
            const double want = it.value().get<double>();
            const std::string label = name + " " + ref + " " + key;
            check_near(label, res.total_energy, want, kEnergyTol);
            const double d = std::fabs(res.total_energy - want);
            // the correlation energy E - E_SCF of PsiLab against that of the reference (printed, not asserted)
            const double dc = std::fabs((res.total_energy - r.scf.total_energy) - (want - scf_ref));
            if (d > worst) worst = d, worst_name = label;
            if (dc > worst_corr) worst_corr = dc, worst_corr_name = label;
            case_worst = std::max(case_worst, d);
            case_worst_corr = std::max(case_worst_corr, dc);
            if (key == "MP5" && c.contains("mp_orders")) {
                for (const SOEnergyTerm& t : res.terms) {
                    if (!c["mp_orders"].contains(t.label)) continue;
                    const double w = c["mp_orders"][t.label].get<double>();
                    // the orders are parts of the correlation energy: no SCF energy in them
                    check_near(name + " " + ref + " MP " + t.label, t.value, w, kEnergyTol);
                    const double dm = std::fabs(t.value - w);
                    if (dm > worst_corr) worst_corr = dm, worst_corr_name = name + " " + ref + " MP " + t.label;
                    case_worst_corr = std::max(case_worst_corr, dm);
                }
            }
        }
        std::printf("info %-12s %-4s SCF - reference %+.3e E_h; largest |E - reference| %.3e, |E_corr - reference| %.3e E_h\n",
                    name.c_str(), ref.c_str(), dscf, case_worst, case_worst_corr);
    }
    std::printf("largest |PsiLab - reference| over all energies: %.1e E_h (tolerance %.0e; %.3e, %s)\n", worst,
                kEnergyTol, worst, worst_name.c_str());
    std::printf("largest |PsiLab - reference| over the correlation energies E - E_SCF: %.1e E_h (printed only; %.3e, %s)\n",
                worst_corr, worst_corr, worst_corr_name.c_str());
}

static FCIOptions exact_fci_options() {
    FCIOptions fo;
    fo.residual_tol = 1e-10;
    fo.energy_tol = 1e-14;
    fo.max_iter = 300;
    return fo;
}

// 28.0 (OI-01): the natural occupations of a Full-CI add up to the number of electrons (also n_alpha != n_beta).
static void check_natural_occupations(const std::string& label, const FCIResultGeneral& f, int electrons) {
    double sum = 0.0;
    for (double x : f.natural_occupations) sum += x;
    check_near(label + "natural occupations sum", sum, electrons, 1e-10);
}

// 28.0 (R-07): CI-n and CC-n are Full-CI for n >= the number of electrons (2, 3 and 4 electrons; closed shells
// with RHF, open shells with UHF and ROHF references), against PsiLab's determinant Full-CI and the reference's
// Full-CI. QCI-n is not exact for n electrons (Cremer and He, Theor. Chim. Acta 88 (1994) 47, p. 63); its
// deviation is printed, not asserted.
static void test_exactness() {
    const json data = json::parse(read_file(std::string(PSILAB_TEST_DATA_DIR) + "/so_reference.json"));
    int cases = 0;
    for (const auto& c : data["cases"]) {
        const int nel = c["electrons"].get<int>();
        const std::string name = c["name"].get<std::string>();
        // LiH/6-31G (4 electrons, 22 spin orbitals): its quadruples take minutes (see test_energies); the
        // 4-electron cases in STO-3G test CISDTQ and CCSDTQ
        if (nel > 4 || name == "LiH") continue;
        ++cases;
        const std::string ref = c["reference"].get<std::string>();
        Molecule mol = molecule_from(c["atoms"], c["charge"].get<int>());
        BasisSet b = build_basis(mol, basis_name(c["basis_file"].get<std::string>()), "");
        mol = attach_ecps(mol, b);
        Reference r;
        build_reference(r, mol, b, ref, c["multiplicity"].get<int>(), nullptr);
        const std::string label = name + " " + ref + " (" + std::to_string(nel) + " electrons) ";
        const double fci_ref = c["energies"]["Full-CI"].get<double>();
        // 28.0 (OI-07, WP3 open item 5): PsiLab's determinant Full-CI also without beta electrons (triplet H2;
        // 27.0 refused n_beta = 0 and this case was compared with the reference's Full-CI only)
        const FCIResultGeneral f = run_fci_determinants(r.aa, r.scf.n_alpha, r.scf.n_beta, r.scf.nuclear_repulsion,
                                                        r.scf.total_energy, exact_fci_options());
        check_near(label + "Full-CI", f.total_energy, fci_ref, kEnergyTol);
        check_natural_occupations(label, f, nel);
        const double fci = f.total_energy;
        static const char* exact[5][2] = {{nullptr, nullptr}, {nullptr, nullptr}, {"CISD", "CCSD"}, {"CISDT", "CCSDT"},
                                          {"CISDTQ", "CCSDTQ"}};
        static const char* qci[5] = {nullptr, nullptr, "QCISD", "QCISDT", "QCISDTQ"};
        for (const char* m : exact[nel]) {
            const SOResult res = run_so_method(m, r.H, ref, tight());
            check_near(label + m + " = Full-CI", res.total_energy, fci, kEnergyTol);
        }
        const SOResult q = run_so_method(qci[nel], r.H, ref, tight());
        std::printf("info %-44s %+.3e E_h (not exact; not asserted)\n", (label + qci[nel] + " - Full-CI").c_str(),
                    q.total_energy - fci);
    }
    ++g_checks;
    if (cases < 8) ++g_failures;
    std::printf("%s exactness cases in so_reference.json: %d (expected 8)\n", cases >= 8 ? "ok  " : "FAIL", cases);

    // 28.0 (OI-07): the H atom, one alpha and no beta electron. For one electron the SCF (UHF = ROHF) is
    // exact in the basis: Full-CI = SCF energy. The exact energy is -1/2 E_h; every basis gives an
    // upper bound (variational), within 1e-4 E_h in cc-pV5Z.
    const Molecule h = molecule_from(json::array({json::array({"H", {0.0, 0.0, 0.0}})}), 0);
    for (const char* basis : {"6-31G", "cc-pV5Z"})
        for (const char* ref : {"UHF", "ROHF"}) {
            BasisSet b = build_basis(h, basis, "");
            Reference r;
            build_reference(r, h, b, ref, 2, nullptr);
            const std::string label = std::string("H atom ") + ref + "/" + basis + " ";
            const FCIResultGeneral f = run_fci_determinants(r.aa, r.scf.n_alpha, r.scf.n_beta, r.scf.nuclear_repulsion,
                                                            r.scf.total_energy, exact_fci_options());
            check_near(label + "Full-CI = SCF", f.total_energy, r.scf.total_energy, kEnergyTol);
            check_natural_occupations(label, f, 1);
            ++g_checks;
            const bool above = f.total_energy > -0.5;
            if (!above) ++g_failures;
            std::printf("%s %-44s %.12f > -0.5 E_h (variational)\n", above ? "ok  " : "FAIL",
                        (label + "Full-CI above the exact energy").c_str(), f.total_energy);
            if (std::string(basis) == "cc-pV5Z") check_near(label + "Full-CI vs exact -1/2", f.total_energy, -0.5, 1e-4);
        }
}

// 28.0 (R-07): size consistency at 100 Å. QCISD, QCISD(T), QCISDT and QCISDTQ (all terms connected) must give
// E(A...B) = E(A) + E(B); CISD and CISD(T) are not size-consistent, their errors are printed only.
// A = H2O (RHF; 28.0, B9, OI-35: WP3 used FH, because QCISDTQ of H2O...H2 takes about 2 min) or OH (UHF, ROHF),
// B = H2; STO-3G.
static void test_size_consistency() {
    auto atom = [](const char* s, double x, double y, double z) {
        Atom a;
        a.Z = atomic_number(s);
        a.position = {x / kBohrInAngstrom, y / kBohrInAngstrom, z / kBohrInAngstrom};
        return a;
    };
    const double far = 100.0;  // angstrom
    struct Pair {
        const char* name;
        std::vector<Atom> a, b;
        const char* ref;
        int mult;
    };
    const std::vector<Atom> h2 = {atom("H", far, 0, 0), atom("H", far, 0.1, 0.73)};
    const std::vector<Pair> pairs = {
        {"H2O...H2", {atom("O", 0, 0, 0), atom("H", 0.77, 0.05, 0.59), atom("H", -0.72, -0.03, 0.64)}, h2, "RHF", 1},
        {"OH...H2", {atom("O", 0, 0, 0), atom("H", 0.1, 0.05, 0.98)}, h2, "UHF", 2},
        {"OH...H2", {atom("O", 0, 0, 0), atom("H", 0.1, 0.05, 0.98)}, h2, "ROHF", 2},
    };
    for (const Pair& p : pairs) {
        std::vector<Atom> ab = p.a;
        ab.insert(ab.end(), p.b.begin(), p.b.end());
        const Molecule ma = make_custom_molecule(p.a, 0, "A"), mb = make_custom_molecule(p.b, 0, "B"),
                       mab = make_custom_molecule(ab, 0, "AB");
        const BasisSet ba = build_basis(ma, "STO-3G", ""), bb = build_basis(mb, "STO-3G", ""),
                       bab = build_basis(mab, "STO-3G", "");
        Reference ra, rb, rab;
        build_reference(ra, ma, ba, p.ref, p.mult, nullptr);
        build_reference(rb, mb, bb, "RHF", 1, nullptr);
        build_reference(rab, mab, bab, p.ref, p.mult, nullptr);
        const std::string label = std::string(p.name) + " " + p.ref + " ";
        std::printf("info %-44s %+.3e E_h\n", (label + "SCF: E(AB) - E(A) - E(B)").c_str(),
                    rab.scf.total_energy - ra.scf.total_energy - rb.scf.total_energy);
        for (const char* m : {"QCISD", "QCISD(T)", "QCISDT", "QCISDTQ", "CISD", "CISD(T)"}) {
            const SOResult rr = run_so_method(m, rab.H, p.ref, tight());
            const double eab = rr.total_energy;
            if (rr.seconds > 5.0) std::printf("time %s %s %s %.1f s\n", p.name, p.ref, m, rr.seconds);
            const double ea = run_so_method(m, ra.H, p.ref, tight()).total_energy;
            const double eb = run_so_method(m, rb.H, "RHF", tight()).total_energy;
            const double err = eab - ea - eb;
            if (std::string(m).rfind("QCI", 0) == 0) check_small(label + m + ": E(AB) - E(A) - E(B)", err, 1e-10);
            else std::printf("info %-44s %+.3e E_h (not size-consistent; not asserted)\n",
                             (label + m + ": E(AB) - E(A) - E(B)").c_str(), err);
        }
    }
}

static Molecule water(double shift) {
    // a distorted water molecule (no symmetry), positions in angstrom
    const double xyz[3][3] = {{0.0, 0.0, 0.02 + shift}, {0.80, 0.03, 0.55}, {-0.73, 0.0, 0.61}};
    const int Z[3] = {8, 1, 1};
    std::vector<Atom> atoms;
    for (int i = 0; i < 3; ++i) {
        Atom a;
        a.Z = Z[i];
        for (int k = 0; k < 3; ++k) a.position[static_cast<std::size_t>(k)] = xyz[i][k] / kBohrInAngstrom;
        atoms.push_back(a);
    }
    return make_custom_molecule(atoms, 0, "water");
}

// Four-point central difference of f along every Cartesian coordinate.
template <class F>
static std::vector<double> differences(const Molecule& mol, F f) {
    const double h = 0.005;
    std::vector<double> d;
    for (std::size_t x = 0; x < 3 * mol.atoms.size(); ++x) {
        double e[4];
        const double s[4] = {-2, -1, 1, 2};
        for (int k = 0; k < 4; ++k) {
            Molecule m = mol;
            m.atoms[x / 3].position[x % 3] += s[k] * h;
            e[k] = f(m);
        }
        d.push_back((e[0] - 8 * e[1] + 8 * e[2] - e[3]) / (12 * h));
    }
    return d;
}

// 29.0: the number of unique amplitudes. H2O/STO-3G (5 occupied, 2 virtual orbitals of each spin) has
// C(7,5)^2 = 441 determinants with M_S = 0: the reference and the single to quadruple excitations.
static void test_amplitude_counts() {
    const Molecule mol = water(0.0);
    const BasisSet b = build_basis(mol, "STO-3G", "");
    Reference r;
    build_reference(r, mol, b, "RHF", 1, nullptr);
    const SOResult res = run_so_method("CISDTQ", r.H, "RHF", tight());
    const double expected[4] = {20, 120, 200, 100};
    double total = 1.0;
    for (const auto& a : res.amplitudes) {
        check_near("H2O/STO-3G unique amplitudes " + a.name, a.count, expected[a.rank - 1], 0.0);
        total += a.count;
    }
    check_near("H2O/STO-3G determinants of CISDTQ = Full-CI", total, 441.0, 0.0);
}

static void test_closed_shell_derivatives() {
    Molecule mol = water(0.0);
    BasisSet b = build_basis(mol, "STO-3G", "");
    for (const char* method : {"MP3", "CISD(T)", "QCISD(T)", "QCISDT"}) {
        Reference r;
        build_reference(r, mol, b, "RHF", 1, nullptr);
        SOResult res = run_so_method(method, r.H, "RHF", tight());
        const CorrelatedGradientResult g = so_closed_shell_gradient(mol, b, r.scf, r.aa, res, tight());
        const std::vector<double> d = differences(mol, [&](const Molecule& m) {
            Reference rm;
            build_reference(rm, m, b, "RHF", 1, &r.scf);
            return run_so_method(method, rm.H, "RHF", tight()).total_energy;
        });
        double worst = 0.0;
        for (std::size_t x = 0; x < d.size(); ++x) worst = std::max(worst, std::fabs(d[x] - g.gradient[x]));
        check_small(std::string("H2O/STO-3G ") + method + " gradient - differences", worst, 1e-8);
        check_near(std::string("H2O/STO-3G ") + method + " relaxed-density energy", g.density_energy,
                   res.total_energy, 1e-9);
        if (std::string(method) == "QCISD(T)") {
            const CorrelatedHessianResult H = so_closed_shell_hessian(mol, b, r.scf, r.aa, res, tight());
            double wh = 0.0;
            const std::size_t n3 = d.size();
            for (std::size_t y = 0; y < n3; ++y) {
                const std::vector<double> col = differences(mol, [&](const Molecule& m) {
                    Reference rm;
                    build_reference(rm, m, b, "RHF", 1, &r.scf);
                    SOResult rs = run_so_method(method, rm.H, "RHF", tight());
                    return so_closed_shell_gradient(m, basis_at_geometry(b, m), rm.scf, rm.aa, rs, tight()).gradient[y];
                });
                for (std::size_t x = 0; x < n3; ++x) wh = std::max(wh, std::fabs(col[x] - H.hessian(y, x)));
            }
            check_small("H2O/STO-3G QCISD(T) Hessian - differences of gradients", wh, 1e-7);
        }
    }
}

static void test_uhf_derivatives() {
    // OH radical (doublet), distorted from the axis
    std::vector<Atom> atoms(2);
    atoms[0].Z = 8;
    atoms[1].Z = 1;
    atoms[1].position = {0.1, 0.05, 0.98 / kBohrInAngstrom};
    Molecule mol = make_custom_molecule(atoms, 0, "OH");
    BasisSet b = build_basis(mol, "STO-3G", "");
    for (const char* method : {"MP3", "QCISD", "CISD(T)"}) {
        Reference r;
        build_reference(r, mol, b, "UHF", 2, nullptr);
        SOResult res = run_so_method(method, r.H, "UHF", tight());
        const SODensities dens = so_densities(res, tight());
        const UHFCorrelatedGradient g = uhf_correlated_gradient(mol, b, r.scf, r.aa, r.bb, r.ab, dens);
        const std::vector<double> d = differences(mol, [&](const Molecule& m) {
            Reference rm;
            build_reference(rm, m, b, "UHF", 2, &r.scf);
            return run_so_method(method, rm.H, "UHF", tight()).total_energy;
        });
        double worst = 0.0;
        for (std::size_t x = 0; x < d.size(); ++x) worst = std::max(worst, std::fabs(d[x] - g.gradient[x]));
        check_small(std::string("OH/STO-3G U") + method + " gradient - differences", worst, 1e-8);
    }
}

// ---- 15.0: open-shell derivatives (UHF and ROHF references, open_shell_correlated.h)
static const MOIntegrals& beta_ints(const Reference& r) { return r.scf.reference == "UHF" ? r.bb : r.aa; }
static const MOIntegrals& mixed_ints(const Reference& r) { return r.scf.reference == "UHF" ? r.ab : r.aa; }

static double max_abs_diff(const std::vector<double>& a, const std::vector<double>& b) {
    double w = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) w = std::max(w, std::fabs(a[i] - b[i]));
    return w;
}

static OpenShellGradient open_gradient(const Molecule& m, const BasisSet& b, const std::string& ref, int mult,
                                       const std::string& method, const RHFResult* guess) {
    Reference r;
    build_reference(r, m, b, ref, mult, guess);
    SOResult res = run_so_method(method, r.H, ref, tight());
    const SODensities d = so_densities(res, tight());
    return open_shell_correlated_gradient(m, basis_at_geometry(b, m), r.scf, r.aa, beta_ints(r), mixed_ints(r), d);
}

static void test_open_shell_derivatives() {
    std::vector<Atom> oh(2);
    oh[0].Z = 8;
    oh[1].Z = 1;
    oh[1].position = {0.1, 0.05, 0.98 / kBohrInAngstrom};
    const Molecule moh = make_custom_molecule(oh, 0, "OH");
    const BasisSet boh = build_basis(moh, "STO-3G", "");
    for (const char* ref : {"UHF", "ROHF"}) {
        const std::string R = ref;
        Reference r;
        build_reference(r, moh, boh, R, 2, nullptr);
        // the orbital part alone: the SCF energy as the method
        const RHFGradientResult g0 = scf_gradient(moh, boh, r.scf);
        const OpenShellGradient g1 = open_shell_scf_gradient_check(moh, boh, r.scf, r.aa, beta_ints(r), mixed_ints(r));
        check_small("OH/STO-3G " + R + " SCF: general gradient - scf_gradient", max_abs_diff(g0.gradient, g1.gradient), 1e-9);
        const RHFHessianResult h0 = scf_hessian(moh, boh, r.scf);
        const CorrelatedHessianResult h1 = open_shell_scf_hessian_check(moh, boh, r.scf, r.aa, beta_ints(r), mixed_ints(r));
        double wh = 0.0, wd = 0.0;
        for (std::size_t x = 0; x < h0.hessian.rows(); ++x)
            for (std::size_t y = 0; y < h0.hessian.cols(); ++y) wh = std::max(wh, std::fabs(h0.hessian(x, y) - h1.hessian(x, y)));
        for (std::size_t x = 0; x < h0.dipole_derivatives.size(); ++x)
            for (std::size_t k = 0; k < 3; ++k)
                wd = std::max(wd, std::fabs(h0.dipole_derivatives[x][k] - h1.dipole_derivatives[x][k]));
        check_small("OH/STO-3G " + R + " SCF: general Hessian - scf_hessian", wh, 1e-8);
        check_small("OH/STO-3G " + R + " SCF: dipole derivatives", wd, 1e-8);
    }
    // ROHF-based analytic gradients against differences of energies
    for (const char* method : {"MP2", "CCSD(T)"}) {
        Reference r;
        build_reference(r, moh, boh, "ROHF", 2, nullptr);
        const OpenShellGradient g = open_gradient(moh, boh, "ROHF", 2, method, nullptr);
        const std::vector<double> d = differences(moh, [&](const Molecule& m) {
            Reference rm;
            build_reference(rm, m, boh, "ROHF", 2, &r.scf);
            return run_so_method(method, rm.H, "ROHF", tight()).total_energy;
        });
        check_small(std::string("OH/STO-3G RO") + method + " gradient - differences", max_abs_diff(d, g.gradient), 1e-8);
        check_near(std::string("OH/STO-3G RO") + method + " relaxed-density energy", g.density_energy,
                   run_so_method(method, r.H, "ROHF", tight()).total_energy, 1e-9);
    }
    // UHF- and ROHF-based analytic Hessians against differences of analytic gradients
    std::vector<Atom> w(3);
    w[0].Z = 8;
    w[1].Z = 1;
    w[2].Z = 1;
    w[0].position = {0.0, 0.0, 0.02 / kBohrInAngstrom};
    w[1].position = {0.80 / kBohrInAngstrom, 0.03 / kBohrInAngstrom, 0.55 / kBohrInAngstrom};
    w[2].position = {-0.73 / kBohrInAngstrom, 0.0, 0.61 / kBohrInAngstrom};
    const Molecule mw = make_custom_molecule(w, 1, "H2O+");
    const BasisSet bw = build_basis(mw, "STO-3G", "");
    struct Case {
        const Molecule* mol;
        const BasisSet* basis;
        const char* name;
        const char* ref;
        const char* method;
    };
    const Case cases[] = {{&moh, &boh, "OH/STO-3G", "UHF", "CCSD"},
                          {&moh, &boh, "OH/STO-3G", "ROHF", "CISD"},
                          {&mw, &bw, "H2O+/STO-3G", "UHF", "MP3"},
                          {&mw, &bw, "H2O+/STO-3G", "ROHF", "QCISD(T)"}};
    for (const Case& c : cases) {
        const std::string label = std::string(c.name) + " " + (std::string(c.ref) == "UHF" ? "U" : "RO") + c.method;
        Reference r;
        build_reference(r, *c.mol, *c.basis, c.ref, 2, nullptr);
        SOResult res = run_so_method(c.method, r.H, c.ref, tight());
        const CorrelatedHessianResult H =
            open_shell_correlated_hessian(*c.mol, *c.basis, r.scf, r.aa, beta_ints(r), mixed_ints(r), res, tight());
        const std::size_t n3 = 3 * c.mol->atoms.size();
        const double h = 0.005;
        double wh = 0.0, wd = 0.0;
        for (std::size_t x = 0; x < n3; ++x) {
            std::vector<std::vector<double>> gs;
            std::vector<std::array<double, 3>> ds;
            const double f[4] = {-2, -1, 1, 2};
            for (int k = 0; k < 4; ++k) {
                Molecule m = *c.mol;
                m.atoms[x / 3].position[x % 3] += f[k] * h;
                const OpenShellGradient g = open_gradient(m, *c.basis, c.ref, 2, c.method, &r.scf);
                gs.push_back(g.gradient);
                ds.push_back(g.relaxed_dipole);
            }
            for (std::size_t y = 0; y < n3; ++y)
                wh = std::max(wh, std::fabs((gs[0][y] - 8 * gs[1][y] + 8 * gs[2][y] - gs[3][y]) / (12 * h) - H.hessian(y, x)));
            for (std::size_t k = 0; k < 3; ++k)
                wd = std::max(wd, std::fabs((ds[0][k] - 8 * ds[1][k] + 8 * ds[2][k] - ds[3][k]) / (12 * h) - H.dipole_derivatives[x][k]));
        }
        check_small(label + " Hessian - differences of gradients", wh, 1e-7);
        check_small(label + " dipole derivatives - differences", wd, 1e-7);
    }
    // The orbital response and Z-vector equations also converge on a loosely converged ROHF
    // solution, whose orbital Hessian is slightly unsymmetric (NO2 near its ROMP2/STO-3G minimum;
    // the symmetrised subspace solver of the first version stalled near 3e-8 here)
    {
        const double pi = 3.14159265358979323846, R = 1.308194 / kBohrInAngstrom, th = 126.3281 * pi / 180.0;
        std::vector<Atom> no2(3);
        no2[0].Z = 7;
        no2[1].Z = 8;
        no2[2].Z = 8;
        no2[1].position = {R * std::sin(th / 2), 0.0, R * std::cos(th / 2)};
        no2[2].position = {-R * std::sin(th / 2), 0.0, R * std::cos(th / 2)};
        const Molecule mn = make_custom_molecule(no2, 0, "NO2");
        const BasisSet bn = build_basis(mn, "STO-3G", "");
        RHFOptions o;
        o.reference = "ROHF";
        o.multiplicity = 2;
        o.energy_tol = 1e-8;
        o.gradient_tol = 1e-6;
        const RHFResult scf = run_scf(mn, bn, o);
        const MOIntegrals mo = transform_to_mo(bn, scf.H, scf.C, 0);
        SpatialHamiltonian H = closed_shell_hamiltonian(mo, scf.n_occupied, scf.nuclear_repulsion);
        H.nocc[0] = scf.n_alpha;
        H.nocc[1] = scf.n_beta;
        SOResult res = run_so_method("MP2", H, "ROHF", tight());
        SOOptions so = tight();
        so.amplitude_tol = 1e-9;
        const CorrelatedHessianResult h = open_shell_correlated_hessian(mn, bn, scf, mo, mo, mo, res, so);
        ++g_checks;
        const bool ok = h.cphf_converged && h.zvector_converged && h.method_converged;
        if (!ok) ++g_failures;
        std::printf("%s %-44s CPHF %d it (%.1e), Z-vector %d it (%.1e)\n", ok ? "ok  " : "FAIL",
                    "NO2/STO-3G ROMP2 Hessian, loose SCF: converged", h.cphf_iterations, h.cphf_residual,
                    h.zvector_iterations, h.zvector_residual);
    }
}

// ---- 15.0: Full-CI on open-shell references (orbital-invariant: no Z-vector)
struct FCIPoint {
    Reference r;
    FCIResultGeneral fci;
};

static void fci_point(FCIPoint& p, const Molecule& m, const BasisSet& b, const std::string& ref, const RHFResult* guess) {
    build_reference(p.r, m, b, ref, 2, guess);
    FCIOptions fo;
    fo.keep_vector = true;
    fo.residual_tol = 1e-10;
    fo.energy_tol = 1e-14;
    fo.max_iter = 300;
    p.fci = run_fci_determinants(p.r.aa, p.r.scf.n_alpha, p.r.scf.n_beta, p.r.scf.nuclear_repulsion, p.r.scf.total_energy, fo);
}

static void test_open_shell_fci() {
    std::vector<Atom> oh(2);
    oh[0].Z = 8;
    oh[1].Z = 1;
    oh[1].position = {0.1, 0.05, 0.98 / kBohrInAngstrom};
    const Molecule moh = make_custom_molecule(oh, 0, "OH");
    const BasisSet boh = build_basis(moh, "STO-3G", "");
    std::vector<Atom> w(3);
    w[0].Z = 8;
    w[1].Z = 1;
    w[2].Z = 1;
    w[0].position = {0.0, 0.0, 0.02 / kBohrInAngstrom};
    w[1].position = {0.80 / kBohrInAngstrom, 0.03 / kBohrInAngstrom, 0.55 / kBohrInAngstrom};
    w[2].position = {-0.73 / kBohrInAngstrom, 0.0, 0.61 / kBohrInAngstrom};
    const Molecule mw = make_custom_molecule(w, 1, "H2O+");
    const BasisSet bw = build_basis(mw, "STO-3G", "");
    // the gradient against differences of the Full-CI energies
    {
        FCIPoint p;
        fci_point(p, moh, boh, "ROHF", nullptr);
        const OpenShellGradient g = open_shell_fci_gradient(moh, boh, p.r.scf, p.r.aa, p.fci.vector);
        check_near("OH/STO-3G FCI (ROHF orbitals) density energy", g.density_energy, p.fci.total_energy, 1e-10);
        check_small("OH/STO-3G FCI generalized Brillouin asymmetry", g.redundant_asymmetry, 1e-8);
        const std::vector<double> d = differences(moh, [&](const Molecule& m) {
            FCIPoint q;
            fci_point(q, m, boh, "ROHF", &p.r.scf);
            return q.fci.total_energy;
        });
        check_small("OH/STO-3G FCI gradient - differences", max_abs_diff(d, g.gradient), 1e-8);
    }
    // the Hessian and dipole derivatives against differences of analytic gradients
    struct Case {
        const Molecule* mol;
        const BasisSet* basis;
        const char* name;
        const char* ref;
    };
    const Case cases[] = {{&moh, &boh, "OH/STO-3G", "UHF"}, {&mw, &bw, "H2O+/STO-3G", "ROHF"}};
    for (const Case& c : cases) {
        const std::string label = std::string(c.name) + " FCI (" + c.ref + " orbitals)";
        FCIPoint p;
        fci_point(p, *c.mol, *c.basis, c.ref, nullptr);
        const CorrelatedHessianResult H =
            open_shell_fci_hessian(*c.mol, *c.basis, p.r.scf, p.r.aa, p.fci.vector, p.fci.electronic_energy);
        const std::size_t n3 = 3 * c.mol->atoms.size();
        const double h = 0.005;
        double wh = 0.0, wd = 0.0;
        for (std::size_t x = 0; x < n3; ++x) {
            std::vector<std::vector<double>> gs;
            std::vector<std::array<double, 3>> ds;
            const double f[4] = {-2, -1, 1, 2};
            for (int k = 0; k < 4; ++k) {
                Molecule m = *c.mol;
                m.atoms[x / 3].position[x % 3] += f[k] * h;
                FCIPoint q;
                fci_point(q, m, *c.basis, c.ref, &p.r.scf);
                const OpenShellGradient g = open_shell_fci_gradient(m, basis_at_geometry(*c.basis, m), q.r.scf, q.r.aa, q.fci.vector);
                gs.push_back(g.gradient);
                ds.push_back(g.relaxed_dipole);
            }
            for (std::size_t y = 0; y < n3; ++y)
                wh = std::max(wh, std::fabs((gs[0][y] - 8 * gs[1][y] + 8 * gs[2][y] - gs[3][y]) / (12 * h) - H.hessian(y, x)));
            for (std::size_t k = 0; k < 3; ++k)
                wd = std::max(wd, std::fabs((ds[0][k] - 8 * ds[1][k] + 8 * ds[2][k] - ds[3][k]) / (12 * h) - H.dipole_derivatives[x][k]));
        }
        check_small(label + " Hessian - differences of gradients", wh, 1e-7);
        check_small(label + " dipole derivatives - differences", wd, 1e-7);
        ++g_checks;
        const bool ok = H.method_converged;
        if (!ok) ++g_failures;
        std::printf("%s %-44s %d iterations\n", ok ? "ok  " : "FAIL", (label + " CI responses converged").c_str(), H.method_iterations);
    }
}

// Arguments (optional): the groups to run (energies, exact, size, counts, closed, uhf, open, fci, long); none: all but
// long (28.0, B9, OI-35: the quadruples of LiH/6-31G; ctest psilab_so_long_tests, label long).
int main(int argc, char** argv) {
    auto run = [&](const char* group) {
        if (argc < 2) return std::string(group) != "long";
        for (int i = 1; i < argc; ++i)
            if (std::string(argv[i]) == group) return true;
        return false;
    };
    try {
        if (run("energies")) test_energies(false);
        if (run("long")) test_energies(true);
        if (run("exact")) test_exactness();
        if (run("size")) test_size_consistency();
        if (run("counts")) test_amplitude_counts();
        if (run("closed")) test_closed_shell_derivatives();
        if (run("uhf")) test_uhf_derivatives();
        if (run("open")) test_open_shell_derivatives();
        if (run("fci")) test_open_shell_fci();
    } catch (const std::exception& e) {
        std::printf("FAIL exception: %s\n", e.what());
        return 1;
    }
    std::printf("%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
