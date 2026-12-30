// Tests of the SCF algorithms of ΨLab 29.0 (CTest): EDIIS + DIIS, the quadratically convergent SCF (QC), the switch from the
// ordinary SCF to QC, and their settings.
//  - EDIIS: E(c) is the Hartree-Fock energy of the averaged density (RHF, UHF, ROHF); the coefficients are not negative, their
//    sum is 1, and no other point has a lower E(c); the weights of Garza and Scuseria; the test for a stall;
//  - QC: its gradient and Hessian-vector product against finite differences of the energy, also far from convergence; the energy
//    never rises;
//  - the cases of scf_reference.json (reference/pyscf_scf_reference.py): diis, ediis and qc end at a solution of PySCF; the
//    difficult ones switch to QC, the ordinary ones do not and have the same iterations as without the switch;
//    published energies of acetaldehyde (Kudin et al. 2002) and of a cadmium complex (Hu and Yang 2010, Garza and Scuseria 2012);
//  - every job type with every algorithm; correlated methods, gradients and Hessians after QC; a solution in which an empty
//    orbital lies below an occupied one; finite differences that end in another solution;
//  - the settings in the text input, JSON and C API, scfMaxIter, and the messages when nothing converges.
// "long" (label long): the survey of 743 calculations (atoms H-Ar and Sc-Zn, 34 diatomic and 14 triatomic systems, bonds up to 3
// times the normal length).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iterator>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "nlohmann/json.hpp"
#include "psilab/calculation.h"
#include "psilab/constants.h"
#include "psilab/gradient.h"
#include "psilab/gto_integrals.h"
#include "psilab/helpers.h"
#include "psilab/hessian.h"
#include "psilab/job.h"
#include "psilab/molecular.h"
#include "psilab/orbital_hessian.h"
#include "psilab/psilab_api.h"
#include "psilab/rhf.h"
#include "psilab/scf_convergence.h"
#include "psilab/scf_qc.h"
#include "psilab/scf_stability.h"
#include "psilab_text.h"

using namespace psilab;
using nlohmann::json;

static int g_checks = 0, g_failures = 0;

static void check_max(const std::string& name, double worst, double tol) {
    ++g_checks;
    const bool ok = worst <= tol && std::isfinite(worst);
    if (!ok) ++g_failures;
    std::printf("%s %-96s %.2e (tol %.0e)\n", ok ? "ok  " : "FAIL", name.c_str(), worst, tol);
}

static void check(bool condition, const std::string& what) {
    ++g_checks;
    if (condition) return;
    ++g_failures;
    std::printf("FAIL %s\n", what.c_str());
}

#define CHECK(cond) check((cond), std::string(__FILE__) + ":" + std::to_string(__LINE__) + ": " #cond)

static bool contains(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

using Atoms = std::vector<std::pair<std::string, std::array<double, 3>>>;  // angstrom

static Molecule molecule_of(const Atoms& atoms, int charge, const std::string& name) {
    std::vector<Atom> at;
    for (const auto& a : atoms) {
        Atom b;
        b.symbol = a.first;
        b.Z = atomic_number(b.symbol);
        for (std::size_t k = 0; k < 3; ++k) b.position[k] = a.second[k] / kBohrInAngstrom;
        at.push_back(b);
    }
    return make_custom_molecule(at, charge, name);
}

static Atoms diatomic(const std::string& a, const std::string& b, double r) { return {{a, {0.0, 0.0, 0.0}}, {b, {0.0, 0.0, r}}}; }
static Atoms bent(const std::string& center, const std::string& end, double r, double angle) {
    const double h = 0.5 * angle * 3.14159265358979323846 / 180.0;
    return {{center, {0.0, 0.0, 0.0}}, {end, {r * std::sin(h), 0.0, r * std::cos(h)}}, {end, {-r * std::sin(h), 0.0, r * std::cos(h)}}};
}

static RHFOptions options_of(const std::string& reference, int multiplicity, int threads = 1) {
    RHFOptions o;
    o.reference = reference;
    o.multiplicity = multiplicity;
    o.threads = threads;
    o.algorithm = "diis";  // the tests name the algorithm where it is another one; test_settings checks the default (EDIIS)
    return o;
}

static Matrix sum(const Matrix& a, const Matrix& b, double fa = 1.0, double fb = 1.0) {
    Matrix c(a.rows(), a.cols());
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) c(i, j) = fa * a(i, j) + fb * b(i, j);
    return c;
}

static double trace(const Matrix& a, const Matrix& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.rows(); ++i)
        for (std::size_t j = 0; j < a.cols(); ++j) s += a(i, j) * b(i, j);
    return s;
}

// Energy and Fock matrices of two spin densities.
struct Fock {
    double energy;
    std::vector<Matrix> F;
};
static Fock fock_of(const FockBuilder& builder, const Matrix& H, const std::vector<Matrix>& P) {
    std::vector<Matrix> J, K;
    builder.build_jk(P, J, K);
    Fock f{0.0, {}};
    for (std::size_t s = 0; s < 2; ++s) {
        f.F.push_back(sum(sum(H, sum(J[0], J[1])), K[s], 1.0, -1.0));
        f.energy += 0.5 * trace(P[s], sum(H, f.F[s]));
    }
    return f;
}

// ---- EDIIS

static void test_ediis_function() {
    struct Case {
        const char* reference;
        int multiplicity;
        Atoms atoms;
        const char* basis;
    };
    for (const Case& c : {Case{"RHF", 1, bent("O", "H", 0.96, 104.5), "cc-pVDZ"}, Case{"UHF", 2, diatomic("N", "O", 1.15), "6-31G*"},
                          Case{"ROHF", 2, diatomic("N", "O", 1.15), "6-31G*"}}) {
        const Molecule mol = molecule_of(c.atoms, 0, "test");
        const BasisSet basis = build_basis(mol, c.basis, default_basis_directory());
        const FockBuilder builder(basis, 1, 1024.0);
        // the densities of the iterations 2 to 7 (the orbitals after 1 to 6 iterations)
        const std::string ref = c.reference;
        EdiisHistory history(6);
        std::vector<std::vector<Matrix>> P;
        Matrix H;
        double most_negative = 0.0;
        for (int k = 1; k <= 6; ++k) {
            RHFOptions o = options_of(ref, c.multiplicity);
            o.fallback = "none";
            o.max_iter = k;
            const RHFResult r = run_scf(mol, basis, o);
            H = r.H;
            const Matrix a = columns(r.C, 0, static_cast<std::size_t>(r.n_alpha)), b = columns(r.beta_orbitals(), 0, static_cast<std::size_t>(r.n_beta));
            const std::vector<Matrix> p = {mul(a, false, a, true, 1), mul(b, false, b, true, 1)};
            const Fock f = fock_of(builder, H, p);
            P.push_back(p);
            if (ref == "RHF") history.add(f.energy, 1.0 / k, {sum(p[0], p[1])}, {}, {f.F[0]});  // the total density
            else history.add(f.energy, 1.0 / k, p, {}, f.F);
        }
        const std::size_t m = history.count();
        CHECK(m == 6);
        auto value = [&](const std::vector<double>& x) {
            double e = 0.0;
            for (std::size_t i = 0; i < m; ++i) {
                e += x[i] * history.energies()[i];
                for (std::size_t j = 0; j < m; ++j) e -= 0.25 * x[i] * x[j] * history.B()(i, j);
            }
            return e;
        };
        auto exact = [&](const std::vector<double>& x) {
            std::vector<Matrix> q = {Matrix(H.rows(), H.rows()), Matrix(H.rows(), H.rows())};
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t s = 0; s < 2; ++s) q[s] = sum(q[s], P[i][s], 1.0, x[i]);
            return fock_of(builder, H, q).energy;
        };
        std::mt19937 rng(29);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        double worst = 0.0, lowest = 1.0e300;
        double minimum = 0.0;
        const std::vector<double> best = ediis_coefficients(history.energies(), history.B(), &minimum);
        double total = 0.0;
        for (double x : best) {
            most_negative = std::min(most_negative, x);
            total += x;
        }
        worst = std::fabs(value(best) - exact(best));
        for (int k = 0; k < 40; ++k) {
            std::vector<double> x(m);
            double n = 0.0;
            for (double& v : x) n += (v = -std::log(u(rng) + 1e-12));
            for (double& v : x) v /= n;
            if (k < 10) worst = std::max(worst, std::fabs(value(x) - exact(x)));
            lowest = std::min(lowest, value(x));
        }
        const std::string what = std::string("EDIIS, ") + c.reference + ": ";
        check_max(what + "E(c) - Hartree-Fock energy of sum c_i P_i, relative", worst / std::fabs(minimum), 1e-13);
        check_max(what + "minimum of E(c) - E at the coefficients, relative", std::fabs(minimum - value(best)) / std::fabs(minimum), 1e-14);
        CHECK(most_negative >= 0.0 && std::fabs(total - 1.0) < 1e-14);
        CHECK(minimum <= lowest && minimum <= *std::min_element(history.energies().begin(), history.energies().end()) + 1e-12);
    }
}

static void test_ediis_minimum() {
    std::mt19937 rng(2002);
    std::normal_distribution<double> g(0.0, 1.0);
    double worst = 0.0, worst_sum = 0.0, negative = 0.0;
    for (int k = 0; k < 300; ++k) {
        const std::size_t m = 1 + static_cast<std::size_t>(k) % 8;
        std::vector<double> E(m);
        Matrix B(m, m);
        for (std::size_t i = 0; i < m; ++i) {
            E[i] = -75.0 + g(rng);
            for (std::size_t j = 0; j < i; ++j) B(i, j) = B(j, i) = 2.0 * g(rng) + (k % 3 ? 2.0 : 0.0);  // also not convex
        }
        double value = 0.0, s = 0.0;
        const std::vector<double> c = ediis_coefficients(E, B, &value);
        for (double x : c) {
            negative = std::min(negative, x);
            s += x;
        }
        worst_sum = std::max(worst_sum, std::fabs(s - 1.0));
        auto energy = [&](const std::vector<double>& x) {
            double e = 0.0;
            for (std::size_t i = 0; i < m; ++i) {
                e += x[i] * E[i];
                for (std::size_t j = 0; j < m; ++j) e -= 0.25 * x[i] * x[j] * B(i, j);
            }
            return e;
        };
        worst = std::max(worst, std::fabs(value - energy(c)));
        // a grid with the spacing 1/60 (three matrices) or random points
        double lowest = 1.0e300;
        if (m == 3) {
            for (int a = 0; a <= 60; ++a)
                for (int b = 0; a + b <= 60; ++b) lowest = std::min(lowest, energy({a / 60.0, b / 60.0, (60 - a - b) / 60.0}));
        } else {
            std::exponential_distribution<double> x(1.0);
            for (int n = 0; n < 2000; ++n) {
                std::vector<double> y(m);
                double t = 0.0;
                for (double& v : y) t += (v = (n % 2 && rng() % 2) ? 0.0 : x(rng));
                if (t == 0.0) continue;
                for (double& v : y) v /= t;
                lowest = std::min(lowest, energy(y));
            }
        }
        worst = std::max(worst, value - lowest);
    }
    check_max("EDIIS, 300 random problems: no other point is lower (E_h)", worst, 1e-11);
    check_max("EDIIS, 300 random problems: |sum c_i - 1|", worst_sum, 1e-14);
    CHECK(negative >= 0.0);
}

// The error that decides between EDIIS and DIIS does not depend on the orientation of basis functions with equal eigenvalues of S,
// which rounding decides. If it did (as in the first version), a shift of 1e-14 angstrom would change the energies of the iterations
// of HI (degenerate pi functions) by 1e-6 E_h.
static void test_unique_error() {
    // X = U s^-1/2 with s = (0.4, 0.9, 0.9, 1.8); the second and third columns turned by an angle, the gradient with them. The largest
    // element of the gradient G is between the first and the second function, so turning changes the largest element of the matrix.
    // (Fixed numbers: std::normal_distribution gives others in every standard library.)
    const std::size_t n = 4;
    const std::array<double, 6> a = {0.31, -0.74, 0.55, 0.12, 0.88, -0.43}, g0 = {0.92, 0.17, -0.38, 0.21, 0.46, -0.13};
    Matrix A(n, n), G(n, n);
    for (std::size_t i = 0, k = 0; i < n; ++i)
        for (std::size_t j = 0; j < i; ++j, ++k) {
            A(i, j) = A(j, i) = a[k];
            G(i, j) = g0[k];
            G(j, i) = -g0[k];
        }
    const Matrix U = symmetric_eigen(A).vectors;
    const std::array<double, 4> s = {0.4, 0.9, 0.9, 1.8};
    double spread = 0.0, printed = 0.0, first = 0.0, first_printed = 0.0;
    for (int k = 0; k < 12; ++k) {
        const double c = std::cos(0.13 * k), d = std::sin(0.13 * k);
        Matrix R(n, n);
        R(0, 0) = R(3, 3) = 1.0;
        R(1, 1) = R(2, 2) = c;
        R(1, 2) = -d;
        R(2, 1) = d;
        Matrix X(n, n), g(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                for (std::size_t p = 0; p < n; ++p) {
                    X(i, j) += U(i, p) * R(p, j) / std::sqrt(s[j]);
                    for (std::size_t q = 0; q < n; ++q) g(i, j) += R(p, i) * G(p, q) * R(q, j);
                }
        double largest = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) largest = std::max(largest, std::fabs(g(i, j)));
        const double e = ediis_error(X, g);
        if (k == 0) {
            first = e;
            first_printed = largest;
        }
        spread = std::max(spread, std::fabs(e - first));
        printed = std::max(printed, std::fabs(largest - first_printed));
    }
    CHECK(first > 0.1 && printed > 1e-2);
    check_max("error of EDIIS for turned degenerate functions", spread, 1e-14);
    std::vector<std::vector<double>> energies;
    for (double shift : {0.0, 1e-14, -3e-14, 7e-14, 2e-13, -5e-13}) {
        const Molecule plain = molecule_of(diatomic("H", "I", 1.609 + shift), 0, "HI");
        const BasisSet basis = build_basis(plain, "def2-SVP", default_basis_directory());
        RHFOptions o = options_of("RHF", 1);
        o.algorithm = "ediis";
        const RHFResult r = run_scf(attach_ecps(plain, basis), basis, o);
        CHECK(r.converged);
        energies.emplace_back();
        for (const auto& it : r.history) energies.back().push_back(it.energy);
    }
    double worst = 0.0;
    for (const auto& e : energies) {
        CHECK(e.size() == energies[0].size());
        for (std::size_t k = 0; k < std::min(e.size(), energies[0].size()); ++k) worst = std::max(worst, std::fabs(e[k] - energies[0][k]));
    }
    check_max("HI with shifts up to 5e-13 angstrom: energies of all iterations (E_h)", worst, 1e-10);
}

static void test_rules() {
    // Garza and Scuseria 2012, p. 054110-3
    CHECK(ediis_weight(0.5, 0.5) == 1.0 && ediis_weight(0.1001, 0.1001) == 1.0);
    CHECK(ediis_weight(0.9e-4, 0.9e-4) == 0.0 && ediis_weight(0.9e-4, 1e-6) == 0.0);
    check_max("weight of EDIIS at an error of 0.03", std::fabs(ediis_weight(0.03, 0.03) - 0.3), 1e-15);
    CHECK(ediis_weight(0.03, 0.02) == 1.0 && ediis_weight(0.0219, 0.02) < 1.0);
    // the test for a stall: 15 iterations without a lower energy or a smaller gradient
    {
        StallTest t(15);
        int at = 0;
        CHECK(!t.stalled(1, -200.0, 5.0, false));  // a density without orbitals does not count
        for (int k = 2; k <= 60 && !at; ++k)
            if (t.stalled(k, k == 5 ? -100.5 : -100.0, k == 3 ? 0.1 : 1.0, true)) at = k;
        CHECK(at == 20);
    }
    {
        StallTest t(15);  // the energy falls slowly, the gradient does not: no stall
        bool any = false;
        for (int k = 1; k <= 60; ++k) any = any || t.stalled(k, -100.0 - 2.0e-6 * k, 1.0, true);
        CHECK(!any);
        StallTest off(0);
        for (int k = 1; k <= 60; ++k) any = any || off.stalled(k, -100.0, 1.0, true);
        CHECK(!any);
    }
    // the orbitals from which QC continues: the lowest energy, or the last iteration if it is close to it
    {
        SCFStartChoice c;
        CHECK(c.choose().iteration == 0);
        const Matrix m(1, 1);
        c.add(2, -10.0, m, m);
        c.add(3, -11.0, m, m);
        c.add(4, -10.9, m, m);
        CHECK(c.choose().iteration == 3);
        c.add(5, -11.0 + 5.0e-7, m, m);
        CHECK(c.choose().iteration == 5);
    }
}

// ---- QC: derivatives

static void test_qc_derivatives() {
    struct Case {
        const char* reference;
        int charge, multiplicity;
        Atoms atoms;
        const char* basis;
    };
    for (const Case& c : {Case{"RHF", 0, 1, bent("O", "H", 1.3, 104.5), "6-31G"}, Case{"UHF", 0, 2, diatomic("O", "H", 1.37), "6-31G"},
                          Case{"ROHF", 1, 2, diatomic("C", "O", 1.68), "6-31G"}, Case{"ROHF", 0, 3, diatomic("S", "O", 1.48), "STO-3G"},
                          Case{"UHF", 0, 2, {{"H", {0.0, 0.0, 0.0}}}, "cc-pVDZ"}}) {
        const Molecule mol = molecule_of(c.atoms, c.charge, "test");
        const BasisSet basis = build_basis(mol, c.basis, default_basis_directory());
        const FockBuilder builder(basis, 1, 1024.0);
        for (int iterations : {2, 60}) {  // far from convergence and at convergence
            RHFOptions o = options_of(c.reference, c.multiplicity);
            o.fallback = iterations == 2 ? "none" : "qc";
            o.max_iter = iterations;
            const RHFResult r = run_scf(mol, basis, o);
            const EigenResult se = symmetric_eigen(r.S);
            Matrix X(r.S.rows(), r.S.rows());
            for (std::size_t k = 0; k < X.cols(); ++k)
                for (std::size_t i = 0; i < X.rows(); ++i) X(i, k) = se.vectors(i, k) / std::sqrt(se.values[k]);
            QCProblem p;
            p.reference = c.reference;
            p.n_alpha = r.n_alpha;
            p.n_beta = r.n_beta;
            p.S = &r.S;
            p.H = &r.H;
            p.X = &X;
            p.fock = &builder;
            const Matrix a = columns(r.C, 0, static_cast<std::size_t>(r.n_alpha));
            const Matrix b = r.Cb.rows() ? columns(r.Cb, 0, static_cast<std::size_t>(r.n_beta)) : Matrix();
            std::vector<double> x(qc_derivatives(p, a, b, {}, {}).gradient.size());
            std::mt19937 rng(7);
            std::normal_distribution<double> g(0.0, 1.0);
            double n = 0.0;
            for (double& v : x) {
                v = g(rng);
                n += v * v;
            }
            for (double& v : x) v /= std::sqrt(n);
            const double h = 2.0e-3;
            const QCDerivatives d = qc_derivatives(p, a, b, x, {-3 * h, -2 * h, -h, h, 2 * h, 3 * h});
            const auto& e = d.energies_along_x;
            const double first = (45.0 * (e[3] - e[2]) - 9.0 * (e[4] - e[1]) + (e[5] - e[0])) / (60.0 * h);
            const double second = (270.0 * (e[3] + e[2]) - 27.0 * (e[4] + e[1]) + 2.0 * (e[5] + e[0]) - 490.0 * d.energy) / (180.0 * h * h);
            double gx = 0.0, xHx = 0.0, largest = 0.0;
            for (std::size_t k = 0; k < x.size(); ++k) {
                gx += d.gradient[k] * x[k];
                xHx += d.hessian_times_x[k] * x[k];
                largest = std::max(largest, std::fabs(d.gradient[k]));
            }
            const std::string what = std::string("QC, ") + c.reference + " " + std::to_string(mol.atoms.size()) + " atoms, " +
                                     (iterations == 2 ? "2 iterations" : "converged") + strprintf(" (max |g| %.0e): ", largest);
            CHECK(iterations != 2 || largest > 1e-3);
            check_max(what + "gradient against finite differences", std::fabs(first - gx), 1e-8);
            check_max(what + "Hessian against finite differences", std::fabs(second - xHx), 1e-5);
        }
    }
}

// ---- the solutions of PySCF

// The energy never rises in the steps of QC. The program computes the change of the energy in a step directly (delta_e), without the
// difference of two energies, so this change is tested with a limit of 5e-15 |E|. The energies of the history are sums over all pairs of
// basis functions, and the difference of two of them has a rounding error of its own. It grows with the number of functions (standard
// deviation 8e-15 |E| with 92 functions), and it is larger in the first steps, far from convergence, in which the energy falls by
// several E_h (up to 5e-14 |E|, but only 2e-12 of the change). So it must agree with delta_e within 5e-14 |E| + 1e-11 |delta_e|.
constexpr double kRiseLimit = 5e-15;
struct QCEnergies {
    double rise = 0.0;        // the largest delta_e, relative to |E|; 0 if the energy falls in every step
    double difference = 0.0;  // the largest deviation of the difference of two energies from delta_e, as a fraction of its limit
};
static QCEnergies energies_of_qc(const RHFResult& r) {
    QCEnergies q;
    double before = r.switch_iteration ? r.start_energy : 0.0;
    bool known = r.switch_iteration > 0;
    for (const RHFIteration& it : r.history) {
        if (it.step.compare(0, 2, "QC") != 0) continue;
        if (!std::isfinite(it.energy) || !std::isfinite(it.delta_e)) return {HUGE_VAL, HUGE_VAL};
        q.rise = std::max(q.rise, it.delta_e / std::fabs(it.energy));
        const double limit = 5e-14 * std::fabs(it.energy) + 1e-11 * std::fabs(it.delta_e);
        if (known) q.difference = std::max(q.difference, std::fabs(it.energy - before - it.delta_e) / limit);
        before = it.energy;
        known = true;
    }
    return q;
}
static void check_energies_of_qc(const RHFResult& r, const std::string& what) {
    const QCEnergies q = energies_of_qc(r);
    check(q.rise <= kRiseLimit, what + ": the energy of QC never rises, " + strprintf("%.1e", q.rise));
    check(q.difference <= 1.0, what + ": the energies of QC agree with the changes in its steps, " + strprintf("%.2f of the limit", q.difference));
}

static bool same_history(const RHFResult& a, const RHFResult& b) {
    if (a.history.size() != b.history.size() || a.total_energy != b.total_energy) return false;
    for (std::size_t k = 0; k < a.history.size(); ++k)
        if (a.history[k].energy != b.history[k].energy || a.history[k].gradient != b.history[k].gradient || a.history[k].diis != b.history[k].diis)
            return false;
    return true;
}

static void test_reference_cases() {
    std::ifstream f(std::string(PSILAB_TEST_DATA_DIR) + "/scf_reference.json");
    if (!f) throw std::runtime_error("cannot read scf_reference.json");
    const json reference = json::parse(f);
    std::printf("Reference: %s\n", reference["program"].get<std::string>().c_str());
    std::printf("     %-46s %-28s %-28s %s\n", "case (iterations / Fock builds, energy)", "diis", "ediis", "qc");
    for (const json& c : reference["cases"]) {
        const std::string name = c["name"], basis_name = c["basis"];
        Atoms atoms;
        for (const auto& a : c["atoms"]) atoms.push_back({a[0], {a[1], a[2], a[3]}});
        const Molecule mol = molecule_of(atoms, c["charge"], name);
        const bool own = basis_name == "3-21G";  // test data in place of 6-31G* (Cartesian d functions)
        const BasisSet basis = build_basis(mol, own ? "6-31G*" : basis_name, own ? std::string(PSILAB_TEST_DATA_DIR) + "/3-21g" : default_basis_directory());
        CHECK(basis.n_functions == c["functions"].get<int>());
        const std::string ref = c["reference"];
        const bool difficult = c["expected"] == "switch";
        std::string line = strprintf("     %-46s", name.c_str());
        std::vector<double> energies;
        std::vector<RHFResult> results;
        std::vector<RHFOptions> options;
        int diis_iterations = 0;
        FockSlot fock;
        for (const std::string algorithm : {"diis", "ediis", "qc"}) {
            RHFOptions o = options_of(ref, c["multiplicity"]);
            o.threads = mol.atoms.size() > 6 ? 0 : 1;
            o.gradient_tol = 1.0e-9;
            o.algorithm = algorithm;
            if (c.contains("guess")) o.guess = c["guess"];
            const RHFResult r = run_scf(mol, basis, o, RHFProgress(), &fock);
            const std::string what = name + ", " + algorithm;
            check(r.converged, what + ": converged");
            check(r.history.size() == static_cast<std::size_t>(r.iterations) && r.history.back().gradient < o.gradient_tol, what + ": history");
            // one of the solutions of PySCF
            double nearest = 1.0e300;
            for (const auto& s : c["solutions"]) nearest = std::min(nearest, std::fabs(s["energy"].get<double>() - r.total_energy));
            check_max(what + ": energy against the nearest solution of PySCF (E_h)", nearest, 2e-9);
            if (c.contains("published")) {
                // five decimals; the energy of acetaldehyde is given without the geometry
                const double tol = own ? 5e-6 : 2e-6;
                check_max(what + ": published energy (E_h)", std::fabs(c["published"].get<double>() - r.total_energy), tol);
            }
            check_energies_of_qc(r, what);
            int builds = 0;
            for (const auto& it : r.history) builds += it.fock_builds;
            check(builds == r.fock_builds, what + ": number of Fock builds");
            if (algorithm == "diis") {
                diis_iterations = r.iterations;
                check(c["expected"] == "either" || difficult == (r.switch_iteration > 0), what + ": switch as expected");
                if (r.switch_iteration) {
                    check(r.switch_iteration <= kScfOrdinaryLimit && r.qc_steps > 0 && r.start_iteration >= 1 && r.start_iteration <= r.switch_iteration,
                          what + ": the switch");
                    check(r.switch_reason == (r.stalled ? "stall" : "limit") && (r.stalled || r.switch_iteration == kScfOrdinaryLimit), what + ": the reason");
                    check(std::fabs(r.history[static_cast<std::size_t>(r.start_iteration - 1)].energy - r.start_energy) == 0.0, what + ": the start");
                } else {
                    // the same iterations as without the switch
                    RHFOptions n = o;
                    n.fallback = "none";
                    const RHFResult alone = run_scf(mol, basis, n, RHFProgress(), &fock);
                    check(o.threads != 1 || same_history(r, alone), what + ": the same iterations without the switch");
                    check(r.qc_steps == 0 && r.fock_builds == r.iterations && r.start_iteration == 0, what + ": no QC");
                }
            } else if (algorithm == "ediis") {
                bool ediis = false;
                for (const auto& it : r.history) ediis = ediis || it.step == "EDIIS" || it.step == "EDIIS+DIIS";
                check(ediis || r.iterations < 6, what + ": EDIIS was used");
                // the start density without orbitals must not hold EDIIS back
                if (!difficult && mol.atoms.size() > 1) check(r.iterations <= diis_iterations + 2, what + ": iterations " + std::to_string(r.iterations));
            } else {
                check(r.switch_iteration == 0 && r.qc_steps > 0 && r.history[1].step == "QC, start", what + ": QC from the first orbitals");
            }
            energies.push_back(r.total_energy);
            line += strprintf(" %3d /%4d %17.9f", r.iterations, r.fock_builds, r.total_energy);
            results.push_back(r);
            options.push_back(o);
        }
        std::printf("%s\n", line.c_str());
        // the same state: the same energy
        for (std::size_t k = 1; k < 3; ++k)
            if (std::fabs(energies[k] - energies[0]) < 1e-6) check_max(name + ": diis against " + (k == 1 ? "ediis" : "qc") + " (E_h)", std::fabs(energies[k] - energies[0]), 1e-9);
            else std::printf("     %s: %s ends in another solution (%+.6f E_h)\n", name.c_str(), k == 1 ? "ediis" : "qc", energies[k] - energies[0]);
        // different states: the stability analysis of each. It finds a saddle point exactly where PySCF does; if both are minima, it
        // cannot tell which one is lower.
        if (*std::max_element(energies.begin(), energies.end()) - *std::min_element(energies.begin(), energies.end()) > 1e-6)
            for (std::size_t k = 0; k < results.size(); ++k) {
                const json* nearest = nullptr;
                for (const auto& s : c["solutions"])
                    if (std::fabs(s["energy"].get<double>() - energies[k]) < 1e-7) nearest = &s;
                if (!nearest) continue;  // reported above
                const bool saddle = (*nearest)["lowest_eigenvalue"].get<double>() < kStabilityThreshold;
                const StabilityAnalysis s = analyze_scf_stability(mol, basis, results[k], options[k], fock.get());
                double lowest = 0.0;
                bool found = false;
                for (const auto& e : s.eigenvalues)
                    if (e.internal) {
                        lowest = e.eigenvalue;
                        found = true;
                        check(e.converged && e.unstable == saddle, name + ", " + options[k].algorithm + ": saddle point or minimum as in PySCF");
                    }
                check(found, name + ", " + options[k].algorithm + ": internal eigenvalue");
                std::printf("     %s, %s: %.9f E_h is a %s (lowest eigenvalue %.6f E_h)\n", name.c_str(), options[k].algorithm.c_str(), energies[k],
                            saddle ? "saddle point" : "minimum", lowest);
            }
        // integral-direct Fock builds
        if (name == "CO+ ROHF/6-31G, 1.68 angstrom" || name == "CO RHF/STO-3G, 2.26 angstrom" || name == "OH UHF/6-31G, 1.37 angstrom") {
            RHFOptions o = options_of(ref, c["multiplicity"], 2);
            o.memory_limit_mb = 0.0;
            const RHFResult r = run_scf(mol, basis, o);
            check(r.converged && !r.eri_stored && r.switch_iteration > 0, name + ", integral-direct");
            check_energies_of_qc(r, name + ", integral-direct");
            check_max(name + ", integral-direct: energy (E_h)", std::fabs(r.total_energy - energies[0]), 1e-9);
        }
    }
}

// A solution after a switch that is not the lowest one: the stability analysis warns and finds a lower one.
static void test_stability_of_solutions() {
    // CO+ ROHF/6-31G at 1.68 angstrom: all three end at a saddle point; the analysis finds the lower solution
    const Molecule mol = molecule_of(diatomic("C", "O", 1.68), 1, "CO+");
    const BasisSet basis = build_basis(mol, "6-31G", default_basis_directory());
    for (const std::string algorithm : {"diis", "ediis", "qc"}) {
        RHFOptions o = options_of("ROHF", 2);
        o.algorithm = algorithm;
        FockSlot fock;
        RHFResult r = run_scf(mol, basis, o, RHFProgress(), &fock);
        const SCFStability s = scf_stability(mol, basis, r, o, "check", 1, fock.get());
        check(!s.stable && s.lower_found && s.lowest_energy < r.total_energy - 1e-3, "CO+ ROHF, " + algorithm + ": the stability analysis finds a lower solution");
    }
}

// ---- jobs and correlated methods

struct Run {
    Output output;
    std::string text, error;
};
static Run run_text(const std::string& input, int threads = 1, int scf_max_iter = 100) {
    psilab::Settings s = parse_input_text(input);
    s.input.threads = threads;
    s.input.scfMaxIter = scf_max_iter;
    const RunResult r = run_to_text(s);
    Run out;
    if (r.output) out.output = *r.output;
    out.text = r.text.substr(0, r.text.find("@@PSILAB-ARCHIVE-BEGIN"));
    out.error = r.error;
    return out;
}

static std::string water(double r = 0.96) {
    std::string s = "* xyz 0 1\n";
    for (const auto& a : bent("O", "H", r, 104.5)) s += strprintf("%s %.10f %.10f %.10f\n", a.first.c_str(), a.second[0], a.second[1], a.second[2]);
    return s + "*\n";
}
static std::string amidogen() {
    std::string s = "* xyz 0 2\n";
    for (const auto& a : bent("N", "H", 1.02, 103.0)) s += strprintf("%s %.10f %.10f %.10f\n", a.first.c_str(), a.second[0], a.second[1], a.second[2]);
    return s + "*\n";
}

static void test_jobs() {
    // every job type with every algorithm: the energies, geometries and wavenumbers of diis
    struct Job {
        std::string name, input;
    };
    std::vector<Job> jobs;
    for (const std::string ref : {"RHF", "UHF", "ROHF"}) {
        const std::string m = (ref == "RHF" ? water() : amidogen()) + "basis = STO-3G\nreference = " + ref + "\nmethod = HF\n";
        jobs.push_back({ref + " opt+freq", m + "job = opt+freq\n"});
        jobs.push_back({ref + " scan", m + "job = scan\nscan = 1 2 S 2 0.05\n"});
        jobs.push_back({ref + " numerical Hessian", m + "job = freq\nhessian = numerical\n"});
        jobs.push_back({ref + " opt", m + "job = opt\n"});
        jobs.push_back({ref + " opt+freq+sp", m + "job = opt+freq+sp\nsp_method = MP2\nsp_basis = 6-31G\n"});
    }
    // transition states: NH3 (RHF) and H + H2 (UHF, ROHF)
    const std::string h3 = "* xyz 0 2\nH 0 0 -0.95\nH 0 0 0\nH 0 0 0.95\n*\nbasis = 6-31G\nmethod = HF\n";
    const std::string nh3 = "molecule = NH3\nbasis = STO-3G\nmethod = HF\nangle = 119\n";
    jobs.push_back({"RHF ts", nh3 + "job = ts\n"});
    jobs.push_back({"RHF ts+freq+sp", nh3 + "job = ts+freq+sp\nsp_method = MP2\nsp_basis = 6-31G\n"});
    for (const std::string ref : {"UHF", "ROHF"}) {
        jobs.push_back({ref + " ts", h3 + "reference = " + ref + "\njob = ts\n"});
        jobs.push_back({ref + " ts+freq+sp", h3 + "reference = " + ref + "\njob = ts+freq+sp\nsp_method = MP2\nsp_basis = cc-pVDZ\n"});
    }
    jobs.push_back({"RHF energy", water() + "basis = 6-31G*\nmethod = HF\n"});
    jobs.push_back({"RHF ts+freq", nh3 + "job = ts+freq\n"});
    jobs.push_back({"MP2 opt+freq", water() + "basis = STO-3G\nmethod = MP2\njob = opt+freq\n"});
    jobs.push_back({"UMP2 opt+freq", amidogen() + "basis = STO-3G\nmethod = MP2\nreference = UHF\njob = opt+freq\n"});
    jobs.push_back({"CCSD opt+freq", water() + "basis = STO-3G\nmethod = CCSD\njob = opt+freq\n"});
    jobs.push_back({"ROHF Full-CI freq", amidogen() + "basis = STO-3G\nmethod = FCI\nreference = ROHF\njob = freq\n"});
    for (const Job& j : jobs) {
        double energy = 0.0, wavenumber = 0.0;
        // switch: the ordinary SCF ends after 4 iterations, so every SCF from the start density goes through the switch to QC
        for (const std::string a : {"diis", "ediis", "qc", "switch"}) {
            const Run r = run_text(j.input + "scf_algorithm = " + (a == "switch" ? "diis" : a) + "\nscf_convergence = tight\n", 1, a == "switch" ? 4 : 100);
            const std::string what = j.name + ", " + a;
            check(r.error.empty() && r.output.job, what + ": " + r.error);
            if (!r.error.empty() || !r.output.job) continue;
            double w = 0.0;
            if (r.output.job->harmonic)
                for (const auto& m : r.output.job->harmonic->modes) w = std::max(w, m.wavenumber);
            if (a == "diis") {
                energy = r.output.job->final_energy;
                wavenumber = w;
                continue;
            }
            // the iteration table, not the echo of the input: "...  EDIIS+DIIS", "...  QC, Newton (3 Fock builds)"
            const char* mark = a == "ediis" ? "  EDIIS+DIIS\n" : "  QC, Newton (";
            check(contains(r.text, mark), what + ": the output names the steps");
            if (a == "switch") check(contains(r.text, "The SCF has not converged after 4 iterations.\n    Switch to the quadratically convergent SCF (QC)"), what + ": the switch");
            check_max(what + ": final energy against diis (E_h)", std::fabs(r.output.job->final_energy - energy), 5e-9);
            if (w > 0.0) check_max(what + ": highest wavenumber against diis (cm-1)", std::fabs(w - wavenumber), 0.05);
        }
    }
    // the switch inside of jobs: an optimisation, a scan and wavenumbers that start with a difficult SCF
    const std::string oh = "* xyz 0 2\nO 0 0 0\nH 0 0 1.37\n*\nbasis = 6-31G\nreference = UHF\nmethod = HF\nscf_algorithm = diis\n";
    const Run opt = run_text(oh + "job = opt+freq\n");
    check(opt.error.empty(), "OH opt+freq: " + opt.error);
    CHECK(contains(opt.text, "Switch to the quadratically convergent SCF (QC)"));
    const Run usual = run_text("* xyz 0 2\nO 0 0 0\nH 0 0 1.0\n*\nbasis = 6-31G\nreference = UHF\nmethod = HF\njob = opt+freq\n");
    if (opt.output.job && usual.output.job)
        check_max("OH UHF/6-31G optimised from 1.37 and from 1.00 angstrom (E_h)", std::fabs(opt.output.job->final_energy - usual.output.job->final_energy), 1e-8);
    const Run scan = run_text(oh + "job = scan\nscan = 1 2 S 2 0.05\n");
    check(scan.error.empty(), "OH scan: " + scan.error);
    CHECK(contains(scan.text, "Switch to the quadratically convergent SCF (QC)"));
    const Run follow = run_text("* xyz 1 2\nC 0 0 0\nO 0 0 1.68\n*\nbasis = 6-31G\nreference = ROHF\nmethod = HF\nscf_algorithm = diis\nscf_stability = follow\n");
    check(follow.error.empty() && follow.output.molecular && follow.output.molecular->stability && follow.output.molecular->stability->followed,
          "CO+ with scf_stability = follow after a switch");
    // correlated energies and derivatives from the orbitals of QC (CO+ ROHF, a switch): the energy of ROMP2 and UCCSD does not
    // depend on how the orbitals were found
    for (const std::string method : {"MP2", "CCSD", "FCI"}) {
        std::vector<double> e;
        for (const std::string a : {"diis", "ediis", "qc"}) {
            const Run r = run_text("* xyz 1 2\nC 0 0 0\nO 0 0 1.68\n*\nbasis = STO-3G\nreference = ROHF\nscf_stability = off\nmethod = " + method + "\nscf_algorithm = " + a + "\nscf_convergence = tight\n");
            check(r.error.empty() && r.output.job, "CO+ " + method + ", " + a + ": " + r.error);
            if (r.output.job) e.push_back(r.output.job->final_energy);
        }
        check(e.size() == 3, "CO+ " + method + ": three energies");
        if (e.size() == 3) check_max("CO+ RO" + method + "/STO-3G: diis, ediis and qc (E_h)", std::max(std::fabs(e[1] - e[0]), std::fabs(e[2] - e[0])), 1e-8);
    }
}

// ---- cancellation inside of QC

static void test_cancel() {
    // CO at 2.26 angstrom switches to QC after 32 iterations. The calculation is cancelled during a step of QC: in the linear searches
    // or Newton steps after the switch, and in QC from the first iteration.
    const Molecule mol = molecule_of(diatomic("C", "O", 2.26), 0, "CO");
    const BasisSet basis = build_basis(mol, "STO-3G", default_basis_directory());
    for (const std::string algorithm : {"diis", "qc"}) {
        Job job;
        JobScope scope(&job);
        RHFOptions o = options_of("RHF", 1);
        o.algorithm = algorithm;
        const int last = algorithm == "qc" ? 3 : 34;
        int seen = 0;
        std::string message;
        try {
            run_scf(mol, basis, o, [&](const RHFIteration& it) {
                seen = it.iteration;
                if (it.iteration == last) job.cancelled = true;
            });
        } catch (const Cancelled& x) {
            message = x.what();
        }
        check(message == "calculation cancelled" && seen == last, algorithm + ": cancelled in QC at iteration " + std::to_string(seen) + ", " + message);
    }
}

// ---- a solution in which an empty orbital lies below an occupied one

static void test_occupation() {
    // AlO ROHF/STO-3G at 4.86 angstrom: the effective Fock matrix is not in the order closed, open, empty
    const std::string alo = "* xyz 0 2\nAl 0 0 0\nO 0 0 4.86\n*\nbasis = STO-3G\nreference = ROHF\nmethod = HF\nscf_algorithm = diis\nscf_stability = off\n";
    const Run r = run_text(alo);
    check(r.error.empty() && r.output.molecular && r.output.molecular->rhf, "AlO: " + r.error);
    if (!r.output.molecular || !r.output.molecular->rhf) return;
    const RHFResult& h = *r.output.molecular->rhf;
    CHECK(h.converged && h.switch_iteration > 0);
    if (h.aufbau) {
        std::printf("     AlO: the solution is in the usual order here\n");
        return;
    }
    CHECK(contains(r.text, "In this solution an empty orbital lies below an occupied one"));
    bool warned = false;
    for (const auto& w : r.output.molecular->warnings) warned = warned || contains(w, "an empty orbital lies below an occupied one");
    CHECK(warned);
    const json j = json::parse(output_to_json(r.output));
    CHECK(j["rhf"]["aufbau"] == false && j["rhf"].contains("switchToQC"));
    const auto& e = h.orbital_energies;
    const int n = h.n_occupied;
    CHECK(homo_energy(e, n) == *std::max_element(e.begin(), e.begin() + n) && lumo_energy(e, n) == *std::min_element(e.begin() + n, e.end()));
    check_max("AlO: HOMO of the JSON", std::fabs(j["rhf"]["homo"].get<double>() - homo_energy(e, n)), 1e-12);
    // the next geometry keeps the occupation; the ordinary SCF from the same orbitals would lose it or switch again
    const Molecule mol = molecule_of(diatomic("Al", "O", 4.865), 0, "AlO");
    const BasisSet basis = build_basis(mol, "STO-3G", default_basis_directory());
    ElectronicOptions o;
    o.threads = 1;
    o.reference = "ROHF";
    o.multiplicity = 2;
    o.scf_keep_occupation = true;
    const SinglePoint next = run_single_point(mol, basis, "RHF", o, &h.C);
    CHECK(next.converged && next.rhf.history.front().step == "QC, start" && next.rhf.switch_iteration == 0);
    check_max("AlO: the next geometry keeps the solution (E_h)", std::fabs(next.energy - h.total_energy), 1e-4);
    const Run scan = run_text(alo + "job = scan\nscan = 1 2 S 2 0.005\n");
    check(scan.error.empty(), "AlO scan: " + scan.error);
}

// UHF has no solution with an empty orbital below an occupied one of the same spin (Bach et al. 1994): Li+ and F- at a distance of
// 60 angstrom, from the orbitals of the ions. RHF keeps this solution, although the empty Li 2s orbital lies below the occupied F 2p
// orbitals, because both electrons on Li are higher in energy; in UHF one electron moves, which gives the atoms.
static void test_unrestricted_occupation() {
    auto one = [](const char* a, int charge, int multiplicity, const std::string& ref) {
        const Molecule m = molecule_of({{a, {0, 0, 0}}}, charge, a);
        return run_scf(m, build_basis(m, "6-31G", default_basis_directory()), options_of(ref, multiplicity));
    };
    const RHFResult li = one("Li", 1, 1, "RHF"), f = one("F", -1, 1, "RHF");
    // the occupied orbitals of both ions: 1s of Li+, 1s, 2s and 2p of F-
    const std::size_t n1 = li.C.rows(), n2 = f.C.rows();
    Matrix ions(n1 + n2, 6);
    for (std::size_t m = 0; m < n1; ++m) ions(m, 0) = li.C(m, 0);
    for (std::size_t m = 0; m < n2; ++m)
        for (std::size_t k = 0; k < 5; ++k) ions(n1 + m, k + 1) = f.C(m, k);
    const Molecule mol = molecule_of(diatomic("Li", "F", 60.0), 0, "LiF");
    const BasisSet basis = build_basis(mol, "6-31G", default_basis_directory());
    std::array<RHFResult, 2> r;
    for (int k = 0; k < 2; ++k) {
        RHFOptions o = options_of(k == 0 ? "RHF" : "UHF", 1);
        o.algorithm = "qc";
        o.guess_orbitals = &ions;
        r[static_cast<std::size_t>(k)] = run_scf(mol, basis, o);
    }
    std::printf("     Li+ F- at 60 angstrom: RHF %.9f E_h (%s order), UHF %.9f E_h (%s order), <S^2> %.4f\n", r[0].total_energy,
                r[0].aufbau ? "usual" : "not the usual", r[1].total_energy, r[1].aufbau ? "usual" : "not the usual", r[1].s2);
    CHECK(r[0].converged && r[1].converged);
    CHECK(!r[0].aufbau && scf_warnings(r[0]).size() == 1);
    CHECK(r[1].aufbau && scf_warnings(r[1]).empty() && std::fabs(r[1].s2 - 1.0) < 0.01);
    check_energies_of_qc(r[1], "LiF at 60 angstrom, UHF");
    check_max("Li+ F- at 60 angstrom, RHF: energy against the ions (E_h)",
              std::fabs(r[0].total_energy - li.total_energy - f.total_energy + codata2018::kBohrRadiusInAngstrom / 60.0), 1e-6);
    check_max("LiF at 60 angstrom, UHF: energy against the atoms (E_h)",
              std::fabs(r[1].total_energy - one("Li", 0, 2, "UHF").total_energy - one("F", 0, 2, "UHF").total_energy), 1e-6);
}

// ---- finite differences that end in another solution

static void test_watch() {
    const Molecule mol = molecule_of(diatomic("N", "O", 1.15), 0, "NO");
    const BasisSet basis = build_basis(mol, "6-31G", default_basis_directory());
    RHFOptions o = options_of("UHF", 2);
    const RHFResult a = run_scf(mol, basis, o);
    RHFResult b = a;
    SCFWatch quiet(a, "Numerical Hessian");
    quiet.at("displacement 1");
    quiet.check(b);
    CHECK(quiet.warnings().empty());
    // the highest occupied and the lowest empty alpha orbital exchanged
    const std::size_t n = static_cast<std::size_t>(a.n_alpha);
    for (std::size_t m = 0; m < b.C.rows(); ++m) std::swap(b.C(m, n - 1), b.C(m, n));
    b.switch_iteration = 32;
    b.switch_reason = "limit";
    SCFWatch watch(a, "Numerical Hessian");
    watch.at("displacement 1");
    watch.check(a);
    watch.at("displacement 2");
    watch.check(b);
    const auto w = watch.warnings();
    CHECK(w.size() == 2);
    if (w.size() == 2) {
        CHECK(contains(w[0], "1 of the 2 SCF calculations switched to the quadratically convergent SCF (the first: displacement 2 after 32 iterations"));
        CHECK(contains(w[1], "1 of the 2 SCF calculations ended in another solution") && contains(w[1], "displacement 2, overlap 0.00"));
    }
    // a solution that switched and was repeated with DIIS alone
    SCFWatch again(a, "Numerical Hessian");
    again.check(a, true);
    CHECK(again.warnings().size() == 1 && contains(again.warnings()[0], "1 of the 1 SCF calculations were repeated with DIIS alone"));
    // an ordinary numerical Hessian and gradient give no such warning
    ElectronicOptions e;
    e.threads = 1;
    e.reference = "UHF";
    e.multiplicity = 2;
    HessianOptions ho;
    ho.force_numerical = true;
    CHECK(run_hessian(mol, basis, "RHF", e, ho).scf_warnings.empty());
    CHECK(run_gradient(mol, basis, "RHF", e, nullptr, ElectronicCallbacks(), true).point.warnings.empty());
}

// ---- a linear molecule with a hole in a pair of pi orbitals

// CO2+, slightly bent: the hole turns about the axis with a change of the energy of only 4e-7 E_h, and the other orbitals must
// follow it. QC converges along this flat, curved valley from every direction; DIIS alone fails for most directions or stops at a
// saddle point. The numerical Hessian of the linear molecule stays in the solution of the linear geometry.
// `noise` (angstrom) moves the atoms, for the check that the test does not depend on the last bits.
static void test_flat_valley(double noise = 0.0) {
    auto at = [&](double bend, double degrees) {
        const double phi = degrees * kPi / 180.0;
        return molecule_of({{"O", {0, 0, -1.18}}, {"C", {bend * std::cos(phi) + noise, bend * std::sin(phi) - noise, noise}}, {"O", {0, 0, 1.18}}}, 1, "CO2+");
    };
    auto basis_of = [](const Molecule& m) { return build_basis(m, "STO-3G", default_basis_directory()); };
    const double turn = 1.0;  // degrees between the hole and the x axis, along which the numerical Hessian moves the atoms
    const Molecule linear = at(0.0, 0.0), start = at(0.05, turn);
    const BasisSet b0 = basis_of(linear);
    for (const std::string ref : {"UHF", "ROHF"}) {
        RHFOptions o = options_of(ref, 2);
        o.gradient_tol = 1.0e-9;
        // In the linear molecule every direction of the hole has the same energy. The orbitals of a bent geometry fix it.
        const RHFResult turned = run_scf(start, basis_of(start), o);
        auto from = [&](const RHFResult& g) {
            RHFOptions q = o;
            q.guess_orbitals = &g.C;
            if (ref == "UHF") q.guess_orbitals_b = &g.Cb;
            return q;
        };
        const RHFResult r0 = run_scf(linear, b0, from(turned));
        CHECK(turned.converged && r0.converged);
        int alone_failed = 0, alone_higher = 0;
        double lowest = 0.0, highest = -1.0e300;  // of QC from the first iteration, between the symmetric directions 0 and 90 degrees
        for (double degrees : {0.0, 20.0, 45.0, 70.0, 90.0}) {
            const Molecule m = at(0.00265, turn + degrees);
            const BasisSet b = basis_of(m);
            RHFOptions alone = from(r0);
            alone.fallback = "none";
            const RHFResult n = run_scf(m, b, alone);
            if (!n.converged) ++alone_failed;
            for (const std::string algorithm : {"diis", "ediis", "qc"}) {
                RHFOptions a = from(r0);
                a.algorithm = algorithm;
                const RHFResult r = run_scf(m, b, a);
                const std::string what = "CO2+ " + ref + ", bent at " + strprintf("%.0f", degrees) + " degrees to the hole, " + algorithm;
                check(r.converged && r.qc_steps <= 60, what + ": converged, " + std::to_string(r.qc_steps) + " steps of QC " + r.qc_failure);
                check_energies_of_qc(r, what);
                if (algorithm == "diis" && n.converged && n.total_energy > r.total_energy + 1.0e-7) ++alone_higher;
                if (algorithm == "qc" && degrees > 0.0 && degrees < 90.0) {
                    lowest = std::min(lowest, r.total_energy);
                    highest = std::max(highest, r.total_energy);
                }
            }
        }
        std::printf("     CO2+ %s, bent in 5 directions: DIIS alone fails in %d, ends higher in %d\n", ref.c_str(), alone_failed, alone_higher);
        // the geometries differ only by a rotation of the molecule
        check_max("CO2+ " + ref + ", bent: QC finds the same energy in every direction (E_h)", highest - lowest, 1e-8);

        ElectronicOptions e;
        e.threads = 1;
        e.reference = ref;
        e.multiplicity = 2;
        e.scf_algorithm = "diis";
        // The valley is so flat that DIIS alone needs 50 to more than 100 iterations, and that the numerical Hessians agree only as well
        // as the SCF converges: for atoms moved by 1e-13 angstrom their difference reached 9e-7 with the default 1e-10, and 1e-7 with 1e-11.
        e.scf_max_iter = 1000;
        e.scf_gradient_tol = 1.0e-11;
        HessianOptions numerical;
        numerical.force_numerical = true;
        ElectronicOptions diis = e;
        diis.scf_fallback = "none";
        auto hessian = [&](const ElectronicOptions& eo, const HessianOptions& ho) {
            return run_hessian(linear, b0, "RHF", eo, ho, ElectronicCallbacks(), &turned.C, DisplacementProgress(), ref == "UHF" ? &turned.Cb : nullptr);
        };
        const HessianResult x = hessian(e, HessianOptions()), y = hessian(e, numerical), z = hessian(diis, numerical);
        double d = 0.0, same = 0.0, largest = 0.0;
        for (std::size_t i = 0; i < 9; ++i)
            for (std::size_t j = 0; j < 9; ++j) {
                d = std::max(d, std::fabs(x.hessian(i, j) - y.hessian(i, j)));
                same = std::max(same, std::fabs(z.hessian(i, j) - y.hessian(i, j)));
                largest = std::max(largest, std::fabs(x.hessian(i, j)));
            }
        check(x.analytic && !y.analytic && !z.analytic, "CO2+ " + ref + ": analytic and numerical Hessian");
        check_max("CO2+ " + ref + ": numerical Hessian against that of DIIS alone (E_h/bohr^2)", same, 1e-6);
        check_max("CO2+ " + ref + ": numerical against analytic Hessian, relative", d / largest, 1e-2);  // the error of the step
        // QC leaves the solution at some displaced geometries; the repetition with DIIS alone keeps it
        bool repeated = false, other = false;
        for (const auto& w : y.scf_warnings) {
            repeated = repeated || contains(w, "were repeated with DIIS alone");
            other = other || contains(w, "ended in another solution");
        }
        check(repeated && !other, "CO2+ " + ref + ": the displaced geometries stay in the solution");
    }
}

// ---- settings and messages

static json run_json(const json& input) {
    char* out = psilab_run(input.dump().c_str());
    const json j = json::parse(out);
    psilab_free(out);
    return j;
}

static void test_settings() {
    const json co = {{"molecule", "custom"}, {"atoms", {{{"symbol", "C"}, {"x", 0}, {"y", 0}, {"z", 0}}, {{"symbol", "O"}, {"x", 0}, {"y", 0}, {"z", 2.26}}}},
                     {"basis", "STO-3G"}, {"method", "HF"}, {"threads", 1}, {"scfStability", "off"}, {"scfAlgorithm", "diis"}};
    auto with = [&](const json& extra) {
        json j = co;
        j.update(extra);
        return run_json(j);
    };
    // the switch in the JSON
    const json d = with(json::object());
    CHECK(d["error"].is_null() && d["rhf"]["converged"] == true);
    CHECK(d["rhf"]["algorithm"] == "diis" && d["rhf"]["switchToQC"]["iteration"] == 32 && d["rhf"]["switchToQC"]["reason"] == "limit");
    CHECK(d["rhf"]["qcSteps"].get<int>() > 0 && d["rhf"]["fockBuilds"].get<int>() > d["rhf"]["iterations"].get<int>());
    CHECK(d["input"]["scfAlgorithm"] == "diis" && !d["input"].contains("scfFallback"));
    CHECK(d["rhf"]["scfHistory"].back()["step"] == "QC, Newton" && d["rhf"]["scfHistory"].back()["fockBuilds"].get<int>() > 0);
    CHECK(d["rhf"]["scfHistory"][5]["diis"] == true && !d["rhf"]["scfHistory"][5].contains("step"));
    // scf_fallback = none: the ordinary SCF alone, 100 iterations, no convergence
    const json n = with({{"scfFallback", "none"}});
    CHECK(n["rhf"]["converged"] == false && n["rhf"]["iterations"] == 100 && !n["rhf"].contains("switchToQC") && !n["rhf"].contains("algorithm"));
    CHECK(n["error"] == "SCF did not converge in 100 iterations" && n["input"]["scfFallback"] == "none");
    // EDIIS solves it without the switch
    const json e = with({{"scfAlgorithm", "EDIIS"}});
    CHECK(e["rhf"]["converged"] == true && e["rhf"]["algorithm"] == "ediis" && !e["rhf"].contains("switchToQC") && !e["rhf"].contains("qcSteps"));
    CHECK(e["input"]["scfAlgorithm"] == "ediis" && contains(e["output"], "scf_algorithm    = ediis"));
    const json q = with({{"scfAlgorithm", "qc"}});
    CHECK(q["rhf"]["converged"] == true && q["rhf"]["algorithm"] == "qc" && q["rhf"]["scfHistory"][1]["step"] == "QC, start");
    check_max("CO at 2.26 angstrom: the switch, ediis and qc (E_h)",
              std::max(std::fabs(d["rhf"]["totalEnergy"].get<double>() - e["rhf"]["totalEnergy"].get<double>()),
                       std::fabs(d["rhf"]["totalEnergy"].get<double>() - q["rhf"]["totalEnergy"].get<double>())), 1e-9);
    // scfMaxIter: with the switch the ordinary SCF ends after min(32, scfMaxIter) iterations
    for (int most : {1, 4, 32, 50, 1000}) {
        const json m = with({{"scfMaxIter", most}});
        CHECK(m["rhf"]["converged"] == true && m["rhf"]["switchToQC"]["iteration"] == std::min(32, most));
        if (most == 1) {  // from the superposition of atomic densities QC starts from the orbitals of this iteration and lists them
            CHECK(m["rhf"]["scfHistory"][1]["step"] == "QC, start" && m["rhf"]["switchToQC"]["startEnergy"] == m["rhf"]["scfHistory"][1]["totalEnergy"]);
            CHECK(contains(m["output"], "The SCF has not converged after 1 iteration.\n    Switch to the quadratically convergent SCF (QC) from the orbitals of this iteration."));
            CHECK(contains(m["output"], "DIIS did not converge in 1 iteration; switch"));
        }
        if (most > 200) continue;
        const json alone = with({{"scfMaxIter", most}, {"scfFallback", "none"}});
        CHECK(alone["rhf"]["converged"] == false && alone["rhf"]["iterations"] == most);
        CHECK(alone["error"] == "SCF did not converge in " + std::to_string(most) + " iterations");
    }
    // wrong values
    CHECK(contains(with({{"scfAlgorithm", "newton"}})["error"], "scfAlgorithm must be diis, ediis or qc"));
    CHECK(contains(with({{"scfFallback", "shift"}})["error"], "scfFallback must be qc or none"));
    for (const auto& [line, message] : {std::make_pair("scf_algorithm = newton\n", "scf_algorithm must be diis, ediis or qc, got 'newton'"),
                                        std::make_pair("scf_fallback = shift\n", "scf_fallback must be qc or none, got 'shift'")}) {
        std::string why;
        try {
            parse_input_text(std::string("molecule = H2O\n") + line);
        } catch (const std::exception& x) {
            why = x.what();
        }
        check(contains(why, message), "message for a wrong value: " + why);
    }
    CHECK(canonical_scf_algorithm("EDIIS+DIIS") == "ediis" && canonical_scf_algorithm("QC") == "qc" && canonical_scf_algorithm("x").empty());
    CHECK(canonical_scf_fallback("off") == "none" && canonical_scf_fallback("QC") == "qc" && canonical_scf_fallback("x").empty());
    // the text input, the output file and the default output without any new line
    const std::string input = "* xyz 0 1\nC 0 0 0\nO 0 0 2.26\n*\nbasis = STO-3G\nmethod = HF\nscf_algorithm = diis\nscf_stability = off\n";
    const Run s = run_text(input);
    CHECK(contains(s.text, "    The SCF has not converged after 32 iterations.\n    Switch to the quadratically convergent SCF (QC) from the orbitals of iteration"));
    CHECK(contains(s.text, "QC, Newton (") && contains(s.text, "DIIS did not converge in 32 iterations; switch to the quadratically convergent SCF (QC): converged in"));
    // DIIS alone, without a switch: the iterations, lines and keys of 28.0
    const Run u = run_text(water() + "basis = STO-3G\nmethod = HF\nscf_algorithm = diis\n");
    CHECK(!contains(u.text, "QC,") && !contains(u.text, "(QC)") && !contains(u.text, "quadratic") && !contains(u.text, "EDIIS"));
    const json uj = json::parse(output_to_json(u.output));
    // the default: EDIIS with DIIS, the same energy; the echo of the input names only what is given
    const Run v = run_text(water() + "basis = STO-3G\nmethod = HF\n");
    CHECK(contains(v.text, "SCF (restricted Hartree–Fock, EDIIS and DIIS)") && contains(v.text, "  EDIIS+DIIS\n") && !contains(v.text, "scf_algorithm") && !contains(v.text, "QC,"));
    const json vj = json::parse(output_to_json(v.output));
    CHECK(vj["rhf"]["algorithm"] == "ediis" && vj["rhf"]["fockBuilds"] == vj["rhf"]["iterations"] && !vj["input"].contains("scfAlgorithm"));
    check_max("H2O: the default against DIIS alone (E_h)", std::fabs(vj["rhf"]["totalEnergy"].get<double>() - uj["rhf"]["totalEnergy"].get<double>()), 1e-10);
    CHECK(RHFOptions().algorithm == "ediis" && ElectronicOptions().scf_algorithm == "ediis");
    json plain = co;
    plain.erase("scfAlgorithm");
    const json w = run_json(plain);
    CHECK(w["rhf"]["algorithm"] == "ediis" && w["rhf"]["totalEnergy"] == e["rhf"]["totalEnergy"] && !w["rhf"].contains("switchToQC"));
    for (const char* key : {"algorithm", "fockBuilds", "qcSteps", "switchToQC", "qcFailure", "aufbau"}) check(!uj["rhf"].contains(key), std::string("no new key ") + key);
    // nothing converges: QC cannot reach a gradient below rounding
    const Molecule mol = molecule_of(diatomic("C", "O", 2.26), 0, "CO");
    const BasisSet basis = build_basis(mol, "STO-3G", default_basis_directory());
    RHFOptions o = options_of("RHF", 1);
    o.gradient_tol = 1.0e-30;
    const RHFResult r = run_scf(mol, basis, o);
    CHECK(!r.converged && r.switch_iteration == 32 && !r.qc_failure.empty() && r.iterations == 32 + r.qc_steps);
    CHECK(contains(scf_failure_text(r), "in 32 iterations with DIIS, and the quadratically convergent SCF (QC) did not converge either: "));
    CHECK(scf_warnings(r).size() == 1 && contains(scf_algorithm_note(r), "NOT converged in"));
    check_max("CO: the energy where QC gives up (E_h)", std::fabs(r.total_energy - d["rhf"]["totalEnergy"].get<double>()), 1e-9);
    // the estimate: only --estimate names the time of a switch
    const std::string big = water() + "basis = cc-pV5Z\nmethod = HF\n";
    CHECK(contains(estimate_text(parse_input_text(big)), "If an SCF stalls or needs more than 32 iterations"));
    CHECK(!contains(estimate_text(parse_input_text(big + "scf_fallback = none\n")), "If an SCF stalls"));
}

// ---- the survey (label long)

static void test_survey() {
    struct Case {
        std::string name;
        Atoms atoms;
        int charge, multiplicity;
        std::string reference, basis;
    };
    std::vector<Case> cases;
    auto add = [&](const std::string& name, const Atoms& atoms, int charge, int multiplicity, const std::vector<std::string>& bases) {
        for (const std::string& b : bases)
            for (const std::string r : {"RHF", "UHF", "ROHF"}) {
                if (r == "RHF" && multiplicity != 1) continue;
                if (r == "ROHF" && multiplicity == 1 && atoms.size() > 1) continue;
                cases.push_back({name, atoms, charge, multiplicity, r, b});
            }
    };
    const std::vector<std::pair<const char*, int>> light = {{"H", 2}, {"He", 1}, {"Li", 2}, {"Be", 1}, {"B", 2}, {"C", 3}, {"N", 4}, {"O", 3}, {"F", 2},
                                                            {"Ne", 1}, {"Na", 2}, {"Mg", 1}, {"Al", 2}, {"Si", 3}, {"P", 4}, {"S", 3}, {"Cl", 2}, {"Ar", 1}};
    for (const auto& a : light) add(a.first, {{a.first, {0, 0, 0}}}, 0, a.second, {"STO-3G", "6-31G*", "cc-pVDZ"});
    const std::vector<std::pair<const char*, int>> heavy = {{"Sc", 2}, {"Ti", 3}, {"V", 4}, {"Cr", 7}, {"Mn", 6}, {"Fe", 5}, {"Co", 4}, {"Ni", 3}, {"Cu", 2}, {"Zn", 1}};
    for (const auto& a : heavy)
        for (const std::string& r : a.second == 1 ? std::vector<std::string>{"RHF", "UHF"} : std::vector<std::string>{"UHF", "ROHF"})
            cases.push_back({a.first, {{a.first, {0, 0, 0}}}, 0, a.second, r, "def2-SVP"});
    struct Bond {
        const char *a, *b;
        int charge, multiplicity;
        double r;
    };
    for (const Bond& d : {Bond{"N", "N", 0, 1, 1.1}, {"O", "O", 0, 3, 1.2}, {"O", "O", 0, 1, 1.2}, {"F", "F", 0, 1, 1.41}, {"C", "O", 0, 1, 1.13}, {"C", "O", 0, 3, 1.2},
                          {"C", "O", 1, 2, 1.12}, {"Li", "F", 0, 1, 1.56}, {"Li", "H", 0, 1, 1.6}, {"N", "O", 0, 2, 1.15}, {"C", "N", 0, 2, 1.17}, {"O", "H", 0, 2, 0.97},
                          {"C", "H", 0, 2, 1.12}, {"N", "H", 0, 3, 1.04}, {"B", "H", 0, 1, 1.23}, {"C", "C", 0, 1, 1.24}, {"B", "B", 0, 3, 1.59}, {"Be", "O", 0, 1, 1.33},
                          {"Na", "Cl", 0, 1, 2.36}, {"Cl", "Cl", 0, 1, 1.99}, {"S", "O", 0, 3, 1.48}, {"H", "F", 0, 1, 0.92}, {"H", "Cl", 0, 1, 1.27}, {"Al", "O", 0, 2, 1.62},
                          {"Si", "O", 0, 1, 1.51}, {"B", "F", 0, 1, 1.26}, {"C", "S", 0, 1, 1.54}, {"P", "N", 0, 1, 1.49}, {"Li", "Li", 0, 1, 2.67}, {"O", "H", -1, 1, 0.96},
                          {"C", "N", -1, 1, 1.18}, {"N", "O", 1, 1, 1.06}, {"O", "O", -1, 2, 1.35}, {"Mg", "O", 0, 1, 1.75}})
        for (double f : {1.0, 1.5, 2.0, 3.0})
            add(strprintf("%s%s%+d m%d x%.1f", d.a, d.b, d.charge, d.multiplicity, f), diatomic(d.a, d.b, d.r * f), d.charge, d.multiplicity, {"STO-3G", "6-31G"});
    struct Angle {
        const char *name, *center, *end;
        double r, angle;
        int charge, multiplicity;
    };
    for (const Angle& t : {Angle{"H2O", "O", "H", 0.96, 104.5, 0, 1}, {"NO2", "N", "O", 1.19, 134, 0, 2}, {"NO2-", "N", "O", 1.25, 115, -1, 1}, {"NH2", "N", "H", 1.02, 103, 0, 2},
                           {"CH2 triplet", "C", "H", 1.08, 130, 0, 3}, {"CH2 singlet", "C", "H", 1.11, 102, 0, 1}, {"O3", "O", "O", 1.28, 117, 0, 1}, {"SO2", "S", "O", 1.43, 119, 0, 1},
                           {"ClO2", "Cl", "O", 1.47, 117, 0, 2}, {"H2O x2", "O", "H", 1.92, 104.5, 0, 1}, {"H2O x3", "O", "H", 2.9, 104.5, 0, 1}, {"NO2 x1.5", "N", "O", 1.8, 134, 0, 2},
                           {"CO2", "C", "O", 1.16, 180, 0, 1}, {"CO2 x1.5", "C", "O", 1.74, 180, 0, 1}})
        add(t.name, bent(t.center, t.end, t.r, t.angle), t.charge, t.multiplicity, {"STO-3G", "6-31G"});
    CHECK(cases.size() == 743);
    // none: the ordinary SCF alone (100 iterations); diis, ediis: with the switch; qc
    struct Total {
        long builds_ordinary = 0, builds_difficult = 0;
        int converged = 0, switches_ordinary = 0, switches_difficult = 0, lower = 0, higher = 0, other = 0;
        QCEnergies qc;
        double seconds_ordinary = 0.0, seconds_difficult = 0.0;
    };
    std::array<Total, 4> total;
    const std::array<std::string, 4> name = {"none", "diis", "ediis", "qc"};
    int ordinary = 0;
    for (const Case& c : cases) {
        const Molecule mol = molecule_of(c.atoms, c.charge, c.name);
        const BasisSet basis = build_basis(mol, c.basis, default_basis_directory());
        FockSlot fock;
        std::array<RHFResult, 4> r;
        for (std::size_t k = 0; k < 4; ++k) {
            RHFOptions o = options_of(c.reference, c.multiplicity);
            if (k == 0) o.fallback = "none";
            else o.algorithm = name[k];
            r[k] = run_scf(mol, basis, o, RHFProgress(), &fock);
        }
        const bool easy = r[0].converged && r[0].iterations <= kScfOrdinaryLimit;
        ordinary += easy ? 1 : 0;
        const std::string what = c.name + " " + c.reference + "/" + c.basis;
        for (std::size_t k = 0; k < 4; ++k) {
            Total& t = total[k];
            t.converged += r[k].converged ? 1 : 0;
            (easy ? t.builds_ordinary : t.builds_difficult) += r[k].fock_builds;
            (easy ? t.seconds_ordinary : t.seconds_difficult) += r[k].scf_seconds;
            if (r[k].switch_iteration) ++(easy ? t.switches_ordinary : t.switches_difficult);
            const QCEnergies q = energies_of_qc(r[k]);
            t.qc.rise = std::max(t.qc.rise, q.rise);
            t.qc.difference = std::max(t.qc.difference, q.difference);
            if (k) check(r[k].converged, what + ", " + name[k] + ": converged " + r[k].qc_failure);
            if (easy && k > 1 && std::fabs(r[k].total_energy - r[0].total_energy) > 1e-7) {
                ++t.other;
                ++(r[k].total_energy < r[0].total_energy ? t.lower : t.higher);
            }
        }
        if (easy) check(same_history(r[0], r[1]), what + ": the same iterations with the switch");
    }
    std::printf("\nSurvey: %zu calculations, %d converge within %d iterations (ordinary), %zu do not (difficult)\n", cases.size(), ordinary, kScfOrdinaryLimit,
                cases.size() - static_cast<std::size_t>(ordinary));
    for (std::size_t k = 0; k < 4; ++k) {
        const Total& t = total[k];
        std::printf("  %-6s converged %3d; Fock builds: ordinary %5.1f, difficult %6.1f; switches %d + %d; other solution in ordinary cases %d (%d lower, %d higher); "
                    "largest relative rise in QC %.1e; SCF time %.1f + %.1f s\n",
                    name[k].c_str(), t.converged, double(t.builds_ordinary) / ordinary, double(t.builds_difficult) / (double(cases.size()) - ordinary), t.switches_ordinary,
                    t.switches_difficult, t.other, t.lower, t.higher, t.qc.rise, t.seconds_ordinary, t.seconds_difficult);
    }
    CHECK(ordinary >= 600);
    for (std::size_t k = 1; k < 4; ++k) {
        check_max("survey, " + name[k] + ": largest relative rise of the energy in QC", total[k].qc.rise, kRiseLimit);
        check_max("survey, " + name[k] + ": energies of QC against the changes in its steps, fraction of the limit", total[k].qc.difference, 1.0);
    }
    CHECK(total[1].switches_ordinary == 0);
}

int main(int argc, char** argv) {
    const std::string group = argc > 1 ? argv[1] : "";
    try {
        if (group == "long") {
            test_survey();
        } else if (group == "noise") {  // by hand: the test of the flat valley with moved atoms
            for (int k = -12; k <= 12; ++k) test_flat_valley(k * 3.7e-14);
        } else {
            if (group.empty() || group == "ediis") {
                test_ediis_function();
                test_ediis_minimum();
                test_rules();
                test_unique_error();
            }
            if (group.empty() || group == "qc") test_qc_derivatives();
            if (group.empty() || group == "reference") {
                test_reference_cases();
                test_stability_of_solutions();
            }
            if (group.empty() || group == "jobs") {
                test_jobs();
                test_cancel();
            }
            if (group.empty() || group == "occupation") {
                test_occupation();
                test_unrestricted_occupation();
                test_watch();
                test_flat_valley();
            }
            if (group.empty() || group == "settings") test_settings();
        }
    } catch (const std::exception& e) {
        ++g_failures;
        std::printf("FAIL unexpected exception: %s\n", e.what());
    }
    std::printf("\n%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
