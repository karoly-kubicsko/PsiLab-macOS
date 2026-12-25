#include "psilab/hessian.h"
#include "psilab/helpers.h"
#include "psilab/open_shell_correlated.h"

#include "psilab/scf_derivatives.h"
#include "psilab/so_derivatives.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>

#include "psilab/cc.h"
#include "psilab/cc_gradient.h"
#include "psilab/ci.h"
#include "psilab/constants.h"
#include "psilab/correlated_hessian.h"
#include "psilab/gto_derivatives.h"
#include "psilab/internal_coordinates.h"
#include "psilab/job.h"
#include "psilab/method_choice.h"
#include "psilab/rhf_derivatives.h"

namespace psilab {

namespace {

using Clock = std::chrono::steady_clock;

struct Direction {
    std::string name;
    std::vector<double> d;  // in (R1, R2, angle) or (R)
    bool antisymmetric = false;  // C2v B2 coordinate
};

// C2-symmetric H2O2: R(O1-H3) = R(O2-H4) and A(O2-O1-H3) = A(O1-O2-H4).
bool c2_peroxide(const Molecule& mol, const SimpleInternals& si) {
    return si.values.size() == 6 && mol.atoms[0].Z == 8 && std::fabs(si.values[1] - si.values[2]) < 1.0e-6 &&
           std::fabs(si.values[3] - si.values[4]) < 1.0e-6;
}

// Displacement directions: symmetry-adapted for C2v H2O and C2 H2O2.
std::vector<Direction> directions(const Molecule& mol, const SimpleInternals& si) {
    std::vector<Direction> out;
    if (si.values.size() == 1) {
        out.push_back({si.names[0], {1.0}, false});
        return out;
    }
    if (si.values.size() == 6) {
        if (c2_peroxide(mol, si)) {
            const double s = 1.0 / std::sqrt(2.0);
            out.push_back({"S1 (A) = R(O1–O2), O–O stretch", {1, 0, 0, 0, 0, 0}, false});
            out.push_back({"S2 (A) = [R(O1–H3) + R(O2–H4)]/sqrt(2), symmetric O–H stretch", {0, s, s, 0, 0, 0}, false});
            out.push_back({"S3 (A) = [A(O2–O1–H3) + A(O1–O2–H4)]/sqrt(2), symmetric bend", {0, 0, 0, s, s, 0}, false});
            out.push_back({"S4 (A) = D(H3–O1–O2–H4), torsion", {0, 0, 0, 0, 0, 1}, false});
            out.push_back({"S5 (B) = [R(O1–H3) - R(O2–H4)]/sqrt(2), antisymmetric O–H stretch", {0, s, -s, 0, 0, 0}, true});
            out.push_back({"S6 (B) = [A(O2–O1–H3) - A(O1–O2–H4)]/sqrt(2), antisymmetric bend", {0, 0, 0, s, -s, 0}, true});
        } else {
            for (std::size_t k = 0; k < 6; ++k) {
                std::vector<double> d(6, 0.0);
                d[k] = 1.0;
                out.push_back({si.names[k], d, false});
            }
        }
        return out;
    }
    const bool c2v = std::fabs(si.values[0] - si.values[1]) < 1.0e-6 && mol.atoms[1].Z == mol.atoms[2].Z;
    if (c2v) {
        const double s = 1.0 / std::sqrt(2.0);
        out.push_back({"S1 (A1) = [R(O1–H2) + R(O1–H3)]/sqrt(2), symmetric stretch", {s, s, 0.0}, false});
        out.push_back({"S2 (A1) = A(H2–O1–H3), bend", {0.0, 0.0, 1.0}, false});
        out.push_back({"S3 (B2) = [R(O1–H2) - R(O1–H3)]/sqrt(2), antisymmetric stretch", {s, -s, 0.0}, true});
    } else {
        for (std::size_t k = 0; k < 3; ++k) {
            std::vector<double> d(3, 0.0);
            d[k] = 1.0;
            out.push_back({si.names[k], d, false});
        }
    }
    return out;
}

bool is_c2v(const std::vector<Direction>& dirs) { return dirs.size() == 3 && dirs[2].antisymmetric; }
bool is_symmetry_adapted(const std::vector<Direction>& dirs) {
    for (const auto& d : dirs)
        if (d.antisymmetric) return true;
    return false;
}

// sum_i c_i d2q_i/dx dx' of the simple internal coordinates (central differences of B).
Matrix internal_second_derivatives(const Molecule& mol, const std::vector<double>& c) {
    const std::size_t n3 = 3 * mol.atoms.size();
    Matrix K(n3, n3);
    const double h = 1.0e-5;
    for (std::size_t j = 0; j < n3; ++j) {
        Molecule mp = mol, mm = mol;
        mp.atoms[j / 3].position[j % 3] += h;
        mm.atoms[j / 3].position[j % 3] -= h;
        const SimpleInternals p = simple_internals(mp), m = simple_internals(mm);
        for (std::size_t k = 0; k < n3; ++k) {
            double s = 0.0;
            for (std::size_t i = 0; i < c.size(); ++i) s += c[i] * (p.B[i][k] - m.B[i][k]) / (2.0 * h);
            K(j, k) = s;
        }
    }
    for (std::size_t j = 0; j < n3; ++j)
        for (std::size_t k = 0; k < j; ++k) K(j, k) = K(k, j) = 0.5 * (K(j, k) + K(k, j));
    return K;
}

// Internal gradient g_q = (B B')^-1 B g_x of the (non-redundant) simple internals.
std::vector<double> simple_internal_gradient(const Molecule& mol, const std::vector<double>& gx) {
    const SimpleInternals si = simple_internals(mol);
    const std::size_t nq = si.values.size(), n3 = gx.size();
    Matrix B(nq, n3), G(nq, nq);
    for (std::size_t i = 0; i < nq; ++i)
        for (std::size_t x = 0; x < n3; ++x) B(i, x) = si.B[i][x];
    for (std::size_t i = 0; i < nq; ++i)
        for (std::size_t j = 0; j < nq; ++j)
            for (std::size_t x = 0; x < n3; ++x) G(i, j) += B(i, x) * B(j, x);
    return internal_gradient(B, generalized_inverse(G), gx);
}

// Cartesian Hessian from the Hessian in the displacement directions and the internal gradient.
Matrix cartesian_hessian(const Molecule& mol, const SimpleInternals& si, const std::vector<Direction>& dirs,
                         const Matrix& HS, const std::vector<double>& gq) {
    const std::size_t nq = si.values.size(), ns = dirs.size(), n3 = 3 * mol.atoms.size();
    Matrix Hq(nq, nq);
    for (std::size_t a = 0; a < nq; ++a)
        for (std::size_t b = 0; b < nq; ++b)
            for (std::size_t k = 0; k < ns; ++k)
                for (std::size_t l = 0; l < ns; ++l) Hq(a, b) += dirs[k].d[a] * HS(k, l) * dirs[l].d[b];
    Matrix H = internal_second_derivatives(mol, gq);
    for (std::size_t x = 0; x < n3; ++x)
        for (std::size_t y = 0; y < n3; ++y)
            for (std::size_t a = 0; a < nq; ++a)
                for (std::size_t b = 0; b < nq; ++b) H(x, y) += si.B[a][x] * Hq(a, b) * si.B[b][y];
    return H;
}

// Atomic polar tensor B' D dmu/dS from dipole derivatives along the directions.
std::vector<std::array<double, 3>> apt_from_directions(const SimpleInternals& si, const std::vector<Direction>& dirs,
                                                       const std::vector<std::array<double, 3>>& dmu) {
    const std::size_t n3 = si.B[0].size();
    std::vector<std::array<double, 3>> P(n3, {0.0, 0.0, 0.0});
    for (std::size_t x = 0; x < n3; ++x)
        for (std::size_t k = 0; k < dirs.size(); ++k) {
            double bd = 0.0;
            for (std::size_t a = 0; a < si.values.size(); ++a) bd += si.B[a][x] * dirs[k].d[a];
            for (std::size_t c = 0; c < 3; ++c) P[x][c] += bd * dmu[k][c];
        }
    return P;
}

Molecule displaced(const Molecule& mol, const SimpleInternals& si, const Direction& d, double h) {
    std::vector<double> q = si.values;
    for (std::size_t a = 0; a < q.size(); ++a) q[a] += h * d.d[a];
    return align_to(mol, geometry_from_internals(mol, q));
}

}  // namespace

Molecule align_to(const Molecule& ref, const Molecule& mv) {
    const std::size_t n = ref.atoms.size();
    std::vector<double> w(n);
    double W = 0.0;
    std::array<double, 3> ca{}, cb{};
    for (std::size_t i = 0; i < n; ++i) {
        w[i] = isotope_mass(ref.atoms[i].Z);
        W += w[i];
        for (std::size_t k = 0; k < 3; ++k) {
            ca[k] += w[i] * ref.atoms[i].position[k];
            cb[k] += w[i] * mv.atoms[i].position[k];
        }
    }
    for (std::size_t k = 0; k < 3; ++k) {
        ca[k] /= W;
        cb[k] /= W;
    }
    double S[3][3] = {};
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t a = 0; a < 3; ++a)
            for (std::size_t b = 0; b < 3; ++b)
                S[a][b] += w[i] * (mv.atoms[i].position[a] - cb[a]) * (ref.atoms[i].position[b] - ca[b]);
    Matrix N(4, 4);
    N(0, 0) = S[0][0] + S[1][1] + S[2][2];
    N(0, 1) = N(1, 0) = S[1][2] - S[2][1];
    N(0, 2) = N(2, 0) = S[2][0] - S[0][2];
    N(0, 3) = N(3, 0) = S[0][1] - S[1][0];
    N(1, 1) = S[0][0] - S[1][1] - S[2][2];
    N(1, 2) = N(2, 1) = S[0][1] + S[1][0];
    N(1, 3) = N(3, 1) = S[2][0] + S[0][2];
    N(2, 2) = -S[0][0] + S[1][1] - S[2][2];
    N(2, 3) = N(3, 2) = S[1][2] + S[2][1];
    N(3, 3) = -S[0][0] - S[1][1] + S[2][2];
    const EigenResult e = symmetric_eigen(N);
    const double q0 = e.vectors(0, 3), q1 = e.vectors(1, 3), q2 = e.vectors(2, 3), q3 = e.vectors(3, 3);
    const double R[3][3] = {{q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)},
                            {2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1)},
                            {2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3}};
    Molecule out = mv;
    for (std::size_t i = 0; i < n; ++i) {
        double p[3];
        for (std::size_t k = 0; k < 3; ++k) p[k] = mv.atoms[i].position[k] - cb[k];
        for (std::size_t a = 0; a < 3; ++a)
            out.atoms[i].position[a] = ca[a] + R[a][0] * p[0] + R[a][1] * p[1] + R[a][2] * p[2];
    }
    return out;
}

namespace {

// 29.0: the molecules whose Hessian from energies uses the general scheme of hessian_from_energies(): custom molecules
// of three or more atoms, four atoms, and linear H2O. Until 28.0 they had none. Diatomic molecules and bent H2O keep
// their scheme in (symmetry-adapted) internal coordinates.
bool general_energy_hessian(const Molecule& mol) {
    if (uses_cartesian_displacements(mol)) return true;
    const SimpleInternals si = simple_internals(mol);
    return si.values.size() == 6 || (si.values.size() == 3 && std::fabs(std::sin(si.values[2])) < 1.0e-6);
}

// 29.0: the Hessian, the gradient and the dipole derivatives from energies, along the m directions d_k orthogonal to the
// translations and rotations: E(+-k) and E(+k,+l), E(-k,-l),
//   H_kl = [E(+k,+l) + E(-k,-l) - E(+k) - E(-k) - E(+l) - E(-l) + 2 E(0)] / (2 h^2),
// and the same formula with an electric field F_c in place of the second displacement for d^2E / dF_c dq_k = -d mu_c / dq_k:
// m^2 + m + 1 energies and 6 m + 6 with a field. All are converged further than usual, because the differences are divided by
// h^2; the reference point too. The rows and columns of the translations and rotations follow from invariance (rigid_motions,
// exact also away from a stationary point).
void hessian_from_energies(HessianResult& r, const Molecule& mol, const BasisSet& basis, const std::string& method,
                           const ElectronicOptions& eo, const HessianOptions& ho, const DisplacementProgress& progress,
                           const Matrix& C0, const Matrix& Cb0) {
    const std::size_t n3 = 3 * mol.atoms.size();
    ElectronicOptions tight = eo;
    tight.scf_energy_tol = std::min(eo.scf_energy_tol, 1.0e-12);
    tight.scf_gradient_tol = std::min(eo.scf_gradient_tol, 1.0e-10);
    tight.cc_energy_tol = std::min(eo.cc_energy_tol, 1.0e-12);
    tight.cc_amplitude_tol = std::min(eo.cc_amplitude_tol, 1.0e-10);
    tight.fci_residual_tol = std::min(eo.fci_residual_tol, 1.0e-9);
    bool linear = false;
    const std::vector<std::vector<double>> dirs = vibrational_directions(mol, &linear);
    const std::size_t m = dirs.size();
    const NumericalHessianCost cost = numerical_hessian_cost(mol, false, ho.dipoles);
    const int total = cost.energies + cost.field_energies;
    int index = 0;
    const double h = ho.step, F = ho.field;
    // energy with the displacement sk h d_k + sl h d_l and the field sf F e_c (k, l, c < 0: none)
    auto energy = [&](int k, int sk, int l, int sl, int c, int sf) {
        Molecule at = mol;
        std::string what = k < 0 ? "reference point" : strprintf("Cartesian direction %d%s", k + 1, sk > 0 ? "+" : "-");
        for (std::size_t x = 0; x < n3; ++x) {
            double d = 0.0;
            if (k >= 0) d += sk * h * dirs[static_cast<std::size_t>(k)][x];
            if (l >= 0) d += sl * h * dirs[static_cast<std::size_t>(l)][x];
            at.atoms[x / 3].position[x % 3] += d;
        }
        if (l >= 0) what += strprintf(", %d%s", l + 1, sl > 0 ? "+" : "-");
        ElectronicOptions e = tight;
        if (c >= 0) {
            e.field = {0.0, 0.0, 0.0};
            e.field[static_cast<std::size_t>(c)] = sf * F;
            what += strprintf(", field %c%s", "xyz"[c], sf > 0 ? "+" : "-");
        }
        ++index;
        if (progress) progress(index, total, what);
        report_progress(JobStage::NumericalHessian, index, r.reference.point.energy, total);
        const SinglePoint p = run_single_point(at, basis_at_geometry(basis, at), method, e, &C0, ElectronicCallbacks(), &Cb0);
        if (!p.converged) throw std::runtime_error("a displaced calculation of the numerical Hessian did not converge");
        ++r.energy_evaluations;
        return p.energy;
    };
    const double E0 = energy(-1, 0, -1, 0, -1, 0);
    std::vector<double> plus(m), minus(m);
    Matrix block(m, m);
    std::vector<double> gradient(n3, 0.0);
    for (std::size_t k = 0; k < m; ++k) {
        plus[k] = energy(static_cast<int>(k), 1, -1, 0, -1, 0);
        minus[k] = energy(static_cast<int>(k), -1, -1, 0, -1, 0);
        block(k, k) = (plus[k] - 2.0 * E0 + minus[k]) / (h * h);
        for (std::size_t x = 0; x < n3; ++x) gradient[x] += (plus[k] - minus[k]) / (2.0 * h) * dirs[k][x];
    }
    for (std::size_t k = 0; k < m; ++k)
        for (std::size_t l = k + 1; l < m; ++l) {
            const int a = static_cast<int>(k), b = static_cast<int>(l);
            block(k, l) = block(l, k) = (energy(a, 1, b, 1, -1, 0) + energy(a, -1, b, -1, -1, 0) - plus[k] - minus[k] - plus[l] -
                                         minus[l] + 2.0 * E0) / (2.0 * h * h);
        }
    std::vector<std::array<double, 3>> dmu(m, {0.0, 0.0, 0.0});
    std::array<double, 3> dipole{0.0, 0.0, 0.0};
    if (ho.dipoles)
        for (std::size_t c = 0; c < 3; ++c) {
            const int cc = static_cast<int>(c);
            const double fp = energy(-1, 0, -1, 0, cc, 1), fm = energy(-1, 0, -1, 0, cc, -1);
            dipole[c] = -(fp - fm) / (2.0 * F);
            for (std::size_t k = 0; k < m; ++k) {
                const int a = static_cast<int>(k);
                dmu[k][c] = -(energy(a, 1, -1, 0, cc, 1) + energy(a, -1, -1, 0, cc, -1) - plus[k] - minus[k] - fp - fm + 2.0 * E0) / (2.0 * h * F);
            }
        }
    // H = D h D' + R (K' D) D' + D (D' K) R' + R (R' K) R' with D the directions, R the rigid motions, K = H R
    const RigidMotion rm = rigid_motions(mol, dipole, &gradient);
    r.hessian = Matrix(n3, n3);
    auto outer = [&](double f, const std::vector<double>& u, const std::vector<double>& v) {
        for (std::size_t x = 0; x < n3; ++x)
            for (std::size_t y = 0; y < n3; ++y) r.hessian(x, y) += f * u[x] * v[y];
    };
    auto dot = [&](const std::vector<double>& u, const std::vector<double>& v) {
        double s = 0.0;
        for (std::size_t x = 0; x < n3; ++x) s += u[x] * v[x];
        return s;
    };
    for (std::size_t k = 0; k < m; ++k)
        for (std::size_t l = 0; l < m; ++l) outer(block(k, l), dirs[k], dirs[l]);
    for (std::size_t a = 0; a < rm.directions.size(); ++a) {
        for (std::size_t k = 0; k < m; ++k) {
            const double v = dot(dirs[k], rm.hessian_times[a]);
            outer(v, dirs[k], rm.directions[a]);
            outer(v, rm.directions[a], dirs[k]);
        }
        for (std::size_t b = 0; b < rm.directions.size(); ++b)
            outer(0.5 * (dot(rm.directions[b], rm.hessian_times[a]) + dot(rm.directions[a], rm.hessian_times[b])), rm.directions[a], rm.directions[b]);
    }
    r.has_dipole_derivatives = ho.dipoles;
    if (ho.dipoles) {
        if (!r.has_dipole) r.dipole = dipole;  // of the energies, where the gradient has none
        r.has_dipole = true;
        r.dipole_derivatives.assign(n3, {0.0, 0.0, 0.0});
        for (std::size_t x = 0; x < n3; ++x)
            for (std::size_t c = 0; c < 3; ++c) {
                for (std::size_t k = 0; k < m; ++k) r.dipole_derivatives[x][c] += dirs[k][x] * dmu[k][c];
                for (std::size_t a = 0; a < rm.directions.size(); ++a)
                    r.dipole_derivatives[x][c] += rm.directions[a][x] * rm.dipole_derivatives[a][c];
            }
        r.dipole_description = strprintf("second differences of energies with electric fields (%.0e a.u.)", F);
    }
    r.description = strprintf("numerical (second differences of %s energies along %zu Cartesian directions orthogonal to the "
                              "translations and rotations%s, %d energies%s, step %.4f bohr)",
                              method.c_str(), m, linear ? " (linear molecule)" : "", cost.energies,
                              cost.field_energies ? strprintf(" + %d with electric fields for the dipoles", cost.field_energies).c_str() : "", h);
}

}  // namespace

NumericalHessianCost numerical_hessian_cost(const Molecule& mol, bool analytic_gradients, bool dipoles) {
    NumericalHessianCost c;
    if (mol.atoms.size() < 2) return c;  // 29.0: an atom has none; the job is refused with the usual message
    if (!analytic_gradients && general_energy_hessian(mol)) {
        // 29.0: hessian_from_energies()
        const int m = static_cast<int>(vibrational_directions(mol).size());
        c.energies = m * m + m + 1;
        if (dipoles) c.field_energies = 6 * m + 6;
        return c;
    }
    if (uses_cartesian_displacements(mol)) {
        // 9.0: custom molecules, Cartesian directions orthogonal to the translations and rotations
        c.gradients = static_cast<int>(2 * vibrational_directions(mol).size());
        return c;
    }
    const SimpleInternals si = simple_internals(mol);
    if (analytic_gradients && si.values.size() == 3 && std::fabs(std::sin(si.values[2])) < 1.0e-6) {
        c.gradients = static_cast<int>(6 * mol.atoms.size());  // linear H2O: every Cartesian coordinate, + and -
        return c;
    }
    const auto dirs = directions(mol, si);
    for (const auto& d : dirs) c.coordinates.push_back(d.name);
    const std::size_t n = dirs.size();
    if (analytic_gradients) {
        c.gradients = static_cast<int>(2 * n);
        return c;
    }
    if (n == 1) {
        c.energies = 2;
        const bool polar = mol.atoms[0].Z != mol.atoms[1].Z;
        if (dipoles && polar) c.field_energies = 4;
    } else if (is_c2v(dirs)) {
        c.energies = 4 + 4 + 1;  // S1 +-, S2 +-, (S1, S2) mixed 4, S3 + (S3 - by symmetry)
        if (dipoles) c.field_energies = 4 + 4 + 2;
    } else {
        c.energies = 6 + 12;
        if (dipoles) c.field_energies = 6 * 2 * 2;
    }
    return c;
}

bool analytic_hessian_method(const std::string& m, const std::string& reference) {
    if (m == "RHF") return true;
    // 15.0: the spin-orbital engine's methods and Full-CI on UHF and ROHF references (open_shell_correlated.h)
    if (!(reference.empty() || reference == "RHF")) return uses_so_engine(m, reference) || m == "FCI";
    // 29.0: closed-shell CCSDT and CCSDTQ too (lagrangian_method, by the string-based code)
    return m == "FCI" || m == "CCSD" || m == "CCSD(T)" || lagrangian_method(m, "RHF");
}

double lagrangian_hessian_bytes(double method_bytes, double amplitudes, bool closed, int nmo, int nbasis, int natoms) {
    if (!closed) return open_shell_hessian_bytes(method_bytes, amplitudes, nmo, nbasis, natoms);
    const double n = nmo, N = nbasis;
    const double np = n * (n + 1) / 2.0, NP = N * (N + 1) / 2.0;
    const double packed = np * (np + 1) / 2.0;
    const double mr = std::max(0, 3 * natoms - 6) + 3.0;
    // the method's graph and multipliers, the amplitude responses and pair terms, densities
    return method_bytes + 8.0 * mr * amplitudes * 2.0 + 8.0 * (4.0 * np * np + (mr + 4.0) * packed + NP * (NP + 1) / 2.0) +
           orbital_response_bytes(static_cast<std::size_t>(nmo), static_cast<std::size_t>(nbasis), natoms);
}

double analytic_hessian_mb(const std::string& m, const std::string& reference, int n_alpha, int n_beta, int nmo, int nbasis,
                           int natoms, double limit_mb) {
    if (lagrangian_method(m, reference))
        return choose_method_code(m, reference, n_alpha, n_beta, nmo, nbasis, natoms, 2, limit_mb).memory_mb;
    return analytic_hessian_bytes(m, reference, n_alpha, n_beta, nmo, nbasis, natoms) / 1048576.0;
}

double analytic_hessian_bytes(const std::string& m, int nocc, int nmo, int nbasis, int natoms) {
    if (m == "RHF" || !analytic_hessian_method(m)) return 0.0;
    if (lagrangian_method(m, "RHF")) return analytic_hessian_mb(m, "RHF", nocc, nocc, nmo, nbasis, natoms, 1.0e300) * 1048576.0;
    const double n = nmo, N = nbasis, o = nocc, v = nmo - nocc;
    const double np = n * (n + 1) / 2.0, NP = N * (N + 1) / 2.0;
    const double packed = np * (np + 1) / 2.0;   // a two-particle density or derivative integral (MO)
    const double mr = std::max(0, 3 * natoms - 6) + 3.0;  // responses: internal directions and fields
    double d = 0.0;
    d += 4.0 * np * np;                          // MO integrals, perturbed Hamiltonians (full squares)
    d += (mr + 6.0) * packed;                    // density responses and difference-formula terms
    d += NP * (NP + 1) / 2.0;                    // AO back-transformed two-particle density
    double b = 8.0 * d + orbital_response_bytes(static_cast<std::size_t>(nmo), static_cast<std::size_t>(nbasis), natoms);
    if (m == "FCI") {
        double det = 1.0;  // binomial(n, o)^2 determinants
        for (int k = 0; k < nocc; ++k) det *= (n - k) / (k + 1.0);
        det *= det;
        b += 8.0 * (mr + 6.0) * det + fci_density_bytes(nmo, nocc);
    } else {
        b += 8.0 * (40.0 + mr) * o * o * v * v + 8.0 * 2.0 * (v * (v + 1) / 2.0) * (v * (v + 1) / 2.0);
        b += ccsd_density_bytes(nocc, nmo - nocc, m == "CCSD(T)");
    }
    return b;
}

double analytic_hessian_bytes(const std::string& m, const std::string& reference, int n_alpha, int n_beta, int nmo,
                              int nbasis, int natoms) {
    if (reference.empty() || reference == "RHF") return analytic_hessian_bytes(m, n_alpha, nmo, nbasis, natoms);
    if (m == "RHF" || !analytic_hessian_method(m, reference)) return 0.0;  // "RHF": the SCF of this reference
    if (m == "FCI") return open_shell_fci_hessian_bytes(n_alpha, n_beta, nmo, nbasis, natoms);
    return analytic_hessian_mb(m, reference, n_alpha, n_beta, nmo, nbasis, natoms, 1.0e300) * 1048576.0;
}

namespace {

// 29.0: the amplitudes of the reference point, in the code that computes the Hessian: the gradient may have used the
// other one (the Hessian needs more memory).
SOResult amplitudes_of(const SOResult& point, MethodCode code, const std::string& method, const SpatialHamiltonian& H,
                       const std::string& reference, const SOOptions& options) {
    const bool same = code == MethodCode::Strings ? point.strings != nullptr : point.state != nullptr;
    return same ? point : run_lagrangian_method(code, method, H, reference, options);
}

// Full-CI for the Hessian
FCIOptions vector_options(const ElectronicOptions& eo) {
    FCIOptions fo;
    fo.threads = eo.threads;
    fo.memory_limit_mb = eo.fci_memory_mb;
    fo.residual_tol = std::min(eo.fci_residual_tol, 1.0e-9);
    fo.energy_tol = 1.0e-12;
    fo.max_iter = 200;
    return fo;
}

std::string code_text(MethodCode code) {
    return code == MethodCode::Strings ? "exactly differentiated Lagrangian of the string-based code"
                                       : "automatically differentiated Lagrangian of the spin-orbital engine";
}

}  // namespace

HessianResult run_hessian(const Molecule& mol, const BasisSet& basis, const std::string& method,
                          const ElectronicOptions& eo, const HessianOptions& ho, const ElectronicCallbacks& cb,
                          const Matrix* guess, const DisplacementProgress& shown, const Matrix* guess_b) {
    const auto t0 = Clock::now();
    HessianResult r;
    const std::size_t n3 = 3 * mol.atoms.size();
    r.reference = ho.reference ? *ho.reference : run_gradient(mol, basis, method, eo, guess, cb, false, guess_b);
    const GradientResult& ref = r.reference;
    if (!ref.point.converged) throw std::runtime_error("the calculation at the reference geometry did not converge");
    r.dipole = ref.dipole;
    r.has_dipole = ref.has_dipole;
    const Matrix C0 = ref.point.rhf.C;
    const Matrix Cb0 = ref.point.rhf.Cb;  // 28.0 (R-01): UHF beta orbitals (empty otherwise)

    // ---- analytic SCF (15.0: RHF, UHF, ROHF)
    const std::string& scf_ref = ref.point.rhf.reference;
    if (method == "RHF" && ref.point.rhf.removed_functions == 0 && !ho.force_numerical && !ho.from_energies) {
        report_progress(JobStage::Hessian, 1);
        const RHFHessianResult h = scf_hessian(mol, basis, ref.point.rhf, eo.threads, eo.memory_mb, 1.0e-9, cb.cphf);
        r.hessian = h.hessian;
        r.analytic = true;
        r.description = scf_ref == "RHF"
                            ? "analytic (second-derivative integrals, coupled-perturbed Hartree–Fock for all 3N coordinates)"
                            : "analytic (" + scf_ref + ": second-derivative integrals, coupled-perturbed " + scf_ref +
                                  " equations for all 3N coordinates)";
        r.has_dipole_derivatives = true;
        r.dipole_derivatives = h.dipole_derivatives;
        r.dipole_description = "analytic (CPHF response of the SCF density)";
        r.cphf_iterations = h.cphf_iterations;
        r.cphf_converged = h.cphf_converged;
        r.seconds = seconds_since(t0);
        return r;
    }
    // ---- 10.0: analytic Full-CI, CCSD and CCSD(T) Hessians
    std::string correlated_reason;
    // 29.0: the amplitudes of a method of lagrangian_method()
    const SOResult* amplitudes = ref.point.so ? &*ref.point.so : ref.amplitudes ? &*ref.amplitudes : nullptr;
    // ---- 15.0: analytic Hessians of the spin-orbital engine's methods (closed shells)
    if (scf_ref == "RHF" && lagrangian_method(method, "RHF") && !ho.force_numerical && !ho.from_energies) {
        const RHFResult& rhf = ref.point.rhf;
        const MethodChoice choice = choose_method_code(method, "RHF", rhf.n_occupied, rhf.n_occupied, rhf.n_mo, basis.n_functions,
                                                       static_cast<int>(mol.atoms.size()), 2, eo.fci_memory_mb);
        const double need = choice.memory_mb;
        if (!ref.analytic) correlated_reason = "the gradient at the geometry is numerical (" + ref.numerical_reason + ")";
        else if (rhf.removed_functions > 0) correlated_reason = "near-linear dependencies were removed";
        else if (mol.atoms.size() < 2) correlated_reason = "a single atom";
        else if (need > eo.fci_memory_mb)
            correlated_reason = strprintf("the analytic Hessian would need about %.1f GB (limit %.1f GB)", need / 1024.0,
                                       eo.fci_memory_mb / 1024.0);
        else if (!amplitudes || !(amplitudes->state || amplitudes->strings))
            correlated_reason = "the amplitudes at the geometry are not available";
        if (correlated_reason.empty()) {
            report_progress(JobStage::Hessian, 1);
            const MOIntegrals mo = transform_to_mo(basis, rhf.H, rhf.C, eo.threads);
            SOOptions so;
            so.threads = eo.threads;
            so.max_iter = eo.cc_max_iter;
            so.amplitude_tol = std::min(eo.cc_amplitude_tol, ho.response_tol);
            so.energy_tol = eo.cc_energy_tol;
            so.memory_mb = eo.fci_memory_mb;
            SOResult res = amplitudes_of(*amplitudes, choice.code, method,
                                         closed_shell_hamiltonian(mo, rhf.n_occupied, rhf.nuclear_repulsion), "RHF", so);
            const CorrelatedHessianResult ch = so_closed_shell_hessian(mol, basis, rhf, mo, res, so, eo.threads,
                                                                       eo.memory_mb, ho.dipoles);
            if (!(ch.method_converged && ch.cphf_converged && ch.zvector_converged))
                correlated_reason = "the response equations of the analytic Hessian did not converge";
            else {
                const std::size_t m = ch.perturbations;
                r.hessian = ch.hessian;
                r.analytic = true;
                r.description = strprintf("analytic (%s: amplitude responses along %zu internal direction%s from the "
                                       "%s (2n+2 rule), "
                                       "CPHF orbital response of all %zu coordinates, Z-vector; translations and "
                                       "rotations by invariance)",
                                       method.c_str(), m, m == 1 ? "" : "s", code_text(choice.code).c_str(), n3);
                r.has_dipole_derivatives = ho.dipoles && ch.has_dipole_derivatives;
                if (r.has_dipole_derivatives) {
                    r.dipole_derivatives = ch.dipole_derivatives;
                    r.dipole_description = "analytic (electric-field perturbations: CPHF and amplitude responses)";
                }
                r.cphf_iterations = ch.cphf_iterations;
                r.cphf_converged = ch.cphf_converged;
                r.seconds = seconds_since(t0);
                return r;
            }
        }
    }
    // ---- 15.0: analytic Hessians of the spin-orbital engine's methods on UHF and ROHF references
    if (scf_ref != "RHF" && uses_so_engine(method, scf_ref) && !ho.force_numerical && !ho.from_energies) {
        const RHFResult& scf = ref.point.rhf;
        const bool uhf = scf_ref == "UHF";
        const std::string label = (uhf ? "U" : "RO") + method;
        const MethodChoice choice = choose_method_code(method, scf_ref, scf.n_alpha, scf.n_beta, scf.n_mo, basis.n_functions,
                                                       static_cast<int>(mol.atoms.size()), 2, eo.fci_memory_mb);
        const double need = choice.memory_mb;
        if (!ref.analytic) correlated_reason = "the gradient at the geometry is numerical (" + ref.numerical_reason + ")";
        else if (scf.removed_functions > 0) correlated_reason = "near-linear dependencies were removed";
        else if (mol.atoms.size() < 2) correlated_reason = "a single atom";
        else if (need > eo.fci_memory_mb)
            correlated_reason = strprintf("the analytic Hessian would need about %.1f GB (limit %.1f GB)", need / 1024.0,
                                       eo.fci_memory_mb / 1024.0);
        else if (!amplitudes || !(amplitudes->state || amplitudes->strings))
            correlated_reason = "the amplitudes at the geometry are not available";
        if (correlated_reason.empty()) {
            report_progress(JobStage::Hessian, 1);
            report_progress(JobStage::Transformation);
            const MOIntegrals aa = transform_to_mo(basis, scf.H, scf.C, eo.threads);
            MOIntegrals bb, ab;
            if (uhf) {
                bb = transform_to_mo(basis, scf.H, scf.Cb, eo.threads);
                ab = transform_to_mo_mixed(basis, scf.C, scf.Cb, eo.threads);
            }
            SOOptions so;
            so.threads = eo.threads;
            so.max_iter = eo.cc_max_iter;
            so.amplitude_tol = std::min(eo.cc_amplitude_tol, ho.response_tol);
            so.energy_tol = eo.cc_energy_tol;
            so.memory_mb = eo.fci_memory_mb;
            SpatialHamiltonian H;
            H.n[0] = H.n[1] = aa.n;
            H.nocc[0] = scf.n_alpha;
            H.nocc[1] = scf.n_beta;
            H.h[0] = aa.h;
            H.h[1] = uhf ? bb.h : aa.h;
            H.aa = &aa;
            H.bb = uhf ? &bb : &aa;
            H.ab = uhf ? &ab : &aa;
            H.nuclear_repulsion = scf.nuclear_repulsion;
            H.restricted = !uhf;
            SOResult res = amplitudes_of(*amplitudes, choice.code, method, H, scf_ref, so);
            const CorrelatedHessianResult ch = open_shell_correlated_hessian(
                mol, basis, scf, aa, uhf ? bb : aa, uhf ? ab : aa, res, so, eo.threads, eo.memory_mb, ho.dipoles);
            if (!(ch.method_converged && ch.cphf_converged && ch.zvector_converged))
                correlated_reason = "the response equations of the analytic Hessian did not converge";
            else {
                const std::size_t m = ch.perturbations;
                r.hessian = ch.hessian;
                r.analytic = true;
                r.description = strprintf("analytic (%s: amplitude responses along %zu internal direction%s from the "
                                       "%s (2n+2 rule), "
                                       "coupled-perturbed %s orbital responses, Z-vector; translations and rotations by "
                                       "invariance)",
                                       label.c_str(), m, m == 1 ? "" : "s", code_text(choice.code).c_str(), scf_ref.c_str());
                r.has_dipole_derivatives = ho.dipoles && ch.has_dipole_derivatives;
                if (r.has_dipole_derivatives) {
                    r.dipole_derivatives = ch.dipole_derivatives;
                    r.dipole_description = "analytic (electric-field perturbations: coupled-perturbed " + scf_ref +
                                           " and amplitude responses)";
                }
                r.cphf_iterations = ch.cphf_iterations;
                r.cphf_converged = ch.cphf_converged;
                r.seconds = seconds_since(t0);
                return r;
            }
        }
    }
    // ---- 15.0: analytic Full-CI Hessians on UHF and ROHF references (orbital-invariant energy: CI vector
    // responses in the space of the requested spin, no CPHF or Z-vector)
    if (scf_ref != "RHF" && method == "FCI" && !ho.force_numerical && !ho.from_energies) {
        const RHFResult& scf = ref.point.rhf;
        const double need = full_ci_hessian_bytes(fci_space(mol, basis, eo.full_ci), scf_ref, scf.n_alpha, scf.n_beta, scf.n_mo,
                                                  basis.n_functions, static_cast<int>(mol.atoms.size())) / 1048576.0;
        if (!ref.analytic) correlated_reason = "the gradient at the geometry is numerical (" + ref.numerical_reason + ")";
        else if (scf.removed_functions > 0) correlated_reason = "near-linear dependencies were removed";
        else if (mol.atoms.size() < 2) correlated_reason = "a single atom";
        else if (need > eo.fci_memory_mb)
            correlated_reason = strprintf("the analytic Hessian would need about %.1f GB (limit %.1f GB)", need / 1024.0,
                                       eo.fci_memory_mb / 1024.0);
        if (correlated_reason.empty()) {
            report_progress(JobStage::Hessian, 1);
            FullCI ci = run_full_ci(mol, basis, scf, eo.full_ci, vector_options(eo), {}, true, cb.fci);
            const FCIResultGeneral& f = ci.result;
            CorrelatedHessianResult ch;
            if (!f.converged) correlated_reason = "the Full-CI vector at the geometry did not converge";
            else {
                ch = full_ci_hessian(mol, basis, ci, eo.threads, eo.memory_mb, eo.fci_memory_mb, ho.dipoles);
                if (ch.degenerate && !ho.analytic_only) throw std::runtime_error("Hessian: " + degenerate_state_text(f, ch.higher) + (ch.higher ? "." : ", so there are no harmonic wavenumbers."));
                if (ch.degenerate) correlated_reason = degenerate_state_text(f, ch.higher);
                else if (!(ch.method_converged && ch.zvector_converged))
                    correlated_reason = "the response equations of the analytic Hessian did not converge";
            }
            if (correlated_reason.empty()) {
                const std::size_t m = ch.perturbations;
                r.hessian = ch.hessian;
                r.analytic = true;
                r.description = strprintf("analytic (Full-CI on %s orbitals: CI vector responses in the space of S = %.1f along "
                                       "%zu internal direction%s; the energy is invariant to the orbital rotations, so the "
                                       "orbitals follow the geometry by symmetric orthonormalisation without CPHF or "
                                       "Z-vector; translations and rotations by invariance)",
                                       scf_ref.c_str(), f.spin, m, m == 1 ? "" : "s");
                r.has_dipole_derivatives = ho.dipoles && ch.has_dipole_derivatives;
                if (r.has_dipole_derivatives) {
                    r.dipole_derivatives = ch.dipole_derivatives;
                    r.dipole_description = "analytic (electric-field perturbations: CI vector responses)";
                }
                r.cphf_iterations = 0;
                r.cphf_converged = true;
                r.seconds = seconds_since(t0);
                return r;
            }
        }
    }
    if ((method == "FCI" || method == "CCSD" || method == "CCSD(T)") && scf_ref == "RHF" && !ho.force_numerical &&
        !ho.from_energies) {
        const RHFResult& rhf = ref.point.rhf;
        const int nocc = rhf.n_occupied, nmo = static_cast<int>(rhf.C.cols()), nbf = static_cast<int>(rhf.C.rows());
        const int nat = static_cast<int>(mol.atoms.size());
        const double need = (method == "FCI" ? full_ci_hessian_bytes(fci_space(mol, basis, eo.full_ci), "RHF", nocc, nocc, nmo, nbf, nat)
                                             : analytic_hessian_bytes(method, nocc, nmo, nbf, nat)) / 1048576.0;
        if (!ref.analytic)
            correlated_reason = "the gradient at the geometry is numerical (" + ref.numerical_reason + ")";
        else if (rhf.removed_functions > 0)
            correlated_reason = strprintf("%d near-linear dependencies were removed; the analytic %s Hessian does not "
                                       "contain the rotation of the kept orbital space",
                                       rhf.removed_functions, method.c_str());
        else if (mol.atoms.size() < 2)
            correlated_reason = "a single atom";
        else if (need > eo.fci_memory_mb)
            correlated_reason = strprintf("the analytic Hessian would need about %.1f GB (limit %.1f GB)", need / 1024.0,
                                       eo.fci_memory_mb / 1024.0);
        if (correlated_reason.empty()) {
            report_progress(JobStage::Hessian, 1);
            CorrelatedHessianResult ch;
            std::string what;
            if (method == "FCI") {
                FullCI ci = run_full_ci(mol, basis, rhf, eo.full_ci, vector_options(eo), {}, true, cb.fci);
                if (!ci.result.converged) correlated_reason = "the Full-CI vector at the geometry did not converge";
                else ch = full_ci_hessian(mol, basis, ci, eo.threads, eo.memory_mb, eo.fci_memory_mb, ho.dipoles);
                if (ch.degenerate && !ho.analytic_only) throw std::runtime_error("Hessian: " + degenerate_state_text(ci.result, ch.higher) + (ch.higher ? "." : ", so there are no harmonic wavenumbers."));
                if (ch.degenerate) correlated_reason = degenerate_state_text(ci.result, ch.higher);
                what = "Full-CI vector";
            } else {
                report_progress(JobStage::Transformation);
                const MOIntegrals mo = transform_to_mo(basis, rhf.H, rhf.C, eo.threads);
                const bool triples = method == "CCSD(T)";
                std::vector<double> t1, t2, l1 = ref.l1, l2 = ref.l2;
                if (ref.point.cc && !ref.point.cc->t1.empty()) {
                    t1 = ref.point.cc->t1;
                    t2 = ref.point.cc->t2;
                }
                if (t1.empty() || l1.empty()) {
                    // amplitudes and multipliers again (e.g. a reference without them)
                    const CCIntegrals ints = cc_integrals_from_mo(mo, nocc);
                    auto ladder = make_mo_ladder(mo, nocc);
                    CCOptions co;
                    co.threads = eo.threads;
                    co.memory_limit_mb = eo.fci_memory_mb;
                    co.eri_memory_mb = eo.memory_mb;
                    co.max_iter = eo.cc_max_iter;
                    co.energy_tol = eo.cc_energy_tol;
                    co.amplitude_tol = eo.cc_amplitude_tol;
                    const CCResult cc = run_ccsd_closed_shell(ints, *ladder, rhf.total_energy, triples, co, cb.cc);
                    const CCDensityResult d = ccsd_densities(ints, *ladder, cc.t1, cc.t2, triples, co, cb.lambda);
                    if (!cc.converged || !d.lambda_converged) correlated_reason = "the amplitudes or multipliers did not converge";
                    t1 = cc.t1;
                    t2 = cc.t2;
                    l1 = d.l1;
                    l2 = d.l2;
                }
                if (correlated_reason.empty())
                    ch = ccsd_hessian(mol, basis, rhf, mo, t1, t2, l1, l2, triples, eo.threads, eo.memory_mb,
                                      ho.response_tol, ho.dipoles);
                what = "amplitude";
            }
            if (correlated_reason.empty() && !(ch.method_converged && ch.cphf_converged && ch.zvector_converged))
                correlated_reason = "the response equations of the analytic Hessian did not converge";
            if (correlated_reason.empty()) {
                const std::size_t m = ch.perturbations;
                r.hessian = ch.hessian;
                r.analytic = true;
                r.description = strprintf("analytic (%s responses along %zu internal direction%s, CPHF orbital response of "
                                       "all %zu coordinates, Z-vector; translations and rotations by invariance)",
                                       what.c_str(), m, m == 1 ? "" : "s", n3);
                r.has_dipole_derivatives = ho.dipoles && ch.has_dipole_derivatives;
                if (r.has_dipole_derivatives) {
                    r.dipole_derivatives = ch.dipole_derivatives;
                    r.dipole_description = "analytic (electric-field perturbations: CPHF and " + what + " responses)";
                }
                r.cphf_iterations = ch.cphf_iterations;
                r.cphf_converged = ch.cphf_converged;
                r.seconds = seconds_since(t0);
                return r;
            }
        }
    }

    if (ho.analytic_only) {
        r.numerical_reason = correlated_reason.empty() ? "no analytic Hessian for " + method : correlated_reason;
        r.seconds = seconds_since(t0);
        return r;
    }
    if (!correlated_reason.empty())
        r.numerical_reason = correlated_reason;
    else if (method == "RHF" && ref.point.rhf.removed_functions > 0)
        r.numerical_reason = strprintf("%d near-linear dependencies were removed; the analytic RHF Hessian does not contain "
                                    "the second-order rotation of the kept orbital space",
                                    ref.point.rhf.removed_functions);
    else if (ho.force_numerical || ho.from_energies)
        r.numerical_reason = "requested";
    else if (scf_ref != "RHF")
        r.numerical_reason = "no analytic Hessian of " + method + " on an open-shell (" + scf_ref +
                             ") reference in this version";
    else
        r.numerical_reason = "no analytic Hessian for " + method + " in this version";

    const double h = ho.step;
    ElectronicOptions eod = eo;
    // 29.0: the SCF at the displaced geometries
    SCFWatch watch(ref.point.rhf, "Numerical Hessian");
    eod.scf_keep_occupation = !ref.point.rhf.aufbau;
    eod.scf_watch = &watch;
    const DisplacementProgress progress = [&](int i, int n, const std::string& what) {
        watch.at(what);
        if (shown) shown(i, n, what);
    };
    if (method == "FCI")  // 29.0: a representation does not hold at displaced geometries (and in electric fields)
        eod.full_ci = settings_for_displacements(mol, basis, ref.point.rhf, eo.full_ci, vector_options(eo), ref.point.energy,
                                                 mol.atoms.size() == 2 && !((!ref.analytic || ho.from_energies) && general_energy_hessian(mol)));
    if (method == "FCI" && ref.point.fci && mol.atoms.size() > 2 && !abelian_group(mol).linear &&
        std::any_of(ref.point.fci->representations.begin(), ref.point.fci->representations.end(), [](const auto& p) { return p.degenerate; }))
        r.reference.point.warnings.push_back("The Full-CI state is degenerate. If a displacement splits the level (Jahn–Teller effect), the "
                                             "numerical Hessian has no meaning.");

    // ---- 29.0: from energies, where the scheme in internal coordinates below does not apply
    if ((!ref.analytic || ho.from_energies) && general_energy_hessian(mol)) {
        hessian_from_energies(r, mol, basis, method, eod, ho, progress, C0, Cb0);
        r.scf_warnings = watch.warnings();
        r.seconds = seconds_since(t0);
        return r;
    }

    // ---- 9.0, custom molecules: Cartesian directions orthogonal to the translations and rotations
    if (uses_cartesian_displacements(mol)) {
        bool linear = false;
        const std::vector<std::vector<double>> dirs = vibrational_directions(mol, &linear);
        const std::size_t m = dirs.size();
        std::vector<std::vector<double>> dg(m);
        std::vector<std::array<double, 3>> dmu(m, {0.0, 0.0, 0.0});
        int idx = 0;
        const int total = static_cast<int>(2 * m);
        for (std::size_t k = 0; k < m; ++k) {
            std::vector<double> gs[2];
            std::array<double, 3> mu[2];
            for (int s = 0; s < 2; ++s) {
                Molecule mm = mol;
                for (std::size_t x = 0; x < n3; ++x) mm.atoms[x / 3].position[x % 3] += (s == 0 ? h : -h) * dirs[k][x];
                ++idx;
                if (progress) progress(idx, total, strprintf("Cartesian direction %zu of %zu %s", k + 1, m, s == 0 ? "+" : "-"));
                report_progress(JobStage::NumericalHessian, idx, ref.point.energy, total);
                const GradientResult g = run_gradient(mm, basis_at_geometry(basis, mm), method, eod, &C0, ElectronicCallbacks(), false, &Cb0);
                if (!g.point.converged) throw std::runtime_error("a displaced calculation of the numerical Hessian did not converge");
                ++r.gradient_evaluations;
                gs[s] = g.gradient;
                mu[s] = g.dipole;
            }
            dg[k].assign(n3, 0.0);
            for (std::size_t x = 0; x < n3; ++x) dg[k][x] = (gs[0][x] - gs[1][x]) / (2.0 * h);
            for (std::size_t c = 0; c < 3; ++c) dmu[k][c] = (mu[0][c] - mu[1][c]) / (2.0 * h);
        }
        // H u for a complete orthonormal basis u: the measured columns H d_k, and for the
        // translations and rotations the columns fixed by invariance (zero; n x g from the
        // gradient at the reference, exact also away from a stationary point); H = sum_u (H u) u',
        // symmetrised
        const RigidMotion rm = rigid_motions(mol, ref.dipole, &ref.gradient);
        r.hessian = Matrix(n3, n3);
        auto add_outer = [&](const std::vector<double>& hu, const std::vector<double>& u) {
            for (std::size_t x = 0; x < n3; ++x)
                for (std::size_t y = 0; y < n3; ++y) r.hessian(x, y) += hu[x] * u[y];
        };
        for (std::size_t k = 0; k < m; ++k) add_outer(dg[k], dirs[k]);
        for (std::size_t k = 0; k < rm.directions.size(); ++k) add_outer(rm.hessian_times[k], rm.directions[k]);
        for (std::size_t x = 0; x < n3; ++x)
            for (std::size_t y = 0; y < x; ++y) r.hessian(x, y) = r.hessian(y, x) = 0.5 * (r.hessian(x, y) + r.hessian(y, x));
        r.has_dipole_derivatives = ref.has_dipole && ho.dipoles;
        if (r.has_dipole_derivatives) {
            // complete the atomic polar tensor with the translations and rotations
            r.dipole_derivatives.assign(n3, {0.0, 0.0, 0.0});
            for (std::size_t x = 0; x < n3; ++x)
                for (std::size_t c = 0; c < 3; ++c) {
                    double s = 0.0;
                    for (std::size_t k = 0; k < m; ++k) s += dirs[k][x] * dmu[k][c];
                    for (std::size_t k = 0; k < rm.directions.size(); ++k) s += rm.directions[k][x] * rm.dipole_derivatives[k][c];
                    r.dipole_derivatives[x][c] = s;
                }
            r.dipole_description = method == "RHF" ? "central differences of the SCF dipole moments of the gradients"
                                                   : "central differences of the relaxed dipole moments of the gradients";
        }
        r.description = strprintf("numerical (central differences of analytic gradients along %zu Cartesian directions "
                               "orthogonal to the translations and rotations%s, %d gradients, step %.4f bohr)",
                               m, linear ? " (linear molecule)" : "", r.gradient_evaluations, h);
        r.scf_warnings = watch.warnings();
        r.seconds = seconds_since(t0);
        return r;
    }

    const SimpleInternals si = simple_internals(mol);
    const bool linear3 = si.values.size() == 3 && std::fabs(std::sin(si.values[2])) < 1.0e-6;

    // ---- finite differences of analytic gradients
    if (ref.analytic && !ho.from_energies) {
        if (linear3) {
            // Cartesian displacements (the bend of a linear triatomic is degenerate)
            std::vector<std::vector<double>> gp(n3), gm(n3);
            std::vector<std::array<double, 3>> dp(n3), dm(n3);
            int idx = 0;
            for (std::size_t x = 0; x < n3; ++x) {
                for (int s : {1, -1}) {
                    Molecule m = mol;
                    m.atoms[x / 3].position[x % 3] += s * h;
                    ++idx;
                    if (progress) progress(idx, static_cast<int>(2 * n3), strprintf("Cartesian coordinate %zu %s", x + 1, s > 0 ? "+" : "-"));
                    report_progress(JobStage::NumericalHessian, idx, ref.point.energy, 2.0 * n3);
                    const GradientResult g = run_gradient(m, basis_at_geometry(basis, m), method, eod, &C0, ElectronicCallbacks(), false, &Cb0);
                    if (!g.point.converged) throw std::runtime_error("a displaced calculation of the numerical Hessian did not converge");  // 29.0
                    ++r.gradient_evaluations;
                    (s > 0 ? gp[x] : gm[x]) = g.gradient;
                    (s > 0 ? dp[x] : dm[x]) = g.dipole;
                }
            }
            r.hessian = Matrix(n3, n3);
            for (std::size_t x = 0; x < n3; ++x)
                for (std::size_t y = 0; y < n3; ++y) r.hessian(x, y) = (gp[x][y] - gm[x][y]) / (2.0 * h);
            for (std::size_t x = 0; x < n3; ++x)
                for (std::size_t y = 0; y < x; ++y) r.hessian(x, y) = r.hessian(y, x) = 0.5 * (r.hessian(x, y) + r.hessian(y, x));
            r.dipole_derivatives.assign(n3, {0.0, 0.0, 0.0});
            for (std::size_t x = 0; x < n3; ++x)
                for (std::size_t c = 0; c < 3; ++c) r.dipole_derivatives[x][c] = (dp[x][c] - dm[x][c]) / (2.0 * h);
            r.has_dipole_derivatives = ref.has_dipole;
            r.description = strprintf("numerical (central differences of analytic gradients, %d Cartesian displacements of "
                                   "%.4f bohr; the molecule is linear)",
                                   r.gradient_evaluations, h);
            r.dipole_description = "central differences of the relaxed dipole moments of the gradients";
            r.scf_warnings = watch.warnings();
            r.seconds = seconds_since(t0);
            return r;
        }
        const auto dirs = directions(mol, si);
        const std::size_t ns = dirs.size(), nq = si.values.size();
        for (const auto& d : dirs) r.coordinates.push_back(d.name);
        std::vector<std::vector<double>> dg(ns, std::vector<double>(nq, 0.0));
        std::vector<std::array<double, 3>> dmu(ns, {0.0, 0.0, 0.0});
        int idx = 0;
        const int total = static_cast<int>(2 * ns);
        for (std::size_t k = 0; k < ns; ++k) {
            std::vector<double> gq[2];
            std::array<double, 3> mu[2];
            for (int s = 0; s < 2; ++s) {
                const Molecule m = displaced(mol, si, dirs[k], s == 0 ? h : -h);
                ++idx;
                if (progress) progress(idx, total, dirs[k].name + (s == 0 ? " +" : " -"));
                report_progress(JobStage::NumericalHessian, idx, ref.point.energy, total);
                const GradientResult g = run_gradient(m, basis_at_geometry(basis, m), method, eod, &C0, ElectronicCallbacks(), false, &Cb0);
                if (!g.point.converged) throw std::runtime_error("a displaced calculation of the numerical Hessian did not converge");
                ++r.gradient_evaluations;
                gq[s] = simple_internal_gradient(m, g.gradient);
                mu[s] = g.dipole;
            }
            for (std::size_t a = 0; a < nq; ++a) dg[k][a] = (gq[0][a] - gq[1][a]) / (2.0 * h);
            for (std::size_t c = 0; c < 3; ++c) dmu[k][c] = (mu[0][c] - mu[1][c]) / (2.0 * h);
        }
        Matrix HS(ns, ns);
        for (std::size_t k = 0; k < ns; ++k)
            for (std::size_t l = 0; l < ns; ++l) {
                double s = 0.0;
                for (std::size_t a = 0; a < nq; ++a) s += dirs[l].d[a] * dg[k][a];
                HS(l, k) = s;
            }
        for (std::size_t k = 0; k < ns; ++k)
            for (std::size_t l = 0; l < k; ++l) HS(k, l) = HS(l, k) = 0.5 * (HS(k, l) + HS(l, k));
        const std::vector<double> gq0 = simple_internal_gradient(mol, ref.gradient);
        r.hessian = cartesian_hessian(mol, si, dirs, HS, gq0);
        r.has_dipole_derivatives = ref.has_dipole && ho.dipoles;
        if (r.has_dipole_derivatives) {
            r.dipole_derivatives = apt_from_directions(si, dirs, dmu);
            r.dipole_description = method == "RHF" ? "central differences of the SCF dipole moments of the gradients"
                                                   : "central differences of the relaxed dipole moments of the gradients";
        }
        r.description = strprintf("numerical (central differences of analytic gradients along %zu %sinternal coordinate%s, "
                               "%d gradients, step %.4f bohr / rad)",
                               ns, is_symmetry_adapted(dirs) ? "symmetry-adapted " : "", ns == 1 ? "" : "s", r.gradient_evaluations, h);
        r.scf_warnings = watch.warnings();
        r.seconds = seconds_since(t0);
        return r;
    }

    // ---- finite differences of energies: diatomic molecules and bent H2O
    const auto dirs = directions(mol, si);
    const std::size_t ns = dirs.size(), nq = si.values.size();
    for (const auto& d : dirs) r.coordinates.push_back(d.name);
    const bool c2v = is_c2v(dirs);
    const double E0 = ref.point.energy;
    const NumericalHessianCost cost = numerical_hessian_cost(mol, false, ho.dipoles);
    const int total = cost.energies + cost.field_energies;
    int idx = 0, field_energies = 0;
    auto energy = [&](const Molecule& m, const std::string& what, const std::array<double, 3>& field) {
        ++idx;
        if (progress) progress(idx, total, what);
        report_progress(JobStage::NumericalHessian, idx, E0, total);
        ElectronicOptions e2 = eod;
        e2.field = field;
        const SinglePoint p = run_single_point(m, basis_at_geometry(basis, m), method, e2, &C0, ElectronicCallbacks(), &Cb0);
        if (!p.converged) throw std::runtime_error("a displaced calculation of the numerical Hessian did not converge");
        ++r.energy_evaluations;
        if (field[0] != 0.0 || field[1] != 0.0 || field[2] != 0.0) ++field_energies;
        return p.energy;
    };
    // molecular axes for the finite-field dipoles: e_z along the bond (diatomic) or the C2 axis,
    // e_x in the plane
    std::array<double, 3> ez{}, ex{};
    {
        double b1[3], b2[3] = {0, 0, 0};
        for (std::size_t k = 0; k < 3; ++k) b1[k] = mol.atoms[1].position[k] - mol.atoms[0].position[k];
        const double n1 = std::sqrt(b1[0] * b1[0] + b1[1] * b1[1] + b1[2] * b1[2]);
        for (double& v : b1) v /= n1;
        if (mol.atoms.size() == 2) {
            ez = {b1[0], b1[1], b1[2]};
        } else {
            for (std::size_t k = 0; k < 3; ++k) b2[k] = mol.atoms[2].position[k] - mol.atoms[0].position[k];
            const double n2 = std::sqrt(b2[0] * b2[0] + b2[1] * b2[1] + b2[2] * b2[2]);
            for (double& v : b2) v /= n2;
            double s[3] = {b1[0] + b2[0], b1[1] + b2[1], b1[2] + b2[2]}, d[3] = {b1[0] - b2[0], b1[1] - b2[1], b1[2] - b2[2]};
            const double ns_ = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]),
                         nd_ = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            ez = {s[0] / ns_, s[1] / ns_, s[2] / ns_};
            ex = {d[0] / nd_, d[1] / nd_, d[2] / nd_};
        }
    }
    const double F = ho.field;
    auto dipole_along = [&](const Molecule& m, const std::array<double, 3>& e, const std::string& what) {
        const std::array<double, 3> fp{F * e[0], F * e[1], F * e[2]}, fm{-F * e[0], -F * e[1], -F * e[2]};
        const double ep = energy(m, what + ", field +", fp), em = energy(m, what + ", field -", fm);
        return -(ep - em) / (2.0 * F);
    };
    const bool polar = mol.atoms.size() == 3 || mol.atoms[0].Z != mol.atoms[1].Z;
    const bool want_mu = ho.dipoles && polar;
    Matrix HS(ns, ns);
    std::vector<double> gS(ns, 0.0);
    std::vector<std::array<double, 3>> dmu(ns, {0.0, 0.0, 0.0});
    std::vector<double> Ep(ns), Em(ns);
    for (std::size_t k = 0; k < ns; ++k) {
        const Molecule mp = displaced(mol, si, dirs[k], h);
        Ep[k] = energy(mp, dirs[k].name + " +", {0.0, 0.0, 0.0});
        Molecule mm;
        if (c2v && dirs[k].antisymmetric) {
            Em[k] = Ep[k];  // E(-S3) = E(+S3) by symmetry
        } else {
            mm = displaced(mol, si, dirs[k], -h);
            Em[k] = energy(mm, dirs[k].name + " -", {0.0, 0.0, 0.0});
        }
        HS(k, k) = (Ep[k] - 2.0 * E0 + Em[k]) / (h * h);
        gS[k] = (Ep[k] - Em[k]) / (2.0 * h);
        if (want_mu) {
            if (mol.atoms.size() == 2) {
                const double up = dipole_along(mp, ez, dirs[k].name + " +"), um = dipole_along(mm, ez, dirs[k].name + " -");
                for (std::size_t c = 0; c < 3; ++c) dmu[k][c] = (up - um) / (2.0 * h) * ez[c];
            } else if (c2v && dirs[k].antisymmetric) {
                const double up = dipole_along(mp, ex, dirs[k].name + " +");  // mu_x(-S3) = -mu_x(+S3)
                for (std::size_t c = 0; c < 3; ++c) dmu[k][c] = up / h * ex[c];
            } else if (c2v) {
                const double up = dipole_along(mp, ez, dirs[k].name + " +"), um = dipole_along(mm, ez, dirs[k].name + " -");
                for (std::size_t c = 0; c < 3; ++c) dmu[k][c] = (up - um) / (2.0 * h) * ez[c];
            } else {
                for (const auto& e : {ez, ex}) {
                    const double up = dipole_along(mp, e, dirs[k].name + " +"), um = dipole_along(mm, e, dirs[k].name + " -");
                    for (std::size_t c = 0; c < 3; ++c) dmu[k][c] += (up - um) / (2.0 * h) * e[c];
                }
            }
        }
    }
    for (std::size_t k = 0; k < ns; ++k)
        for (std::size_t l = k + 1; l < ns; ++l) {
            if (c2v && (dirs[k].antisymmetric || dirs[l].antisymmetric)) continue;  // A1 x B2 vanish
            std::vector<double> q = si.values;
            auto at = [&](double sk, double sl, const char* tag) {
                std::vector<double> qq = q;
                for (std::size_t a = 0; a < nq; ++a) qq[a] += sk * h * dirs[k].d[a] + sl * h * dirs[l].d[a];
                return energy(align_to(mol, geometry_from_internals(mol, qq)),
                              dirs[k].name.substr(0, 2) + "," + dirs[l].name.substr(0, 2) + " " + tag, {0.0, 0.0, 0.0});
            };
            const double epp = at(1, 1, "++"), epm = at(1, -1, "+-"), emp = at(-1, 1, "-+"), emm = at(-1, -1, "--");
            HS(k, l) = HS(l, k) = (epp - epm - emp + emm) / (4.0 * h * h);
        }
    std::vector<double> gq(nq, 0.0);
    for (std::size_t k = 0; k < ns; ++k)
        for (std::size_t a = 0; a < nq; ++a) gq[a] += gS[k] * dirs[k].d[a];
    r.hessian = cartesian_hessian(mol, si, dirs, HS, gq);
    r.has_dipole_derivatives = ho.dipoles;
    if (ho.dipoles) {
        r.dipole_derivatives = apt_from_directions(si, dirs, dmu);
        r.dipole_description = polar ? strprintf("central differences of finite-field dipole moments (field %.0e a.u.)", F)
                                     : "zero by symmetry (homonuclear diatomic)";
    }
    r.description = strprintf("numerical (central differences of %s energies along %zu %sinternal coordinate%s, %d energies%s, "
                           "step %.4f bohr / rad)",
                           method.c_str(), ns, c2v ? "symmetry-adapted " : "", ns == 1 ? "" : "s",
                           r.energy_evaluations - field_energies,
                           field_energies ? strprintf(" + %d finite-field energies for the dipoles", field_energies).c_str() : "",
                           h);
    r.scf_warnings = watch.warnings();
    r.seconds = seconds_since(t0);
    return r;
}

}  // namespace psilab
