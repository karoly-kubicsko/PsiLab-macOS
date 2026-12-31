#include "psilab/full_ci.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <memory>
#include <numeric>
#include <stdexcept>

#include "psilab/ci_davidson.h"
#include "psilab/gto_derivatives.h"
#include "psilab/helpers.h"
#include "psilab/hessian.h"
#include "psilab/job.h"
#include "psilab/jobs.h"
#include "psilab/open_shell_correlated.h"
#include "psilab/optimizer.h"
#include "psilab/parallel.h"

namespace psilab {

namespace {

Matrix product(const Matrix& A, bool ta, const Matrix& B, bool tb) {
    const std::size_t m = ta ? A.cols() : A.rows(), k = ta ? A.rows() : A.cols(), n = tb ? B.rows() : B.cols();
    Matrix C(m, n);
    gemm(ta, tb, m, n, k, 1.0, A.data(), A.cols(), B.data(), B.cols(), 0.0, C.data(), n, 1);
    return C;
}

const Axis3* field_of(const std::array<double, 3>& field) {
    return field[0] != 0.0 || field[1] != 0.0 || field[2] != 0.0 ? &field : nullptr;
}

AbelianGroup group_at(const Molecule& mol, const FCISettings& s, const Axis3* field) {
    if (!s.group) return abelian_group(mol, kApproximateSymmetry, field);
    AbelianGroup g = same_group(*s.group, mol, kApproximateSymmetry);
    if (g.name.empty())
        throw std::runtime_error("Full-CI: the geometry has lost the symmetry " + s.group->name + " that the calculation started with");
    return field ? subgroup(g, mol, kApproximateSymmetry, field) : g;
}

int chosen_irrep(const AbelianGroup& g, const std::string& name, const AbelianGroup& whole) {
    const int i = g.index(name);
    if (i < 0) {
        const std::string scan = whole.order() > g.order()
                                     ? "of the group " + g.name + " that all points of the scan have (the molecule at its start: " + whole.name + ")"
                                     : "of the molecule's Abelian point group";
        throw std::runtime_error("fci_irrep = " + name + " is not an irreducible representation " + scan + ". " + list_irreps(g) +
                                 ", or auto for the lowest state of all" +
                                 strprintf(" (atoms up to %.0e bohr from symmetric positions are accepted)", kApproximateSymmetry));
    }
    return i;
}

}  // namespace

std::string canonical_fci_algorithm(const std::string& text) {
    std::string t;
    for (char c : text)
        if (!std::isspace(static_cast<unsigned char>(c))) t += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (t.empty() || t == "csf" || t == "csfs") return "csf";
    if (t == "determinants" || t == "determinant" || t == "det") return "determinants";
    return "";
}

std::string canonical_fci_irrep(const std::string& text) {
    std::string t, lower;
    for (char c : text)
        if (!std::isspace(static_cast<unsigned char>(c))) {
            t += c;
            lower += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
        }
    return lower.empty() || lower == "auto" ? "auto" : t;
}

std::string list_irreps(const AbelianGroup& g) {
    std::string s = g.name + ": ";
    for (std::size_t i = 0; i < g.irreps.size(); ++i) s += (i ? ", " : "") + g.irreps[i];
    return s;
}

std::string fci_choices_text(const std::string& group, const std::vector<std::string>& irreps) {
    std::string s = "representations of " + group + " to choose from (fci_irrep): ";
    for (std::size_t i = 0; i < irreps.size(); ++i) s += (i ? ", " : "") + irreps[i];
    return s;
}

Molecule symmetric_geometry(const Molecule& mol, const FCISettings& s, double* shift) {
    if (shift) *shift = 0.0;
    if (s.determinants() && !s.chosen()) return mol;
    if (!s.chosen() && !s.group) return mol;
    return symmetrised(mol, group_at(mol, s, nullptr), shift);
}

void fix_group(FCISettings& s, const Molecule& mol, const std::string& scan_coordinate, bool kept) {
    AbelianGroup g = abelian_group(mol);
    ScanCoordinate sc;
    if (!scan_coordinate.empty() && parse_scan_coordinate(scan_coordinate, static_cast<int>(mol.atoms.size()), &sc).empty()) {
        // the symmetry of a geometry with another value of the coordinate, as far as the first geometry has it too
        const double value = internal_value(mol, sc.coordinate), step = sc.coordinate.type == InternalType::Stretch ? 0.05 : 0.1;
        CoordinateConstraint changed;
        changed.coordinate = sc.coordinate;
        changed.target = sc.coordinate.type == InternalType::Bend ? value - step : value + step;
        const Molecule other = apply_constraints(mol, {changed});
        AbelianGroup common;
        common.name = "";
        if (std::fabs(wrap_angle(internal_value(other, sc.coordinate) - changed.target)) < 1.0e-6) common = same_group(abelian_group(other), mol, kApproximateSymmetry);
        if (common.name.empty() || kept) {
            // the operations of the first geometry that map the coordinate onto itself
            const std::vector<int>& atoms = sc.coordinate.atoms;
            std::vector<std::size_t> same;
            for (std::size_t k = 0; k < g.operations.size(); ++k) {
                const AbelianOperation& op = g.operations[k];
                std::vector<int> image, reversed(atoms.rbegin(), atoms.rend());
                for (int a : atoms) image.push_back(op.permutation[static_cast<std::size_t>(a)]);
                if (image != atoms && image != reversed) continue;
                // a reflection or inversion changes the sign of a dihedral angle
                const bool improper = ((op.flips & 1) + (op.flips >> 1 & 1) + (op.flips >> 2 & 1)) % 2 != 0;
                if (sc.coordinate.type == InternalType::Dihedral && improper) continue;
                same.push_back(k);
            }
            if (common.name.empty() || static_cast<int>(same.size()) > common.order()) common = subgroup(g, mol, same);
        }
        g = common;
    }
    s.group = std::make_shared<const AbelianGroup>(std::move(g));
}

Molecule symmetric_step(const Molecule& from, const Molecule& to, const FCISettings& s) {
    if (s.determinants() && !s.chosen()) return to;
    if (!s.group) return symmetrised(to, abelian_group(to, 1.0e-6));
    // the totally symmetric part of the displacement: steps in internal coordinates need not have the symmetry of the group
    const AbelianGroup g = group_at(from, s, nullptr);
    std::vector<double> d;
    for (std::size_t a = 0; a < from.atoms.size(); ++a)
        for (std::size_t k = 0; k < 3; ++k) d.push_back(to.atoms[a].position[k] - from.atoms[a].position[k]);
    symmetrise_gradient(g, d);
    Molecule m = from;
    for (std::size_t a = 0; a < from.atoms.size(); ++a)
        for (std::size_t k = 0; k < 3; ++k) m.atoms[a].position[k] += d[3 * a + k];
    return symmetrised(m, group_at(m, s, nullptr));
}

FCISpace fci_space(const Molecule& mol, const BasisSet& basis, const FCISettings& s, const std::array<double, 3>& field) {
    FCISpace r;
    r.determinants = s.determinants();
    if (r.determinants && !s.chosen()) {
        r.group = r.exact = AbelianGroup();
        r.group.irreps = r.exact.irreps = {"A"};
        r.functions = {basis.n_functions};
        return r;
    }
    const Axis3* f = field_of(field);
    r.group = group_at(mol, s, f);
    r.exact = subgroup(r.group, mol, kExactSymmetry, f);
    if (s.chosen()) {
        r.irrep = chosen_irrep(r.group, s.irrep, s.group ? abelian_group(mol) : r.group);
        if (r.exact.order() < r.group.order())
            throw std::runtime_error("Full-CI: with a chosen representation the geometry must have the exact symmetry " + r.group.name);
    }
    r.functions = functions_per_irrep(r.exact, mol, basis);
    return r;
}

FCISpace displaced_fci_space(const Molecule& mol, const BasisSet& basis, const FCISettings& settings, int na, int nb) {
    if (settings.determinants() || mol.atoms.size() == 2) return fci_space(mol, basis, settings);
    FCISettings lowest = settings;
    lowest.irrep = "auto";
    lowest.group = nullptr;
    FCISpace largest = fci_space(mol, basis, lowest);
    auto size = [&](const FCISpace& s) {
        const std::vector<double> d = csf_counts(s.functions, na, nb).determinants;
        return *std::max_element(d.begin(), d.end());
    };
    double most = size(largest);
    for (const std::vector<double>& d : vibrational_directions(mol)) {
        Molecule m = mol;
        for (std::size_t x = 0; x < d.size(); ++x) m.atoms[x / 3].position[x % 3] += 0.005 * d[x];
        FCISpace s = fci_space(m, basis_at_geometry(basis, m), lowest);
        if (const double n = size(s); n > most) {
            most = n;
            largest = std::move(s);
        }
    }
    return largest;
}

FCISize estimate_full_ci(const FCISpace& s, int n_basis, int na, int nb, int threads, double memory_limit_mb, double pass) {
    if (s.determinants) {
        FCISize r = estimate_fci(n_basis, n_basis, na, nb, threads, memory_limit_mb, pass);
        if (r.feasible && s.irrep >= 0 && !(csf_counts(s.functions, na, nb).csfs[static_cast<std::size_t>(s.irrep)] > 0.0)) {
            r.feasible = false;
            r.reason = no_state_text(s.exact.irreps[static_cast<std::size_t>(s.irrep)], na, nb);
        }
        return r;
    }
    FCISize r = estimate_csf(s.functions, s.exact.irreps, n_basis, na, nb, threads, memory_limit_mb, pass, s.irrep);
    r.group = s.exact.name;
    if (!r.feasible && s.exact.order() < s.group.order()) {
        r.reason += strprintf(" The geometry is symmetric (%s) only within %.0e bohr; more decimals, or fci_irrep = one of its "
                              "representations, make the space smaller.", list_irreps(s.group).c_str(), s.group.deviation());
    }
    return r;
}

double full_ci_gradient_bytes(const FCISpace& s, const std::string& reference, int na, int nb, int nmo, int nbasis) {
    const bool closed = reference.empty() || reference == "RHF";
    if (s.determinants) return closed ? analytic_gradient_bytes("FCI", na, nmo, nbasis) : open_shell_fci_gradient_bytes(na, nb, nmo, nbasis);
    const double n = nmo, N = nbasis, P = n * (n + 1) / 2.0, NP = N * (N + 1) / 2.0;
    const double ci = csf_density_bytes(s.functions, na, nb, !closed);
    if (closed) return correlated_gradient_bytes(static_cast<std::size_t>(nmo), static_cast<std::size_t>(nbasis)) + ci;
    // MO integrals and the density in pairs, the matrices n^2 x n^2 of the back-transformation, the AO density
    return ci + 8.0 * (3.0 * n * n * n * n + 2.0 * P * P + NP * NP);
}

double full_ci_hessian_bytes(const FCISpace& s, const std::string& reference, int na, int nb, int nmo, int nbasis, int natoms) {
    if (s.determinants) return analytic_hessian_bytes("FCI", reference, na, nb, nmo, nbasis, natoms);
    const bool closed = reference.empty() || reference == "RHF";
    // as analytic_hessian_bytes("FCI") and open_shell_fci_hessian_bytes(), without their vectors of determinants
    const double n = nmo, N = nbasis, P = n * (n + 1) / 2.0, NP = N * (N + 1) / 2.0, packed = P * (P + 1) / 2.0;
    const int directions = std::max(0, 3 * natoms - 6 + (natoms == 2 ? 1 : 0));
    const double ci = csf_response_bytes(s.functions, na, nb, directions + (closed ? 0 : 3)) + csf_density_bytes(s.functions, na, nb, !closed);
    if (closed)
        return ci + 8.0 * (4.0 * P * P + (directions + 6.0) * packed + NP * (NP + 1) / 2.0) +
               orbital_response_bytes(static_cast<std::size_t>(nmo), static_cast<std::size_t>(nbasis), natoms);
    return ci + 8.0 * (3.0 * n * n * n * n + (directions + 5.0) * P * P + 3.0 * natoms * NP * (NP + 1) / 2.0 + NP * NP);
}

FullCI run_full_ci(const Molecule& mol, const BasisSet& basis, const RHFResult& scf, const FCISettings& settings,
                   const FCIOptions& options, const std::array<double, 3>& field, bool derivatives, const FCIProgress& progress) {
    FullCI r;
    r.scf = scf;
    FCIOptions opt = options;
    opt.keep_vector = derivatives;
    const auto t0 = std::chrono::steady_clock::now();
    const auto transform = [&] {
        report_progress(JobStage::Transformation);
        r.mo = transform_to_mo(basis, scf.H, r.scf.C, options.threads);
    };
    const int na = scf.n_alpha, nb = scf.n_beta;
    if (settings.determinants() && !settings.chosen()) {
        transform();
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        r.result = run_fci_determinants(r.mo, na, nb, scf.nuclear_repulsion, scf.total_energy, opt, progress);
        r.result.transform_seconds = seconds;
        return r;
    }

    const FCISpace space = fci_space(mol, basis, settings, field);
    const AbelianGroup group = aligned_with_density(space.group, mol, basis, scf);
    const AdaptedOrbitals adapted = adapted_orbitals(group, basis, scf);
    r.scf.C = adapted.C;
    r.scf.orbital_energies = adapted.energies;
    transform();
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    int reference = 0;
    for (int s = 0; s < 2; ++s)
        for (int i = 0; i < (s ? nb : na); ++i) reference ^= adapted.irrep[static_cast<std::size_t>(i)];

    if (settings.determinants()) {
        opt.orbital_irreps = adapted.irrep;
        opt.irrep = space.irrep;
        opt.keep_vector = true;
        r.result = run_fci_determinants(r.mo, na, nb, scf.nuclear_repulsion, scf.total_energy, opt, progress);
        {  // the weight of the SCF determinant (UHF: not a determinant of these orbitals)
            const int nt = resolve_threads(options.threads);
            const std::vector<double> ma = string_minors(StringSpace(r.mo.n, na), adapted.occupied[0], nt),
                                      mb = string_minors(StringSpace(r.mo.n, nb), adapted.occupied[1], nt);
            double overlap = 0.0;
            for (std::size_t I = 0; I < ma.size(); ++I)
                for (std::size_t J = 0; J < mb.size(); ++J) overlap += ma[I] * r.result.vector[I * mb.size() + J] * mb[J];
            r.result.hf_weight = overlap * overlap;
        }
        if (!derivatives) std::vector<double>().swap(r.result.vector);
        r.result.representation = group.irreps[static_cast<std::size_t>(space.irrep)];
        r.result.chosen = true;
        r.group = group;
    } else {
        CSFSymmetry symmetry;
        symmetry.irrep = adapted.irrep;
        symmetry.names = group.irreps;
        symmetry.reference = reference;
        symmetry.chosen = space.irrep;
        symmetry.all_integrals = derivatives;
        const AbelianGroup exact = subgroup(group, mol, kExactSymmetry, field_of(field));
        if (exact.order() < group.order()) {
            symmetry.exact = restriction(group, exact);
            symmetry.exact_names = exact.irreps;
        }
        CSFResult c = run_fci_csf(r.mo, symmetry, na, nb, scf.nuclear_repulsion, scf.total_energy, adapted.occupied, opt, progress);
        r.result = std::move(c.fci);
        if (derivatives) r.state = std::move(c.state);
        r.group = exact;  // the nuclei have only this symmetry, also where all integrals between the representations of `group` vanish
        if (!r.result.exact_group.empty()) r.result.exact_group = exact.name + ", " + r.result.exact_group;
    }
    FCIResultGeneral& f = r.result;
    f.transform_seconds = seconds;
    f.group = group.name;
    f.point_group = group.point_group;
    f.axes = group.describe_axes();
    f.asymmetry = group.deviation();
    f.species = group.linear_species(std::max(0, group.index(f.representation)));
    f.natural_uhf = adapted.natural;
    for (std::size_t p = 0; p < adapted.irrep.size(); ++p)
        f.orbitals_used.push_back({group.irreps[static_cast<std::size_t>(adapted.irrep[p])], adapted.occupations[p], adapted.energies[p],
                                   adapted.scf_orbital[p]});
    // the natural orbitals in the SCF orbitals
    const Matrix U = product(product(scf.C, true, scf.S, false), false, adapted.C, false);  // phi'_q = sum_p phi_p U(p, q)
    f.natural_orbitals = product(U, false, f.natural_orbitals, false);
    // The derivative code for closed shells needs a diagonal Fock matrix: rotations within degenerate shells keep it, others
    // (broken or approximate symmetry) do not.
    if (derivatives && scf.reference == "RHF") {
        double largest = 0.0;
        for (std::size_t p = 0; p < U.cols(); ++p)
            for (std::size_t q = 0; q < p; ++q) {
                double v = 0.0;
                for (std::size_t k = 0; k < U.rows(); ++k) v += U(k, p) * scf.orbital_energies[k] * U(k, q);
                largest = std::max(largest, std::fabs(v));
            }
        if (largest > 1.0e-8) {
            r.rotation = Matrix(U.cols(), U.rows());
            for (std::size_t p = 0; p < U.rows(); ++p)
                for (std::size_t q = 0; q < U.cols(); ++q) r.rotation(q, p) = U(p, q);
            r.canonical_energies = scf.orbital_energies;
        }
    }
    return r;
}

double known_determinant_energy(const RHFResult& scf, const std::optional<SCFStability>& stability) {
    return stability && stability->lower_found ? std::min(scf.total_energy, stability->lowest_energy) : scf.total_energy;
}

std::vector<std::string> full_ci_warnings(const FCIResultGeneral& f, const RHFResult& scf, const std::optional<SCFStability>& stability) {
    std::vector<std::string> w;
    if (!f.converged) return w;
    if (!f.check_complete)
        w.push_back(strprintf("Full-CI: the search for lower states did not end in %d iterations, so a state of lower energy is possible. The "
                              "molecule has several broken bonds or many states of nearly the same energy.", f.iterations));
    if (f.above_known > ci::kAboveKnown) {
        const bool other = stability && stability->lower_found && stability->lowest_energy < scf.total_energy;
        w.push_back(strprintf("The Full-CI energy lies %.6f E_h above that of the %s solution%s (%.10f E_h), which has the same M_S = %g: a state of "
                              "higher spin than S = %g lies lower. Calculate it with a higher multiplicity.",
                              f.above_known, (other ? stability->lowest_reference : scf.reference).c_str(), other ? " found by the SCF stability analysis" : "",
                              known_determinant_energy(scf, stability), f.spin, f.spin));
    }
    return w;
}

FCISettings settings_for_displacements(const Molecule& mol, const BasisSet& basis, const RHFResult& scf, const FCISettings& settings,
                                       const FCIOptions& options, double energy, bool symmetry_kept) {
    FCISettings s = settings;
    if (symmetry_kept) return s;
    s.group = nullptr;
    if (!s.chosen()) return s;
    s.irrep = "auto";
    const FCIResultGeneral lowest = run_full_ci(mol, basis, scf, s, options).result;
    if (!lowest.converged || lowest.total_energy < energy - 1.0e-7)
        throw std::runtime_error(strprintf("Full-CI: numerical derivatives are possible for the lowest state only, because the displaced "
                                           "geometries have less symmetry. The state chosen (%s) lies %.6f E_h above it.",
                                           settings.irrep.c_str(), energy - lowest.total_energy));
    return s;
}

std::string degenerate_state_text(const FCIResultGeneral& state, bool higher) {
    std::string which = state.representation.empty() ? "" : " (" + state.representation + " of " + state.group + ")";
    if (higher)
        return "the determinant code (fci_algorithm = determinants) has Hessians of the lowest state of all representations only, and other "
               "states lie below the state" + which + "; use fci_algorithm = csf";
    return "the Full-CI state" + which + " has a partner of the same energy, and displacements of the atoms mix the two (Jahn–Teller effect "
           "or a crossing of two states): the energy has no second derivatives at this geometry";
}

namespace {

FCIDerivatives derivatives_of(const FullCI& ci, int threads, double fci_memory_mb) {
    const int nt = resolve_threads(threads);
    return ci.state.c.empty() ? determinant_derivatives(ci.mo, ci.scf.n_alpha, ci.scf.n_beta, ci.result.vector, ci.result.electronic_energy, nt, fci_memory_mb)
                              : csf_derivatives(ci.mo, ci.state, nt, fci_memory_mb);
}

// Closed shells whose CI orbitals do not diagonalise the Fock matrix: the SCF, its orbitals and the integrals in them.
struct Canonical {
    RHFResult scf;
    MOIntegrals mo;
};
Canonical canonical(const FullCI& ci, const BasisSet& basis, int threads) {
    Canonical r;
    r.scf = ci.scf;
    r.scf.C = product(ci.scf.C, false, ci.rotation, false);
    r.scf.orbital_energies = ci.canonical_energies;
    r.mo = transform_to_mo(basis, r.scf.H, r.scf.C, threads);
    return r;
}

}  // namespace

CorrelatedGradientResult full_ci_gradient(const Molecule& mol, const BasisSet& basis, FullCI& ci, int threads, double memory_mb,
                                          const CPHFCallback& progress) {
    const FCIDerivatives d = derivatives_of(ci, threads, 0.0);
    CorrelatedGradientResult g;
    if (ci.scf.reference != "RHF") {
        const OpenShellGradient o = open_shell_fci_gradient(mol, basis, ci.scf, ci.mo, d, threads, memory_mb);
        g.gradient = o.gradient;
        g.nuclear = o.nuclear;
        g.one_electron = o.one_electron;
        g.two_electron = o.two_electron;
        g.overlap = o.overlap;
        g.relaxed_density_ao = o.relaxed_density_ao;
        g.relaxed_dipole = o.relaxed_dipole;
        g.orbital_lagrangian_oo_vv = o.redundant_asymmetry;
        g.zvector_converged = true;
        g.density_energy = o.density_energy;
        g.seconds = o.seconds;
    } else if (ci.rotation.rows()) {
        const CorrelatedDensity density = in_other_orbitals(d, ci.rotation, resolve_threads(threads)).density();
        const Canonical c = canonical(ci, basis, threads);
        g = correlated_gradient(mol, basis, c.scf, c.mo, density, threads, memory_mb, progress);
    } else {
        g = correlated_gradient(mol, basis, ci.scf, ci.mo, d.density(), threads, memory_mb, progress);
    }
    // the density of the state has the symmetry of the group: what is left are rounding errors
    if (ci.group.order() > 1) symmetrise_gradient(ci.group, g.gradient);
    return g;
}

CorrelatedHessianResult full_ci_hessian(const Molecule& mol, const BasisSet& basis, FullCI& ci, int threads, double memory_mb,
                                        double fci_memory_mb, bool dipoles) {
    const FCIDerivatives d = derivatives_of(ci, threads, fci_memory_mb);
    if (ci.scf.reference != "RHF") return open_shell_fci_hessian(mol, basis, ci.scf, ci.mo, d, threads, memory_mb, dipoles);
    if (!ci.rotation.rows()) return fci_hessian(mol, basis, ci.scf, ci.mo, d, threads, memory_mb, dipoles);
    const Canonical c = canonical(ci, basis, threads);
    return fci_hessian(mol, basis, c.scf, c.mo, in_other_orbitals(d, ci.rotation, resolve_threads(threads)), threads, memory_mb, dipoles);
}

}  // namespace psilab
