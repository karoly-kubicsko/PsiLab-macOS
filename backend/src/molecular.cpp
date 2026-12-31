#include "psilab/output.h"
#include "psilab/scf_convergence.h"
#include "psilab/molecular.h"
#include "psilab/method_choice.h"
#include "psilab/mp2_energy.h"
#include "psilab/string_methods.h"

#include "psilab/gradient.h"
#include "psilab/helpers.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>

#include "psilab/cc.h"
#include "psilab/ci_davidson.h"
#include "psilab/gto_integrals.h"
#include "psilab/mo_integrals.h"

namespace psilab {

namespace {

double distance_bohr(const Atom& a, const Atom& b) {
    double s = 0.0;
    for (std::size_t k = 0; k < 3; ++k) s += (a.position[k] - b.position[k]) * (a.position[k] - b.position[k]);
    return std::sqrt(s);
}

inline int nc(int l) { return (l + 1) * (l + 2) / 2; }

// Work units of one shell quartet class (la >= lb, lc >= ld as in the engine).
struct ClassCost {
    double per_primitive = 0.0;  // vertical recurrence + accumulation, per primitive quartet
    double per_quartet = 0.0;    // horizontal recurrences + spherical transformation
};

ClassCost class_cost(int la, int lb, int lc, int ld) {
    const int Lab = la + lb, Lcd = lc + ld, L = Lab + Lcd;
    double vrr = 0.0;
    for (int E = 1; E <= Lab; ++E) vrr += nc(E) * (L - E + 1);
    for (int F = 1; F <= Lcd; ++F) {
        const int emin = std::max(0, la - (Lcd - F));
        double se = 0.0;
        for (int E = emin; E <= Lab; ++E) se += nc(E);
        vrr += (Lcd - F + 1) * nc(F) * se;
    }
    double nk = 0.0;
    for (int F = lc; F <= Lcd; ++F) nk += nc(F);
    double acc = 0.0;
    for (int E = la; E <= Lab; ++E) acc += nc(E) * nk;
    double post = 0.0;
    for (int j = 1; j <= lb; ++j)
        for (int e = la; e <= la + lb - j; ++e) post += nc(e) * nc(j) * nk;
    post += 2.0 * nc(la) * nc(lb) * nk;
    const double nbra = (2 * la + 1) * (2 * lb + 1);
    for (int j = 1; j <= ld; ++j)
        for (int f = lc; f <= lc + ld - j; ++f) post += nc(f) * nc(j) * nbra;
    post += 2.0 * nc(lc) * nc(ld) * nbra;
    ClassCost c;
    c.per_primitive = L == 0 ? 8.0 : vrr + acc + 40.0;
    c.per_quartet = post + 150.0;
    return c;
}

// Seconds per work unit and per stored integral in a Fock build (one thread), calibrated
// with H2O and LiH in aug-cc-pV5Z on a 2.1 GHz x86-64 core (Apple silicon cores are faster).
constexpr double kSecondsPerUnit = 1.14e-9;
constexpr double kSecondsPerStoredIntegral = 3.5e-9;
// 28.0 (R-16): Fock builds of one SCF stability analysis (estimate_stability_seconds). Batch B7 (OI-31): recalibrated
// with the analysis reusing the SCF's builder, on an Intel Xeon at 2.10 GHz with 4 threads (median of 5), where the
// cost model above predicts the RHF of integral-direct H2CO/aug-cc-pVTZ as 10.9 s against 10.8 s measured: its
// analysis takes 18.2 s, 30 builds (25 gave 15 s against 13.1 s on the machine of R-16). With stored integrals one
// Davidson pass over them contracts several trial densities and costs more than one Fock build: H2O/aug-cc-pVTZ,
// H2CO/cc-pVTZ and NH2 UHF/aug-cc-pVTZ take 50, 39 and 55 builds (0.40, 0.26, 0.44 s; predicted 0.24, 0.20, 0.24 s,
// within the factor 2 of the model).
constexpr int kStabilityFockBuilds = 30;

std::string angstrom_bohr(double bohr) {
    return strprintf("%.6f \xC3\x85 (%.6f bohr)", bohr * kBohrInAngstrom, bohr);
}

std::string human_seconds(double s) { return estimate_duration(s); }

std::string thousands(std::size_t v) {
    std::string s = std::to_string(v), out;
    int k = 0;
    for (auto it = s.rbegin(); it != s.rend(); ++it) {
        if (k && k % 3 == 0) out += ',';
        out += *it;
        ++k;
    }
    return std::string(out.rbegin(), out.rend());
}

std::string thousands_d(double v) {
    if (!std::isfinite(v) || v > 1.0e300) return "more than 10^300";  // 16.0: impossible Full-CI spaces
    if (v >= 1.0e15) return strprintf("%.2e", v);
    return thousands(static_cast<std::size_t>(std::llround(v)));
}

std::string orbital_list(const std::vector<int>& o) {
    std::string s;
    for (std::size_t k = 0; k < o.size(); ++k) s += (k ? " " : "") + std::to_string(o[k]);
    return s;
}

// 29.0: the vectors of the CSF code: group, representation, and the search in every representation
std::string fci_representation_block(const FCIResultGeneral& f, const std::string& spin_name) {
    std::string s = strprintf("    Abelian point group %s", f.group.c_str());
    if (f.point_group != f.group) s += strprintf(" (subgroup of %s)", f.point_group.c_str());
    if (f.group != "C1") s += "; axes in the input frame:\n      " + f.axes;
    s += "\n";
    if (f.asymmetry > kExactSymmetry) {
        s += strprintf("    the geometry is symmetric within %.1e bohr only", f.asymmetry);
        if (!f.exact_group.empty())
            s += ": the last iterations used all integrals (" + f.exact_group + ")\n";
        else
            s += strprintf("; integrals between the representations left out: about %.0e E_h\n", f.neglected_energy);
    }
    s += "    state: " + spin_name + " " + f.representation;
    if (!f.species.empty()) s += ", in the linear molecule " + f.species;
    s += f.chosen ? " (representation chosen: its lowest state)\n" : " (the lowest state of all representations)\n";
    std::string partners;
    for (const auto& p : f.representations)
        if (p.degenerate) partners += (partners.empty() ? "" : ", ") + p.name;
    if (!partners.empty()) s += "    states of the same energy in " + partners + " (a degenerate level)\n";
    if (f.representations.empty()) return s;
    s += "      repr.      determinants              CSFs   iterations    energy (E_h)\n";
    for (const auto& p : f.representations) {
        s += strprintf("      %-5s  %16s  %16s", p.name.c_str(), thousands_d(p.determinants).c_str(), thousands_d(p.csfs).c_str());
        if (p.searched)
            s += strprintf("  %11d  %14.6f  %s", p.iterations, p.energy,
                           p.excluded ? "higher (search ended)" : p.name == f.representation ? "state reported" : p.degenerate ? "same energy" : p.converged ? "higher" : "NOT converged");
        else
            s += p.csfs > 0.0 ? "            -               -  not searched" : "            -               -  no state of this spin";
        s += "\n";
    }
    return s;
}

// 29.0: the lines name the reference of the calculation (28.0: "RHF" for UHF and ROHF too, and "ROHF orbitals" for UHF);
// the determinant code uses the UHF alpha orbitals for both spins, the CSF code the UHF natural orbitals.
std::string fci_section_impl(const FCIResultGeneral& f, double scf_energy, const std::string& reference, int level) {
    const bool uhf = reference == "UHF" && f.orbitals_used.empty();
    const std::string orbitals = uhf ? "UHF alpha" : f.natural_uhf ? "UHF natural" : reference;
    const int mult = f.alpha - f.beta + 1;
    static const char* spin_names[] = {"singlet", "doublet", "triplet", "quartet", "quintet", "sextet", "septet"};
    const std::string spin_name = mult >= 1 && mult <= 7 ? spin_names[mult - 1] : strprintf("multiplicity %d", mult);
    std::string s = strprintf("\nFull-CI         all electrons correlated, M_S = %s determinants, lowest %s state%s\n",
                           f.alpha == f.beta ? "0" : strprintf("%g", 0.5 * (f.alpha - f.beta)).c_str(), spin_name.c_str(),
                           f.chosen ? (" of the representation " + f.representation).c_str() : "");
    s += strprintf("    %d electrons (%d alpha, %d beta) in %d orbitals: %s alpha x %s beta strings = %s determinants\n",
                f.alpha + f.beta, f.alpha, f.beta, f.orbitals, thousands(f.alpha_strings).c_str(),
                thousands(f.beta_strings).c_str(), thousands(f.determinants).c_str());
    const std::string csfs = thousands(static_cast<std::size_t>(std::llround(f.csfs)));
    if (f.csf_vectors)
        s += strprintf("    spin-adapted: %s configuration state functions with S = %g (Weyl–Paldus); the Davidson vectors\n"
                    "    hold the CSFs of one representation (genealogical coupling), sigma = H c in its determinants\n",
                    csfs.c_str(), f.spin);
    else if (f.spin_adapted)
        s += strprintf("    spin-adapted: %s configuration state functions with S = %g (Weyl–Paldus), the Davidson\n"
                    "    vectors projected onto S = %g (Loewdin projector from S^2), sigma = H c in the determinants\n",
                    csfs.c_str(), f.spin, f.spin);
    if (!f.representation.empty()) s += fci_representation_block(f, spin_name);
    s += strprintf("    integral transformation to the %s orbitals: %.2f s\n", orbitals.c_str(), f.transform_seconds);
    s += f.alpha == f.beta && !f.csf_vectors ? "    Davidson method: diagonal preconditioner, singlet projection (C = C^T),\n"
                                             : "    Davidson method: diagonal preconditioner,\n";
    s += strprintf("    converged when |H c - E c| < %.1e and |dE| < %.1e E_h\n", f.residual_tol, f.energy_tol);
    if (level >= 2) {
        s += "    iter        total energy (E_h)        residual   subspace\n";
        for (const auto& it : f.history)
            s += strprintf("    %4d  %24.12f  %12.3e  %6d\n", it.iteration, it.energy, it.residual, it.subspace);
    }
    s += f.converged ? strprintf("    Davidson converged in %d iterations (%.2f s)\n", f.iterations, f.ci_seconds)
                     : strprintf("    Davidson NOT converged after %d iterations\n", f.iterations);
    if (f.csf_vectors) s += strprintf("    %d products H c in all representations\n", f.products);
    if (f.search_first > 0 && f.group_first == 0)  // 29.0
        s += strprintf("    iterations %d to %d looked for a lower state and %s\n", f.search_first,
                    f.search_last, f.converged || f.search_last < f.iterations ? "found none" : "did not converge");
    if (f.group_first > 0)  // 29.0
        s += strprintf("    iterations %d to %d searched for the %d lowest states together, because of %s%s\n", f.group_first, f.group_last, f.group_states,
                    ci::several_broken_bonds(f.unpaired, f.alpha - f.beta)
                        ? strprintf("several broken bonds\n    (%.1f effectively unpaired electrons%s)", f.unpaired, f.alpha == f.beta ? "" : " beyond 2S").c_str()
                        : "states of nearly the same energy",
                    f.check_complete ? "" : "; the search did not end");
    if (f.other_symmetry)  // 29.0
        s += f.csf_vectors ? "    note: this state has another representation than the " + reference + " determinant\n"
                           : "    note: this state has another spatial symmetry than the determinant of lowest energy\n";
    s += "\nFull-CI energies (E_h)\n";
    s += strprintf("    %-26s%20.10f\n", (reference + " energy").c_str(), scf_energy);
    s += strprintf("    Full-CI energy            %20.10f\n", f.total_energy);
    s += strprintf("    correlation energy        %20.10f\n", f.correlation_energy);
    s += strprintf("    <S^2>                     %20.10f\n", f.s2);
    s += strprintf("    weight of the %s |C_0|^2  %.8f\n",
                uhf ? "determinant of the UHF alpha orbitals" : (reference + " determinant").c_str(), f.hf_weight);
    if (!f.orbitals_used.empty()) {
        // up to the highest orbital in the leading determinants
        std::size_t last = static_cast<std::size_t>(f.alpha);
        for (const auto& d : f.leading)
            for (const std::vector<int>* o : {&d.alpha, &d.beta})
                for (int p : *o) last = std::max(last, static_cast<std::size_t>(p));
        last = std::min(last, f.orbitals_used.size());
        s += strprintf("\nOrbitals of the CI (%s; the first %zu of %zu)\n",
                       f.natural_uhf ? "natural orbitals of the UHF density, for both spins" : (reference + " orbitals, symmetry-adapted").c_str(),
                       last, f.orbitals_used.size());
        s += strprintf("      no.  repr.  occupation   orbital energy (E_h)   %s orbital\n", f.natural_uhf ? "UHF alpha" : reference.c_str());
        for (std::size_t p = 0; p < last; ++p) {
            const auto& o = f.orbitals_used[p];
            s += strprintf("    %5zu  %-5s  %10.6f  %21.6f   %s\n", p + 1, o.irrep.c_str(), std::fabs(o.occupation) < 5.0e-7 ? 0.0 : o.occupation, o.energy,
                           o.scf_orbital >= 0 ? std::to_string(o.scf_orbital + 1).c_str() : "-");
        }
        if (f.natural_uhf) s += "    (occupation in the UHF density; energy: expectation value of the averaged alpha and beta Fock operators)\n";
    }
    s += strprintf("\nLeading determinants (occupied MOs, alpha | beta; excitation level relative to %s)\n",
                uhf ? "the lowest UHF alpha orbitals" : f.natural_uhf ? "the first orbitals of the CI" : reference.c_str());
    for (const auto& d : f.leading)
        s += strprintf("    %+12.8f   %-14s | %-14s  %d\n", d.coefficient, orbital_list(d.alpha).c_str(),
                    orbital_list(d.beta).c_str(), d.excitation);
    const std::size_t nshow = level >= 2 ? std::min<std::size_t>(f.natural_occupations.size(), 20)
                                         : std::min<std::size_t>(f.natural_occupations.size(), 8);
    s += strprintf("\nNatural orbital occupation numbers (largest %zu; they sum to %d)\n", nshow, f.alpha + f.beta);
    for (std::size_t k = 0; k < nshow; ++k)
        s += strprintf("  %12.8f", f.natural_occupations[k]) + ((k % 5 == 4 || k + 1 == nshow) ? "\n" : "");
    return s;
}

std::string cc_section_impl(const CCResult& c, int level) {
    std::string s = "\nCoupled cluster " + c.method + ", all electrons correlated\n";
    s += strprintf("    %d occupied and %d virtual orbitals (%d electrons); %s implementation\n", c.occupied, c.virtuals,
                2 * c.occupied, c.engine.c_str());
    std::string counts;
    const char* names[] = {"", "T1", "T2", "T3", "T4"};
    for (std::size_t k = 1; k < c.amplitude_counts.size() && k < 5; ++k)
        counts += strprintf("%s%s %s", counts.empty() ? "" : ", ", names[k], thousands_d(c.amplitude_counts[k]).c_str());
    s += "    amplitudes: " + counts +
         (c.engine.find("spin-orbital") != std::string::npos ? " (distinct spin-orbital sets)\n" : " (spatial)\n");
    if (!c.ladder.empty()) s += "    (vv|vv) ladder: " + c.ladder + "\n";
    s += strprintf("    integral transformation: %.2f s; Jacobi updates with DIIS, converged when\n", c.transform_seconds);
    s += strprintf("    max |t_new - t| < %.1e and |dE| < %.1e E_h\n", c.amplitude_tol, c.energy_tol);
    if (level >= 2) {
        s += "    iter        total energy (E_h)     correlation (E_h)        dE (E_h)   max |dt|\n";
        for (const auto& it : c.history)
            s += strprintf("    %4d  %24.12f  %20.12f  %14.3e  %9.2e\n", it.iteration, it.energy, it.correlation, it.delta_e,
                        it.residual);
    }
    s += c.converged ? strprintf("    converged in %d iterations (%.2f s)\n", c.iterations, c.cc_seconds)
                     : strprintf("    NOT converged after %d iterations\n", c.iterations);
    if (c.has_triples) s += strprintf("    (T) correction: %.2f s\n", c.triples_seconds);
    s += "\n" + c.method + " energies (E_h)\n";
    s += strprintf("    RHF energy                %20.10f\n", c.reference_energy);
    const std::string base = c.has_triples ? std::string("CCSD") : c.method;
    s += strprintf("    %-26s%20.10f\n", (base + " correlation energy").c_str(), c.correlation_energy);
    s += strprintf("    %-26s%20.10f\n", (base + " energy").c_str(), c.cc_energy);
    if (c.has_triples) {
        s += strprintf("    (T) correction            %20.10f\n", c.triples_correction);
        s += strprintf("    CCSD(T) correlation energy%20.10f\n", c.correlation_energy + c.triples_correction);
        s += strprintf("    CCSD(T) energy            %20.10f\n", c.total_energy);
    }
    s += strprintf("    T1 diagnostic             %20.6f\n", c.t1_diagnostic);
    std::string norms;
    for (std::size_t k = 1; k < c.rank_norms.size() && k < 5; ++k)
        norms += strprintf("%s|%s| = %.6f", norms.empty() ? "" : ", ", names[k], c.rank_norms[k]);
    if (!norms.empty()) s += "    amplitude norms: " + norms + "\n";
    s += "\nLargest amplitudes (occupied -> virtual MOs, spin a = alpha, b = beta)\n";
    for (const auto& a : c.leading)
        s += strprintf("    T%d  %+12.8f   %-12s -> %-12s %s\n", a.rank, a.value, orbital_list(a.occupied).c_str(),
                    orbital_list(a.virtuals).c_str(), a.spins.c_str());
    return s;
}

}  // namespace

std::string fci_report_section(const FCIResultGeneral& f, double scf_energy, const std::string& reference, int level) {
    return fci_section_impl(f, scf_energy, reference, level);
}

std::string cc_report_section(const CCResult& c, int level) { return cc_section_impl(c, level); }

std::string mp2_energy_text(int passes) {
    return strprintf("(not stored: from the integrals (ia|jb), %d pass%s over the two-electron integrals)", passes, passes == 1 ? "" : "es");
}

std::string so_report_section(const SOResult& r, int level) {
    std::string s;
    const std::string label = method_label(r.method, r.reference);
    const bool mp = r.method.rfind("MP", 0) == 0;
    const bool ci = r.method.rfind("CI", 0) == 0;
    const bool qci = r.method.rfind("QCI", 0) == 0;
    s += "\n" + label + (mp ? " (Møller–Plesset perturbation theory, H0 = Fock operator, all electrons correlated)"
                          : ci ? " (configuration interaction from the reference, intermediate normalisation, all "
                                 "electrons correlated)"
                          : qci ? " (quadratic configuration interaction, all electrons correlated)"
                                : " (coupled cluster, all electrons correlated)") +
         "\n";
    s += strprintf("  %s on the %s reference; %s\n", r.converged ? "converged" : "NOT converged", r.reference.c_str(),
                r.string_based ? "string-based code (determinants sorted by excitation level)"
                : r.occupied_integrals ? "from the integrals (ia|jb), without iterations"
                                       : "spin-orbital engine (dense spin blocks, verified equations)");
    if (r.passes > 1) s += strprintf("  %d passes over the two-electron integrals (memory limit)\n", r.passes);
    if (!r.restart_note.empty()) s += "  " + r.restart_note + "\n";  // 29.0
    s += strprintf("  reference energy (%s)        %20.10f E_h\n", r.reference.c_str(), r.reference_energy);
    double running = r.reference_energy;
    for (const auto& t : r.terms) {
        if (mp) {
            running += t.value;
            s += strprintf("  %-28s %20.10f E_h   MP%c total %20.10f E_h\n", (t.label + " correction").c_str(), t.value,
                        t.label[2], running);
        } else {
            s += strprintf("  %-28s %20.10f E_h\n", t.label.c_str(), t.value);
        }
    }
    s += strprintf("  correlation energy           %20.10f E_h\n", r.correlation_energy);
    s += strprintf("  total energy %-15s %20.10f E_h\n", label.c_str(), r.total_energy);
    if (level >= 1) {
        s += "  amplitudes (unique, in spin orbitals):";
        for (const auto& a : r.amplitudes) s += strprintf(" %s %s (|t| %.3e);", a.name.c_str(), thousands_d(a.count).c_str(), a.norm);
        s += "\n";
        if (!mp) s += strprintf("  T1 diagnostic %.6f\n", r.t1_diagnostic);
        s += r.occupied_integrals ? strprintf("  computed directly, no iterations; %.2f s\n", r.seconds)
                                  : strprintf("  %d iterations, %.2f s\n", r.iterations, r.seconds);
    }
    return s;
}

namespace {
std::string compact_upper(const std::string& method) {
    std::string m;
    for (char c : method)
        if (c != '-' && c != ' ' && c != '_') m += static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return m;
}

// 29.0: MP6 and the methods with all five-fold ("5") and six-fold ("6") excitations
constexpr const char* kCorrelatedNames[] = {
    "MP2",   "MP3",      "MP4",    "MP5",     "MP6",      "CISD",      "CISDT", "CISDTQ",  "CISDTQ5", "CISDTQ56", "QCISD",
    "QCISD(T)", "QCISDT", "QCISDTQ", "QCISDTQ5", "QCISDTQ56", "CCSD", "CCSD(T)", "CCSDT",   "CCSDTQ",   "CCSDTQ5", "CCSDTQ56", "FCI"};

// 29.0: CISD(T) is not offered any more; the engine (so_methods.cpp) keeps it, see withdrawn_method_name
std::string correlated_name(const std::string& m) {
    for (const char* n : kCorrelatedNames)
        if (m == n) return n;
    if (m == "CCSD[T]") return "CCSD(T)";
    if (m == "QCISD[T]") return "QCISD(T)";
    if (m == "FULLCI") return "FCI";
    if (m == "MP4(SDTQ)" || m == "MP4SDTQ") return "MP4";
    return "";
}
}  // namespace

namespace {
// 29.0: what the highest excitations of a method with five- or six-fold excitations are in a small molecule or basis
std::string excitation_note(const std::string& method, const int nocc[2], const int nvir[2]) {
    const std::string excitations = method.rfind("QCI", 0) == 0 ? method.substr(3) : method.substr(std::min<std::size_t>(2, method.size()));
    if (excitations != "SDTQ5" && excitations != "SDTQ56") return "";
    static const char* fold[] = {"no", "single", "double", "triple", "quadruple", "five-fold", "six-fold"};
    const int n = excitations == "SDTQ5" ? 5 : 6;
    const int possible = std::min(nocc[0], nvir[0]) + std::min(nocc[1], nvir[1]);
    if (possible > n || possible < 0) return "";
    const std::string what = strprintf("At most %s excitations are possible with these electrons and basis functions", fold[possible]);
    if (method.rfind("QCI", 0) == 0) return possible == n ? "" : what + "; the higher ones of " + method + " are zero.";
    return what + ", so " + method + " is exact (identical to Full-CI).";
}
}  // namespace

std::string correlated_methods_text() {
    std::string s;
    for (const char* n : kCorrelatedNames) s += (s.empty() ? "" : (std::string(n) == "FCI" ? " or " : ", ")) + std::string(n);
    return s;
}

MethodSpec parse_method_spec(const std::string& text) {
    const std::string m = compact_upper(text);
    if (m == "HF" || m == "SCF") return {"RHF", ""};
    if (m == "RHF" || m == "UHF" || m == "ROHF") return {"RHF", m};
    std::string c = correlated_name(m);
    if (!c.empty()) return {c, ""};
    if (m.rfind("RO", 0) == 0 && !(c = correlated_name(m.substr(2))).empty()) return {c, "ROHF"};
    if (m.rfind("U", 0) == 0 && !(c = correlated_name(m.substr(1))).empty()) return {c, "UHF"};
    if (m.rfind("R", 0) == 0 && !(c = correlated_name(m.substr(1))).empty()) return {c, "RHF"};
    return {"", ""};
}

std::string effective_reference(const std::string& method, const std::string& requested, int multiplicity) {
    const std::string r = requested.empty() ? "" : canonical_reference_name(requested);
    if (!requested.empty() && r.empty()) throw std::runtime_error("reference must be RHF, UHF or ROHF");
    if (r == "RHF" && multiplicity != 1)
        throw std::runtime_error(strprintf("restricted Hartree–Fock (RHF) needs a closed-shell singlet; multiplicity %d "
                                        "needs UHF or ROHF",
                                        multiplicity));
    if (!r.empty()) return r;
    if (multiplicity == 1) return "RHF";
    return method == "FCI" ? "ROHF" : "UHF";
}

std::string method_label(const std::string& method, const std::string& reference) {
    if (method == "RHF") return reference.empty() ? "RHF" : reference;
    if (reference == "UHF") return "U" + method;
    if (reference == "ROHF") return "RO" + method;
    return method;
}

std::string canonical_method_name(const std::string& method) { return parse_method_spec(method).method; }

bool withdrawn_method_name(const std::string& method) {
    std::string m = compact_upper(method);
    for (const char* prefix : {"RO", "U", "R"})
        if (m.rfind(prefix, 0) == 0) {
            m.erase(0, std::strlen(prefix));
            break;
        }
    return m == "CISD(T)" || m == "CISD[T]";
}

std::string withdrawn_method_message(const std::string& method) {
    return method + " is not available any more (removed in \xCE\xA8Lab 29.0); choose CISDT, QCISD(T) or CCSD(T)";
}

bool coupled_cluster_method(const std::string& canonical, CCMethod* method) {
    CCMethod mm;
    if (canonical == "CCSD") mm = CCMethod::CCSD;
    else if (canonical == "CCSD(T)") mm = CCMethod::CCSD_T;
    else if (canonical == "CCSDT") mm = CCMethod::CCSDT;
    else if (canonical == "CCSDTQ") mm = CCMethod::CCSDTQ;
    else return false;
    if (method) *method = mm;
    return true;
}

std::string validate_molecular(const MolecularInput& in) {
    const std::string m = canonical_molecule_name(in.molecule);
    if (m.empty() && !find_molecule_preset(in.molecule))
        return "molecule must be HeH+, H2, LiH, H2O, H2O2, NH3, an atom H–Ar, H2+, H3+, H5+, N2, O2, F2, Cl2, NO, NO2, CO, CO2, N2O, H2CO, CH4 "
               "or custom";
    if (in.multiplicity < 1 || in.multiplicity > 20) return "the multiplicity must be between 1 and 20";
    if (in.scf_stability != "check" && in.scf_stability != "follow" && in.scf_stability != "off")
        return "scf_stability must be check, follow or off";
    if (!in.scf_algorithm.empty() && in.scf_algorithm != "diis" && in.scf_algorithm != "ediis" && in.scf_algorithm != "qc")
        return "scf_algorithm must be diis, ediis or qc";
    if (!in.scf_fallback.empty() && in.scf_fallback != "qc" && in.scf_fallback != "none")
        return "scf_fallback must be qc or none";
    if (m == "custom") {
        if (in.atoms.empty()) return "a custom molecule needs atoms (read from an .xyz or .gjf file)";
        if (in.atoms.size() > 200) return "a custom molecule may have at most 200 atoms";
        if (in.charge < -20 || in.charge > 20) return "the charge must be between -20 and +20";
        int nel = -in.charge;
        for (const Atom& a : in.atoms) {
            if (a.Z < 1 || a.Z > kMaxAtomicNumber) return "unknown element in the custom molecule (Z = 1 to 118)";
            nel += a.Z;
        }
        if (nel < 1) return strprintf("the molecule has %d electrons with charge %+d; it needs at least one", nel, in.charge);
        if (in.multiplicity < 1 || in.multiplicity > 20) return "the multiplicity must be between 1 and 20";
    }
    {
        // 15.0: the electrons must fit the multiplicity
        int nuclear = 0, charge = in.charge_given ? in.charge : 0;
        if (m == "custom") {
            for (const Atom& a : in.atoms) nuclear += a.Z;
            charge = in.charge;
        } else if (const MoleculePreset* pre = m.empty() ? find_molecule_preset(in.molecule) : nullptr) {
            for (const auto& a : pre->atoms) nuclear += atomic_number(a.first);
            if (!in.charge_given) charge = pre->charge;
        } else {
            nuclear = m == "H2" ? 2 : m == "LiH" ? 4 : (m == "H2O" || m == "NH3") ? 10 : m == "H2O2" ? 18 : 3;
            if (m == "HeH+" && !in.charge_given) charge = 1;
        }
        const int mult = in.multiplicity_given || m == "custom" ? in.multiplicity
                         : (m.empty() && find_molecule_preset(in.molecule)) ? find_molecule_preset(in.molecule)->multiplicity
                                                                             : 1;
        try {
            alpha_beta_electrons(nuclear - charge, mult);
        } catch (const std::exception& e) {
            return e.what();
        }
    }
    if (canonical_basis_name(in.basis).empty()) {
        std::string list;
        for (const auto& b : supported_basis_sets()) list += (list.empty() ? "" : ", ") + b;
        return "unknown basis set '" + in.basis + "' (available: " + list + ")";
    }
    if (withdrawn_method_name(in.method)) return withdrawn_method_message(in.method);
    if (canonical_method_name(in.method).empty())
        return "method must be HF (RHF, UHF, ROHF), " + correlated_methods_text() +
               " (with U or RO for the reference, e.g. UMP2)";
    if (!in.reference.empty() && canonical_reference_name(in.reference).empty())
        return "reference must be RHF, UHF or ROHF";
    if (canonical_fci_algorithm(in.fci_algorithm).empty()) return "fci_algorithm must be csf or determinants";
    if (!std::isfinite(in.fci_memory_mb) || in.fci_memory_mb < 64.0)
        return "fciMemoryMB (memory limit of Full-CI and coupled cluster) must be at least 64";
    if (!std::isfinite(in.R) || in.R < 0.0) return "R must be a positive, finite number (bohr)";
    if (in.R > 0.0 && in.R < 0.3) return "R must be at least 0.3 bohr (0.16 \xC3\x85)";
    if (in.R > 50.0) return "R must be at most 50 bohr (26.5 \xC3\x85)";
    if (m == "H2O" && !(std::isfinite(in.angle) && in.angle >= 30.0 && in.angle <= 180.0))
        return "the H–O–H angle must be between 30 and 180 degrees";
    if (m == "H2O2") {
        if (!(std::isfinite(in.angle) && in.angle >= 30.0 && in.angle <= 175.0))
            return "the O–O–H angle must be between 30 and 175 degrees";
        if (!std::isfinite(in.r_oo) || in.r_oo < 0.0 || (in.r_oo > 0.0 && in.r_oo < 0.3) || in.r_oo > 50.0)
            return "R(O–O) must be between 0.3 and 50 bohr";
        if (!(std::isfinite(in.dihedral) && in.dihedral >= -360.0 && in.dihedral <= 360.0))
            return "the H–O–O–H dihedral angle must be between -360 and 360 degrees";
    }
    if (m == "NH3" && !(std::isfinite(in.angle) && in.angle >= 60.0 && in.angle <= 120.0))
        return "the H–N–H angle must be between 60 and 120 degrees (120: planar)";
    if (in.threads < 0 || in.threads > 256) return "threads must be between 0 (automatic) and 256";
    if (!std::isfinite(in.memory_mb) || in.memory_mb < 0.0) return "memoryMB must be >= 0";
    if (in.max_iter < 1 || in.max_iter > 1000) return "scfMaxIter must be between 1 and 1000";
    if (!(in.energy_tol > 0.0) || !(in.gradient_tol > 0.0)) return "SCF convergence thresholds must be positive";
    if (in.print_level < 0 || in.print_level > 2) return "printLevel must be 0, 1 or 2";
    return "";
}

int expected_scf_iterations(const std::string& molecule) {
    // Observed with the core-Hamiltonian guess and DIIS near equilibrium (7, 10, 13), plus one.
    if (molecule == "H2" || molecule == "HeH+") return 8;
    if (molecule == "LiH") return 11;
    if (molecule == "H2O2") return 16;
    if (molecule == "custom") return 18;
    return 14;
}

double estimate_rhf_seconds(const BasisSet& basis, bool eri_stored, int threads, int iterations) {
    const ShellPairList pairs = make_shell_pairs(basis);
    // Group the pairs by (la, lb, number of primitive pairs) to keep the double loop cheap.
    struct Group {
        int la, lb;
        double count = 0.0, prims = 0.0;
    };
    std::vector<Group> groups;
    for (const ShellPair& p : pairs.pairs) {
        const int la = basis.shells[p.a].l, lb = basis.shells[p.b].l;
        const double k = static_cast<double>(p.prims.size());
        if (k == 0.0) continue;
        auto it = std::find_if(groups.begin(), groups.end(),
                               [&](const Group& g) { return g.la == la && g.lb == lb; });
        if (it == groups.end()) {
            groups.push_back({la, lb, 0.0, 0.0});
            it = groups.end() - 1;
        }
        it->count += 1.0;
        it->prims += k;
    }
    // Sum over unordered pairs of pairs: ~ half of all ordered combinations.
    double units = 0.0;
    for (const Group& g : groups)
        for (const Group& h : groups) {
            const ClassCost c = class_cost(g.la, g.lb, h.la, h.lb);
            units += 0.5 * (g.prims * h.prims * c.per_primitive + g.count * h.count * c.per_quartet);
        }
    const double t = std::max(1, threads);
    const double one_pass = units * kSecondsPerUnit / t;
    if (eri_stored) {
        const double n = static_cast<double>(unique_eri_count(static_cast<std::size_t>(basis.n_functions)));
        return one_pass + iterations * n * kSecondsPerStoredIntegral / t;
    }
    return iterations * one_pass;
}

double estimate_stability_seconds(const BasisSet& basis, bool eri_stored, int threads, bool reuse) {
    const double with_integrals = estimate_rhf_seconds(basis, eri_stored, threads, kStabilityFockBuilds);
    if (!eri_stored || !reuse) return with_integrals;
    // stored integrals of the SCF reused: the builds only (estimate_rhf_seconds less its one integral pass)
    return with_integrals - estimate_rhf_seconds(basis, true, threads, 0);
}

namespace {
// 29.0: two parts of the calculation that the estimates left out until 28.0.

// The SCF of every element for the superposition of atomic densities: one pass over the integrals of the atom where they are
// stored. Recomputed integrals: the density is spherical, so the screening leaves the work of about four full passes.
double atomic_guess_seconds(const Molecule& mol, const BasisSet& basis, double memory_mb, int threads) {
    double seconds = 0.0;
    std::vector<int> done;
    for (std::size_t a = 0; a < mol.atoms.size(); ++a) {
        if (std::find(done.begin(), done.end(), mol.atoms[a].Z) != done.end()) continue;
        done.push_back(mol.atoms[a].Z);
        BasisSet atom;
        for (const Shell& s : basis.shells)
            if (s.atom == static_cast<int>(a)) {
                atom.shells.push_back(s);
                atom.n_functions += s.size();
            }
        const double mb = static_cast<double>(unique_eri_count(static_cast<std::size_t>(atom.n_functions))) * 8.0 / 1048576.0;
        const bool stored = memory_mb > 0.0 && mb <= memory_mb;
        seconds += estimate_rhf_seconds(atom, stored, threads, stored ? 15 : 4);
    }
    return seconds;
}

// The matrix products of the transformation to molecular orbitals: (rs|mu nu), then (rs|pq); UHF: three times.
double transformation_products_seconds(int n_basis, bool uhf, int threads) {
    const double n = n_basis, pairs = 0.5 * n * (n + 1.0);
    return (uhf ? 3.0 : 1.0) * 4.0 * pairs * n * n * n / (2.4e9 * std::max(1, threads));
}
}  // namespace

MolecularResult prepare_molecular(const MolecularInput& input) {
    const std::string problem = validate_molecular(input);
    if (!problem.empty()) throw std::runtime_error(problem);
    MolecularResult r;
    r.input = input;
    // 15.0: presets of the molecule menu run as custom molecules
    if (canonical_molecule_name(input.molecule).empty()) {
        const MoleculePreset* pre = find_molecule_preset(input.molecule);
        r.input.preset = pre->key;
        if (r.input.atoms.empty())
            for (const auto& a : pre->atoms) {
                Atom at;
                at.Z = atomic_number(a.first);
                for (int k = 0; k < 3; ++k) at.position[static_cast<std::size_t>(k)] = a.second[static_cast<std::size_t>(k)] / kBohrInAngstrom;
                r.input.atoms.push_back(at);
            }
        if (!input.charge_given) r.input.charge = pre->charge;
        if (!input.multiplicity_given) r.input.multiplicity = pre->multiplicity;
        if (r.input.title.empty()) r.input.title = pre->title;
        r.input.molecule = "custom";
    } else {
        r.input.molecule = canonical_molecule_name(input.molecule);
    }
    r.input.basis = canonical_basis_name(input.basis);
    {
        const MethodSpec ms = parse_method_spec(input.method);
        r.input.method = ms.method;
        if (r.input.reference.empty()) r.input.reference = ms.reference;
        else r.input.reference = canonical_reference_name(r.input.reference);
    }
    if (r.input.molecule == "custom") {
        try {
            r.molecule = make_custom_molecule(r.input.atoms, r.input.charge, r.input.title);
        } catch (const std::invalid_argument& e) {
            throw std::runtime_error(e.what());
        }
        r.input.atoms = r.molecule.atoms;
        r.input.R = r.molecule.atoms.size() >= 2 ? distance_bohr(r.molecule.atoms[0], r.molecule.atoms[1]) : 0.0;
    } else {
        if (!(r.input.R > 0.0)) r.input.R = default_bond_length(r.input.molecule);
        if (r.input.molecule == "H2O2" && !(r.input.r_oo > 0.0)) r.input.r_oo = default_oo_bond_length();
        r.molecule = make_molecule(r.input.molecule, r.input.R, r.input.angle, r.input.r_oo, r.input.dihedral);
        if (input.charge_given) r.molecule.charge = input.charge;  // 15.0: e.g. H2O+
        r.input.charge = r.molecule.charge;
    }
    // 15.0: electrons and spin
    try {
        alpha_beta_electrons(r.molecule.electrons(), r.input.multiplicity);
        r.reference = effective_reference(r.input.method, r.input.reference, r.input.multiplicity);
    } catch (const std::runtime_error& e) {
        throw std::runtime_error(e.what());
    }
    AbelianGroup choices;
    if (r.input.method == "FCI") {  // 29.0: code and representation
        r.full_ci.algorithm = canonical_fci_algorithm(r.input.fci_algorithm);
        r.full_ci.irrep = canonical_fci_irrep(r.input.fci_irrep);
        if (r.full_ci.algorithm.empty()) throw std::runtime_error("fci_algorithm must be csf or determinants");
        FCISettings fixed = r.full_ci;
        fix_group(fixed, r.molecule, r.input.scan_coordinate, true);
        choices = *fixed.group;
        if (r.full_ci.chosen()) {
            r.full_ci = fixed;
            double shift = 0.0;
            r.molecule = symmetric_geometry(r.molecule, r.full_ci, &shift);
            if (shift > kExactSymmetry)
                r.notes.push_back(strprintf("Full-CI representation %s: the atoms were moved by up to %.1e bohr, so that the geometry has "
                                            "the exact symmetry %s.", r.full_ci.irrep.c_str(), shift, r.full_ci.group->name.c_str()));
        }
    }
    r.basis = build_basis(r.molecule, r.input.basis, r.input.basis_directory);
    r.molecule = attach_ecps(r.molecule, r.basis);  // 14.0: effective core potentials
    if (r.input.method == "FCI") {
        FCISettings lowest = r.full_ci;  // the group of all points of a scan; of a single geometry: its own
        if (!r.input.scan_coordinate.empty() && !r.full_ci.chosen()) fix_group(lowest, r.molecule, r.input.scan_coordinate, false);
        r.fci_space = fci_space(r.molecule, r.basis, lowest);
        const auto spin = alpha_beta_electrons(r.molecule.electrons(), r.input.multiplicity);
        r.fci_group = choices.name;
        if (spin.first <= r.basis.n_functions) {
            const CSFCounts counts = csf_counts(functions_per_irrep(choices, r.molecule, r.basis), spin.first, spin.second);
            for (std::size_t g = 0; g < choices.irreps.size(); ++g)
                if (counts.csfs[g] > 0.0) r.fci_irreps.push_back(choices.irreps[g]);
        }
    }
    for (const auto& a : r.basis.atoms)
        if (!a.note.empty() && std::find(r.notes.begin(), r.notes.end(), a.note) == r.notes.end())
            r.notes.push_back(a.note);

    CostEstimate& e = r.estimate;
    e.basis_functions = r.basis.n_functions;
    e.shells = static_cast<int>(r.basis.shells.size());
    e.max_l = r.basis.max_l;
    e.unique_eris = unique_eri_count(static_cast<std::size_t>(r.basis.n_functions));
    e.eri_memory_mb = static_cast<double>(e.unique_eris) * 8.0 / (1024.0 * 1024.0);
    e.eri_stored = r.input.memory_mb > 0.0 && e.eri_memory_mb <= r.input.memory_mb;
    e.threads = resolve_threads(r.input.threads);
    e.rhf_seconds =
        estimate_rhf_seconds(r.basis, e.eri_stored, e.threads, expected_scf_iterations(r.molecule.name));
    e.rhf_seconds += atomic_guess_seconds(r.molecule, r.basis, r.input.memory_mb, e.threads);
    // 29.0: the quadratically convergent SCF needs about twice as many Fock builds as DIIS (743 test cases: 23 and 11); after a
    // switch about 30 in addition to the 32 iterations
    const int usual = expected_scf_iterations(r.molecule.name);
    const double pass = estimate_rhf_seconds(r.basis, e.eri_stored, e.threads, 0);  // the stored integrals
    if (r.input.scf_algorithm == "qc") {
        e.qc_seconds = estimate_rhf_seconds(r.basis, e.eri_stored, e.threads, usual) - pass;
        e.rhf_seconds += e.qc_seconds;
    } else if (r.input.scf_fallback != "none") {
        e.switch_seconds = estimate_rhf_seconds(r.basis, e.eri_stored, e.threads, kScfOrdinaryLimit + 30 - usual) - pass;
    }
    if ((r.input.scf_algorithm.empty() ? kDefaultScfAlgorithm : r.input.scf_algorithm) == "ediis") {
        const double n2 = static_cast<double>(e.basis_functions) * e.basis_functions * 8.0 / 1048576.0;
        const double mb = 8.0 * n2 * (r.reference == "RHF" ? 2.0 : r.reference == "UHF" ? 4.0 : 5.0);
        if (mb >= 100.0)
            r.notes.push_back(strprintf("EDIIS keeps up to 8 density and Fock matrices in addition to those of DIIS (%.0f MB).", std::ceil(mb)));
    }
    e.total_seconds = e.rhf_seconds;
    // 28.0 (R-16): the stability analysis of a stable solution costs about as much as kStabilityFockBuilds SCF
    // iterations (the Davidson iterations, whose kinds share one pass over the integrals); an instability adds the
    // SCF iterations of the search. Batch B7 (OI-31): a single point reuses the SCF's stored integrals; where no
    // builder is at hand (jobs) they are computed once more
    if (r.input.scf_stability != "off") {
        e.stability_seconds = estimate_stability_seconds(r.basis, e.eri_stored, e.threads, true);
        e.stability_new_builder_seconds = estimate_stability_seconds(r.basis, e.eri_stored, e.threads, false);
    }
    const auto ab = alpha_beta_electrons(r.molecule.electrons(), r.input.multiplicity);
    if (uses_so_engine(r.input.method, r.reference)) {
        const int nbf = r.basis.n_functions;
        const int on[2] = {ab.first, ab.second}, vn[2] = {nbf - ab.first, nbf - ab.second};
        CostEstimate::SOCost c;
        c.method = method_label(r.input.method, r.reference);
        // 29.0: the spin-orbital engine or the string-based code (method_choice.h)
        const MethodChoice choice = choose_method_code(r.input.method, r.reference, ab.first, ab.second, nbf, nbf,
                                                       static_cast<int>(r.molecule.atoms.size()), 0, r.input.fci_memory_mb,
                                                       largest_shell_pair(r.basis), e.threads);
        c.memory_bytes = choice.memory_mb * 1048576.0;
        const double transformation = 2.0 * estimate_rhf_seconds(r.basis, false, e.threads, 1);
        const double products = transformation_products_seconds(nbf, r.reference == "UHF", e.threads) + (r.reference == "UHF" ? 2.0 * transformation : 0.0);
        const SOSize engine = estimate_so_method(r.input.method, on, vn);
        if (r.input.method != "MP6") c.engine_seconds = so_method_seconds(r.input.method, engine, e.threads) + transformation + products;
        if (choice.code == MethodCode::OccupiedIntegrals) {  // the integrals again in every pass
            const MP2Size sz = estimate_mp2_energy(on, vn, r.reference == "RHF", nbf, largest_shell_pair(r.basis), e.threads, r.input.fci_memory_mb);
            c.passes = sz.passes;
            c.amplitudes = estimate_string_method(r.input.method, on, vn, r.reference == "RHF").amplitudes;
            c.seconds = sz.seconds + sz.passes * transformation;
        } else if (choice.code == MethodCode::Strings) {
            const StringSize sz = estimate_string_method(r.input.method, on, vn, r.reference == "RHF");
            c.strings = true;
            c.amplitudes = sz.amplitudes;
            c.determinants = sz.determinants;
            c.seconds = sz.seconds[0] / e.threads + transformation + products;
        } else {
            c.amplitudes = engine.amplitudes;
            c.seconds = c.engine_seconds;
        }
        const std::string limit = excitation_note(r.input.method, on, vn);
        if (!limit.empty()) r.notes.push_back(limit);
        if (vn[0] <= 0 && vn[1] <= 0) {
            c.feasible = false;
            c.reason = "there are no virtual orbitals to correlate in this basis set";
        } else if (c.memory_bytes / 1048576.0 > r.input.fci_memory_mb) {
            c.feasible = false;
            c.reason = strprintf("%s would need about %s of memory (limit %.1f GB): %s amplitudes%s.", c.method.c_str(),
                              estimate_memory_mb(c.memory_bytes / 1048576.0).c_str(), r.input.fci_memory_mb / 1024.0,
                              thousands_d(c.amplitudes).c_str(),
                              c.passes    ? (" " + mp2_energy_text(c.passes)).c_str()
                              : c.strings ? (", vectors of " + thousands_d(c.determinants) + " determinants").c_str()
                                          : " in dense spin blocks");
        } else if (c.seconds > kMaxCCSeconds) {
            c.feasible = false;
            c.reason = strprintf("%s would take about %s; ΨLab refuses calculations above three days.", c.method.c_str(),
                              human_seconds(c.seconds).c_str());
        }
        e.so = c;
        e.total_seconds += c.seconds;
        if (!c.feasible) {
            r.refusal = c.reason + " Use a smaller basis set or a lower-order method.";
            return r;
        }
        if (e.total_seconds > kLongCalculationSeconds)
            r.warnings.push_back(strprintf("Long calculation: %s with %s amplitudes after %s; about %.1f GB of memory. "
                                        "Estimated time %s on %d threads.",
                                        c.method.c_str(), thousands_d(c.amplitudes).c_str(), r.reference.c_str(),
                                        c.memory_bytes / 1073741824.0, human_seconds(e.total_seconds).c_str(), e.threads));
        return r;
    }
    if (r.input.method == "FCI") {
        const double pass = estimate_rhf_seconds(r.basis, false, e.threads, 1);
        e.fci = estimate_full_ci(*r.fci_space, r.basis.n_functions, ab.first, ab.second, e.threads, r.input.fci_memory_mb, pass);
        e.total_seconds += e.fci->seconds;
        if (!e.fci->feasible) {
            r.refusal = e.fci->reason;
            r.refusal += " Full-CI is feasible only for few electrons in small basis sets: use a smaller basis set or coupled cluster.";
            return r;
        }
        if (e.total_seconds > kLongCalculationSeconds)
            r.warnings.push_back(strprintf("Long calculation: Full-CI with %s determinants in %d orbitals after %s; about %.1f GB of "
                "memory. Estimated time %s on %d threads.",
                thousands(static_cast<std::size_t>(e.fci->determinants)).c_str(), e.fci->orbitals, r.reference.c_str(),
                e.fci->memory_bytes / (1024.0 * 1024.0 * 1024.0), human_seconds(e.total_seconds).c_str(), e.threads));
        return r;
    }
    CCMethod ccm;
    if (coupled_cluster_method(r.input.method, &ccm)) {
        const int nel = r.molecule.electrons();
        const double pass = estimate_rhf_seconds(r.basis, false, e.threads, 1);
        e.cc = estimate_cc(ccm, nel / 2, r.basis.n_functions, r.basis.n_functions, static_cast<double>(e.unique_eris),
                           pass, e.threads, r.input.fci_memory_mb, r.input.memory_mb, largest_shell_pair(r.basis));
        e.total_seconds += e.cc->seconds;
        const int rank = cc_max_rank(ccm);
        if (nel == 2)
            r.notes.push_back(ccm == CCMethod::CCSD ? "For two electrons CCSD is exact (identical to Full-CI)."
                              : ccm == CCMethod::CCSD_T
                                  ? "For two electrons CCSD is exact (identical to Full-CI); the (T) correction is zero."
                                  : "For two electrons CCSD is exact (identical to Full-CI); triple and quadruple "
                                    "excitations vanish, so CCSDT and CCSDTQ give the CCSD energy.");
        else if (nel == 4 && rank == 4)
            r.notes.push_back("For four electrons CCSDTQ is exact (identical to Full-CI).");
        if (!e.cc->feasible) {
            r.refusal = e.cc->reason;
            if (rank >= 3) r.refusal += " Use a smaller basis set, or CCSD(T).";
            else r.refusal += " Use a smaller basis set.";
            return r;
        }
        if (e.total_seconds > kLongCalculationSeconds)
            r.warnings.push_back(strprintf("Long calculation: %s with %s amplitudes (%d occupied, %d virtual orbitals) after RHF; about %.1f GB "
                "of memory. Estimated time %s on %d threads.",
                e.cc->method.c_str(), thousands_d(e.cc->amplitudes).c_str(), e.cc->occupied, e.cc->virtuals,
                e.cc->memory_bytes / (1024.0 * 1024.0 * 1024.0), human_seconds(e.total_seconds).c_str(), e.threads));
        return r;
    }
    if (e.rhf_seconds > kLongCalculationSeconds)
        r.warnings.push_back(strprintf("Long calculation: %d basis functions (up to %c functions); %s two-electron integrals %s. "
            "Estimated time %s on %d threads.",
            e.basis_functions, angular_letter(e.max_l), thousands(e.unique_eris).c_str(),
            e.eri_stored ? strprintf("kept in memory (%.0f MB)", e.eri_memory_mb).c_str()
                         : strprintf("recomputed in every SCF iteration (storing them would need %s)",
                                  estimate_memory_mb(e.eri_memory_mb).c_str())
                               .c_str(),
            human_seconds(e.rhf_seconds).c_str(), e.threads));
    return r;
}

void run_molecular(MolecularResult& r, const RHFProgress& progress, const FCIProgress& fci_progress,
                   const CCProgress& cc_progress) {
    if (!r.refusal.empty()) throw std::runtime_error(r.refusal);
    // 28.0: following an instability may change the reference (RHF -> UHF): the general path
    if (r.reference != "RHF" || uses_so_engine(r.input.method, r.reference) || r.input.scf_stability == "follow") {
        // 15.0: open shells and the methods of the spin-orbital engine
        ElectronicOptions eo;
        eo.threads = r.input.threads;
        eo.memory_mb = r.input.memory_mb;
        eo.fci_memory_mb = r.input.fci_memory_mb;
        eo.scf_max_iter = r.input.max_iter;
        eo.scf_energy_tol = r.input.energy_tol;
        eo.scf_gradient_tol = r.input.gradient_tol;
        // 28.0 (B10, OI-45): the single point (text version and app) converges coupled cluster to
        // max |t_new - t| < 1e-9, on every reference, as the derivative jobs do (ElectronicOptions,
        // gradient.h): this path and the closed-shell path below (which until B10 took the CCOptions
        // default 1e-8 of cc.h) set it. R-34 documented 1e-8 here; with 1e-9, 23 of the 26 coupled-
        // cluster single points of the CI tests are unchanged (|dE| < energy_tol stops them later), 3
        // take 2 more iterations (energy change at most 8.2e-10 E_h); the CC time of all 26 together
        // did not change measurably (1 thread). The output prints the thresholds used
        // ("max |t_new - t| < ...").
        eo.cc_amplitude_tol = 1.0e-9;
        eo.reference = r.reference;
        eo.multiplicity = r.input.multiplicity;
        eo.scf_stability = r.input.scf_stability;
        if (!r.input.scf_algorithm.empty()) eo.scf_algorithm = r.input.scf_algorithm;
        if (!r.input.scf_fallback.empty()) eo.scf_fallback = r.input.scf_fallback;
        eo.full_ci = r.full_ci;
        ElectronicCallbacks cb;
        cb.scf = progress;
        cb.fci = fci_progress;
        cb.cc = cc_progress;
        SinglePoint sp = run_single_point(r.molecule, r.basis, r.input.method, eo, nullptr, cb);
        r.rhf = sp.rhf;
        r.so = sp.so;
        r.fci = sp.fci;
        r.cc = sp.cc;
        r.stability = sp.stability;
        r.reference = sp.rhf.reference;
        if (r.rhf->removed_functions > 0)
            r.warnings.push_back(strprintf("%d near-linearly dependent combination(s) of basis functions removed "
                                        "(overlap eigenvalues below %.0e).",
                                        r.rhf->removed_functions, 1.0e-7));
        for (const auto& w : sp.warnings) r.warnings.push_back(w);
        r.report = molecular_report(r);
        return;
    }
    RHFOptions opt;
    opt.max_iter = r.input.max_iter;
    opt.energy_tol = r.input.energy_tol;
    opt.gradient_tol = r.input.gradient_tol;
    opt.threads = r.input.threads;
    opt.memory_limit_mb = r.input.memory_mb;
    if (!r.input.scf_algorithm.empty()) opt.algorithm = r.input.scf_algorithm;
    if (!r.input.scf_fallback.empty()) opt.fallback = r.input.scf_fallback;
    // 28.0 (batch B7, OI-31): the SCF's FockBuilder is kept for the stability analysis, which then computes no
    // two-electron integral again; it is freed after the analysis, before the transformations below build their own
    FockSlot fock;
    r.rhf = run_scf(r.molecule, r.basis, opt, progress, r.input.scf_stability == "check" ? &fock : nullptr);
    if (r.rhf->removed_functions > 0)
        r.warnings.push_back(strprintf("%d near-linearly dependent combination(s) of basis functions removed "
                                    "(overlap eigenvalues below %.0e).",
                                    r.rhf->removed_functions, opt.lindep_tol));
    for (const auto& w : scf_warnings(*r.rhf)) r.warnings.push_back(w);
    if (r.rhf->converged && r.input.scf_stability == "check") {  // 28.0 (R-16)
        r.stability = scf_stability(r.molecule, r.basis, *r.rhf, opt, "check", 4, fock.get());
        for (const auto& w : r.stability->warnings) r.warnings.push_back(w);
    }
    fock.reset();
    if (r.input.method == "FCI" && r.rhf->converged) {
        FCIOptions fo;
        fo.threads = r.input.threads;
        fo.memory_limit_mb = r.input.fci_memory_mb;
        fo.known_energy = known_determinant_energy(*r.rhf, r.stability);
        r.fci = run_full_ci(r.molecule, r.basis, *r.rhf, r.full_ci, fo, {}, false, fci_progress).result;
        for (const auto& w : full_ci_warnings(*r.fci, *r.rhf, r.stability)) r.warnings.push_back(w);
        if (!r.fci->converged)
            r.warnings.push_back(strprintf("The Full-CI (Davidson) did not converge in %d iterations.", r.fci->iterations));
    }
    CCMethod ccm;
    if (coupled_cluster_method(r.input.method, &ccm) && r.rhf->converged) {
        CCOptions co;
        co.threads = r.input.threads;
        co.memory_limit_mb = r.input.fci_memory_mb;
        co.eri_memory_mb = r.input.memory_mb;
        co.amplitude_tol = 1.0e-9;  // 28.0 (B10, OI-45): as above (until B10 the CCOptions default 1e-8)
        const int nocc = r.rhf->n_occupied;
        const auto t0 = std::chrono::steady_clock::now();
        if (cc_max_rank(ccm) == 2) {
            const CCIntegrals ints = cc_integrals_from_ao(r.basis, r.rhf->H, r.rhf->C, nocc, r.input.threads);
            auto ladder = make_ao_ladder(r.basis, r.rhf->C, nocc, r.input.threads, r.input.memory_mb);
            const double transform = seconds_since(t0);
            r.cc = run_ccsd_closed_shell(ints, *ladder, r.rhf->total_energy, ccm == CCMethod::CCSD_T, co, cc_progress);
            r.cc->transform_seconds = transform;
        } else {
            const MOIntegrals mo = transform_to_mo(r.basis, r.rhf->H, r.rhf->C, r.input.threads);
            const double transform = seconds_since(t0);
            r.cc = run_cc_spin_orbital(mo, nocc, cc_max_rank(ccm), r.rhf->nuclear_repulsion, co, cc_progress);
            r.cc->transform_seconds = transform;
            // Report against the SCF energy (the same determinant; equal to ~1e-10 E_h).
            r.cc->reference_energy = r.rhf->total_energy;
            r.cc->cc_energy = r.cc->reference_energy + r.cc->correlation_energy;
            r.cc->total_energy = r.cc->cc_energy;
        }
        if (!r.cc->converged)
            r.warnings.push_back(strprintf("The %s iterations did not converge in %d iterations.", r.cc->method.c_str(),
                                        r.cc->iterations));
        if (ccm == CCMethod::CCSD_T && !r.cc->converged)
            r.warnings.push_back("The (T) correction was not computed because CCSD did not converge.");
    }
    r.report = molecular_report(r);
}

std::string molecular_report(const MolecularResult& r) {
    const int level = r.input.print_level;
    if (level <= 0) return "";
    const std::string rule(78, '=');
    const Molecule& mol = r.molecule;
    std::string s;
    const std::string scf_name = r.reference == "UHF" ? "unrestricted Hartree–Fock"
                                 : r.reference == "ROHF" ? "restricted open-shell Hartree–Fock"
                                                          : "restricted Hartree–Fock";
    s += std::string("\xCE\xA8Lab \xE2\x80\x93 ") + scf_name +
         (r.input.method == "FCI" ? " and Full-CI"
                                  : (r.input.method == "RHF" ? "" : " and " + method_label(r.input.method, r.reference))) +
         "\n" + rule + "\n";
    s += strprintf("Molecule        %s, %d electrons%s, %s (charge %d, multiplicity %d)\n", mol.display_name().c_str(),
                mol.electrons(),
                mol.core_electrons() ? strprintf(" (and %d core electrons in ECPs)", mol.core_electrons()).c_str() : "",
                r.input.multiplicity == 1 ? "closed shell" : "open shell", mol.charge, r.input.multiplicity);
    if (mol.custom)
        s += "Title           " + (mol.title.empty() ? std::string("(none)") : mol.title) + "\n" +
             strprintf("Geometry        %zu atoms from Cartesian coordinates\n", mol.atoms.size());
    else if (mol.name == "H2O2")
        s += "Geometry        R(O–O) = " + angstrom_bohr(r.input.r_oo) + ", R(O–H) = " + angstrom_bohr(r.input.R) +
             strprintf(", angle O–O–H = %.4f deg, dihedral H–O–O–H = %.4f deg\n", r.input.angle, r.input.dihedral);
    else if (mol.name == "NH3")
        s += "Geometry        R(N–H) = " + angstrom_bohr(r.input.R) + strprintf(", angle H–N–H = %.4f deg (C3v)\n", r.input.angle);
    else if (mol.name == "H2O")
        s += "Geometry        R(O–H) = " + angstrom_bohr(r.input.R) + strprintf(", angle H–O–H = %.4f deg\n", r.input.angle);
    else if (mol.name == "LiH")
        s += "Geometry        R(Li–H) = " + angstrom_bohr(r.input.R) + "\n";
    else if (mol.name == "HeH+")
        s += "Geometry        R(He–H) = " + angstrom_bohr(r.input.R) + "\n";
    else
        s += "Geometry        R(H–H) = " + angstrom_bohr(r.input.R) + "\n";
    s += "Cartesian coordinates (bohr)\n";
    for (const Atom& a : mol.atoms)
        s += strprintf("    %-2s  %16.10f  %16.10f  %16.10f\n", a.symbol.c_str(), a.position[0], a.position[1],
                    a.position[2]);
    s += strprintf("Nuclear repulsion energy  %20.10f E_h\n\n", mol.nuclear_repulsion());

    const BasisSet& b = r.basis;
    s += "Basis set       " + b.name + " (" + basis_function_types(b.name) + "; " + basis_set_source(b.name) + ", Gaussian94 format)\n";
    int width = 13;  // 14.0: names up to "6-311++G(3df,3pd)"
    for (const auto& a : b.atoms) width = std::max(width, static_cast<int>(a.basis.size()));
    std::vector<std::string> seen;
    for (const auto& a : b.atoms) {
        if (std::find(seen.begin(), seen.end(), a.symbol) != seen.end()) continue;
        seen.push_back(a.symbol);
        s += strprintf("    %-2s  %-*s %-16s -> %-16s %4d functions%s\n", a.symbol.c_str(), width, a.basis.c_str(),
                    a.primitives.c_str(), a.contraction.c_str(), a.functions,
                    a.ecp.empty() ? "" : (", " + a.ecp).c_str());
    }
    for (const auto& n : r.notes) s += "    Note: " + n + "\n";
    if (b.ecp_electrons > 0)
        s += strprintf("    Effective core potentials (ECPn: n core electrons replaced): %d core electrons; the\n"
                    "    nuclear charges are Z less the core electrons\n",
                    b.ecp_electrons);
    s += strprintf("    %d basis functions, %zu shells, highest angular momentum %c (l = %d)\n", b.n_functions,
                b.shells.size(), angular_letter(b.max_l), b.max_l);
    const CostEstimate& e = r.estimate;
    s += strprintf("    two-electron integrals: %s unique, ", thousands(e.unique_eris).c_str());
    s += e.eri_stored ? strprintf("kept in memory (%.1f MB)\n", e.eri_memory_mb)
                      : strprintf("integral-direct (storing them would need %s)\n", estimate_memory_mb(e.eri_memory_mb).c_str());
    if (e.fci) {
        const FCISize& f = *e.fci;
        s += strprintf("    Full-CI: %d electrons (%d alpha, %d beta) in %d orbitals, %s x %s = %s determinants,\n"
                    "             about %s of memory, estimated time %s\n",
                    f.alpha + f.beta, f.alpha, f.beta, f.orbitals, thousands_d(f.alpha_strings).c_str(),
                    thousands_d(f.beta_strings).c_str(), thousands_d(f.determinants).c_str(),
                    estimate_memory_mb(f.memory_bytes / (1024.0 * 1024.0)).c_str(), human_seconds(e.total_seconds).c_str());
        if (!f.representations.empty())
            s += strprintf("             %s configuration state functions; %s of %s: %s determinants\n", thousands_d(f.csfs).c_str(),
                           r.full_ci.chosen() ? ("representation " + r.full_ci.irrep).c_str() : "largest representation", f.group.c_str(),
                           thousands_d(f.largest).c_str());
        if (r.fci_irreps.size() > 1) s += "             " + fci_choices_text(r.fci_group, r.fci_irreps) + "\n";
    }
    if (e.cc) {
        const CCSize& c = *e.cc;
        s += strprintf("    %s: %d occupied, %d virtual orbitals, %s amplitudes, about %s of memory,\n"
                    "             estimated time %s\n",
                    c.method.c_str(), c.occupied, c.virtuals, thousands_d(c.amplitudes).c_str(),
                    estimate_memory_mb(c.memory_bytes / (1024.0 * 1024.0)).c_str(), human_seconds(e.total_seconds).c_str());
    }
    if (e.so)
        s += strprintf("    %s: %s amplitudes%s, about %s of memory, estimated time %s\n",
                    e.so->method.c_str(), thousands_d(e.so->amplitudes).c_str(),
                    e.so->passes    ? (" " + mp2_energy_text(e.so->passes)).c_str()
                    : e.so->strings ? (", vectors of " + thousands_d(e.so->determinants) + " determinants (string-based code)").c_str()
                                    : " (dense spin blocks)",
                    estimate_memory_mb(e.so->memory_bytes / 1048576.0).c_str(), human_seconds(e.total_seconds).c_str());
    for (const auto& w : r.warnings) s += "Warning: " + w + "\n";
    if (!r.refusal.empty()) s += "NOT POSSIBLE: " + r.refusal + "\n";
    if (!r.rhf) return s;

    const RHFResult& h = *r.rhf;
    s += strprintf("    overlap matrix: smallest eigenvalue %.3e; %s\n", h.smallest_overlap_eigenvalue,
                h.removed_functions ? strprintf("%d functions removed", h.removed_functions).c_str()
                                    : "no functions removed");
    const char* guess = h.guess == "sad"        ? "superposition of atomic densities (SAD)"
                        : h.guess == "orbitals" ? "orbitals of the previous geometry"
                                                : "core-Hamiltonian guess";
    s += strprintf("\nSCF             %s, %s\n", guess,
                h.algorithm == "ediis" ? "EDIIS and DIIS (up to 8 Fock matrices)"
                : h.algorithm == "qc"  ? "quadratically convergent (QC)"
                                       : "DIIS (up to 8 Fock matrices)");
    s += strprintf("    converged when |dE| < %.1e E_h and max |X'(FPS - SPF)X| < %.1e\n", r.input.energy_tol,
                r.input.gradient_tol);
    if (level >= 2) {
        s += "    iter        total energy (E_h)        dE (E_h)      gradient\n";
        for (const auto& it : h.history)
            s += it.note + strprintf("    %4d  %24.12f  %14.3e  %12.3e%s\n", it.iteration, it.energy, it.delta_e, it.gradient,
                                     scf_step_mark(it).c_str());
    }
    s += h.converged ? strprintf("    SCF converged in %d iterations\n", h.iterations)
                     : strprintf("    SCF NOT converged after %d iterations\n", h.iterations);
    s += scf_algorithm_note(h);
    s += strprintf("    time: integrals %.2f s, SCF %.2f s, %d threads\n\n", h.integral_seconds, h.scf_seconds, h.threads);

    if (h.open_shell())
        s += strprintf("Spin            %d alpha, %d beta electrons; <S^2> = %.6f (S(S+1) = %.6f)\n\n", h.n_alpha, h.n_beta,
                    h.s2, h.s2_exact);
    s += "Energies (E_h)\n";
    s += strprintf("    total energy (%s)%*s%20.10f\n", r.reference.c_str(), static_cast<int>(11 - r.reference.size()), "",
                h.total_energy);
    s += strprintf("    electronic energy         %20.10f\n", h.electronic_energy);
    s += strprintf("    nuclear repulsion         %20.10f\n", h.nuclear_repulsion);
    s += strprintf("    kinetic energy            %20.10f\n", h.kinetic_energy);
    s += strprintf("    nuclear attraction        %20.10f\n", h.nuclear_attraction_energy);
    s += strprintf("    electron repulsion        %20.10f\n", h.two_electron_energy);
    s += strprintf("    virial ratio -V/T         %20.10f\n\n", h.virial_ratio);
    if (r.stability) s += r.stability->text.substr(1) + "\n";  // 28.0 (R-16)

    auto orbitals = [&](const std::vector<double>& eps, int nocc, const std::string& title) {
        std::string t;
        const int nshow = level >= 2 ? static_cast<int>(eps.size()) : std::min(static_cast<int>(eps.size()), nocc + 5);
        t += strprintf("%s (E_h), %d occupied (*)%s\n", title.c_str(), nocc,
                    nshow < static_cast<int>(eps.size()) ? ", lowest virtual orbitals" : "");
        for (int k = 0; k < nshow; ++k) {
            t += strprintf("  %4d%s %15.8f", k + 1, k < nocc ? "*" : " ", eps[k]);
            t += (k % 4 == 3 || k + 1 == nshow) ? "\n" : "";
        }
        if (nocc >= 1 && nocc < static_cast<int>(eps.size()))
            t += strprintf("    HOMO %.8f E_h, LUMO %.8f E_h, gap %.8f E_h\n", homo_energy(eps, nocc), lumo_energy(eps, nocc),
                        lumo_energy(eps, nocc) - homo_energy(eps, nocc));
        return t;
    };
    if (h.reference == "UHF") {
        s += orbitals(h.orbital_energies, h.n_alpha, "Alpha orbital energies");
        s += orbitals(h.orbital_energies_b, h.n_beta, "Beta orbital energies");
    } else if (h.reference == "ROHF") {
        s += orbitals(h.orbital_energies, h.n_alpha,
                      strprintf("ROHF orbital energies (Roothaan effective Fock matrix; %d doubly, %d singly occupied)",
                             h.n_beta, h.n_alpha - h.n_beta));
    } else {
        s += orbitals(h.orbital_energies, h.n_occupied, "Orbital energies");
    }
    if (r.fci) s += fci_section_impl(*r.fci, h.total_energy, h.reference, level);
    if (r.cc) s += cc_section_impl(*r.cc, level);
    if (r.so) s += so_report_section(*r.so, level);
    return s;
}

}  // namespace psilab
