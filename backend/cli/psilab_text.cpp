#include "psilab_text.h"

#include <fstream>
#include <iterator>

#include <sys/stat.h>

#include "psilab/molecule.h"
#include "psilab/helpers.h"
#include "psilab/output.h"
#include "psilab/rhf.h"
#include "psilab/scf_stability.h"
#include "psilab/structure_file.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace psilab {

namespace {

std::string trim(const std::string& s) {
    const auto b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) return "";
    const auto e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}

std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

// Keys compare case-insensitively, ignoring '_', '-' and '(' ')' spacing variants.
std::string normalize_key(const std::string& key) {
    std::string out;
    for (char c : lower(key))
        if (c != '_' && c != '-' && c != ' ' && c != '\t') out += c;
    return out;
}

[[noreturn]] void fail(int line, const std::string& message) {
    throw std::runtime_error("line " + std::to_string(line) + ": " + message);
}

double parse_number(const std::string& text, int line, const std::string& key) {
    const std::string t = trim(text);
    char* end = nullptr;
    const double v = std::strtod(t.c_str(), &end);
    if (t.empty() || end == t.c_str() || *end != '\0' || !std::isfinite(v))
        fail(line, "'" + key + "' needs a number, got '" + t + "'");
    return v;
}

bool parse_bool(const std::string& text, int line, const std::string& key) {
    const std::string t = lower(trim(text));
    if (t == "yes" || t == "true" || t == "on" || t == "1") return true;
    if (t == "no" || t == "false" || t == "off" || t == "0") return false;
    fail(line, "'" + key + "' must be yes or no, got '" + trim(text) + "'");
}

int parse_basis(const std::string& text, int line) {
    std::string t;
    for (char c : lower(trim(text)))
        if (c != '-' && c != ' ') t += c;
    if (t == "sto1g" || t == "1") return 1;
    if (t == "sto2g" || t == "2") return 2;
    if (t == "sto3g" || t == "3") return 3;
    fail(line, "basis must be STO-1G, STO-2G or STO-3G (Szabo–Ostlund) or a basis set of the library "
               "(6-31G ..., 6-311G ..., (aug-)cc-pVXZ, (aug-)cc-pCVXZ, def2-...), got '" + trim(text) + "'");
}

// "1.4632", "1.4632 bohr", "0.7743 angstrom", "0.7743 Å" -> bohr
double parse_length(const std::string& text, int line) {
    std::istringstream in(trim(text));
    std::string number, unit, extra;
    in >> number >> unit >> extra;
    if (!extra.empty()) fail(line, "R has unexpected text '" + extra + "'");
    const double v = parse_number(number, line, "R");
    const std::string u = lower(unit);
    if (u.empty() || u == "bohr" || u == "a0" || u == "au") return v;
    if (u == "angstrom" || u == "ang" || u == "a" || unit == "\xC3\x85" /* Å */ ||
        unit == "\xE2\x84\xAB" /* Å (angstrom sign) */)
        return v / kBohrToAngstrom;
    fail(line, "unknown length unit '" + unit + "' (use bohr or angstrom)");
}

std::string basis_name(int n) { return "STO-" + std::to_string(n) + "G"; }

std::string length_both(double bohr, int decimals) {
    return psilab::strprintf("%.*f \xC3\x85 (%.*f bohr)", decimals, bohr * kBohrToAngstrom, decimals, bohr);
}

std::string summary_text(const psilab::Output& out) {
    const psilab::Input& in = out.input;
    std::vector<std::string> lines;
    lines.push_back("\xCE\xA8Lab \xE2\x80\x93 HeH+ (" + basis_name(in.nGaussians) + ")");
    lines.push_back("R = " + length_both(in.R, 4) +
                    psilab::strprintf(", zeta(He) = %.4f, zeta(H) = %.4f, %s erf", in.zeta1, in.zeta2,
                           in.exactErf ? "exact" : "Abramowitz–Stegun"));
    if (out.hf) {
        const auto& hf = *out.hf;
        lines.push_back("");
        lines.push_back("Hartree–Fock");
        lines.push_back(psilab::strprintf("  converged:            %s (%d iterations)", hf.converged ? "yes" : "no",
                               hf.iterations));
        lines.push_back(psilab::strprintf("  electronic energy:    %.8f E_h", hf.electronic_energy));
        lines.push_back(psilab::strprintf("  nuclear repulsion:    %.8f E_h", hf.nuclear_repulsion));
        lines.push_back(psilab::strprintf("  total energy:         %.8f E_h", hf.total_energy));
        if (hf.orbital_energies.size() >= 2) {
            std::string e;
            for (std::size_t i = 0; i < hf.orbital_energies.size(); ++i)
                e += (i ? ", " : "") + psilab::strprintf("%.8f", hf.orbital_energies[i]);
            lines.push_back("  orbital energies:     " + e + " E_h");
        }
    }
    if (out.fci) {
        const auto& fci = *out.fci;
        lines.push_back("");
        lines.push_back("Full-CI");
        lines.push_back(psilab::strprintf("  total energy:         %.8f E_h", fci.total_energy));
        lines.push_back(psilab::strprintf("  correlation energy:   %.8f E_h", fci.correlation_energy));
        for (std::size_t i = 0; i < fci.states.size(); ++i)
            lines.push_back(psilab::strprintf("  state %zu: %.8f E_h  <S^2> = %.4f  %s", i + 1, fci.states[i].energy,
                                   fci.states[i].S2, fci.states[i].spin.c_str()));
        for (const auto& w : fci.singlet_weights)
            lines.push_back(psilab::strprintf("  weight %s: %.6f", w.configuration.c_str(), w.weight));
    }
    if (!out.error.empty()) {
        lines.push_back("");
        lines.push_back("Error: " + out.error);
    }
    std::string s;
    for (std::size_t i = 0; i < lines.size(); ++i) s += (i ? "\n" : "") + lines[i];
    return s;
}

}  // namespace

std::string input_echo_text(const Settings& settings) {
    // The input of the job as it was understood (defaults filled in).
    psilab::Input in = settings.input;
    in.job = psilab::canonical_job_type(in.job);
    std::string s = psilab::input_echo(in);
    if (!settings.sourceText.empty()) {
        s += "\n    Input file as given:\n";
        std::istringstream lines(settings.sourceText);
        std::string l;
        while (std::getline(lines, l)) s += "    | " + l + "\n";
    }
    return s;
}

bool read_text_file(const std::string& path, std::string& text, std::string& error) {
    struct stat st;
    if (::stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode)) {
        error = "cannot read " + path + ": it is a directory";
        return false;
    }
    std::ifstream f(path, std::ios::binary);
    if (!f) {
        error = "cannot open " + path;
        return false;
    }
    try {
        text.assign((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    } catch (const std::exception& e) {
        error = "cannot read " + path + ": " + e.what();
        return false;
    }
    if (f.bad()) {
        error = "cannot read " + path;
        return false;
    }
    return true;
}

Settings parse_input_text(const std::string& text, const std::string& base_directory) {
    struct Entry {
        std::string key, value;
        int line = 0;
    };
    // Canonical key for every accepted spelling.
    auto canonical_key = [](const std::string& k) -> std::string {
        if (k == "molecule") return "molecule";
        if (k == "basis" || k == "basisset") return "basis";
        if (k == "r" || k == "bondlength") return "R";
        if (k == "angle" || k == "bondangle" || k == "hoh" || k == "ooh" || k == "hnh") return "angle";
        if (k == "roo" || k == "oo") return "R_OO";
        if (k == "dihedral" || k == "hooh" || k == "torsion") return "dihedral";
        if (k == "method") return "method";
        if (k == "zetahe" || k == "zeta1") return "zeta_He";
        if (k == "zetah" || k == "zeta2") return "zeta_H";
        if (k == "exacterf") return "exact_erf";
        if (k == "scan") return "scan";
        if (k == "scanstep") return "scan_step";
        if (k == "scanstart") return "scan_start";
        if (k == "tshessian" || k == "tsfc") return "ts_hessian";
        if (k == "eigentest") return "eigen_test";
        if (k == "hessian") return "hessian";
        if (k == "initialhessian") return "initial_hessian";
        if (k == "threads") return "threads";
        if (k == "memory" || k == "memorymb") return "memory";
        if (k == "fcimemory" || k == "fcimemorymb") return "fci_memory";
        if (k == "basisdir" || k == "basisdirectory") return "basis_dir";
        if (k == "job" || k == "jobtype") return "job";
        if (k == "spmethod") return "sp_method";
        if (k == "spbasis" || k == "spbasisset") return "sp_basis";
        if (k == "temperature" || k == "t") return "temperature";
        if (k == "pressure" || k == "p") return "pressure";
        if (k == "optconvergence" || k == "convergence") return "opt_convergence";
        if (k == "maxsteps" || k == "optmaxsteps") return "max_steps";
        if (k == "geometry" || k == "geometryfile" || k == "structure" || k == "xyz" || k == "coordinates") return "geometry";
        if (k == "charge") return "charge";
        if (k == "multiplicity" || k == "mult" || k == "spin") return "multiplicity";
        if (k == "title" || k == "name") return "title";
        if (k == "reference" || k == "ref" || k == "scfreference" || k == "scf") return "reference";
        if (k == "szaboostlund" || k == "sto") return "szabo_ostlund";
        if (k == "opthessian" || k == "optfc" || k == "fc") return "opt_hessian";
        if (k == "recalcfc" || k == "recalc") return "recalc_fc";
        if (k == "optalgorithm" || k == "algorithm" || k == "optstep") return "opt_algorithm";
        if (k == "scfstability" || k == "stability") return "scf_stability";  // 28.0 (R-16)
        if (k == "scfconvergence") return "scf_convergence";                 // 28.0 (B9, OI-40)
        if (k == "scfalgorithm") return "scf_algorithm";                     // 29.0
        if (k == "scffallback") return "scf_fallback";
        if (k == "fciirrep" || k == "irrep" || k == "representation") return "fci_irrep";  // 29.0
        if (k == "fcialgorithm") return "fci_algorithm";
        return "";
    };
    std::map<std::string, Entry> entries;
    std::string inlineXYZ;  // 19.0: the atoms of a '* xyz' block, as an XYZ file
    std::vector<int> inlineAtomLines;  // the input-file line of each of its atoms
    int inlineLine = 0;     // the line of the geometry block (0: none)
    std::istringstream in(text);
    std::string raw;
    int line = 0;
    while (std::getline(in, raw)) {
        ++line;
        if (line == 1 && raw.size() >= 3 && raw.compare(0, 3, "\xEF\xBB\xBF") == 0) raw.erase(0, 3);  // BOM
        const auto hash = raw.find('#');
        const std::string content = trim(hash == std::string::npos ? raw : raw.substr(0, hash));
        if (content.empty()) continue;
        // 19.0: ORCA's geometry blocks
        //   * xyz <charge> <multiplicity>        the atoms on the following lines (element x y z, Å), up to a line '*'
        //   * xyzfile <charge> <multiplicity> <file.xyz>   the atoms from a structure file (as geometry = file)
        // both mean molecule = custom with this charge and multiplicity
        if (content[0] == '*') {
            const int blockLine = line;  // the line of '* xyz' / '* xyzfile'
            std::istringstream words(content.substr(1));
            std::string kind, file, extra;
            long charge = 0, mult = 0;
            words >> kind;
            for (auto& c : kind) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            if (kind != "xyz" && kind != "xyzfile")
                fail(line, "a geometry block starts with '* xyz <charge> <multiplicity>' or "
                           "'* xyzfile <charge> <multiplicity> <file.xyz>', got '" + content + "'");
            if (!(words >> charge >> mult)) fail(line, "'* " + kind + "' needs the charge and the multiplicity, e.g. '* " + kind + " 0 1'");
            if (mult < 1) fail(line, "the multiplicity must be 1 or more, got " + std::to_string(mult));
            if (kind == "xyzfile") {
                std::getline(words >> std::ws, file);
                file = trim(file);
                if (file.empty()) fail(line, "'* xyzfile' needs the structure file, e.g. '* xyzfile 0 1 water.xyz'");
            } else if (words >> extra) {
                fail(line, "unexpected '" + extra + "' after '* xyz " + std::to_string(charge) + " " + std::to_string(mult) + "'");
            }
            for (const char* k : {"geometry", "charge", "multiplicity"})
                if (entries.count(k)) fail(line, std::string("the geometry block sets '") + k + "', which is given before (line " +
                                                     std::to_string(entries[k].line) + ")");
            if (inlineLine) fail(line, "a second geometry block (the first is on line " + std::to_string(inlineLine) + ")");
            if (kind == "xyz") {
                std::vector<std::string> atoms;
                bool closed = false;
                while (std::getline(in, raw)) {
                    ++line;
                    const auto h = raw.find('#');
                    const std::string a = trim(h == std::string::npos ? raw : raw.substr(0, h));
                    if (a.empty()) continue;
                    if (a == "*") {
                        closed = true;
                        break;
                    }
                    atoms.push_back(a);
                    inlineAtomLines.push_back(line);
                }
                if (!closed) fail(blockLine, "the geometry block has no closing line '*'");
                if (atoms.empty()) fail(blockLine, "the geometry block has no atoms");
                inlineXYZ = std::to_string(atoms.size()) + "\n\n";
                for (const auto& a : atoms) inlineXYZ += a + "\n";
            }
            inlineLine = blockLine;
            entries["geometry"] = Entry{"geometry", kind == "xyz" ? std::string("(input file)") : file, blockLine};
            entries["charge"] = Entry{"charge", std::to_string(charge), blockLine};
            entries["multiplicity"] = Entry{"multiplicity", std::to_string(mult), blockLine};
            continue;
        }
        const auto eq = content.find_first_of("=:");
        if (eq == std::string::npos) fail(line, "expected 'key = value', got '" + content + "'");
        const std::string key = trim(content.substr(0, eq));
        const std::string value = trim(content.substr(eq + 1));
        if (value.empty()) fail(line, "'" + key + "' has no value");
        const std::string k = canonical_key(normalize_key(key));
        if (k.empty())
            fail(line, "unknown key '" + key +
                           "' (known: molecule, basis, R, angle, R_OO, dihedral, method, job, sp_method, sp_basis, temperature, "
                           "pressure, opt_convergence, max_steps, scan, scan_start, ts_hessian, opt_hessian, recalc_fc, opt_algorithm, eigen_test, "
                           "hessian, initial_hessian, zeta_He, zeta_H, exact_erf, scan_step, szabo_ostlund, threads, memory, "
                           "fci_memory, basis_dir, geometry, charge, multiplicity, reference, title, scf_stability, scf_convergence, "
                           "fci_irrep, fci_algorithm, scf_algorithm, scf_fallback)");
        if (entries.count(k) && inlineLine && (k == "geometry" || k == "charge" || k == "multiplicity"))
            fail(line, "'" + key + "' is already set by the geometry block on line " + std::to_string(inlineLine));
        if (entries.count(k)) fail(line, "'" + key + "' is given twice");
        entries[k] = Entry{key, value, line};
    }

    Settings s;
    std::string molecule = "HeH+";
    if (inlineLine && !entries.count("molecule")) entries["molecule"] = Entry{"molecule", "custom", inlineLine};
    if (inlineLine && psilab::canonical_molecule_name(entries["molecule"].value) != "custom")
        fail(entries["molecule"].line, "a geometry block ('* xyz' or '* xyzfile') goes with molecule = custom, got molecule = " +
                                           entries["molecule"].value);
    if (entries.count("molecule")) {
        const Entry& e = entries["molecule"];
        molecule = psilab::canonical_molecule_name(e.value);
        if (molecule.empty()) {
            // 15.0: the atoms H-Ar and the molecules of the menu (H2+, H3+, H5+, N2, O2, F2, Cl2, NO, NO2, CO, CO2, N2O, H2CO, CH4)
            if (const psilab::MoleculePreset* pr = psilab::find_molecule_preset(e.value)) molecule = pr->key;
        }
        if (molecule.empty()) {
            std::string list;
            for (const auto& pr : psilab::molecule_presets()) list += ", " + pr.key;
            fail(e.line, "molecule must be HeH+, H2, LiH, H2O, H2O2, NH3, custom" + list + ", got '" + e.value + "'");
        }
    }
    s.input.molecule = molecule;
    const bool preset = psilab::find_molecule_preset(molecule) != nullptr && psilab::canonical_molecule_name(molecule).empty();
    if (molecule != "HeH+" && molecule != "custom" && !preset) s.input.angle = psilab::default_angle(molecule);
    const bool custom = molecule == "custom";
    std::string routeMethod, routeFile;  // 28.0 (R-24): the method/basis of a Gaussian route
    if (custom) {
        // 9.0: the atoms from a structure file (.xyz or Gaussian .gjf/.com), relative to the input file
        if (!entries.count("geometry"))
            fail(entries["molecule"].line, "molecule = custom needs 'geometry = <file.xyz or file.gjf>'");
        const Entry& e = entries["geometry"];
        std::string path = e.value;
        std::string content;
        if (!inlineXYZ.empty()) {
            // 19.0: the atoms of the '* xyz' block
            path = "geometry block (line " + std::to_string(e.line) + ").xyz";
            content = inlineXYZ;
        } else {
            if (path.size() >= 2 && (path.front() == '"' || path.front() == '\'') && path.back() == path.front())
                path = path.substr(1, path.size() - 2);
            if (!path.empty() && path[0] != '/' && !base_directory.empty()) path = base_directory + "/" + path;
            std::string why;
            if (!read_text_file(path, content, why))
                fail(e.line, why.rfind("cannot open", 0) == 0 ? "cannot open the structure file " + path : why);
        }
        psilab::StructureFile sf;
        try {
            sf = psilab::parse_structure_file(content, path);
        } catch (const std::exception& ex) {
            // 19.0: an error in a '* xyz' block names the line of the input file (the XYZ text has two
            // header lines before the atoms)
            int n = 0;
            const std::string what = ex.what();
            if (!inlineXYZ.empty() && std::sscanf(what.c_str(), "line %d:", &n) == 1 && n >= 3 &&
                n - 3 < static_cast<int>(inlineAtomLines.size()))
                fail(inlineAtomLines[static_cast<std::size_t>(n - 3)], "geometry block: " + what.substr(what.find(':') + 2));
            if (!inlineXYZ.empty()) fail(e.line, "geometry block: " + what);
            fail(e.line, path + ", " + what);
        }
        s.input.atoms = sf.atoms;
        s.input.title = sf.title;
        s.input.charge = sf.charge;
        s.input.multiplicity = sf.multiplicity;
        s.input.geometryFile = inlineXYZ.empty() ? e.value : std::string();
        s.structureWarnings = sf.warnings;
        routeMethod = sf.route_method;
        routeFile = inlineXYZ.empty() ? e.value : std::string();
    }
    // 7.0: HeH+ with a basis set of the library (14.0: also Pople and def2) is a general molecule (all methods and
    // jobs); with STO-1G/2G/3G (or no basis) it is the Szabo-Ostlund calculation
    // 15.0: STO-1G/2G/3G are library basis sets for every molecule; HeH+ with them stays the
    // Szabo-Ostlund calculation unless szabo_ostlund = no
    bool szabo_ostlund = true;
    if (entries.count("szabo_ostlund")) {
        const Entry& e = entries["szabo_ostlund"];
        if (molecule != "HeH+") fail(e.line, "'" + e.key + "' applies to HeH+ only (molecule = " + molecule + ")");
        szabo_ostlund = parse_bool(e.value, e.line, e.key);
    }
    s.input.szaboOstlund = szabo_ostlund;
    const std::string heh_basis = entries.count("basis") ? psilab::canonical_basis_name(entries["basis"].value) : "";
    const bool heh_sto = heh_basis == "STO-1G" || heh_basis == "STO-2G" || heh_basis == "STO-3G";
    const bool heh_general = molecule == "HeH+" &&
                             (entries.count("basis") ? !heh_basis.empty() && (!heh_sto || !szabo_ostlund) : !szabo_ostlund);
    if (molecule == "HeH+" && !entries.count("basis") && !szabo_ostlund)
        fail(entries["szabo_ostlund"].line, "szabo_ostlund = no needs a basis set (e.g. basis = STO-3G)");
    s.input.hehGeneral = heh_general;
    const bool heh = molecule == "HeH+" && !heh_general;
    auto only = [&](const char* key, bool allowed, const std::string& who) {
        auto it = entries.find(key);
        if (it != entries.end() && !allowed)
            fail(it->second.line, "'" + it->second.key + "' applies to " + who + " only (molecule = " + molecule + ")");
    };
    const std::string general =
        "H2, LiH, H2O, H2O2, NH3, the atoms and molecules of the menu, custom molecules and HeH+ in a Gaussian basis set "
        "(HeH+ with STO-nG: szabo_ostlund = no)";
    const std::string sto = "HeH+ in an STO-nG basis (Szabo–Ostlund)";
    only("zeta_He", heh, sto);
    only("zeta_H", heh, sto);
    only("exact_erf", heh, sto);
    only("scan_step", heh, sto);
    only("scan_start", !heh, general);
    only("angle", molecule == "H2O" || molecule == "H2O2" || molecule == "NH3", "H2O, H2O2 and NH3");
    only("R_OO", molecule == "H2O2", "H2O2");
    only("dihedral", molecule == "H2O2", "H2O2");
    only("method", !heh, general + " (HeH+ always runs Hartree–Fock and Full-CI)");
    only("geometry", custom, "molecule = custom");
    // 15.0: charge and multiplicity for every molecule of the general calculation
    only("charge", !heh, general);
    only("multiplicity", !heh, general);
    only("reference", !heh, general);
    only("title", custom, "molecule = custom");
    only("R", !custom && !preset,
         "H2, LiH, H2O, H2O2, NH3 and HeH+ (a custom molecule takes its geometry from the structure file, the atoms and "
         "molecules of the menu have fixed geometries)");
    only("threads", !heh, general);
    only("memory", !heh, general);
    only("fci_memory", !heh, general);
    only("basis_dir", !heh, general);
    only("scf_stability", !heh, general);
    only("scf_convergence", !heh, general);
    only("scf_algorithm", !heh, general);
    only("scf_fallback", !heh, general);
    only("fci_irrep", !heh, general);
    only("fci_algorithm", !heh, general);
    for (const char* k : {"job", "sp_method", "sp_basis", "temperature", "pressure", "opt_convergence", "max_steps",
                          "ts_hessian", "eigen_test", "hessian", "initial_hessian", "opt_hessian", "recalc_fc",
                          "opt_algorithm"})
        only(k, !heh, general);

    std::vector<std::pair<std::string, Entry>> ordered(entries.begin(), entries.end());
    std::sort(ordered.begin(), ordered.end(),
              [](const auto& a, const auto& b) { return a.second.line < b.second.line; });
    // the scan line decides the unit of scan_start (angstrom for a bond, degrees for an angle)
    std::stable_partition(ordered.begin(), ordered.end(), [](const auto& x) { return x.first == "scan"; });
    bool scan_bond = false;
    for (const auto& [k, e] : ordered) {
        const int ln = e.line;
        const std::string& value = e.value;
        if (k == "basis") {
            if (heh) {
                s.input.nGaussians = parse_basis(value, ln);
            } else {
                s.input.basis = psilab::canonical_basis_name(value);
                if (s.input.basis.empty()) {
                    std::string list;
                    for (const auto& b : psilab::supported_basis_sets()) list += (list.empty() ? "" : ", ") + b;
                    fail(ln, "basis must be one of " + list + ", got '" + value + "'");
                }
            }
        } else if (k == "R") {
            s.input.R = parse_length(value, ln);
            s.rGiven = true;
        } else if (k == "angle") {
            s.input.angle = parse_number(value, ln, e.key);
        } else if (k == "R_OO") {
            s.input.ROO = parse_length(value, ln);
        } else if (k == "dihedral") {
            s.input.dihedral = parse_number(value, ln, e.key);
        } else if (k == "method") {
            std::string m;
            for (char c : lower(value))
                if (c != '-' && c != ' ') m += c;
            const std::string canonical = m == "hartreefock" ? "RHF" : psilab::canonical_method_name(value);
            if (psilab::withdrawn_method_name(value)) fail(ln, psilab::withdrawn_method_message(value));
            if (canonical.empty())
                fail(ln, "method must be HF, RHF, UHF, ROHF, " + psilab::correlated_methods_text() +
                         " (optionally with the prefix U or RO, e.g. UMP2, ROCCSD(T)), got '" + value + "'");
            // 15.0: the method as given, with its reference prefix (HF: RHF for closed-shell singlets,
            // UHF otherwise, as in Gaussian; UMP2, ROCCSD(T), ...)
            {
                const psilab::MethodSpec spec = psilab::parse_method_spec(value);
                s.input.method = (m == "hartreefock" || (canonical == "RHF" && spec.reference.empty()))
                                     ? "HF"
                                     : psilab::method_label(canonical, spec.reference);
            }
        } else if (k == "zeta_He") {
            s.input.zeta1 = parse_number(value, ln, e.key);
        } else if (k == "zeta_H") {
            s.input.zeta2 = parse_number(value, ln, e.key);
        } else if (k == "exact_erf") {
            s.input.exactErf = parse_bool(value, ln, e.key);
        } else if (k == "scan" && heh) {
            s.scan = parse_bool(value, ln, e.key);
        } else if (k == "scan") {
            // relaxed scan (7.0): the Gaussian ModRedundant line "[B|A|D] N1 N2 [N3 [N4]] S nsteps stepsize"
            const int n_atoms = custom   ? static_cast<int>(s.input.atoms.size())
                                : preset ? static_cast<int>(psilab::find_molecule_preset(molecule)->atoms.size())
                                         : (molecule == "H2O2" || molecule == "NH3") ? 4 : (molecule == "H2O" ? 3 : 2);  // HeH+: 2
            psilab::JobSettings js;
            const std::string err = psilab::parse_scan_line(value, n_atoms, &js);
            if (!err.empty()) fail(ln, "scan: " + err);
            psilab::ScanCoordinate sc;
            psilab::parse_scan_coordinate(js.scan_coordinate, n_atoms, &sc);
            scan_bond = sc.letter == "B";
            s.input.scan = value;
        } else if (k == "scan_start") {
            // angstrom (or bohr) for a bond, degrees for an angle
            std::istringstream vs(value);
            std::string number, unit, extra;
            vs >> number >> unit >> extra;
            if (!extra.empty()) fail(ln, e.key + " has unexpected text '" + extra + "'");
            double v = parse_number(number, ln, e.key);
            const std::string u = lower(unit);
            if (u == "bohr" || u == "a0") {
                if (!scan_bond) fail(ln, "scan_start: bohr applies to a bond; angles are in degrees");
                v *= kBohrToAngstrom;
            } else if (u == "angstrom" || u == "ang" || u == "a" || u == "\xC3\x85") {
                if (!scan_bond) fail(ln, "scan_start: angstrom applies to a bond; angles are in degrees");
            } else if (u == "deg" || u == "degree" || u == "degrees") {
                if (scan_bond) fail(ln, "scan_start: degrees apply to angles; a bond is in angstrom or bohr");
            } else if (!u.empty()) {
                fail(ln, "scan_start unit must be angstrom or bohr (bond) or degrees (angle)");
            }
            s.input.scanStart = v;
        } else if (k == "scan_step") {
            s.scanStep = parse_number(value, ln, e.key);
            if (!(s.scanStep > 0.0) || s.scanStep > kScanEnd - kScanStart)
                fail(ln, psilab::strprintf("scan_step must be > 0 and <= %.1f bohr", kScanEnd - kScanStart));
        } else if (k == "threads") {
            const double t = parse_number(value, ln, e.key);
            if (t != std::floor(t) || t < 0 || t > 64) fail(ln, "threads must be an integer from 0 (all) to 64");
            s.input.threads = static_cast<int>(t);
        } else if (k == "memory" || k == "fci_memory") {
            std::istringstream ms(value);
            std::string number, unit, extra;
            ms >> number >> unit >> extra;
            if (!extra.empty()) fail(ln, e.key + " has unexpected text '" + extra + "'");
            double mb = parse_number(number, ln, e.key);
            const std::string u = lower(unit);
            if (u == "gb" || u == "g") mb *= 1024.0;
            else if (!u.empty() && u != "mb" && u != "m") fail(ln, e.key + " unit must be MB or GB");
            if (mb < 0.0) fail(ln, e.key + " must not be negative");
            (k == "memory" ? s.input.memoryMB : s.input.fciMemoryMB) = mb;
        } else if (k == "basis_dir") {
            s.input.basisDirectory = value;
        } else if (k == "job") {
            s.input.job = psilab::canonical_job_type(value);
            if (s.input.job.empty())
                fail(ln, "job must be energy, opt, freq, opt+freq, opt+freq+sp, scan, ts, ts+freq or ts+freq+sp, got '" + value +
                             "'");
        } else if (k == "ts_hessian" || k == "opt_hessian") {
            // calcfc | calcall | recalcfc=N (15.0; Gaussian Opt=RecalcFC=N); opt_hessian also auto
            std::string h;
            for (char c : lower(value))
                if (c != ' ') h += c;
            int n = 0;
            if (h.rfind("recalcfc", 0) == 0 && h.size() > 8) {
                const std::string num = h.substr(h[8] == '=' || h[8] == ':' ? 9 : 8);
                const double t = parse_number(num, ln, e.key);
                if (t != std::floor(t) || t < 1 || t > 1000) fail(ln, "RecalcFC=N needs an integer N from 1 to 1000");
                n = static_cast<int>(t);
                h = "recalcfc";
            }
            const bool ok = h == "calcfc" || h == "calcall" || h == "recalcfc" || (k == "opt_hessian" && h == "auto");
            if (!ok)
                fail(ln, e.key + " must be " + (k == "opt_hessian" ? "auto, " : "") + "calcfc, calcall or recalcfc=N, got '" +
                             value + "'");
            (k == "ts_hessian" ? s.input.tsHessian : s.input.optHessian) = h;
            if (n > 0) {
                if (entries.count("recalc_fc") && s.input.recalcFC != n && s.input.recalcFC != 0)
                    fail(ln, "RecalcFC=N given twice with different N");
                s.input.recalcFC = n;
            }
        } else if (k == "recalc_fc") {
            const double t = parse_number(value, ln, e.key);
            if (t != std::floor(t) || t < 1 || t > 1000) fail(ln, "recalc_fc must be an integer from 1 to 1000");
            if (s.input.recalcFC != 0 && s.input.recalcFC != static_cast<int>(t))
                fail(ln, "RecalcFC=N given twice with different N");
            s.input.recalcFC = static_cast<int>(t);
        } else if (k == "opt_algorithm") {
            const std::string a = lower(value);
            if (a != "rfo" && a != "gediis") fail(ln, "opt_algorithm must be rfo or gediis, got '" + value + "'");
            s.input.optAlgorithm = a;
        } else if (k == "reference") {
            const std::string r = psilab::canonical_reference_name(value);
            if (r.empty()) fail(ln, "reference must be RHF, UHF or ROHF, got '" + value + "'");
            s.input.reference = r;
        } else if (k == "eigen_test") {
            s.input.eigenTest = parse_bool(value, ln, e.key);
        } else if (k == "hessian") {
            const std::string h = lower(value);
            if (h != "analytic" && h != "numerical") fail(ln, "hessian must be analytic or numerical, got '" + value + "'");
            s.input.hessian = h;
        } else if (k == "initial_hessian") {
            const std::string h = lower(value);
            if (h != "auto" && h != "analytic" && h != "model")
                fail(ln, "initial_hessian must be auto, analytic or model, got '" + value + "'");
            s.input.initialHessian = h;
        } else if (k == "sp_method") {
            std::string m;
            for (char c : lower(value))
                if (c != '-' && c != ' ') m += c;
            const std::string canonical = m == "hartreefock" ? "RHF" : psilab::canonical_method_name(value);
            if (psilab::withdrawn_method_name(value)) fail(ln, psilab::withdrawn_method_message(value));
            if (canonical.empty())
                fail(ln, "sp_method must be one of the methods of 'method' (HF, UHF, ROHF, MP2 ... MP6, CISD ... CISDTQ56, "
                         "QCISD ... QCISDTQ56, CCSD ... CCSDTQ56, FCI), got '" + value + "'");
            s.input.spMethod = canonical;
        } else if (k == "sp_basis") {
            s.input.spBasis = psilab::canonical_basis_name(value);
            if (s.input.spBasis.empty()) fail(ln, "unknown basis set '" + value + "' for sp_basis");
        } else if (k == "temperature") {
            std::istringstream ts(value);
            std::string number, unit, extra;
            ts >> number >> unit >> extra;
            if (!extra.empty()) fail(ln, "temperature has unexpected text '" + extra + "'");
            const std::string u = lower(unit);
            if (!u.empty() && u != "k") fail(ln, "temperature unit must be K");
            s.input.temperature = parse_number(number, ln, e.key);
            if (!(s.input.temperature > 0.0) || s.input.temperature > 1.0e5) fail(ln, "temperature must be between 0 and 100000 K");
        } else if (k == "pressure") {
            std::istringstream ps(value);
            std::string number, unit, extra;
            ps >> number >> unit >> extra;
            if (!extra.empty()) fail(ln, "pressure has unexpected text '" + extra + "'");
            double v = parse_number(number, ln, e.key);
            const std::string u = lower(unit);
            if (u == "kpa") v *= 1.0e3;
            else if (u == "mpa") v *= 1.0e6;
            else if (u == "bar") v *= 1.0e5;
            else if (u == "atm") v *= 101325.0;
            else if (u == "torr") v *= 101325.0 / 760.0;
            else if (!u.empty() && u != "pa") fail(ln, "pressure unit must be Pa, kPa, MPa, bar, atm or Torr");
            if (!(v > 0.0)) fail(ln, "pressure must be positive");
            s.input.pressure = v;
        } else if (k == "opt_convergence") {
            const std::string c = lower(value);
            if (c != "normal" && c != "tight") fail(ln, "opt_convergence must be normal or tight, got '" + value + "'");
            s.input.optConvergence = c;
        } else if (k == "max_steps") {
            const double t = parse_number(value, ln, e.key);
            if (t != std::floor(t) || t < 1 || t > 1000) fail(ln, "max_steps must be an integer from 1 to 1000");
            s.input.maxSteps = static_cast<int>(t);
        } else if (k == "charge" || k == "multiplicity") {
            const double t = parse_number(value, ln, e.key);
            if (t != std::floor(t) || std::fabs(t) > 100) fail(ln, e.key + " must be an integer");
            (k == "charge" ? s.input.charge : s.input.multiplicity) = static_cast<int>(t);
            (k == "charge" ? s.input.chargeGiven : s.input.multiplicityGiven) = true;
        } else if (k == "title") {
            s.input.title = value;
        } else if (k == "scf_stability") {
            // 28.0 (R-16): check (default) | follow | off
            const std::string mode = psilab::canonical_stability_mode(value);
            if (mode.empty()) fail(ln, "scf_stability must be check, follow or off, got '" + value + "'");
            s.input.scfStability = mode;
        } else if (k == "fci_irrep") {  // 29.0: the names depend on the molecule (prepare_molecular)
            s.input.fciIrrep = psilab::canonical_fci_irrep(value);
        } else if (k == "fci_algorithm") {
            s.input.fciAlgorithm = psilab::canonical_fci_algorithm(value);
            if (s.input.fciAlgorithm.empty()) fail(ln, "fci_algorithm must be csf or determinants, got '" + value + "'");
        } else if (k == "scf_algorithm") {  // 29.0
            s.input.scfAlgorithm = psilab::canonical_scf_algorithm(value);
            if (s.input.scfAlgorithm.empty()) fail(ln, "scf_algorithm must be diis, ediis or qc, got '" + value + "'");
        } else if (k == "scf_fallback") {
            s.input.scfFallback = psilab::canonical_scf_fallback(value);
            if (s.input.scfFallback.empty()) fail(ln, "scf_fallback must be qc or none, got '" + value + "'");
        } else if (k == "scf_convergence") {
            // 28.0 (B9, OI-40): normal (default: |dE| < 1e-10 E_h, max |X'(FPS - SPF)X| < 1e-7) or tight (orbital
            // gradient 1e-9, as the SCF of the derivative jobs, jobs.cpp, and of the RHF tests)
            const std::string c = lower(value);
            if (c != "normal" && c != "tight") fail(ln, "scf_convergence must be normal or tight, got '" + value + "'");
            s.input.energyConvergence = 1.0e-10;
            s.input.gradientConvergence = c == "tight" ? 1.0e-9 : 1.0e-7;
        }
    }
    if (!heh) {
        const std::string job = psilab::canonical_job_type(s.input.job);
        auto job_only = [&](const char* key, bool allowed, const std::string& jobs) {
            auto it = entries.find(key);
            if (it != entries.end() && !allowed)
                fail(it->second.line, "'" + it->second.key + "' applies to job = " + jobs + " only (job = " + job + ")");
        };
        job_only("sp_method", psilab::job_has_single_point(job), "opt+freq+sp and ts+freq+sp");
        job_only("sp_basis", psilab::job_has_single_point(job), "opt+freq+sp and ts+freq+sp");
        job_only("temperature", psilab::job_has_frequencies(job), "freq, opt+freq, opt+freq+sp, ts+freq and ts+freq+sp");
        job_only("pressure", psilab::job_has_frequencies(job), "freq, opt+freq, opt+freq+sp, ts+freq and ts+freq+sp");
        job_only("opt_convergence", psilab::job_uses_optimizer(job), "opt, opt+freq, opt+freq+sp, scan, ts, ts+freq and ts+freq+sp");
        job_only("max_steps", psilab::job_uses_optimizer(job), "opt, opt+freq, opt+freq+sp, scan, ts, ts+freq and ts+freq+sp");
        job_only("ts_hessian", psilab::job_has_ts(job), "ts, ts+freq and ts+freq+sp");
        job_only("eigen_test", psilab::job_has_ts(job), "ts, ts+freq and ts+freq+sp");
        job_only("hessian", psilab::job_has_ts(job) || psilab::job_has_frequencies(job),
                 "freq, opt+freq, opt+freq+sp, ts, ts+freq and ts+freq+sp");
        job_only("initial_hessian", psilab::job_uses_optimizer(job) && !psilab::job_has_ts(job),
                 "opt, opt+freq, opt+freq+sp and scan");
        job_only("opt_hessian", psilab::job_has_optimization(job) && !psilab::job_has_ts(job), "opt, opt+freq and opt+freq+sp");
        job_only("opt_algorithm", psilab::job_has_optimization(job) && !psilab::job_has_ts(job), "opt, opt+freq and opt+freq+sp");
        job_only("recalc_fc", psilab::job_has_optimization(job), "opt, opt+freq, opt+freq+sp, ts, ts+freq and ts+freq+sp");
        if (entries.count("recalc_fc")) {
            const bool ts_job = psilab::job_has_ts(job);
            if ((ts_job ? s.input.tsHessian : s.input.optHessian) != "recalcfc") {
                // recalc_fc = N alone selects RecalcFC=N
                (ts_job ? s.input.tsHessian : s.input.optHessian) = "recalcfc";
            }
        }
        for (const char* key : {"fci_irrep", "fci_algorithm"})
            if (auto it = entries.find(key); it != entries.end() && psilab::canonical_method_name(s.input.method) != "FCI" &&
                                             psilab::canonical_method_name(s.input.spMethod) != "FCI")
                fail(it->second.line, std::string("'") + it->second.key + "' applies to Full-CI only (method = FCI or sp_method = FCI)");
        job_only("scan", psilab::job_has_scan(job), "scan");
        job_only("scan_start", psilab::job_has_scan(job), "scan");
        if (psilab::job_has_scan(job) && s.input.scan.empty())
            fail(entries.count("job") ? entries["job"].line : 1,
                 "job = scan needs 'scan = N1 N2 [N3 [N4]] S nsteps stepsize', e.g. scan = 2 1 3 S 8 10.0");
    }
    if (!heh && !custom && !preset && !s.rGiven) s.input.R = psilab::default_bond_length(molecule);
    const std::string problem = psilab::validate(s.input);
    if (!problem.empty()) throw std::runtime_error(problem);
    // 28.0 (R-24): the route of a Gaussian input may name a method and a basis set; ΨLab takes
    // them from its own input (27.0 ignored them without a word: "#p HF/STO-3G" ran aug-cc-pVDZ)
    if (!routeMethod.empty())
        s.structureWarnings.push_back("the method and basis set of the route section of " + routeFile + " ('" + routeMethod +
                                      "') are ignored: \xCE\xA8Lab uses method = " + s.input.method + " and basis = " + s.input.basis +
                                      " (from the input or the defaults; set them with method = ... and basis = ...)");
    s.sourceText = text;
    return s;
}

std::string example_input() {
    return
        "# \xCE\xA8Lab input file: HeH+ with Hartree–Fock and Full-CI\n"
        "# One 'key = value' per line; '#' starts a comment.\n"
        "\n"
        "basis     = STO-3G           # STO-1G, STO-2G or STO-3G\n"
        "R         = 1.4632 bohr      # bond length; unit bohr or angstrom (e.g. 0.7743 angstrom)\n"
        "zeta_He   = 2.0925           # Slater exponent of He\n"
        "zeta_H    = 1.24             # Slater exponent of H\n"
        "exact_erf = no               # no: the original program's erf; yes: the exact erf\n"
        "\n"
        "# Potential curve, R = 0.8 ... 5.0 bohr (uses basis, zetas and exact_erf from above)\n"
        "scan      = yes\n"
        "scan_step = 0.1              # bohr\n";
}

std::vector<double> scan_grid(double step) {
    std::vector<double> values;
    if (!(step > 0.0)) return values;
    const int count = static_cast<int>(std::floor((kScanEnd - kScanStart) / step + 1.0e-9));
    for (int i = 0; i <= count; ++i) values.push_back(kScanStart + i * step);
    if (!values.empty() && values.back() < kScanEnd - 1.0e-9) values.push_back(kScanEnd);
    return values;
}

std::optional<CurveMinimum> curve_minimum(const std::vector<std::pair<double, double>>& samples,
                                          const std::string& method) {
    if (samples.empty()) return std::nullopt;
    std::size_t best = 0;
    for (std::size_t i = 1; i < samples.size(); ++i)
        if (samples[i].second < samples[best].second) best = i;
    CurveMinimum m{method, samples[best].first, samples[best].second, false};
    if (best > 0 && best + 1 < samples.size()) {
        const auto [r0, e0] = samples[best - 1];
        const auto [r1, e1] = samples[best];
        const auto [r2, e2] = samples[best + 1];
        const double h1 = r1 - r0, h2 = r2 - r1;
        const double curvature = e0 - 2.0 * e1 + e2;
        if (std::fabs(h1 - h2) < 1.0e-9 && curvature > 0.0) {
            const double shift = -0.5 * h1 * (e2 - e0) / curvature;
            const double energy = e1 - (e2 - e0) * (e2 - e0) / (8.0 * curvature);
            if (std::fabs(shift) <= h1 && std::isfinite(energy)) {
                m.R = r1 + shift;
                m.energy = energy;
                m.refined = true;
            }
        }
    }
    return m;
}

// 16.0: seconds below a day, beyond that the readable estimate (also for impossible jobs)
static std::string wall_time(double s) {
    return s < 86400.0 ? psilab::strprintf("%.0f s", s) : psilab::estimate_duration(s);
}

// 29.0: what one SCF needs in addition if it stalls or does not converge ("" if that is short)
static std::string switch_text(const psilab::CostEstimate& e) {
    if (e.switch_seconds < psilab::kSwitchNoteSeconds) return "";
    return psilab::strprintf("If an SCF stalls or needs more than 32 iterations, the quadratically convergent SCF continues (scf_fallback = none "
                             "turns this off): about %s more for each\n", wall_time(e.switch_seconds).c_str());
}

std::string estimate_text(const Settings& settings) {
    if (psilab::is_heh_input(settings.input)) return "";
    psilab::Input in = settings.input;
    in.estimateOnly = true;
    in.printLevel = 1;
    const psilab::Output out = psilab::run_calculation(in);
    if (!out.molecular) return "Error: " + out.error + "\n";
    const auto& e = out.molecular->estimate;
    std::string t = out.report;
    const std::string job = psilab::canonical_job_type(in.job);
    if (job == "energy" || !out.job) {
        // 28.0 (R-16): the SCF stability analysis after the SCF
        if (e.stability_seconds > 0.0)
            t += psilab::strprintf("SCF stability check (scf_stability = %s; off skips it): about %s\n",
                        psilab::canonical_stability_mode(in.scfStability).c_str(), wall_time(e.stability_seconds).c_str());
        t += switch_text(e);
        t += psilab::strprintf("Estimated wall time: %s on %d threads (rough estimate)\n",
                    wall_time(e.total_seconds + e.stability_seconds).c_str(), e.threads);
        return t;
    }
    t += "\nJob: " + psilab::job_title(job) + " (" + job + ")\n";
    t += psilab::job_estimate_text(*out.molecular, out.job->estimate);
    t += switch_text(e);
    t += psilab::strprintf("Estimated wall time: %s on %d threads (rough estimate)\n", wall_time(out.job->estimate.total_seconds).c_str(),
                e.threads);
    if (!out.job->estimate.refusal.empty()) t = "Error: " + out.job->estimate.refusal + "\n\n" + t;
    return t;
}

std::vector<std::string> estimate_warnings(const Settings& settings) {
    if (psilab::is_heh_input(settings.input)) return {};
    psilab::Input in = settings.input;
    in.estimateOnly = true;
    in.printLevel = 0;
    const psilab::Output out = psilab::run_calculation(in);
    if (!out.molecular) return {};
    std::vector<std::string> w = out.molecular->warnings;
    if (out.job && psilab::canonical_job_type(in.job) != "energy") {
        w.clear();  // the job estimate covers the whole job (e.g. "long calculation")
        for (const auto& x : out.molecular->warnings)
            if (x.rfind("Long calculation", 0) != 0) w.push_back(x);
        for (const auto& x : out.job->estimate.warnings) w.push_back(x);
    }
    return w;
}

RunResult run_to_text(const Settings& settings, const psilab::OutputSink& sink) {
    RunResult result;
    psilab::Input in = settings.input;
    in.printLevel = 2;
    if (!psilab::is_heh_input(in)) {
        in.echo = input_echo_text(settings);
        psilab::Output out = psilab::run_calculation(in, sink);
        result.output = out;
        result.error = out.error;
        if (out.job) result.text = out.job->output;
        if (result.text.empty() && result.error.empty()) result.error = "no result";
        return result;
    }
    psilab::Output out = psilab::run_calculation(in);
    result.output = out;
    if (!out.hf) {
        result.error = out.error.empty() ? "no result" : out.error;
        return result;
    }
    result.error = out.error;  // e.g. SCF not converged: still write what exists

    const std::string rule(78, '=');
    std::string text = summary_text(out);
    if (!out.report.empty())
        text += "\n\n" + rule +
                "\nDETAILED REPORT (Hartree–Fock as in Szabo & Ostlund, Appendix B; then Full-CI)\n" +
                rule + "\n" + out.report;

    if (settings.scan) {
        std::vector<CurvePoint> points;
        std::vector<std::string> failures;
        psilab::Input point = settings.input;
        point.printLevel = 0;
        for (double r : scan_grid(settings.scanStep)) {
            point.R = r;
            const psilab::Output o = psilab::run_calculation(point);
            if (o.hf && o.fci && o.error.empty())
                points.push_back({r, o.hf->total_energy, o.fci->total_energy});
            else
                failures.push_back(psilab::strprintf("R = %.3f bohr: %s", r, o.error.empty() ? "no result" : o.error.c_str()));
        }
        text += "\n\n" + rule + "\nPOTENTIAL CURVE\n";
        text += basis_name(settings.input.nGaussians) +
                psilab::strprintf(", zeta(He) = %.4f, zeta(H) = %.4f, %s erf, step %.4f bohr\n\n", settings.input.zeta1,
                       settings.input.zeta2, settings.input.exactErf ? "exact" : "A&S", settings.scanStep);
        text += "    R (bohr)       R (\xC3\x85)      E_HF (E_h)     E_FCI (E_h)\n";
        std::vector<std::pair<double, double>> hf, fci;
        for (const auto& p : points) {
            text += psilab::strprintf("%12.4f  %12.4f  %14.8f  %14.8f\n", p.R, p.R * kBohrToAngstrom, p.hf, p.fci);
            hf.emplace_back(p.R, p.hf);
            fci.emplace_back(p.R, p.fci);
        }
        text += "\n";
        for (const auto& m : {curve_minimum(hf, "HF"), curve_minimum(fci, "FCI")})
            if (m)
                text += m->method + " minimum (" + (m->refined ? "parabolic fit" : "grid point") +
                        "): R = " + length_both(m->R, 4) + psilab::strprintf(", E = %.8f E_h\n", m->energy);
        for (const auto& f : failures) text += "failed point: " + f + "\n";
    }
    if (text.empty() || text.back() != '\n') text += "\n";
    // 13.0: the archive of the results (the app opens the file with File > Open Output File…)
    text += psilab::output_appendix(out);
    result.text = text;
    return result;
}

}  // namespace psilab
