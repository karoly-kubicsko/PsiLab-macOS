// The output file of ΨLab 5.0: a complete, human-readable record of a calculation, written
// progressively (streamed to the app's Output view and to psilab's output file) in the spirit
// of a Gaussian .log or ORCA .out file, with ΨLab's own wording and layout.
#pragma once

#include <array>
#include <functional>
#include <string>
#include <vector>

#include "psilab/basis.h"
#include "psilab/cc.h"
#include "psilab/ci.h"
#include "psilab/frequencies.h"
#include "psilab/gradient.h"
#include "psilab/helpers.h"
#include "psilab/hessian.h"
#include "psilab/molecule.h"
#include "psilab/optimizer.h"
#include "psilab/rhf.h"

namespace psilab {

// Collects the text and passes every piece to an optional sink (streaming).
class OutputWriter {
public:
    using Sink = std::function<void(const std::string&)>;
    explicit OutputWriter(Sink sink = Sink()) : sink_(std::move(sink)) {}
    void write(const std::string& text);
    void line(const std::string& text = "") { write(text + "\n"); }
    // A ruled heading: blank line, "---- Title ----...".
    void section(const std::string& title);
    void subsection(const std::string& title);
    const std::string& text() const { return text_; }

private:
    Sink sink_;
    std::string text_;
};

std::string local_time_string();  // "2026-11-13 20:41:07"
std::string duration_string(double seconds);  // "2.4 s", "3 min 12 s", "1 h 05 min"
// 22.0: `text` centred in a line of `width` characters (UTF-8 code points counted, so that
// "\xCE\xA8Lab" is 4 characters wide); no trailing blanks.
std::string centred_line(const std::string& text, int width = 88);
// 16.0: estimated times and memory, readable also for impossible calculations: "less than a
// second", "about 25 s", "about 4 min", "about 1.5 h", "about 3.2 days", "about 41 years",
// "about 2.2 × 10^73 years"; "43 MB", "2.8 GB", "1.5 TB", "3.4 PB", "1.2 × 10^49 TB".
std::string estimate_duration(double seconds);
// 16.0: s padded with blanks to `width` characters (UTF-8: en dashes, Å count as one), on the right
// (left-aligned) or, with right_align, on the left.
std::string pad_text(const std::string& s, int width, bool right_align = false);
std::string estimate_memory_mb(double megabytes);

// Cartesian coordinates in angstrom and bohr.
std::string geometry_table(const Molecule& mol);
// Bond lengths (angstrom and bohr) and angles (degrees).
std::string parameter_lines(const Molecule& mol, const std::string& indent = "    ");
// Basis set per atom and size.
std::string basis_block(const BasisSet& b, const std::vector<std::string>& notes);

std::string scf_header();
std::string scf_iteration_line(const RHFIteration& it);
// 29.0: the mark at the end of the line: "  DIIS", "  EDIIS", "  EDIIS+DIIS", "  QC, Newton (7 Fock builds)", or "".
std::string scf_step_mark(const RHFIteration& it);
// SCF result: convergence, energy components, orbital energies, Mulliken charges, dipole moment.
std::string scf_result_block(const RHFResult& r, const Molecule& mol, const BasisSet& b, bool full_orbitals);
std::string cc_header(const std::string& method);
std::string cc_iteration_line(const CCIteration& it);
std::string fci_header();
std::string fci_iteration_line(const FCIIteration& it);

// Mulliken charges of the atoms for the total density P.
std::vector<double> mulliken_charges(const Molecule& mol, const BasisSet& b, const Matrix& P, const Matrix& S);

// Cartesian gradient table (E_h/bohr) with its largest and RMS component.
std::string gradient_block(const Molecule& mol, const std::vector<double>& g, const std::string& how);

std::string optimization_step_block(const OptimizationStep& s, const ConvergenceCriteria& c);
std::string optimization_result_block(const OptimizationResult& r);

std::string frequency_block(const Molecule& mol, const HessianResult& h, const HarmonicAnalysis& a);
std::string thermochemistry_block(const ThermoResult& t);

}  // namespace psilab
