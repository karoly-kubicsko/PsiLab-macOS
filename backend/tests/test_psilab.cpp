// Tests for the ΨLab terminal version (text input -> text output).
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

#include "psilab/structure_file.h"
#include "psilab_text.h"

static int g_checks = 0, g_failures = 0;

#define CHECK(cond)                                                            \
    do {                                                                       \
        ++g_checks;                                                            \
        if (!(cond)) {                                                         \
            ++g_failures;                                                      \
            std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);        \
        }                                                                      \
    } while (0)

static bool contains(const std::string& s, const std::string& part) { return s.find(part) != std::string::npos; }

static bool rejects(const std::string& text, const std::string& expected_part) {
    try {
        psilab::parse_input_text(text);
    } catch (const std::exception& e) {
        if (!contains(e.what(), expected_part)) std::printf("  message was: %s\n", e.what());
        return contains(e.what(), expected_part);
    }
    return false;
}

int main() {
    // The example input is the Szabo-Ostlund default case.
    const psilab::Settings ex = psilab::parse_input_text(psilab::example_input());
    CHECK(ex.input.nGaussians == 3);
    CHECK(std::fabs(ex.input.R - 1.4632) < 1e-12);
    CHECK(std::fabs(ex.input.zeta1 - 2.0925) < 1e-12 && std::fabs(ex.input.zeta2 - 1.24) < 1e-12);
    CHECK(!ex.input.exactErf && ex.scan && std::fabs(ex.scanStep - 0.1) < 1e-12);

    // Units, case, aliases, comments.
    const psilab::Settings a = psilab::parse_input_text(
        "  BASIS = sto-2g  # comment\nr = 0.7743 Angstrom\nZeta_He: 2\nzeta-h = 1.2\nExact_Erf = YES\n");
    CHECK(a.input.nGaussians == 2);
    CHECK(std::fabs(a.input.R - 0.7743 / psilab::kBohrToAngstrom) < 1e-12);
    CHECK(a.input.zeta1 == 2.0 && a.input.zeta2 == 1.2 && a.input.exactErf && !a.scan);
    CHECK(std::fabs(psilab::parse_input_text("R = 1.0 \xC3\x85\n").input.R - 1.0 / psilab::kBohrToAngstrom) < 1e-12);
    CHECK(psilab::parse_input_text("R = 2\n").input.R == 2.0);  // default unit bohr

    // Errors carry the line number and say what is wrong.
    CHECK(rejects("basis = STO-3G\nbasis = STO-2G\n", "line 2"));
    CHECK(rejects("basis = 6-31G**\n", "STO-1G, STO-2G or STO-3G"));  // 14.0: 6-31G is a basis set of the library
    CHECK(rejects("R = abc\n", "needs a number"));
    CHECK(rejects("R = 1.4 parsec\n", "unknown length unit"));
    CHECK(rejects("colour = blue\n", "unknown key"));
    CHECK(rejects("just some text\n", "expected 'key = value'"));
    CHECK(rejects("exact_erf = maybe\n", "yes or no"));
    CHECK(rejects("scan_step = 0\n", "scan_step"));
    CHECK(rejects("R = -1\n", "R must be"));
    CHECK(rejects("zeta_H = 0\n", "zeta2"));

    // 19.0: ORCA's geometry blocks: '* xyz charge multiplicity' with the atoms, up to '*'
    {
        const psilab::Settings w = psilab::parse_input_text(
            "method = MP2\n* xyz 1 2   # H2O+\nO 0 0 0.1173\n\nH 0 0.7572 -0.4692  # comment\nH 0 -0.7572 -0.4692\n*\n");
        CHECK(w.input.molecule == "custom");
        CHECK(w.input.atoms.size() == 3 && w.input.atoms[0].Z == 8 && w.input.atoms[2].Z == 1);
        CHECK(std::fabs(w.input.atoms[1].position[1] - 0.7572 / psilab::kBohrToAngstrom) < 1e-12);
        CHECK(w.input.charge == 1 && w.input.multiplicity == 2 && w.input.geometryFile.empty());
        CHECK(w.input.method == "MP2");
    }
    CHECK(rejects("* xyz 0\nH 0 0 0\n*\n", "charge and the multiplicity"));
    CHECK(rejects("* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n", "no closing line '*'"));
    CHECK(rejects("* xyz 0 1\n*\n", "no atoms"));
    CHECK(rejects("charge = 1\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n", "given before (line 1)"));
    CHECK(rejects("* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\nmultiplicity = 3\n", "already set by the geometry block"));
    CHECK(rejects("molecule = H2\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n", "molecule = custom"));
    CHECK(rejects("* int 0 1\n*\n", "'* xyz <charge> <multiplicity>'"));
    CHECK(rejects("* xyz 0 1\nH 0 0 0\nX 0 0 0.74\n*\n", "line 3: geometry block: dummy atoms"));
    CHECK(rejects("* xyzfile 0 1\n", "needs the structure file"));

    // Scan grid: 0.8 ... 5.0 inclusive.
    const auto grid = psilab::scan_grid(0.1);
    CHECK(grid.size() == 43 && std::fabs(grid.front() - 0.8) < 1e-12 && std::fabs(grid.back() - 5.0) < 1e-9);
    CHECK(std::fabs(psilab::scan_grid(0.25).back() - 5.0) < 1e-12);  // end point appended

    // Full run of the example: energies, report, curve and minima.
    const psilab::RunResult r = psilab::run_to_text(ex);
    CHECK(r.error.empty());
    CHECK(contains(r.text, "\xCE\xA8Lab \xE2\x80\x93 HeH+ (STO-3G)"));
    CHECK(contains(r.text, "R = 0.7743 \xC3\x85 (1.4632 bohr)"));
    CHECK(contains(r.text, "total energy:         -2.86066199 E_h"));
    CHECK(contains(r.text, "total energy:         -2.88071185 E_h"));
    CHECK(contains(r.text, "correlation energy:   -0.02004986 E_h"));
    CHECK(contains(r.text, "state 2: -2.07384042 E_h  <S^2> = 2.0000  triplet"));
    CHECK(contains(r.text, "STO-3G FOR ATOMIC NUMBERS  2.00 AND  1.00"));  // FORTRAN-style report
    CHECK(contains(r.text, "CORRELATION ENERGY ="));
    CHECK(contains(r.text, "POTENTIAL CURVE"));
    CHECK(contains(r.text, "HF minimum (parabolic fit): R = 0.7323 \xC3\x85 (1.3838 bohr), E = -2.86277416 E_h"));
    CHECK(contains(r.text, "FCI minimum (parabolic fit): R = 0.7397 \xC3\x85 (1.3978 bohr), E = -2.88223178 E_h"));
    CHECK(!contains(r.text, "failed point"));

    // General molecules: molecule, basis set, geometry defaults, keys per molecule.
    const psilab::Settings w = psilab::parse_input_text("molecule = water\nbasis = AUG-CC-PVTZ\n");
    CHECK(w.input.molecule == "H2O" && w.input.basis == "aug-cc-pVTZ");
    CHECK(std::fabs(w.input.R - 0.9572 / psilab::kBohrToAngstrom) < 1e-12 && w.input.angle == 104.52);
    const psilab::Settings w2 = psilab::parse_input_text(
        "molecule = H2O\nR = 1.0 angstrom\nangle = 100\nmethod = rhf\nthreads = 2\nmemory = 2 GB\n");
    CHECK(std::fabs(w2.input.R - 1.0 / psilab::kBohrToAngstrom) < 1e-12 && w2.input.angle == 100.0);
    CHECK(w2.input.threads == 2 && w2.input.memoryMB == 2048.0 && w2.input.basis == "aug-cc-pVDZ");
    CHECK(std::fabs(psilab::parse_input_text("molecule = LiH\n").input.R - 1.5949 / psilab::kBohrToAngstrom) < 1e-12);
    CHECK(psilab::parse_input_text("molecule = methane\n").input.molecule == "CH4");  // 15.0: a molecule of the menu
    CHECK(rejects("molecule = C6H6\n", "molecule must be HeH+, H2, LiH, H2O, H2O2, NH3, custom, H, He"));
    CHECK(rejects("molecule = H2\nzeta_H = 1.2\n", "line 2: 'zeta_H' applies to HeH+ in an STO-nG basis (Szabo–Ostlund) only"));
    CHECK(rejects("molecule = H2\nangle = 100\n", "applies to H2O, H2O2 and NH3 only"));
    CHECK(rejects("angle = 100\n", "applies to H2O, H2O2 and NH3 only"));
    CHECK(rejects("method = RHF\n", "HeH+ always runs Hartree–Fock and Full-CI"));
    CHECK(rejects("molecule = H2O\nbasis = STO-4G\n", "basis must be one of STO-1G, STO-2G, STO-3G, 6-31G, 6-31G*, 6-31+G"));
    CHECK(psilab::parse_input_text("molecule = H2O\nbasis = STO-3G\n").input.basis == "STO-3G");  // 15.0
    CHECK(rejects("molecule = H2\nmethod = MP7\n", "method must be HF, RHF, UHF, ROHF, MP2, MP3, MP4, MP5, MP6, CISD"));
    for (const char* name : {"MP6", "CISDTQ5", "CISDTQ56", "QCISDTQ5", "QCISDTQ56", "CCSDTQ5", "CCSDTQ56"}) {  // 29.0
        CHECK(psilab::parse_input_text(std::string("molecule = H2O\nmethod = ") + name + "\n").input.method == name);
        CHECK(psilab::parse_input_text(std::string("molecule = O2\nmethod = U") + name + "\n").input.method == std::string("U") + name);
        CHECK(psilab::parse_input_text(std::string("molecule = O2\nmethod = ro") + name + "\n").input.method == std::string("RO") + name);
        CHECK(psilab::parse_input_text(std::string("molecule = H2O\njob = opt+freq+sp\nsp_method = ") + name + "\n").input.spMethod == name);
    }
    CHECK(psilab::parse_input_text("molecule = H2\nmethod = MP2\n").input.method == "MP2");  // 15.0
    // 29.0: CISD(T) is not offered any more, in every spelling; its neighbours are
    for (const char* name : {"CISD(T)", "cisd(t)", "UCISD(T)", "ROCISD(T)", "RCISD(T)", "CISD[T]"}) {
        CHECK(rejects(std::string("molecule = H2O\nmethod = ") + name + "\n", "is not available any more"));
        CHECK(rejects(std::string("molecule = H2O\njob = opt+freq+sp\nsp_method = ") + name + "\n", "is not available any more"));
    }
    CHECK(psilab::parse_input_text("molecule = H2O\nmethod = CISD\n").input.method == "CISD");
    CHECK(psilab::parse_input_text("molecule = H2O\nmethod = CISDT\n").input.method == "CISDT");
    CHECK(psilab::parse_input_text("molecule = H2O\nmethod = UQCISD(T)\n").input.method == "UQCISD(T)");
    CHECK(psilab::parse_input_text("molecule = O2\nmethod = ump4\n").input.method == "UMP4");
    CHECK(psilab::parse_input_text("molecule = N\nmethod = rohf\n").input.method == "ROHF");
    CHECK(psilab::parse_input_text("molecule = NO2\nmethod = qcisd(t)\n").input.method == "QCISD(T)");
    CHECK(psilab::parse_input_text("molecule = H2\nmethod = ccsd(t)\n").input.method == "CCSD(T)");
    CHECK(psilab::parse_input_text("molecule = H2\nmethod = HF\n").input.method == "HF");  // 15.0 (14.0: RHF)
    CHECK(psilab::parse_input_text("molecule = LiH\nmethod = CCSDTQ\n").input.method == "CCSDTQ");
    CHECK(rejects("molecule = H2\nfci_memory = 1 PB\n", "fci_memory unit"));
    const psilab::Settings fs = psilab::parse_input_text("molecule = H2\nmethod = Full-CI\nfci_memory = 2 GB\n");
    CHECK(fs.input.method == "FCI" && fs.input.fciMemoryMB == 2048.0);
    // 28.0 (WP7, R-28): the spelling of ΨLab 27.0 and earlier stays accepted in input files
    const std::string old_spelling = "Full CI";
    CHECK(psilab::parse_input_text("molecule = H2\nmethod = " + old_spelling + "\n").input.method == "FCI");
    CHECK(psilab::parse_input_text("molecule = H2\nmethod = full ci\n").input.method == "FCI");
    CHECK(rejects("molecule = H2O\nangle = 10\n", "angle must be between 30 and 180"));
    CHECK(rejects("molecule = H2\nthreads = 1.5\n", "threads must be an integer"));
    CHECK(rejects("molecule = H2\nmemory = 3 TB\n", "memory unit"));

    // H2, LiH, H2O: the output file of ΨLab 5.0 (the same text the app exports), streamed.
    std::string streamed;
    int pieces = 0;
    const psilab::RunResult h2 = psilab::run_to_text(psilab::parse_input_text("molecule = H2\nbasis = aug-cc-pVDZ\n"),
                                                     [&](const std::string& t) {
                                                         streamed += t;
                                                         ++pieces;
                                                     });
    CHECK(h2.error.empty());
    CHECK(streamed == h2.text && pieces > 10);
    CHECK(contains(h2.text, "\xCE\xA8Lab 29.0"));
    CHECK(contains(h2.text, "Job          Energy (energy)"));
    CHECK(contains(h2.text, "    | molecule = H2"));  // the input file as given
    CHECK(contains(h2.text, "Hartree–Fock (RHF) total energy:  -1.1287937367 E_h"));
    CHECK(contains(h2.text, "total energy (RHF)               -1.1287937367"));
    CHECK(contains(h2.text, "18 basis functions"));
    CHECK(contains(h2.text, "H   aug-cc-pVDZ   (5s2p)           -> [3s2p]"));
    CHECK(contains(h2.text, "Normal termination of \xCE\xA8Lab 29.0"));
    CHECK(contains(psilab::estimate_text(psilab::parse_input_text("molecule = H2O\nbasis = aug-cc-pCVDZ\n")),
                   "aug-cc-pCVDZ is not defined for H"));
    // Full-CI: H2 runs, H2O is refused with an explanation (in the output file and the error).
    const psilab::RunResult h2fci =
        psilab::run_to_text(psilab::parse_input_text("molecule = H2\nbasis = aug-cc-pVDZ\nmethod = FCI\n"));
    CHECK(h2fci.error.empty());
    CHECK(contains(h2fci.text, "Energy: Full-CI/aug-cc-pVDZ"));
    // 28.0 (R-33): R = 0.74144 angstrom is 1.4011185378 bohr with the CODATA 2018 bohr (27.0, CODATA
    // 2022: 1.4011185388); the printed Full-CI energy changes in its last digit (27.0: -1.1646244795)
    CHECK(contains(h2fci.text, "Full-CI total energy:  -1.1646244794 E_h"));
    CHECK(contains(h2fci.text, "R                = 1.4011185378 bohr (0.74144000 angstrom)"));
    // 28.0 (WP7, R-28): the output file has no occurrence of the spelling of 27.0
    CHECK(!contains(h2fci.text, old_spelling));
    CHECK(contains(h2fci.text, "324 determinants"));
    CHECK(contains(h2fci.text, "Natural orbital occupation numbers"));
    // Coupled cluster: CCSD(T) for H2O (PySCF: -76.2760053269 E_h).
    const psilab::RunResult h2occ =
        psilab::run_to_text(psilab::parse_input_text("molecule = H2O\nbasis = aug-cc-pVDZ\nmethod = CCSD(T)\n"));
    CHECK(h2occ.error.empty());
    CHECK(contains(h2occ.text, "Energy: CCSD(T)/aug-cc-pVDZ"));
    CHECK(contains(h2occ.text, "CCSD(T) total energy:  -76.2760053269 E_h"));
    CHECK(contains(h2occ.text, "(T) correction"));
    const psilab::RunResult h2ofci = psilab::run_to_text(psilab::parse_input_text("molecule = H2O\nmethod = FCI\n"));
    CHECK(contains(h2ofci.error, "Full-CI is not possible here") && contains(h2ofci.text, "NOT POSSIBLE") &&  // 29.0: was "impossible"
          contains(h2ofci.text, "Error termination"));
    // 29.0: the limit counts the determinants of one representation, so that aug-cc-pVQZ is possible
    CHECK(contains(psilab::estimate_text(psilab::parse_input_text("molecule = LiH\nbasis = aug-cc-pCVQZ\nmethod = FCI\n")),
                   "NOT POSSIBLE"));
    CHECK(!contains(psilab::estimate_text(psilab::parse_input_text("molecule = LiH\nbasis = aug-cc-pVQZ\nmethod = FCI\n")),
                    "NOT POSSIBLE"));
    CHECK(contains(psilab::estimate_text(psilab::parse_input_text(
                       "molecule = LiH\nbasis = aug-cc-pVQZ\nmethod = FCI\nfci_algorithm = determinants\n")),
                   "NOT POSSIBLE"));
    // 29.0: the representation and the code of Full-CI
    {
        const psilab::RunResult b1 = psilab::run_to_text(psilab::parse_input_text("molecule = H2O\nbasis = STO-3G\nmethod = FCI\nfci_irrep = b1\n"));
        CHECK(b1.error.empty() && contains(b1.text, "    state: singlet B1 (representation chosen: its lowest state)\n"));
        CHECK(contains(b1.text, "fci_irrep"));
        const psilab::RunResult all = psilab::run_to_text(psilab::parse_input_text("molecule = H2O\nbasis = STO-3G\nmethod = FCI\n"));
        CHECK(all.error.empty() && contains(all.text, "    representation A1\n") &&
              contains(all.text, "representations of C2v to choose from (fci_irrep): A1, A2, B1, B2\n") && !contains(all.text, "fci_irrep  "));
        const psilab::RunResult det =
            psilab::run_to_text(psilab::parse_input_text("molecule = H2O\nbasis = STO-3G\nmethod = FCI\nfci_algorithm = determinants\n"));
        CHECK(det.error.empty() && contains(det.text, "projected onto S = 0 (Loewdin") && !contains(det.text, "    representation "));
        const psilab::RunResult wrong = psilab::run_to_text(psilab::parse_input_text("molecule = H2O\nbasis = STO-3G\nmethod = FCI\nfci_irrep = B1u\n"));
        CHECK(contains(wrong.error, "C2v: A1, A2, B1, B2"));
        CHECK(contains(psilab::estimate_text(psilab::parse_input_text("molecule = H2O\nbasis = STO-3G\nmethod = FCI\n")),
                       "196 configuration state functions; largest representation of C2v: 133 determinants"));
        for (const char* text : {"molecule = H2O\nmethod = MP2\nfci_irrep = A1\n", "molecule = H2O\nmethod = FCI\nfci_algorithm = guga\n",
                                 "basis = STO-3G\nfci_irrep = A1\n"}) {
            bool refused = false;
            try {
                psilab::parse_input_text(text);
            } catch (const std::exception&) {
                refused = true;
            }
            CHECK(refused);
        }
        const psilab::Settings sp = psilab::parse_input_text("molecule = H2O\nmethod = HF\njob = opt+freq+sp\nsp_method = FCI\nsp_basis = STO-3G\nfci_irrep = B1\n");
        CHECK(sp.input.fciIrrep == "B1" && sp.input.fciAlgorithm.empty());
    }
    const psilab::RunResult lih =
        psilab::run_to_text(psilab::parse_input_text("molecule = LiH\nbasis = aug-cc-pCV5Z\n"));
    CHECK(lih.text.empty() && contains(lih.error, "not available for Li"));

    // ΨLab 5.0 keys: job types and their options.
    const psilab::Settings j5 = psilab::parse_input_text(
        "molecule = H2O\njob = Opt+Freq+SP\nmethod = HF\nsp_method = ccsd(t)\nsp_basis = AUG-CC-PVTZ\n"
        "temperature = 350 K\npressure = 1 bar\nopt_convergence = tight\nmax_steps = 30\n");
    CHECK(j5.input.job == "opt+freq+sp" && j5.input.spMethod == "CCSD(T)" && j5.input.spBasis == "aug-cc-pVTZ");
    CHECK(j5.input.temperature == 350.0 && j5.input.pressure == 1.0e5);
    CHECK(j5.input.optConvergence == "tight" && j5.input.maxSteps == 30);
    CHECK(psilab::parse_input_text("molecule = H2\njob = freq\npressure = 1 atm\n").input.pressure == 101325.0);
    CHECK(psilab::parse_input_text("molecule = H2\njob = freq\npressure = 100 kPa\n").input.pressure == 1.0e5);
    CHECK(rejects("molecule = H2\njob = sweep\n", "job must be energy, opt, freq, opt+freq, opt+freq+sp, scan, ts, ts+freq or ts+freq+sp"));
    CHECK(rejects("job = opt\n", "applies to H2, LiH, H2O, H2O2, NH3, the atoms and molecules of the menu, custom molecules and HeH+ in a Gaussian basis set"));
    CHECK(rejects("molecule = H2\njob = opt\nsp_method = CCSD\n", "'sp_method' applies to job = opt+freq+sp and ts+freq+sp only"));
    CHECK(rejects("molecule = H2\njob = opt\ntemperature = 300\n",
                  "applies to job = freq, opt+freq, opt+freq+sp, ts+freq and ts+freq+sp only"));
    CHECK(rejects("molecule = H2\njob = freq\nmax_steps = 10\n",
                  "applies to job = opt, opt+freq, opt+freq+sp, scan, ts, ts+freq and ts+freq+sp only"));
    CHECK(rejects("molecule = H2\njob = opt\nopt_convergence = loose\n", "opt_convergence must be normal or tight"));
    CHECK(rejects("molecule = H2\njob = opt\nmax_steps = 0\n", "max_steps must be an integer from 1 to 1000"));
    CHECK(rejects("molecule = H2\njob = freq\ntemperature = -3\n", "temperature must be between"));
    CHECK(rejects("molecule = H2\njob = freq\npressure = 3 psi\n", "pressure unit"));
    CHECK(rejects("molecule = H2\njob = opt+freq+sp\nsp_basis = 6-31G**\n", "unknown basis set"));
    // estimates of jobs: steps, analytic or numerical, refusals
    const std::string est = psilab::estimate_text(psilab::parse_input_text("molecule = H2O\nmethod = CCSD(T)\njob = opt+freq\n"));
    CHECK(contains(est, "Geometry optimisation: analytic gradient"));
    CHECK(contains(est, "analytic Hessian: amplitude responses along the 3 internal directions"));
    // 10.0: hessian = numerical keeps the differences of analytic gradients; initial_hessian
    const std::string estn = psilab::estimate_text(
        psilab::parse_input_text("molecule = H2O\nmethod = CCSD(T)\njob = opt+freq\nhessian = numerical\n"));
    CHECK(contains(estn, "numerical Hessian: central differences of 6 analytic gradients"));
    const std::string esti = psilab::estimate_text(
        psilab::parse_input_text("molecule = H2O\nmethod = CCSD\njob = opt\ninitial_hessian = analytic\n"));
    CHECK(contains(esti, "analytic initial Hessian"));
    // the default: the analytic initial Hessian also for the correlated methods; "model": Lindh
    CHECK(contains(psilab::estimate_text(psilab::parse_input_text("molecule = H2O\nmethod = CCSD\njob = opt\n")),
                   "analytic initial Hessian"));
    CHECK(!contains(psilab::estimate_text(
                        psilab::parse_input_text("molecule = H2O\nmethod = CCSD\njob = opt\ninitial_hessian = model\n")),
                    "analytic initial Hessian"));
    CHECK(rejects("molecule = H2\njob = freq\nhessian = exact\n", "hessian must be analytic or numerical"));
    CHECK(rejects("molecule = H2\njob = energy\nhessian = analytic\n", "applies to job = freq"));
    CHECK(rejects("molecule = H2\njob = ts\ninitial_hessian = analytic\n", "applies to job = opt, opt+freq, opt+freq+sp and scan only"));
    // 29.0: the energy does not fit into 4 GB (until 28.0 CCSDTQ frequencies of H2O were refused in every basis set)
    const std::string refused = psilab::estimate_text(psilab::parse_input_text("molecule = H2O\nmethod = CCSDTQ\njob = freq\n"));
    CHECK(refused.rfind("Error: ", 0) == 0 && contains(refused, "CCSDTQ is not possible here"));
    CHECK(contains(psilab::estimate_text(psilab::parse_input_text("molecule = H2O\nbasis = STO-3G\nmethod = CCSDTQ\njob = freq\n")),
                   "analytic Hessian: amplitude responses along the 3 internal directions"));
    // a short optimisation job with psilab
    const psilab::RunResult opt =
        psilab::run_to_text(psilab::parse_input_text("molecule = LiH\nmethod = HF\njob = opt\nR = 1.5 angstrom\n"));
    CHECK(opt.error.empty());
    CHECK(contains(opt.text, "Optimisation step 1") && contains(opt.text, "Stationary point found"));
    CHECK(contains(opt.text, "R(Li1–H2)"));
    CHECK(opt.output && opt.output->job && opt.output->job->optimization && opt.output->job->optimization->converged);

    // ΨLab 7.0: relaxed scan, the Gaussian ModRedundant line
    const psilab::Settings sc = psilab::parse_input_text(
        "molecule = H2O\njob = scan\nscan_start = 100\nscan = 2 1 3 S 8 10.0   # H–O–H\nmax_steps = 20\n");
    CHECK(sc.input.job == "scan" && sc.input.scan == "2 1 3 S 8 10.0");
    CHECK(sc.input.scanStart && *sc.input.scanStart == 100.0 && sc.input.maxSteps == 20);
    const psilab::Settings sb = psilab::parse_input_text("molecule = H2O\njob = scan\nscan = B 1 2 S 4 0.05\nscan_start = 1.8 bohr\n");
    CHECK(sb.input.scanStart && std::fabs(*sb.input.scanStart - 1.8 * psilab::kBohrToAngstrom) < 1e-12);
    CHECK(psilab::parse_input_text("molecule = H2O\njob = scan\nscan = 1 2 S 4 0.05\nscan_start = 1.0 angstrom\n").input.scanStart == 1.0);
    CHECK(rejects("molecule = H2O\njob = scan\nscan = 3 1 2 4 S 2 10\n", "atom 4 does not exist"));
    CHECK(rejects("molecule = H2O\njob = scan\nscan = 1 2 S 2\n", "ModRedundant"));
    CHECK(rejects("molecule = H2O\njob = scan\n", "job = scan needs 'scan ="));
    CHECK(rejects("molecule = H2O\njob = opt\nscan = 1 2 S 2 0.1\n", "'scan' applies to job = scan only"));
    CHECK(rejects("molecule = H2O\njob = scan\nscan = 1 2 S 2 0.1\nscan_start = 90 degrees\n", "degrees apply to angles"));
    CHECK(rejects("molecule = H2O\njob = scan\nscan = 2 1 3 S 2 10\nscan_start = 1 bohr\n", "bohr applies to a bond"));
    CHECK(rejects("scan_start = 1\n", "applies to H2, LiH, H2O, H2O2, NH3, the atoms and molecules of the menu, custom molecules and HeH+ in a Gaussian basis set"));
    const std::string sest = psilab::estimate_text(psilab::parse_input_text("molecule = H2O\njob = scan\nscan = 2 1 3 S 8 5\n"));
    CHECK(contains(sest, "Relaxed scan: analytic gradient (derivative integrals); 9 points"));
    const psilab::RunResult srun = psilab::run_to_text(
        psilab::parse_input_text("molecule = LiH\nmethod = HF\njob = scan\nscan = 1 2 S 2 0.1\nscan_start = 1.5\n"));
    CHECK(srun.error.empty());
    CHECK(contains(srun.text, "Summary of the relaxed scan: HF/aug-cc-pVDZ"));
    CHECK(contains(srun.text, "scan             = 1 2 S 2 0.1   (bond, 3 points; step in angstrom)"));
    CHECK(srun.output && srun.output->job && srun.output->job->scan && srun.output->job->scan->points.size() == 3);

    // ΨLab 7.0 stage 7.2: H2O2 and NH3
    const psilab::Settings hp = psilab::parse_input_text(
        "molecule = HOOH\nR_OO = 1.45 angstrom\nR = 0.96 angstrom\nangle = 100\ndihedral = 180\n");
    CHECK(hp.input.molecule == "H2O2" && std::fabs(hp.input.ROO - 1.45 / psilab::kBohrToAngstrom) < 1e-12);
    CHECK(std::fabs(hp.input.R - 0.96 / psilab::kBohrToAngstrom) < 1e-12 && hp.input.angle == 100.0 && hp.input.dihedral == 180.0);
    const psilab::Settings hd = psilab::parse_input_text("molecule = H2O2\n");
    CHECK(hd.input.angle == 102.32 && hd.input.dihedral == 113.70 && std::fabs(hd.input.R - 0.9670 / psilab::kBohrToAngstrom) < 1e-12);
    const psilab::Settings am = psilab::parse_input_text("molecule = ammonia\nangle = 120\n");
    CHECK(am.input.molecule == "NH3" && am.input.angle == 120.0 && std::fabs(am.input.R - 1.012 / psilab::kBohrToAngstrom) < 1e-12);
    CHECK(psilab::parse_input_text("molecule = NH3\n").input.angle == 106.7);
    CHECK(rejects("molecule = H2O\nR_OO = 1.4 angstrom\n", "'R_OO' applies to H2O2 only"));
    CHECK(rejects("molecule = NH3\ndihedral = 100\n", "'dihedral' applies to H2O2 only"));
    CHECK(rejects("molecule = NH3\nangle = 130\n", "between 60 and 120"));
    const psilab::Settings hs = psilab::parse_input_text("molecule = H2O2\njob = scan\nscan = 3 1 2 4 S 18 10.0\nscan_start = 0\n");
    CHECK(hs.input.scan == "3 1 2 4 S 18 10.0" && hs.input.scanStart && *hs.input.scanStart == 0.0);
    CHECK(rejects("molecule = NH3\njob = scan\nscan = 2 1 3 5 S 2 10\n", "atom 5 does not exist"));

    // ΨLab 7.0 stage 7.3: transition states
    const psilab::Settings ts = psilab::parse_input_text(
        "molecule = NH3\njob = ts+freq\nangle = 116\nts_hessian = CalcAll\neigen_test = no\n");
    CHECK(ts.input.job == "ts+freq" && ts.input.tsHessian == "calcall" && !ts.input.eigenTest);
    const psilab::Settings tsd = psilab::parse_input_text("molecule = H2O2\njob = ts\ndihedral = 170\n");
    CHECK(tsd.input.job == "ts" && tsd.input.tsHessian == "calcfc" && tsd.input.eigenTest);
    CHECK(psilab::parse_input_text("molecule = H2O2\njob = Opt=TS\n").input.job == "ts");
    CHECK(rejects("molecule = NH3\njob = ts\nts_hessian = readfc\n", "ts_hessian must be calcfc, calcall or recalcfc=N"));
    CHECK(rejects("molecule = NH3\njob = opt\nts_hessian = calcfc\n", "'ts_hessian' applies to job = ts, ts+freq and ts+freq+sp only"));
    CHECK(rejects("molecule = NH3\njob = opt\neigen_test = no\n", "'eigen_test' applies to job = ts, ts+freq and ts+freq+sp only"));
    const psilab::Settings tsp = psilab::parse_input_text(
        "molecule = NH3\njob = ts+freq+sp\nangle = 119\nsp_method = CCSD(T)\nsp_basis = aug-cc-pVTZ\n");
    CHECK(tsp.input.job == "ts+freq+sp" && tsp.input.spMethod == "CCSD(T)" && tsp.input.spBasis == "aug-cc-pVTZ");
    const std::string tsest = psilab::estimate_text(psilab::parse_input_text("molecule = NH3\njob = ts\n"));
    CHECK(contains(tsest, "Transition-state optimisation: analytic gradient"));
    CHECK(contains(tsest, "Hessian computed at the first step (CalcFC)"));

    // ΨLab 15.0: atoms and molecules of the menu, charge and multiplicity of every molecule, the
    // reference, HeH+ in STO-nG as a general molecule, CalcFC/CalcAll/RecalcFC=N, GEDIIS
    const psilab::Settings o2 = psilab::parse_input_text("molecule = O2\nbasis = 6-31G*\nmethod = UMP2\njob = opt\n"
                                                         "opt_hessian = recalcfc=3\nopt_algorithm = gediis\n");
    CHECK(o2.input.molecule == "O2" && o2.input.method == "UMP2" && o2.input.optHessian == "recalcfc" &&
          o2.input.recalcFC == 3 && o2.input.optAlgorithm == "gediis");
    const psilab::Settings h2op = psilab::parse_input_text("molecule = H2O\ncharge = 1\nmultiplicity = 2\nreference = rohf\n");
    CHECK(h2op.input.charge == 1 && h2op.input.chargeGiven && h2op.input.multiplicity == 2 && h2op.input.multiplicityGiven &&
          h2op.input.reference == "ROHF");
    CHECK(rejects("molecule = H2O\nmultiplicity = 2\n", "multiplicity"));
    CHECK(rejects("molecule = O2\nR = 1.2\n", "fixed geometries"));
    CHECK(rejects("molecule = H2O\njob = opt\nopt_hessian = recalcfc\n", "RecalcFC=N needs N >= 1"));
    CHECK(psilab::parse_input_text("molecule = H2O\njob = opt\nrecalc_fc = 2\n").input.optHessian == "recalcfc");
    CHECK(psilab::parse_input_text("molecule = NH3\njob = ts\nts_hessian = RecalcFC=4\n").input.tsHessian == "recalcfc");
    CHECK(rejects("molecule = H2O\njob = ts\nopt_algorithm = gediis\n", "'opt_algorithm' applies to job = opt"));
    const psilab::Settings hsto = psilab::parse_input_text("molecule = HeH+\nbasis = STO-3G\nszabo_ostlund = no\nmethod = MP2\n");
    CHECK(hsto.input.hehGeneral && hsto.input.basis == "STO-3G" && hsto.input.method == "MP2");
    CHECK(rejects("molecule = H2\nszabo_ostlund = no\n", "applies to HeH+ only"));
    {
        const psilab::RunResult nrun = psilab::run_to_text(psilab::parse_input_text("molecule = N\nbasis = 6-31G\nmethod = ROHF\n"));
        CHECK(nrun.error.empty());
        CHECK(contains(nrun.text, "quartet, reference ROHF"));
    }

    // ΨLab 7.0 stage 7.4: HeH+ with a correlation-consistent basis set is a general molecule
    const psilab::Settings hg = psilab::parse_input_text("molecule = HeH+\nbasis = aug-cc-pVTZ\nmethod = FCI\njob = opt+freq\n");
    CHECK(hg.input.hehGeneral && hg.input.basis == "aug-cc-pVTZ" && hg.input.method == "FCI" && hg.input.job == "opt+freq");
    CHECK(std::fabs(hg.input.R - 1.4632) < 1e-12);  // the Szabo-Ostlund bond length (0.7743 angstrom)
    CHECK(!psilab::parse_input_text("molecule = HeH+\nbasis = STO-2G\n").input.hehGeneral);
    CHECK(rejects("molecule = HeH+\nbasis = aug-cc-pVDZ\nzeta_He = 2\n", "'zeta_He' applies to HeH+ in an STO-nG basis"));
    CHECK(rejects("molecule = HeH+\nmethod = CCSD\n", "applies to H2, LiH, H2O, H2O2, NH3, the atoms and molecules of the menu, custom molecules and HeH+ in a Gaussian basis set"));
    CHECK(rejects("molecule = HeH+\nbasis = 6-31G**\n", "or a basis set of the library"));
    const psilab::RunResult hrun = psilab::run_to_text(
        psilab::parse_input_text("molecule = HeH+\nbasis = aug-cc-pVDZ\nmethod = CCSD\njob = scan\nscan = 1 2 S 2 0.1\n"));
    CHECK(hrun.error.empty());
    CHECK(contains(hrun.text, "HeH+, 2 electrons, charge 1"));
    CHECK(contains(hrun.text, "Summary of the relaxed scan: CCSD/aug-cc-pVDZ"));

    // Without scan: no curve section.
    psilab::Settings single = ex;
    single.scan = false;
    CHECK(!contains(psilab::run_to_text(single).text, "POTENTIAL CURVE"));


    // ---- 28.0 (WP2, R-24): structure files
    {
        auto refuses = [](const std::string& text, const std::string& format, const std::string& part) {
            try {
                psilab::parse_structure_file(text, format);
            } catch (const std::exception& e) {
                if (!contains(e.what(), part)) std::printf("  message was: %s\n", e.what());
                return contains(e.what(), part);
            }
            std::printf("  accepted: %s\n", text.c_str());
            return false;
        };
        auto gjf = [](const std::string& cm, const std::string& atoms) { return "#p HF/STO-3G\n\nt\n\n" + cm + "\n" + atoms + "\n\n"; };
        const std::string h2 = "H 0 0 0\nH 0 0 0.74";
        // charge and multiplicity outside the range of int (27.0: "0 4294967297" ran as a singlet)
        CHECK(refuses(gjf("0 4294967297", h2), "gaussian", "multiplicity"));
        CHECK(refuses(gjf("4294967296 1", h2), "gaussian", "charge"));
        CHECK(refuses(gjf("-2147483649 1", h2), "gaussian", "charge"));
        CHECK(refuses(gjf("0 99999999999999999999", h2), "gaussian", "multiplicity"));
        const psilab::StructureFile ok = psilab::parse_structure_file(gjf("-1 2", h2), "gaussian");
        CHECK(ok.charge == -1 && ok.multiplicity == 2);
        // element labels: two-letter symbols only as in the periodic table (27.0: "HO" was holmium)
        CHECK(refuses("2\n\nHO 0 0 0\nH 0 0 0.97\n", "xyz", "'HO'"));
        CHECK(refuses("2\n\nho 0 0 0\nH 0 0 0.97\n", "xyz", "Ho"));
        CHECK(refuses("2\n\nCL 0 0 0\nH 0 0 1.27\n", "xyz", "Cl"));
        CHECK(refuses(gjf("0 1", "HO1 0 0 0\nH 0 0 0.97"), "gaussian", "'HO1'"));
        const psilab::StructureFile labels = psilab::parse_structure_file(
            "8\n\nHo 0 0 0\nCl 0 0 3\nh 0 0 5\nH1 0 0 6\nC12 0 0 7\nCl2 0 0 9\nC-C_3 0 0 11\n6 0 0 13\n", "xyz");
        CHECK(labels.atoms.size() == 8 && labels.atoms[0].Z == 67 && labels.atoms[1].Z == 17 && labels.atoms[2].Z == 1 &&
              labels.atoms[3].Z == 1 && labels.atoms[4].Z == 6 && labels.atoms[5].Z == 17 && labels.atoms[6].Z == 6 &&
              labels.atoms[7].Z == 6);
        CHECK(psilab::parse_structure_file(gjf("0 1", "C(Fragment=1) 0 0 0\nO 0 0 1.13"), "gaussian").atoms[0].Z == 6);
        // the method and basis of the route are named, and the note says what is used instead
        {
            std::ofstream f("wp2_route.gjf");
            f << "%chk=x.chk\n#p MP2/cc-pVTZ opt freq\n\nwater\n\n0 1\nO 0 0 0.117\nH 0 0.757 -0.469\nH 0 -0.757 -0.469\n\n";
        }
        const psilab::Settings d = psilab::parse_input_text("molecule = custom\ngeometry = wp2_route.gjf\n", ".");
        bool note = false;
        for (const auto& w : d.structureWarnings)
            if (contains(w, "MP2/cc-pVTZ") && contains(w, "ignored") && contains(w, "aug-cc-pVDZ")) note = true;
        CHECK(note);
        const psilab::Settings g = psilab::parse_input_text("molecule = custom\ngeometry = wp2_route.gjf\nbasis = 6-31G\nmethod = MP2\n", ".");
        note = false;
        for (const auto& w : g.structureWarnings)
            if (contains(w, "MP2/cc-pVTZ") && contains(w, "6-31G") && contains(w, "MP2")) note = true;
        CHECK(note);
        {
            std::ofstream f("wp2_noroute.gjf");
            f << "#p opt units=angstrom\n\nwater\n\n0 1\nO 0 0 0.117\nH 0 0.757 -0.469\nH 0 -0.757 -0.469\n\n";
        }
        CHECK(psilab::parse_input_text("molecule = custom\ngeometry = wp2_noroute.gjf\n", ".").structureWarnings.empty());
        std::remove("wp2_route.gjf");
        std::remove("wp2_noroute.gjf");
    }

    // 28.0 (B9, OI-40): scf_convergence = normal | tight. normal keeps the defaults (|dE| < 1e-10 E_h, max
    // |X'(FPS - SPF)X| < 1e-7); tight sets the orbital gradient to 1e-9, as the SCF of the derivative jobs
    // (jobs.cpp) and of the RHF tests
    {
        const psilab::Settings d = psilab::parse_input_text("molecule = H2O\n");
        const psilab::Settings n = psilab::parse_input_text("molecule = H2O\nscf_convergence = normal\n");
        const psilab::Settings t = psilab::parse_input_text("molecule = H2O\nscf_convergence = TIGHT\n");
        CHECK(n.input.energyConvergence == d.input.energyConvergence && n.input.gradientConvergence == d.input.gradientConvergence);
        CHECK(d.input.energyConvergence == 1e-10 && d.input.gradientConvergence == 1e-7);
        CHECK(t.input.energyConvergence == 1e-10 && t.input.gradientConvergence == 1e-9);
        CHECK(psilab::parse_input_text("molecule = H2O\nscfconvergence = tight\n").input.gradientConvergence == 1e-9);
        CHECK(rejects("molecule = H2O\nscf_convergence = loose\n", "scf_convergence must be normal or tight"));
        CHECK(rejects("molecule = HeH+\nscf_convergence = tight\n", "scf_convergence"));
        // the settings block of the output names the tight threshold; the default adds no line
        CHECK(contains(psilab::input_echo_text(t), "scf_convergence") && contains(psilab::input_echo_text(t), "1e-09"));
        CHECK(!contains(psilab::input_echo_text(d), "scf_convergence"));
    }

    std::printf("%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
