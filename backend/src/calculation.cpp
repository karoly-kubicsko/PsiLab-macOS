#include <algorithm>
#include "psilab/calculation.h"

#include <cmath>
#include <exception>
#include <stdexcept>

#include "psilab/output.h"

namespace psilab {

bool is_heh_input(const Input& in) { return canonical_molecule_name(in.molecule) == "HeH+" && !in.hehGeneral; }

namespace {

// Atoms of a general molecule (the atom numbers of a scan line refer to them).
int atom_count(const Input& in) {
    const std::string m = canonical_molecule_name(in.molecule);
    if (m == "custom") return static_cast<int>(in.atoms.size());
    if (m.empty())
        if (const MoleculePreset* p = find_molecule_preset(in.molecule))
            return in.atoms.empty() ? static_cast<int>(p->atoms.size()) : static_cast<int>(in.atoms.size());
    return (m == "H2O2" || m == "NH3") ? 4 : (m == "H2O" ? 3 : 2);
}

MolecularInput molecular_input(const Input& in) {
    MolecularInput m;
    m.molecule = in.molecule;
    m.R = in.R;
    m.angle = in.angle;
    m.r_oo = in.ROO;
    m.dihedral = in.dihedral;
    m.atoms = in.atoms;
    m.charge = in.charge;
    m.multiplicity = in.multiplicity;
    m.charge_given = in.chargeGiven || canonical_molecule_name(in.molecule) == "custom";
    m.multiplicity_given = in.multiplicityGiven || canonical_molecule_name(in.molecule) == "custom";
    m.reference = in.reference;
    m.title = in.title;
    m.basis = in.basis;
    m.method = in.method;
    m.basis_directory = in.basisDirectory;
    m.threads = in.threads;
    m.memory_mb = in.memoryMB;
    m.fci_memory_mb = in.fciMemoryMB;
    m.max_iter = in.scfMaxIter;
    m.energy_tol = in.energyConvergence;
    m.gradient_tol = in.gradientConvergence;
    m.print_level = in.printLevel;
    m.scf_stability = in.scfStability;
    m.scf_algorithm = in.scfAlgorithm;
    m.scf_fallback = in.scfFallback;
    m.estimate_only = in.estimateOnly;
    m.fci_algorithm = in.fciAlgorithm;
    m.fci_irrep = in.fciIrrep;
    if (job_has_scan(canonical_job_type(in.job))) {  // 29.0: the symmetry that all points of the scan have
        JobSettings s;
        if (parse_scan_line(in.scan, atom_count(in), &s).empty()) m.scan_coordinate = s.scan_coordinate;
    }
    return m;
}

JobSettings job_settings(const Input& in) {
    JobSettings s;
    s.type = canonical_job_type(in.job);
    s.sp_method = in.spMethod.empty() ? "" : canonical_method_name(in.spMethod);
    s.sp_basis = in.spBasis.empty() ? "" : canonical_basis_name(in.spBasis);
    s.temperature = in.temperature;
    s.pressure = in.pressure;
    s.tight = in.optConvergence == "tight";
    s.max_steps = in.maxSteps;
    s.ts_hessian = in.tsHessian;
    s.eigen_test = in.eigenTest;
    s.hessian = in.hessian;
    s.initial_hessian = in.initialHessian == "model" ? "lindh" : in.initialHessian;
    s.opt_hessian = in.optHessian == "auto" ? "" : in.optHessian;
    s.recalc_fc = in.recalcFC;
    s.opt_algorithm = in.optAlgorithm;
    if (job_has_scan(s.type) && !in.scan.empty()) {
        parse_scan_line(in.scan, atom_count(in), &s);
        if (in.scanStart) {
            ScanCoordinate sc;
            parse_scan_coordinate(s.scan_coordinate, atom_count(in), &sc);
            s.scan_start = sc.letter == "B" ? *in.scanStart / kBohrInAngstrom : *in.scanStart;
        }
    }
    return s;
}

std::string job_input_error(const Input& in) {
    const std::string job = canonical_job_type(in.job);
    if (job.empty()) return "job must be energy, opt, freq, opt+freq, opt+freq+sp, scan, ts, ts+freq or ts+freq+sp";
    if (in.tsHessian != "calcfc" && in.tsHessian != "calcall" && in.tsHessian != "recalcfc")
        return "tsHessian must be calcfc, calcall or recalcfc";
    if (in.optHessian != "auto" && in.optHessian != "calcfc" && in.optHessian != "calcall" && in.optHessian != "recalcfc")
        return "optHessian must be auto, calcfc, calcall or recalcfc";
    if (in.optAlgorithm != "rfo" && in.optAlgorithm != "gediis") return "optAlgorithm must be rfo or gediis";
    if (in.recalcFC < 0 || in.recalcFC > 1000) return "recalcFC must be between 1 and 1000";
    {
        const bool ts_job = job_has_ts(job);
        const bool recalc = ts_job ? in.tsHessian == "recalcfc" : in.optHessian == "recalcfc";
        if (recalc && in.recalcFC < 1)
            return "RecalcFC=N needs N >= 1 (recalcFC: the Hessian is computed at step 1 and every N-th step)";
    }
    if (in.hessian != "analytic" && in.hessian != "numerical") return "hessian must be analytic or numerical";
    if (in.initialHessian != "auto" && in.initialHessian != "analytic" && in.initialHessian != "model")
        return "initialHessian must be auto, analytic or model";
    if (job_has_scan(job)) {
        if (in.scan.empty())
            return "the scan job needs \"scan\": the ModRedundant line N1 N2 [N3 [N4]] S nsteps stepsize (e.g. \"1 2 S 10 "
                   "0.05\")";
        const std::string e = parse_scan_line(in.scan, atom_count(in), nullptr);
        if (!e.empty()) return "scan: " + e;
        if (in.scanStart && !std::isfinite(*in.scanStart)) return "scanStart must be a finite number";
    }
    if (withdrawn_method_name(in.spMethod)) return withdrawn_method_message(in.spMethod);
    if (!in.spMethod.empty() && canonical_method_name(in.spMethod).empty())
        return "spMethod must be HF (RHF), " + correlated_methods_text();
    if (!in.spBasis.empty() && canonical_basis_name(in.spBasis).empty()) return "unknown basis set '" + in.spBasis + "' for spBasis";
    if (!(std::isfinite(in.temperature) && in.temperature > 0.0 && in.temperature <= 1.0e5))
        return "temperature must be between 0 and 100000 K";
    if (!(std::isfinite(in.pressure) && in.pressure > 0.0 && in.pressure <= 1.0e12)) return "pressure must be positive (Pa)";
    if (in.optConvergence != "normal" && in.optConvergence != "tight") return "optConvergence must be normal or tight";
    if (in.maxSteps < 1 || in.maxSteps > 1000) return "maxSteps must be between 1 and 1000";
    if (in.scfStability != "check" && in.scfStability != "follow" && in.scfStability != "off")
        return "scfStability must be check, follow or off";
    if (canonical_fci_algorithm(in.fciAlgorithm).empty()) return "fciAlgorithm must be csf or determinants";
    if (!in.scfAlgorithm.empty() && canonical_scf_algorithm(in.scfAlgorithm).empty()) return "scfAlgorithm must be diis, ediis or qc";
    if (!in.scfFallback.empty() && canonical_scf_fallback(in.scfFallback).empty()) return "scfFallback must be qc or none";
    return "";
}

// The Output of a finished job other than "energy": its final energy calculation and the job.
void set_job_result(Output& out, JobResult jr, const MolecularInput& mi, const MolecularResult& prepared) {
    out.molecular = final_point_result(jr, mi);
    out.molecular->estimate = prepared.estimate;
    out.molecular->refusal = jr.estimate.refusal;
    // 28.0: a warning of the final point that the job repeats (possibly after a prefix such as "Final geometry: ")
    // only once
    for (const auto& w : jr.warnings) {
        bool seen = false;
        for (const auto& m : out.molecular->warnings)
            seen = seen || (w.size() >= m.size() && w.compare(w.size() - m.size(), m.size(), m) == 0);
        if (!seen) out.molecular->warnings.push_back(w);
    }
    out.report = out.molecular->report;
    out.error = jr.termination == "normal" ? std::string() : (jr.message.empty() ? "the job did not finish" : jr.message);
    out.job = std::move(jr);
}

// The Output of a finished energy job (out.molecular holds its results).
void set_energy_result(Output& out, JobResult jr) {
    const MolecularResult& m = *out.molecular;
    out.error.clear();
    out.job = std::move(jr);
    if (!m.refusal.empty()) {
        out.error = m.refusal;
        return;
    }
    if (!m.rhf) {
        out.error = out.job->message.empty() ? "no result" : out.job->message;
        return;
    }
    out.report = m.report;
    const RHFResult& h = *m.rhf;
    if (!h.converged)
        out.error = "SCF did not converge " + scf_failure_text(h);
    else if (!std::isfinite(h.total_energy))
        out.error = "SCF produced non-finite energies";
    else if (m.fci && !m.fci->converged)
        out.error = "Full-CI did not converge in " + std::to_string(m.fci->iterations) + " iterations";
    else if (m.input.method != "RHF" && !m.fci && !m.cc && !m.so)  // 29.0: until 28.0 without an error message
        out.error = out.job->message.empty() ? "no result of " + m.input.method : out.job->message;
}

Output run_molecular_calculation(const Input& in0, const OutputSink& sink) {
    Output out;
    out.input = in0;
    Input in = in0;
    try {
        const std::string je = job_input_error(in);
        if (!je.empty()) throw std::runtime_error(je);
        in.job = canonical_job_type(in.job);
        out.input.job = in.job;
        out.molecular = prepare_molecular(molecular_input(in));
        out.input.R = out.molecular->input.R;
        out.input.ROO = out.molecular->input.r_oo;
        out.input.molecule = out.molecular->input.molecule;
        out.input.basis = out.molecular->input.basis;
        out.input.method = out.molecular->input.method;
        const JobSettings js = job_settings(in);
        if (job_has_scan(js.type)) {
            const std::string why = plan_scan(out.molecular->molecule, js, nullptr);
            if (!why.empty()) throw std::runtime_error("the scan is not possible: " + why);
        }
        if (in.estimateOnly) {
            out.report = molecular_report(*out.molecular);
            std::optional<MolecularResult> sp;
            if (job_has_single_point(js.type)) {
                MolecularInput m2 = molecular_input(in);
                if (!js.sp_method.empty()) m2.method = js.sp_method;
                if (!js.sp_basis.empty()) m2.basis = js.sp_basis;
                sp = prepare_molecular(m2);
            }
            JobResult jr;
            jr.settings = js;
            jr.estimate = estimate_job(*out.molecular, js, sp ? &*sp : nullptr);
            jr.termination = "estimate";
            out.job = jr;
            return out;
        }
        const std::string echo = in.echo.empty() ? input_echo(out.input) : in.echo;
        // 13.0: the appendix of the output file (basis set, orbitals, archive) describes the
        // results exactly as they are returned: the appendix writer fills `out` as it is returned
        // (after the appendix the job only adds the termination banner to its output text). Not
        // for print level 0 (the points of the app's potential curve, whose output is not kept).
        const bool with_appendix = in.printLevel > 0;
        bool filled = false;
        if (js.type != "energy") {
            const MolecularResult prepared = *out.molecular;
            const MolecularInput mi = molecular_input(in);
            AppendixWriter appendix;
            if (with_appendix)
                appendix = [&](const JobResult& r) {
                    set_job_result(out, r, mi, prepared);
                    filled = true;
                    return output_appendix(out);
                };
            JobResult jr = run_job(mi, js, sink, echo, appendix);
            if (filled)
                out.job->output = std::move(jr.output);
            else
                set_job_result(out, std::move(jr), mi, prepared);
            return out;
        }
        AppendixWriter appendix;
        if (with_appendix)
            appendix = [&](const JobResult& r) {
                set_energy_result(out, r);
                filled = true;
                return output_appendix(out);
            };
        JobResult jr = run_energy_job(*out.molecular, js, sink, echo, appendix);
        if (filled)
            out.job->output = std::move(jr.output);
        else
            set_energy_result(out, std::move(jr));
    } catch (const std::exception& e) {
        out.error = e.what();
    } catch (...) {
        out.error = "unknown internal error";
    }
    return out;
}

}  // namespace

std::string input_echo(const Input& in) {
    std::string s;
    auto kv = [&](const char* k, const std::string& v) { s += strprintf("    %-16s = %s\n", k, v.c_str()); };
    kv("molecule", in.molecule);
    kv("job", in.job);
    kv("method", in.method);
    kv("basis", in.basis);
    const std::string mol = canonical_molecule_name(in.molecule);
    if (mol == "custom") {
        if (!in.geometryFile.empty()) kv("geometry", in.geometryFile);
        kv("title", in.title.empty() ? "(none)" : in.title);
        kv("charge", strprintf("%d", in.charge));
        kv("multiplicity", strprintf("%d", in.multiplicity));
        s += strprintf("    %-16s   %zu atoms, Cartesian coordinates (angstrom):\n", "", in.atoms.size());
        for (std::size_t i = 0; i < in.atoms.size(); ++i) {
            const Atom& a = in.atoms[i];
            s += strprintf("    %-16s   %-2s %16.10f %16.10f %16.10f\n", "",
                           (a.symbol.empty() ? element_symbol(a.Z) : a.symbol).c_str(), a.position[0] * kBohrInAngstrom,
                           a.position[1] * kBohrInAngstrom, a.position[2] * kBohrInAngstrom);
        }
    }
    if (mol == "H2O2") kv("R_OO", strprintf("%.10f bohr (%.8f angstrom)", in.ROO, in.ROO * kBohrInAngstrom));
    // 15.0: the atoms and molecules of the menu (presets) have fixed geometries; charge,
    // multiplicity and reference of every molecule
    if (mol.empty()) {
        if (const MoleculePreset* pr = find_molecule_preset(in.molecule)) {
            kv("geometry", pr->key + strprintf(" (%zu atom%s, %s)", pr->atoms.size(), pr->atoms.size() == 1 ? "" : "s",
                                               in.atoms.empty() ? "default geometry" : "coordinates of the input"));
            // the geometry parameters changed in the app: the coordinates sent with the input
            for (std::size_t i = 0; i < in.atoms.size(); ++i) {
                const Atom& a = in.atoms[i];
                s += strprintf("    %-16s   %-2s %16.10f %16.10f %16.10f\n", "",
                               (a.symbol.empty() ? element_symbol(a.Z) : a.symbol).c_str(), a.position[0] * kBohrInAngstrom,
                               a.position[1] * kBohrInAngstrom, a.position[2] * kBohrInAngstrom);
            }
        }
    }
    if (mol != "custom" && !mol.empty()) kv("R", strprintf("%.10f bohr (%.8f angstrom)", in.R, in.R * kBohrInAngstrom));
    if (mol != "custom") {
        if (in.chargeGiven) kv("charge", strprintf("%d", in.charge));
        if (in.multiplicityGiven) kv("multiplicity", strprintf("%d", in.multiplicity));
    }
    if (!in.reference.empty()) kv("reference", in.reference);
    if (mol == "H2O" || mol == "H2O2" || mol == "NH3") kv("angle", strprintf("%.6f degrees", in.angle));
    if (mol == "H2O2") kv("dihedral", strprintf("%.6f degrees", in.dihedral));
    if (job_has_single_point(canonical_job_type(in.job))) {
        kv("sp_method", in.spMethod.empty() ? "(same as method)" : in.spMethod);
        kv("sp_basis", in.spBasis.empty() ? "(same as basis)" : in.spBasis);
    }
    if (job_has_frequencies(canonical_job_type(in.job))) {
        kv("temperature", strprintf("%.2f K", in.temperature));
        kv("pressure", strprintf("%.2f Pa", in.pressure));
    }
    if (job_has_scan(canonical_job_type(in.job))) {
        JobSettings js;
        ScanCoordinate sc;
        const int n = atom_count(in);
        const bool ok = parse_scan_line(in.scan, n, &js).empty() && parse_scan_coordinate(js.scan_coordinate, n, &sc).empty();
        const bool bond = ok && sc.letter == "B";
        kv("scan", in.scan + (ok ? strprintf("   (%s, %d points; step in %s)", sc.kind.c_str(), js.scan_steps + 1,
                                             bond ? "angstrom" : "degrees")
                                 : ""));
        if (in.scanStart)
            kv("scan_start", bond ? strprintf("%.8f angstrom", *in.scanStart) : strprintf("%.6f degrees", *in.scanStart));
        else
            kv("scan_start", "(the value at the input geometry)");
    }
    if ((job_has_ts(canonical_job_type(in.job)) || job_has_frequencies(canonical_job_type(in.job))) &&
        (in.method == "FCI" || in.method == "CCSD" || in.method == "CCSD(T)" || in.method == "fci" ||
         in.method == "ccsd" || in.method == "ccsd(t)" ||
         // 29.0: the other correlated methods where the numerical Hessian is asked for (until 28.0 not repeated)
         (in.hessian == "numerical" && canonical_method_name(in.method) != "RHF")))
        kv("hessian", in.hessian == "numerical" ? "numerical (central differences of analytic gradients)"
                                                : "analytic (numerical if it does not fit in memory)");
    if (job_has_ts(canonical_job_type(in.job))) {
        kv("ts_hessian", in.tsHessian == "calcall" ? std::string("calcall (Hessian computed at every step)")
                         : in.tsHessian == "recalcfc"
                             ? strprintf("recalcfc=%d (Hessian computed at step 1 and every %d steps, Bofill updates between)",
                                         in.recalcFC, in.recalcFC)
                             : std::string("calcfc (Hessian computed at the first step, then Bofill updates)"));
        kv("eigen_test", in.eigenTest ? "yes (exactly one negative eigenvalue)" : "no");
    }
    if (job_uses_optimizer(canonical_job_type(in.job))) {
        if (!job_has_ts(canonical_job_type(in.job))) {
            if (in.optHessian == "calcfc") kv("opt_hessian", "calcfc (Hessian computed at the first step, then BFGS updates)");
            else if (in.optHessian == "calcall") kv("opt_hessian", "calcall (Hessian computed at every step)");
            else if (in.optHessian == "recalcfc")
                kv("opt_hessian", strprintf("recalcfc=%d (Hessian computed at step 1 and every %d steps, BFGS updates between)",
                                            in.recalcFC, in.recalcFC));
            kv("opt_algorithm", in.optAlgorithm == "gediis" ? "gediis (hybrid GEDIIS/RFO, Li and Frisch 2006)"
                                                            : "rfo (rational-function optimisation)");
        }
        if (in.initialHessian != "auto" && in.optHessian == "auto")
            kv("initial_hessian", in.initialHessian == "analytic" ? "analytic (the Hessian of the method at the first point)"
                                                                  : "model (Lindh)");
        kv("opt_convergence", in.optConvergence);
        kv("max_steps", std::to_string(in.maxSteps));
    }
    if (!in.fciIrrep.empty())
        kv("fci_irrep", in.fciIrrep == "auto" ? "auto (the lowest state of all representations)" : in.fciIrrep);
    if (!in.fciAlgorithm.empty())
        kv("fci_algorithm", in.fciAlgorithm == "determinants" ? "determinants" : "csf (configuration state functions)");
    kv("scf_stability", in.scfStability == "follow" ? "follow (continue from a lower SCF solution if one exists)"
                        : in.scfStability == "off"  ? "off (no stability analysis)"
                                                     : "check (warn if a lower SCF solution exists)");
    // 29.0: only if they are given
    if (!in.scfAlgorithm.empty())
        kv("scf_algorithm", in.scfAlgorithm == "ediis" ? "ediis (EDIIS far from convergence, DIIS close to it)"
                            : in.scfAlgorithm == "qc"  ? "qc (quadratically convergent from the first orbitals on)"
                                                       : "diis");
    if (!in.scfFallback.empty())
        kv("scf_fallback", in.scfFallback == "none" ? "none (no switch to the quadratically convergent SCF)"
                                                    : "qc (switch to the quadratically convergent SCF if the SCF stalls or does not converge)");
    // 28.0 (B9, OI-40): the SCF thresholds, only when they are not the defaults (scf_convergence = tight; the
    // JSON keys energyConvergence and gradientConvergence), so that the echo of every other input is unchanged
    if (in.energyConvergence != 1.0e-10 || in.gradientConvergence != 1.0e-7)
        kv("scf_convergence", strprintf("%s (|dE| < %.0e E_h, max |X'(FPS - SPF)X| < %.0e)",
                                        in.energyConvergence == 1.0e-10 && in.gradientConvergence == 1.0e-9 ? "tight" : "as given",
                                        in.energyConvergence, in.gradientConvergence));
    kv("threads", in.threads == 0 ? "all cores" : std::to_string(in.threads));
    kv("memory", strprintf("%.0f MB (two-electron integrals in memory up to this size)", in.memoryMB));
    kv("fci_memory", strprintf("%.0f MB (limit of Full-CI, coupled cluster and correlated gradients)", in.fciMemoryMB));
    return s;
}

std::string validate(const Input& in) {
    if (!general_molecule_name(in.molecule))
        return "molecule must be HeH+, H2, LiH, H2O, H2O2, NH3, an atom H–Ar, H2+, H3+, H5+, N2, O2, F2, Cl2, NO, NO2, CO, CO2, N2O, H2CO, CH4 "
               "or custom";
    if (!is_heh_input(in)) {
        const std::string e = validate_molecular(molecular_input(in));
        return e.empty() ? job_input_error(in) : e;
    }
    if (canonical_job_type(in.job) != "energy")
        return "HeH+ in an STO-nG basis (Szabo–Ostlund) supports only the energy job; choose a Gaussian basis set "
               "(6-31G ... 6-311++G(3df,3pd), def2-SVP ... def2-QZVPPD, aug-cc-pVDZ ... aug-cc-pV5Z) for the other jobs";
    auto positive = [](double v) { return std::isfinite(v) && v > 0.0; };
    if (!positive(in.R)) return "R must be a positive, finite number (bohr)";
    if (!positive(in.zeta1)) return "zeta1 must be a positive, finite number";
    if (!positive(in.zeta2)) return "zeta2 must be a positive, finite number";
    if (!positive(in.ZA)) return "ZA must be a positive, finite number";
    if (!positive(in.ZB)) return "ZB must be a positive, finite number";
    if (in.nGaussians < 1 || in.nGaussians > 3) return "nGaussians must be 1, 2 or 3";
    if (in.maxIter < 1) return "maxIter must be at least 1";
    if (!positive(in.convergence)) return "convergence must be a positive, finite number";
    if (in.printLevel < 0 || in.printLevel > 2) return "printLevel must be 0, 1 or 2";
    return "";
}

Output run_calculation(const Input& in, const OutputSink& sink) {
    if (general_molecule_name(in.molecule) && !is_heh_input(in)) return run_molecular_calculation(in, sink);
    Output out;
    out.input = in;
    try {
        out.error = validate(in);
        if (!out.error.empty()) return out;

        DiatomicBasis basis;
        basis.n_gaussians = in.nGaussians;
        basis.r = in.R;
        basis.zeta1 = in.zeta1;
        basis.zeta2 = in.zeta2;
        basis.za = in.ZA;
        basis.zb = in.ZB;
        HFOptions opt;
        opt.exact_erf = in.exactErf;
        opt.max_iter = in.maxIter;
        opt.convergence = in.convergence;
        opt.print_level = in.printLevel;

        TwoElectronDiatomicHF hf(basis, opt);
        out.hf = hf.run();
        out.hf_report = out.hf->report;
        out.report = out.hf_report;

        const bool finite = std::isfinite(out.hf->total_energy);
        if (!out.hf->converged || !finite) {
            out.error = out.hf->converged ? "SCF produced non-finite energies"
                                          : "SCF did not converge in " + std::to_string(in.maxIter) +
                                                " iterations";
            return out;
        }

        out.fci = run_fci(out.hf->H, out.hf->eri, out.hf->C, out.hf->nuclear_repulsion,
                          out.hf->total_energy);
        out.report += fci_report(*out.fci, in.printLevel);
    } catch (const std::exception& e) {
        out.error = e.what();
    } catch (...) {
        out.error = "unknown internal error";
    }
    return out;
}

}  // namespace psilab
