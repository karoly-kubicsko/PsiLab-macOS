//
//  DecodingTests.swift
//  PsiLabTests
//
//  28.0 (review of 27.0, R-14, WP6, test 2c): real backend JSON decoded into the app's result types
//  (PsiLabOutput, NuclearResult, H2PlusStates, H2PlusCurves). The fixtures in Fixtures/ are written by
//  the backend's command-line programs (Fixtures/regenerate.sh). The tests assert key fields —
//  energies, labels, units — not only that decoding succeeds. Reference values: the fixtures (to
//  1e-8 E_h, the backend's own output), and where one exists an independent value (Szabo & Ostlund,
//  the closed-form overlap of H₂⁺, the exact H₂⁺ energy, the CI anchor of H₂O RHF/cc-pVDZ).
//

import XCTest
@testable import PsiLab

@MainActor
final class DecodingTests: XCTestCase {

    // MARK: HeH⁺, Szabo–Ostlund

    func testHeHSzaboOstlund() throws {
        let out = try Fixtures.output("heh-szabo-ostlund-sto3g.json")
        XCTAssertFalse(out.isGeneral, "the Szabo–Ostlund echo has no molecule key")
        XCTAssertEqual(out.input.basis, "STO-3G")
        XCTAssertEqual(out.input.nGaussians, 3)
        XCTAssertEqual(out.input.R, 1.4632)
        XCTAssertNil(out.error)
        let hf = try XCTUnwrap(out.hf)
        let fci = try XCTUnwrap(out.fci)
        XCTAssertTrue(hf.converged)
        // Szabo & Ostlund, Appendix B: E(HF) = -2.860662 E_h at R = 1.4632 bohr
        XCTAssertEqual(hf.totalEnergy, -2.860662, accuracy: 1e-6)
        XCTAssertEqual(hf.totalEnergy, -2.860661991515852, accuracy: 1e-10)
        XCTAssertEqual(fci.totalEnergy, -2.8807118482212237, accuracy: 1e-10)
        XCTAssertEqual(fci.correlationEnergy, fci.totalEnergy - hf.totalEnergy, accuracy: 1e-12)
        XCTAssertEqual(hf.nuclearRepulsion, 2.0 / 1.4632, accuracy: 1e-12, "Z_A Z_B / R in E_h")
        XCTAssertEqual(hf.orbitalEnergies.count, 2)
        XCTAssertEqual(hf.integrals.S12, 0.4508, accuracy: 1e-4, "S12 of Szabo & Ostlund, Appendix B")
        XCTAssertFalse(out.report.isEmpty)
    }

    func testHeHSummaryText() throws {
        let m = TestModels.fresh()
        m.result = try Fixtures.output("heh-szabo-ostlund-sto3g.json")
        let lines = try XCTUnwrap(m.summaryText()).components(separatedBy: "\n")
        XCTAssertEqual(lines[0], "ΨLab – HeH+ (STO-3G)")
        XCTAssertEqual(lines[1], "R = 0.7743 Å (1.4632 bohr), zeta(He) = 2.0925, zeta(H) = 1.2400, Abramowitz–Stegun erf")
        XCTAssertTrue(lines.contains("  total energy:         -2.86066199 E_h"))
        XCTAssertTrue(lines.contains("Full-CI"))
        XCTAssertTrue(lines.contains("  total energy:         -2.88071185 E_h"))
    }

    // MARK: General path

    func testH2ORHFSinglePoint() throws {
        let out = try Fixtures.output("h2o-rhf-ccpvdz.json")
        XCTAssertTrue(out.isGeneral)
        XCTAssertNil(out.error)
        let rhf = try XCTUnwrap(out.rhf)
        XCTAssertTrue(rhf.converged)
        // the CI anchor of the review (A.4): RHF H₂O/cc-pVDZ at the default geometry -76.02679 E_h
        XCTAssertEqual(rhf.totalEnergy, -76.02679, accuracy: 1e-5)
        XCTAssertEqual(rhf.totalEnergy, -76.02679981838659, accuracy: 1e-8)
        XCTAssertEqual(rhf.electronicEnergy + rhf.nuclearRepulsion, rhf.totalEnergy, accuracy: 1e-10)
        XCTAssertEqual(rhf.reference, "RHF")
        XCTAssertEqual(out.referenceLabel, "RHF")
        XCTAssertEqual(rhf.occupiedOrbitals, 5)
        XCTAssertEqual(try XCTUnwrap(rhf.homo), -0.49314920081571967, accuracy: 1e-8)
        let basis = try XCTUnwrap(out.basis)
        XCTAssertEqual(basis.name, "cc-pVDZ")
        XCTAssertEqual(basis.functions, 24)
        XCTAssertEqual(basis.functionTypes, "spherical harmonics (5D, 7F)")
        XCTAssertEqual(basis.cartesianD, false)
        let mol = try XCTUnwrap(out.molecule)
        XCTAssertEqual(mol.name, "H2O")
        XCTAssertEqual(mol.electrons, 10)
        XCTAssertEqual(mol.charge, 0)
        XCTAssertEqual(mol.R, 1.8088, accuracy: 1e-12, "bohr")
        XCTAssertEqual(try XCTUnwrap(mol.angle), 104.52, accuracy: 1e-12, "degrees")
        let job = try XCTUnwrap(out.job)
        XCTAssertEqual(job.type, "energy")
        XCTAssertEqual(job.title, "Energy")
        XCTAssertEqual(job.termination, "normal")
        XCTAssertEqual(job.finalEnergyLabel, "HF/cc-pVDZ")
        XCTAssertEqual(out.input.method, "RHF", "the backend echoes HF as RHF")
        XCTAssertEqual(out.methodTitle, "HF")
        XCTAssertEqual(out.compositeLevel, "HF/cc-pVDZ")
        XCTAssertEqual(out.moleculeTitle, "H₂O")
        XCTAssertEqual(out.orbitals?.sets.first?.kind, "canonical")
        // 28.0 (OI-01): the RHF set keeps the keys of 27.0 (no spin, no note)
        XCTAssertEqual(out.orbitals?.sets.count, 1)
        XCTAssertEqual(out.orbitals?.sets.first?.title, "RHF canonical orbitals")
        XCTAssertNil(out.orbitals?.sets.first?.spin)
        XCTAssertNil(out.orbitals?.sets.first?.note)
        XCTAssertEqual(out.orbitals?.sets.first?.orbitals.reduce(0) { $0 + $1.occupation }, 10, "2 × 5 electrons")
        XCTAssertTrue(out.output?.contains("ΨLab") ?? false, "the output file")
        XCTAssertEqual(Fmt.moleculeGeometry(mol), "R(O–H) = 0.9572 Å (1.8088 bohr), angle H–O–H = 104.52°")
    }

    func testOptFreqSinglePointJob() throws {
        let out = try Fixtures.output("h2o-optfreqsp-mp2-ccpvdz-hf-sto3g.json")
        XCTAssertNil(out.error)
        let job = try XCTUnwrap(out.job)
        XCTAssertEqual(job.type, "opt+freq+sp")
        XCTAssertEqual(job.title, "Optimisation + frequencies + single-point energy")
        XCTAssertEqual(job.termination, "normal")
        XCTAssertEqual(job.finalEnergyLabel, "MP2/cc-pVDZ")
        XCTAssertEqual(job.singlePointMethod, "MP2")
        XCTAssertEqual(job.singlePointBasis, "cc-pVDZ")
        XCTAssertEqual(try XCTUnwrap(job.finalEnergy), -76.2298547967809, accuracy: 1e-8)
        XCTAssertEqual(out.compositeLevel, "MP2/cc-pVDZ//HF/STO-3G")

        let opt = try XCTUnwrap(out.optimization)
        XCTAssertTrue(opt.converged)
        XCTAssertFalse(opt.isTransitionState)
        XCTAssertEqual(opt.steps, 4)
        XCTAssertEqual(opt.finalEnergy, -74.96590121729086, accuracy: 1e-8)
        XCTAssertEqual(opt.finalParameters.map(\.name), ["R(O1–H2)", "R(O1–H3)", "A(H2–O1–H3)"])
        XCTAssertEqual(opt.finalParameters.map(\.angle), [false, false, true])
        XCTAssertEqual(Fmt.parameter(opt.finalParameters[2]), "A(H2–O1–H3) = 100.0267°")

        let freq = try XCTUnwrap(out.frequencies)
        XCTAssertTrue(freq.analytic)
        XCTAssertFalse(freq.linear)
        XCTAssertEqual(freq.modes.count, 3, "3N − 6 = 3")
        let wavenumbers = freq.modes.map(\.wavenumber)
        for (value, expected) in zip(wavenumbers, [2170.0465555348974, 4140.020798312897, 4391.083618820606]) {
            XCTAssertEqual(value, expected, accuracy: 1e-4, "cm⁻¹")
        }
        XCTAssertEqual(freq.modes.map { Fmt.wavenumber($0) }, ["2170.05", "4140.02", "4391.08"])
        XCTAssertFalse(freq.modes.contains { $0.imaginary })

        let thermo = try XCTUnwrap(out.thermochemistry)
        XCTAssertEqual(thermo.temperature, 298.15)
        XCTAssertEqual(thermo.pressure, 101325)
        XCTAssertEqual(thermo.symmetryNumber, 2)
        XCTAssertEqual(thermo.zeroPointEnergy, 64007.09696207612, accuracy: 1e-6, "J/mol")
        XCTAssertEqual(thermo.totals.gibbs, -76.22321345646563, accuracy: 1e-8, "E_h")
        // ZPE in E_h: the summary converts J/mol with CODATA 2018
        XCTAssertEqual(thermo.zeroPointEnergy / Units.joulePerMolPerHartree,
                       thermo.totals.zeroPoint - thermo.electronicEnergy, accuracy: 1e-8)

        let sp = try XCTUnwrap(out.singlePoint)
        XCTAssertEqual(sp.method, "MP2")
        XCTAssertEqual(sp.energy, -76.2298547967809, accuracy: 1e-8)
        XCTAssertEqual(sp.rhfEnergy, -76.02312313402989, accuracy: 1e-8)
    }

    func testUHFOpenShellUMP2() throws {
        let out = try Fixtures.output("o2-ump2-sto3g.json")
        XCTAssertNil(out.error)
        // the backend echoes a molecule of the menu as the geometry it built: "custom", with the
        // O–O distance of the preset (1.20752 Å = 2.2818820900 bohr) in R. 28.0 (R-33): the CODATA 2018
        // bohr (27.0, CODATA 2022: 2.2818820915561653)
        XCTAssertEqual(out.input.molecule, "custom")
        XCTAssertEqual(out.input.R, 1.20752 / 0.529177210903, accuracy: 1e-12)
        XCTAssertEqual(out.input.R, 2.28188209000811, accuracy: 1e-12)
        XCTAssertEqual(out.input.reference, "UHF")
        let rhf = try XCTUnwrap(out.rhf)
        XCTAssertEqual(rhf.reference, "UHF")
        XCTAssertEqual(out.referenceLabel, "UHF")
        XCTAssertEqual(rhf.multiplicity, 3)
        XCTAssertEqual(rhf.alphaElectrons, 9)
        XCTAssertEqual(rhf.betaElectrons, 7)
        XCTAssertEqual(try XCTUnwrap(rhf.S2Exact), 2.0, accuracy: 1e-12, "S(S + 1) of a triplet")
        XCTAssertEqual(try XCTUnwrap(rhf.S2), 2.003410859349499, accuracy: 1e-8)
        XCTAssertEqual(rhf.totalEnergy, -147.63394775716498, accuracy: 1e-8)
        let correlated = try XCTUnwrap(out.correlated)
        XCTAssertEqual(correlated.method, "MP2")
        XCTAssertEqual(correlated.label, "UMP2")
        XCTAssertEqual(correlated.title, "UMP2")
        XCTAssertEqual(correlated.reference, "UHF")
        XCTAssertEqual(correlated.totalEnergy, -147.73034625843056, accuracy: 1e-8)
        XCTAssertEqual(correlated.correlationEnergy, correlated.totalEnergy - rhf.totalEnergy, accuracy: 1e-10)
        XCTAssertEqual(try XCTUnwrap(out.correlatedEnergy), correlated.totalEnergy)
        XCTAssertEqual(out.job?.finalEnergyLabel, "UMP2/STO-3G")
        XCTAssertEqual(out.moleculeTitle, "O₂", "a molecule of the menu by its menu title")
    }

    /// 28.0 (OI-01): the UHF orbitals of triplet O₂ (16 electrons, 9 alpha and 7 beta; STO-3G, 10
    /// orbitals): two sets, alpha and beta, occupations 1/0, HOMO and LUMO per spin. 27.0 showed one
    /// set "RHF canonical orbitals" with 9 × 2 = 18 electrons.
    func testO2UHFOrbitals() throws {
        let out = try Fixtures.output("o2-ump2-sto3g.json")
        let orbitals = try XCTUnwrap(out.orbitals)
        XCTAssertEqual(orbitals.sets.count, 2)
        guard orbitals.sets.count == 2 else { return }
        let alpha = orbitals.sets[0], beta = orbitals.sets[1]
        XCTAssertEqual(alpha.title, "UHF canonical alpha orbitals")
        XCTAssertEqual(beta.title, "UHF canonical beta orbitals")
        XCTAssertEqual(alpha.spin, "alpha")
        XCTAssertEqual(beta.spin, "beta")
        XCTAssertNil(alpha.note)
        XCTAssertEqual(alpha.kind, "canonical")
        XCTAssertFalse(beta.isNatural)
        XCTAssertEqual(alpha.orbitals.count, 10, "9 occupied + 1 virtual (all 10 orbitals)")
        XCTAssertEqual(beta.orbitals.count, 10, "7 occupied + 3 virtual")
        XCTAssertEqual(alpha.coefficients.count, 10)
        XCTAssertEqual(beta.coefficients.count, 10)
        let electrons = (alpha.orbitals + beta.orbitals).reduce(0) { $0 + $1.occupation }
        XCTAssertEqual(electrons, 16, "the occupations add up to the electrons of O₂")
        XCTAssertEqual(Set(alpha.orbitals.map(\.occupation) + beta.orbitals.map(\.occupation)), [0, 1])
        XCTAssertEqual(alpha.orbitals[8].label, "HOMO")
        XCTAssertEqual(alpha.orbitals[9].label, "LUMO")
        XCTAssertEqual(beta.orbitals[6].label, "HOMO")
        XCTAssertEqual(beta.orbitals[7].label, "LUMO")
        // the energies of each spin are those of the SCF
        let rhf = try XCTUnwrap(out.rhf)
        XCTAssertEqual(try XCTUnwrap(alpha.orbitals[8].energy), try XCTUnwrap(rhf.homo), accuracy: 1e-12)
        XCTAssertEqual(try XCTUnwrap(beta.orbitals[6].energy), -0.4449915226381512, accuracy: 1e-8, "the beta HOMO of the SCF")
        // the texts of the Orbitals page
        XCTAssertEqual(OrbitalExplorer.occupationText(1, spin: "alpha"), "occupied (1 alpha electron)")
        XCTAssertEqual(OrbitalExplorer.occupationText(1, spin: "beta"), "occupied (1 beta electron)")
        XCTAssertEqual(OrbitalExplorer.occupationText(0, spin: "beta"), "virtual")
        // the orbitals go back to the backend with spin (and without a note)
        let json = try PsiLabEngine.orbitalsJSON(orbitals)
        XCTAssertTrue(json.contains("\"spin\":\"beta\""))
        XCTAssertFalse(json.contains("\"note\""))
    }

    /// 28.0 (OI-01): the ROHF orbitals of triplet O₂ (STO-3G): one set, 7 doubly and 2 singly occupied
    /// orbitals (2 × 7 + 2 = 16 electrons), with the note on the canonicalisation (the canonical ROHF
    /// orbitals are not unique). The R-16 stability check finds this ROHF solution unstable (a warning);
    /// that does not matter for the orbitals' format.
    func testO2ROHFOrbitals() throws {
        let out = try Fixtures.output("o2-rohf-sto3g.json")
        XCTAssertNil(out.error)
        let rhf = try XCTUnwrap(out.rhf)
        XCTAssertEqual(rhf.reference, "ROHF")
        XCTAssertEqual(rhf.alphaElectrons, 9)
        XCTAssertEqual(rhf.betaElectrons, 7)
        XCTAssertEqual(rhf.totalEnergy, -147.6321680099026, accuracy: 1e-8)
        let orbitals = try XCTUnwrap(out.orbitals)
        XCTAssertEqual(orbitals.sets.count, 1)
        let set = try XCTUnwrap(orbitals.sets.first)
        XCTAssertEqual(set.title, "ROHF canonical orbitals")
        XCTAssertNil(set.spin)
        let note = try XCTUnwrap(set.note)
        XCTAssertTrue(note.hasPrefix("Canonical ROHF orbitals are not unique"))
        XCTAssertTrue(note.contains("Roothaan effective Fock matrix"))
        XCTAssertEqual(set.orbitals.count, 10)
        XCTAssertEqual(set.orbitals.map(\.occupation), [2, 2, 2, 2, 2, 2, 2, 1, 1, 0])
        XCTAssertEqual(set.orbitals.reduce(0) { $0 + $1.occupation }, 16)
        XCTAssertEqual(set.orbitals[8].label, "HOMO", "the highest singly occupied orbital")
        XCTAssertEqual(set.orbitals[9].label, "LUMO")
        XCTAssertEqual(try XCTUnwrap(set.orbitals[8].energy), try XCTUnwrap(rhf.homo), accuracy: 1e-12)
        XCTAssertEqual(OrbitalExplorer.occupationText(2, spin: nil), "occupied (2 electrons)")
        XCTAssertEqual(OrbitalExplorer.occupationText(1, spin: nil), "occupied (1 electron)")
        XCTAssertTrue(try PsiLabEngine.orbitalsJSON(orbitals).contains("\"note\""))
    }

    func testRelaxedScan() throws {
        let out = try Fixtures.output("h2o2-scan-dihedral-hf-sto3g.json")
        XCTAssertNil(out.error)
        let scan = try XCTUnwrap(out.scan)
        XCTAssertEqual(scan.coordinate.type, "dihedral")
        XCTAssertEqual(scan.coordinate.definition, "D(H3–O1–O2–H4)")
        XCTAssertEqual(scan.coordinate.atoms, [3, 1, 2, 4])
        XCTAssertEqual(scan.coordinate.unit, "degrees")
        XCTAssertTrue(scan.isAngular)
        XCTAssertTrue(scan.relaxed)
        XCTAssertTrue(scan.converged)
        XCTAssertEqual(scan.message, "All 5 points converged.")
        XCTAssertEqual(scan.points.map(\.value), [60, 90, 120, 150, 180])
        XCTAssertEqual(scan.lowest, 2)
        XCTAssertEqual(scan.points[scan.lowest].relativeEnergy, 0)
        XCTAssertEqual(scan.points[2].energy, -148.76498733749327, accuracy: 1e-8)
        for p in scan.points {
            XCTAssertEqual(p.relativeEnergy, p.energy - scan.points[scan.lowest].energy, accuracy: 1e-10)
        }
        let minimum = try XCTUnwrap(scan.extrema.first)
        XCTAssertEqual(minimum.kind, "minimum")
        XCTAssertEqual(minimum.index, 2)
        XCTAssertEqual(minimum.value, 132.97807716224932, accuracy: 1e-6, "degrees")
        XCTAssertEqual(Fmt.scanValue(minimum.value, angular: true), "132.98°")
        XCTAssertEqual(out.job?.title, "Relaxed potential energy surface scan")
    }

    func testTransitionStateSearch() throws {
        let out = try Fixtures.output("nh3-tsfreq-hf-sto3g.json")
        XCTAssertNil(out.error)
        XCTAssertEqual(JobChoice(rawValue: out.input.job), .tsFreq)
        let opt = try XCTUnwrap(out.optimization)
        XCTAssertTrue(opt.converged)
        XCTAssertTrue(opt.isTransitionState)
        XCTAssertEqual(opt.negativeEigenvalues, 1)
        XCTAssertEqual(opt.finalEnergy, -55.43766531864203, accuracy: 1e-8)
        XCTAssertEqual(Fmt.tsHessian(opt), "CalcFC (1 computed), 1 negative eigenvalue")
        let freq = try XCTUnwrap(out.frequencies)
        XCTAssertEqual(freq.pointGroup, "D3h", "planar NH₃")
        XCTAssertEqual(Fmt.pointGroup(try XCTUnwrap(freq.pointGroup)), "D₃ₕ")
        XCTAssertEqual(freq.modes.filter(\.imaginary).count, 1, "a transition state: one imaginary frequency")
        let first = try XCTUnwrap(freq.modes.first)
        XCTAssertTrue(first.imaginary)
        XCTAssertEqual(first.wavenumber, -1081.3487199299966, accuracy: 1e-4, "negative = imaginary")
        XCTAssertEqual(first.symmetry, "A2''")
        XCTAssertEqual(Fmt.wavenumber(first), "1081.35i")
        // the summary confirms the transition state
        let m = TestModels.fresh()
        m.result = out
        XCTAssertTrue(m.summaryText()?.contains("  transition state:     confirmed (one imaginary frequency)") ?? false)
    }

    func testEffectiveCorePotential() throws {
        let out = try Fixtures.output("hi-hf-def2svp-ecp.json")
        XCTAssertNil(out.error)
        XCTAssertTrue(out.input.isCustom)
        XCTAssertEqual(out.moleculeNameSource, "HI")
        let mol = try XCTUnwrap(out.molecule)
        XCTAssertEqual(mol.formula, "HI")
        XCTAssertEqual(mol.custom, true)
        XCTAssertEqual(mol.coreElectrons, 28)
        XCTAssertEqual(mol.electrons, 1 + 53 - 28, "the electrons outside the core")
        let iodine = try XCTUnwrap(out.basis?.atoms.first { $0.symbol == "I" })
        XCTAssertEqual(iodine.ecp, "ECP28")
        XCTAssertEqual(iodine.ecpElectrons, 28)
        XCTAssertEqual(iodine.basis, "def2-SVP")
        XCTAssertEqual(out.orbitals?.atoms.first { $0.symbol == "I" }?.ecp?.core, 28)
        XCTAssertNil(out.orbitals?.atoms.first { $0.symbol == "H" }?.ecp)
        XCTAssertEqual(try XCTUnwrap(out.rhf).totalEnergy, -297.23153166335453, accuracy: 1e-8)
        XCTAssertEqual(Fmt.moleculeGeometry(mol), "HI, 2 atoms, Cartesian coordinates")
    }

    // MARK: Errors and refusals

    func testBackendErrorJSON() throws {
        let out = try Fixtures.output("error-o2-rhf.json")
        XCTAssertEqual(out.error, "restricted Hartree–Fock (RHF) needs a closed-shell singlet; multiplicity 3 needs UHF or ROHF")
        XCTAssertNil(out.rhf)
        XCTAssertNil(out.job)
        XCTAssertEqual(out.input.molecule, "O2")
        XCTAssertEqual(out.input.reference, "RHF")
        XCTAssertTrue(out.isGeneral)
    }

    /// R-25 (fixed in WP2): the fallback JSON of psilab_run_job for an internal error decodes, and the
    /// app shows "internal error" (27.0: "could not be decoded: keyNotFound").
    func testInternalErrorFallbackJSON() throws {
        let json = try Fixtures.text("internal-error.json")
        let out = try JSONDecoder().decode(PsiLabOutput.self, from: Data(json.utf8))
        XCTAssertEqual(out.error, "internal error")
        XCTAssertNil(out.hf)
        XCTAssertNil(out.rhf)
        XCTAssertEqual(out.report, "")
        XCTAssertNil(out.output)
        // every key of the input is optional: the defaults; without "molecule" the echo is read as the
        // Szabo–Ostlund one (basis STO-nG)
        XCTAssertEqual(out.input.molecule, "HeH+")
        XCTAssertEqual(out.input.basis, "STO-3G")
        XCTAssertFalse(out.isGeneral)
    }

    /// OI-13 (R-25): a calculation that gives a non-finite number returns an error instead of the
    /// numbers (27.0 showed a NaN energy as 0). The fixture is a real run of psilab-json: HeH⁺ in
    /// STO-3G with the Slater exponents 1e-300 and 1e300, whose SCF orbitals become NaN. The app must
    /// show the backend's message itself, not a generic error.
    func testNonFiniteResultError() throws {
        let out = try Fixtures.output("error-non-finite.json")
        let message = "the calculation gave a non-finite number (NaN or infinity) at /hf/C/0/0, /hf/C/0/1, /hf/C/1/0 "
            + "and 109 more: it failed numerically, and no result is reported; SCF did not converge in 25 iterations"
        XCTAssertEqual(out.error, message)
        XCTAssertEqual(out.userMessage, message, "the message shown to the user is the backend's")
        XCTAssertNil(out.hf)
        XCTAssertNil(out.rhf)
        XCTAssertNil(out.fci)
        XCTAssertNil(out.job)
        XCTAssertEqual(out.input.molecule, "HeH+")
        XCTAssertEqual(out.input.zeta1, 1e-300)
        XCTAssertEqual(out.input.zeta2, 1e300)
        XCTAssertFalse(out.isGeneral)
        XCTAssertFalse(out.report.isEmpty, "the text written before the failure is kept")
    }

    /// OI-13: the error shape of psilab_nuclear_run_job, {"error": …, "levels": []}, here for a grid
    /// that reaches r(O–H) > 3.5 bohr (R-04). It decodes, and the nuclear-motion view shows the message.
    func testNuclearErrorShape() throws {
        let r = try Fixtures.decode(NuclearResult.self, "nuclear-error-grid-range.json")
        let message = "the grid reaches r(O-H) = 4.2312 bohr, beyond the range of the CVRQD surface, r(O-H) <= 3.5 bohr: "
            + "there the surface evaluates part of its terms at 3.5 bohr and decreases with r(O-H) (below its minimum "
            + "beyond 7.1 bohr), which gives spurious levels localised at large r(O-H); lower Re + Rmax (here 2.5000 + 1.5000 bohr)"
        XCTAssertEqual(r.error, message)
        XCTAssertEqual(r.userMessage, message, "the message shown to the user is the backend's")
        XCTAssertTrue(r.levels.isEmpty)
        XCTAssertNil(r.input)
        XCTAssertNil(r.output)
        XCTAssertNil(r.exportId)
    }

    /// OI-13: what the two decoders show: nil for a result, "Calculation cancelled." for a cancelled
    /// run, else the backend's text as it is.
    func testMessagesShownForBackendErrors() throws {
        var out = try Fixtures.output("error-o2-rhf.json")
        XCTAssertEqual(out.userMessage, "restricted Hartree–Fock (RHF) needs a closed-shell singlet; multiplicity 3 needs UHF or ROHF")
        out.error = "calculation cancelled"
        XCTAssertEqual(out.userMessage, "Calculation cancelled.")
        XCTAssertNil(try Fixtures.output("h2o-rhf-ccpvdz.json").userMessage)
        var r = try Fixtures.decode(NuclearResult.self, "h2o-nuclear-radau.json")
        XCTAssertNil(r.userMessage)
        r.error = "calculation cancelled"
        XCTAssertEqual(r.userMessage, "Calculation cancelled.")
        let fallback = try Fixtures.text("internal-error.json")
        let internalError = try JSONDecoder().decode(PsiLabOutput.self, from: Data(fallback.utf8))
        XCTAssertEqual(internalError.userMessage, "internal error")
    }

    func testFullCIEstimateRefusal() throws {
        let out = try Fixtures.output("estimate-h2o-fci-augccpvtz.json")
        XCTAssertNil(out.error)
        XCTAssertEqual(out.input.estimateOnly, true)
        let fci = try XCTUnwrap(out.estimate?.fci)
        XCTAssertFalse(fci.feasible)
        XCTAssertEqual(fci.orbitals, 92)
        XCTAssertEqual(fci.alphaElectrons, 5)
        XCTAssertEqual(fci.determinants, 2418389918328384, accuracy: 1)
        XCTAssertEqual(fci.alphaStrings, 49_177_128)
        XCTAssertEqual(Fmt.count(fci.determinants), "2.42e+15")
        XCTAssertEqual(Fmt.count(fci.alphaStrings), "49,177,128")
        // one vector: 8 bytes per determinant of the largest representation, 4.3 PB as in the backend's message (29.0; until
        // 28.0 all determinants, 17.2 PB)
        let largest = try XCTUnwrap(fci.largestDeterminants)
        XCTAssertEqual(largest, 604598586819800, accuracy: 1)
        XCTAssertEqual(Fmt.memory(fci.determinants * 8 / 1_048_576), "17.2 PB")
        XCTAssertEqual(Fmt.memory(largest * 8 / 1_048_576), "4.3 PB")
        let reason = try XCTUnwrap(fci.reason)
        XCTAssertTrue(reason.contains("6.05e+14 of them in the largest representation (A1)"), reason)
        XCTAssertTrue(reason.contains("One vector of determinants alone would need 4.3 PB"), reason)
        XCTAssertTrue(try XCTUnwrap(out.refusal).hasPrefix("Full-CI is not possible here"), "as the backend writes it (28.0)")
        XCTAssertEqual(out.job?.estimate.refusal, out.refusal)
    }

    /// 28.0 (WP7, R-28): the backend writes Full-CI; a results file of 27.0 or earlier, which has the
    /// old spelling, is read with every text in the Full-CI form except the output file and the report.
    func testFullCIFormOfDecodedTexts() throws {
        let raw = try Fixtures.text("estimate-h2o-fci-augccpvtz.json")
        XCTAssertTrue(raw.contains("Full-CI is not possible here"), "the backend writes Full-CI (28.0)")
        XCTAssertFalse(raw.contains(OldResultsFile.oldFullCI), "and never the old spelling")
        // the same results as ΨLab 27.0 wrote them, with a report in the old spelling
        var old = raw.replacingOccurrences(of: "Full-CI", with: OldResultsFile.oldFullCI)
        let oldReport = OldResultsFile.oldFullCI + " energies"
        old = old.replacingOccurrences(of: "\"report\": \"\"", with: "\"report\": \"\(oldReport)\"")
        XCTAssertTrue(old.contains("\"report\": \"\(oldReport)\""), "the fixture has an empty report")
        let out = try OldResultsFile.decodeOutput(old)
        XCTAssertTrue(try XCTUnwrap(out.refusal).hasPrefix("Full-CI is not possible here"))
        XCTAssertEqual(out.report, oldReport, "the report stays as it was written")
        let plain = try JSONDecoder().decode(PsiLabOutput.self, from: Data(old.utf8))
        XCTAssertEqual(out.output, plain.output, "the output file stays as it was written")
        let current = try OldResultsFile.decodeOutput(raw)
        XCTAssertEqual(current.refusal, out.refusal, "a file of 28.0 is read unchanged")
    }

    // MARK: H₂⁺ (psilab_h2plus)

    func testH2PlusStatesAtTwoBohr() throws {
        let r = try Fixtures.decode(H2PlusStates.self, "h2plus-states-r2.json")
        XCTAssertEqual(r.R, 2.0)
        XCTAssertEqual(r.nuclearRepulsion, 0.5, "1/R")
        XCTAssertEqual(r.states.map(\.label), ["1sσg", "2pσu", "2pπu", "2sσg"])
        let ground = try XCTUnwrap(r.states.first)
        XCTAssertEqual(ground.stateID, .ground)
        XCTAssertEqual(ground.term, "²Σg+")
        XCTAssertTrue(ground.gerade)
        XCTAssertEqual(ground.labelText, "1sσ_g")
        XCTAssertEqual(ground.termText, "^2Σ_g^+")
        // the exact Born–Oppenheimer energy of H₂⁺ at R = 2 bohr: -0.6026342144949 E_h
        XCTAssertEqual(ground.total, -0.6026342144949, accuracy: 1e-10)
        XCTAssertEqual(ground.total, ground.energy + r.nuclearRepulsion, accuracy: 1e-14)
        XCTAssertEqual(ground.dissociation, -0.5)
        XCTAssertEqual(r.states[1].term, "²Σu+")
        XCTAssertFalse(r.states[1].gerade)
        XCTAssertEqual(r.states[2].termText, "^2Π_u")
        // the LCAO overlap of two 1s functions: S = e^{-R}(1 + R + R²/3)
        let lcao = try XCTUnwrap(r.lcao)
        let R = 2.0
        XCTAssertEqual(lcao.S, exp(-R) * (1 + R + R * R / 3), accuracy: 1e-12)
        // LCAO total energies (E_h, 1/R included): ζ = 1 -0.5538, optimised ζ -0.5865 (variational upper bounds)
        XCTAssertEqual(lcao.bonding, -0.5538, accuracy: 1e-4)
        XCTAssertLessThan(ground.total, lcao.bondingOptimised, "the exact energy lies below the variational LCAO energy")
        XCTAssertLessThan(lcao.bondingOptimised, lcao.bonding)
    }

    func testH2PlusCurves() throws {
        let c = try Fixtures.decode(H2PlusCurves.self, "h2plus-curves.json")
        XCTAssertEqual(c.R.count, 13)
        XCTAssertEqual(c.R.first, 1.0)
        XCTAssertEqual(c.R.last, 4.0)
        XCTAssertEqual(c.curves.map(\.label), ["1sσg", "2pσu"])
        let ground = c.curves[0]
        XCTAssertEqual(ground.total.count, c.R.count)
        XCTAssertEqual(ground.total[4], -0.6026342144950727, accuracy: 1e-12, "R = 2 bohr, as in the states fixture")
        // R_e = 1.9972 bohr, D_e = 0.1026 E_h (2.79 eV) of the exact solution
        XCTAssertEqual(try XCTUnwrap(ground.Re), 1.9972, accuracy: 1e-4)
        XCTAssertEqual(try XCTUnwrap(ground.De), 0.10263, accuracy: 1e-5)
        XCTAssertEqual(try XCTUnwrap(ground.De), ground.dissociation - (ground.Ee ?? .nan), accuracy: 1e-12)
        let lcao = try XCTUnwrap(c.lcaoMinimum)
        // LCAO with ζ = 1: R_e = 2.49 bohr; with the optimised exponent ζ = 1.238: R_e = 2.00 bohr
        XCTAssertEqual(lcao.Re, 2.4928, accuracy: 1e-3)
        XCTAssertEqual(lcao.zetaOptimised, 1.238, accuracy: 1e-3)
        XCTAssertEqual(lcao.ReOptimised, 2.0033, accuracy: 1e-3)
        XCTAssertEqual(c.lcao?.bonding.count, c.R.count)
    }

    // MARK: Nuclear motion (psilab, archive of the output file)

    /// 28.0 (review of 27.0, R-20): the assignment of a level as the backend writes it
    func testNuclearAssignment() throws {
        let json = #"{"v1":0,"v2":1,"v3":0,"J":1,"Ka":0,"Kc":1,"vibration":"(0 1 0)","rotation":"1_01","spin":"ortho"}"#
        let a = try JSONDecoder().decode(NuclearAssignment.self, from: Data(json.utf8))
        XCTAssertEqual(a.vibrationText, "(0 1 0)")
        XCTAssertEqual(a.rotationText, "1₀₁")
        XCTAssertEqual(a.spin, "ortho")
        let unknown = #"{"v1":2,"v2":0,"v3":1,"J":12,"Ka":null,"Kc":null,"vibration":"(2 0 1)","rotation":null,"spin":null}"#
        let b = try JSONDecoder().decode(NuclearAssignment.self, from: Data(unknown.utf8))
        XCTAssertEqual(b.rotationText, "?")
        XCTAssertNil(b.spin)
        var c = a
        c.J = 12
        c.Ka = 3
        c.Kc = 10
        XCTAssertEqual(c.rotationText, "12₃,₁₀")
    }

    func testNuclearMotionArchive() throws {
        var r = try Fixtures.decode(NuclearResult.self, "h2o-nuclear-radau.json")
        XCTAssertNil(r.error)
        XCTAssertEqual(r.isotopologue, "H2(16)O")
        let input = try XCTUnwrap(r.input)
        XCTAssertEqual(input.isotopologue, .h216o)
        XCTAssertEqual(input.coordinates, .radau)
        XCTAssertEqual(input.eigensolver, .lanczos)
        XCTAssertEqual(input.linearSolver, .pcg)
        XCTAssertEqual(input.preconditioner, .ilu)
        XCTAssertEqual(input.radialPoints, 8)
        XCTAssertEqual(input.angularPoints, 10)
        XCTAssertEqual(r.dimension, input.dimension, "ns1² × np = 640")
        XCTAssertEqual(r.dimension, 640)
        XCTAssertEqual(r.converged, true)
        XCTAssertEqual(r.levels.count, 5)
        XCTAssertEqual(r.masses?.last ?? .nan, 15.990526, accuracy: 1e-6, "nuclear mass of ¹⁶O (u)")
        XCTAssertEqual(r.minimumAngle ?? .nan, 104.5, accuracy: 0.01, "degrees")
        XCTAssertEqual(r.minimumR ?? .nan, 1.81, accuracy: 0.001, "bohr")
        // levels in E_h above the minimum of the surface; in cm⁻¹ with CODATA 2018
        let cm = r.levels.map { $0.energy * NuclearUnits.hartreeToCm }
        XCTAssertEqual(cm[0], 4646.356055898515, accuracy: 1e-4, "ZPE on this small grid (cm⁻¹); 28.0, CODATA 2018 m_u/m_e (27.0: 4646.356282)")
        XCTAssertEqual(cm[1] - cm[0], 1357.9386, accuracy: 1e-3, "E2 - E1 (cm⁻¹), as psilab prints it")
        XCTAssertEqual(cm, cm.sorted())
        XCTAssertNil(r.levels[0].residual, "Lánczos without eigenvectors: residual unknown")
        XCTAssertNil(r.levels[0].wavefunction)
        XCTAssertNil(r.levels[0].assignment, "28.0: no eigenvectors, no assignment")
        XCTAssertEqual(r.hasVectors, false)
        // the matrix pictures: base64 with runs of zero bytes written "~n." (22.0)
        var whole = try XCTUnwrap(r.matrixWhole)
        XCTAssertTrue(whole.density.hasPrefix("rle:"))
        whole.expandZeroRuns()
        let bytes = try XCTUnwrap(Data(base64Encoded: whole.density))
        XCTAssertEqual(bytes.count, whole.bins * whole.bins)
        r.matrixWhole = whole
        let header = try Fixtures.decode(ArchiveHeader.self, "h2o-nuclear-radau.json")
        XCTAssertEqual(header.archive?.kind, "nuclear-motion")
        XCTAssertEqual(header.archive?.format, 1)
    }
}
