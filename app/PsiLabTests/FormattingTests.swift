//
//  FormattingTests.swift
//  PsiLabTests
//
//  28.0 (review of 27.0, R-14, WP6, test 2e): the formatting helpers (Formatting.swift, the scan
//  values of Molecules.swift, the potential-curve table) and the Full-CI display labels: units,
//  digits, negative zero, very large and very small numbers. The tests assert the strings of 28.0
//  as they are, e.g. a negative zero printed as "-0.00000000". 28.0 (WP7, R-28): the method is
//  written Full-CI everywhere, the HeH⁺ report title included.
//

import XCTest
@testable import PsiLab

@MainActor
final class FormattingTests: XCTestCase {

    // MARK: Energies and values

    func testEnergies() {
        XCTAssertEqual(Fmt.energy(-2.860661991515852), "-2.86066199")
        XCTAssertEqual(Fmt.energyWithUnit(-2.860661991515852), "-2.86066199 E_h")
        XCTAssertEqual(Fmt.energy10(-76.02679981838659), "-76.0267998184")
        XCTAssertEqual(Fmt.energy(-12345.678901234), "-12345.67890123")
        XCTAssertEqual(Fmt.value6(0.5864528940253216), "0.586453")
        XCTAssertEqual(Fmt.value8(0.5864528940253216), "0.58645289")
    }

    /// Negative zero and values that round to zero keep their minus sign (printf behaviour, 28.0).
    func testNegativeZero() {
        XCTAssertEqual(Fmt.energy(-0.0), "-0.00000000")
        XCTAssertEqual(Fmt.energy(-1e-10), "-0.00000000")
        XCTAssertEqual(Fmt.energy(0.0), "0.00000000")
        XCTAssertEqual(Fmt.parameterChange(-0.0, angle: true), "-0.0000°")
        XCTAssertEqual(Fmt.parameterChange(0.0, angle: true), "+0.0000°")
        // the scan step text drops the sign of zero
        XCTAssertEqual(ScanSettings.number(-0.0), "0")
        XCTAssertEqual(ScanSettings.number(-1e-7), "0")
    }

    func testVerySmallAndVeryLargeNumbers() {
        XCTAssertEqual(Fmt.scientific(1.234e-5), "1.234e-05")
        XCTAssertEqual(Fmt.scientific(6.02214076e23), "6.022e+23")
        XCTAssertEqual(Fmt.scientific(1e-300), "1.000e-300")
        XCTAssertEqual(Fmt.energy(1e-12), "0.00000000")
        XCTAssertEqual(Fmt.energy(.nan), "nan")
        XCTAssertEqual(Fmt.scientific(.infinity), "inf")
    }

    func testCounts() {
        XCTAssertEqual(Fmt.count(0), "0")
        XCTAssertEqual(Fmt.count(999.6), "1,000")
        XCTAssertEqual(Fmt.count(11_029_041), "11,029,041")
        XCTAssertEqual(Fmt.count(9_999_999_999), "9,999,999,999")
        XCTAssertEqual(Fmt.count(1e10), "1.00e+10")
        XCTAssertEqual(Fmt.count(2.418389918328384e15), "2.42e+15")
        XCTAssertEqual(Fmt.count(2e301), "more than 10³⁰⁰")
        XCTAssertEqual(Fmt.count(.infinity), "more than 10³⁰⁰")
        XCTAssertEqual(Fmt.count(.nan), "more than 10³⁰⁰", "28.0: NaN is shown as an impossible count")
    }

    func testDurations() {
        XCTAssertEqual(Fmt.duration(0.5), "less than a second")
        XCTAssertEqual(Fmt.duration(.nan), "less than a second")
        XCTAssertEqual(Fmt.duration(25), "about 25 s")
        XCTAssertEqual(Fmt.duration(240), "about 4 min")
        XCTAssertEqual(Fmt.duration(5400), "about 1.5 h")
        XCTAssertEqual(Fmt.duration(3 * 86400), "about 3.0 days")
        XCTAssertEqual(Fmt.duration(41 * 365.25 * 86400), "about 41 years")
        XCTAssertEqual(Fmt.duration(1e80), "about 3.2 × 10⁷² years")
        XCTAssertEqual(Fmt.duration(.infinity), "more than 10³⁰⁰ years")
    }

    func testMemory() {
        XCTAssertEqual(Fmt.memory(43), "43 MB")
        XCTAssertEqual(Fmt.memory(0.2), "1 MB", "at least 1 MB")
        XCTAssertEqual(Fmt.memory(.nan), "1 MB")
        XCTAssertEqual(Fmt.memory(1023.6), "1024 MB", "28.0: rounds up to 1024 MB below 1 GB")
        XCTAssertEqual(Fmt.memory(2867.2), "2.8 GB")
        XCTAssertEqual(Fmt.memory(1.5 * 1024 * 1024), "1.5 TB")
        XCTAssertEqual(Fmt.memory(3.4 * 1024 * 1024 * 1024), "3.4 PB")
        XCTAssertEqual(Fmt.memory(1e30), "9.5 × 10²³ TB")
        XCTAssertEqual(Fmt.memory(.infinity), "more than 10³⁰⁰ TB")
    }

    func testPowerOfTenRoundsTheMantissaUp() {
        XCTAssertEqual(Fmt.powerOfTen(9.96e5), "1.0 × 10⁶")
        XCTAssertEqual(Fmt.powerOfTen(1234), "1.2 × 10³")
    }

    // MARK: Lengths, angles, wavenumbers, point groups, formulas

    func testLengthsAndAngles() {
        XCTAssertEqual(Fmt.lengthBoth(1.4632), "0.7743 Å (1.4632 bohr)")
        XCTAssertEqual(Fmt.lengthBoth(1.4632, decimals: 2), "0.77 Å (1.46 bohr)")
        XCTAssertEqual(Fmt.bohr(1.4632), "1.4632 bohr")
        XCTAssertEqual(Fmt.parameter(PsiLabParameter(name: "R(O1–H2)", value: 1.8088, angle: false)),
                       "R(O1–H2) = 0.957176 Å (1.808800 bohr)")
        XCTAssertEqual(Fmt.parameter(PsiLabParameter(name: "A(H2–O1–H3)", value: 104.52, angle: true)),
                       "A(H2–O1–H3) = 104.5200°")
        XCTAssertEqual(Fmt.parameterValue(1.8088, angle: false), "0.957176 Å")
        XCTAssertEqual(Fmt.parameterValue(104.52, angle: true), "104.5200°")
        XCTAssertEqual(Fmt.parameterChange(0.001, angle: false), "+0.000529 Å")
        XCTAssertEqual(Fmt.scanValue(1.4556, angular: false), "1.4556 Å")
        XCTAssertEqual(Fmt.scanValue(113.7, angular: true), "113.70°")
        XCTAssertEqual(Fmt.geometryLine(PsiLabGeometry(atoms: [], R: 1.4632)), "R = 0.774292 Å")
    }

    func testUnits() {
        // 28.0 (review of 27.0, R-33): every constant CODATA 2018, as the backend (constants.h)
        XCTAssertEqual(Units.bohrToAngstrom, 0.529177210903, "CODATA 2018 (27.0: 0.529177210544, CODATA 2022)")
        XCTAssertEqual(Units.joulePerMolPerHartree, 2_625_499.639_479_9, "CODATA 2018")
        XCTAssertEqual(Units.kcalPerMolPerHartree, 627.509474, accuracy: 1e-6)
        XCTAssertEqual(Units.hartreeToEV, 27.211386245988, "CODATA 2018")
        XCTAssertEqual(Units.atomicMassUnitInElectronMasses, 1822.888486209, "CODATA 2018")
        XCTAssertEqual(NuclearUnits.hartreeToCm, 219474.6313632)
        XCTAssertEqual(NuclearUnits.bohrToAngstrom, Units.bohrToAngstrom)
        XCTAssertEqual(HydrogenSpectrum.hartreeToEV, Units.hartreeToEV)
        XCTAssertEqual(IonData.fineStructure, Units.fineStructure)
    }

    func testWavenumbers() {
        func mode(_ w: Double) -> PsiLabNormalMode {
            PsiLabNormalMode(wavenumber: w, imaginary: w < 0, symmetry: "A1", reducedMass: 1, forceConstant: 1,
                             irIntensity: nil, displacement: [])
        }
        XCTAssertEqual(Fmt.wavenumber(mode(1648.5249)), "1648.52")
        XCTAssertEqual(Fmt.wavenumber(mode(-523.114)), "523.11i")
        XCTAssertEqual(Fmt.wavenumber(mode(0.004)), "0.00")
    }

    func testPointGroupsAndFormulas() {
        XCTAssertEqual(Fmt.pointGroup("C2v"), "C₂ᵥ")
        XCTAssertEqual(Fmt.pointGroup("D3h"), "D₃ₕ")
        XCTAssertEqual(Fmt.pointGroup("Cs"), "Cₛ")
        XCTAssertEqual(Fmt.pointGroup("Ci"), "Cᵢ")
        XCTAssertEqual(Fmt.formula("H2O"), "H₂O")
        XCTAssertEqual(Fmt.formula("CO2"), "CO₂")
    }

    func testScanStepNumbers() {
        XCTAssertEqual(ScanSettings.number(0.05), "0.05")
        XCTAssertEqual(ScanSettings.number(10), "10")
        XCTAssertEqual(ScanSettings.number(-2.5), "-2.5")
        XCTAssertEqual(ScanSettings.number(1.23456789), "1.234568")
    }

    // MARK: Full-CI labels (17.0: the interface writes Full-CI; 28.0: the backend too)

    func testFullCILabels() {
        XCTAssertEqual(MethodChoice.fci.title, "Full-CI")
        XCTAssertEqual(MethodChoice.title(of: "FCI"), "Full-CI")
        XCTAssertEqual(MethodChoice.title(of: "RHF"), "HF")
        XCTAssertEqual(MethodChoice.title(of: "UMP2"), "UMP2", "labels with the reference stay")
        XCTAssertEqual(MethodChoice.title(of: "CCSD(T)"), "CCSD(T)")
        XCTAssertEqual(MethodChoice(name: OldResultsFile.oldFullCI), .fci, "the spelling of 27.0 stays accepted (launch arguments)")
        XCTAssertEqual(MethodChoice(name: "full-ci"), .fci)
        XCTAssertEqual(MethodChoice(name: "FCI"), .fci)
        XCTAssertEqual(MethodChoice(name: "uhf"), .hf)
        XCTAssertEqual(MethodsPage.fullCI.rawValue, "Full-CI")
        XCTAssertEqual(MethodChoice.families.last?.title, "Full configuration interaction")
        XCTAssertEqual(SavedMolecule.fileNamePart("Full-CI/aug-cc-pCVQZ"), "Full-CI-aug-cc-pCVQZ")
        XCTAssertEqual(SavedMolecule.fileNamePart("relaxed scan point 3, step 2"), "relaxedscanpoint3step2")
        XCTAssertEqual(PsiLabProgress(stage: 4, iteration: 0).text, "Full-CI: setting up the string Hamiltonian…")
        XCTAssertEqual(PsiLabProgress(stage: 4, iteration: 3, energy: -1.0, residual: 1e-5).text,
                       "Full-CI · Davidson iteration 3 · E = -1.00000000 E_h · residual 1.0e-05")
        XCTAssertTrue(ReferenceChoice.automatic.explanation.contains("(ROHF for Full-CI)"))
        XCTAssertEqual(TestModels.fresh().curveCorrelatedLabel, "Full-CI")
    }

    func testFullCILevelOfAResult() throws {
        var out = try Fixtures.output("h2o-rhf-ccpvdz.json")
        out.input.method = "FCI"
        XCTAssertEqual(out.methodTitle, "Full-CI")
        XCTAssertEqual(out.compositeLevel, "Full-CI/cc-pVDZ")
    }

    /// The text export of HeH⁺ (Szabo–Ostlund): the report title says Full-CI (28.0, WP7).
    func testHeHReportTitle() throws {
        let m = TestModels.fresh()
        m.result = try Fixtures.output("heh-szabo-ostlund-sto3g.json")
        let text = try XCTUnwrap(m.fullTextReport())
        XCTAssertTrue(text.contains("DETAILED REPORT (Hartree–Fock as in Szabo & Ostlund, Appendix B; then Full-CI)"))
        XCTAssertTrue(text.contains("\nFull-CI\n"), "the summary part writes Full-CI")
    }

    // MARK: Thermochemistry footnote (28.0, OI-02)

    /// OI-02: the footnote said "closed-shell singlet (q_el = 1)" while the backend uses q_el = 2S + 1
    /// since R-03 and the same view shows that value. It must be true for every reference.
    func testThermochemistryFootnote() {
        XCTAssertEqual(ThermoNotes.footnote,
                       "Constants: CODATA 2018; masses of the most abundant isotopes (AME 2020). "
                       + "Electronic partition function q_el = 2S + 1, the spin degeneracy of the electronic ground state; "
                       + "spatial degeneracy (e.g. the ²Π ground state of OH), spin–orbit splitting and excited electronic "
                       + "states are neglected.")
        XCTAssertFalse(ThermoNotes.footnote.contains("q_el = 1"))
        XCTAssertFalse(ThermoNotes.footnote.contains("closed-shell"))
    }

    // MARK: Potential-curve labels (28.0, R-27; OI-12)

    /// OI-12: the labels of the curve for points of each reference and for SCF-only and correlated
    /// methods (27.0: "RHF" also for UHF and ROHF points, "RHF and HF" for the method HF).
    func testCurveLabelsForEveryReferenceAndMethod() {
        func labels(_ method: String, point: String?, template: String? = nil) -> [String] {
            let l = AppModel.curveLabels(general: true, method: method, templateReference: template, pointReference: point)
            return [l.hf, l.correlated, l.scfOnly ? "SCF only" : "correlated",
                    l.scfOnly ? l.hf : l.hf + " and " + l.correlated]
        }
        // SCF-only methods: the curve is the reference itself
        XCTAssertEqual(labels("HF", point: "RHF"), ["RHF", "HF", "SCF only", "RHF"])
        XCTAssertEqual(labels("HF", point: "UHF"), ["UHF", "HF", "SCF only", "UHF"])
        XCTAssertEqual(labels("HF", point: "ROHF"), ["ROHF", "HF", "SCF only", "ROHF"])
        XCTAssertEqual(labels("RHF", point: "RHF"), ["RHF", "HF", "SCF only", "RHF"])
        XCTAssertEqual(labels("uhf", point: "UHF"), ["UHF", "uhf", "SCF only", "UHF"])
        // correlated methods: the reference and the method
        XCTAssertEqual(labels("MP2", point: "RHF"), ["RHF", "MP2", "correlated", "RHF and MP2"])
        XCTAssertEqual(labels("MP2", point: "UHF"), ["UHF", "MP2", "correlated", "UHF and MP2"])
        XCTAssertEqual(labels("CCSD(T)", point: "UHF"), ["UHF", "CCSD(T)", "correlated", "UHF and CCSD(T)"])
        XCTAssertEqual(labels("CCSD(T)", point: "ROHF"), ["ROHF", "CCSD(T)", "correlated", "ROHF and CCSD(T)"])
        XCTAssertEqual(labels("FCI", point: "RHF"), ["RHF", "Full-CI", "correlated", "RHF and Full-CI"])
        XCTAssertEqual(labels("FCI", point: "ROHF"), ["ROHF", "Full-CI", "correlated", "ROHF and Full-CI"])
        // no point gave a result: the reference of the sidebar (upper case), else RHF
        XCTAssertEqual(labels("MP2", point: nil, template: "uhf"), ["UHF", "MP2", "correlated", "UHF and MP2"])
        XCTAssertEqual(labels("HF", point: nil, template: "ROHF"), ["ROHF", "HF", "SCF only", "ROHF"])
        XCTAssertEqual(labels("MP2", point: nil, template: ""), ["RHF", "MP2", "correlated", "RHF and MP2"])
        XCTAssertEqual(labels("MP2", point: nil, template: nil), ["RHF", "MP2", "correlated", "RHF and MP2"])
        XCTAssertEqual(labels("MP2", point: "UHF", template: "ROHF")[0], "UHF", "the points' reference wins")
        // HeH⁺ in STO-nG (Szabo–Ostlund): HF and Full-CI, whatever the method field says
        let heh = AppModel.curveLabels(general: false, method: "HF", templateReference: "UHF", pointReference: nil)
        XCTAssertEqual(heh.hf, "HF")
        XCTAssertEqual(heh.correlated, "Full-CI")
        XCTAssertFalse(heh.scfOnly)
    }

    /// OI-12: the line above the curve, from the template of the scan and the labels.
    func testCurveInputDescriptions() {
        var h2o = PsiLabInput()
        h2o.molecule = "H2O"
        h2o.basis = "cc-pVDZ"
        h2o.angle = 104.52
        XCTAssertEqual(AppModel.curveInputDescription(h2o, hf: "UHF", correlated: "CCSD(T)", scfOnly: false),
                       "H₂O · cc-pVDZ · UHF and CCSD(T) · angle h–o–h 104.52°")
        XCTAssertEqual(AppModel.curveInputDescription(h2o, hf: "ROHF", correlated: "HF", scfOnly: true),
                       "H₂O · cc-pVDZ · ROHF · angle h–o–h 104.52°")
        var h2 = PsiLabInput()
        h2.molecule = "H2"
        h2.basis = "cc-pVDZ"
        XCTAssertEqual(AppModel.curveInputDescription(h2, hf: "RHF", correlated: "Full-CI", scfOnly: false),
                       "H₂ · cc-pVDZ · RHF and Full-CI")
        var h2o2 = PsiLabInput()
        h2o2.molecule = "H2O2"
        h2o2.basis = "STO-3G"
        h2o2.angle = 102.32
        h2o2.ROO = 2.7507
        h2o2.dihedral = 113.7
        XCTAssertEqual(AppModel.curveInputDescription(h2o2, hf: "RHF", correlated: "MP2", scfOnly: false),
                       "H₂O₂ · STO-3G · RHF and MP2 · angle o–o–h 102.32°, R(O–O) 1.4556 Å, dihedral 113.70°")
        var heh = PsiLabInput()
        heh.molecule = "HeH+"
        heh.basis = "STO-3G"
        XCTAssertFalse(heh.isGeneral)
        XCTAssertEqual(AppModel.curveInputDescription(heh, hf: "HF", correlated: "Full-CI", scfOnly: false),
                       "STO-3G, ζ(He) = 2.0925, ζ(H) = 1.2400, A&S erf")
        heh.exactErf = true
        heh.nGaussians = 2
        XCTAssertEqual(AppModel.curveInputDescription(heh, hf: "HF", correlated: "Full-CI", scfOnly: false),
                       "STO-2G, ζ(He) = 2.0925, ζ(H) = 1.2400, exact erf")
    }

    /// OI-12: the column titles of the curve table name the reference (E_UHF) and the method.
    func testCurveTableHeadersOfOpenShells() throws {
        let m = TestModels.fresh()
        m.curveHFLabel = "UHF"
        m.curveCorrelatedLabel = "CCSD(T)"
        m.curveInputDescription = nil
        m.curvePoints = [CurvePoint(R: 1.8, hf: -75.4, correlated: -75.6)]
        var lines = try XCTUnwrap(m.curveTableText()).components(separatedBy: "\n")
        XCTAssertEqual(lines[2], "    R (bohr)       R (Å)     E_UHF (E_h)      E_CCSD(T) (E_h)")
        m.curveHFLabel = "ROHF"
        m.curvePoints = [CurvePoint(R: 1.8, hf: -75.4, correlated: nil)]
        lines = try XCTUnwrap(m.curveTableText()).components(separatedBy: "\n")
        XCTAssertEqual(lines[2], "    R (bohr)       R (Å)     E_ROHF (E_h)")
    }

    // MARK: The potential-curve table

    func testCurveTableAndParabolicMinimum() throws {
        let m = TestModels.fresh()
        m.curveHFLabel = "RHF"
        m.curveCorrelatedLabel = "Full-CI"
        m.curveInputDescription = "H₂ · cc-pVDZ · RHF and Full-CI"
        // E(R) = (R − 1.42)² − 1.1 (RHF) and 0.1 E_h lower (Full-CI) on an equally spaced grid
        m.curvePoints = [1.3, 1.4, 1.5].map { R in
            let e = (R - 1.42) * (R - 1.42) - 1.1
            return CurvePoint(R: R, hf: e, correlated: e - 0.1)
        }
        let minima = m.curveMinima
        XCTAssertEqual(minima.map(\.method), ["RHF", "Full-CI"])
        XCTAssertTrue(minima.allSatisfy(\.refined))
        XCTAssertEqual(minima[0].R, 1.42, accuracy: 1e-9)
        XCTAssertEqual(minima[0].energy, -1.1, accuracy: 1e-12)
        XCTAssertEqual(minima[1].energy, -1.2, accuracy: 1e-12)
        let lines = try XCTUnwrap(m.curveTableText()).components(separatedBy: "\n")
        XCTAssertEqual(lines[0], "POTENTIAL CURVE")
        XCTAssertEqual(lines[1], "H₂ · cc-pVDZ · RHF and Full-CI")
        XCTAssertEqual(lines[3], "    R (bohr)       R (Å)     E_RHF (E_h)      E_Full-CI (E_h)")
        XCTAssertEqual(lines[4], "      1.3000        0.6879     -1.08560000     -1.18560000")
        XCTAssertEqual(lines[lines.count - 2], "RHF minimum (parabolic fit): R = 0.7514 Å (1.4200 bohr), E = -1.10000000 E_h")
        XCTAssertEqual(lines[lines.count - 1], "Full-CI minimum (parabolic fit): R = 0.7514 Å (1.4200 bohr), E = -1.20000000 E_h")
    }

    /// The flat curve of R-05 (27.0: every point of a molecule of the menu had the same energy): the
    /// lowest point is the first one, not refined.
    func testFlatCurveMinimumIsTheFirstGridPoint() throws {
        let flat = [(1.0, -107.49588788362631), (1.1, -107.49588788362631), (1.2, -107.49588788362631)]
        let minimum = try XCTUnwrap(AppModel.minimum(of: flat, method: "RHF"))
        XCTAssertEqual(minimum.R, 1.0)
        XCTAssertFalse(minimum.refined)
        XCTAssertNil(AppModel.minimum(of: [], method: "RHF"))
    }
}
