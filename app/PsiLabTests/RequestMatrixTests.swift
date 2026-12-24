//
//  RequestMatrixTests.swift
//  PsiLabTests
//
//  28.0 (review of 27.0, R-14, WP6, test 2a): the JSON request that AppModel.currentInput produces
//  for a grid of states: the kind of molecule (built-in diatomic and polyatomic, HeH⁺ in the
//  Szabo–Ostlund model and on the general path, a molecule of the menu, a custom molecule, a
//  one-electron system with the exact solution), the job, the method, the reference, charge and
//  multiplicity. Includes the case that the review's R-05 found: a molecule of the menu has no
//  potential curve, and no request sends a bond length R for it.
//

import XCTest
@testable import PsiLab

@MainActor
final class RequestMatrixTests: XCTestCase {

    // MARK: Helpers

    private func double(_ json: [String: Any], _ key: String, file: StaticString = #filePath, line: UInt = #line) -> Double? {
        (json[key] as? NSNumber)?.doubleValue
    }

    /// The keys every request of the general path carries, with their values for the defaults.
    private func assertGeneralJobDefaults(_ json: [String: Any], job: String = "energy",
                                          file: StaticString = #filePath, line: UInt = #line) {
        XCTAssertEqual(json["job"] as? String, job, file: file, line: line)
        XCTAssertEqual(json["printLevel"] as? Int, 2, file: file, line: line)
        XCTAssertEqual(json["threads"] as? Int, 0, file: file, line: line)
        XCTAssertEqual(json["temperature"] as? Double, 298.15, file: file, line: line)
        XCTAssertEqual(json["pressure"] as? Double, 101325, file: file, line: line)
        XCTAssertEqual(json["optConvergence"] as? String, "normal", file: file, line: line)
        XCTAssertEqual(json["maxSteps"] as? Int, 50, file: file, line: line)
        XCTAssertEqual(json["hessian"] as? String, "analytic", file: file, line: line)
        XCTAssertEqual(json["estimateOnly"] as? Bool, false, file: file, line: line)
        XCTAssertGreaterThan(double(json, "memoryMB") ?? 0, 0, file: file, line: line)
        XCTAssertGreaterThan(double(json, "fciMemoryMB") ?? 0, 0, file: file, line: line)
        // the basis-set folder of the app bundle (Contents/Resources/basis)
        XCTAssertTrue((json["basisDirectory"] as? String ?? "").hasSuffix("/basis"), file: file, line: line)
    }

    // MARK: Built-in molecules

    func testH2EnergyHFAutomaticReference() throws {
        let m = TestModels.fresh()
        m.molecule = .h2
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "H2")
        XCTAssertEqual(double(json, "R") ?? .nan, 0.74144 / 0.529177210903, accuracy: 1e-12)
        XCTAssertNil(json["atoms"], "a built-in molecule is given by R (and its angles), not by atoms")
        XCTAssertNil(json["charge"], "the molecule's own charge is not sent")
        XCTAssertNil(json["multiplicity"], "the molecule's own multiplicity is not sent")
        XCTAssertNil(json["reference"], "automatic reference: no key")
        XCTAssertNil(json["szaboOstlund"])
        XCTAssertEqual(json["method"] as? String, "HF")
        XCTAssertEqual(json["basis"] as? String, "aug-cc-pVDZ")
        XCTAssertEqual(json["spMethod"] as? String, "")
        XCTAssertEqual(json["spBasis"] as? String, "")
        XCTAssertEqual(json["scan"] as? String, "")
        XCTAssertNil(json["scanStart"])
        XCTAssertNil(json["ROO"])
        XCTAssertNil(json["dihedral"])
        XCTAssertEqual(json["angle"] as? Double, 104.52, "a diatomic sends the default angle, which the backend ignores")
        XCTAssertEqual(json["tsHessian"] as? String, "calcfc")
        XCTAssertEqual(json["optHessian"] as? String, "auto")
        XCTAssertEqual(json["recalcFC"] as? Int, 0)
        XCTAssertEqual(json["optAlgorithm"] as? String, "rfo")
        XCTAssertEqual(json["initialHessian"] as? String, "auto")
        assertGeneralJobDefaults(json)
        XCTAssertTrue(m.currentInput().isGeneral)
        XCTAssertNil(m.curveUnavailableReason, "H₂ has a potential curve")
    }

    func testLiHChangedBondLengthIsSentInBohr() throws {
        let m = TestModels.fresh()
        m.molecule = .lih
        m.bondLengthAngstrom = 1.60
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "LiH")
        XCTAssertEqual(double(json, "R") ?? .nan, 1.60 / Units.bohrToAngstrom, accuracy: 1e-12)
    }

    func testH2OCationDoubletUHFOptFreqSP() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.charge = 1
        m.multiplicity = 2
        m.reference = .uhf
        m.method = .mp2
        m.basis = "cc-pVDZ"
        m.job = .optFreqSP
        m.spMethod = .ccsdT
        m.spBasis = "cc-pVTZ"
        XCTAssertNil(m.spinProblem)
        XCTAssertEqual(m.electronCount, 9)
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "H2O")
        XCTAssertEqual(double(json, "R") ?? .nan, 0.9572 / Units.bohrToAngstrom, accuracy: 1e-12)
        XCTAssertEqual(json["angle"] as? Double, 104.52)
        XCTAssertEqual(json["charge"] as? Int, 1)
        XCTAssertEqual(json["multiplicity"] as? Int, 2)
        XCTAssertEqual(json["reference"] as? String, "UHF")
        XCTAssertEqual(json["method"] as? String, "MP2")
        XCTAssertEqual(json["basis"] as? String, "cc-pVDZ")
        XCTAssertEqual(json["spMethod"] as? String, "CCSD(T)")
        XCTAssertEqual(json["spBasis"] as? String, "cc-pVTZ")
        assertGeneralJobDefaults(json, job: "opt+freq+sp")
    }

    func testOptFreqSPWithoutSinglePointChoicesSendsEmptyStrings() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.job = .optFreqSP
        let json = try requestJSON(m)
        XCTAssertEqual(json["spMethod"] as? String, "", "\"\": the job's method")
        XCTAssertEqual(json["spBasis"] as? String, "", "\"\": the job's basis set")
    }

    func testH2O2SendsOOBondAndDihedral() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o2
        m.dihedral = 120
        m.ooBondLengthAngstrom = 1.47
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "H2O2")
        XCTAssertEqual(json["angle"] as? Double, 102.32)
        XCTAssertEqual(double(json, "ROO") ?? .nan, 1.47 / Units.bohrToAngstrom, accuracy: 1e-12)
        XCTAssertEqual(json["dihedral"] as? Double, 120)
    }

    func testNH3ScanJobSendsTheModRedundantLine() throws {
        let m = TestModels.fresh()
        m.molecule = .nh3
        m.job = .scan
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "NH3")
        XCTAssertEqual(json["angle"] as? Double, 106.7)
        XCTAssertEqual(json["scan"] as? String, "D 2 1 3 4 S 7 -10")
        XCTAssertEqual(json["scanStart"] as? Double, -110)
        assertGeneralJobDefaults(json, job: "scan")
    }

    func testH2OBondScanFromTheInputGeometryHasNoStart() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.job = .scan
        m.scan = ScanSettings(MoleculeChoice.h2o.scanSuggestions[1])
        let json = try requestJSON(m)
        XCTAssertEqual(json["scan"] as? String, "B 1 2 S 10 0.05")
        XCTAssertNil(json["scanStart"], "nil: the scan starts at the value of the input geometry")
    }

    func testTransitionStateJobUsesRFOAndAutomaticOptHessian() throws {
        let m = TestModels.fresh()
        m.molecule = .nh3
        m.job = .tsFreq
        m.gediis = true                // ignored by transition-state searches
        m.optHessianMode = .recalcFC   // ignored by transition-state searches
        m.tsHessianMode = .calcAll
        m.eigenTest = false
        let json = try requestJSON(m)
        XCTAssertEqual(json["job"] as? String, "ts+freq")
        XCTAssertEqual(json["tsHessian"] as? String, "calcall")
        XCTAssertEqual(json["optHessian"] as? String, "auto")
        XCTAssertEqual(json["recalcFC"] as? Int, 0)
        XCTAssertEqual(json["optAlgorithm"] as? String, "rfo")
        XCTAssertEqual(json["eigenTest"] as? Bool, false)
    }

    func testMinimisationWithGEDIISAndRecalcFC() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.job = .opt
        m.gediis = true
        m.optHessianMode = .recalcFC
        m.recalcFC = 3
        m.tightConvergence = true
        m.maxSteps = 80
        let json = try requestJSON(m)
        XCTAssertEqual(json["optHessian"] as? String, "recalcfc")
        XCTAssertEqual(json["recalcFC"] as? Int, 3)
        XCTAssertEqual(json["optAlgorithm"] as? String, "gediis")
        XCTAssertEqual(json["optConvergence"] as? String, "tight")
        XCTAssertEqual(json["maxSteps"] as? Int, 80)
    }

    func testInitialHessianModelOnlyWithAnAnalyticCorrelatedHessian() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.job = .opt
        m.analyticInitialHessian = false
        m.analyticHessian = false
        m.method = .ccsd
        var json = try requestJSON(m)
        XCTAssertEqual(json["initialHessian"] as? String, "model", "CCSD on RHF has an analytic Hessian")
        XCTAssertEqual(json["hessian"] as? String, "numerical")
        m.method = .ccsdt
        json = try requestJSON(m)
        XCTAssertEqual(json["initialHessian"] as? String, "model", "29.0: CCSDT on RHF has an analytic Hessian")
        m.method = .hf
        json = try requestJSON(m)
        XCTAssertEqual(json["initialHessian"] as? String, "auto", "HF has its own setting")
        m.method = .ccsdt
        m.reference = .uhf
        m.multiplicity = 3
        json = try requestJSON(m)
        XCTAssertEqual(json["initialHessian"] as? String, "model", "every method on UHF has an analytic Hessian")
    }

    func testEffectiveReferenceIsNotSentForAutomatic() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.multiplicity = 3
        m.method = .fci
        XCTAssertEqual(m.effectiveReference, .rohf, "automatic: ROHF for open-shell Full-CI")
        m.method = .ccsd
        XCTAssertEqual(m.effectiveReference, .uhf, "automatic: UHF for other open shells")
        XCTAssertNil(try requestJSON(m)["reference"])
        for (choice, name) in [(ReferenceChoice.rhf, "RHF"), (.uhf, "UHF"), (.rohf, "ROHF")] {
            m.reference = choice
            XCTAssertEqual(try requestJSON(m)["reference"] as? String, name)
        }
    }

    func testEveryMethodIsSentByItsBackendName() throws {
        let m = TestModels.fresh()
        m.molecule = .h2
        for method in MethodChoice.allCases {
            m.method = method
            XCTAssertEqual(try requestJSON(m)["method"] as? String, method.rawValue)
        }
        XCTAssertEqual(MethodChoice.fci.rawValue, "FCI", "Full-CI is \"FCI\" in the request")
    }

    func testEveryJobIsSentByItsBackendName() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        for job in JobChoice.allCases {
            m.job = job
            XCTAssertEqual(try requestJSON(m)["job"] as? String, job.rawValue)
        }
    }

    // MARK: HeH⁺

    func testHeHSzaboOstlundModel() throws {
        let m = TestModels.fresh()
        m.molecule = .heh
        m.hehSzaboOstlund = true
        m.hehBasis = "STO-2G"
        m.R = 1.5
        m.zeta1 = 2.0
        m.zeta2 = 1.3
        m.exactErf = true
        XCTAssertFalse(m.isGeneral)
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "HeH+")
        XCTAssertEqual(json["basis"] as? String, "STO-2G")
        XCTAssertEqual(json["R"] as? Double, 1.5)
        XCTAssertEqual(json["zeta1"] as? Double, 2.0)
        XCTAssertEqual(json["zeta2"] as? Double, 1.3)
        XCTAssertEqual(json["ZA"] as? Double, 2)
        XCTAssertEqual(json["ZB"] as? Double, 1)
        XCTAssertEqual(json["nGaussians"] as? Int, 2)
        XCTAssertEqual(json["exactErf"] as? Bool, true)
        XCTAssertNil(json["szaboOstlund"], "absent: STO-nG selects the Szabo–Ostlund calculation")
        XCTAssertNil(json["charge"])
        XCTAssertNil(json["multiplicity"])
        XCTAssertNil(json["reference"])
        XCTAssertFalse(m.currentInput().isGeneral)
        XCTAssertNil(m.curveUnavailableReason)
    }

    func testHeHInSTO3GOnTheGeneralPath() throws {
        let m = TestModels.fresh()
        m.molecule = .heh
        m.hehSzaboOstlund = false
        m.hehBasis = "STO-3G"
        XCTAssertTrue(m.isGeneral)
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "HeH+")
        XCTAssertEqual(json["basis"] as? String, "STO-3G")
        XCTAssertEqual(json["szaboOstlund"] as? Bool, false, "STO-nG on the general path must say so")
        XCTAssertEqual(json["R"] as? Double, AppModel.defaultR)
        XCTAssertNil(json["charge"], "+1 is HeH⁺'s own charge")
        XCTAssertTrue(m.currentInput().isGeneral)
    }

    func testHeHInAGaussianBasisSet() throws {
        let m = TestModels.fresh()
        m.molecule = .heh
        m.currentBasis = "cc-pVDZ"
        m.method = .fci
        let json = try requestJSON(m)
        XCTAssertEqual(json["basis"] as? String, "cc-pVDZ")
        XCTAssertEqual(json["method"] as? String, "FCI")
        XCTAssertNil(json["szaboOstlund"])
    }

    // MARK: Molecules of the menu (R-05)

    func testPresetN2SendsNoBondLength() throws {
        let m = TestModels.fresh()
        m.presetKey = "N2"
        m.molecule = .preset
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "N2")
        XCTAssertEqual(json["R"] as? Double, 0, "R = 0: no bond length (the backend refuses any other R for N2)")
        XCTAssertNil(json["atoms"], "unchanged geometry: the backend's own atoms")
        XCTAssertNil(json["charge"])
        XCTAssertNil(json["multiplicity"])
    }

    func testPresetWithChangedGeometrySendsAtomsAndNoBondLength() throws {
        let m = TestModels.fresh()
        m.presetKey = "N2"
        m.molecule = .preset
        m.setPresetParameter(0, 1.20)
        XCTAssertTrue(m.presetGeometryChanged)
        let json = try requestJSON(m)
        XCTAssertEqual(json["R"] as? Double, 0)
        let atoms = try XCTUnwrap(json["atoms"] as? [[String: Any]])
        XCTAssertEqual(atoms.count, 2)
        XCTAssertEqual(atoms.map { $0["symbol"] as? String }, ["N", "N"])
        XCTAssertEqual(atoms.map { $0["Z"] as? Int }, [7, 7])
        let a = atoms.map { atom in ["x", "y", "z"].map { (atom[$0] as? NSNumber)?.doubleValue ?? .nan } }
        let d = sqrt(zip(a[0], a[1]).map { ($0 - $1) * ($0 - $1) }.reduce(0, +))
        XCTAssertEqual(d, 1.20, accuracy: 1e-9, "the changed N–N distance in Å")
    }

    func testPresetTripletO2WithROHF() throws {
        let m = TestModels.fresh()
        m.presetKey = "O2"
        m.molecule = .preset
        m.reference = .rohf
        m.method = .ccsd
        XCTAssertEqual(m.multiplicity, 3, "O₂'s own multiplicity")
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "O2")
        XCTAssertNil(json["multiplicity"], "the molecule's own multiplicity is not sent")
        XCTAssertEqual(json["reference"] as? String, "ROHF")
        XCTAssertEqual(json["method"] as? String, "CCSD")
        m.multiplicity = 1
        XCTAssertEqual(try requestJSON(m)["multiplicity"] as? Int, 1, "singlet O₂ is sent")
    }

    /// R-05: the potential curve of a molecule of the menu ignored R and was flat in 27.0. Every
    /// molecule and atom of the menu must refuse the curve, and no request may carry R ≠ 0 for it,
    /// whatever the job, method, reference or geometry.
    /// R-05 (OI-12): the reason shown for a molecule of the menu, word for word.
    static let presetCurveReason = "The potential curve stretches the bond of H₂, LiH and HeH⁺ and the X–H bonds of H₂O, H₂O₂ and NH₃. A molecule of the menu has a fixed geometry: use the job Relaxed scan (any bond, angle or dihedral angle)."

    func testNoPresetHasAPotentialCurveOrSendsR() throws {
        let m = TestModels.fresh()
        let jobs: [JobChoice] = [.energy, .opt, .freq, .optFreqSP, .scan, .tsFreq]
        let references: [ReferenceChoice] = [.automatic, .uhf]
        for preset in MoleculePresets.all {
            m.presetKey = preset.key
            m.molecule = .preset
            // OI-12: the exact text for every molecule and atom of the menu (WP6 checked it for CH₄ only)
            XCTAssertEqual(m.curveUnavailableReason, RequestMatrixTests.presetCurveReason,
                           "\(preset.key): the potential curve must be unavailable (R-05)")
            for job in jobs {
                for reference in references {
                    m.job = job
                    m.reference = reference
                    let json = try requestJSON(m)
                    XCTAssertEqual(json["molecule"] as? String, preset.key)
                    XCTAssertEqual(json["R"] as? Double, 0, "\(preset.key), \(job.rawValue): R must be 0 (R-05)")
                }
            }
        }
    }

    /// R-05, the Run scan button: a molecule of the menu shows the reason and scans nothing.
    func testPresetCurveScanIsRefusedWithItsReason() {
        let m = TestModels.fresh()
        m.presetKey = "CH4"
        m.molecule = .preset
        m.requestScan()
        XCTAssertFalse(m.isScanning)
        XCTAssertFalse(m.showLongScanConfirmation)
        XCTAssertEqual(m.scanMessage, m.curveUnavailableReason)
        XCTAssertEqual(m.scanMessage, "The potential curve stretches the bond of H₂, LiH and HeH⁺ and the X–H bonds of H₂O, H₂O₂ and NH₃. A molecule of the menu has a fixed geometry: use the job Relaxed scan (any bond, angle or dihedral angle).")
        XCTAssertTrue(m.curvePoints.isEmpty)
    }

    func testBuiltInMoleculesHaveAPotentialCurve() {
        let m = TestModels.fresh()
        for choice in MoleculeChoice.builtIn {
            m.molecule = choice
            XCTAssertNil(m.curveUnavailableReason, "\(choice.rawValue) has a potential curve")
        }
    }

    // MARK: Custom molecules

    func testCustomMoleculeSendsItsAtomsChargeMultiplicityAndTitle() throws {
        let m = TestModels.fresh()
        let water = TestModels.customWater(charge: 1, multiplicity: 2)
        TestModels.select(water, in: m)
        m.method = .ccsd
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "custom")
        XCTAssertEqual(json["R"] as? Double, 0)
        XCTAssertEqual(json["charge"] as? Int, 1, "a custom molecule always sends its charge")
        XCTAssertEqual(json["multiplicity"] as? Int, 2, "a custom molecule always sends its multiplicity")
        XCTAssertEqual(json["title"] as? String, "water (file)")
        let atoms = try XCTUnwrap(json["atoms"] as? [[String: Any]])
        XCTAssertEqual(atoms.map { $0["symbol"] as? String }, ["O", "H", "H"])
        XCTAssertEqual((atoms[1]["y"] as? NSNumber)?.doubleValue ?? .nan, 0.7572, accuracy: 1e-12, "Å, as in the file")
        XCTAssertEqual(json["method"] as? String, "CCSD")
        XCTAssertEqual(m.curveUnavailableReason,
                       "The potential curve stretches the X–H bonds of the built-in molecules. For a custom molecule use the job Relaxed scan (any bond, angle or dihedral angle).",
                       "a custom molecule has no potential curve (OI-12: the text)")
        XCTAssertEqual(m.electronCount, 9)
    }

    func testCustomMoleculeWithNeutralSingletStillSendsChargeAndMultiplicity() throws {
        let m = TestModels.fresh()
        TestModels.select(TestModels.customWater(), in: m)
        let json = try requestJSON(m)
        XCTAssertEqual(json["charge"] as? Int, 0)
        XCTAssertEqual(json["multiplicity"] as? Int, 1)
    }

    func testCustomCurveScanIsRefusedWithItsReason() {
        let m = TestModels.fresh()
        TestModels.select(TestModels.customWater(), in: m)
        m.requestScan()
        XCTAssertFalse(m.isScanning)
        XCTAssertEqual(m.scanMessage, "The potential curve stretches the X–H bonds of the built-in molecules. For a custom molecule use the job Relaxed scan (any bond, angle or dihedral angle).")
    }

    // MARK: One-electron systems with the exact solution

    func testHeliumCationExactSolutionRequest() throws {
        let m = TestModels.fresh()
        m.presetKey = "He"
        m.molecule = .preset
        m.charge = 1
        m.chooseExactSolution()
        XCTAssertEqual(m.multiplicity, 2, "the exact solution sets the doublet")
        XCTAssertEqual(m.exactSystem, .hydrogenLike(Z: 2))
        XCTAssertTrue(m.showsExactSolution)
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "He")
        XCTAssertEqual(json["R"] as? Double, 0)
        XCTAssertEqual(json["charge"] as? Int, 1)
        XCTAssertEqual(json["multiplicity"] as? Int, 2)
    }

    func testH2CationExactSolutionRequestSendsTheBondLength() throws {
        let m = TestModels.fresh()
        m.molecule = .h2
        m.charge = 1
        m.chooseExactSolution()
        XCTAssertEqual(m.exactSystem, .h2plus)
        XCTAssertTrue(m.showsH2Plus)
        XCTAssertEqual(m.h2plusR, m.bondLength)
        let json = try requestJSON(m)
        XCTAssertEqual(json["molecule"] as? String, "H2")
        XCTAssertEqual(double(json, "R") ?? .nan, m.bondLength, accuracy: 1e-12)
        XCTAssertEqual(json["charge"] as? Int, 1)
        XCTAssertEqual(json["multiplicity"] as? Int, 2)
    }

    func testExactSolutionRunComputesNothing() async {
        let m = TestModels.fresh()
        m.presetKey = "H"
        m.molecule = .preset
        m.chooseExactSolution()
        m.selectedTab = .output
        XCTAssertTrue(m.showsHydrogenAtom)
        let started = await runStarts(m)
        XCTAssertFalse(started, "Run with the exact solution starts no calculation")
        XCTAssertEqual(m.selectedTab, .summary, "Run shows the Summary of the exact solution")
    }
}
