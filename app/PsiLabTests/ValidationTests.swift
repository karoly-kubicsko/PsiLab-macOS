//
//  ValidationTests.swift
//  PsiLabTests
//
//  28.0 (review of 27.0, R-14, WP6, test 2b): invalid combinations of the inputs: a multiplicity
//  that does not fit the electron count, no electrons, an odd electron count with RHF, a Full-CI that
//  is too large. The app flags the first ones itself (spinProblem, shown under the multiplicity);
//  the others are refused through the backend's estimate (refusal), which keeps Run from starting.
//
//  28.0 (WP6b): the two app defects that WP6 recorded as expected failures are fixed, and their
//  tests are ordinary tests now:
//   - D1: Run (requestRun, the Run button, run() and the potential curve) did not check
//     spinProblem; a multiplicity that does not fit the electrons reached the backend;
//   - D2: the app had no check of its own for an RHF reference with an open shell; until the
//     backend's estimate had arrived, Run started it. Now referenceProblem flags it.
//  Both are inputProblem, which keeps Run and the curve from starting before any backend call.
//

import XCTest
@testable import PsiLab

@MainActor
final class ValidationTests: XCTestCase {

    // MARK: Charge and multiplicity (flagged by the app, no backend call)

    func testEvenElectronsWithEvenMultiplicityIsFlagged() {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.multiplicity = 2
        XCTAssertEqual(m.electronCount, 10)
        XCTAssertEqual(m.spinProblem,
                       "10 electrons and multiplicity 2 do not fit: an even number of electrons needs an odd multiplicity.")
    }

    func testOddElectronsWithOddMultiplicityIsFlagged() {
        let m = TestModels.fresh()
        m.presetKey = "Li"
        m.molecule = .preset
        m.multiplicity = 1
        XCTAssertEqual(m.electronCount, 3)
        XCTAssertEqual(m.spinProblem,
                       "3 electrons and multiplicity 1 do not fit: an odd number of electrons needs an even multiplicity.")
    }

    func testMultiplicityNeedingMoreUnpairedElectronsIsFlagged() {
        let m = TestModels.fresh()
        m.presetKey = "H"
        m.molecule = .preset
        m.multiplicity = 4
        XCTAssertEqual(m.spinProblem, "Multiplicity 4 needs at least 3 electrons; there are 1.")
    }

    func testNoElectronsIsFlagged() {
        let m = TestModels.fresh()
        m.molecule = .h2
        m.charge = 2
        XCTAssertEqual(m.electronCount, 0)
        XCTAssertEqual(m.spinProblem, "No electrons: the charge is too high.")
    }

    func testValidStatesAreNotFlagged() {
        let m = TestModels.fresh()
        m.molecule = .h2o
        XCTAssertNil(m.spinProblem)
        m.multiplicity = 3
        XCTAssertNil(m.spinProblem)
        m.presetKey = "O2"
        m.molecule = .preset
        XCTAssertNil(m.spinProblem, "triplet O₂")
        m.presetKey = "NO2"
        XCTAssertNil(m.spinProblem, "doublet NO₂")
    }

    func testCustomMoleculeSpinFromItsFile() {
        let m = TestModels.fresh()
        TestModels.select(TestModels.customWater(charge: 0, multiplicity: 2), in: m)
        XCTAssertEqual(m.spinProblem,
                       "10 electrons and multiplicity 2 do not fit: an even number of electrons needs an odd multiplicity.")
    }

    func testScanWithTooFewAtomsIsFlagged() {
        let m = TestModels.fresh()
        m.molecule = .h2
        m.job = .scan
        var s = ScanSettings()
        s.kind = .angle
        m.scan = s
        XCTAssertEqual(m.scanProblem, "Angle needs 3 atoms; this molecule has 2.")
    }

    // MARK: Refusals of the backend's estimate (Run does not start)

    /// Full-CI of H₂O in aug-cc-pVTZ: 2.42 × 10¹⁵ determinants. The estimate refuses it, and Run
    /// starts nothing.
    func testFullCITooLargeIsRefusedAndRunDoesNotStart() async throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.method = .fci
        m.basis = "aug-cc-pVTZ"
        m.estimate = try Fixtures.output("estimate-h2o-fci-augccpvtz.json")
        let refusal = try XCTUnwrap(m.refusal)
        XCTAssertTrue(refusal.hasPrefix("Full-CI is not possible here: 10 electrons (5 alpha, 5 beta) in 92 orbitals give 2.42e+15 determinants"),
                      refusal)
        // 29.0: until 28.0 "Full-CI for H2O is impossible in every basis set offered; use RHF.", which is wrong for small ones
        XCTAssertTrue(refusal.hasSuffix("Full-CI is feasible only for few electrons in small basis sets: use a smaller basis set or coupled cluster."),
                      refusal)
        XCTAssertFalse(refusal.contains(OldResultsFile.oldFullCI), "the backend and the interface write Full-CI")
        XCTAssertEqual(m.energyRefusal, refusal, "the potential curve is refused as well")
        let started = await runStarts(m)
        XCTAssertFalse(started, "a refused calculation must not start")
    }

    /// RHF for the Li atom (three electrons): the estimate is an error, which the app shows as the
    /// refusal; Run starts nothing.
    func testRHFWithOddElectronCountIsRefusedByTheEstimate() async throws {
        let m = TestModels.fresh()
        m.presetKey = "Li"
        m.molecule = .preset
        m.reference = .rhf
        m.basis = "STO-3G"
        m.estimate = try Fixtures.output("estimate-li-rhf.json")
        XCTAssertEqual(m.refusal, "restricted Hartree–Fock (RHF) needs a closed-shell singlet; multiplicity 2 needs UHF or ROHF")
        let started = await runStarts(m)
        XCTAssertFalse(started)
    }

    /// H₂O as a doublet: the estimate's error is the refusal.
    func testMultiplicityIncompatibleWithElectronsIsRefusedByTheEstimate() async throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.multiplicity = 2
        m.basis = "STO-3G"
        m.estimate = try Fixtures.output("estimate-h2o-doublet.json")
        XCTAssertEqual(m.refusal, "10 electrons cannot have spin multiplicity 2: an even number of electrons needs an odd multiplicity (singlet, triplet, ...)")
        let started = await runStarts(m)
        XCTAssertFalse(started)
    }

    // MARK: Checks before any backend call (28.0, WP6b: D1 and D2 fixed)

    /// D1: Run does not start a calculation whose multiplicity does not fit the electrons, even
    /// before the backend's estimate has arrived (no estimate here).
    func testRunDoesNotStartWithASpinProblem() async {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.multiplicity = 2
        m.basis = "STO-3G"
        XCTAssertNil(m.estimate)
        XCTAssertNotNil(m.spinProblem)
        XCTAssertEqual(m.inputProblem, m.spinProblem)
        let started = await runStarts(m)
        XCTAssertFalse(started, "Run must not start a calculation whose multiplicity does not fit the electrons")
    }

    /// D2: RHF for the Li atom (a doublet) is flagged by the app and Run starts nothing, without
    /// an estimate.
    func testRHFWithOddElectronCountIsFlaggedBeforeAnyBackendCall() async {
        let m = TestModels.fresh()
        m.presetKey = "Li"
        m.molecule = .preset
        m.reference = .rhf
        m.basis = "STO-3G"
        XCTAssertNil(m.spinProblem, "3 electrons as a doublet fit; the problem is the reference")
        XCTAssertEqual(m.referenceProblem,
                       "Restricted Hartree–Fock (RHF) needs a closed-shell singlet; multiplicity 2 (doublet) needs UHF or ROHF.")
        XCTAssertEqual(m.inputProblem, m.referenceProblem)
        let started = await runStarts(m)
        XCTAssertFalse(started, "Run must not start RHF for an open shell")
    }

    /// D2 with an even electron count: O₂ as a triplet with RHF.
    func testRHFForATripletIsFlagged() {
        let m = TestModels.fresh()
        m.presetKey = "O2"
        m.molecule = .preset
        m.multiplicity = 3
        m.reference = .rhf
        XCTAssertNil(m.spinProblem)
        XCTAssertEqual(m.referenceProblem,
                       "Restricted Hartree–Fock (RHF) needs a closed-shell singlet; multiplicity 3 (triplet) needs UHF or ROHF.")
    }

    /// Open shells with UHF, ROHF or the automatic reference, and RHF for closed-shell singlets, are
    /// not flagged.
    func testValidReferencesAreNotFlagged() {
        let m = TestModels.fresh()
        m.presetKey = "Li"
        m.molecule = .preset
        for r in [ReferenceChoice.automatic, .uhf, .rohf] {
            m.reference = r
            XCTAssertNil(m.referenceProblem, r.title)
            XCTAssertNil(m.inputProblem, r.title)
        }
        m.molecule = .h2o
        m.multiplicity = 1
        for r in ReferenceChoice.allCases {
            m.reference = r
            XCTAssertNil(m.inputProblem, "H₂O singlet, \(r.title)")
        }
    }

    /// The spin problem is reported first; the reference is judged only for a valid spin state.
    func testSpinProblemComesBeforeTheReference() {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.multiplicity = 2
        m.reference = .rhf
        XCTAssertNotNil(m.spinProblem)
        XCTAssertNil(m.referenceProblem)
        XCTAssertEqual(m.inputProblem, m.spinProblem)
    }

    /// The launch task calls run() directly (not requestRun): the problem becomes the error
    /// message, and no calculation starts.
    func testRunItselfRefusesAnInputProblem() async {
        let m = TestModels.fresh()
        m.presetKey = "Li"
        m.molecule = .preset
        m.reference = .rhf
        await m.run()
        XCTAssertFalse(m.isRunning)
        XCTAssertNil(m.result)
        XCTAssertEqual(m.errorMessage, m.referenceProblem)
    }

    /// The potential curve is not started either; the problem is its message.
    func testPotentialCurveIsNotStartedWithAnInputProblem() {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.multiplicity = 2
        XCTAssertNil(m.curveUnavailableReason)
        m.requestScan()
        XCTAssertFalse(m.isScanning)
        XCTAssertEqual(m.scanMessage, m.spinProblem)
    }
}
