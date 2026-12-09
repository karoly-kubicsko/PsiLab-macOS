//
//  ValidationTests.swift
//  PsiLabTests
//
//  28.0 (review of 27.0, R-14, WP6, test 2b): invalid combinations of the inputs: a multiplicity
//  that does not fit the electron count, no electrons, an odd electron count with RHF, a Full-CI that
//  is too large. The app flags the first ones itself (spinProblem, shown under the multiplicity);
//  the others are refused through the backend's estimate (refusal), which keeps Run from starting.
//
//  Two tests are expected failures (XCTExpectFailure): they show app defects that this work package
//  does not fix (listed in the pull request):
//   - D1: Run (requestRun, and the Run button) does not check spinProblem; a calculation with a
//     multiplicity that does not fit the electrons starts and is refused by the backend only;
//   - D2: the app has no check of its own for an RHF reference with an open shell (odd electron
//     count or multiplicity > 1); until the backend's estimate has arrived, Run starts it and the
//     backend refuses it.
//  Neither gives a wrong result: the backend refuses both with a message.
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
        XCTAssertTrue(refusal.hasSuffix("Full-CI for H2O is impossible in every basis set offered; use RHF."), refusal)
        XCTAssertFalse(refusal.contains("Full CI"), "the interface writes Full-CI")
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

    // MARK: Checks the app does not make before a backend call (expected failures)

    /// D1: requestRun ignores spinProblem. Without an estimate (it has not arrived yet), Run starts a
    /// calculation for H₂O as a doublet; the backend then refuses it.
    func testRunDoesNotStartWithASpinProblem() async {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.multiplicity = 2
        m.basis = "STO-3G"
        XCTAssertNotNil(m.spinProblem)
        XCTExpectFailure("D1 (app defect, not fixed in WP6): requestRun and the Run button do not check spinProblem; only the backend refuses the calculation.")
        let started = await runStarts(m)
        XCTAssertFalse(started, "Run must not start a calculation whose multiplicity does not fit the electrons")
    }

    /// D2: no app-side check of an RHF reference for an open shell. Without an estimate, Run starts
    /// RHF for the Li atom; the backend then refuses it.
    func testRHFWithOddElectronCountIsFlaggedBeforeAnyBackendCall() async {
        let m = TestModels.fresh()
        m.presetKey = "Li"
        m.molecule = .preset
        m.reference = .rhf
        m.basis = "STO-3G"
        XCTAssertNil(m.spinProblem, "3 electrons as a doublet fit; the problem is the reference")
        XCTExpectFailure("D2 (app defect, not fixed in WP6): the app does not check an RHF reference against the electron count and multiplicity; only the backend refuses it.")
        let started = await runStarts(m)
        XCTAssertFalse(started, "Run must not start RHF for an open shell")
    }
}
