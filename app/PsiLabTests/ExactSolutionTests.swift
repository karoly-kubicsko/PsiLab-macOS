//
//  ExactSolutionTests.swift
//  PsiLabTests
//
//  28.0 (review of 27.0, R-14, WP6, test 2f): the exact solutions of the one-electron systems
//  (AppModelExact.swift, HydrogenAtom.swift): the hydrogen-like energies with the reduced mass, the
//  Dirac energies of a point nucleus, and which systems have an exact solution.
//
//  References: the Dirac energies of Ar¹⁷⁺ recomputed in the review of 27.0 (Section 3.1, mpmath,
//  κ form, α of CODATA 2018): 1s½ −162.704858115524, 2p½ −40.720363843218, 2p3/2 −40.543767209990 E_h.
//  The reduced-mass factors from the CODATA 2018 mass ratios m_p/m_e = 1836.15267343 and
//  m_α/m_e = 7294.29954142, independent of the app's isotope table.
//

import XCTest
@testable import PsiLab

@MainActor
final class ExactSolutionTests: XCTestCase {

    // MARK: Dirac energies (point nucleus)

    func testDiracEnergiesOfAr17() {
        XCTAssertEqual(IonData.diracEnergy(Z: 18, n: 1, j: 0.5), -162.704858115524, accuracy: 1e-9)
        XCTAssertEqual(IonData.diracEnergy(Z: 18, n: 2, j: 0.5), -40.720363843218, accuracy: 1e-9)
        XCTAssertEqual(IonData.diracEnergy(Z: 18, n: 2, j: 1.5), -40.543767209990, accuracy: 1e-9)
    }

    func testDiracEnergyOfHydrogenAndTheNonrelativisticLimit() {
        // E(1s½) of H: −½ − (α²/8) E_h to leading order, −0.5000066565960 E_h (closed form). The app
        // gives −0.5000066565940: c²(√(1 − (Zα)²) − 1) loses about 2 × 10⁻¹² E_h to cancellation at
        // Z = 1 (at Z = 18 the values above agree to 10⁻¹²), hence the tolerance of 10⁻¹¹.
        let alpha = IonData.fineStructure
        XCTAssertEqual(IonData.diracEnergy(Z: 1, n: 1, j: 0.5), -0.5000066565960, accuracy: 1e-11)
        XCTAssertEqual(IonData.diracEnergy(Z: 1, n: 1, j: 0.5), -0.5 - alpha * alpha / 8, accuracy: 1e-9)
        XCTAssertEqual(IonData.fineStructure, 7.2973525693e-3, "CODATA 2018")
        // the fine-structure splitting 2p3/2 − 2p½ of Ar¹⁷⁺ ≈ Z⁴α²/32 E_h to leading order (1 % here)
        let split = IonData.diracEnergy(Z: 18, n: 2, j: 1.5) - IonData.diracEnergy(Z: 18, n: 2, j: 0.5)
        XCTAssertEqual(split, 0.176596633228, accuracy: 1e-9)
        XCTAssertEqual(split, 18 * 18 * pow(18 * alpha, 2) / 32, accuracy: 0.02 * split)
    }

    // MARK: Hydrogen-like energies with the reduced mass

    func testHydrogenReducedMass() {
        let mp = 1836.15267343
        XCTAssertEqual(HydrogenSpectrum.protonElectronMassRatio, mp, "CODATA 2018")
        XCTAssertEqual(HydrogenSpectrum.massFactor(Z: 1), mp / (mp + 1), accuracy: 1e-15)
        // E₁ = −½ μ/mₑ E_h = −0.4997278397 E_h
        XCTAssertEqual(-HydrogenSpectrum.limit(n1: 1, reducedMass: true, Z: 1), -0.4997278397124, accuracy: 1e-12)
        XCTAssertEqual(-HydrogenSpectrum.limit(n1: 1, reducedMass: false, Z: 1), -0.5)
        XCTAssertEqual(-HydrogenSpectrum.limit(n1: 2, reducedMass: false, Z: 1), -0.125)
    }

    func testHeliumCationReducedMass() {
        // ⁴He²⁺: M = m_α = 7294.29954142 mₑ (CODATA 2018); the app takes the atomic mass less two
        // electrons, which differs by the binding energy of the electrons (1.5·10⁻⁴ mₑ)
        let malpha = 7294.29954142
        XCTAssertEqual(IonData.nuclearMass(Z: 2), malpha, accuracy: 1e-3)
        XCTAssertEqual(IonData.reducedMassFactor(Z: 2), malpha / (malpha + 1), accuracy: 1e-10)
        XCTAssertEqual(-HydrogenSpectrum.limit(n1: 1, reducedMass: true, Z: 2), -2 * malpha / (malpha + 1), accuracy: 1e-9)
        XCTAssertEqual(-HydrogenSpectrum.limit(n1: 1, reducedMass: false, Z: 2), -2.0)
    }

    func testArgonReducedMassAndScaling() {
        // E₁ = −Z²/2 · μ/mₑ; for ⁴⁰Ar¹⁷⁺ μ/mₑ = M/(M + 1) with M = 39.962383122 u · 1822.888486209 − 18
        // (28.0, R-29: the AME 2020 mass of the backend; 27.0: 39.9623831237 u, AME 2012)
        let M = 39.962_383_122 * 1822.888_486_209 - 18
        XCTAssertEqual(IonData.nuclearMass(Z: 18), M, accuracy: 1e-9)
        XCTAssertEqual(-HydrogenSpectrum.limit(n1: 1, reducedMass: true, Z: 18), -162 * M / (M + 1), accuracy: 1e-9)
        XCTAssertEqual(-HydrogenSpectrum.limit(n1: 1, reducedMass: false, Z: 18), -162.0)
    }

    func testLymanAlphaOfHydrogen() throws {
        // ΔE = ½ μ/mₑ (1 − ¼) E_h; 1/λ = ΔE · 219474.6313632 cm⁻¹/E_h
        let line = try XCTUnwrap(HydrogenSpectrum.lines(n1: 1, maxN: 2, reducedMass: true).first)
        let mu = 1836.15267343 / 1837.15267343
        XCTAssertEqual(line.deltaE, 0.375 * mu, accuracy: 1e-14)
        XCTAssertEqual(line.wavenumber, 0.375 * mu * 219_474.631_363_20, accuracy: 1e-8)
        XCTAssertEqual(line.wavelengthNm, 121.5684, accuracy: 1e-4, "nm, without fine structure")
        XCTAssertEqual(line.greek, "α")
        // He⁺ n₂ = 4 → n₁ = 3 (Fowler's series): Z² = 4 times the wavenumbers of hydrogen (infinite mass)
        let he = try XCTUnwrap(HydrogenSpectrum.lines(n1: 3, maxN: 4, reducedMass: false, Z: 2).first)
        XCTAssertEqual(he.deltaE, 4 * 0.5 * (1.0 / 9 - 1.0 / 16), accuracy: 1e-15)
        XCTAssertEqual(HydrogenSpectrum.seriesFor(Z: 2).first { $0.n1 == 3 }?.name, "Fowler")
        XCTAssertEqual(HydrogenSpectrum.seriesFor(Z: 1).first { $0.n1 == 2 }?.name, "Balmer")
    }

    // MARK: Names

    func testIonTitles() {
        XCTAssertEqual(IonData.title(Z: 1), "H")
        XCTAssertEqual(IonData.title(Z: 2), "He⁺")
        XCTAssertEqual(IonData.title(Z: 3), "Li²⁺")
        XCTAssertEqual(IonData.title(Z: 18), "Ar¹⁷⁺")
        XCTAssertEqual(IonData.minus("-0.5"), "−0.5")
    }

    // MARK: Which systems have an exact solution

    func testExactSystems() {
        let m = TestModels.fresh()
        m.presetKey = "H"
        m.molecule = .preset
        XCTAssertEqual(m.exactSystem, .hydrogenLike(Z: 1))
        m.presetKey = "Ar"
        XCTAssertNil(m.exactSystem, "neutral Ar has 18 electrons")
        m.charge = 17
        XCTAssertEqual(m.exactSystem, .hydrogenLike(Z: 18))
        XCTAssertEqual(m.hydrogenZ, 18)
        XCTAssertEqual(m.exactSystemTitle, "Ar¹⁷⁺")
        m.presetKey = "H2+"
        XCTAssertEqual(m.exactSystem, .h2plus)
        m.presetKey = "H3+"
        XCTAssertNil(m.exactSystem, "two electrons")
        m.molecule = .h2
        XCTAssertNil(m.exactSystem, "neutral H₂")
        m.charge = 1
        XCTAssertEqual(m.exactSystem, .h2plus)
        m.molecule = .heh
        m.hehSzaboOstlund = true
        XCTAssertNil(m.exactSystem, "the Szabo–Ostlund model has no exact solution")
    }

    func testExactSolutionNeedsTheDoublet() {
        let m = TestModels.fresh()
        m.presetKey = "H"
        m.molecule = .preset
        m.analyticChosen = true
        m.multiplicity = 4
        XCTAssertFalse(m.showsExactSolution, "a quartet of one electron is no exact solution")
        XCTAssertNotNil(m.spinProblem)
        m.chooseExactSolution()
        XCTAssertEqual(m.multiplicity, 2)
        XCTAssertTrue(m.showsExactSolution)
        XCTAssertTrue(m.showsHydrogenAtom)
        XCTAssertFalse(m.showsH2Plus)
    }

    func testIonCaption() {
        let m = TestModels.fresh()
        m.presetKey = "He"
        m.molecule = .preset
        m.charge = 1
        XCTAssertEqual(m.ionCaption, "1 electron, ground state ^2S, doublet; He⁺ ion (hydrogen-like, Z = 2)")
        m.molecule = .h2
        m.charge = 1
        m.bondLength = 2.0
        XCTAssertEqual(m.ionCaption, "1 electron, X ^2Σ_g^+, doublet; H₂⁺ (H₂ with charge +1), R = 1.0584 Å (2.00 bohr)")
    }

    func testH2PlusBondLengthOfTheMenuMolecule() {
        let m = TestModels.fresh()
        m.presetKey = "H2+"
        m.molecule = .preset
        XCTAssertEqual(m.h2plusR, 1.9972, accuracy: 1e-9, "bohr, the backend's geometry")
        m.h2plusR = 2.5
        XCTAssertEqual(m.h2plusR, 2.5, accuracy: 1e-9)
        XCTAssertTrue(m.presetGeometryChanged)
    }

    /// 28.0 (review of 27.0, R-34): the errors of the hydrogen-like atom and of H₂⁺ have their own
    /// wording (27.0: every one read "The orbital could not be drawn: …").
    func testErrorWordingOfTheOneElectronSystems() {
        XCTAssertThrowsError(try PsiLabEngine.hydrogenRadial(n: 1, l: 1, r: [1.0])) { error in
            XCTAssertTrue(error.localizedDescription.hasPrefix("The hydrogen-like atom could not be computed: "),
                          error.localizedDescription)
        }
        XCTAssertEqual(PsiLabEngineError.h2plus("R must be positive").errorDescription,
                       "The H₂⁺ calculation failed: R must be positive")
        XCTAssertEqual(PsiLabEngineError.orbital("no orbitals").errorDescription, "The orbital could not be drawn: no orbitals")
    }
}
