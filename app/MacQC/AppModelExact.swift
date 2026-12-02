//
//  AppModelExact.swift
//  MacQC
//
//  ΨLab 27.0: the one-electron systems whose Schrödinger equation is solved exactly — the job
//  "Exact solution of the Schrödinger equation" with the method "Analytical solution":
//  - the hydrogen-like ions: an atom of the menu (H–Ar) whose charge leaves one electron (H, He⁺,
//    Li²⁺, …, Ar¹⁷⁺; doublet), solved as the H atom with the nuclear charge Z;
//  - the hydrogen molecule ion H₂⁺ (Molecules ▸ H₂⁺, or H₂ with charge +1; doublet), solved in
//    prolate spheroidal (elliptic) coordinates at the bond length of the sidebar (Born–Oppenheimer).
//  25.0 offered the exact solution for the H atom only.
//

import SwiftUI

/// A one-electron system with an exact solution.
nonisolated enum ExactSystem: Equatable, Sendable {
    /// one electron around a nucleus of charge Z (1 … 18: H … Ar¹⁷⁺)
    case hydrogenLike(Z: Int)
    /// one electron around two protons
    case h2plus

    var isHydrogenLike: Bool {
        if case .hydrogenLike = self { return true }
        return false
    }
}

extension AppModel {
    /// The selected atom or molecule has one electron and an exact solution (whatever the job, method
    /// and multiplicity): the menus offer "Exact solution of the Schrödinger equation".
    var exactSystem: ExactSystem? {
        guard isGeneral, electronCount == 1 else { return nil }
        switch molecule {
        case .preset:
            guard let p = selectedPreset else { return nil }
            if p.symbols.count == 1 {
                let Z = Elements.atomicNumber(p.symbols[0])
                return Z >= 1 && Z <= IonData.maxZ ? .hydrogenLike(Z: Z) : nil
            }
            if p.symbols == ["H", "H"] { return .h2plus }
            return nil
        case .h2:
            return .h2plus
        default:
            return nil
        }
    }

    /// The exact solution is chosen and applies: the Summary shows it, Run computes nothing, the inputs
    /// it does not use are faded. A single electron is always a doublet.
    var showsExactSolution: Bool { analyticChosen && exactSystem != nil && multiplicity == 2 }

    /// 25.0 (H atom), 27.0 (every hydrogen-like ion)
    var showsHydrogenAtom: Bool { showsExactSolution && exactSystem?.isHydrogenLike == true }

    /// 27.0: H₂⁺ solved exactly
    var showsH2Plus: Bool { showsExactSolution && exactSystem == .h2plus }

    /// The nuclear charge of the hydrogen-like system of Methods ▸ Analytic: the selected one-electron
    /// atom, otherwise hydrogen.
    var hydrogenZ: Int {
        if case .hydrogenLike(let Z) = exactSystem { return Z }
        return 1
    }

    /// Methods ▸ Analytic shows H₂⁺ (the selected system is H₂⁺ with one electron).
    var analyticShowsH2Plus: Bool { exactSystem == .h2plus }

    /// The bond length of H₂⁺ (bohr): the sidebar's R(H–H) (Molecules ▸ H₂⁺) or the H–H bond of H₂.
    var h2plusR: Double {
        get {
            if molecule == .h2 { return bondLength }
            let a = presetParameter(0)
            return a > 0 ? a / Units.bohrToAngstrom : 1.9972
        }
        set {
            if molecule == .h2 {
                bondLength = min(max(newValue, 0.2), 40)
            } else {
                setPresetParameter(0, newValue * Units.bohrToAngstrom)
            }
        }
    }

    /// The range of R that the sidebar accepts for this system (bohr).
    var h2plusRange: ClosedRange<Double> {
        if molecule == .h2 { return 0.2...40 }
        let r = PresetGeometry.parameters("H2+").first?.range ?? 0.3...6.0
        return (r.lowerBound / Units.bohrToAngstrom)...(r.upperBound / Units.bohrToAngstrom)
    }

    /// Chooses the exact solution (the job and the method of the sidebar): a single electron is a doublet.
    func chooseExactSolution() {
        analyticChosen = true
        if exactSystem != nil && multiplicity != 2 { multiplicity = 2 }
    }

    /// The name of the one-electron system in plain text ("He⁺", "Li²⁺", "H₂⁺", "H").
    var exactSystemTitle: String {
        switch exactSystem {
        case .hydrogenLike(let Z): return IonData.title(Z: Z)
        case .h2plus: return "H₂⁺"
        case nil: return moleculeNameSource
        }
    }

    /// The caption under the atom picker when the charge leaves one electron (the menu's note describes
    /// the neutral atom or molecule): "1 electron, ground state ²S, doublet; He⁺ ion (hydrogen-like,
    /// Z = 2)", or for H₂ with charge +1 the ion H₂⁺ at the sidebar's R. nil otherwise.
    var ionCaption: String? {
        switch exactSystem {
        case .hydrogenLike(let Z) where Z > 1:
            return "1 electron, ground state ^2S, doublet; \(IonData.title(Z: Z)) ion (hydrogen-like, Z = \(Z))"
        case .h2plus where molecule == .h2:
            let R = h2plusR
            return String(format: "1 electron, X ^2Σ_g^+, doublet; H₂⁺ (H₂ with charge +1), R = %.4f Å (%.2f bohr)",
                          R * Units.bohrToAngstrom, R)
        default:
            return nil
        }
    }

    /// 27.0: View ▸ Hydrogen Molecule Ion (Exact): Molecules ▸ H₂⁺ with the exact solution.
    func chooseH2PlusExact() {
        presetKey = "H2+"
        molecule = .preset
        chooseExactSolution()
    }
}

/// 27.0: the hydrogen-like ions H … Ar¹⁷⁺: names and nuclear masses (the reduced mass of the spectra).
nonisolated enum IonData {
    static let maxZ = 18

    /// The mass of the most abundant isotope (u, AME 2020): ¹H, ⁴He, ⁷Li, ⁹Be, ¹¹B, ¹²C, ¹⁴N, ¹⁶O, ¹⁹F,
    /// ²⁰Ne, ²³Na, ²⁴Mg, ²⁷Al, ²⁸Si, ³¹P, ³²S, ³⁵Cl, ⁴⁰Ar.
    static let isotopeMass: [Double] = [
        1.007_825_032_07, 4.002_603_254_13, 7.016_003_436_6, 9.012_183_065, 11.009_305_36, 12.0,
        14.003_074_004_43, 15.994_914_619_57, 18.998_403_162_73, 19.992_440_176_2, 22.989_769_282,
        23.985_041_697, 26.981_538_53, 27.976_926_534_65, 30.973_761_998_42, 31.972_071_174_4,
        34.968_852_682, 39.962_383_123_7,
    ]
    static let isotopeNames = ["¹H", "⁴He", "⁷Li", "⁹Be", "¹¹B", "¹²C", "¹⁴N", "¹⁶O", "¹⁹F", "²⁰Ne", "²³Na", "²⁴Mg",
                               "²⁷Al", "²⁸Si", "³¹P", "³²S", "³⁵Cl", "⁴⁰Ar"]
    /// m_u/m_e (CODATA 2018)
    static let atomicMassUnitInElectronMasses = 1822.888_486_209

    /// The nuclear mass in electron masses (the atom's mass less Z electrons; the electrons' binding
    /// energy, at most 1.4·10⁻⁵ mₑ here, neglected). Z = 1: m_p/m_e (CODATA 2018).
    static func nuclearMass(Z: Int) -> Double {
        if Z == 1 { return HydrogenSpectrum.protonElectronMassRatio }
        guard Z >= 1, Z <= isotopeMass.count else { return 2.0 * Double(Z) * atomicMassUnitInElectronMasses }
        return isotopeMass[Z - 1] * atomicMassUnitInElectronMasses - Double(Z)
    }

    /// μ/mₑ = M/(M + mₑ)
    static func reducedMassFactor(Z: Int) -> Double {
        let M = nuclearMass(Z: Z)
        return M / (M + 1)
    }

    /// "H", "He⁺", "Li²⁺", …, "Ar¹⁷⁺"
    static func title(Z: Int) -> String {
        let symbol = Elements.symbol(Z)
        if Z <= 1 { return symbol }
        if Z == 2 { return symbol + "⁺" }
        return symbol + superscript(Z - 1) + "⁺"
    }

    /// The same in LaTeX ("He^+", "Li^{2+}")
    static func latexTitle(Z: Int) -> String {
        let symbol = Elements.symbol(Z)
        if Z <= 1 { return "\\mathrm{\(symbol)}" }
        if Z == 2 { return "\\mathrm{\(symbol)}^+" }
        return "\\mathrm{\(symbol)}^{\(Z - 1)+}"
    }

    /// a number with the typographic minus sign ("−0.5")
    static func minus(_ text: String) -> String { text.replacingOccurrences(of: "-", with: "−") }

    static func superscript(_ k: Int) -> String {
        let digits = ["⁰", "¹", "²", "³", "⁴", "⁵", "⁶", "⁷", "⁸", "⁹"]
        return String(k).compactMap { c in c.wholeNumberValue.map { digits[$0] } }.joined()
    }

    /// The element's name in words ("helium").
    static func name(Z: Int) -> String {
        let names = ["hydrogen", "helium", "lithium", "beryllium", "boron", "carbon", "nitrogen", "oxygen", "fluorine",
                     "neon", "sodium", "magnesium", "aluminium", "silicon", "phosphorus", "sulfur", "chlorine", "argon"]
        return Z >= 1 && Z <= names.count ? names[Z - 1] : Elements.symbol(Z)
    }

    /// The fine-structure constant α (CODATA 2018): c = 1/α in atomic units.
    static let fineStructure = 7.297_352_5693e-3

    /// The Dirac energy of the level n, j of a point nucleus (atomic units, rest energy subtracted):
    /// E = c²[(1 + (Zα/(n − δ))²)^{−1/2} − 1], δ = j + ½ − √((j + ½)² − (Zα)²).
    static func diracEnergy(Z: Int, n: Int, j: Double) -> Double {
        let za = Double(Z) * fineStructure
        let k = j + 0.5
        let delta = k - (k * k - za * za).squareRoot()
        let c = 1 / fineStructure
        return c * c * (1 / (1 + pow(za / (Double(n) - delta), 2)).squareRoot() - 1)
    }
}
