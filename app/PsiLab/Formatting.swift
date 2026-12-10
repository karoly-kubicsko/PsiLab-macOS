//
//  Formatting.swift
//  PsiLab
//
//  Number formatting helpers (fixed decimals, "E_h" units).
//

import Foundation

nonisolated enum Fmt {
    /// Energy with 8 decimals, e.g. "-2.86066199". Unit not included.
    static func energy(_ x: Double) -> String {
        String(format: "%.8f", x)
    }

    /// Energy with 8 decimals and unit, e.g. "-2.86066199 E_h".
    static func energyWithUnit(_ x: Double) -> String {
        String(format: "%.8f E_h", x)
    }

    /// Matrix / integral entries with 6 decimals (as in the text report).
    static func value6(_ x: Double) -> String {
        String(format: "%.6f", x)
    }

    static func value8(_ x: Double) -> String {
        String(format: "%.8f", x)
    }

    static func scientific(_ x: Double) -> String {
        String(format: "%.3e", x)
    }

    /// Energy with 10 decimals (general molecules: agrees with the backend's report).
    static func energy10(_ x: Double) -> String {
        String(format: "%.10f", x)
    }

    /// Integer count with thousands separators ("11,029,041"), or "5.62e+11" when very large.
    static func count(_ x: Double) -> String {
        if !x.isFinite || x > 1.0e300 { return "more than 10³⁰⁰" }  // 16.0: impossible Full-CI spaces
        if x >= 1.0e10 { return String(format: "%.2e", x) }
        let formatter = NumberFormatter()
        formatter.numberStyle = .decimal
        formatter.groupingSeparator = ","
        formatter.usesGroupingSeparator = true
        formatter.maximumFractionDigits = 0
        return formatter.string(from: NSNumber(value: x.rounded())) ?? String(format: "%.0f", x)
    }

    /// Seconds as "less than a second", "about 25 s", "about 4 min", "about 1.5 h"; 16.0, also for
    /// the estimates of impossible jobs: "about 3.2 days", "about 41 years", "about 2.2 × 10⁷³ years".
    static func duration(_ seconds: Double) -> String {
        if !(seconds >= 1) { return "less than a second" }
        if seconds < 90 { return String(format: "about %.0f s", seconds) }
        if seconds < 5400 { return String(format: "about %.0f min", seconds / 60) }
        if seconds < 2 * 86400 { return String(format: "about %.1f h", seconds / 3600) }
        let days = seconds / 86400, years = days / 365.25
        if years < 1 { return String(format: "about %.1f days", days) }
        if years < 1000 { return String(format: "about %.0f years", years) }
        if !years.isFinite || years > 1.0e300 { return "more than 10³⁰⁰ years" }
        return "about " + powerOfTen(years) + " years"
    }

    /// Memory in MB as "43 MB", "2.8 GB"; 16.0: "1.5 TB", "3.4 PB", "1.2 × 10⁴⁹ TB".
    static func memory(_ megabytes: Double) -> String {
        if !(megabytes >= 1024) { return String(format: "%.0f MB", max(megabytes.isNaN ? 1 : megabytes, 1)) }
        let gb = megabytes / 1024, tb = gb / 1024, pb = tb / 1024
        if gb < 1024 { return String(format: "%.1f GB", gb) }
        if tb < 1024 { return String(format: "%.1f TB", tb) }
        if pb < 1000 { return String(format: "%.1f PB", pb) }
        if !tb.isFinite || tb > 1.0e300 { return "more than 10³⁰⁰ TB" }
        return powerOfTen(tb) + " TB"
    }

    /// x ≥ 1000 as "2.2 × 10⁷³".
    static func powerOfTen(_ x: Double) -> String {
        var e = Int(log10(x).rounded(.down))
        var m = x / pow(10, Double(e))
        if m >= 9.95 {
            m /= 10
            e += 1
        }
        let digits: [Character: Character] = ["0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶",
                                              "7": "⁷", "8": "⁸", "9": "⁹", "-": "⁻"]
        return String(format: "%.1f × 10", m) + String(String(e).map { digits[$0] ?? $0 })
    }

    /// One entry per element (atoms of the same element share the basis set).
    static func uniqueAtoms(_ atoms: [PsiLabAtomBasis]) -> [PsiLabAtomBasis] {
        var seen = Set<String>()
        return atoms.filter { seen.insert($0.symbol).inserted }
    }

    /// Chemical formula with subscripts: "H2O" -> "H₂O".
    static func formula(_ name: String) -> String {
        let subscripts: [Character: Character] = ["0": "₀", "1": "₁", "2": "₂", "3": "₃", "4": "₄",
                                                  "5": "₅", "6": "₆", "7": "₇", "8": "₈", "9": "₉"]
        return String(name.map { subscripts[$0] ?? $0 })
    }

    static func bohr(_ x: Double) -> String {
        String(format: "%.4f bohr", x)
    }

    /// Harmonic wavenumber with "i" for imaginary modes, e.g. "1648.52" or "523.11i".
    static func wavenumber(_ m: PsiLabNormalMode) -> String {
        m.imaginary ? String(format: "%.2fi", abs(m.wavenumber)) : String(format: "%.2f", m.wavenumber)
    }

    /// A geometric parameter: "R(O1-H2) = 0.958852 Å" or "A(H2-O1-H3) = 104.3424°".
    static func parameter(_ p: PsiLabParameter) -> String {
        p.angle ? String(format: "%@ = %.4f°", p.name, p.value)
                : String(format: "%@ = %.6f Å (%.6f bohr)", p.name, p.value * Units.bohrToAngstrom, p.value)
    }

    /// Value of a geometric parameter (bohr or degrees) as "0.958852 Å" or "104.3424°".
    static func parameterValue(_ v: Double, angle: Bool) -> String {
        angle ? String(format: "%.4f°", v) : String(format: "%.6f Å", v * Units.bohrToAngstrom)
    }

    /// Signed change of a geometric parameter (bohr or degrees).
    static func parameterChange(_ d: Double, angle: Bool) -> String {
        angle ? String(format: "%+.4f°", d) : String(format: "%+.6f Å", d * Units.bohrToAngstrom)
    }

    /// The geometry of a calculation in one line: "R(O–H) = 0.9670 Å (1.8274 bohr), R(O–O) = …,
    /// angle O–O–H = 102.32°, dihedral H–O–O–H = 113.70°" (`plain`: "deg" instead of "°").
    static func moleculeGeometry(_ mol: PsiLabMoleculeInfo, plain: Bool = false) -> String {
        let deg = plain ? " deg" : "°"
        if mol.custom == true {
            // 9.0: a custom molecule is given by its Cartesian coordinates
            let n = mol.atoms.count
            return "\(plain ? (mol.formula ?? "") : formula(mol.formula ?? "")), \(n) atom\(n == 1 ? "" : "s"), Cartesian coordinates"
        }
        let choice = MoleculeChoice(rawValue: mol.name)
        var text = "\(choice?.bondLabel ?? "R") = " + lengthBoth(mol.R)
        if let roo = mol.ROO {
            text += ", R(O–O) = " + lengthBoth(roo)
        }
        if let a = mol.angle, let label = choice?.angleLabel {
            text += String(format: ", %@ = %.2f%@", label.replacingOccurrences(of: "Angle", with: "angle"), a, deg)
        }
        if let d = mol.dihedral {
            text += String(format: ", dihedral H–O–O–H = %.2f%@", d, deg)
        }
        return text
    }

    /// The parameters of a geometry as label/value rows (the molecule panels of the Optimisation
    /// and Scan tabs): H₂O₂ R(O–O), both R(O–H), both O–O–H angles and the dihedral angle; NH₃
    /// the three R(N–H), the three H–N–H angles and 360° − ΣH–N–H; H₂O both R(O–H) and the angle;
    /// diatomics R.
    static func geometryRows(_ g: PsiLabGeometry) -> [(String, String)] {
        let a = Units.bohrToAngstrom
        if let r1 = g.R1, let r2 = g.R2, let r3 = g.R3 {
            var rows = [("R(N–H)", String(format: "%.4f, %.4f, %.4f Å", r1 * a, r2 * a, r3 * a))]
            if let a1 = g.angle1, let a2 = g.angle2, let a3 = g.angle3 {
                rows.append(("H–N–H", String(format: "%.2f°, %.2f°, %.2f°", a1, a2, a3)))
            }
            if let p = g.pyramidal {
                rows.append(("360° − ΣH–N–H", String(format: "%.2f°", p)))
            }
            return rows
        }
        if let roo = g.ROO, let r1 = g.R1, let r2 = g.R2 {
            var rows = [("R(O–O)", String(format: "%.6f Å", roo * a)),
                        ("R(O–H)", String(format: "%.5f, %.5f Å", r1 * a, r2 * a))]
            if let a1 = g.angle1, let a2 = g.angle2 {
                rows.append(("O–O–H", String(format: "%.3f°, %.3f°", a1, a2)))
            }
            if let d = g.dihedral {
                rows.append(("H–O–O–H", String(format: "%.3f°", d)))
            }
            return rows
        }
        if let r1 = g.R1, let r2 = g.R2, let angle = g.angle {
            return [("R₁(O–H)", String(format: "%.6f Å", r1 * a)),
                    ("R₂(O–H)", String(format: "%.6f Å", r2 * a)),
                    ("Angle", String(format: "%.4f°", angle))]
        }
        if let r = g.R { return [("R", String(format: "%.6f Å", r * a))] }
        return []
    }

    /// The rows of `geometryRows` in one line.
    static func geometryLine(_ g: PsiLabGeometry) -> String {
        geometryRows(g).map { "\($0.0) = \($0.1)" }.joined(separator: "; ")
    }

    /// Point group with subscripts: "C2v" -> "C₂ᵥ", "D3h" -> "D₃ₕ", "Cs" -> "Cₛ".
    static func pointGroup(_ name: String) -> String {
        let subscripts: [Character: Character] = ["1": "₁", "2": "₂", "3": "₃", "4": "₄", "5": "₅", "6": "₆",
                                                  "7": "₇", "8": "₈", "h": "ₕ", "v": "ᵥ", "s": "ₛ", "i": "ᵢ"]
        var out = ""
        for (i, c) in name.enumerated() {
            out.append(i == 0 ? c : (subscripts[c] ?? c))
        }
        return out
    }

    /// The Hessian of a transition-state search: "CalcFC (1 computed), 1 negative eigenvalue".
    static func tsHessian(_ opt: PsiLabOptimization) -> String {
        var text = opt.tsHessian == "calcall" ? "CalcAll" : "CalcFC"
        text += " (\(opt.hessianEvaluations ?? 0) computed)"
        if let n = opt.negativeEigenvalues {
            text += ", \(n) negative eigenvalue" + (n == 1 ? "" : "s")
        }
        return text
    }

    /// A value of a scanned coordinate: "1.4556 Å" or "113.70°".
    static func scanValue(_ v: Double, angular: Bool) -> String {
        angular ? String(format: "%.2f°", v) : String(format: "%.4f Å", v)
    }

    /// Length given in bohr, shown as "0.7743 Å (1.4632 bohr)".
    static func lengthBoth(_ bohr: Double, decimals: Int = 4) -> String {
        let digits = Int32(decimals)  // "%.*f" takes a C int
        return String(format: "%.*f Å (%.*f bohr)", digits, bohr * Units.bohrToAngstrom, digits, bohr)
    }
}

/// 28.0 (review of 27.0, R-33): every physical constant of the app, CODATA 2018 as the backend
/// (backend/include/psilab/constants.h), in this one place; the CODATA 2022 value in parentheses where it differs.
nonisolated enum Units {
    /// 1 bohr in angstrom: a₀ = 0.529177210903 Å (2022: 0.529177210544; the app used it in 19.0–27.0).
    static let bohrToAngstrom = 0.529_177_210_903
    /// 1 E_h in cm⁻¹: E_h/(hc) = 219474.6313632 cm⁻¹.
    static let hartreeToCm = 219_474.631_363_2
    /// 1 E_h in eV: 27.211386245988 eV (2022: 27.211386245981).
    static let hartreeToEV = 27.211_386_245_988
    /// J/mol per hartree: E_h N_A = 4.3597447222071e-18 J × 6.02214076e23 /mol.
    static let joulePerMolPerHartree = 2_625_499.639_479_9
    /// J per thermochemical calorie (exact).
    static let joulePerCalorie = 4.184
    /// kcal/mol per hartree: 627.5094740631.
    static let kcalPerMolPerHartree = joulePerMolPerHartree / 4184
    /// m_u/m_e = 1/(5.48579909065e-4) = 1822.888486209.
    static let atomicMassUnitInElectronMasses = 1822.888_486_209
    /// m_p/m_e = 1836.15267343 (2022: 1836.152673426).
    static let protonElectronMassRatio = 1836.152_673_43
    /// The fine-structure constant α = 7.2973525693e-3 (2022: 7.2973525643e-3).
    static let fineStructure = 7.297_352_5693e-3
}
