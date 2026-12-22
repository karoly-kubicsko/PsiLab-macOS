//
//  HydrogenAtom.swift
//  PsiLab
//
//  ΨLab 25.0: the analytic solution of the Schrödinger equation of the hydrogen atom (atomic units,
//  fixed nucleus): the eigenfunctions ψ_nlm = R_nl(r) Y_l^m(ϑ, φ) for n ≤ 10 (complex, or the real
//  combinations p_x, p_y, p_z, d_xy, …), their exact closed forms, the energy levels
//  E_n = −1/(2n²) E_h and the spectral series. The numbers (R_nl, Y_l^m, the isosurfaces) come from
//  the backend (backend/src/hydrogen.cpp); this file names the functions and writes their formulas.
//  27.0: the hydrogen-like ions (He⁺, Li²⁺, …, Ar¹⁷⁺) with the nuclear charge Z: E_n = −Z²/(2n²) E_h,
//  ψ_nlm(Z; r) = Z^{3/2} ψ_nlm(1; Zr), their spectral series (×Z²) and closed forms.
//

import SwiftUI

/// One eigenfunction of the hydrogen atom.
nonisolated struct HydrogenOrbital: Hashable, Sendable, Identifiable {
    var n: Int
    var l: Int
    var m: Int
    /// the real combinations (m > 0: cos mφ, m < 0: sin |m|φ) instead of e^{imφ}
    var real: Bool
    /// 27.0: the nuclear charge (1: H; 2: He⁺; …)
    var Z: Int = 1

    var id: String { "\(n)-\(l)-\(m)-\(real)" + (Z == 1 ? "" : "-Z\(Z)") }

    static let maxN = 10
    static let letters = ["s", "p", "d", "f", "g", "h", "i", "k", "l", "m"]

    static func letter(_ l: Int) -> String { l < letters.count ? letters[l] : "[\(l)]" }

    /// All functions of a shell, by l and then m (real: m = 0, +1, −1, +2, −2, …; complex: −l … l).
    static func shell(_ n: Int, real: Bool, Z: Int = 1) -> [HydrogenOrbital] {
        var out: [HydrogenOrbital] = []
        for l in 0..<n {
            for m in mValues(l: l, real: real) { out.append(HydrogenOrbital(n: n, l: l, m: m, real: real, Z: Z)) }
        }
        return out
    }

    /// 29.0: the functions of a column of the shell overview from top to bottom: m = −l … +l (real
    /// functions: sin |m|φ above m = 0, cos mφ below it, so p_y, p_z, p_x).
    static func column(n: Int, l: Int, real: Bool, Z: Int = 1) -> [HydrogenOrbital] {
        (-l...l).map { HydrogenOrbital(n: n, l: l, m: $0, real: real, Z: Z) }
    }

    static func mValues(l: Int, real: Bool) -> [Int] {
        if !real { return Array(-l...l) }
        var out = [0]
        if l > 0 { for k in 1...l { out += [k, -k] } }
        return out
    }

    /// The Cartesian label of a real function (l ≤ 3), e.g. "x²−y²"; nil otherwise.
    var cartesian: String? {
        guard real else { return nil }
        switch (l, m) {
        case (1, 0): return "z"
        case (1, 1): return "x"
        case (1, -1): return "y"
        case (2, 0): return "z²"
        case (2, 1): return "xz"
        case (2, -1): return "yz"
        case (2, 2): return "x²−y²"
        case (2, -2): return "xy"
        case (3, 0): return "z³"
        case (3, 1): return "xz²"
        case (3, -1): return "yz²"
        case (3, 2): return "z(x²−y²)"
        case (3, -2): return "xyz"
        case (3, 3): return "x(x²−3y²)"
        case (3, -3): return "y(3x²−y²)"
        default: return nil
        }
    }

    /// The name with LaTeX subscripts, e.g. "2p_{x}", "3d_{-1}", "5g_{+2}", "1s".
    var latexName: String {
        let base = "\(n)" + HydrogenOrbital.letter(l)
        if l == 0 { return base }
        if let c = cartesian { return base + "_{\(c)}" }
        if m == 0 { return base + "_{0}" }
        return base + "_{" + (m > 0 ? "+" : "−") + "\(abs(m))}"
    }

    /// The name in plain text (menus, accessibility).
    var plainName: String { LaTeX.plain(latexName) }

    /// The φ dependence in words (pickers of the real functions without a Cartesian name).
    var phiDescription: String {
        if m == 0 { return "m = 0" }
        if real { return (m > 0 ? "cos " : "sin ") + (abs(m) == 1 ? "" : "\(abs(m))") + "φ" }
        return "m = \(m > 0 ? "+" : "−")\(abs(m))"
    }

    /// E_n = −Z²/(2n²) E_h
    var energy: Double { -0.5 * Double(Z * Z) / Double(n * n) }
    /// ⟨r⟩ = (3n² − l(l+1))/(2Z) bohr
    var meanRadius: Double { (3.0 * Double(n * n) - Double(l * (l + 1))) / (2 * Double(Z)) }
    var radialNodes: Int { n - l - 1 }
    var angularNodes: Int { l }
}

// MARK: - Exact closed forms

/// Rational numbers as products of prime powers (signed), so that the coefficients of R_nl and
/// P_l^|m| (single terms of factorials, binomials and powers of 2/n) are exact for every n ≤ 10.
private nonisolated struct PrimePower: Equatable {
    static let primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
    var sign = 1
    var e = [Int](repeating: 0, count: PrimePower.primes.count)

    init() {}

    init(_ k: Int) {
        precondition(k != 0)
        sign = k < 0 ? -1 : 1
        var v = abs(k)
        for (i, p) in PrimePower.primes.enumerated() {
            while v % p == 0 {
                v /= p
                e[i] += 1
            }
        }
        precondition(v == 1, "PrimePower: \(k) has a prime factor above 43")
    }

    static func factorial(_ k: Int) -> PrimePower {
        var out = PrimePower()
        if k >= 2 { for j in 2...k { out = out * PrimePower(j) } }
        return out
    }

    static func binomial(_ a: Int, _ b: Int) -> PrimePower { factorial(a) / (factorial(b) * factorial(a - b)) }

    static func * (x: PrimePower, y: PrimePower) -> PrimePower {
        var out = x
        out.sign *= y.sign
        for i in out.e.indices { out.e[i] += y.e[i] }
        return out
    }

    static func / (x: PrimePower, y: PrimePower) -> PrimePower {
        var out = x
        out.sign *= y.sign
        for i in out.e.indices { out.e[i] -= y.e[i] }
        return out
    }

    func power(_ k: Int) -> PrimePower {
        var out = self
        out.sign = k % 2 == 0 ? 1 : sign
        out.e = e.map { $0 * k }
        return out
    }

    /// the common factor of several numbers: the smallest exponent of every prime (positive)
    static func common(_ xs: [PrimePower]) -> PrimePower {
        var out = PrimePower()
        for i in out.e.indices { out.e[i] = xs.map { $0.e[i] }.min() ?? 0 }
        return out
    }

    /// the value if every exponent is ≥ 0 and it fits into Int64
    var integer: Int? {
        var v = 1
        for (i, p) in PrimePower.primes.enumerated() {
            guard e[i] >= 0 else { return nil }
            for _ in 0..<e[i] {
                let (r, overflow) = v.multipliedReportingOverflow(by: p)
                if overflow { return nil }
                v = r
            }
        }
        return sign * v
    }

    /// the part with positive exponents and the part with negative ones, as integers
    var split: (num: PrimePower, den: PrimePower) {
        var num = PrimePower(), den = PrimePower()
        for i in e.indices {
            if e[i] > 0 { num.e[i] = e[i] } else { den.e[i] = -e[i] }
        }
        num.sign = sign
        return (num, den)
    }
}

nonisolated enum HydrogenFormula {
    /// ψ_nlm in closed form as LaTeX, e.g.
    /// "\Psi_{310} = \frac{\sqrt{2}}{81\sqrt{\pi}}\,r(6 - r)\,e^{-r/3}\cos\vartheta". The prefactor is
    /// sqrt(rational/π) written as (a√b)/(c√(dπ)); the radial polynomial (the Laguerre polynomial in
    /// ρ = 2r/n times ρ^l) and the polynomial in cos ϑ (d^|m|P_l/dx^|m|) have integer coefficients
    /// without a common factor.
    static func latex(_ o: HydrogenOrbital) -> String {
        let n = o.n, l = o.l, am = abs(o.m), k = n - l - 1, alpha = 2 * l + 1
        // 27.0: 2Z/n for the hydrogen-like ions (R_nl in ρ = 2Zr/n, N_nl with (2Z/n)³)
        let twoOverN = PrimePower(2 * max(1, o.Z)) / PrimePower(n)
        // radial: Σ_j (−1)^j C(k+α, k−j)/j! (2/n)^{l+j} r^{l+j}
        var radial: [(PrimePower, Int)] = []
        for j in 0...k {
            var c = PrimePower.binomial(k + alpha, k - j) / PrimePower.factorial(j) * twoOverN.power(l + j)
            if j % 2 == 1 { c.sign = -c.sign }
            radial.append((c, j))
        }
        // angular: (1−x²)^{|m|/2} Σ_k 2^{−l} (−1)^k C(l,k) C(2l−2k,l) (l−2k)!/(l−2k−|m|)! x^{l−2k−|m|}
        var angular: [(PrimePower, Int)] = []
        for kk in 0...(l / 2) {
            let p = l - 2 * kk
            guard p >= am else { continue }
            var c = PrimePower.binomial(l, kk) * PrimePower.binomial(2 * l - 2 * kk, l) / PrimePower(2).power(l)
                * PrimePower.factorial(p) / PrimePower.factorial(p - am)
            if kk % 2 == 1 { c.sign = -c.sign }
            angular.append((c, p - am))
        }
        // the square of the normalisation without π:
        // N_r² (2l+1)/4 (l−|m|)!/(l+|m|)! (×2 for the real functions with m ≠ 0)
        var q = twoOverN.power(3) * PrimePower.factorial(n - l - 1) / (PrimePower(2) * PrimePower(n) * PrimePower.factorial(n + l))
        q = q * PrimePower(2 * l + 1) * PrimePower.factorial(l - am) / (PrimePower(4) * PrimePower.factorial(l + am))
        if o.real && o.m != 0 { q = q * PrimePower(2) }
        let gr = PrimePower.common(radial.map(\.0))
        let ga = PrimePower.common(angular.map(\.0))
        let angularSign = angular.first?.0.sign ?? 1
        let square = q * gr.power(2) * ga.power(2)
        // sqrt(square/π) = (outside) · sqrt(inside): exponent e = 2·o + r with r ∈ {−1, 0, 1}
        var outside = PrimePower(), inside = PrimePower()
        for i in square.e.indices {
            let e = square.e[i]
            let half = e >= 0 ? e / 2 : -((-e) / 2)
            outside.e[i] = half
            inside.e[i] = e - 2 * half
        }
        let (on, od) = outside.split
        let (inNum, inDen) = inside.split
        let radialInts = radial.map { (($0.0 / gr).integer, $0.1) }
        let angularInts = angular.map { (($0.0 / ga).integer.map { $0 * angularSign }, $0.1) }
        guard let oNum = on.integer, let oDen = od.integer, let iNum = inNum.integer, let iDen = inDen.integer,
              radialInts.allSatisfy({ $0.0 != nil }), angularInts.allSatisfy({ $0.0 != nil }) else {
            return "\\Psi_{\(n)\(l)\(o.m)} = N\\,R_{\(n)\(l)}(r)\\,Y_{\(l)}^{\(o.m)}(\\vartheta,\\varphi)"
        }

        // the prefactor (a√b)/(c√(dπ))
        var numerator = oNum == 1 && iNum != 1 ? "" : "\(oNum)"
        if iNum != 1 { numerator += "\\sqrt{\(iNum)}" }
        var denominator = oDen == 1 ? "" : "\(oDen)"
        denominator += iDen == 1 ? "\\sqrt{\\pi}" : "\\sqrt{\(iDen)\\pi}"
        // 26.0: commas between the quantum numbers when one has two digits (Ψ_{10,9,+9}, not Ψ_{109+9})
        let index = n >= 10 ? "\(n),\(l),\(subscriptM(o))" : "\(n)\(l)\(subscriptM(o))"
        var s = "\\Psi_{\(index)} = " + (angularSign < 0 ? "-" : "")
        // 29.0: thin spaces between the factors; TeX's own spacing around \sin and \cos
        s += "\\frac{\(numerator)}{\(denominator)}"
        // r^l (polynomial)
        if l >= 1 { s += "\\," + (l == 1 ? "r" : "r^{\(l)}") }
        let rTerms = radialInts.map { ($0.0!, $0.1) }
        if rTerms.count > 1 {
            s += (l == 0 ? "\\," : "") + "(" + polynomial(rTerms, variable: "r", increasing: true) + ")"
        }
        s += "\\,e^{" + exponent(Z: max(1, o.Z), n: n) + "}"
        // sin^|m| ϑ (polynomial in cos ϑ)
        if am == 1 { s += "\\sin\\vartheta" } else if am > 1 { s += "\\sin^{\(am)}\\vartheta" }
        let aTerms = angularInts.map { ($0.0!, $0.1) }
        if aTerms.count > 1 {
            s += "\\,(" + polynomial(aTerms, variable: "\\cos\\vartheta", increasing: false) + ")"
        } else if let t = aTerms.first, t.1 > 0 {
            s += t.1 == 1 ? "\\cos\\vartheta" : "\\cos^{\(t.1)}\\vartheta"
        }
        // φ
        if o.m != 0 {
            let k = abs(o.m) == 1 ? "" : "\(abs(o.m))"
            if o.real {
                s += (o.m > 0 ? "\\cos" : "\\sin") + (k.isEmpty ? "" : " " + k) + "\\varphi"
            } else {
                s += "\\,e^{" + (o.m < 0 ? "-" : "") + "\(k)\\mathrm{i}\\varphi}"
            }
        }
        return s
    }

    /// −Zr/n in lowest terms: "-r", "-r/3", "-2r", "-3r/2"
    private static func exponent(Z: Int, n: Int) -> String {
        var a = Z, b = n
        while b != 0 { (a, b) = (b, a % b) }
        let num = Z / a, den = n / a
        return "-" + (num == 1 ? "" : "\(num)") + "r" + (den == 1 ? "" : "/\(den)")
    }

    private static func subscriptM(_ o: HydrogenOrbital) -> String {
        if o.m == 0 { return "0" }
        if !o.real { return o.m > 0 ? "+\(o.m)" : "-\(-o.m)" }
        return o.m > 0 ? "+\(o.m)" : "-\(-o.m)"
    }

    /// "27 - 18r + 2r^{2}" (increasing powers) or "3\cos^2 - 1" (decreasing)
    private static func polynomial(_ terms: [(Int, Int)], variable: String, increasing: Bool) -> String {
        let sorted = terms.sorted { increasing ? $0.1 < $1.1 : $0.1 > $1.1 }
        var s = ""
        for (idx, (c, p)) in sorted.enumerated() {
            let magnitude = abs(c)
            if idx == 0 {
                if c < 0 { s += "-" }
            } else {
                s += c < 0 ? " - " : " + "
            }
            if p == 0 {
                s += "\(magnitude)"
            } else {
                if magnitude != 1 { s += "\(magnitude)" }
                if variable.hasPrefix("\\cos") {
                    s += p == 1 ? variable : "\\cos^{\(p)}\\vartheta"
                } else {
                    s += p == 1 ? variable : "\(variable)^{\(p)}"
                }
            }
        }
        return s
    }
}

// MARK: - Nodes and maximum of a radial function

/// 29.0: the nodes of R(r) and the highest maximum of the radial density r²R², searched on the plotted points
/// and then between them: every step samples the interval that is left at 41 points and keeps the two around
/// the node or the maximum (four steps: 1/160 000 of the distance of two plotted points).
nonisolated struct RadialFeatures: Equatable {
    var nodes: [Double] = []
    var maximum = 0.0

    /// `r`, `R`: the plotted points (increasing r); `radial`: R at other radii (empty: the search stops there)
    init(r: [Double], R: [Double], radial: ([Double]) -> [Double]) {
        guard r.count == R.count, r.count > 2 else { return }
        func changesSign(_ a: Double, _ b: Double) -> Bool { a != 0 && (b == 0 || (a < 0) != (b < 0)) }
        func sample(_ low: Double, _ high: Double) -> (r: [Double], R: [Double])? {
            let x = (0...40).map { low + (high - low) * Double($0) / 40 }
            let y = radial(x)
            return y.count == x.count ? (x, y) : nil
        }
        for k in 2..<r.count where changesSign(R[k - 1], R[k]) {
            var a = (r: r[k - 1], R: R[k - 1]), b = (r: r[k], R: R[k])
            for _ in 0..<4 {
                guard let s = sample(a.r, b.r),
                      let j = (1...40).first(where: { changesSign(s.R[$0 - 1], s.R[$0]) }) else { break }
                a = (s.r[j - 1], s.R[j - 1])
                b = (s.r[j], s.R[j])
            }
            nodes.append(a.r + (b.r - a.r) * a.R / (a.R - b.R))
        }
        // the index of the largest r|R|
        func highest(_ x: [Double], _ y: [Double]) -> Int {
            var best = 0
            var value = 0.0
            for k in x.indices {
                let p = abs(x[k] * y[k])
                if p > value { (best, value) = (k, p) }
            }
            return best
        }
        var best = highest(r, R)
        maximum = r[best]
        var low = r[max(best - 1, 0)], high = r[min(best + 1, r.count - 1)]
        for _ in 0..<4 {
            guard let s = sample(low, high) else { break }
            best = highest(s.r, s.R)
            maximum = s.r[best]
            low = s.r[max(best - 1, 0)]
            high = s.r[min(best + 1, 40)]
        }
    }
}

// MARK: - Spectrum

/// The spectral series of hydrogen: transitions n₂ → n₁ (emission) with ΔE = (1/n₁² − 1/n₂²)/2 E_h;
/// 27.0: of the hydrogen-like ions, ΔE = Z²(1/n₁² − 1/n₂²)/2 E_h (the wavelengths divided by Z²).
nonisolated enum HydrogenSpectrum {
    struct Series: Identifiable, Hashable {
        var n1: Int
        var name: String
        var region: String
        var id: Int { n1 }
    }

    static let series: [Series] = [
        Series(n1: 1, name: "Lyman", region: "ultraviolet"),
        Series(n1: 2, name: "Balmer", region: "visible / near UV"),
        Series(n1: 3, name: "Paschen", region: "near infrared"),
        Series(n1: 4, name: "Brackett", region: "infrared"),
        Series(n1: 5, name: "Pfund", region: "infrared"),
        Series(n1: 6, name: "Humphreys", region: "infrared"),
    ]

    /// 27.0: the series of an ion of nuclear charge Z, named by the lower level (He⁺: n₁ = 3 Fowler's
    /// series, n₁ = 4 the Pickering series, whose every other line lies near a Balmer line of H).
    static func seriesFor(Z: Int) -> [Series] {
        if Z <= 1 { return series }
        return (1...6).map { n1 in
            var name = "n₁ = \(n1)"
            if Z == 2 && n1 == 3 { name = "Fowler" }
            if Z == 2 && n1 == 4 { name = "Pickering" }
            return Series(n1: n1, name: name, region: "")
        }
    }

    /// 1 E_h in cm⁻¹ and in eV (Units)
    static let hartreeToCm = Units.hartreeToCm
    static let hartreeToEV = Units.hartreeToEV
    /// m_p / m_e (Units): the reduced mass μ = m_e m_p/(m_e + m_p) scales every level by μ/m_e
    static let protonElectronMassRatio = Units.protonElectronMassRatio
    static var reducedMassFactor: Double { protonElectronMassRatio / (protonElectronMassRatio + 1) }

    struct Line: Identifiable, Hashable {
        var n1: Int
        var n2: Int
        var deltaE: Double        // E_h
        var id: String { "\(n1)-\(n2)" }
        var wavenumber: Double { deltaE * HydrogenSpectrum.hartreeToCm }
        var electronVolts: Double { deltaE * HydrogenSpectrum.hartreeToEV }
        var wavelengthNm: Double { 1e7 / wavenumber }
        /// Hα, Hβ, … (Balmer), Lyman α, β, … names of the first lines
        var greek: String {
            let letters = ["α", "β", "γ", "δ", "ε", "ζ", "η", "θ", "ι", "κ"]
            let k = n2 - n1 - 1
            return k < letters.count ? letters[k] : "\(n2)"
        }
    }

    /// The lines n₂ → n₁ for n₂ = n₁+1 … maxN, and the series limit (n₂ = ∞, id "n1-inf" not included).
    /// 27.0: Z the nuclear charge (×Z²; the reduced mass with the nucleus of the ion).
    static func lines(n1: Int, maxN: Int, reducedMass: Bool, Z: Int = 1) -> [Line] {
        guard maxN > n1 else { return [] }
        let f = (reducedMass ? massFactor(Z: Z) : 1) * Double(Z * Z)
        return ((n1 + 1)...maxN).map { n2 in
            Line(n1: n1, n2: n2, deltaE: f * 0.5 * (1 / Double(n1 * n1) - 1 / Double(n2 * n2)))
        }
    }

    static func limit(n1: Int, reducedMass: Bool, Z: Int = 1) -> Double {
        (reducedMass ? massFactor(Z: Z) : 1) * Double(Z * Z) * 0.5 / Double(n1 * n1)
    }

    /// μ/mₑ of the nucleus of charge Z (Z = 1: the proton, as in 25.0)
    static func massFactor(Z: Int) -> Double { Z <= 1 ? reducedMassFactor : IonData.reducedMassFactor(Z: Z) }

    /// The colour of light of a wavelength (nm) in the visible range (380 – 750 nm), else nil.
    static func visibleColor(_ nm: Double) -> Color? {
        guard nm >= 380, nm <= 750 else { return nil }
        var r = 0.0, g = 0.0, b = 0.0
        switch nm {
        case ..<440: r = -(nm - 440) / 60; b = 1
        case ..<490: g = (nm - 440) / 50; b = 1
        case ..<510: g = 1; b = -(nm - 510) / 20
        case ..<580: r = (nm - 510) / 70; g = 1
        case ..<645: r = 1; g = -(nm - 645) / 65
        default: r = 1
        }
        // dimmer at the edges of the visible range
        let edge = nm < 420 ? 0.35 + 0.65 * (nm - 380) / 40 : (nm > 700 ? 0.35 + 0.65 * (750 - nm) / 50 : 1)
        return Color(red: r * edge, green: g * edge, blue: b * edge)
    }
}
