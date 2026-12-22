//
//  MathLayout.swift
//  PsiLab
//
//  ΨLab 29.0: the typesetting of the displayed equations, after TeX (The TeXbook, appendix G) with
//  the parameters of the OpenType MATH table of the font (Latin Modern Math). LaTeX source is parsed
//  into a tree (MathNode); MathTypesetter turns the tree into a box: glyphs of the font and rules
//  (fraction bars, the bar of a root) at positions computed from the real extents of the glyphs.
//  Before 29.0 (MathView of 25.0–28.0) SwiftUI Text lines were stacked with a guess of the empty band
//  above their letters: the bar of a root touched digits, brackets and numerators.
//
//  Supported: \frac, \sqrt, ^ and _, \left( … \right), \sum and \int, \hat, \bar, \tilde, \vec,
//  Greek letters (upright: \upsigma, \uppi, …), \partial, \hbar, \sin … \log, \mathrm, \text, \mathbf, relations and binary
//  operators with TeX's spacing (a sign as in −l or ±1 is set without space), \, \; \! \quad \qquad.
//  An unknown command is shown as written (MathNode.unknown; a unit test keeps the app free of them).
//
//  Only Foundation is used here: MathView.swift supplies the glyph metrics (CoreText) and draws.
//

import Foundation

// MARK: - The tree

/// TeX's classes of atoms; they decide the space between neighbours.
nonisolated enum MathClass: Int, Sendable {
    case ord, op, bin, rel, open, close, punct, inner
}

nonisolated indirect enum MathNode: Equatable, Sendable {
    case symbol(String, MathClass)                 // the characters to draw (letters already math italic)
    case function(String)                          // \sin: upright, with the spacing of an operator
    case bigOperator(String, limits: Bool)         // \sum (limits below and above), \int (beside)
    case row([MathNode])                           // {…}
    case space(Double)                             // in em
    case fraction(MathNode, MathNode)
    case root(MathNode)
    case script(MathNode, sub: MathNode?, sup: MathNode?)
    case delimited(String, String, MathNode)       // \left( … \right)
    case accent(MathNode, String)                  // the base and the combining mark above it
    case unknown(String)                           // "\foo" as written

    /// Every unknown command of the tree ("\foo"); empty for a source the parser supports.
    var unknownCommands: [String] {
        switch self {
        case .unknown(let s): return [s]
        case .row(let items): return items.flatMap(\.unknownCommands)
        case .fraction(let a, let b): return a.unknownCommands + b.unknownCommands
        case .root(let a), .delimited(_, _, let a), .accent(let a, _): return a.unknownCommands
        case .script(let base, let sub, let sup):
            return base.unknownCommands + (sub?.unknownCommands ?? []) + (sup?.unknownCommands ?? [])
        default: return []
        }
    }

    /// One line of plain text (VoiceOver; the serif fallback when the font is missing).
    var plain: String {
        switch self {
        case .symbol(let s, let c):
            switch c {
            case .bin, .rel: return " " + s + " "
            case .punct: return s + " "
            default: return MathLaTeX.unstyled(s)
            }
        case .function(let s): return s + " "
        case .bigOperator(let s, _): return s
        case .row(let items): return items.map(\.plain).joined()
        case .space(let em): return em >= 1 ? "   " : (em > 0.1 ? " " : "")
        case .fraction(let a, let b): return "(" + a.plain + ")/(" + b.plain + ")"
        case .root(let a): return "√(" + a.plain + ")"
        case .script(let base, let sub, let sup):
            return base.plain + (sub.map { "_{" + $0.plain + "}" } ?? "") + (sup.map { "^{" + $0.plain + "}" } ?? "")
        case .delimited(let o, let c, let a): return o + a.plain + c
        case .accent(let a, let mark): return a.plain + mark
        case .unknown(let s): return s
        }
    }
}

// MARK: - Parser

nonisolated enum MathLaTeX {
    private static let greek: [String: String] = [
        "alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "epsilon": "ϵ", "varepsilon": "ε", "zeta": "ζ",
        "eta": "η", "theta": "θ", "vartheta": "ϑ", "iota": "ι", "kappa": "κ", "lambda": "λ", "mu": "μ", "nu": "ν",
        "xi": "ξ", "pi": "π", "rho": "ρ", "varrho": "ϱ", "sigma": "σ", "tau": "τ", "upsilon": "υ", "phi": "ϕ",
        "varphi": "φ", "chi": "χ", "psi": "ψ", "omega": "ω",
    ]
    /// Upright Greek letters, with the names of LaTeX's upgreek package: the symbols σ, π, δ, φ, γ of
    /// molecular orbitals (1sσ_g). \upphi has the form of \varphi, the φ of every equation.
    private static let uprightGreek: [String: String] = [
        "upsigma": "σ", "uppi": "π", "updelta": "δ", "upphi": "φ", "upgamma": "γ",
    ]
    private static let upperGreek: [String: String] = [
        "Gamma": "Γ", "Delta": "Δ", "Theta": "Θ", "Lambda": "Λ", "Xi": "Ξ", "Pi": "Π", "Sigma": "Σ", "Phi": "Φ",
        "Psi": "Ψ", "Omega": "Ω",
    ]
    private static let symbols: [String: (String, MathClass)] = [
        "nabla": ("∇", .ord), "infty": ("∞", .ord), "ell": ("ℓ", .ord), "circ": ("°", .ord), "AA": ("Å", .ord),
        "triangle": ("△", .ord), "prime": ("′", .ord),
        "cdot": ("⋅", .bin), "times": ("×", .bin), "pm": ("±", .bin), "mp": ("∓", .bin),
        "ldots": ("…", .inner), "dots": ("…", .inner), "cdots": ("⋯", .inner),
        "le": ("≤", .rel), "leq": ("≤", .rel), "ge": ("≥", .rel), "geq": ("≥", .rel), "to": ("→", .rel),
        "rightarrow": ("→", .rel), "Rightarrow": ("⇒", .rel), "approx": ("≈", .rel), "neq": ("≠", .rel),
        "equiv": ("≡", .rel), "in": ("∈", .rel), "propto": ("∝", .rel), "sim": ("∼", .rel),
        "langle": ("⟨", .open), "rangle": ("⟩", .close),
    ]
    private static let functions: Set<String> = ["sin", "cos", "tan", "exp", "ln", "log"]
    private static let accents: [String: String] = ["hat": "\u{302}", "bar": "\u{304}", "tilde": "\u{303}", "vec": "\u{20D7}"]

    static func parse(_ source: String) -> MathNode {
        var p = Parser(chars: Array(source))
        return .row(p.sequence(until: nil))
    }

    /// The parts of an equation between the \qquad of its top level: a narrow window sets them on
    /// lines of their own.
    static func segments(_ source: String) -> [MathNode] {
        guard case .row(let items) = parse(source) else { return [] }
        return items.split(whereSeparator: { $0 == .space(2) }).map { .row(Array($0)) }
    }

    /// Latin and Greek letters and ∂ as Unicode Mathematical Italic (𝑟, 𝜓, 𝜗, 𝜕: LaTeX's math
    /// italic); other characters (ℏ, digits) unchanged.
    static func italic(_ text: String) -> String {
        map(text) { v in
            switch v {
            case 0x68: return 0x210E                                 // h: the Planck constant ℎ
            case 0x41...0x5A: return 0x1D434 + (v - 0x41)            // A–Z
            case 0x61...0x7A: return 0x1D44E + (v - 0x61)            // a–z
            case 0x3B1...0x3C9: return 0x1D6FC + (v - 0x3B1)         // α–ω
            case 0x2202: return 0x1D715                              // ∂ (29.0; the upright ∂ before)
            case 0x3F5: return 0x1D716                               // ϵ
            case 0x3D1: return 0x1D717                               // ϑ
            case 0x3D5: return 0x1D719                               // ϕ
            case 0x3F1: return 0x1D71A                               // ϱ
            case 0x3D6: return 0x1D71B                               // ϖ
            default: return nil
            }
        }
    }

    /// Latin letters and digits as Mathematical Bold: \mathbf{r} → 𝐫
    static func bold(_ text: String) -> String {
        map(text) { v in
            switch v {
            case 0x41...0x5A: return 0x1D400 + (v - 0x41)
            case 0x61...0x7A: return 0x1D41A + (v - 0x61)
            case 0x30...0x39: return 0x1D7CE + (v - 0x30)
            default: return nil
            }
        }
    }

    /// Mathematical Italic and Bold letters back to ordinary letters (plain text).
    static func unstyled(_ text: String) -> String {
        map(text) { v in
            switch v {
            case 0x210E: return 0x68
            case 0x1D400...0x1D419: return 0x41 + (v - 0x1D400)
            case 0x1D41A...0x1D433: return 0x61 + (v - 0x1D41A)
            case 0x1D434...0x1D44D: return 0x41 + (v - 0x1D434)
            case 0x1D44E...0x1D467: return 0x61 + (v - 0x1D44E)
            case 0x1D6FC...0x1D714: return 0x3B1 + (v - 0x1D6FC)
            case 0x1D715: return 0x2202
            case 0x1D716: return 0x3F5
            case 0x1D717: return 0x3D1
            case 0x1D719: return 0x3D5
            case 0x1D71A: return 0x3F1
            case 0x1D71B: return 0x3D6
            case 0x1D7CE...0x1D7D7: return 0x30 + (v - 0x1D7CE)
            default: return nil
            }
        }
    }

    private static func map(_ text: String, _ f: (UInt32) -> UInt32?) -> String {
        var out = String.UnicodeScalarView()
        for u in text.unicodeScalars {
            out.append(f(u.value).flatMap { Unicode.Scalar($0) } ?? u)
        }
        return String(out)
    }

    private struct Parser {
        let chars: [Character]
        var i = 0

        init(chars: [Character]) { self.chars = chars }

        /// The atoms up to `end` (the "}" of a group), a \right or the end of the source.
        mutating func sequence(until end: Character?) -> [MathNode] {
            var out: [MathNode] = []
            while true {
                skipSpaces()
                guard i < chars.count else { break }
                let c = chars[i]
                if let end, c == end {
                    i += 1
                    break
                }
                if c == "\\" && peekCommand() == "right" { break }
                if c == "^" || c == "_" {
                    i += 1
                    let script = atom() ?? .row([])
                    attach(script, superscript: c == "^", to: &out)
                } else if c == "'" {
                    i += 1
                    attach(.symbol("′", .ord), superscript: true, to: &out)
                } else if let a = atom() {
                    out.append(a)
                }
            }
            return out
        }

        func attach(_ script: MathNode, superscript: Bool, to out: inout [MathNode]) {
            let base = out.popLast() ?? .row([])
            if case .script(let b, let sub, nil) = base, superscript {
                out.append(.script(b, sub: sub, sup: script))
            } else if case .script(let b, nil, let sup) = base, !superscript {
                out.append(.script(b, sub: script, sup: sup))
            } else {
                out.append(superscript ? .script(base, sub: nil, sup: script) : .script(base, sub: script, sup: nil))
            }
        }

        func peekCommand() -> String {
            var j = i + 1
            var name = ""
            while j < chars.count, isLetter(chars[j]) {
                name.append(chars[j])
                j += 1
            }
            return name
        }

        mutating func command() -> String {
            i += 1   // the backslash
            guard i < chars.count else { return "" }
            if !isLetter(chars[i]) {
                i += 1
                return String(chars[i - 1])
            }
            var name = ""
            while i < chars.count, isLetter(chars[i]) {
                name.append(chars[i])
                i += 1
            }
            return name
        }

        /// letters of a command name: ASCII, as in TeX
        func isLetter(_ c: Character) -> Bool { c.isASCII && c.isLetter }

        /// the raw text of a group {…} (for \mathrm and \text)
        mutating func rawGroup() -> String {
            skipSpaces()
            guard i < chars.count, chars[i] == "{" else {
                guard i < chars.count else { return "" }
                i += 1
                return String(chars[i - 1])
            }
            i += 1
            var depth = 1, s = ""
            while i < chars.count {
                let c = chars[i]
                i += 1
                if c == "{" { depth += 1 } else if c == "}" {
                    depth -= 1
                    if depth == 0 { break }
                }
                s.append(c)
            }
            return s
        }

        mutating func skipSpaces() {
            while i < chars.count, chars[i] == " " || chars[i] == "\n" { i += 1 }
        }

        mutating func delimiter() -> String {
            skipSpaces()
            guard i < chars.count else { return "" }
            if chars[i] == "\\" {
                let name = command()
                switch name {
                case "langle": return "⟨"
                case "rangle": return "⟩"
                default: return name   // \{ \}
                }
            }
            i += 1
            return chars[i - 1] == "." ? "" : String(chars[i - 1])
        }

        mutating func atom() -> MathNode? {
            skipSpaces()
            guard i < chars.count else { return nil }
            let c = chars[i]
            if c == "{" {
                i += 1
                return .row(sequence(until: "}"))
            }
            if c == "\\" { return commandAtom() }
            i += 1
            if c.isNumber || c == "." {
                var s = String(c)
                while i < chars.count, chars[i].isNumber || chars[i] == "." {
                    s.append(chars[i])
                    i += 1
                }
                return .symbol(s, .ord)
            }
            switch c {
            case "-", "−": return .symbol("−", .bin)
            case "+": return .symbol("+", .bin)
            case "=", "<", ">", ":": return .symbol(String(c), .rel)
            case ",", ";": return .symbol(String(c), .punct)
            case "(", "[": return .symbol(String(c), .open)
            case ")", "]", "!": return .symbol(String(c), .close)
            case "~": return .space(1.0 / 3)
            case "∂": return .symbol(MathLaTeX.italic("∂"), .ord)
            default: return .symbol(c.isLetter ? MathLaTeX.italic(String(c)) : String(c), .ord)
            }
        }

        mutating func commandAtom() -> MathNode? {
            let name = command()
            switch name {
            case "frac":
                let a = atom() ?? .row([])
                return .fraction(a, atom() ?? .row([]))
            case "sqrt":
                return .root(atom() ?? .row([]))
            case "left":
                let open = delimiter()
                let content = sequence(until: nil)
                var close = ""
                if i < chars.count, chars[i] == "\\", peekCommand() == "right" {
                    _ = command()
                    close = delimiter()
                }
                return .delimited(open, close, .row(content))
            case "sum": return .bigOperator("∑", limits: true)
            case "int": return .bigOperator("∫", limits: false)
            case "mathrm", "text", "textrm": return .symbol(rawGroup(), .ord)
            case "operatorname": return .function(rawGroup())
            case "mathbf", "boldsymbol", "bm": return .symbol(MathLaTeX.bold(rawGroup()), .ord)
            case "partial": return .symbol(MathLaTeX.italic("∂"), .ord)
            case "hbar": return .symbol("ℏ", .ord)
            case ",": return .space(3.0 / 18)
            case ":", ">": return .space(4.0 / 18)
            case ";": return .space(5.0 / 18)
            case "!": return .space(-3.0 / 18)
            case " ": return .space(1.0 / 3)
            case "quad": return .space(1)
            case "qquad": return .space(2)
            case "{": return .symbol(name, .open)
            case "}": return .symbol(name, .close)
            case "_", "%", "$", "&", "#": return .symbol(name, .ord)
            default:
                if let mark = MathLaTeX.accents[name] { return .accent(atom() ?? .row([]), mark) }
                if let g = MathLaTeX.greek[name] { return .symbol(MathLaTeX.italic(g), .ord) }
                if let g = MathLaTeX.upperGreek[name] ?? MathLaTeX.uprightGreek[name] { return .symbol(g, .ord) }
                if let (s, c) = MathLaTeX.symbols[name] { return .symbol(s, c) }
                if MathLaTeX.functions.contains(name) { return .function(name) }
                return .unknown("\\" + name)
            }
        }
    }
}

// MARK: - The font

/// The metrics of the font that the typesetter needs, in em. MathView.swift: CoreText.
nonisolated protocol MathGlyphSource: Sendable {
    /// the MATH table of the font file
    var mathTable: [UInt8] { get }
    var unitsPerEm: Double { get }
    func glyph(_ character: Unicode.Scalar) -> UInt16?
    func advance(_ glyph: UInt16) -> Double
    /// the extents of the outline (y upwards from the baseline)
    func bounds(_ glyph: UInt16) -> (minX: Double, minY: Double, maxX: Double, maxY: Double)
}

/// The OpenType MATH table: TeX's font parameters, italic corrections, the attachment points of
/// accents, and the larger forms of brackets, the radical sign and ∑. Lengths in em.
nonisolated struct MathTable: Sendable {
    /// The constants used (OpenType names); the values of Latin Modern Math in brackets.
    struct Constants {
        var scriptScale = 0.7                 // ScriptPercentScaleDown (70 %)
        var scriptScriptScale = 0.5           // ScriptScriptPercentScaleDown (50 %)
        var displayOperatorMinHeight = 1.3
        var axisHeight = 0.25                 // the line of the fraction bars
        var accentBaseHeight = 0.45
        var subscriptShiftDown = 0.247
        var subscriptTopMax = 0.344
        var subscriptBaselineDropMin = 0.2
        var superscriptShiftUp = 0.363
        var superscriptShiftUpCramped = 0.289
        var superscriptBottomMin = 0.108
        var superscriptBaselineDropMax = 0.25
        var subSuperscriptGapMin = 0.16
        var superscriptBottomMaxWithSubscript = 0.344
        var spaceAfterScript = 0.056
        var upperLimitGapMin = 0.2
        var upperLimitBaselineRiseMin = 0.111
        var lowerLimitGapMin = 0.167
        var lowerLimitBaselineDropMin = 0.6
        var numeratorShiftUp = 0.394
        var numeratorDisplayShiftUp = 0.677
        var denominatorShiftDown = 0.345
        var denominatorDisplayShiftDown = 0.686
        var numeratorGapMin = 0.04
        var numeratorDisplayGapMin = 0.12
        var fractionRule = 0.04
        var denominatorGapMin = 0.04
        var denominatorDisplayGapMin = 0.12
        var radicalGap = 0.05                 // between the content of a root and its bar …
        var radicalDisplayGap = 0.148         // … in display style
        var radicalRule = 0.04
        var radicalExtraAscender = 0.04       // empty space above the bar
    }

    struct Part {
        var glyph: UInt16
        var startConnector: Double
        var endConnector: Double
        var fullAdvance: Double
        var isExtender: Bool
    }

    struct Construction {
        var variants: [(glyph: UInt16, advance: Double)]
        var parts: [Part]
    }

    private(set) var constants = Constants()
    private(set) var italicCorrection: [UInt16: Double] = [:]
    private(set) var topAccent: [UInt16: Double] = [:]
    private(set) var vertical: [UInt16: Construction] = [:]
    private(set) var minConnectorOverlap = 0.02

    /// nil if the data is not a MATH table
    init?(_ data: [UInt8], unitsPerEm: Double) {
        let reader = Reader(data: data, em: unitsPerEm)
        guard data.count >= 10, reader.u16(0) == 1 else { return nil }
        readConstants(reader, at: reader.u16(4))
        let info = reader.u16(6)
        if reader.u16(info) != 0 { italicCorrection = reader.values(at: info + reader.u16(info)) }
        if reader.u16(info + 2) != 0 { topAccent = reader.values(at: info + reader.u16(info + 2)) }
        readVariants(reader, at: reader.u16(8))
    }

    private mutating func readConstants(_ r: Reader, at o: Int) {
        // two percentages, two heights, then 51 MathValueRecords (value, device offset), one percentage
        func value(_ k: Int) -> Double { r.em(r.i16(o + 8 + 4 * k)) }
        constants.scriptScale = Double(r.i16(o)) / 100
        constants.scriptScriptScale = Double(r.i16(o + 2)) / 100
        constants.displayOperatorMinHeight = r.em(r.u16(o + 6))
        constants.axisHeight = value(1)
        constants.accentBaseHeight = value(2)
        constants.subscriptShiftDown = value(4)
        constants.subscriptTopMax = value(5)
        constants.subscriptBaselineDropMin = value(6)
        constants.superscriptShiftUp = value(7)
        constants.superscriptShiftUpCramped = value(8)
        constants.superscriptBottomMin = value(9)
        constants.superscriptBaselineDropMax = value(10)
        constants.subSuperscriptGapMin = value(11)
        constants.superscriptBottomMaxWithSubscript = value(12)
        constants.spaceAfterScript = value(13)
        constants.upperLimitGapMin = value(14)
        constants.upperLimitBaselineRiseMin = value(15)
        constants.lowerLimitGapMin = value(16)
        constants.lowerLimitBaselineDropMin = value(17)
        constants.numeratorShiftUp = value(28)
        constants.numeratorDisplayShiftUp = value(29)
        constants.denominatorShiftDown = value(30)
        constants.denominatorDisplayShiftDown = value(31)
        constants.numeratorGapMin = value(32)
        constants.numeratorDisplayGapMin = value(33)
        constants.fractionRule = value(34)
        constants.denominatorGapMin = value(35)
        constants.denominatorDisplayGapMin = value(36)
        constants.radicalGap = value(45)
        constants.radicalDisplayGap = value(46)
        constants.radicalRule = value(47)
        constants.radicalExtraAscender = value(48)
    }

    private mutating func readVariants(_ r: Reader, at o: Int) {
        minConnectorOverlap = r.em(r.u16(o))
        let glyphs = r.coverage(at: o + r.u16(o + 2))
        for k in 0..<min(r.u16(o + 6), glyphs.count) {
            let c = o + r.u16(o + 10 + 2 * k)
            var construction = Construction(variants: [], parts: [])
            for v in 0..<r.u16(c + 2) {
                construction.variants.append((UInt16(r.u16(c + 4 + 4 * v)), r.em(r.u16(c + 6 + 4 * v))))
            }
            if r.u16(c) != 0 {
                let a = c + r.u16(c)
                for p in 0..<r.u16(a + 4) {
                    let q = a + 6 + 10 * p
                    construction.parts.append(Part(glyph: UInt16(r.u16(q)), startConnector: r.em(r.u16(q + 2)),
                                                   endConnector: r.em(r.u16(q + 4)), fullAdvance: r.em(r.u16(q + 6)),
                                                   isExtender: r.u16(q + 8) & 1 != 0))
                }
            }
            vertical[glyphs[k]] = construction
        }
    }

    /// Big-endian numbers; 0 beyond the end of the data.
    private struct Reader {
        let data: [UInt8]
        let em: Double

        func u16(_ o: Int) -> Int { o >= 0 && o + 1 < data.count ? Int(data[o]) << 8 | Int(data[o + 1]) : 0 }
        func i16(_ o: Int) -> Int { Int(Int16(truncatingIfNeeded: u16(o))) }
        func em(_ v: Int) -> Double { Double(v) / em }

        func coverage(at o: Int) -> [UInt16] {
            let count = u16(o + 2)
            if u16(o) == 1 { return (0..<count).map { UInt16(u16(o + 4 + 2 * $0)) } }
            var out: [UInt16] = []
            for k in 0..<count {
                let first = u16(o + 4 + 6 * k), last = u16(o + 6 + 6 * k)
                if first <= last { out += (first...last).map { UInt16($0) } }
            }
            return out
        }

        /// a coverage table and one MathValueRecord per glyph
        func values(at o: Int) -> [UInt16: Double] {
            let glyphs = coverage(at: o + u16(o))
            var out: [UInt16: Double] = [:]
            for k in 0..<min(u16(o + 2), glyphs.count) { out[glyphs[k]] = em(i16(o + 4 + 4 * k)) }
            return out
        }
    }
}

// MARK: - Boxes

/// A typeset piece: its extents and what to draw, in em of the full size; x from its left edge,
/// y upwards from its baseline.
nonisolated struct MathBox: Equatable, Sendable {
    enum Item: Equatable, Sendable {
        case glyph(UInt16, x: Double, y: Double, scale: Double)
        case rule(x: Double, y: Double, width: Double, height: Double)
    }

    var width = 0.0
    var height = 0.0     // above the baseline
    var depth = 0.0      // below the baseline
    /// the italic correction, included in `width`: a subscript moves back under it
    var italic = 0.0
    var items: [Item] = []

    /// Adds another box with its origin at (x, y); the width is left to the caller.
    mutating func add(_ box: MathBox, x: Double, y: Double) {
        if items.isEmpty && height == 0 && depth == 0 {
            height = box.height + y
            depth = box.depth - y
        } else {
            height = max(height, box.height + y)
            depth = max(depth, box.depth - y)
        }
        for item in box.items {
            switch item {
            case .glyph(let g, let gx, let gy, let s): items.append(.glyph(g, x: gx + x, y: gy + y, scale: s))
            case .rule(let rx, let ry, let w, let h): items.append(.rule(x: rx + x, y: ry + y, width: w, height: h))
            }
        }
    }

    mutating func addRule(x: Double, y: Double, width: Double, height h: Double) {
        items.append(.rule(x: x, y: y, width: width, height: h))
        height = max(height, y + h)
        depth = max(depth, -y)
    }

    /// moved vertically
    func shifted(_ y: Double) -> MathBox {
        var out = MathBox()
        out.add(self, x: 0, y: y)
        out.width = width
        out.italic = italic
        return out
    }
}

// MARK: - Typesetter

/// Appendix G of The TeXbook with the constants of the MATH table.
nonisolated struct MathTypesetter<Source: MathGlyphSource>: Sendable {
    let source: Source
    let table: MathTable
    private var c: MathTable.Constants { table.constants }

    init?(_ source: Source) {
        guard let t = MathTable(source.mathTable, unitsPerEm: source.unitsPerEm) else { return nil }
        self.source = source
        table = t
    }

    /// TeX's styles D, T, S, SS and their cramped forms (superscripts lower: under a root, in a
    /// denominator, in a subscript)
    struct Style {
        enum Level: Int { case display, text, script, scriptScript }
        var level = Level.display
        var cramped = false

        var isScript: Bool { level.rawValue >= Level.script.rawValue }
        var superscript: Style { Style(level: isScript ? .scriptScript : .script, cramped: cramped) }
        var subscripted: Style { Style(level: isScript ? .scriptScript : .script, cramped: true) }
        var numerator: Style {
            Style(level: Level(rawValue: min(level.rawValue + 1, 3)) ?? .scriptScript, cramped: cramped)
        }
        var denominator: Style { Style(level: numerator.level, cramped: true) }
        var crampedForm: Style { Style(level: level, cramped: true) }
    }

    /// A displayed equation.
    func typeset(_ node: MathNode) -> MathBox { box(node, Style()) }

    private func scale(_ s: Style) -> Double {
        switch s.level {
        case .display, .text: return 1
        case .script: return c.scriptScale
        case .scriptScript: return c.scriptScriptScale
        }
    }

    func box(_ node: MathNode, _ s: Style) -> MathBox {
        switch node {
        case .symbol("…", _): return ellipsisBox(scale(s))
        case .symbol(let t, _), .function(let t), .unknown(let t): return textBox(t, scale(s))
        case .space(let em):
            var b = MathBox()
            b.width = em * scale(s)
            return b
        case .row(let items): return rowBox(items, s)
        case .fraction(let a, let b): return fractionBox(a, b, s)
        case .root(let a): return rootBox(a, s)
        case .delimited(let open, let close, let a): return delimitedBox(open, close, a, s)
        case .accent(let a, let mark): return accentBox(a, mark, s)
        case .bigOperator(let op, _): return operatorBox(op, s)
        case .script(let base, let sub, let sup): return scriptBox(base, sub, sup, s)
        }
    }

    // MARK: characters

    private func glyphBox(_ g: UInt16, _ k: Double) -> MathBox {
        let b = source.bounds(g)
        var out = MathBox()
        out.width = source.advance(g) * k
        out.height = b.maxY * k
        out.depth = -b.minY * k
        out.items = [.glyph(g, x: 0, y: 0, scale: k)]
        return out
    }

    /// Characters side by side; the italic correction of the last one is part of the width.
    private func textBox(_ text: String, _ k: Double) -> MathBox {
        var out = MathBox()
        for u in text.unicodeScalars {
            guard u != " ", let g = source.glyph(u) else {
                out.width += k / 3
                continue
            }
            out.add(glyphBox(g, k), x: out.width, y: 0)
            out.width += source.advance(g) * k
            out.italic = (table.italicCorrection[g] ?? 0) * k
        }
        out.width += out.italic
        return out
    }

    /// \ldots: three full stops with thin spaces, as in TeX (the character … is much narrower)
    private func ellipsisBox(_ k: Double) -> MathBox {
        var out = MathBox()
        for n in 0..<3 {
            let dot = textBox(".", k)
            if n > 0 { out.width += k / 6 }
            out.add(dot, x: out.width, y: 0)
            out.width += dot.width
        }
        return out
    }

    // MARK: rows

    private func mathClass(_ node: MathNode) -> MathClass {
        switch node {
        case .symbol(_, let c): return c
        case .function, .bigOperator: return .op
        case .script(let base, _, _): return mathClass(base)
        case .delimited: return .inner
        default: return .ord
        }
    }

    /// The table of The TeXbook, chapter 18, in 1/18 em (0, thin 3, medium 4, thick 5); a minus sign
    /// marks the spaces left out in sub- and superscripts. Rows: the left atom; columns: the right one,
    /// both in the order ord, op, bin, rel, open, close, punct, inner.
    private static var spacing: [[Int]] {
        [[0, 3, -4, -5, 0, 0, 0, -3],
         [3, 3, 0, -5, 0, 0, 0, -3],
         [-4, -4, 0, 0, -4, 0, 0, -4],
         [-5, -5, 0, 0, -5, 0, 0, -5],
         [0, 0, 0, 0, 0, 0, 0, 0],
         [0, 3, -4, -5, 0, 0, 0, -3],
         [-3, -3, 0, -3, -3, -3, -3, -3],
         [-3, 3, -4, -5, -3, 0, -3, -3]]
    }

    private func rowBox(_ items: [MathNode], _ s: Style) -> MathBox {
        // a binary operator without a left or a right operand is a sign (−l, ±1): an ordinary atom
        var classes: [MathClass?] = items.map { if case .space = $0 { nil } else { mathClass($0) } }
        var previous: Int?
        for k in items.indices {
            guard let now = classes[k] else { continue }
            let before = previous.flatMap { classes[$0] }
            if now == .bin, before == nil || [.bin, .op, .rel, .open, .punct].contains(before!) { classes[k] = .ord }
            if [.rel, .close, .punct].contains(now), before == .bin, let p = previous { classes[p] = .ord }
            previous = k
        }
        if let p = previous, classes[p] == .bin { classes[p] = .ord }

        var out = MathBox()
        var left: MathClass?
        for (k, item) in items.enumerated() {
            let b = box(item, s)
            if let right = classes[k] {
                if let left {
                    let mu = Self.spacing[left.rawValue][right.rawValue]
                    if mu > 0 || !s.isScript { out.width += Double(abs(mu)) / 18 * scale(s) }
                }
                left = right
            }
            out.add(b, x: out.width, y: 0)
            out.width += b.width
            out.italic = items.count == 1 ? b.italic : 0
        }
        return out
    }

    // MARK: fractions and roots

    private func fractionBox(_ a: MathNode, _ b: MathNode, _ s: Style) -> MathBox {
        let k = scale(s), display = s.level == .display
        let n = box(a, s.numerator), d = box(b, s.denominator)
        let rule = c.fractionRule * k, axis = c.axisHeight * k
        // the baselines of numerator and denominator; further apart if their letters need the clearance
        let up = max((display ? c.numeratorDisplayShiftUp : c.numeratorShiftUp) * k,
                     axis + rule / 2 + (display ? c.numeratorDisplayGapMin : c.numeratorGapMin) * k + n.depth)
        let down = max((display ? c.denominatorDisplayShiftDown : c.denominatorShiftDown) * k,
                       d.height + (display ? c.denominatorDisplayGapMin : c.denominatorGapMin) * k + rule / 2 - axis)
        let side = 0.12 * k   // TeX's \nulldelimiterspace (1.2 pt at 10 pt)
        let w = max(n.width, d.width)
        var out = MathBox()
        out.add(n, x: side + (w - n.width) / 2, y: up)
        out.add(d, x: side + (w - d.width) / 2, y: -down)
        out.addRule(x: side, y: axis - rule / 2, width: w, height: rule)
        out.width = w + 2 * side
        return out
    }

    /// The bar lies at least the gap of the font (0.148 em in display style) above the highest point of
    /// the content; the radical sign is the smallest form of the font that reaches from there to the
    /// bottom of the content.
    private func rootBox(_ a: MathNode, _ s: Style) -> MathBox {
        let k = scale(s)
        let content = box(a, s.crampedForm)
        let rule = c.radicalRule * k
        var gap = (s.level == .display ? c.radicalDisplayGap : c.radicalGap) * k
        let sign = stretched("√", to: content.height + content.depth + gap + rule, k)
        let spare = sign.height + sign.depth - (content.height + content.depth + gap + rule)
        if spare > 0 { gap += spare / 2 }
        let top = content.height + gap + rule
        var out = MathBox()
        out.add(sign, x: 0, y: top - sign.height)
        out.add(content, x: sign.width, y: 0)
        out.addRule(x: sign.width, y: top - rule, width: content.width, height: rule)
        out.width = sign.width + content.width
        out.height = max(out.height, top + c.radicalExtraAscender * k)
        return out
    }

    // MARK: brackets

    private func delimitedBox(_ open: String, _ close: String, _ a: MathNode, _ s: Style) -> MathBox {
        let k = scale(s), axis = c.axisHeight * k
        let content = box(a, s)
        // The TeXbook, rule 19: 90.1 % of the content's extent about the axis, at most 0.5 em short of it
        let reach = max(content.height - axis, content.depth + axis)
        let size = max(2 * reach * 0.901, 2 * reach - 0.5 * k)
        var out = MathBox()
        for (which, d) in [open, close].enumerated() {
            if which == 1 {
                out.add(content, x: out.width, y: 0)
                out.width += content.width
            }
            if d.isEmpty {
                out.width += 0.12 * k
                continue
            }
            let b = stretched(d, to: size, k)
            out.add(b, x: out.width, y: axis - (b.height - b.depth) / 2)
            out.width += b.width
        }
        return out
    }

    /// The smallest form of a bracket or the radical sign at least `size` tall: a glyph of the font
    /// (the character itself first), or put together from its pieces.
    private func stretched(_ character: String, to size: Double, _ k: Double) -> MathBox {
        guard let u = character.unicodeScalars.first, let g = source.glyph(u) else { return MathBox() }
        let construction = table.vertical[g]
        var best = glyphBox(g, k)
        if best.height + best.depth >= size { return best }
        for v in construction?.variants ?? [] {
            let b = glyphBox(v.glyph, k)
            if b.height + b.depth > best.height + best.depth { best = b }
            if best.height + best.depth >= size { return best }
        }
        guard let parts = construction?.parts, parts.contains(where: \.isExtender) else { return best }
        // from the bottom upwards, the extending pieces repeated until the overlapping pieces are tall enough
        let overlap = table.minConnectorOverlap
        var list: [MathTable.Part] = []
        for repeats in 1...60 {
            list = parts.flatMap { Array(repeating: $0, count: $0.isExtender ? repeats : 1) }
            let total = list.map(\.fullAdvance).reduce(0, +) - Double(list.count - 1) * overlap
            if total * k >= size { break }
        }
        // the surplus goes into the overlaps, as far as the connectors allow
        let total = list.map(\.fullAdvance).reduce(0, +)
        let wanted = list.count > 1 ? (total - size / k) / Double(list.count - 1) : 0
        var out = MathBox()
        var y = 0.0
        for (n, p) in list.enumerated() {
            if n > 0 { y -= max(overlap, min(wanted, list[n - 1].endConnector, p.startConnector)) * k }
            let b = glyphBox(p.glyph, k)
            out.add(b, x: 0, y: y + b.depth)
            out.width = max(out.width, b.width)
            y += p.fullAdvance * k
        }
        return out
    }

    // MARK: accents and operators

    private func accentBox(_ a: MathNode, _ mark: String, _ s: Style) -> MathBox {
        let k = scale(s)
        let base = box(a, s.crampedForm)
        guard let u = mark.unicodeScalars.first, let g = source.glyph(u) else { return base }
        let ink = source.bounds(g)
        // the mark over the attachment point of a single letter (𝐻 leans to the right), else centred
        var center = base.width / 2
        if base.items.count == 1, case .glyph(let letter, _, _, let ks)? = base.items.first,
           let point = table.topAccent[letter] {
            center = point * ks
        }
        let markCenter = (table.topAccent[g] ?? (ink.minX + ink.maxX) / 2) * k
        let up = base.height - min(base.height, c.accentBaseHeight * k)
        var out = base
        out.add(glyphBox(g, k), x: center - markCenter, y: up)
        return out
    }

    /// ∑ and ∫, larger in display style, centred on the axis
    private func operatorBox(_ op: String, _ s: Style) -> MathBox {
        let k = scale(s)
        guard let u = op.unicodeScalars.first, var g = source.glyph(u) else { return textBox(op, k) }
        if s.level == .display, let larger = table.vertical[g]?.variants.first(where: { $0.advance >= c.displayOperatorMinHeight }) {
            g = larger.glyph
        }
        var b = glyphBox(g, k)
        b.italic = (table.italicCorrection[g] ?? 0) * k
        b.width += b.italic
        return b.shifted(c.axisHeight * k - (b.height - b.depth) / 2)
    }

    // MARK: sub- and superscripts

    /// a letter, a number or a bracket, also with an accent: its scripts keep to the font's heights
    private func isCharacter(_ node: MathNode) -> Bool {
        switch node {
        case .symbol: return true
        case .accent(let a, _): return isCharacter(a)
        case .row(let items): return items.count == 1 && isCharacter(items[0])
        default: return false
        }
    }

    private func scriptBox(_ base: MathNode, _ sub: MathNode?, _ sup: MathNode?, _ s: Style) -> MathBox {
        let k = scale(s)
        let nucleus = box(base, s)
        let lower = sub.map { box($0, s.subscripted) }
        let upper = sup.map { box($0, s.superscript) }
        if case .bigOperator(_, let limits) = base, limits, s.level == .display {
            return limitsBox(nucleus, lower, upper, k)
        }

        let single = isCharacter(base)
        var up = (s.cramped ? c.superscriptShiftUpCramped : c.superscriptShiftUp) * k
        // a subscript alone sits higher than one below a superscript (TeX's sub1 = 0.15 em and sub2; the
        // MATH table has one value for both)
        var down = (upper == nil ? min(0.15, c.subscriptShiftDown) : c.subscriptShiftDown) * k
        if !single {
            up = max(up, nucleus.height - c.superscriptBaselineDropMax * k)
            down = max(down, nucleus.depth + c.subscriptBaselineDropMin * k)
        }
        if let upper { up = max(up, upper.depth + c.superscriptBottomMin * k) }
        if let lower {
            if let upper {
                // the gap between both; the superscript is lifted first, up to its limit
                let gap = (up - upper.depth) - (lower.height - down)
                if gap < c.subSuperscriptGapMin * k {
                    down += c.subSuperscriptGapMin * k - gap
                    let lift = c.superscriptBottomMaxWithSubscript * k - (up - upper.depth)
                    if lift > 0 {
                        up += lift
                        down -= lift
                    }
                }
            } else {
                down = max(down, lower.height - c.subscriptTopMax * k)
            }
        }

        var out = nucleus
        var right = nucleus.width
        if let upper {
            out.add(upper, x: nucleus.width, y: up)
            right = max(right, nucleus.width + upper.width)
        }
        if let lower {
            out.add(lower, x: nucleus.width - nucleus.italic, y: -down)
            right = max(right, nucleus.width - nucleus.italic + lower.width)
        }
        out.width = right + c.spaceAfterScript * k
        out.italic = 0
        return out
    }

    private func limitsBox(_ op: MathBox, _ lower: MathBox?, _ upper: MathBox?, _ k: Double) -> MathBox {
        let w = max(op.width, lower?.width ?? 0, upper?.width ?? 0)
        var out = MathBox()
        out.add(op, x: (w - op.width) / 2, y: 0)
        if let upper {
            let rise = max(c.upperLimitBaselineRiseMin * k, c.upperLimitGapMin * k + upper.depth)
            out.add(upper, x: (w - upper.width) / 2 + op.italic / 2, y: op.height + rise)
        }
        if let lower {
            let drop = max(c.lowerLimitBaselineDropMin * k, c.lowerLimitGapMin * k + lower.height)
            out.add(lower, x: (w - lower.width) / 2 - op.italic / 2, y: -op.depth - drop)
        }
        out.width = w
        return out
    }
}
