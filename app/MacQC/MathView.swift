//
//  MathView.swift
//  MacQC
//
//  ΨLab 25.0: displayed equations (the Schrödinger equation of the hydrogen atom and its solution
//  on the Summary tab, the eigenfunctions on the Analytic page). A small subset of LaTeX is parsed
//  into a tree (MathNode) and laid out with SwiftUI: fractions with a bar, square roots, super- and
//  subscripts, \left( … \right) delimiters that grow with their content, Greek letters, ∂, ℏ, hats
//  (\hat{H}), upright function names (\sin, \cos, \exp), \mathrm{…} and spacing (\, \; \quad).
//  Letters are italic and digits upright, as in LaTeX. Unknown commands are shown as written.
//

import SwiftUI
import AppKit
import CoreText

nonisolated indirect enum MathNode {
    case text(String)              // upright (digits, operators, function names, \mathrm)
    case italic(String)            // a variable
    case row([MathNode])
    case frac(MathNode, MathNode)
    case sqrt(MathNode)
    case sup(MathNode, MathNode)
    case sub(MathNode, MathNode)
    case subsup(MathNode, MathNode, MathNode)
    case delimited(String, String, MathNode)   // \left( … \right)
    case space(CGFloat)            // in em
    case accent(MathNode, String)  // \hat{H}: the accent above its base
}

// MARK: - Parser

nonisolated enum MathLaTeX {
    private static let greek: [String: String] = [
        "alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "epsilon": "ϵ", "varepsilon": "ε", "zeta": "ζ",
        "eta": "η", "theta": "θ", "vartheta": "ϑ", "iota": "ι", "kappa": "κ", "lambda": "λ", "mu": "μ", "nu": "ν",
        "xi": "ξ", "pi": "π", "rho": "ρ", "sigma": "σ", "tau": "τ", "phi": "ϕ", "varphi": "φ", "chi": "χ",
        "psi": "ψ", "omega": "ω",
    ]
    private static let upperGreek: [String: String] = [
        "Gamma": "Γ", "Delta": "Δ", "Theta": "Θ", "Lambda": "Λ", "Xi": "Ξ", "Pi": "Π", "Sigma": "Σ", "Phi": "Φ",
        "Psi": "Ψ", "Omega": "Ω",
    ]
    private static let symbols: [String: String] = [
        "partial": "∂", "nabla": "∇", "infty": "∞", "cdot": " · ", "times": " × ", "pm": "±", "mp": "∓",
        "ldots": "…", "dots": "…", "cdots": "⋯", "le": " ≤ ", "leq": " ≤ ", "ge": " ≥ ", "geq": " ≥ ",
        "to": " → ", "rightarrow": " → ", "Rightarrow": " ⇒ ", "approx": " ≈ ", "neq": " ≠ ", "equiv": " ≡ ",
        "int": "∫", "sum": "∑", "langle": "⟨", "rangle": "⟩", "circ": "°", "AA": "Å", "ell": "ℓ",
        "triangle": "△", "in": " ∈ ", "propto": " ∝ ",
    ]
    private static let functions: Set<String> = ["sin", "cos", "tan", "exp", "ln", "log"]

    static func parse(_ source: String) -> MathNode {
        var p = Parser(chars: Array(source))
        return .row(p.sequence(until: nil))
    }

    private struct Parser {
        let chars: [Character]
        var i = 0
        var scriptDepth = 0   // inside ^{…} or _{…}: operators without spaces

        mutating func sequence(until end: Character?) -> [MathNode] {
            var out: [MathNode] = []
            while i < chars.count {
                let c = chars[i]
                if let end, c == end {
                    i += 1
                    return out
                }
                if c == "\\" && peekCommand() == "right" { return out }
                if c == "^" || c == "_" {
                    i += 1
                    scriptDepth += 1
                    let script = atom() ?? .text("")
                    scriptDepth -= 1
                    let base = out.popLast() ?? .text("")
                    out.append(attach(base, script, superscript: c == "^"))
                    continue
                }
                // 25.0: a unary minus (at the start, after =, (, [, a comma or another operator) has
                // no space after it, as in TeX: "= −0.5", "= −\frac{1}{2}"
                if c == "-" && scriptDepth == 0 && isUnaryPosition(out) {
                    i += 1
                    out.append(.text(out.isEmpty ? "−" : " −"))
                    continue
                }
                if let a = atom() { out.append(a) }
            }
            return out
        }

        /// a minus here is a sign, not a subtraction: nothing before it, or an operator or opening
        func isUnaryPosition(_ out: [MathNode]) -> Bool {
            guard let last = out.last else { return true }
            if case .text(let t) = last {
                let k = t.trimmingCharacters(in: .whitespaces)
                return ["=", "(", "[", ",", "+", "−", "·", "×", "<", ">", "≤", "≥", "≈", "⇒", "→", "±"].contains(k)
            }
            return false
        }

        func attach(_ base: MathNode, _ script: MathNode, superscript: Bool) -> MathNode {
            switch base {
            case .sub(let b, let s) where superscript: return .subsup(b, s, script)
            case .sup(let b, let s) where !superscript: return .subsup(b, script, s)
            default: return superscript ? .sup(base, script) : .sub(base, script)
            }
        }

        func peekCommand() -> String {
            var j = i + 1
            var name = ""
            while j < chars.count, chars[j].isLetter {
                name.append(chars[j])
                j += 1
            }
            return name
        }

        mutating func command() -> String {
            i += 1   // the backslash
            guard i < chars.count else { return "" }
            if !chars[i].isLetter {
                let c = String(chars[i])
                i += 1
                return c
            }
            var name = ""
            while i < chars.count, chars[i].isLetter {
                name.append(chars[i])
                i += 1
            }
            return name
        }

        /// the raw text of a group {…} (for \mathrm and \text)
        mutating func rawGroup() -> String {
            skipSpaces()
            guard i < chars.count, chars[i] == "{" else { return "" }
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
            while i < chars.count, chars[i] == " " { i += 1 }
        }

        mutating func delimiter() -> String {
            skipSpaces()
            guard i < chars.count else { return "" }
            if chars[i] == "\\" {
                let name = command()
                switch name {
                case "{": return "{"
                case "}": return "}"
                case "langle": return "⟨"
                case "rangle": return "⟩"
                default: return name == "." ? "" : name
                }
            }
            let c = chars[i]
            i += 1
            return c == "." ? "" : String(c)
        }

        mutating func atom() -> MathNode? {
            skipSpaces()
            guard i < chars.count else { return nil }
            let c = chars[i]
            if c == "{" {
                i += 1
                return .row(sequence(until: "}"))
            }
            if c == "\\" {
                let name = command()
                switch name {
                case "frac":
                    let a = atom() ?? .text("")
                    let b = atom() ?? .text("")
                    return .frac(a, b)
                case "sqrt":
                    return .sqrt(atom() ?? .text(""))
                case "left":
                    let open = delimiter()
                    let content = sequence(until: nil)
                    var close = ""
                    if i < chars.count, chars[i] == "\\", peekCommand() == "right" {
                        _ = command()
                        close = delimiter()
                    }
                    return .delimited(open, close, .row(content))
                case "mathrm", "text", "operatorname", "textrm":
                    return .text(rawGroup())
                case "hat":
                    return .accent(atom() ?? .text(""), "ˆ")
                case "hbar":
                    return .italic("ℏ")
                case ",": return .space(0.17)
                case ";": return .space(0.28)
                case "quad": return .space(1)
                case "qquad": return .space(2)
                case " ": return .space(0.25)
                case "{", "}", "_", "%", "$", "&", "#": return .text(name)
                default:
                    if let g = greek[name] { return .italic(g) }
                    if let g = upperGreek[name] { return .text(g) }
                    if let s = symbols[name] { return .text(s) }
                    if functions.contains(name) { return .row([.text(name), .space(0.12)]) }
                    return .text("\\" + name)
                }
            }
            i += 1
            if c.isNumber || c == "." {
                var s = String(c)
                while i < chars.count, chars[i].isNumber || chars[i] == "." {
                    s.append(chars[i])
                    i += 1
                }
                return .text(s)
            }
            if c.isLetter { return .italic(String(c)) }
            if scriptDepth > 0 {
                switch c {
                case "-": return .text("−")
                case "+", "=", "<", ">": return .text(String(c))
                case ",": return .text(",")
                default: break
                }
            }
            switch c {
            case "-": return .text(" − ")
            case "+": return .text(" + ")
            case "=": return .text(" = ")
            case "<": return .text(" < ")
            case ">": return .text(" > ")
            case ",": return .text(", ")
            case ";": return .text("; ")
            case "'": return .text("′")
            case "~": return .space(0.25)
            default: return .text(String(c))
            }
        }
    }
}

// MARK: - The font: Latin Modern Math (25.0)

/// LaTeX's fonts for the equations: Latin Modern Math, the OpenType math font of TeX Live (the
/// Computer Modern design of Knuth in its Latin Modern form; GUST Font License, distributed
/// unchanged in Fonts/ with its licence). Registered for the process at first use; the system
/// serif font if it is missing.
enum MathFont {
    static let postScriptName = "LatinModernMath-Regular"

    static let available: Bool = {
        if NSFont(name: postScriptName, size: 12) != nil { return true }
        guard let url = Bundle.main.url(forResource: "latinmodern-math", withExtension: "otf") else { return false }
        var error: Unmanaged<CFError>?
        _ = CTFontManagerRegisterFontsForURL(url as CFURL, .process, &error)
        return NSFont(name: postScriptName, size: 12) != nil
    }()

    /// TeX's script size (Latin Modern Math: ScriptPercentScaleDown 70 %)
    static let scriptScale: CGFloat = 0.7

    /// Hair spaces (0.1 em) before and after a math-italic text, as many as its glyphs overhang
    /// the advance width on either side (CoreText glyph-path bounds), so that nothing is cut off.
    static func withItalicCorrection(_ text: String, size: CGFloat) -> String {
        guard available, !text.isEmpty else { return text }
        if let cached = corrections[text] { return cached }
        let font = CTFontCreateWithName(postScriptName as CFString, 100, nil)
        let attributed = NSAttributedString(string: text, attributes: [NSAttributedString.Key(kCTFontAttributeName as String): font])
        let line = CTLineCreateWithAttributedString(attributed)
        let ink = CTLineGetBoundsWithOptions(line, .useGlyphPathBounds)
        let advance = CGFloat(CTLineGetTypographicBounds(line, nil, nil, nil))
        let hair = 10.0   // U+200A is 0.1 em: 10 at size 100
        let before = ink.minX < -1 ? Int((-ink.minX / hair).rounded(.up)) : 0
        let after = ink.maxX > advance + 1 ? Int(((ink.maxX - advance) / hair).rounded(.up)) : 0
        let out = String(repeating: "\u{200A}", count: before) + text + String(repeating: "\u{200A}", count: after)
        corrections[text] = out
        return out
    }

    private static var corrections: [String: String] = [:]

    static func font(_ size: CGFloat) -> Font {
        available ? .custom(postScriptName, fixedSize: size) : .system(size: size, design: .serif)
    }

    /// Latin and Greek letters as Unicode Mathematical Italic (𝑟, 𝜓, 𝜗, …: the math italic of
    /// LaTeX); other characters (ℏ, digits, combining marks) unchanged.
    static func mathItalic(_ text: String) -> String {
        var out = String.UnicodeScalarView()
        for u in text.unicodeScalars {
            let v = u.value
            var w: UInt32?
            switch v {
            case 0x68: w = 0x210E                                   // h: the Planck constant ℎ
            case 0x41...0x5A: w = 0x1D434 + (v - 0x41)               // A–Z
            case 0x61...0x7A: w = 0x1D44E + (v - 0x61)               // a–z
            case 0x3B1...0x3C9: w = 0x1D6FC + (v - 0x3B1)            // α–ω
            case 0x3F5: w = 0x1D716                                  // ϵ
            case 0x3D1: w = 0x1D717                                  // ϑ
            case 0x3D5: w = 0x1D719                                  // ϕ
            case 0x3F1: w = 0x1D71A                                  // ϱ
            case 0x3D6: w = 0x1D71B                                  // ϖ
            default: break
            }
            out.append(w.flatMap { Unicode.Scalar($0) } ?? u)
        }
        return String(out)
    }
}

// MARK: - Layout

/// A displayed equation from LaTeX source (`MathView("E_n = -\\frac{1}{2n^2}")`).
struct MathView: View {
    var node: MathNode
    var size: CGFloat

    init(_ latex: String, size: CGFloat = 17) {
        self.node = MathLaTeX.parse(latex)
        self.size = size
    }

    init(node: MathNode, size: CGFloat = 17) {
        self.node = node
        self.size = size
    }

    var body: some View {
        MathNodeView(node: node, size: size)
            .fixedSize()
            .accessibilityElement(children: .combine)
    }
}

private struct MathNodeView: View {
    var node: MathNode
    var size: CGFloat

    var body: some View {
        render(node, size)
    }

    private func font(_ s: CGFloat) -> Font { MathFont.font(s) }

    private func render(_ node: MathNode, _ s: CGFloat) -> AnyView {
        switch node {
        case .text(let t):
            return AnyView(Text(t).font(font(s)))
        case .italic(let t):
            // LaTeX's math italic: the Mathematical Italic letters of Latin Modern Math
            if MathFont.available {
                // with the italic correction: a math-italic letter reaches beyond its advance
                // width (𝑇 0.12 em, 𝑉 0.19 em), which a Text view cuts off
                return AnyView(Text(MathFont.withItalicCorrection(MathFont.mathItalic(t), size: s)).font(font(s)))
            }
            return AnyView(Text(t).font(font(s)).italic())
        case .accent(let base, let mark):
            return AnyView(render(base, s)
                .padding(.top, s * 0.22)
                .overlay(alignment: .top) {
                    Text(mark).font(font(s * 0.9))
                        .offset(x: s * 0.06, y: -s * 0.05)
                })
        case .space(let em):
            return AnyView(Color.clear.frame(width: em * s, height: 1))
        case .row(let items):
            // 25.0: on the baseline (as TeX): subscripts no longer lift their base letter
            return AnyView(HStack(alignment: .firstTextBaseline, spacing: 0) {
                ForEach(Array(items.enumerated()), id: \.offset) { _, item in
                    render(item, s)
                }
            })
        case .frac(let a, let b):
            // display style: numerator and denominator at full size, the bar on the math axis
            return AnyView(FractionLayout(size: s) {
                render(a, s)
                Rectangle().fill(Color.primary)
                render(b, s)
            })
        case .sqrt(let a):
            // the radical grows with its content (√ of a fraction)
            return AnyView(render(a, s)
                .padding(.leading, s * 0.62)
                .padding(.trailing, s * 0.08)
                .padding(.top, s * 0.16)
                .overlay {
                    RadicalShape(hookWidth: s * 0.56)
                        .stroke(Color.primary, style: StrokeStyle(lineWidth: max(1, s * 0.06), lineCap: .round, lineJoin: .round))
                }
                .fixedSize())
        case .sup(let base, let e):
            return AnyView(ScriptLayout(size: s, hasSup: true, hasSub: false) {
                render(base, s)
                render(e, s * MathFont.scriptScale)
            })
        case .sub(let base, let e):
            return AnyView(ScriptLayout(size: s, hasSup: false, hasSub: true) {
                render(base, s)
                render(e, s * MathFont.scriptScale)
            })
        case .subsup(let base, let lower, let upper):
            return AnyView(ScriptLayout(size: s, hasSup: true, hasSub: true) {
                render(base, s)
                render(upper, s * MathFont.scriptScale)
                render(lower, s * MathFont.scriptScale)
            })
        case .delimited(let open, let close, let content):
            return AnyView(render(content, s)
                .padding(.horizontal, s * 0.36)
                .padding(.vertical, s * 0.04)
                .overlay {
                    HStack(spacing: 0) {
                        DelimiterShape(kind: open, left: true)
                            .stroke(Color.primary, style: StrokeStyle(lineWidth: max(1, s * 0.065), lineCap: .round))
                            .frame(width: s * 0.26)
                        Spacer(minLength: 0)
                        DelimiterShape(kind: close, left: false)
                            .stroke(Color.primary, style: StrokeStyle(lineWidth: max(1, s * 0.065), lineCap: .round))
                            .frame(width: s * 0.26)
                    }
                })
        }
    }
}

/// 25.0: a fraction as in TeX's display style: numerator and denominator centred, the bar on the
/// math axis (0.25 em above the baseline in Latin Modern Math), so that the fraction lines up with
/// the text around it. Subviews: numerator, bar, denominator.
private struct FractionLayout: Layout {
    var size: CGFloat
    private var rule: CGFloat { max(1, size * 0.045) }
    private var gap: CGFloat { size * 0.14 }
    private var pad: CGFloat { size * 0.12 }

    private func parts(_ subviews: Subviews) -> (CGSize, CGSize) {
        (subviews[0].sizeThatFits(.unspecified), subviews[2].sizeThatFits(.unspecified))
    }

    func sizeThatFits(proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) -> CGSize {
        let (n, d) = parts(subviews)
        return CGSize(width: max(n.width, d.width) + 2 * pad, height: n.height + 2 * gap + rule + d.height)
    }

    func placeSubviews(in bounds: CGRect, proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) {
        let (n, d) = parts(subviews)
        subviews[0].place(at: CGPoint(x: bounds.midX, y: bounds.minY), anchor: .top, proposal: ProposedViewSize(n))
        subviews[1].place(at: CGPoint(x: bounds.minX + pad / 2, y: bounds.minY + n.height + gap), anchor: .topLeading,
                          proposal: ProposedViewSize(width: bounds.width - pad, height: rule))
        subviews[2].place(at: CGPoint(x: bounds.midX, y: bounds.maxY), anchor: .bottom, proposal: ProposedViewSize(d))
    }

    func explicitAlignment(of guide: VerticalAlignment, in bounds: CGRect, proposal: ProposedViewSize,
                           subviews: Subviews, cache: inout ()) -> CGFloat? {
        guard guide == .firstTextBaseline || guide == .lastTextBaseline else { return nil }
        let (n, _) = parts(subviews)
        return bounds.minY + n.height + gap + rule / 2 + size * 0.25
    }
}

/// 25.0: super- and subscripts placed from the baseline of their base, as in TeX (Latin Modern
/// Math: superscript up 0.36 em, subscript down 0.25 em, 0.3 em with a superscript); the base keeps
/// its baseline, which is the baseline of the whole. Subviews: base, superscript (if any),
/// subscript (if any).
private struct ScriptLayout: Layout {
    var size: CGFloat
    var hasSup: Bool
    var hasSub: Bool

    private struct Geometry {
        var baseTop: CGFloat = 0
        var supTop: CGFloat = 0
        var subTop: CGFloat = 0
        var scriptX: CGFloat = 0
        var size: CGSize = .zero
        var baseline: CGFloat = 0
    }

    private func geometry(_ subviews: Subviews) -> Geometry {
        let base = subviews[0].dimensions(in: .unspecified)
        let bb = base[VerticalAlignment.firstTextBaseline]
        var g = Geometry()
        var top: CGFloat = 0, bottom = base.height, width: CGFloat = 0
        var supBottom: CGFloat = -.infinity
        if hasSup {
            let sp = subviews[1].dimensions(in: .unspecified)
            g.supTop = bb - size * 0.36 - sp[VerticalAlignment.firstTextBaseline]
            supBottom = g.supTop + sp.height
            top = min(top, g.supTop)
            bottom = max(bottom, supBottom)
            width = max(width, sp.width)
        }
        if hasSub {
            let sb = subviews[hasSup ? 2 : 1].dimensions(in: .unspecified)
            g.subTop = bb + size * (hasSup ? 0.3 : 0.25) - sb[VerticalAlignment.firstTextBaseline]
            top = min(top, g.subTop)
            bottom = max(bottom, g.subTop + sb.height)
            width = max(width, sb.width)
        }
        g.baseTop = -top
        g.supTop -= top
        g.subTop -= top
        g.scriptX = base.width + size * 0.03
        g.size = CGSize(width: g.scriptX + width, height: bottom - top)
        g.baseline = bb - top
        return g
    }

    func sizeThatFits(proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) -> CGSize {
        geometry(subviews).size
    }

    func placeSubviews(in bounds: CGRect, proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) {
        let g = geometry(subviews)
        subviews[0].place(at: CGPoint(x: bounds.minX, y: bounds.minY + g.baseTop), anchor: .topLeading, proposal: .unspecified)
        if hasSup {
            subviews[1].place(at: CGPoint(x: bounds.minX + g.scriptX, y: bounds.minY + g.supTop), anchor: .topLeading,
                              proposal: .unspecified)
        }
        if hasSub {
            subviews[hasSup ? 2 : 1].place(at: CGPoint(x: bounds.minX + g.scriptX, y: bounds.minY + g.subTop),
                                           anchor: .topLeading, proposal: .unspecified)
        }
    }

    func explicitAlignment(of guide: VerticalAlignment, in bounds: CGRect, proposal: ProposedViewSize,
                           subviews: Subviews, cache: inout ()) -> CGFloat? {
        guard guide == .firstTextBaseline || guide == .lastTextBaseline else { return nil }
        return bounds.minY + geometry(subviews).baseline
    }
}

/// The radical sign over the whole rectangle: a short tick, down to the bottom, up to the top left
/// of the content and along its top.
private struct RadicalShape: Shape {
    var hookWidth: CGFloat

    func path(in rect: CGRect) -> Path {
        var p = Path()
        let top = rect.minY + 1
        p.move(to: CGPoint(x: rect.minX + hookWidth * 0.05, y: rect.minY + rect.height * 0.62))
        p.addLine(to: CGPoint(x: rect.minX + hookWidth * 0.3, y: rect.minY + rect.height * 0.52))
        p.addLine(to: CGPoint(x: rect.minX + hookWidth * 0.55, y: rect.maxY - 1))
        p.addLine(to: CGPoint(x: rect.minX + hookWidth, y: top))
        p.addLine(to: CGPoint(x: rect.maxX, y: top))
        return p
    }
}

/// A delimiter that grows with its content: ( ) [ ] | ⟨ ⟩ { }.
private struct DelimiterShape: Shape {
    var kind: String
    var left: Bool

    func path(in rect: CGRect) -> Path {
        var p = Path()
        let inset = rect.width * 0.2
        let x0 = left ? rect.maxX - inset : rect.minX + inset   // the end of the arms
        let x1 = left ? rect.minX + inset : rect.maxX - inset   // the back of the delimiter
        switch kind {
        case "(", ")":
            p.move(to: CGPoint(x: x0, y: rect.minY))
            p.addQuadCurve(to: CGPoint(x: x0, y: rect.maxY), control: CGPoint(x: 2 * x1 - x0, y: rect.midY))
        case "[", "]":
            p.move(to: CGPoint(x: x0, y: rect.minY))
            p.addLine(to: CGPoint(x: x1, y: rect.minY))
            p.addLine(to: CGPoint(x: x1, y: rect.maxY))
            p.addLine(to: CGPoint(x: x0, y: rect.maxY))
        case "|":
            p.move(to: CGPoint(x: rect.midX, y: rect.minY))
            p.addLine(to: CGPoint(x: rect.midX, y: rect.maxY))
        case "⟨", "⟩":
            p.move(to: CGPoint(x: x0, y: rect.minY))
            p.addLine(to: CGPoint(x: x1, y: rect.midY))
            p.addLine(to: CGPoint(x: x0, y: rect.maxY))
        case "{", "}":
            let mid = (x0 + x1) / 2
            p.move(to: CGPoint(x: x0, y: rect.minY))
            p.addQuadCurve(to: CGPoint(x: mid, y: rect.minY + rect.height * 0.25), control: CGPoint(x: mid, y: rect.minY))
            p.addQuadCurve(to: CGPoint(x: x1, y: rect.midY), control: CGPoint(x: mid, y: rect.midY))
            p.addQuadCurve(to: CGPoint(x: mid, y: rect.maxY - rect.height * 0.25), control: CGPoint(x: mid, y: rect.midY))
            p.addQuadCurve(to: CGPoint(x: x0, y: rect.maxY), control: CGPoint(x: mid, y: rect.maxY))
        default:
            break
        }
        return p
    }
}
