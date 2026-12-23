//
//  MathView.swift
//  PsiLab
//
//  ΨLab 25.0: displayed equations (the Schrödinger equation of the hydrogen atom and its solution
//  on the Summary tab, the eigenfunctions on the Analytic page).
//  29.0: drawn from the outlines of the font. MathLayout.swift parses the LaTeX source and computes the
//  positions as TeX does; this file supplies the glyph metrics (CoreText) and draws the result as one
//  shape in the colour of the text:
//  - MathView: one equation on one line;
//  - MathEquation: a displayed equation; in a narrow window its parts (separated by \qquad) take
//    lines of their own;
//  - MathLabel.image: words and formulas as the label of a segmented control ("Complex (e^{imφ})").
//

import SwiftUI
import AppKit
import CoreText

// MARK: - The font: Latin Modern Math (25.0)

/// LaTeX's fonts for the equations: Latin Modern Math, the OpenType math font of TeX Live (the
/// Computer Modern design of Knuth in its Latin Modern form; GUST Font License, distributed
/// unchanged in Fonts/ with its licence). Registered for the process at first use.
nonisolated enum MathFont {
    static let postScriptName = "LatinModernMath-Regular"

    static let available: Bool = {
        if NSFont(name: postScriptName, size: 12) != nil { return true }
        guard let url = Bundle.main.url(forResource: "latinmodern-math", withExtension: "otf") else { return false }
        var error: Unmanaged<CFError>?
        _ = CTFontManagerRegisterFontsForURL(url as CFURL, .process, &error)
        return NSFont(name: postScriptName, size: 12) != nil
    }()

    /// nil if the font is missing or has no MATH table: the equations are then shown as plain text
    static let typesetter: MathTypesetter<MathFontGlyphs>? = MathFontGlyphs().flatMap { MathTypesetter($0) }
}

/// The glyph metrics of Latin Modern Math from CoreText (an immutable CTFont: safe on every thread).
nonisolated struct MathFontGlyphs: MathGlyphSource, @unchecked Sendable {
    /// the font at 1000 pt, so that its points are thousandths of an em
    static let points: CGFloat = 1000
    let font: CTFont
    let mathTable: [UInt8]
    let unitsPerEm: Double

    init?() {
        guard MathFont.available else { return nil }
        font = CTFontCreateWithName(MathFont.postScriptName as CFString, MathFontGlyphs.points, nil)
        guard let table = CTFontCopyTable(font, CTFontTableTag(kCTFontTableMATH), []) else { return nil }
        mathTable = [UInt8](table as Data)
        unitsPerEm = Double(CTFontGetUnitsPerEm(font))
    }

    func glyph(_ character: Unicode.Scalar) -> UInt16? {
        let units = Array(String(character).utf16)
        var glyphs = [CGGlyph](repeating: 0, count: units.count)
        guard CTFontGetGlyphsForCharacters(font, units, &glyphs, units.count), glyphs[0] != 0 else { return nil }
        return glyphs[0]
    }

    func advance(_ glyph: UInt16) -> Double {
        Double(CTFontGetAdvancesForGlyphs(font, .horizontal, [glyph], nil, 1) / MathFontGlyphs.points)
    }

    func bounds(_ glyph: UInt16) -> (minX: Double, minY: Double, maxX: Double, maxY: Double) {
        guard let path = CTFontCreatePathForGlyph(font, glyph, nil), !path.isEmpty else { return (0, 0, 0, 0) }
        let b = path.boundingBoxOfPath, k = MathFontGlyphs.points
        return (Double(b.minX / k), Double(b.minY / k), Double(b.maxX / k), Double(b.maxY / k))
    }

    /// The box as one path in points at the given size: x from its left edge, y downwards from its top.
    func path(_ box: MathBox, size: CGFloat) -> CGPath {
        let out = CGMutablePath()
        for item in box.items {
            switch item {
            case .glyph(let g, let x, let y, let scale):
                let k = size * CGFloat(scale) / MathFontGlyphs.points
                let t = CGAffineTransform(a: k, b: 0, c: 0, d: -k, tx: CGFloat(x) * size, ty: CGFloat(box.height - y) * size)
                if let outline = CTFontCreatePathForGlyph(font, g, nil) { out.addPath(outline, transform: t) }
            case .rule(let x, let y, let width, let height):
                // the same transform as the glyphs: a bar turned the other way round would leave a hole
                // where it meets the radical sign
                let t = CGAffineTransform(a: size, b: 0, c: 0, d: -size, tx: 0, ty: CGFloat(box.height) * size)
                out.addRect(CGRect(x: x, y: y, width: width, height: height), transform: t)
            }
        }
        return out
    }
}

// MARK: - A typeset equation

/// An equation ready to draw: the outlines (y downwards from the top) and the extents in points.
struct TypesetMath {
    var path: CGPath
    var width: CGFloat
    var ascent: CGFloat
    var descent: CGFloat
    /// for VoiceOver
    var plain: String

    /// nil if the font is missing
    init?(_ node: MathNode, size: CGFloat) {
        guard let typesetter = MathFont.typesetter else { return nil }
        let box = typesetter.typeset(node)
        path = typesetter.source.path(box, size: size)
        width = CGFloat(box.width) * size
        ascent = CGFloat(box.height) * size
        descent = CGFloat(box.depth) * size
        plain = node.plain
    }

    private struct Key: Hashable {
        var latex: String
        var size: CGFloat
    }

    private static var parts: [Key: [TypesetMath]] = [:]

    /// The parts of an equation between its \qquad (kept: the pages redraw often); empty without the font.
    static func segments(_ latex: String, size: CGFloat) -> [TypesetMath] {
        let key = Key(latex: latex, size: size)
        if let known = parts[key] { return known }
        let made = MathLaTeX.segments(latex).compactMap { TypesetMath($0, size: size) }
        if parts.count > 2000 { parts.removeAll() }   // the densities of the sliders
        parts[key] = made
        return made
    }
}

private nonisolated struct MathShape: Shape {
    let outline: Path

    func path(in rect: CGRect) -> Path {
        outline.offsetBy(dx: rect.minX, dy: rect.minY)
    }
}

/// One part of an equation in the colour of the text, with its baseline.
private struct TypesetMathView: View {
    let math: TypesetMath

    var body: some View {
        MathShape(outline: Path(math.path))
            .fill(.foreground)
            .frame(width: math.width, height: math.ascent + math.descent)
            .alignmentGuide(.firstTextBaseline) { _ in math.ascent }
            .alignmentGuide(.lastTextBaseline) { _ in math.ascent }
    }
}

/// The plain text of an equation in the serif font of the system (the bundled font is missing).
private struct MathFallback: View {
    let latex: String
    let size: CGFloat

    var body: some View {
        Text(MathLaTeX.parse(latex).plain)
            .font(.system(size: size, design: .serif))
    }
}

// MARK: - Views

/// An equation on one line.
struct MathView: View {
    let latex: String
    var size: CGFloat

    init(_ latex: String, size: CGFloat = 17) {
        self.latex = latex
        self.size = size
    }

    var body: some View {
        let parts = TypesetMath.segments(latex, size: size)
        if parts.isEmpty {
            MathFallback(latex: latex, size: size)
        } else {
            HStack(alignment: .firstTextBaseline, spacing: 2 * size) {   // \qquad
                ForEach(Array(parts.enumerated()), id: \.offset) { TypesetMathView(math: $0.element) }
            }
            .fixedSize()
            .accessibilityElement(children: .ignore)
            .accessibilityLabel(parts.map(\.plain).joined(separator: "   "))
            .accessibilityAddTraits(.isStaticText)
        }
    }
}

/// A displayed equation. Its parts (separated by \qquad) stand side by side while they fit and continue
/// on the next line otherwise; only a part wider than the page scrolls sideways.
struct MathEquation: View {
    let latex: String
    var size: CGFloat

    init(_ latex: String, size: CGFloat = 17) {
        self.latex = latex
        self.size = size
    }

    var body: some View {
        let parts = TypesetMath.segments(latex, size: size)
        if parts.isEmpty {
            MathFallback(latex: latex, size: size)
        } else {
            let widest = parts.map(\.width).max() ?? 0
            let line = parts.map(\.width).reduce(0, +) + CGFloat(parts.count - 1) * 2 * size
            ViewThatFits(in: .horizontal) {
                flow(parts)
                    .frame(minWidth: widest, idealWidth: widest, maxWidth: line, alignment: .leading)
                ScrollView(.horizontal) {
                    flow(parts).frame(width: widest, alignment: .leading)
                }
            }
            .accessibilityElement(children: .ignore)
            .accessibilityLabel(parts.map(\.plain).joined(separator: "   "))
            .accessibilityAddTraits(.isStaticText)
        }
    }

    private func flow(_ parts: [TypesetMath]) -> some View {
        MathFlow(spacing: 2 * size, lineSpacing: 0.6 * size) {
            ForEach(Array(parts.enumerated()), id: \.offset) { TypesetMathView(math: $0.element) }
        }
    }
}

/// Lines of equations, the baselines of a line aligned.
private nonisolated struct MathFlow: Layout {
    var spacing: CGFloat
    var lineSpacing: CGFloat

    private struct Line {
        var indices: [Int] = []
        var width: CGFloat = 0
        var ascent: CGFloat = 0
        var descent: CGFloat = 0
    }

    private func lines(_ width: CGFloat, _ subviews: Subviews) -> [Line] {
        var out: [Line] = []
        for (k, view) in subviews.enumerated() {
            let d = view.dimensions(in: .unspecified)
            let ascent = d[VerticalAlignment.firstTextBaseline]
            // half a point of tolerance for rounded widths
            if out.isEmpty || out[out.count - 1].width + spacing + d.width > width + 0.5 { out.append(Line()) }
            var line = out[out.count - 1]
            line.width += (line.indices.isEmpty ? 0 : spacing) + d.width
            line.ascent = max(line.ascent, ascent)
            line.descent = max(line.descent, d.height - ascent)
            line.indices.append(k)
            out[out.count - 1] = line
        }
        return out
    }

    func sizeThatFits(proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) -> CGSize {
        let all = lines(proposal.width ?? .infinity, subviews)
        return CGSize(width: all.map(\.width).max() ?? 0,
                      height: all.map { $0.ascent + $0.descent }.reduce(0, +) + CGFloat(max(0, all.count - 1)) * lineSpacing)
    }

    func placeSubviews(in bounds: CGRect, proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) {
        var y = bounds.minY
        for line in lines(bounds.width, subviews) {
            var x = bounds.minX
            for k in line.indices {
                let d = subviews[k].dimensions(in: .unspecified)
                subviews[k].place(at: CGPoint(x: x, y: y + line.ascent - d[VerticalAlignment.firstTextBaseline]),
                                  anchor: .topLeading, proposal: .unspecified)
                x += d.width + spacing
            }
            y += line.ascent + line.descent + lineSpacing
        }
    }

    func explicitAlignment(of guide: VerticalAlignment, in bounds: CGRect, proposal: ProposedViewSize,
                           subviews: Subviews, cache: inout ()) -> CGFloat? {
        guard guide == .firstTextBaseline, let first = lines(bounds.width, subviews).first else { return nil }
        return bounds.minY + first.ascent
    }
}

// MARK: - Labels of segmented controls

/// Words and formulas as one image: a segmented control shows a text or an image, not a view, and the
/// letters of the system font do not include LaTeX's \varphi (29.0: "Real (cos mφ, sin mφ)" and
/// "Complex (e^{imφ})" had two different φ).
enum MathLabel {
    private static var cache: [String: NSImage] = [:]

    /// `source`: words in the system font, formulas between $ signs. A template image (the control
    /// colours it like its text) with the plain text as its accessibility description.
    static func image(_ source: String, size: CGFloat = 13) -> NSImage {
        let key = "\(size) " + source
        if let known = cache[key] { return known }
        let made = draw(source, size: size)
        cache[key] = made
        return made
    }

    private enum Piece {
        case words(CTLine, CGFloat)
        case math(TypesetMath)
    }

    private static func draw(_ source: String, size: CGFloat) -> NSImage {
        let font = NSFont.systemFont(ofSize: size)
        var pieces: [Piece] = []
        var plain = ""
        var width: CGFloat = 0, ascent = font.ascender, descent = -font.descender
        for (k, part) in source.components(separatedBy: "$").enumerated() where !part.isEmpty {
            // a formula 1.1 times larger: the lowercase letters of Latin Modern are smaller
            if k % 2 == 1, let math = TypesetMath(MathLaTeX.parse(part), size: 1.1 * size) {
                pieces.append(.math(math))
                width += math.width
                ascent = max(ascent, math.ascent)
                descent = max(descent, math.descent)
                plain += math.plain
            } else {
                let words = k % 2 == 1 ? MathLaTeX.parse(part).plain : part
                let text = NSAttributedString(string: words, attributes: [.font: font, .foregroundColor: NSColor.black])
                let line = CTLineCreateWithAttributedString(text)
                let w = CGFloat(CTLineGetTypographicBounds(line, nil, nil, nil))
                pieces.append(.words(line, w))
                width += w
                plain += words
            }
        }
        var page = CGRect(x: 0, y: 0, width: ceil(width), height: ceil(ascent) + ceil(descent))
        let data = NSMutableData()
        // a PDF page: sharp at every scale
        guard let consumer = CGDataConsumer(data: data), let context = CGContext(consumer: consumer, mediaBox: &page, nil) else {
            return NSImage()
        }
        context.beginPDFPage(nil)
        var x: CGFloat = 0
        let baseline = ceil(descent)
        for piece in pieces {
            switch piece {
            case .words(let line, let w):
                context.textPosition = CGPoint(x: x, y: baseline)
                CTLineDraw(line, context)
                x += w
            case .math(let math):
                context.saveGState()
                context.translateBy(x: x, y: baseline + math.ascent)
                context.scaleBy(x: 1, y: -1)
                context.addPath(math.path)
                context.fillPath()
                context.restoreGState()
                x += math.width
            }
        }
        context.endPDFPage()
        context.closePDF()
        let image = NSImage(data: data as Data) ?? NSImage()
        image.isTemplate = true
        image.accessibilityDescription = plain
        return image
    }
}
