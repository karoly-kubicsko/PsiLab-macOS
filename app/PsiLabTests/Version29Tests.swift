//
//  Version29Tests.swift
//  PsiLabTests
//
//  ΨLab 29.0: the typeset equations (MathLayout.swift, MathView.swift), the pages of the Methods tab and
//  the methods the app offers, the results of the spin-orbital engine on their pages, and the arrangement
//  and the colours of the shell overview.
//

import XCTest
@testable import PsiLab

@MainActor
final class Version29Tests: XCTestCase {

    // MARK: Equations

    /// The closed forms of the Summary and Analytic pages (n ≤ 5, real and complex, H and a hydrogen-like ion).
    private var closedForms: [String] {
        var out: [String] = []
        for Z in [1, 2] {
            for real in [true, false] {
                for n in 1...5 {
                    for o in HydrogenOrbital.shell(n, real: real, Z: Z) { out.append(HydrogenFormula.latex(o)) }
                }
            }
        }
        return out
    }

    /// Equations as they are written on the Summary pages.
    private let pageEquations = [
        #"\left[-\frac{\hbar^2}{2 m_e}\,\nabla^2 - \frac{Z e^2}{4\pi\varepsilon_0 r}\right]\Psi(r,\vartheta,\varphi) = E\,\Psi(r,\vartheta,\varphi)"#,
        #"N_{nl} = \sqrt{\left(\frac{2}{n}\right)^3 \frac{(n-l-1)!}{2n\,[(n+l)!]}} \qquad N_{lm} = \sqrt{\frac{2l+1}{4\pi}\,\frac{(l-|m|)!}{(l+|m|)!}}"#,
        #"\psi_{2s} = \frac{1}{4\sqrt{2\pi}}\left(2 - r\right) e^{-r/2}"#,
        #"\frac{\partial^2 \Psi}{\partial r^2} + \frac{\mathrm{d}^2 R}{\mathrm{d} r^2}"#,
        #"S(R) = \int \psi_A\,\psi_B\,\mathrm{d}V"#,
        #"\bar{P}_l^m(\cos\vartheta)"#,
    ]

    func testEveryCommandOfTheEquationsIsKnown() {
        for latex in closedForms + pageEquations {
            XCTAssertEqual(MathLaTeX.parse(latex).unknownCommands, [], latex)
        }
        XCTAssertEqual(MathLaTeX.parse(#"a + \foo{b}"#).unknownCommands, [#"\foo"#], "an unknown command is reported")
    }

    /// Every radicand of the tree.
    private func radicands(_ node: MathNode) -> [MathNode] {
        switch node {
        case .root(let a): return [a] + radicands(a)
        case .row(let items): return items.flatMap(radicands)
        case .fraction(let a, let b): return radicands(a) + radicands(b)
        case .delimited(_, _, let a), .accent(let a, _): return radicands(a)
        case .script(let base, let sub, let sup):
            return radicands(base) + (sub.map(radicands) ?? []) + (sup.map(radicands) ?? [])
        default: return []
        }
    }

    /// 29.0, task 1: the bar of a root is above everything below it (until 28.0 it cut the numerators, the
    /// digits before π and the brackets).
    func testTheBarOfARootClearsItsContent() throws {
        let typesetter = try XCTUnwrap(MathFont.typesetter, "Latin Modern Math with its MATH table")
        typealias Style = MathTypesetter<MathFontGlyphs>.Style
        var checked = 0
        for latex in closedForms + pageEquations {
            for a in radicands(MathLaTeX.parse(latex)) {
                for level in [Style.Level.display, .text] {
                    let root = typesetter.box(.root(a), Style(level: level))
                    guard case .rule(_, let bar, _, let thickness)? = root.items.last else { return XCTFail("no bar: \(latex)") }
                    XCTAssertEqual(thickness, 0.04, accuracy: 1e-9)
                    var ink = -Double.infinity
                    for item in typesetter.box(a, Style(level: level, cramped: true)).items {
                        switch item {
                        case .glyph(let g, _, let y, let scale): ink = max(ink, y + scale * typesetter.source.bounds(g).maxY)
                        case .rule(_, let y, _, let height): ink = max(ink, y + height)
                        }
                    }
                    XCTAssertGreaterThan(bar - ink, 0.045, latex)
                    checked += 1
                }
            }
        }
        XCTAssertGreaterThan(checked, 100)
    }

    func testDifferentialsAreUprightAndPartialIsLaTeXs() {
        XCTAssertEqual(MathLaTeX.parse(#"\mathrm{d}x"#).plain, "dx")
        // \partial: the italic ∂ of LaTeX, U+1D715; \mathrm{d}: the letter d itself, not U+1D451
        guard case .row(let items) = MathLaTeX.parse(#"\partial\,\mathrm{d}"#) else { return XCTFail("a row") }
        XCTAssertTrue(items.contains { if case .symbol("\u{1D715}", _) = $0 { return true } else { return false } })
        XCTAssertFalse(String(describing: items).contains("\u{1D451}"))
        for latex in closedForms { XCTAssertFalse(latex.contains(#"\phi"#), "one φ in all equations: \(latex)") }
    }

    func testStateLabelsHaveSubscripts() {
        XCTAssertEqual(LaTeX.runs("1sσ_g").map(\.text), ["1sσ", "g"])
        XCTAssertEqual(LaTeX.runs("Energies (E_h)").map(\.text), ["Energies (E", "h", ")"])
    }

    // MARK: Pages and methods

    func testMethodsPagesAreInTheOrderOfTheMenu() {
        XCTAssertEqual(MethodsPage.allCases.map(\.rawValue),
                       ["Analytic", "Hartree–Fock", "Møller–Plesset", "Configuration interaction",
                        "Quadratic configuration interaction", "Coupled cluster", "Full-CI", "Orbitals"])
        XCTAssertEqual(MethodsPage.allCases.map(\.abbreviation),
                       ["Analytic", "Hartree–Fock", "MP", "CI", "QCI", "CC", "Full-CI", "Orbitals"])
        XCTAssertEqual(VibrationPage.allCases.map(\.rawValue), ["Normal modes", "Thermochemistry"])
        // every method of the menu has a page, in the order of the menu
        XCTAssertEqual(MethodsPage.allCases.flatMap(\.methods), MethodChoice.allCases)
    }

    func testCISDParenthesisTIsNotOffered() {
        XCTAssertFalse(MethodChoice.allCases.contains(.cisdT))
        XCTAssertFalse(MethodChoice.families.flatMap(\.methods).contains(.cisdT))
        XCTAssertNil(MethodChoice(name: "CISD(T)"), "launch arguments")
        XCTAssertEqual(MethodChoice(name: "QCISD(T)"), .qcisdT)
        XCTAssertEqual(MethodChoice.allCases.count, 17)
        // an output file of an earlier version keeps its title
        XCTAssertEqual(MethodChoice.title(of: "CISD(T)"), "CISD(T)")
    }

    func testAnalyticWording() {
        XCTAssertEqual(SidebarView.analyticMethodTitle, "Analytic Solution")
        // the job keeps its name of 28.0 (only the method was renamed)
        XCTAssertEqual(SidebarView.exactJobTitle, "Exact solution of the Schrödinger equation")
    }

    // MARK: Results of the spin-orbital engine

    func testMP2ResultOnItsPage() throws {
        let c = try XCTUnwrap(try Fixtures.output("o2-ump2-sto3g.json").correlated)
        XCTAssertEqual(c.page, .mollerPlesset)
        XCTAssertEqual(c.terms?.map(\.latexLabel), ["E^{(2)}"])
        XCTAssertEqual(c.amplitudes?.map(\.latexName), ["T_1^{(1)}", "T_2^{(1)}"])
        // O₂ (triplet)/STO-3G: 9 α and 7 β electrons in 10 orbitals: 9·1 + 7·3 singles; doubles
        // 36·0 (αα) + 21·3 (ββ) + 9·7·1·3 (αβ)
        XCTAssertEqual(c.amplitudes?.map(\.count), [30, 252])
        XCTAssertEqual(c.stages.count, 1)
        XCTAssertEqual(c.stages.first?.steps.count, c.iterations)
        XCTAssertEqual(try XCTUnwrap(c.history?.last?.totalEnergy), c.totalEnergy, accuracy: 1e-9)
        XCTAssertNil(c.referenceWeight, "CI only")
    }

    /// The result of a file without amplitudes and iterations still opens.
    func testCorrelatedResultWithoutTheNewFields() throws {
        let json = #"{"method":"CISD(T)","label":"CISD(T)","reference":"RHF","converged":true,"iterations":17,"#
            + #""referenceEnergy":-74.96,"correlationEnergy":-0.05,"totalEnergy":-75.01,"#
            + #""terms":[{"label":"E_c (CI correlation)","value":-0.049},{"label":"E[4]_T","value":-0.002},{"label":"E[5]_ST","value":0.001}]}"#
        let c = try JSONDecoder().decode(PsiLabCorrelated.self, from: Data(json.utf8))
        XCTAssertNil(c.amplitudes)
        XCTAssertNil(c.history)
        XCTAssertEqual(c.stages.count, 0)
        XCTAssertEqual(c.page, .configurationInteraction)
        XCTAssertEqual(c.baseTitle, "CISD")
        XCTAssertEqual(c.terms?.map(\.latexLabel),
                       ["Correlation energy (iterations)", "Triples E_T^{[4]}", "Singles–triples E_{ST}^{[5]}"])
    }

    func testPagesOfTheOtherMethods() throws {
        func result(_ method: String) throws -> PsiLabCorrelated {
            let json = #"{"method":"\#(method)","converged":true,"iterations":1,"referenceEnergy":-1,"correlationEnergy":0,"totalEnergy":-1,"#
                + #""amplitudes":[{"name":"C1","rank":1,"count":2,"norm":0.6},{"name":"C2","rank":2,"count":1,"norm":0.8}]}"#
            return try JSONDecoder().decode(PsiLabCorrelated.self, from: Data(json.utf8))
        }
        for method in MethodChoice.allCases where method != .hf && method != .fci {
            let page = try result(method.rawValue).page
            XCTAssertTrue(page.methods.contains(method), "\(method.rawValue) is on the page \(page.rawValue)")
        }
        XCTAssertEqual(try XCTUnwrap(try result("CISD").referenceWeight), 0.5, accuracy: 1e-12)   // 1/(1 + 0.36 + 0.64)
        XCTAssertEqual(try result("CISD").amplitudes?.map(\.excitation), ["single", "double"])
    }

    // MARK: Shell overview

    func testColumnsOfTheShellOverview() {
        XCTAssertEqual(HydrogenOrbital.column(n: 3, l: 2, real: false).map(\.m), [-2, -1, 0, 1, 2])
        XCTAssertEqual(HydrogenOrbital.column(n: 2, l: 1, real: true).map(\.latexName), ["2p_{y}", "2p_{z}", "2p_{x}"])
        for n in 1...HydrogenOrbital.maxN {
            for real in [true, false] {
                let all = (0..<n).flatMap { HydrogenOrbital.column(n: n, l: $0, real: real) }
                XCTAssertEqual(all.count, n * n)
                XCTAssertEqual(Set(all), Set(HydrogenOrbital.shell(n, real: real, Z: 1)))
            }
        }
    }

    /// The colour law of the notebook: hue = (z − z_min)/(z_max − z_min), saturation and brightness 1.
    func testHeightColours() {
        func check(_ h: Double, _ r: Float, _ g: Float, _ b: Float, line: UInt = #line) {
            let c = HydrogenColors.hue(h)
            XCTAssertEqual(c.0, r, accuracy: 1e-6, line: line)
            XCTAssertEqual(c.1, g, accuracy: 1e-6, line: line)
            XCTAssertEqual(c.2, b, accuracy: 1e-6, line: line)
        }
        check(0, 1, 0, 0)
        check(1.0 / 6, 1, 1, 0)
        check(1.0 / 3, 0, 1, 0)
        check(0.5, 0, 1, 1)
        check(2.0 / 3, 0, 0, 1)
        check(5.0 / 6, 1, 0, 1)
        check(1, 1, 0, 0)
        let mesh = OrbitalMesh(positions: [0, 0, -3, 0, 1, 0, 1, 0, 3], normals: [0, 0, 1, 0, 0, 1, 0, 0, 1], indices: [0, 1, 2])
        let s = HydrogenSurfaces(positive: mesh, negative: OrbitalMesh(), halfWidth: 4, maxDensity: 1)
        let colored = HydrogenMeshes.surface(s, coloring: .height)
        XCTAssertEqual(colored.count, 1)
        XCTAssertEqual(colored[0].colors, [1, 0, 0, 1, 0, 1, 1, 1, 1, 0, 0, 1], "bottom red, middle cyan, top red")
        XCTAssertNil(colored[0].sign)
        XCTAssertEqual(HydrogenMeshes.surface(s, coloring: .sign).map(\.sign), [.positive])
        XCTAssertEqual(HydrogenMeshes.reach(colored), 3)
    }

    /// −10, 0, 10 in the box of ±18 bohr (n = 3) and −20, 0, 20 in that of ±32 bohr, as in the notebook.
    func testTickMarksOfTheBox() {
        let steps = (1...10).map { HydrogenSceneBuilder.tickStep(half: Double(2 * $0 * $0)) }
        XCTAssertEqual(steps, [1, 5, 10, 20, 20, 50, 50, 100, 100, 100])
    }
}
