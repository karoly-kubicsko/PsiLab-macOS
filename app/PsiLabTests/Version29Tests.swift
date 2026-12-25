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
        #"\left[-\frac{\hbar^2}{2 m_\mathrm{e}}\,\nabla^2 - \frac{Z e^2}{4\pi\varepsilon_0 r}\right]\Psi(r,\vartheta,\varphi) = E\,\Psi(r,\vartheta,\varphi)"#,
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

    /// Every character of the tree as it is drawn (italic letters are the Mathematical Italic of Unicode).
    private func drawn(_ node: MathNode) -> String {
        switch node {
        case .symbol(let s, _), .function(let s), .unknown(let s): return s
        case .row(let items): return items.map(drawn).joined()
        case .fraction(let a, let b): return drawn(a) + drawn(b)
        case .root(let a), .delimited(_, _, let a), .accent(let a, _): return drawn(a)
        case .script(let base, let sub, let sup): return drawn(base) + (sub.map(drawn) ?? "") + (sup.map(drawn) ?? "")
        default: return ""
        }
    }

    /// The imaginary unit, the quantum numbers and the orbital letters are upright.
    func testQuantumNumbersAndTheImaginaryUnitAreUpright() throws {
        // 𝑖, 𝑛, 𝑙, 𝑚, 𝑑, 𝑠, 𝑝, 𝑔, 𝑢, 𝜎, 𝜋
        let italic: Set<Unicode.Scalar> = ["\u{1D456}", "\u{1D45B}", "\u{1D459}", "\u{1D45A}", "\u{1D451}", "\u{1D460}",
                                           "\u{1D45D}", "\u{1D454}", "\u{1D462}", "\u{1D70E}", "\u{1D70B}"]
        let states = try Fixtures.decode(H2PlusStates.self, "h2plus-states-r2.json")
        let labels = states.states.flatMap { [$0.latex, $0.termLatex] }
        XCTAssertFalse(labels.isEmpty)
        for latex in labels {
            let tree = MathLaTeX.parse(latex)
            XCTAssertEqual(tree.unknownCommands, [], latex)
            XCTAssertTrue(italic.isDisjoint(with: drawn(tree).unicodeScalars), latex)
        }
        for latex in closedForms {
            // π is the number here, italic as in LaTeX
            let letters = drawn(MathLaTeX.parse(latex)).unicodeScalars.filter { $0 != "\u{1D70B}" }
            XCTAssertTrue(italic.isDisjoint(with: letters), latex)
        }
        // the switch: upright m and i, italic φ; the plain text (accessibility) as before
        let exponential = MathLaTeX.parse(#"e^{\mathrm{im}\varphi}"#)
        XCTAssertEqual(drawn(exponential), "\u{1D452}im\u{1D711}")
        XCTAssertEqual(MathLaTeX.parse(#"\uppi_x"#).plain, MathLaTeX.parse(#"\pi_x"#).plain)
        // the mass of the electron and an index stay italic
        XCTAssertTrue(drawn(MathLaTeX.parse(#"m_\mathrm{e} t_i^a"#)).unicodeScalars.contains("\u{1D45A}"))
    }

    /// The nodes and the maximum of the radial density between the plotted points.
    func testRadialNodesAndMaximumAreExact() throws {
        func features(n: Int, l: Int, Z: Int) throws -> RadialFeatures {
            let end = (n < 5 ? 25.3 : 76.9) / Double(Z)
            let r = (0..<600).map { Double($0) * end / 599 }
            return RadialFeatures(r: r, R: try PsiLabEngine.hydrogenRadial(n: n, l: l, r: r, Z: Z)) {
                (try? PsiLabEngine.hydrogenRadial(n: n, l: l, r: $0, Z: Z)) ?? []
            }
        }
        let root3 = 3.0.squareRoot()
        let exact: [(n: Int, l: Int, maximum: Double, nodes: [Double])] = [
            (1, 0, 1, []), (2, 0, 3 + 5.0.squareRoot(), [2]), (2, 1, 4, []),
            (3, 0, 13.0740329, [(9 - 3 * root3) / 2, (9 + 3 * root3) / 2]), (3, 2, 9, []),
            // the roots of the polynomials of R and of d(rR)/dr with 50 digits; here ⟨r⟩ = 37.5 lies left of the maximum
            (5, 0, 39.9231294, [1.8582298, 6.4290875, 14.3279469, 27.3847358]),
        ]
        for Z in [1, 2] {
            for e in exact {
                let f = try features(n: e.n, l: e.l, Z: Z)
                XCTAssertEqual(f.maximum * Double(Z), e.maximum, accuracy: 2e-6, "n = \(e.n), l = \(e.l), Z = \(Z)")
                XCTAssertEqual(f.nodes.count, e.nodes.count)
                for (a, b) in zip(f.nodes, e.nodes) { XCTAssertEqual(a * Double(Z), b, accuracy: 1e-6) }
            }
        }
    }

    /// The r axis of the radial charts is given (0 … a round value, a mark at its end): Charts widened its own for a
    /// label left of its line.
    func testRadialAxisEndsAtAMark() {
        // the ends of the curves of n = 1 … 10 (H), He⁺ 1s, Ar¹⁷⁺ 1s, and a value that is round already
        let axes: [(curve: Double, end: Double, step: Double)] = [
            (5.8995, 6, 2), (16.7216, 20, 5), (32.2247, 40, 10), (52.3074, 60, 10), (76.9119, 80, 20), (105.9453, 120, 20),
            (139.4497, 150, 50), (177.3691, 200, 50), (219.7770, 250, 50), (266.3548, 300, 50), (2.9497, 3, 1),
            (0.3277, 0.4, 0.1), (6, 6, 2),
        ]
        for a in axes {
            let axis = AxisSteps.fromZero(to: a.curve)
            XCTAssertEqual(axis.end, a.end, accuracy: 1e-9, "\(a.curve)")
            XCTAssertEqual(axis.step, a.step, accuracy: 1e-9, "\(a.curve)")
            let marks = AxisSteps.ticks(0...axis.end, step: axis.step)
            XCTAssertEqual(marks.first, 0)
            XCTAssertEqual(marks.last ?? 0, axis.end, accuracy: 1e-9)
            XCTAssertTrue((4...8).contains(marks.count), "\(marks)")
        }
        XCTAssertGreaterThan(AxisSteps.fromZero(to: 0).end, 0)
    }

    /// The axes of the shell pictures: opaque and different from the background in both appearances.
    func testAxesOfThePicturesAreVisible() throws {
        for dark in [false, true] {
            let background = try XCTUnwrap(HydrogenSceneBuilder.resolved(.textBackgroundColor, dark: dark).usingColorSpace(.sRGB))
            for color in [NSColor.secondaryLabelColor, .labelColor] {
                let c = try XCTUnwrap(HydrogenSceneBuilder.opaque(color, dark: dark).usingColorSpace(.sRGB))
                XCTAssertEqual(c.alphaComponent, 1, accuracy: 1e-6)
                XCTAssertGreaterThan(abs(c.redComponent - background.redComponent), 0.3)
            }
        }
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
        XCTAssertEqual(MethodChoice.allCases.count, 24)   // 17, and the seven string-based methods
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

    // MARK: MP6 and five- and six-fold excitations (the string-based code)

    func testNewMethodsOfTheMenu() {
        XCTAssertEqual(MethodsPage.mollerPlesset.methods.map(\.rawValue), ["MP2", "MP3", "MP4", "MP5", "MP6"])
        XCTAssertEqual(MethodsPage.configurationInteraction.methods.map(\.rawValue),
                       ["CISD", "CISDT", "CISDTQ", "CISDTQ5", "CISDTQ56"])
        XCTAssertEqual(MethodsPage.quadraticCI.methods.map(\.rawValue),
                       ["QCISD", "QCISD(T)", "QCISDT", "QCISDTQ", "QCISDTQ5", "QCISDTQ56"])
        XCTAssertEqual(MethodsPage.coupledCluster.methods.map(\.rawValue),
                       ["CCSD", "CCSD(T)", "CCSDT", "CCSDTQ", "CCSDTQ5", "CCSDTQ56"])
        XCTAssertTrue(MethodChoice.ccsdtq5.isCoupledCluster && MethodChoice.ccsdtq56.isCoupledCluster)
        XCTAssertFalse(MethodChoice.qcisdtq56.isCoupledCluster || MethodChoice.cisdtq5.isCoupledCluster)
        XCTAssertEqual(MethodChoice(name: "ccsdtq56"), .ccsdtq56, "launch arguments")
        XCTAssertEqual(MethodsPage.coupledCluster.choiceText,
                       "Choose CCSD, CCSD(T), CCSDT, CCSDTQ, CCSDTQ5 or CCSDTQ56 in the sidebar and press Run.")
        XCTAssertEqual(Set(MethodChoice.allCases.map(\.explanation)).count, MethodChoice.allCases.count, "a text for every method")
        XCTAssertNil(SavedMolecule.gaussianMethod("MP6"), "Gaussian has no keyword")
        XCTAssertNil(SavedMolecule.gaussianMethod("UCCSDTQ5"))
    }

    /// 29.0: every correlated method has an analytic Hessian on every reference (28.0: not closed-shell CCSDT, CCSDTQ).
    func testAnalyticHessiansOfEveryMethod() {
        let m = TestModels.fresh()
        for (molecule, multiplicity) in [(MoleculeChoice.h2o, 1), (.h2o, 3)] {
            m.molecule = molecule
            m.multiplicity = multiplicity
            for method in MethodChoice.allCases {
                m.method = method
                XCTAssertEqual(m.hasAnalyticCorrelatedHessian, method != .hf, "\(method.rawValue), multiplicity \(multiplicity)")
            }
        }
    }

    func testMP6Result() throws {
        let out = try Fixtures.output("h2o-mp6-sto3g.json")
        let c = try XCTUnwrap(out.correlated)
        XCTAssertEqual(c.page, .mollerPlesset)
        XCTAssertEqual(c.terms?.map(\.latexLabel), ["E^{(2)}", "E^{(3)}", "E^{(4)}", "E^{(5)}", "E^{(6)}"])
        XCTAssertEqual(c.stages.count, 5, "the orders 1 to 5 of the wave function")
        XCTAssertEqual(c.referenceEnergy + (c.terms ?? []).reduce(0) { $0 + $1.value }, c.totalEnergy, accuracy: 1e-9)
        XCTAssertEqual(try XCTUnwrap(c.history?.last?.totalEnergy), c.totalEnergy, accuracy: 1e-9)
        let e = try XCTUnwrap(out.estimate?.correlated)
        XCTAssertEqual(e.method, "MP6")
        XCTAssertEqual(e.engine, "string-based")
        XCTAssertGreaterThan(try XCTUnwrap(e.determinants), 0)
        XCTAssertGreaterThan(e.memoryMB, 0)
        XCTAssertTrue(e.feasible)
        // MP2 energies have neither determinants nor iterations
        let mp2 = try XCTUnwrap(try Fixtures.output("o2-ump2-sto3g.json").estimate?.correlated)
        XCTAssertEqual(mp2.method, "UMP2")
        XCTAssertNil(mp2.determinants)
        XCTAssertEqual(mp2.integralPasses, 1)
        XCTAssertEqual(mp2.engine, "integrals (ia|jb)")
    }

    /// Open shell; the page of coupled cluster shows it as one energy, not as a (T) method.
    func testCoupledClusterWithSixFoldExcitations() throws {
        let c = try XCTUnwrap(try Fixtures.output("nh2-uccsdtq56-sto3g.json").correlated)
        XCTAssertEqual(c.title, "UCCSDTQ56")
        XCTAssertEqual(c.page, .coupledCluster)
        XCTAssertEqual(c.terms?.count, 1)
        XCTAssertEqual(c.amplitudes?.map(\.excitation), ["single", "double", "triple", "quadruple", "quintuple", "sextuple"])
        XCTAssertEqual(c.amplitudes?.map(\.latexName), ["T_1", "T_2", "T_3", "T_4", "T_5", "T_6"])
        let amplitudes = try XCTUnwrap(c.amplitudes)
        // NH2/STO-3G: 5 alpha and 4 beta electrons in 7 orbitals: at most 2 + 3 excitations: C(5,2) C(2,2) C(4,3) C(3,3)
        XCTAssertEqual(amplitudes[4].count, 40)
        XCTAssertGreaterThan(amplitudes[4].norm, 0)
        XCTAssertEqual(amplitudes[5].count, 0)
        XCTAssertEqual(amplitudes[5].normText, "0.000000")
        XCTAssertEqual(PsiLabCorrelatedAmplitudes(name: "T5", rank: 5, count: 1, norm: 0.0000123).normText, "1.230e-05")
        XCTAssertEqual(PsiLabCorrelatedAmplitudes(name: "T2", rank: 2, count: 1, norm: 0.123456789).normText, "0.123457")
    }

    /// 29.0: the sextuple-zeta sets: after 5Z in every Dunning family, with their sources.
    func testSextupleZetaSets() {
        XCTAssertEqual(BasisSets.all.count, 48)
        XCTAssertEqual(Set(BasisSets.all).count, 48)
        let dunning = BasisSets.families.filter { $0.title.hasPrefix("Dunning") }
        XCTAssertEqual(dunning.map(\.names.last), ["cc-pV6Z", "aug-cc-pV6Z", "cc-pCV6Z", "aug-cc-pCV6Z"])
        XCTAssertTrue(dunning.allSatisfy { $0.names.count == 5 })
        XCTAssertEqual(BasisSets.source("cc-pV6Z"), "basissetexchange.org")
        XCTAssertEqual(BasisSets.source("aug-cc-pCV5Z"), "basissetexchange.org")
        XCTAssertEqual(BasisSets.source("cc-pCV6Z"), "ccRepo and the EMSL library")
        XCTAssertEqual(BasisSets.source("aug-cc-pCV6Z"), "ccRepo and the EMSL library")
        // the files are in the app, and the table of identical sets knows them; H: cc-pCV6Z is cc-pV6Z
        for name in dunning.compactMap(\.names.last) {
            XCTAssertTrue(FileManager.default.fileExists(atPath: BasisSets.directory + "/" + name.lowercased() + ".gbs"), name)
            XCTAssertNotNil(BasisIdentity.groups[name]?["O"])
            XCTAssertNil(BasisIdentity.groups[name]?["Li"], "no sextuple-zeta set for Li")
        }
        XCTAssertEqual(BasisIdentity.groups["cc-pCV6Z"]?["H"], BasisIdentity.groups["cc-pV6Z"]?["H"])
        XCTAssertNotEqual(BasisIdentity.groups["cc-pCV6Z"]?["O"], BasisIdentity.groups["cc-pV6Z"]?["O"])
    }

    /// 29.0: an MP2 energy, computed without iterations, with a memory limit of 100 MB
    func testMP2Energy() throws {
        let out = try Fixtures.output("h2o-mp2-ccpvtz-100mb.json")
        XCTAssertEqual(out.basis?.functions, 58)
        let c = try XCTUnwrap(out.correlated)
        XCTAssertEqual(c.page, .mollerPlesset)
        XCTAssertEqual(c.integralPasses, 1)
        XCTAssertEqual(c.terms?.map(\.latexLabel), ["E^{(2)}"])
        XCTAssertEqual(c.referenceEnergy + c.correlationEnergy, c.totalEnergy, accuracy: 1e-10)
        let e = try XCTUnwrap(out.estimate?.correlated)
        XCTAssertEqual(e.integralPasses, 1)
        XCTAssertNil(e.determinants)
        XCTAssertLessThan(e.memoryMB, 100)
        // the other codes have no passes
        let mp6 = try XCTUnwrap(try Fixtures.output("h2o-mp6-sto3g.json").correlated)
        XCTAssertNil(mp6.integralPasses)
        // it has no iterations to show
        XCTAssertEqual(c.convergenceText, "computed directly, no iterations")
        XCTAssertEqual(mp6.convergenceText, "yes (\(mp6.iterations) iterations)")
    }

    /// 29.0: Copy Summary as Text contains MPn, CI, QCI and open-shell coupled cluster.
    func testSummaryOfCorrelatedMethods() throws {
        func lines(_ fixture: String) throws -> [String] {
            let m = TestModels.fresh()
            m.result = try Fixtures.output(fixture)
            return try XCTUnwrap(m.summaryText()).components(separatedBy: "\n")
        }
        let mp6 = try lines("h2o-mp6-sto3g.json")
        XCTAssertTrue(mp6.contains("MP6"))
        XCTAssertEqual(mp6.filter { $0.hasPrefix("  E(") }.count, 5)
        let cc = try lines("nh2-uccsdtq56-sto3g.json")
        XCTAssertTrue(cc.contains("UCCSDTQ56"))
        XCTAssertTrue(cc.contains { $0.hasPrefix("  T1 diagnostic:") })
        XCTAssertFalse(cc.contains { $0.hasPrefix("  correlation:") }, "one term: not listed separately")
        let rhf = try lines("h2o-rhf-ccpvdz.json")
        XCTAssertFalse(rhf.contains { $0.hasPrefix("  correlation energy:") }, "unchanged")
    }

    // MARK: Full-CI of open shells

    /// 29.0: the Full-CI pages and the summary name the reference of the calculation (28.0: "RHF" for UHF and ROHF too).
    func testFullCINamesItsReference() throws {
        let fullCI = PsiLabFullCI(converged: true, iterations: 14, totalEnergy: -147.7440354691, electronicEnergy: -175.8,
                                  correlationEnergy: -0.1118684, S2: 2, hfWeight: 0.93387, orbitals: 10, alphaElectrons: 9,
                                  betaElectrons: 7, alphaStrings: 10, betaStrings: 120, determinants: 1200,
                                  leadingDeterminants: [], naturalOccupations: [], history: [], transformSeconds: 0,
                                  ciSeconds: 0)
        func summary(_ fixture: String) throws -> (output: PsiLabOutput, lines: [String]) {
            var out = try Fixtures.output(fixture)
            out.fullCI = fullCI
            let m = TestModels.fresh()
            m.result = out
            return (out, try XCTUnwrap(m.summaryText()).components(separatedBy: "\n"))
        }
        let rhf = try summary("h2o-rhf-ccpvdz.json")
        XCTAssertEqual(rhf.output.fullCILabels.determinant, "RHF determinant")
        XCTAssertEqual(rhf.output.fullCILabels.lowest, "RHF")
        XCTAssertEqual(rhf.output.fullCILabels.orbitals, "RHF")
        XCTAssertTrue(rhf.lines.contains("  RHF determinant:      |C_0|^2 = 0.933870"), "unchanged")
        let rohf = try summary("o2-rohf-sto3g.json")
        XCTAssertEqual(rohf.output.fullCILabels.determinant, "ROHF determinant")
        XCTAssertEqual(rohf.output.fullCILabels.lowest, "ROHF")
        XCTAssertTrue(rohf.lines.contains("  ROHF determinant:     |C_0|^2 = 0.933870"))
        let uhf = try summary("o2-ump2-sto3g.json")
        XCTAssertEqual(uhf.output.fullCILabels.determinant, "determinant of the UHF α orbitals")
        XCTAssertEqual(uhf.output.fullCILabels.lowest, "0", "it is not the UHF determinant")
        XCTAssertEqual(uhf.output.fullCILabels.orbitals, "UHF α")
        XCTAssertTrue(uhf.lines.contains("  UHF alpha orbitals:   |C_0|^2 = 0.933870"))
        XCTAssertNil(uhf.output.fullCI?.stateLabel, "results of earlier versions have no representation")
    }

    /// 29.0: Full-CI in configuration state functions: the state, the representations and the orbitals of the CI.
    func testFullCIInConfigurationStateFunctions() throws {
        let out = try Fixtures.output("nh2-fci-uhf-sto3g.json")
        let f = try XCTUnwrap(out.fullCI)
        XCTAssertEqual(f.algorithm, "csf")
        XCTAssertEqual(f.stateLabel, "²B1 of C2v")
        XCTAssertEqual(f.representationChosen, false)
        XCTAssertEqual(f.representations?.map(\.name), ["A1", "A2", "B1", "B2"])
        XCTAssertEqual(f.representations?.map(\.csfs).reduce(0, +), f.csfs, "Weyl–Paldus formula")
        XCTAssertEqual(f.representations?.map(\.determinants).reduce(0, +), f.determinants)
        XCTAssertEqual(f.representations?.first { $0.name == "B1" }?.energy ?? .nan, f.totalEnergy, accuracy: 1e-9)
        XCTAssertEqual(f.degeneratePartners, [])
        XCTAssertNil(f.linearSpecies)
        XCTAssertEqual(f.ciOrbitals?.count, f.orbitals)
        XCTAssertEqual(f.naturalUHF, true)
        XCTAssertEqual(f.history.count, f.iterations)
        XCTAssertEqual(out.fullCILabels.determinant, "UHF determinant", "the weight of the real UHF determinant")
        XCTAssertEqual(out.fullCILabels.orbitals, "UHF natural")
        let m = TestModels.fresh()
        m.result = out
        let lines = try XCTUnwrap(m.summaryText()).components(separatedBy: "\n")
        XCTAssertTrue(lines.contains("  state:                ²B1 of C2v"), lines.joined(separator: "\n"))
        XCTAssertTrue(lines.contains { $0.hasPrefix("  UHF determinant:      |C_0|^2 = ") })
    }

    /// 29.0: the representation and the code are sent for Full-CI only, and only if they are not the defaults.
    func testRequestOfTheRepresentation() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.method = .fci
        var json = try requestJSON(m)
        XCTAssertNil(json["fciIrrep"])
        XCTAssertNil(json["fciAlgorithm"])
        let key = m.estimateKey
        m.fciIrrep = "B1"
        XCTAssertNotEqual(m.estimateKey, key, "a new estimate")
        m.fciDeterminants = true
        json = try requestJSON(m)
        XCTAssertEqual(json["fciIrrep"] as? String, "B1")
        XCTAssertEqual(json["fciAlgorithm"] as? String, "determinants")
        m.method = .ccsd
        json = try requestJSON(m)
        XCTAssertNil(json["fciIrrep"], "not for another method")
        XCTAssertFalse(m.usesFullCI)
        m.job = .optFreqSP
        m.spMethod = .fci
        json = try requestJSON(m)
        XCTAssertEqual(json["fciIrrep"] as? String, "B1", "Full-CI as the single point")
        XCTAssertTrue(m.fciRepresentations.contains("B1"), "the choice stays in the menu while the estimate is computed")
    }

    /// 29.0: the estimate offers the representations of the molecule.
    func testEstimateOffersTheRepresentations() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        m.method = .fci
        m.estimate = try Fixtures.output("estimate-h2o-fci-augccpvtz.json")
        XCTAssertEqual(m.fciRepresentations, ["A1", "A2", "B1", "B2"])
        XCTAssertEqual(m.estimate?.job?.estimate.fciGroup, "C2v")
        let f = try XCTUnwrap(m.estimate?.estimate?.fci)
        XCTAssertEqual(f.group, "C2v")
        XCTAssertGreaterThan(f.csfs ?? 0, 1e14)
        XCTAssertGreaterThan(f.largestDeterminants ?? 0, 2.0e7, "more than the limit of one representation")
    }

    // MARK: SCF

    /// 29.0: the switch from DIIS to the quadratically convergent SCF: the steps, the reason and the text of the pages.
    func testSwitchToTheQuadraticallyConvergentSCF() throws {
        let out = try Fixtures.output("h2o-rhf-switch-ccpvdz.json")
        let rhf = try XCTUnwrap(out.rhf)
        XCTAssertTrue(rhf.converged)
        XCTAssertEqual(rhf.algorithm, "diis")
        let change = try XCTUnwrap(rhf.switchToQC)
        XCTAssertEqual(change.iteration, 4, "scfMaxIter of the fixture; 32 without it")
        XCTAssertEqual(change.reason, "limit")
        XCTAssertLessThan(rhf.totalEnergy, change.startEnergy)
        let usual = try XCTUnwrap(try Fixtures.output("h2o-rhf-ccpvdz.json").rhf)
        XCTAssertEqual(rhf.totalEnergy, usual.totalEnergy, accuracy: 1e-8, "the same solution as without the switch")
        let steps = try XCTUnwrap(rhf.qcSteps)
        XCTAssertEqual(rhf.scfHistory.count, change.iteration + steps)
        XCTAssertEqual(rhf.scfHistory[3].stepText, "DIIS")
        XCTAssertEqual(rhf.scfHistory[0].stepText, "", "no DIIS in the first iteration")
        let last = try XCTUnwrap(rhf.scfHistory.last)
        XCTAssertEqual(last.step, "QC, Newton")
        XCTAssertEqual(last.stepText, "QC, Newton (\(last.fockBuilds ?? 0) Fock builds)")
        XCTAssertEqual(rhf.scfHistory.map { $0.fockBuilds ?? 1 }.reduce(0, +), rhf.fockBuilds)
        XCTAssertEqual(rhf.algorithmText, "DIIS did not converge in 4 iterations; the quadratically convergent SCF (QC) continued from "
                       + "iteration \(change.startIteration) and converged in \(steps) steps")
        let m = TestModels.fresh()
        m.result = out
        let lines = try XCTUnwrap(m.summaryText()).components(separatedBy: "\n")
        XCTAssertTrue(lines.contains { $0.hasPrefix("  SCF algorithm:        DIIS did not converge in 4 iterations; ") })
    }

    func testEDIIS() throws {
        let out = try Fixtures.output("co-rhf-ediis-sto3g.json")
        let rhf = try XCTUnwrap(out.rhf)
        XCTAssertTrue(rhf.converged)
        XCTAssertEqual(rhf.algorithm, "ediis")
        XCTAssertNil(rhf.switchToQC)
        XCTAssertNil(rhf.qcSteps)
        XCTAssertEqual(rhf.algorithmText, "EDIIS and DIIS")
        XCTAssertTrue(rhf.scfHistory.contains { $0.stepText == "EDIIS" })
        XCTAssertTrue(rhf.scfHistory.contains { $0.stepText == "EDIIS+DIIS" })
        XCTAssertEqual(out.input.scfAlgorithm, "ediis")
        XCTAssertEqual(out.input.scfFallback, "none")
    }

    /// The default is EDIIS with DIIS; results of earlier versions, without the new entries, still open.
    func testDefaultSCFAndResultsOfEarlierVersions() throws {
        let rhf = try XCTUnwrap(try Fixtures.output("h2o-rhf-ccpvdz.json").rhf)
        XCTAssertEqual(rhf.algorithm, "ediis")
        XCTAssertEqual(rhf.algorithmText, "EDIIS and DIIS")
        XCTAssertNil(rhf.switchToQC)
        XCTAssertNil(rhf.aufbau)
        XCTAssertTrue(rhf.scfHistory.contains { $0.stepText == "EDIIS+DIIS" })
        // the same result without the entries of 29.0
        let text = try Fixtures.text("h2o-rhf-ccpvdz.json")
        var object = try XCTUnwrap(try JSONSerialization.jsonObject(with: Data(text.utf8)) as? [String: Any])
        var entries = try XCTUnwrap(object["rhf"] as? [String: Any])
        entries["algorithm"] = nil
        entries["fockBuilds"] = nil
        entries["scfHistory"] = try XCTUnwrap(entries["scfHistory"] as? [[String: Any]]).map { step in
            step.filter { $0.key != "step" && $0.key != "fockBuilds" }
        }
        object["rhf"] = entries
        let earlier = try JSONDecoder().decode(PsiLabOutput.self, from: try JSONSerialization.data(withJSONObject: object))
        let old = try XCTUnwrap(earlier.rhf)
        XCTAssertNil(old.algorithm)
        XCTAssertNil(old.algorithmText)
        XCTAssertEqual(old.totalEnergy, rhf.totalEnergy)
        XCTAssertEqual(old.scfHistory.last { $0.diis }?.stepText, "DIIS")
    }

    func testTextsOfTheQuadraticallyConvergentSCF() throws {
        var rhf = try XCTUnwrap(try Fixtures.output("h2o-rhf-switch-ccpvdz.json").rhf)
        rhf.converged = false
        rhf.qcFailure = "not converged after 100 steps"
        XCTAssertEqual(rhf.algorithmText?.hasSuffix("and did not converge either (not converged after 100 steps)"), true)
        rhf.switchToQC = PsiLabSCFSwitch(iteration: 18, reason: "stall", startIteration: 3, startEnergy: -111.7)
        XCTAssertEqual(rhf.algorithmText?.hasPrefix("DIIS stalled after 18 iterations; "), true)
        rhf.converged = true
        rhf.switchToQC = nil
        rhf.algorithm = "qc"
        rhf.qcSteps = 1
        XCTAssertEqual(rhf.algorithmText, "Quadratically convergent (QC), 1 step")
        XCTAssertEqual(PsiLabRHFIteration(iteration: 2, totalEnergy: -1, deltaE: 0, gradient: 0.1, diis: false, step: "QC, start", fockBuilds: 1).stepText,
                       "QC, start (1 Fock build)")
    }

    /// The settings are sent only if they are not the defaults, with every method.
    func testRequestOfTheSCFAlgorithm() throws {
        let m = TestModels.fresh()
        m.molecule = .h2o
        for method in [MethodChoice.hf, .ccsd] {
            m.method = method
            m.scfAlgorithm = .ediis
            m.scfSwitchesToQC = true
            var json = try requestJSON(m)
            XCTAssertNil(json["scfAlgorithm"])
            XCTAssertNil(json["scfFallback"])
            let key = m.estimateKey
            m.scfAlgorithm = .diis
            XCTAssertNotEqual(m.estimateKey, key, "a new estimate")
            m.scfSwitchesToQC = false
            json = try requestJSON(m)
            XCTAssertEqual(json["scfAlgorithm"] as? String, "diis")
            XCTAssertEqual(json["scfFallback"] as? String, "none")
            m.scfAlgorithm = .qc
            json = try requestJSON(m)
            XCTAssertEqual(json["scfAlgorithm"] as? String, "qc")
            XCTAssertNil(json["scfFallback"], "QC from the start has nothing to switch to")
        }
        XCTAssertEqual(SCFAlgorithm.allCases.map(\.title), ["EDIIS and DIIS", "DIIS", "Quadratically convergent"])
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

    /// The colours of the complex functions: hue = (z − z_min)/(z_max − z_min), saturation and brightness 1.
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
    }
}
