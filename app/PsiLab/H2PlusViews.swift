//
//  H2PlusViews.swift
//  PsiLab
//
//  ΨLab 27.0: the hydrogen molecule ion H₂⁺ solved exactly (Born–Oppenheimer approximation) in prolate
//  spheroidal (elliptic) coordinates after the literature (Burrau 1927; Hylleraas 1931; Jaffé 1934;
//  Baber and Hassé 1935;
//  Bates, Ledsham and Stewart 1953; Hunter and Pritchard 1967; Madsen and Peek 1971; Scott,
//  Aubert-Frécon and Grotendorst 2006). The numbers come from the backend (backend/src/h2plus.cpp).
//  - the Summary (job "Exact solution of the Schrödinger equation", method "Analytic Solution"):
//    the Hamiltonian, the coordinates, the separation of the variables, the method of solution, the
//    states at the R of the sidebar, the potential-energy curves with R_e and D_e, the minimal-basis
//    LCAO-MO for comparison, the correlation with the united and separated atoms;
//  - Methods ▸ Analytic: R and the state, the curves, X(ξ) and Y(η), ψ along the axis, ψ in the plane
//    through the nuclei and the |ψ|² surface in 3D.
//

import SwiftUI
import Charts
import AppKit

/// The inputs and results of the H₂⁺ pages (kept by the AppModel, so they survive a change of tab).
@Observable
final class H2PlusViewState {
    var selected: H2PlusStateID = .ground
    var phi: H2PlusPhi = .cos
    /// the density of the surface: factor × 0.05/n⁶ (n of the united atom), as for the H atom
    var logDensityFactor = 0.0
    var quality: HydrogenQuality = .normal
    var showLCAO = true

    /// the states at `states.R`
    var states: H2PlusStates?
    var statesProblem: String?
    /// the potential-energy curves (independent of R)
    var curves: H2PlusCurves?
    var curvesProblem: String?
    var curvesRunning = false

    static let curveRmin = 0.4
    static let curveRmax = 14.0
    static let curvePoints = 140

    var densityFactor: Double { pow(10, logDensityFactor) }
    func density(unitedN n: Int) -> Double { densityFactor * 0.05 / pow(Double(max(1, n)), 6) }

    /// the chosen state at R (if computed)
    var chosen: H2PlusState? { states?.states.first { $0.stateID == selected } }
    var ground: H2PlusState? { states?.states.first { $0.stateID == .ground } }

    /// The states at R (bohr): computed off the main thread, kept until R changes.
    func loadStates(R: Double) async {
        if let s = states, abs(s.R - R) < 1e-12 { return }
        do {
            let result = try await Task.detached(priority: .userInitiated) {
                try PsiLabEngine.h2plusStates(R: R, maxN: 4)
            }.value
            if Task.isCancelled { return }
            states = result
            statesProblem = nil
        } catch {
            if !Task.isCancelled { statesProblem = error.localizedDescription }
        }
    }

    /// The curves of the default states (once per session).
    func loadCurves() async {
        guard curves == nil, !curvesRunning else { return }
        curvesRunning = true
        defer { curvesRunning = false }
        let (lo, hi, points) = (H2PlusViewState.curveRmin, H2PlusViewState.curveRmax, H2PlusViewState.curvePoints)
        do {
            let result = try await Task.detached(priority: .userInitiated) {
                try PsiLabEngine.h2plusCurves(states: H2PlusStateID.curveDefaults, Rmin: lo, Rmax: hi, points: points)
            }.value
            curves = result
            curvesProblem = nil
        } catch {
            curvesProblem = error.localizedDescription
        }
    }
}

// MARK: - Shared pieces

/// One point of a curve of the charts.
private struct H2PlusPoint: Identifiable {
    let id: Int
    let x: Double
    let y: Double
    let series: String
    let dashed: Bool
}

private enum H2PlusFormat {
    static func e(_ v: Double, _ digits: Int = 10) -> String {
        IonData.minus(String(format: "%.\(digits)f", v))
    }
    static let ev = HydrogenSpectrum.hartreeToEV
}

/// The potential-energy curves E(R) = E_el(R) + 1/R of the states, the LCAO curves
/// (dashed), the dissociation limit −0.5 E_h and the R of the sidebar.
private struct H2PlusCurveChart: View {
    var curves: H2PlusCurves
    var R: Double
    var selected: H2PlusStateID?
    var showLCAO: Bool
    var yRange: ClosedRange<Double> = -0.65...0.15

    private var points: [H2PlusPoint] {
        var out: [H2PlusPoint] = []
        var id = 0
        let lo = yRange.lowerBound - 0.2, hi = yRange.upperBound + 0.2
        for c in curves.curves {
            for (k, r) in curves.R.enumerated() where k < c.total.count {
                let e = c.total[k]
                guard e >= lo, e <= hi else { continue }
                out.append(H2PlusPoint(id: id, x: r, y: e, series: c.stateID.labelText, dashed: false))
                id += 1
            }
        }
        if showLCAO, let l = curves.lcao {
            let sets: [(String, [Double])] = [("LCAO σ_g (ζ = 1)", l.bonding), ("LCAO σ_u (ζ = 1)", l.antibonding),
                                              ("LCAO σ_g (ζ optimised)", l.optimised)]
            for (name, values) in sets {
                for (k, r) in curves.R.enumerated() where k < values.count {
                    let e = values[k]
                    guard e >= lo, e <= hi else { continue }
                    out.append(H2PlusPoint(id: id, x: r, y: e, series: name, dashed: true))
                    id += 1
                }
            }
        }
        return out
    }

    private static let palette: [Color] = [.blue, .green, .orange, .purple, .red, .cyan, .yellow, .brown, .pink, .indigo]

    var body: some View {
        let pts = points
        // the curves in the order of the legend, each once
        let names = pts.reduce(into: [String]()) { if !$0.contains($1.series) { $0.append($1.series) } }
        let colors = names.indices.map { H2PlusCurveChart.palette[$0 % H2PlusCurveChart.palette.count] }
        Chart {
            ForEach(pts) { p in
                LineMark(x: .value("R (bohr)", p.x), y: .value("E (E_h)", p.y), series: .value("curve", p.series))
                    .foregroundStyle(by: .value("curve", p.series))
                    .lineStyle(StrokeStyle(lineWidth: p.dashed ? 1.4 : 2.2, dash: p.dashed ? [5, 3] : []))
            }
            RuleMark(y: .value("H(1s) + H⁺", -0.5))
                .foregroundStyle(Color.secondary.opacity(0.7))
                .lineStyle(StrokeStyle(lineWidth: 1, dash: [2, 3]))
                .annotation(position: .bottom, alignment: .trailing) {
                    Text("H(1s) + H⁺").font(.caption2).foregroundStyle(.secondary)
                }
            RuleMark(y: .value("H(n = 2) + H⁺", -0.125))
                .foregroundStyle(Color.secondary.opacity(0.5))
                .lineStyle(StrokeStyle(lineWidth: 1, dash: [2, 3]))
            // 29.0: the label at R = 3.75 bohr, where no curve passes below the line; at the right end the curve of
            // 3dσ_g went through it
            PointMark(x: .value("R", 3.75), y: .value("H(n = 2) + H⁺", -0.125))
                .symbolSize(1)
                .foregroundStyle(Color.clear)
                .annotation(position: .bottom) {
                    Text("H(n = 2) + H⁺").font(.caption2).foregroundStyle(.secondary)
                }
            RuleMark(x: .value("R", R))
                .foregroundStyle(Color.accentColor.opacity(0.8))
                .lineStyle(StrokeStyle(lineWidth: 1.2))
                .annotation(position: .top, alignment: .leading) {
                    Text(String(format: "R = %.3f", R)).font(.caption2).foregroundStyle(Color.accentColor)
                }
            ForEach(curves.curves.filter { $0.Re != nil && ($0.Ee ?? 1) <= yRange.upperBound }, id: \.label) { c in
                PointMark(x: .value("R_e", c.Re ?? 0), y: .value("E_e", c.Ee ?? 0))
                    .symbolSize(c.stateID == selected ? 60 : 30)
                    .foregroundStyle(Color.primary)
            }
        }
        .chartForegroundStyleScale(domain: names, range: colors)
        // 29.0: a legend with real subscripts (the automatic one showed "1sσg")
        .chartLegend(position: .bottom, alignment: .leading, spacing: 8) {
            LazyVGrid(columns: [GridItem(.adaptive(minimum: 124), spacing: 10, alignment: .leading)], alignment: .leading, spacing: 4) {
                ForEach(Array(zip(names, colors)), id: \.0) { name, color in
                    HStack(spacing: 5) {
                        Circle().fill(color).frame(width: 7, height: 7)
                        LaTeX.text(name, size: 10).foregroundStyle(.secondary)
                    }
                }
            }
        }
        .chartXScale(domain: 0...H2PlusViewState.curveRmax)
        .chartYScale(domain: yRange)
        .chartXAxisLabel("R (bohr)")
        .chartYAxisLabel { LaTeX.text("E = E_{el} + 1/R (E_h)", size: 10) }
        .chartPlotStyle { $0.clipped() }
        .frame(minHeight: 360)
        // one accessibility element instead of one per point (≈ 1400 LineMarks): VoiceOver reads the
        // label, and the accessibility tree of the page stays small
        .accessibilityElement(children: .ignore)
        .accessibilityLabel("Potential-energy curves of H₂⁺")
    }
}

/// A table of the states at R.
private struct H2PlusStateTable: View {
    var states: [H2PlusState]
    var selected: H2PlusStateID?
    var onSelect: ((H2PlusStateID) -> Void)?

    var body: some View {
        Grid(alignment: .trailing, horizontalSpacing: 16, verticalSpacing: 4) {
            GridRow {
                Text("state").gridColumnAlignment(.leading)
                Text("term").gridColumnAlignment(.leading)
                Text("|m|")
                Text("nodes η, ξ")
                LaTeX.text("E_{el} (E_h)", size: 10, weight: .semibold)
                LaTeX.text("E = E_{el} + 1/R (E_h)", size: 10, weight: .semibold)
                Text("E (eV)")
                Text("p")
                Text("λ")
                Text("R → ∞")
            }
            .font(.caption.weight(.semibold))
            .foregroundStyle(.secondary)
            Divider().gridCellUnsizedAxes(.horizontal)
            ForEach(states) { s in
                GridRow {
                    Button {
                        onSelect?(s.stateID)
                    } label: {
                        LaTeX.text(s.labelText, size: 13, weight: s.stateID == selected ? .semibold : .regular)
                    }
                    .buttonStyle(.plain)
                    .disabled(onSelect == nil)
                    .foregroundStyle(s.stateID == selected ? Color.accentColor : Color.primary)
                    LaTeX.text(s.termText, size: 13)
                    Text("\(s.m)")
                    Text("\(s.q), \(s.k)")
                    Text(H2PlusFormat.e(s.energy))
                    Text(H2PlusFormat.e(s.total))
                    Text(H2PlusFormat.e(s.total * H2PlusFormat.ev, 4))
                    Text(String(format: "%.6f", s.p))
                    Text(H2PlusFormat.e(s.lambda, 6))
                    Text("H(\(s.separatedN)) + H⁺")
                        .foregroundStyle(.secondary)
                }
                .monospacedDigit()
            }
        }
        .font(.callout)
        .textSelection(.enabled)
    }
}

// MARK: - Summary

struct H2PlusSummaryView: View {
    var model: AppModel
    private var state: H2PlusViewState { model.h2plus }
    @State private var numericalExact: (R: Double, E: Double)?

    static let equationSize: CGFloat = HydrogenSummaryView.equationSize

    var body: some View {
        let R = model.h2plusR
        ScrollView {
            VStack(alignment: .leading, spacing: 18) {
                VStack(alignment: .leading, spacing: 4) {
                    Text("Hydrogen molecule ion H₂⁺ · analytic solution of the Schrödinger equation")
                        .font(.title2.weight(.semibold))
                    Text(String(format: "Job: Exact solution of the Schrödinger equation · Method: Analytic Solution. One electron, two protons at R = %.4f bohr (%.4f Å), clamped (Born–Oppenheimer approximation). Atomic units (bohr, hartree). The electronic Schrödinger equation separates in prolate spheroidal (elliptic) coordinates and is solved to machine precision — no atomic-orbital basis set. Change R in the geometry of the sidebar; Methods ▸ Analytic shows the curves, the wave functions and their surfaces. Another job and method of the sidebar (e.g. Energy with HF) compute H₂⁺ numerically in a basis set.", R, R * Units.bohrToAngstrom))
                        .font(.callout)
                        .foregroundStyle(.secondary)
                        .fixedSize(horizontal: false, vertical: true)
                }

                if let problem = state.statesProblem {
                    ErrorBanner(message: problem)
                }

                numericalComparison(R: R)

                energyCards(R: R)

                section("Hamiltonian (Born–Oppenheimer approximation)") {
                    note("H₂⁺ is a three-body problem: with all three particles moving, its Schrödinger equation has no closed-form solution. The nuclei are 1836 times heavier than the electron: in the Born–Oppenheimer approximation they stand still at the distance R, the electron moves in the field of both, and its equation can be separated and solved. r_A and r_B are the distances of the electron from the nuclei A and B:")
                    equation(#"\hat{H} = -\frac{1}{2}\Delta - \frac{1}{r_A} - \frac{1}{r_B} + \frac{1}{R},\qquad \hat{H}\,\Phi_i(\mathbf{r};R) = E_i(R)\,\Phi_i(\mathbf{r};R)"#)
                    note("The nuclear repulsion 1/R is a constant for the electron: E(R) = E_{el}(R) + 1/R, the potential-energy curve on which the nuclei move. The symmetry of the system is D_{∞h}: the states are labelled by |m| = |l_z| (σ, π, δ, …) and by g/u (inversion through the centre).")
                }

                section("Prolate spheroidal (elliptic) coordinates") {
                    note("The nuclei A and B are the foci; surfaces of constant ξ are ellipsoids, of constant η hyperboloids, and φ is the angle about the internuclear axis z:")
                    equation(#"\xi = \frac{r_A + r_B}{R}\in[1,\infty),\qquad \eta = \frac{r_A - r_B}{R}\in[-1,1],\qquad \varphi\in[0,2\pi)"#)
                    equation(#"x = \frac{R}{2}\sqrt{(\xi^2-1)(1-\eta^2)}\cos\varphi,\qquad y = \frac{R}{2}\sqrt{(\xi^2-1)(1-\eta^2)}\sin\varphi,\qquad z = \frac{R}{2}\,\xi\eta"#)
                    note("with A at z = −R/2 and B at z = +R/2 (B is ξ = η = 1). The volume element and the Coulomb attraction of both nuclei:")
                    equation(#"\mathrm{d}V = \left(\frac{R}{2}\right)^3(\xi^2-\eta^2)\,\mathrm{d}\xi\,\mathrm{d}\eta\,\mathrm{d}\varphi,\qquad \frac{1}{r_A} + \frac{1}{r_B} = \frac{4\xi}{R\,(\xi^2-\eta^2)}"#)
                    equation(#"\Delta = \frac{4}{R^2(\xi^2-\eta^2)}\left[\frac{\partial}{\partial\xi}\left((\xi^2-1)\frac{\partial}{\partial\xi}\right) + \frac{\partial}{\partial\eta}\left((1-\eta^2)\frac{\partial}{\partial\eta}\right) + \frac{\xi^2-\eta^2}{(\xi^2-1)(1-\eta^2)}\frac{\partial^2}{\partial\varphi^2}\right]"#)
                }

                section("Separation of the variables") {
                    note("Multiplied by −R²(ξ² − η²)/2, the Schrödinger equation of the electron (E = E_{el}) splits into a part in ξ, a part in η and a part in φ (Wilson 1928; Hylleraas 1931). With")
                    equation(#"\Phi = X(\xi)\,Y(\eta)\,\frac{e^{\mathrm{im}\varphi}}{\sqrt{2\pi}},\qquad p^2 = -\frac{E_\mathrm{el}R^2}{2},\qquad \mathrm{m} = 0, \pm1, \pm2, \ldots"#)
                    note("one obtains two ordinary differential equations, coupled by the separation constant λ:")
                    equation(#"\frac{\mathrm{d}}{\mathrm{d}\xi}\left[(\xi^2-1)\frac{\mathrm{d}X}{\mathrm{d}\xi}\right] + \left[-\lambda + 2R\,\xi - p^2\xi^2 - \frac{\mathrm{m}^2}{\xi^2-1}\right]X = 0"#)
                    equation(#"\frac{\mathrm{d}}{\mathrm{d}\eta}\left[(1-\eta^2)\frac{\mathrm{d}Y}{\mathrm{d}\eta}\right] + \left[\lambda + p^2\eta^2 - \frac{\mathrm{m}^2}{1-\eta^2}\right]Y = 0"#)
                    note("Both are Sturm–Liouville problems: Y(η) must stay finite at η = ±1 and X(ξ) must vanish at ξ → ∞. A solution exists only for pairs (λ, p) — the quantisation. For R → 0 the η equation becomes the Legendre equation (λ → l(l+1), the united atom He⁺); for R → ∞, Y(η) splits into two parts, one at each nucleus (H + H⁺). For the general one-electron diatomic Z_A, Z_B the ξ equation has (Z_A + Z_B)R ξ and the η equation (Z_B − Z_A)R η.")
                }

                section("Solution of the separated equations") {
                    note("For a given p each equation is an eigenvalue problem for λ: the η operator in normalised associated Legendre functions P̄_l^{|m|}(η) (the matrix elements of η² are exact), the ξ operator in Hylleraas functions (Laguerre polynomials, the integrals by Gauss–Laguerre quadrature, exact for these polynomials) — the expansions of Baber and Hassé (1935), Hylleraas (1931), Hunter and Pritchard (1967) and Scott et al. (2006):")
                    equation(#"Y(\eta) = \sum_{\mathrm{l}\ge|\mathrm{m}|} c_\mathrm{l}\,\bar{P}_\mathrm{l}^{|\mathrm{m}|}(\eta),\qquad X(\xi) = (\xi^2-1)^{|\mathrm{m}|/2}\,e^{-p(\xi-1)}\sum_{\mathrm{n}\ge0} g_\mathrm{n}\,L_\mathrm{n}^{|\mathrm{m}|}\left(2p(\xi-1)\right)"#)
                    note("The state with q nodes in η and k nodes in ξ is the root of f(p) = μ_k(p) + ν_q(p), the k-th eigenvalue of the ξ operator plus the q-th of the η operator. By the Hellmann–Feynman theorem f′(p) = 2p(⟨ξ²⟩ − ⟨η²⟩) > 0 (ξ ≥ 1 ≥ η²): f grows monotonically, so the root is unique and Brent's method finds it to machine precision; then E_{el} = −2p²/R².")
                    note("Checks of the program (H₂⁺ test suite, 182 checks): 1sσ_g at R = 2 bohr E = −0.6026342144949 E_h, the value of Madsen and Peek (1971); the minimum R_e = 1.997193320 bohr, E = −0.6026346191065 E_h (Scott et al. 2006); the limits He⁺ (R → 0) and H(1s) + H⁺ (R → ∞); (Ĥ − E)Φ = 0 at random points; the normalisation; HeH²⁺ at R = 4 bohr. UHF/aug-cc-pV5Z (Gaussian basis) is 1.2·10⁻⁵ E_h above the exact energy at R = 2 bohr.")
                }

                section(String(format: "The states at R = %.4f bohr", R)) {
                    if let s = state.states, abs(s.R - R) < 1e-9 {
                        H2PlusStateTable(states: s.states, selected: nil, onSelect: nil)
                        note("Labels of the united atom (R → 0): n = k + q + |m| + 1, l = q + |m| — the number of nodes is kept along a curve (e.g. 2pσ_u: one node in η, the nodal plane between the nuclei). q and k: nodes of Y(η) and of X(ξ). p and the separation constant λ (→ l(l+1) as R → 0) solve both equations. R → ∞: the state of the hydrogen atom H(n) + H⁺ it dissociates into, n = k + ⌊q/2⌋ + |m| + 1.")
                    } else {
                        ProgressView().controlSize(.small)
                    }
                }

                section("Potential-energy curves") {
                    if let c = state.curves {
                        H2PlusCurveChart(curves: c, R: R, selected: .ground, showLCAO: true)
                        minimaTable(c)
                    } else if let p = state.curvesProblem {
                        Text(p).foregroundStyle(.secondary)
                    } else {
                        HStack {
                            ProgressView().controlSize(.small)
                            Text("Computing the curves …").foregroundStyle(.secondary)
                        }
                    }
                    note("The lowest curve is 1sσ_g (LCAO: E₊), the next one 2pσ_u (LCAO: E₋). The bond: the energy decreases when the nuclei approach (1sσ_g) and the electron density between the nuclei increases (Methods ▸ Analytic). Exact: equilibrium bond distance 2.00 bohr, dissociation energy 2.79 eV. 2pσ_u is repulsive apart from a van der Waals well of 6·10⁻⁵ E_h at 12.5 bohr; 2pπ_u and 3dσ_g are bound at large R. Curves of one symmetry may cross: the separability gives H₂⁺ an extra constant of motion (λ) beyond D_{∞h}.")
                }

                section("LCAO-MO approximation") {
                    lcaoSection(R: R)
                }

                section("References") {
                    VStack(alignment: .leading, spacing: 4) {
                        ForEach(H2PlusSummaryView.references, id: \.self) { r in
                            LaTeX.text(r, size: 12).textSelection(.enabled)
                        }
                    }
                }
            }
            .padding(20)
            .frame(maxWidth: .infinity, alignment: .leading)
        }
        .task(id: R) {
            try? await Task.sleep(for: .milliseconds(80))
            if Task.isCancelled { return }
            await state.loadStates(R: R)
        }
        .task {
            await state.loadCurves()
        }
    }

    static let references = [
        "Ø. Burrau, Naturwissenschaften 15, 16 (1927) — the first numerical solution.",
        "E. A. Hylleraas, Z. Phys. 71, 739 (1931) — the Laguerre (Hylleraas) expansion in ξ.",
        "G. Jaffé, Z. Phys. 87, 535 (1934) — the Jaffé expansion in ξ.",
        "W. G. Baber and H. R. Hassé, Proc. Camb. Phil. Soc. 31, 564 (1935) — the Legendre expansion in η.",
        "D. R. Bates, K. Ledsham and A. L. Stewart, Phil. Trans. R. Soc. A 246, 215 (1953).",
        "G. Hunter and H. O. Pritchard, J. Chem. Phys. 46, 2146 (1967) — matrix methods.",
        "M. M. Madsen and J. M. Peek, Atomic Data 2, 171 (1971) — the energies of the lowest twenty states.",
        "T. C. Scott, M. Aubert-Frécon and J. Grotendorst, Chem. Phys. 324, 323 (2006) — R_e and E_{min}.",
    ]

    // MARK: Pieces

    private func energyCards(R: Double) -> some View {
        GlassGroup(spacing: 14) {
            HStack(spacing: 14) {
                if let g = state.ground, abs((state.states?.R ?? -1) - R) < 1e-9 {
                    EnergyCard(title: "1sσ_g: total energy E(R)", value: g.total)
                    EnergyCard(title: "1sσ_g: electronic energy", value: g.energy)
                    EnergyCard(title: "Binding energy at R", value: (-0.5 - g.total) * H2PlusFormat.ev, decimals: 4, unit: "eV")
                } else {
                    ProgressView().controlSize(.small)
                }
                if let c = state.curves?.curves.first(where: { $0.stateID == .ground }), let re = c.Re, let de = c.De {
                    EnergyCard(title: String(format: "Dₑ (Rₑ = %.4f bohr)", re), value: de * H2PlusFormat.ev, decimals: 4, unit: "eV")
                }
            }
        }
    }

    @ViewBuilder
    private func minimaTable(_ c: H2PlusCurves) -> some View {
        Grid(alignment: .trailing, horizontalSpacing: 18, verticalSpacing: 4) {
            GridRow {
                Text("curve").gridColumnAlignment(.leading)
                Text("Rₑ (bohr)")
                Text("Rₑ (Å)")
                Text("E(Rₑ) (Eₕ)")
                Text("Dₑ (Eₕ)")
                Text("Dₑ (eV)")
            }
            .font(.caption.weight(.semibold))
            .foregroundStyle(.secondary)
            Divider().gridCellUnsizedAxes(.horizontal)
            ForEach(c.curves.filter { $0.Re != nil }, id: \.label) { curve in
                GridRow {
                    LaTeX.text(curve.stateID.labelText + " (analytic)", size: 12).gridColumnAlignment(.leading)
                    Text(String(format: "%.6f", curve.Re ?? 0))
                    Text(String(format: "%.5f", (curve.Re ?? 0) * Units.bohrToAngstrom))
                    Text(H2PlusFormat.e(curve.Ee ?? 0))
                    Text(String(format: "%.7f", curve.De ?? 0))
                    Text(String(format: "%.4f", (curve.De ?? 0) * H2PlusFormat.ev))
                }
            }
            if let l = c.lcaoMinimum {
                GridRow {
                    LaTeX.text("LCAO 1s_A + 1s_B, ζ = 1", size: 12).gridColumnAlignment(.leading)
                    Text(String(format: "%.4f", l.Re))
                    Text(String(format: "%.4f", l.Re * Units.bohrToAngstrom))
                    Text(H2PlusFormat.e(l.Ee, 6))
                    Text(String(format: "%.5f", l.De))
                    Text(String(format: "%.3f", l.De * H2PlusFormat.ev))
                }
                .foregroundStyle(.secondary)
                GridRow {
                    Text(String(format: "LCAO, ζ optimised (%.3f at Rₑ)", l.zetaOptimised)).gridColumnAlignment(.leading)
                    Text(String(format: "%.4f", l.ReOptimised))
                    Text(String(format: "%.4f", l.ReOptimised * Units.bohrToAngstrom))
                    Text(H2PlusFormat.e(l.EeOptimised, 6))
                    Text(String(format: "%.5f", l.DeOptimised))
                    Text(String(format: "%.3f", l.DeOptimised * H2PlusFormat.ev))
                }
                .foregroundStyle(.secondary)
            }
        }
        .font(.callout.monospacedDigit())
        .textSelection(.enabled)
    }

    @ViewBuilder
    private func lcaoSection(R: Double) -> some View {
        note("σ_g and σ_u are complicated functions; near each nucleus the Hamiltonian is nearly that of an H atom, so the molecular orbitals are approximated by the combinations of the two 1s orbitals (exponent ζ = 1):")
        equation(#"\upsigma_\mathrm{g} = \frac{1\mathrm{s}_A + 1\mathrm{s}_B}{\sqrt{2(1+S)}},\qquad \upsigma_\mathrm{u} = \frac{1\mathrm{s}_A - 1\mathrm{s}_B}{\sqrt{2(1-S)}},\qquad E_\pm = \frac{\alpha\pm\beta}{1\pm S}"#)
        note("with α = ⟨1s_A|Ĥ|1s_A⟩, β = ⟨1s_A|Ĥ|1s_B⟩ (1/R included, as in Ĥ above) and the overlap S = ⟨1s_A|1s_B⟩, in closed form:")
        equation(#"S = e^{-R}\left(1 + R + \frac{R^2}{3}\right),\qquad \alpha = -\frac{1}{2} + e^{-2R}\left(1 + \frac{1}{R}\right),\qquad \beta = -\frac{S}{2} - e^{-R}(1+R) + \frac{S}{R}"#)
        if let l = state.states?.lcao, let g = state.ground, let s = state.states, abs(s.R - R) < 1e-9 {
            let u = s.states.first { $0.stateID == H2PlusStateID(m: 0, q: 1, k: 0) }
            Grid(alignment: .trailing, horizontalSpacing: 18, verticalSpacing: 4) {
                GridRow {
                    Text(String(format: "R = %.4f bohr", R)).gridColumnAlignment(.leading)
                    Text("S")
                    Text("α (Eₕ)")
                    Text("β (Eₕ)")
                    LaTeX.text("σ_g (E_h)", size: 10, weight: .semibold)
                    LaTeX.text("σ_u (E_h)", size: 10, weight: .semibold)
                }
                .font(.caption.weight(.semibold))
                .foregroundStyle(.secondary)
                Divider().gridCellUnsizedAxes(.horizontal)
                GridRow {
                    Text("LCAO, ζ = 1").gridColumnAlignment(.leading)
                    Text(String(format: "%.6f", l.S))
                    Text(H2PlusFormat.e(l.alpha, 6))
                    Text(H2PlusFormat.e(l.beta, 6))
                    Text(H2PlusFormat.e(l.bonding, 6))
                    Text(H2PlusFormat.e(l.antibonding, 6))
                }
                GridRow {
                    Text(String(format: "LCAO, ζ = %.4f (optimised)", l.zeta)).gridColumnAlignment(.leading)
                    Text("")
                    Text("")
                    Text("")
                    Text(H2PlusFormat.e(l.bondingOptimised, 6))
                    Text("")
                }
                GridRow {
                    Text("Analytic").gridColumnAlignment(.leading)
                    Text("")
                    Text("")
                    Text("")
                    Text(H2PlusFormat.e(g.total, 6))
                    Text(u.map { H2PlusFormat.e($0.total, 6) } ?? "")
                }
                .fontWeight(.semibold)
            }
            .font(.callout.monospacedDigit())
            .textSelection(.enabled)
        }
        note("The minimal basis gives R_e ≈ 2.49 bohr and D_e = 1.76 eV against the exact 2.00 bohr and 2.79 eV: qualitatively right (the bond, σ_g below σ_u), quantitatively too weak. Optimising ζ (Finkelstein and Horowitz 1928: ζ ≈ 1.24, the orbitals contract) gives R_e = 2.00 bohr and D_e = 2.35 eV. Exact: no basis set at all.")
    }

    /// The last numerical calculation of H₂⁺ (an SCF in a Gaussian basis) against the exact energy at its R.
    @ViewBuilder
    private func numericalComparison(R: Double) -> some View {
        if let out = model.result, out.isGeneral, let mol = out.molecule, mol.electrons == 1, mol.atoms.count == 2,
           mol.atoms.allSatisfy({ $0.Z == 1 }), let hf = out.rhf,
           mol.atoms[0].position.count == 3, mol.atoms[1].position.count == 3 {
            let a = mol.atoms[0].position
            let b = mol.atoms[1].position
            let dx: Double = a[0] - b[0]
            let dy: Double = a[1] - b[1]
            let dz: Double = a[2] - b[2]
            let rNum: Double = (dx * dx + dy * dy + dz * dz).squareRoot()
            Label {
                Group {
                    if let ex = numericalExact, abs(ex.R - rNum) < 1e-9 {
                        let error = hf.totalEnergy - ex.E
                        LaTeX.text(String(format: "Numerical %@/%@ (the last numerical calculation of H₂⁺, R = %.4f bohr): E = %.10f E_h; exact %.10f E_h; basis-set error %+.3e E_h (%.4f kcal/mol), above the exact energy as the variational principle requires.",
                                          out.referenceLabel, out.input.basis, rNum, hf.totalEnergy, ex.E, error, error * Units.kcalPerMolPerHartree), size: 12)
                    } else {
                        Text("Comparing with the last numerical calculation …")
                    }
                }
                .textSelection(.enabled)
                .fixedSize(horizontal: false, vertical: true)
            } icon: {
                Image(systemName: "equal.circle")
                    .foregroundStyle(Color.accentColor)
            }
            .padding(10)
            .background(Color.accentColor.opacity(0.08), in: RoundedRectangle(cornerRadius: 8))
            .task(id: rNum) {
                if let ex = numericalExact, abs(ex.R - rNum) < 1e-9 { return }
                let value = await Task.detached(priority: .utility) {
                    (try? PsiLabEngine.h2plusStates(R: rNum, maxN: 1))?.states.first?.total
                }.value
                if let value { numericalExact = (rNum, value) }
            }
        }
    }

    private func section<Content: View>(_ title: String, @ViewBuilder content: () -> Content) -> some View {
        VStack(alignment: .leading, spacing: 10) {
            SectionTitle(title)
            VStack(alignment: .leading, spacing: 10) {
                content()
            }
            .frame(maxWidth: .infinity, alignment: .leading)
            .dataPanel()
        }
    }

    private func note(_ text: String) -> some View {
        LaTeX.text(text, size: 12)
            .foregroundStyle(.secondary)
            .fixedSize(horizontal: false, vertical: true)
            .textSelection(.enabled)
    }

    private func equation(_ latex: String) -> some View {
        MathEquation(latex, size: H2PlusSummaryView.equationSize)
            .padding(.vertical, 4)
            .padding(.horizontal, 8)
    }
}

// MARK: - Methods ▸ Analytic

struct H2PlusAnalyticView: View {
    @Bindable var model: AppModel
    private var state: H2PlusViewState { model.h2plus }

    var body: some View {
        let R = model.h2plusR
        ScrollView {
            VStack(alignment: .leading, spacing: 18) {
                VStack(alignment: .leading, spacing: 4) {
                    Text("Hydrogen molecule ion H₂⁺ · analytic solution")
                        .font(.title2.weight(.semibold))
                    LaTeX.text("Φ = N X(ξ) Y(η) Φ_m(φ), E = E_{el}(R) + 1/R (atomic units, clamped nuclei at z = ∓R/2). Choose R and the state above; click a state of the table.", size: 12)
                        .foregroundStyle(.secondary)
                        .fixedSize(horizontal: false, vertical: true)
                }
                if let p = state.statesProblem {
                    ErrorBanner(message: p)
                }
                SectionTitle("Potential-energy curves")
                VStack(alignment: .leading, spacing: 8) {
                    if let c = state.curves {
                        H2PlusCurveChart(curves: c, R: R, selected: state.selected, showLCAO: state.showLCAO)
                    } else {
                        ProgressView().controlSize(.small)
                    }
                    Toggle("LCAO curves (dashed)", isOn: Binding(get: { state.showLCAO }, set: { state.showLCAO = $0 }))
                        .toggleStyle(.checkbox)
                }
                .dataPanel()
                SectionTitle(String(format: "States at R = %.4f bohr", R))
                VStack(alignment: .leading) {
                    if let s = state.states, abs(s.R - R) < 1e-9 {
                        H2PlusStateTable(states: s.states, selected: state.selected) { id in state.selected = id }
                    } else {
                        ProgressView().controlSize(.small)
                    }
                }
                .dataPanel()
                SectionTitle("Separated functions X(ξ), Y(η) and Φ along the axis")
                H2PlusFunctionSection(R: R, stateID: state.selected, phi: phiOf(state.selected))
                SectionTitle("Φ in the plane through the nuclei")
                H2PlusPlaneSection(R: R, stateID: state.selected, phi: phiOf(state.selected))
                SectionTitle("Probability density |Φ|²")
                H2PlusDensitySection(R: R, view: state, phi: phiOf(state.selected))
            }
            .padding(20)
            .frame(maxWidth: .infinity, alignment: .leading)
        }
        .safeAreaInset(edge: .top, spacing: 0) {
            H2PlusControls(model: model)
        }
        .task(id: R) {
            try? await Task.sleep(for: .milliseconds(80))
            if Task.isCancelled { return }
            await state.loadStates(R: R)
        }
        .task {
            await state.loadCurves()
        }
    }

    /// σ states have no φ dependence: cos (the real 1/√(2π))
    private func phiOf(_ id: H2PlusStateID) -> H2PlusPhi { id.m == 0 ? .cos : state.phi }
}

private struct H2PlusControls: View {
    @Bindable var model: AppModel
    private var state: H2PlusViewState { model.h2plus }

    var body: some View {
        ScrollView(.horizontal, showsIndicators: false) {
            HStack(spacing: 14) {
                HStack(spacing: 6) {
                    Text("R")
                        .italic()
                    Slider(value: Binding(get: { model.h2plusR }, set: { model.h2plusR = ($0 * 1000).rounded() / 1000 }),
                           in: model.h2plusRange)
                        .frame(width: 180)
                        .disabled(model.isRunning || model.isScanning)
                    Text(String(format: "%.3f bohr", model.h2plusR))
                        .monospacedDigit()
                    Button("Rₑ") { model.h2plusR = 1.9972 }
                        .controlSize(.small)
                        .help("The equilibrium distance of the exact ground state, 1.99719 bohr")
                }
                .accessibilityLabel("Internuclear distance R")
                Picker("State", selection: Binding(get: { state.selected }, set: { state.selected = $0 })) {
                    ForEach(state.states?.states ?? [], id: \.stateID) { s in
                        // 29.0: typeset (Unicode has no subscript g: the menu had "1sσg ²Σ_g⁺")
                        Image(nsImage: MathLabel.image("$\(s.latex)$   $\(s.termLatex)$"))
                            .accessibilityLabel(s.label + " " + s.term)
                            .tag(s.stateID)
                    }
                    if state.states == nil {
                        Image(nsImage: MathLabel.image(#"$1\mathrm{s}\upsigma_\mathrm{g}$"#)).tag(H2PlusStateID.ground)
                    }
                }
                .fixedSize()
                .accessibilityLabel("State")
                if state.selected.m != 0 {
                    // 29.0: typeset (one φ in every label; "πx" had no subscript)
                    Picker(selection: Binding(get: { state.phi }, set: { state.phi = $0 })) {
                        Image(nsImage: MathLabel.image(state.selected.m == 1 ? #"$\uppi_x$ ($\cos\varphi$)"# : #"$\cos \mathrm{m}\varphi$"#))
                            .tag(H2PlusPhi.cos)
                        Image(nsImage: MathLabel.image(state.selected.m == 1 ? #"$\uppi_y$ ($\sin\varphi$)"# : #"$\sin \mathrm{m}\varphi$"#))
                            .tag(H2PlusPhi.sin)
                        Image(nsImage: MathLabel.image(#"$e^{\mathrm{im}\varphi}$"#)).tag(H2PlusPhi.complex)
                    } label: {
                        LaTeX.text("φ", size: 13)
                    }
                    .pickerStyle(.segmented)
                    .fixedSize()
                    .accessibilityLabel("φ dependence")
                }
                if let s = state.chosen {
                    MathView(String(format: #"E_\mathrm{el} = %@\,E_\mathrm{h},\quad E = %@\,E_\mathrm{h}"#,
                                    H2PlusFormat.e(s.energy, 8), H2PlusFormat.e(s.total, 8)), size: 14)
                }
            }
            .padding(.horizontal, 20)
            .padding(.vertical, 8)
        }
        .background(.bar)
    }
}

/// X(ξ), Y(η) and Φ (and |Φ|²) along a line parallel to the axis.
private struct H2PlusFunctionSection: View {
    var R: Double
    var stateID: H2PlusStateID
    var phi: H2PlusPhi
    @State private var data: H2PlusFunctions?
    @State private var problem: String?

    private struct Key: Hashable {
        var R: Double
        var stateID: H2PlusStateID
        var phi: H2PlusPhi
    }

    var body: some View {
        VStack(alignment: .leading, spacing: 10) {
            if let d = data {
                HStack(spacing: 18) {
                    lineChart(zip(d.xi, d.X).map { ($0, $1) }, x: "ξ", y: "X(ξ)", nodes: d.xiNodes, zero: true)
                    lineChart(zip(d.eta, d.Y).map { ($0, $1) }, x: "η", y: "Y(η)", nodes: d.etaNodes, zero: true)
                }
                HStack(spacing: 18) {
                    lineChart(zip(d.z, d.psiLine).map { ($0, $1) }, x: "z (bohr)", y: "Φ (bohr⁻³ᐟ²)", nodes: [], zero: true, nuclei: true)
                    lineChart(zip(d.z, d.psiLine).map { ($0, $1 * $1) }, x: "z (bohr)", y: "|Φ|² (bohr⁻³)", nodes: [], zero: false, nuclei: true)
                }
                LaTeX.text(caption(d), size: 10)
                    .foregroundStyle(.secondary)
                    .fixedSize(horizontal: false, vertical: true)
            } else if let problem {
                Text(problem).foregroundStyle(.secondary)
            } else {
                ProgressView().controlSize(.small)
            }
        }
        .dataPanel()
        .task(id: Key(R: R, stateID: stateID, phi: phi)) {
            try? await Task.sleep(for: .milliseconds(100))
            if Task.isCancelled { return }
            let (r, s, p) = (R, stateID, phi)
            do {
                let result = try await Task.detached(priority: .userInitiated) {
                    try PsiLabEngine.h2plusFunctions(R: r, state: s, phi: p)
                }.value
                if Task.isCancelled { return }
                data = result
                problem = nil
            } catch {
                if !Task.isCancelled { problem = error.localizedDescription }
            }
        }
    }

    private func caption(_ d: H2PlusFunctions) -> String {
        let s = d.state
        var text = "\(s.labelText): X(ξ) has \(s.k) node\(s.k == 1 ? "" : "s")"
        if !d.xiNodes.isEmpty { text += " (ξ = " + d.xiNodes.map { String(format: "%.3f", $0) }.joined(separator: ", ") + ": ellipsoids)" }
        text += ", Y(η) \(s.q) node\(s.q == 1 ? "" : "s")"
        if !d.etaNodes.isEmpty { text += " (η = " + d.etaNodes.map { IonData.minus(String(format: "%.3f", $0)) }.joined(separator: ", ") + ": hyperboloids; η = 0 is the plane between the nuclei)" }
        text += String(format: "; ∫X² dξ = ∫Y² dη = 1, N = %.6f. ", s.norm)
        if s.m == 0 {
            text += "Φ and |Φ|² along the internuclear axis (the nuclei at z = ∓R/2: cusps at the nuclei; σ_g piles up density between them, σ_u has a node there)."
        } else {
            text += String(format: "Φ and |Φ|² along a line parallel to the axis, %.1f bohr from it (Φ vanishes on the axis for m ≠ 0).", d.offset)
        }
        text += String(format: " %d Laguerre and %d Legendre terms.", s.xiTerms, s.etaTerms)
        return text
    }

    private func lineChart(_ pts: [(Double, Double)], x: String, y: String, nodes: [Double], zero: Bool, nuclei: Bool = false) -> some View {
        let points = pts.enumerated().map { H2PlusPoint(id: $0.offset, x: $0.element.0, y: $0.element.1, series: y, dashed: false) }
        return Chart {
            ForEach(points) { p in
                LineMark(x: .value(x, p.x), y: .value(y, p.y))
                    .foregroundStyle(Color.accentColor)
                    .lineStyle(StrokeStyle(lineWidth: 2))
            }
            if zero {
                RuleMark(y: .value("zero", 0))
                    .foregroundStyle(Color.secondary.opacity(0.6))
                    .lineStyle(StrokeStyle(lineWidth: 1))
            }
            ForEach(Array(nodes.enumerated()), id: \.offset) { _, v in
                RuleMark(x: .value("node", v))
                    .foregroundStyle(Color.secondary.opacity(0.7))
                    .lineStyle(StrokeStyle(lineWidth: 1, dash: [3, 3]))
            }
            if nuclei {
                ForEach([-R / 2, R / 2], id: \.self) { z in
                    RuleMark(x: .value("nucleus", z))
                        .foregroundStyle(Color.orange.opacity(0.7))
                        .lineStyle(StrokeStyle(lineWidth: 1, dash: [5, 3]))
                }
            }
        }
        .chartXAxisLabel(x)
        .chartYAxisLabel(y)
        .frame(minHeight: 220)
        .frame(maxWidth: .infinity)
        .accessibilityElement(children: .ignore)
        .accessibilityLabel(y + " against " + x)
    }
}

/// Φ on the plane through the nuclei (the internuclear axis horizontal), coloured by its sign.
private struct H2PlusPlaneSection: View {
    var R: Double
    var stateID: H2PlusStateID
    var phi: H2PlusPhi
    @State private var plane: H2PlusPlane?
    @State private var image: NSImage?
    @State private var problem: String?

    private struct Key: Hashable {
        var R: Double
        var stateID: H2PlusStateID
        var phi: H2PlusPhi
    }

    var body: some View {
        FittingRow(spacing: 18) {
            ZStack {
                if let image, let plane {
                    Image(nsImage: image)
                        .resizable()
                        .interpolation(.high)
                        .aspectRatio(CGFloat(plane.zMax / plane.uMax), contentMode: .fit)
                        .overlay(nucleiOverlay(plane))
                } else if let problem {
                    Text(problem).foregroundStyle(.secondary)
                } else {
                    ProgressView()
                }
            }
            .frame(width: 460, height: 460)
            .background(Color(nsColor: .textBackgroundColor), in: RoundedRectangle(cornerRadius: 8))
            VStack(alignment: .leading, spacing: 8) {
                SignLegend()
                if let plane {
                    InfoRow("Plane", latex: stateID.m != 0 && phi == .sin ? "yz (φ = 90°/m)" : "xz (φ = 0)")
                    InfoRow("Shown", String(format: "z, u ∈ [−%.2f, %.2f] bohr", plane.zMax, plane.zMax))
                    InfoRow("|Φ| largest", String(format: "%.4f bohr⁻³ᐟ²", plane.maxAbs))
                }
                Text("The colour gives the sign of Φ, its strength √|Φ| (so that the outer parts show); white lines where Φ changes sign are the nodal surfaces cut by the plane: the plane between the nuclei (η = 0, u states), ellipses (ξ nodes) and hyperbolas (η nodes). The nuclei are the black dots, the internuclear axis is horizontal. For a complex function the plane shows the modulus with the sign of X Y.")
                    .font(.caption)
                    .foregroundStyle(.secondary)
                    .fixedSize(horizontal: false, vertical: true)
            }
            .frame(minWidth: 220, maxWidth: 320)
        }
        .dataPanel()
        .task(id: Key(R: R, stateID: stateID, phi: phi)) {
            try? await Task.sleep(for: .milliseconds(150))
            if Task.isCancelled { return }
            let (r, s, p) = (R, stateID, phi)
            do {
                let result = try await Task.detached(priority: .userInitiated) {
                    try PsiLabEngine.h2plusPlane(R: r, state: s, phi: p, points: 241)
                }.value
                let pixels = await Task.detached(priority: .userInitiated) { H2PlusPlaneImage.pixels(result) }.value
                if Task.isCancelled { return }
                plane = result
                image = pixels.flatMap { H2PlusPlaneImage.image($0, width: result.nz, height: result.nu) }
                problem = nil
            } catch {
                if !Task.isCancelled { problem = error.localizedDescription }
            }
        }
    }

    private func nucleiOverlay(_ p: H2PlusPlane) -> some View {
        GeometryReader { geo in
            let w = geo.size.width, h = geo.size.height
            ForEach([-R / 2, R / 2], id: \.self) { z in
                Circle()
                    .fill(Color.black)
                    .frame(width: 7, height: 7)
                    .position(x: w * CGFloat((z + p.zMax) / (2 * p.zMax)), y: h / 2)
            }
        }
    }
}

/// The picture of Φ on the plane: z horizontal (columns), u vertical (rows, +u at the top).
nonisolated enum H2PlusPlaneImage {
    /// RGBA bytes (rows from the top)
    static func pixels(_ p: H2PlusPlane) -> [UInt8]? {
        let width = p.nz, height = p.nu
        guard width > 1, height > 1, p.values.count == width * height, p.maxAbs > 0 else { return nil }
        var bytes = [UInt8](repeating: 255, count: width * height * 4)
        let pos = HydrogenColors.positive, neg = HydrogenColors.negative
        for row in 0..<height {
            let i = height - 1 - row
            for col in 0..<width {
                let v = p.values[col * p.nu + i] / p.maxAbs
                let t = Float(min(1, abs(v).squareRoot()))
                let c = v >= 0 ? pos : neg
                let o = (row * width + col) * 4
                bytes[o] = UInt8(max(0, min(255, (1 - t + t * c.0) * 255)))
                bytes[o + 1] = UInt8(max(0, min(255, (1 - t + t * c.1) * 255)))
                bytes[o + 2] = UInt8(max(0, min(255, (1 - t + t * c.2) * 255)))
                bytes[o + 3] = 255
            }
        }
        return bytes
    }

    static func image(_ bytes: [UInt8], width: Int, height: Int) -> NSImage? {
        guard bytes.count == width * height * 4 else { return nil }
        let data = Data(bytes)
        guard let provider = CGDataProvider(data: data as CFData),
              let cg = CGImage(width: width, height: height, bitsPerComponent: 8, bitsPerPixel: 32, bytesPerRow: width * 4,
                               space: CGColorSpaceCreateDeviceRGB(),
                               bitmapInfo: CGBitmapInfo(rawValue: CGImageAlphaInfo.premultipliedLast.rawValue),
                               provider: provider, decode: nil, shouldInterpolate: true, intent: .defaultIntent) else { return nil }
        return NSImage(cgImage: cg, size: NSSize(width: width, height: height))
    }
}

/// The surface |Φ|² = c in 3D with both nuclei.
private struct H2PlusDensitySection: View {
    var R: Double
    @Bindable var view: H2PlusViewState
    var phi: H2PlusPhi
    @State private var meshes: [ColoredMesh] = []
    @State private var info: HydrogenSurfaces?
    @State private var serial = 0
    @State private var computing = false
    @State private var problem: String?
    @State private var seconds = 0.0
    /// the half width of the view: the surface at the smallest density of the slider, so that the surface
    /// grows and shrinks on the screen (as on the hydrogen page)
    @State private var frame = 4.0
    @State private var framedFor: FrameKey?

    private struct Key: Hashable {
        var R: Double
        var stateID: H2PlusStateID
        var phi: H2PlusPhi
        var density: Double
        var points: Int
    }

    private struct FrameKey: Hashable {
        var R: Double
        var stateID: H2PlusStateID
        var phi: H2PlusPhi
    }

    var body: some View {
        let id = view.selected
        let n = view.chosen?.unitedN ?? (id.k + id.q + id.m + 1)
        let density = view.density(unitedN: n)
        FittingRow(spacing: 18) {
            ZStack {
                if !meshes.isEmpty {
                    HydrogenSceneView(meshes: meshes, extent: frame, serial: serial,
                                      nuclei: [SIMD3<Float>(0, 0, Float(-R / 2)), SIMD3<Float>(0, 0, Float(R / 2))])
                } else if let problem {
                    Text(problem).foregroundStyle(.secondary).padding()
                } else if let info {
                    Text(String(format: "|Φ|² stays below %.3g (largest value %.3g): choose a smaller density.", density, info.maxDensity))
                        .foregroundStyle(.secondary)
                        .padding()
                }
                if computing {
                    ProgressView().controlSize(.large)
                }
            }
            .frame(minWidth: 420, maxWidth: 560, minHeight: 460, maxHeight: 460)
            .background(Color(nsColor: .textBackgroundColor))
            .clipShape(RoundedRectangle(cornerRadius: 8))

            VStack(alignment: .leading, spacing: 10) {
                if let s = view.chosen {
                    LaTeX.text(s.labelText + "  (" + s.termText + ")", size: 18, weight: .semibold)
                }
                MathView(String(format: #"|\Phi|^2 = %@\cdot\frac{0.05}{\mathrm{n}^6} = %@"#,
                                view.densityFactor == 1 ? "1" : String(format: "%.3g", view.densityFactor), scientific(density)), size: 15)
                VStack(alignment: .leading, spacing: 2) {
                    Text("Density of the surface")
                        .font(.caption)
                        .foregroundStyle(.secondary)
                    Slider(value: $view.logDensityFactor, in: -2...2) {
                        Text("Density")
                    } minimumValueLabel: {
                        Text("×0.01").font(.caption2)
                    } maximumValueLabel: {
                        Text("×100").font(.caption2)
                    }
                    .frame(maxWidth: 280)
                    Button("0.05/n⁶") { view.logDensityFactor = 0 }
                        .controlSize(.small)
                        .disabled(view.logDensityFactor == 0)
                }
                Picker("Grid", selection: $view.quality) {
                    ForEach(HydrogenQuality.allCases) { Text($0.rawValue + " points").tag($0) }
                }
                .fixedSize()
                if phi == .complex && id.m != 0 { PhaseLegend() } else { SignLegend() }
                if let info {
                    VStack(alignment: .leading, spacing: 3) {
                        InfoRow("Box", String(format: "±%.1f bohr", info.halfWidth))
                        InfoRow("Largest |Φ|² on the grid", String(format: "%.3g bohr⁻³", info.maxDensity))
                        InfoRow("Triangles", "\(meshes.reduce(0) { $0 + $1.triangleCount })")
                        InfoRow("Time", String(format: "%.2f s", seconds))
                    }
                    .font(.caption)
                    .frame(maxWidth: 300)
                }
                LaTeX.text("The region where |Φ|² exceeds the density (n of the united atom), as for the H atom; the nuclei on the z axis. 1sσ_g: one body around both nuclei (the bonding density between them), 2pσ_u: two lobes of opposite sign with the nodal plane between the nuclei.", size: 11)
                    .foregroundStyle(.secondary)
                    .fixedSize(horizontal: false, vertical: true)
                    .frame(maxWidth: 300)
            }
            .frame(minWidth: 260, alignment: .leading)
        }
        .dataPanel()
        .task(id: Key(R: R, stateID: id, phi: phi, density: density, points: view.quality.points)) {
            try? await Task.sleep(for: .milliseconds(150))
            if Task.isCancelled { return }
            computing = true
            problem = nil
            let start = Date()
            let (r, s, p, points) = (R, id, phi, view.quality.points)
            let fkey = FrameKey(R: r, stateID: s, phi: p)
            let coloring: SurfaceColoring = p == .complex ? .phase(m: s.m) : .sign
            do {
                if framedFor != fkey {
                    // the frame: the surface at the smallest density of the slider (a coarse grid)
                    let smallest = 0.01 * 0.05 / pow(Double(max(1, n)), 6)
                    let outer = try await Task.detached(priority: .userInitiated) {
                        try PsiLabEngine.h2plusSurface(R: r, state: s, phi: p, density: smallest, maxPoints: 64 * 64 * 64)
                    }.value
                    if Task.isCancelled { computing = false; return }
                    frame = max(outer.halfWidth, r / 2 + 0.5) * 1.04
                    framedFor = fkey
                }
                let surfaces = try await Task.detached(priority: .userInitiated) {
                    try PsiLabEngine.h2plusSurface(R: r, state: s, phi: p, density: density, maxPoints: points)
                }.value
                let colored = await Task.detached(priority: .userInitiated) { HydrogenMeshes.surface(surfaces, coloring: coloring) }.value
                if Task.isCancelled { computing = false; return }
                info = surfaces
                meshes = colored
                serial += 1
                seconds = Date().timeIntervalSince(start)
            } catch {
                if !Task.isCancelled { problem = error.localizedDescription }
            }
            computing = false
        }
    }

    private func scientific(_ v: Double) -> String {
        let e = Int(floor(log10(v)))
        let mant = v / pow(10, Double(e))
        return String(format: "%.2f", mant) + #"\cdot 10^{"# + "\(e)}"
    }
}
