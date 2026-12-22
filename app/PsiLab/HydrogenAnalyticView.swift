//
//  HydrogenAnalyticView.swift
//  PsiLab
//
//  ΨLab 25.0: Methods ▸ Analytic — the hydrogen atom solved exactly:
//  - the spectrum: the energy levels E_n = −1/(2n²) E_h by l (Grotrian diagram, with the allowed
//    transitions Δl = ±1 of a series), the line spectrum of the Lyman … Humphreys series on a
//    logarithmic wavelength axis and the table of the lines of a series;
//  - the chosen eigenfunction (n ≤ 10; real p_x, p_y, p_z, d_xy, … or complex ψ_nlm) in closed form;
//  - its radial function R_nl(r) and radial density P(r) = r² R_nl(r)² (nodes, ⟨r⟩, the maximum);
//  - its directional diagram |Y(ϑ, φ)| in 3D and in a plane;
//  - the surface |ψ|² = c in 3D (c = 0.05/n⁶ as in the Mathematica notebook, adjustable) and the
//    surfaces of all functions of a shell n = 1 … 10 side by side.
//  29.0: the shell arranged in columns (l to the right, m downwards, m = 0 on one line),
//  complex functions coloured by the height z; quantum numbers, i and orbital letters upright.
//  27.0: the hydrogen-like ions (He⁺ … Ar¹⁷⁺, nuclear charge Z from the sidebar): E_n = −Z²/(2n²) E_h,
//  the spectral series (×Z²), R_nl(Zr), the surfaces |ψ|² = c·Z³/n⁶ (the shapes of hydrogen, 1/Z the size).
//

import SwiftUI
import Charts
import SceneKit
import AppKit
import Metal

/// The inputs of the Analytic page (kept by the AppModel, so they survive a change of tab).
@Observable
final class HydrogenViewState {
    // 26.0: the page starts with 1s (n = 1, l = 0, m = 0)
    var n = 1
    var l = 0
    var m = 0
    /// real combinations (p_x, p_y, …) or the complex ψ_nlm (e^{imφ})
    var real = true
    /// the density of the surface: densityFactor × 0.05/n⁶ (the notebook's value for factor 1)
    var logDensityFactor = 0.0
    var quality: HydrogenQuality = .normal
    var galleryN = 1
    var seriesN1 = 2
    var reducedMass = false
    var scale: GrotrianScale = .energy
    var allL = false
    var plane: DirectionalPlane = .automatic
    /// the surfaces and pictures of the gallery, by orbital and density factor
    var gallery: [String: HydrogenGalleryEntry] = [:]
    /// one off-screen renderer for every picture of the gallery (one Metal renderer, not one per
    /// function: the gallery of shell n ≥ 8 has 64 and more)
    @ObservationIgnored var renderer: SCNRenderer?

    /// 27.0: the nuclear charge, from the AppModel (the selected one-electron atom; 1 otherwise)
    @ObservationIgnored var zSource: (@MainActor () -> Int)?
    var Z: Int { max(1, zSource?() ?? 1) }

    var orbital: HydrogenOrbital { HydrogenOrbital(n: n, l: l, m: m, real: real, Z: Z) }
    var densityFactor: Double { pow(10, logDensityFactor) }
    /// 27.0: ×Z³ (|ψ_Z|² = Z³|ψ_1(Zr)|²: the same shapes as hydrogen, 1/Z the size)
    func density(n: Int) -> Double { densityFactor * 0.05 * pow(Double(Z), 3) / pow(Double(n), 6) }

    /// "Hydrogen atom", "He⁺ ion (Z = 2)"
    var systemTitle: String { Z == 1 ? "Hydrogen atom" : IonData.title(Z: Z) + " ion (Z = \(Z))" }

    func select(_ o: HydrogenOrbital) {
        n = o.n
        l = o.l
        m = o.m
        real = o.real
    }

    func setN(_ value: Int) {
        n = min(max(1, value), HydrogenOrbital.maxN)
        if l >= n { l = n - 1 }
        if abs(m) > l { m = 0 }
    }

    func setL(_ value: Int) {
        l = min(max(0, value), n - 1)
        if abs(m) > l { m = 0 }
    }
}

enum HydrogenQuality: String, CaseIterable, Identifiable {
    case fast = "64³", normal = "100³", fine = "150³"
    var id: String { rawValue }
    var points: Int {
        switch self {
        case .fast: return 64 * 64 * 64
        case .normal: return 1_000_000
        case .fine: return 150 * 150 * 150
        }
    }
}

enum GrotrianScale: String, CaseIterable, Identifiable {
    case energy = "Energy"
    case spread = "∝ −1/n"
    var id: String { rawValue }
}

enum DirectionalPlane: String, CaseIterable, Identifiable {
    case automatic = "Auto", xz = "xz", yz = "yz", xy = "xy"
    var id: String { rawValue }
}

struct HydrogenAnalyticView: View {
    @Bindable var model: AppModel
    private var state: HydrogenViewState { model.hydrogen }

    var body: some View {
        ScrollView {
            VStack(alignment: .leading, spacing: 18) {
                VStack(alignment: .leading, spacing: 4) {
                    Text(state.systemTitle + " · analytic solution")
                        .font(.title2.weight(.semibold))
                    LaTeX.text(state.Z == 1
                               ? "Ψ_{nlm} = N R_{nl}(r) Y_l^m(ϑ, φ), E_n = −1/(2n²) E_h (atomic units, fixed nucleus). Choose the function above; click a level of the diagram or a picture of the gallery."
                               : "Ψ_{nlm} = N R_{nl}(Zr) Y_l^m(ϑ, φ), E_n = −Z²/(2n²) E_h with Z = \(state.Z) (atomic units, fixed nucleus): the hydrogen functions with r → Zr, \(state.Z)× smaller and \(state.Z * state.Z)× more strongly bound. Choose the function above; click a level of the diagram or a picture of the gallery.", size: 12)
                        .font(.callout)
                        .foregroundStyle(.secondary)
                        .fixedSize(horizontal: false, vertical: true)
                }
                SectionTitle("Spectrum")
                HydrogenSpectrumSection(state: state)
                SectionTitle("Eigenfunction")
                HydrogenFunctionCard(state: state)
                SectionTitle("Radial function and radial density")
                HydrogenRadialSection(state: state)
                SectionTitle("Directional diagram of the angular part")
                HydrogenDirectionalSection(state: state)
                SectionTitle("Probability density |ψ|²")
                HydrogenDensitySection(state: state)
                SectionTitle("|ψ|² of a whole shell")
                HydrogenGallerySection(state: state)
            }
            .padding(20)
            .frame(maxWidth: .infinity, alignment: .leading)
        }
        .safeAreaInset(edge: .top, spacing: 0) {
            HydrogenControls(state: state)
        }
    }
}

// MARK: - Controls

private struct HydrogenControls: View {
    @Bindable var state: HydrogenViewState

    var body: some View {
        ScrollView(.horizontal, showsIndicators: false) {
            HStack(spacing: 14) {
                Picker("n", selection: Binding(get: { state.n }, set: { state.setN($0) })) {
                    ForEach(1...HydrogenOrbital.maxN, id: \.self) { Text("\($0)").tag($0) }
                }
                .fixedSize()
                .accessibilityLabel("Principal quantum number n")
                Picker("l", selection: Binding(get: { state.l }, set: { state.setL($0) })) {
                    ForEach(0..<state.n, id: \.self) { l in Text("\(l) (\(HydrogenOrbital.letter(l)))").tag(l) }
                }
                .fixedSize()
                .accessibilityLabel("Angular-momentum quantum number l")
                Picker("Function", selection: $state.m) {
                    ForEach(HydrogenOrbital.mValues(l: state.l, real: state.real), id: \.self) { m in
                        let o = HydrogenOrbital(n: state.n, l: state.l, m: m, real: state.real)
                        Text(o.cartesian == nil ? o.plainName + "  (" + o.phiDescription + ")" : o.plainName).tag(m)
                    }
                }
                .fixedSize()
                .accessibilityLabel("Function")
                Picker("Functions", selection: $state.real) {
                    // 29.0: typeset, so that both have the φ of the equations; m and the imaginary unit upright
                    Image(nsImage: MathLabel.image(#"Real ($\cos \mathrm{m}\varphi$, $\sin \mathrm{m}\varphi$)"#)).tag(true)
                    Image(nsImage: MathLabel.image(#"Complex ($e^{\mathrm{im}\varphi}$)"#)).tag(false)
                }
                .pickerStyle(.segmented)
                .labelsHidden()
                .fixedSize()
                .accessibilityLabel("Real or complex functions")
                MathView(state.Z == 1
                         ? String(format: #"E_{%d} = -\frac{1}{2\cdot %d^2}\,E_\mathrm{h} = %.6f\,E_\mathrm{h}"#,
                                  state.n, state.n, -0.5 / Double(state.n * state.n))
                         : String(format: #"E_{%d} = -\frac{%d^2}{2\cdot %d^2}\,E_\mathrm{h} = %.6f\,E_\mathrm{h}"#,
                                  state.n, state.Z, state.n, state.orbital.energy), size: 14)
            }
            .padding(.horizontal, 20)
            .padding(.vertical, 8)
        }
        .background(.bar)
    }
}

// MARK: - Spectrum

private struct HydrogenSpectrumSection: View {
    @Bindable var state: HydrogenViewState

    var body: some View {
        FittingRow(spacing: 18) {
            VStack(alignment: .leading, spacing: 8) {
                HStack {
                    Text("Energy levels by l")
                        .font(.headline)
                    Spacer()
                    Picker("Scale", selection: $state.scale) {
                        ForEach(GrotrianScale.allCases) { Text($0.rawValue).tag($0) }
                    }
                    .pickerStyle(.segmented)
                    .labelsHidden()
                    .fixedSize()
                }
                GrotrianDiagram(state: state)
                    .frame(height: 380)
                Text("Every level n is n²-fold degenerate; the lines join the levels of the chosen series (Δl = ±1). Click a level to choose n and l.")
                    .font(.caption)
                    .foregroundStyle(.secondary)
                    .fixedSize(horizontal: false, vertical: true)
            }
            .frame(minWidth: 360, idealWidth: 460, maxWidth: 520)
            .dataPanel()

            VStack(alignment: .leading, spacing: 10) {
                HStack {
                    Text("Emission lines n₂ → n₁")
                        .font(.headline)
                    Spacer()
                    Toggle("Reduced mass μ", isOn: $state.reducedMass)
                        .toggleStyle(.checkbox)
                        .help(state.Z == 1
                              ? "Scale the levels by μ/mₑ = mₚ/(mₚ + mₑ) (the measured lines); off: Eₙ = −1/(2n²) Eₕ exactly"
                              : "Scale the levels by μ/mₑ = M/(M + mₑ) with the nucleus of \(IonData.isotopeNames[min(state.Z, IonData.maxZ) - 1]) (the measured lines); off: Eₙ = −Z²/(2n²) Eₕ exactly")
                }
                LineSpectrum(state: state)
                    .frame(height: 170)
                Picker("Series", selection: $state.seriesN1) {
                    ForEach(HydrogenSpectrum.seriesFor(Z: state.Z)) { s in Text(s.name).tag(s.n1) }
                }
                .pickerStyle(.segmented)
                .labelsHidden()
                SeriesTable(state: state)
            }
            .frame(maxWidth: .infinity, alignment: .leading)
            .dataPanel()
        }
    }
}

private struct GrotrianDiagram: View {
    var state: HydrogenViewState
    // 29.0: room for "n = 4  -0.0312" (71 pt); with 64 pt until 28.0 it was cut off at the left
    let left: CGFloat = 82, right: CGFloat = 10, top: CGFloat = 26, bottom: CGFloat = 10
    let columns = HydrogenOrbital.maxN

    /// 27.0: E_n = −Z²/(2n²)
    private func level(_ n: Int) -> Double { -0.5 * Double(state.Z * state.Z) / Double(n * n) }

    private func t(_ e: Double) -> Double {
        let lo = -0.53 * Double(state.Z * state.Z)
        switch state.scale {
        case .energy: return (e - lo) / -lo
        case .spread: return (-(-e).squareRoot() + (-lo).squareRoot()) / (-lo).squareRoot()
        }
    }

    private func y(_ e: Double, _ size: CGSize) -> CGFloat {
        top + (1 - CGFloat(t(e))) * (size.height - top - bottom)
    }

    private func columnWidth(_ size: CGSize) -> CGFloat { (size.width - left - right) / CGFloat(columns) }
    private func x0(_ l: Int, _ size: CGSize) -> CGFloat { left + CGFloat(l) * columnWidth(size) + columnWidth(size) * 0.16 }
    private func x1(_ l: Int, _ size: CGSize) -> CGFloat { x0(l, size) + columnWidth(size) * 0.68 }
    private func xc(_ l: Int, _ size: CGSize) -> CGFloat { (x0(l, size) + x1(l, size)) / 2 }

    var body: some View {
        GeometryReader { geo in
            let size = geo.size
            Canvas { ctx, _ in
                let secondary = Color.secondary
                // ionisation limit
                var limit = Path()
                limit.move(to: CGPoint(x: left, y: y(0, size)))
                limit.addLine(to: CGPoint(x: size.width - right, y: y(0, size)))
                ctx.stroke(limit, with: .color(secondary.opacity(0.6)), style: StrokeStyle(lineWidth: 1, dash: [4, 3]))
                ctx.draw(Text("E = 0").font(.caption2).foregroundStyle(secondary),
                         at: CGPoint(x: left - 6, y: y(0, size)), anchor: .trailing)
                // column labels
                for l in 0..<columns {
                    ctx.draw(Text(HydrogenOrbital.letter(l)).font(.callout),
                             at: CGPoint(x: xc(l, size), y: top - 14))
                }
                // transitions of the series (Δl = ±1)
                let n1 = state.seriesN1
                for n2 in (n1 + 1)...max(n1 + 1, HydrogenOrbital.maxN) where n2 <= HydrogenOrbital.maxN {
                    let line = HydrogenSpectrum.lines(n1: n1, maxN: n2, reducedMass: state.reducedMass, Z: state.Z).last
                    let color = line.flatMap { HydrogenSpectrum.visibleColor($0.wavelengthNm) } ?? secondary.opacity(0.55)
                    for l2 in 0..<n2 {
                        for l1 in [l2 - 1, l2 + 1] where l1 >= 0 && l1 < n1 {
                            var p = Path()
                            p.move(to: CGPoint(x: xc(l2, size), y: y(level(n2), size)))
                            p.addLine(to: CGPoint(x: xc(l1, size), y: y(level(n1), size)))
                            ctx.stroke(p, with: .color(color.opacity(0.7)), lineWidth: 0.8)
                        }
                    }
                }
                // levels
                var lastLabel: CGFloat = -100
                for n in 1...HydrogenOrbital.maxN {
                    let e = level(n)
                    let yy = y(e, size)
                    for l in 0..<n {
                        var p = Path()
                        p.move(to: CGPoint(x: x0(l, size), y: yy))
                        p.addLine(to: CGPoint(x: x1(l, size), y: yy))
                        let chosen = n == state.n && l == state.l
                        ctx.stroke(p, with: .color(chosen ? Color.accentColor : Color.primary.opacity(0.8)),
                                   lineWidth: chosen ? 3.5 : 1.4)
                    }
                    if abs(yy - lastLabel) > 11 {
                        let label = n <= 4 ? String(format: state.Z > 3 ? "n = %d  %.2f" : "n = %d  %.4f", n, e) : "n = \(n)"
                        ctx.draw(Text(label).font(.caption2.monospacedDigit()).foregroundStyle(secondary),
                                 at: CGPoint(x: left - 6, y: yy), anchor: .trailing)
                        lastLabel = yy
                    }
                }
            }
            .contentShape(Rectangle())
            .onTapGesture(coordinateSpace: .local) { p in
                let w = columnWidth(size)
                let l = Int(floor((p.x - left) / w))
                guard l >= 0, l < columns else { return }
                var best: (n: Int, d: CGFloat)?
                for n in (l + 1)...HydrogenOrbital.maxN {
                    let d = abs(y(level(n), size) - p.y)
                    if best == nil || d < best!.d { best = (n, d) }
                }
                guard let b = best, b.d < 10 else { return }
                state.setN(b.n)
                state.setL(l)
            }
        }
        .accessibilityLabel("Energy-level diagram of the " + (state.Z == 1 ? "hydrogen atom" : IonData.title(Z: state.Z) + " ion"))
    }
}

private struct LineSpectrum: View {
    var state: HydrogenViewState
    // 27.0: the wavelengths scale as 1/Z² (He⁺: 20 nm – 3.3 µm, Ar¹⁷⁺: 0.25 – 40 nm)
    var lo: Double { log10(80.0 / Double(state.Z * state.Z)) }
    var hi: Double { log10(13_000.0 / Double(state.Z * state.Z)) }
    let left: CGFloat = 78, right: CGFloat = 10, top: CGFloat = 6, bottom: CGFloat = 22

    /// the ticks 1, 2, 5 × 10^k nm inside the axis
    private var ticks: [(Double, String)] {
        var out: [(Double, String)] = []
        var decade = pow(10, floor(lo))
        while decade <= pow(10, hi) {
            for f in [1.0, 2.0, 5.0] {
                let nm = f * decade
                guard log10(nm) >= lo - 1e-9, log10(nm) <= hi + 1e-9 else { continue }
                let label: String
                if nm >= 1000 {
                    label = String(format: "%g µm", nm / 1000)
                } else if nm >= 0.1 {
                    label = String(format: "%g nm", nm)
                } else {
                    label = String(format: "%g pm", nm * 1000)
                }
                out.append((nm, label))
            }
            decade *= 10
        }
        return out
    }

    private func x(_ nm: Double, _ size: CGSize) -> CGFloat {
        left + CGFloat((log10(nm) - lo) / (hi - lo)) * (size.width - left - right)
    }

    var body: some View {
        GeometryReader { geo in
            let size = geo.size
            let rows = HydrogenSpectrum.seriesFor(Z: state.Z)
            let rowH = (size.height - top - bottom) / CGFloat(rows.count)
            Canvas { ctx, _ in
                // the visible band (27.0: the part inside the axis; none for Z ≥ 5)
                let x0v = max(x(380, size), left), x1v = min(x(750, size), size.width - right)
                let vis = CGRect(x: x0v, y: top, width: max(0, x1v - x0v), height: size.height - top - bottom)
                let stops = stride(from: 380.0, through: 750.0, by: 15).map { nm in
                    Gradient.Stop(color: (HydrogenSpectrum.visibleColor(nm) ?? .clear).opacity(0.22),
                                  location: CGFloat((log10(nm) - log10(380)) / (log10(750) - log10(380))))
                }
                if vis.width > 0 {
                    ctx.fill(Path(vis), with: .linearGradient(Gradient(stops: stops), startPoint: CGPoint(x: x(380, size), y: 0),
                                                              endPoint: CGPoint(x: x(750, size), y: 0)))
                }
                for (k, s) in rows.enumerated() {
                    let y0 = top + CGFloat(k) * rowH, y1 = y0 + rowH
                    let chosen = s.n1 == state.seriesN1
                    if chosen {
                        ctx.fill(Path(CGRect(x: left, y: y0, width: size.width - left - right, height: rowH)),
                                 with: .color(Color.accentColor.opacity(0.08)))
                    }
                    ctx.draw(Text(s.name).font(.caption.weight(chosen ? .semibold : .regular)),
                             at: CGPoint(x: left - 6, y: (y0 + y1) / 2), anchor: .trailing)
                    for line in HydrogenSpectrum.lines(n1: s.n1, maxN: HydrogenOrbital.maxN, reducedMass: state.reducedMass, Z: state.Z) {
                        let xx = x(line.wavelengthNm, size)
                        var p = Path()
                        p.move(to: CGPoint(x: xx, y: y0 + 2))
                        p.addLine(to: CGPoint(x: xx, y: y1 - 2))
                        ctx.stroke(p, with: .color(HydrogenSpectrum.visibleColor(line.wavelengthNm) ?? .primary),
                                   lineWidth: line.n2 == s.n1 + 1 ? 2 : 1.2)
                    }
                    let lim = 1e7 / (HydrogenSpectrum.limit(n1: s.n1, reducedMass: state.reducedMass, Z: state.Z) * HydrogenSpectrum.hartreeToCm)
                    var p = Path()
                    p.move(to: CGPoint(x: x(lim, size), y: y0 + 2))
                    p.addLine(to: CGPoint(x: x(lim, size), y: y1 - 2))
                    ctx.stroke(p, with: .color(.secondary), style: StrokeStyle(lineWidth: 1, dash: [2, 2]))
                }
                // the wavelength axis
                let axisY = size.height - bottom
                var axis = Path()
                axis.move(to: CGPoint(x: left, y: axisY))
                axis.addLine(to: CGPoint(x: size.width - right, y: axisY))
                ctx.stroke(axis, with: .color(.secondary), lineWidth: 1)
                for (nm, label) in ticks {
                    let xx = x(nm, size)
                    var t = Path()
                    t.move(to: CGPoint(x: xx, y: axisY))
                    t.addLine(to: CGPoint(x: xx, y: axisY + 4))
                    ctx.stroke(t, with: .color(.secondary), lineWidth: 1)
                    ctx.draw(Text(label).font(.caption2).foregroundStyle(.secondary), at: CGPoint(x: xx, y: axisY + 12))
                }
            }
            .contentShape(Rectangle())
            .onTapGesture(coordinateSpace: .local) { p in
                let k = Int((p.y - top) / rowH)
                if k >= 0, k < rows.count { state.seriesN1 = rows[k].n1 }
            }
        }
        .accessibilityLabel("Line spectrum of the " + (state.Z == 1 ? "hydrogen atom" : IonData.title(Z: state.Z) + " ion"))
    }
}

private struct SeriesTable: View {
    var state: HydrogenViewState
    private static let prefix = [1: "Ly", 2: "H", 3: "Pa", 4: "Br", 5: "Pf", 6: "Hu"]

    /// 27.0: about seven significant digits, so that the columns of the heavy ions (ν̃ ≈ 10⁷ cm⁻¹,
    /// ΔE ≈ 10² E_h for Ar¹⁷⁺) fit as those of hydrogen
    static func wavenumber(_ v: Double) -> String {
        String(format: v >= 1e6 ? "%.0f" : "%.1f", v)
    }

    static func hartree(_ e: Double) -> String {
        String(format: e >= 100 ? "%.4f" : (e >= 1 ? "%.5f" : "%.6f"), e)
    }

    var body: some View {
        let n1 = state.seriesN1
        let lines = HydrogenSpectrum.lines(n1: n1, maxN: HydrogenOrbital.maxN, reducedMass: state.reducedMass, Z: state.Z)
        let limit = HydrogenSpectrum.limit(n1: n1, reducedMass: state.reducedMass, Z: state.Z)
        // 27.0: Lyman α, Hα, … for hydrogen; the ions by their levels
        let prefix = state.Z == 1 ? (SeriesTable.prefix[n1] ?? "") : ""
        return Grid(alignment: .trailing, horizontalSpacing: 16, verticalSpacing: 3) {
            GridRow {
                Text("line").gridColumnAlignment(.leading)
                Text("n₂ → n₁")
                Text(state.Z > 4 ? "λ (nm)" : "λ (nm, vacuum)")
                    .help("Vacuum wavelength" + (state.Z > 4 ? " (X-ray region)" : ""))
                Text("ν̃ (cm⁻¹)")
                LaTeX.text("ΔE (E_h)", size: 10, weight: .semibold)
                Text("ΔE (eV)")
            }
            .font(.caption.weight(.semibold))
            .foregroundStyle(.secondary)
            Divider().gridCellUnsizedAxes(.horizontal)
            ForEach(lines) { line in
                GridRow {
                    HStack(spacing: 5) {
                        Circle()
                            .fill(HydrogenSpectrum.visibleColor(line.wavelengthNm) ?? Color.secondary.opacity(0.4))
                            .frame(width: 8, height: 8)
                        Text(prefix + line.greek)
                    }
                    Text("\(line.n2) → \(line.n1)")
                    Text(String(format: line.wavelengthNm < 10 ? "%.4f" : "%.2f", line.wavelengthNm))
                    Text(SeriesTable.wavenumber(line.wavenumber))
                    Text(SeriesTable.hartree(line.deltaE))
                    Text(String(format: "%.4f", line.electronVolts))
                }
            }
            GridRow {
                Text("limit")
                Text("∞ → \(n1)")
                Text(String(format: 1e7 / (limit * HydrogenSpectrum.hartreeToCm) < 10 ? "%.4f" : "%.2f", 1e7 / (limit * HydrogenSpectrum.hartreeToCm)))
                Text(SeriesTable.wavenumber(limit * HydrogenSpectrum.hartreeToCm))
                Text(SeriesTable.hartree(limit))
                Text(String(format: "%.4f", limit * HydrogenSpectrum.hartreeToEV))
            }
            .foregroundStyle(.secondary)
        }
        .font(.callout.monospacedDigit())
        .textSelection(.enabled)
    }
}

// MARK: - The chosen function

private struct HydrogenFunctionCard: View {
    var state: HydrogenViewState

    var body: some View {
        let o = state.orbital
        return VStack(alignment: .leading, spacing: 12) {
            HStack(alignment: .firstTextBaseline, spacing: 12) {
                LaTeX.text(o.latexName, size: 22, weight: .semibold)
                Text(quantumNumbers(o))
                    .foregroundStyle(.secondary)
            }
            ScrollView(.horizontal, showsIndicators: false) {
                MathView(HydrogenFormula.latex(o), size: 18)
                    .padding(.vertical, 6)
            }
            if o.real && o.m != 0 {
                ScrollView(.horizontal, showsIndicators: false) {
                    MathView(realCombination(o), size: 15)
                }
            }
            FittingRow(spacing: 30, lineSpacing: 4) {
                VStack(alignment: .leading, spacing: 4) {
                    InfoRow("Energy Eₙ", String(format: "%.8f Eₕ", o.energy))
                    InfoRow("", String(format: "%.5f eV", o.energy * HydrogenSpectrum.hartreeToEV))
                    InfoRow("Degeneracy", "\(o.n * o.n)")
                }
                .frame(minWidth: 200, maxWidth: 280)
                VStack(alignment: .leading, spacing: 4) {
                    InfoRow(o.Z == 1 ? "⟨r⟩ = (3n² − l(l+1))/2" : "⟨r⟩ = (3n² − l(l+1))/(2Z)", String(format: o.Z == 1 ? "%.2f bohr" : "%.3f bohr", o.meanRadius))
                    InfoRow("Radial nodes n − l − 1", "\(o.radialNodes)")
                    InfoRow("Angular nodes l", "\(o.angularNodes)")
                }
                .frame(minWidth: 230, maxWidth: 320)
                VStack(alignment: .leading, spacing: 4) {
                    InfoRow("|l| = √(l(l+1)) ℏ", String(format: "%.4f ℏ", Double(o.l * (o.l + 1)).squareRoot()))
                    HStack(alignment: .firstTextBaseline) {
                        LaTeX.text("l_z", size: 13)
                            .foregroundStyle(.secondary)
                        Spacer(minLength: 20)
                        Text(o.real && o.m != 0 ? "±\(abs(o.m)) ℏ (mixture)" : "\(o.m) ℏ")
                            .monospacedDigit()
                    }
                }
                .frame(minWidth: 200, maxWidth: 280)
            }
            .font(.callout)
        }
        .frame(maxWidth: .infinity, alignment: .leading)
        .dataPanel()
    }

    private func quantumNumbers(_ o: HydrogenOrbital) -> String {
        var text = "n = \(o.n), l = \(o.l), m"
        text += o.real ? " (real) = \(o.m)" : " = \(o.m)"
        if o.real && o.m != 0 { text += "  (\(o.phiDescription))" }
        return text
    }

    private func realCombination(_ o: HydrogenOrbital) -> String {
        let k = abs(o.m)
        let base = "\(o.n)\\mathrm{" + HydrogenOrbital.letter(o.l) + "}"   // the orbital letter upright
        // the Cartesian label in TeX (Latin Modern Math has no ² ³ glyphs: x²−y² → x^2-y^2)
        let tex = o.cartesian.map { $0.replacingOccurrences(of: "²", with: "^2").replacingOccurrences(of: "³", with: "^3")
            .replacingOccurrences(of: "−", with: "-") }
        let sub = tex.map { "_{\($0)}" } ?? "_{" + (o.m > 0 ? "+" : "-") + "\(k)}"
        let plus = base + "_{+\(k)}", minus = base + "_{-\(k)}"
        if o.m > 0 {
            return base + sub + #" = \frac{1}{\sqrt{2}}\left("# + plus + " + " + minus + #"\right)"#
        }
        return base + sub + #" = \frac{1}{\mathrm{i}\sqrt{2}}\left("# + plus + " - " + minus + #"\right)"#
    }
}

// MARK: - Radial function and density

private struct RadialPoint: Identifiable {
    let id: Int
    let r: Double
    let value: Double
    let series: String
}

private struct HydrogenRadialSection: View {
    @Bindable var state: HydrogenViewState

    private struct Curves {
        var R: [RadialPoint] = []
        var P: [RadialPoint] = []
        var nodes: [Double] = []
        var rMax: Double = 0
        var mean: Double = 0
        var axis = (end: 1.0, step: 0.5)
    }

    /// the end of the curves: where the radial density of ns (the most extended) has 99.9 % inside
    private func rEnd(_ n: Int, Z: Int) -> Double {
        let count = 3000
        let top = (5.0 * Double(n * n) + 20) / Double(Z)
        let r = (0..<count).map { Double($0) * top / Double(count - 1) }
        guard let R = try? PsiLabEngine.hydrogenRadial(n: n, l: 0, r: r, Z: Z) else { return top }
        var cum = 0.0
        for k in 1..<count {
            let a = R[k - 1] * r[k - 1], b = R[k] * r[k]
            cum += 0.5 * (a * a + b * b) * (r[k] - r[k - 1])
            if cum >= 0.999 { return max(4 / Double(Z), r[k] * 1.05) }
        }
        return top
    }

    private func curves() -> Curves {
        let o = state.orbital
        let end = rEnd(o.n, Z: o.Z)
        let count = 600
        let r = (0..<count).map { Double($0) * end / Double(count - 1) }
        var c = Curves()
        c.axis = AxisSteps.fromZero(to: end)
        let ls = state.allL ? Array(0..<o.n) : [o.l]
        var id = 0
        for l in ls {
            guard let R = try? PsiLabEngine.hydrogenRadial(n: o.n, l: l, r: r, Z: o.Z) else { continue }
            let name = "\(o.n)" + HydrogenOrbital.letter(l)
            for k in r.indices {
                c.R.append(RadialPoint(id: id, r: r[k], value: R[k], series: name))
                c.P.append(RadialPoint(id: id, r: r[k], value: r[k] * r[k] * R[k] * R[k], series: name))
                id += 1
            }
            if l == o.l {
                // 29.0: refined between the plotted points (28.0 gave the best point itself: 1.005 bohr for 1s)
                let features = RadialFeatures(r: r, R: R) { (try? PsiLabEngine.hydrogenRadial(n: o.n, l: l, r: $0, Z: o.Z)) ?? [] }
                c.nodes = features.nodes
                c.rMax = features.maximum
            }
        }
        c.mean = o.meanRadius
        return c
    }

    var body: some View {
        let c = curves()
        let o = state.orbital
        VStack(alignment: .leading, spacing: 10) {
            HStack(spacing: 18) {
                chart(c.R, y: "N_{nl}R_{nl}(r) (bohr⁻³ᐟ²)", axis: c.axis, nodes: c.nodes, marks: [], zeroLine: true)
                chart(c.P, y: "P(r) = r²N_{nl}²R_{nl}² (bohr⁻¹)", axis: c.axis, nodes: c.nodes,
                      marks: state.allL ? [] : [("maximum", c.rMax), ("⟨r⟩", c.mean)], zeroLine: false)
            }
            HStack(spacing: 16) {
                Toggle("All l of n = \(o.n)", isOn: $state.allL)
                    .toggleStyle(.checkbox)
                if !state.allL {
                    Text(radialCaption(o, c))
                        .font(.caption.monospacedDigit())
                        .foregroundStyle(.secondary)
                        .textSelection(.enabled)
                }
            }
            LaTeX.text("The probability of finding the electron between r and r + dr is P(r) dr = 4πr²|ψ|² dr for s functions and r²N_{nl}²R_{nl}² dr in general (the angular part integrates to 1). The normalised radial functions N_{nl}R_{nl}(r) depend on n and l only.", size: 10)
                .font(.caption)
                .foregroundStyle(.secondary)
                .fixedSize(horizontal: false, vertical: true)
        }
        .dataPanel()
    }

    private func radialCaption(_ o: HydrogenOrbital, _ c: Curves) -> String {
        var text = String(format: "%@: maximum of P(r) at %.3f bohr, ⟨r⟩ = %.2f bohr", o.plainName, c.rMax, c.mean)
        if c.nodes.isEmpty {
            text += ", no radial node"
        } else {
            let list: [String] = c.nodes.map { String(format: "%.3f", $0) }
            text += ", radial nodes at " + list.joined(separator: ", ") + " bohr"
        }
        return text
    }

    private func chart(_ points: [RadialPoint], y: String, axis: (end: Double, step: Double), nodes: [Double],
                       marks: [(String, Double)], zeroLine: Bool) -> some View {
        // 29.0: a label that would leave the chart moves inwards. By default Charts makes room for it by widening the
        // axis (to −5 bohr for 1s); the r axis is given for the same reason
        let inside = AnnotationOverflowResolution(x: .fit(to: .chart), y: .automatic)
        return Chart {
            ForEach(points) { p in
                LineMark(x: .value("r (bohr)", p.r), y: .value(LaTeX.plain(y), p.value), series: .value("function", p.series))
                    .foregroundStyle(by: .value("function", p.series))
                    .lineStyle(StrokeStyle(lineWidth: 2))
            }
            if zeroLine {
                RuleMark(y: .value("zero", 0))
                    .foregroundStyle(Color.secondary.opacity(0.6))
                    .lineStyle(StrokeStyle(lineWidth: 1))
            }
            if !state.allL {
                ForEach(Array(nodes.enumerated()), id: \.offset) { _, r in
                    RuleMark(x: .value("node", r))
                        .foregroundStyle(Color.secondary.opacity(0.7))
                        .lineStyle(StrokeStyle(lineWidth: 1, dash: [3, 3]))
                }
            }
            // 29.0: the label of the left line ends at it, that of the right line starts at it (they overlapped);
            // ⟨r⟩ is the right one up to n = 3, the maximum for most functions from n = 4 on
            ForEach(Array(marks.enumerated()), id: \.offset) { _, mark in
                RuleMark(x: .value(mark.0, mark.1))
                    .foregroundStyle(mark.0 == "⟨r⟩" ? Color.orange : Color.green)
                    .lineStyle(StrokeStyle(lineWidth: 1.2, dash: mark.0 == "⟨r⟩" ? [5, 3] : []))
                    .annotation(position: .top, alignment: marks.allSatisfy { mark.1 <= $0.1 } ? .trailing : .leading,
                                overflowResolution: inside) {
                        Text(mark.0).font(.caption2).foregroundStyle(.secondary).padding(.horizontal, 2)
                    }
            }
        }
        .chartXScale(domain: 0...axis.end)
        // with a mark at the end: on a given range Charts chose 0, 25, 50, 75 for 5s (0 … 80), without room for "75"
        .chartXAxis { AxisMarks(values: AxisSteps.ticks(0...axis.end, step: axis.step)) }
        .chartXAxisLabel("r (bohr)")
        // 29.0: the title stands above the labels of the lines; from n = 5 on "maximum" ran into it
        .chartYAxisLabel(spacing: 16) { LaTeX.text(y, size: 10) }
        .chartLegend(state.allL ? .visible : .hidden)
        .frame(minHeight: 272)
        .frame(maxWidth: .infinity)
        .accessibilityLabel(LaTeX.plain(y))
    }
}

// MARK: - Directional diagram

private struct HydrogenDirectionalSection: View {
    @Bindable var state: HydrogenViewState
    @State private var mesh: ColoredMesh?
    @State private var radius = 1.0
    @State private var serial = 0
    @State private var builtFor: HydrogenOrbital?

    var body: some View {
        let o = state.orbital
        VStack(alignment: .leading, spacing: 10) {
            FormulaLine(orbital: o)
            FittingRow(spacing: 18) {
                VStack(alignment: .leading, spacing: 6) {
                    ZStack {
                        if let mesh {
                            HydrogenSceneView(meshes: [mesh], extent: radius, serial: serial)
                        } else {
                            ProgressView()
                        }
                    }
                    .frame(width: 360, height: 360)
                    .clipShape(RoundedRectangle(cornerRadius: 8))
                    Text("3D: drag to rotate, scroll to zoom")
                        .font(.caption)
                        .foregroundStyle(.secondary)
                }
                VStack(alignment: .leading, spacing: 6) {
                    PolarSection(orbital: o, plane: state.plane)
                        .frame(width: 360, height: 360)
                    Picker("Plane", selection: $state.plane) {
                        ForEach(DirectionalPlane.allCases) { Text($0.rawValue).tag($0) }
                    }
                    .pickerStyle(.segmented)
                    .frame(width: 260)
                }
                VStack(alignment: .leading, spacing: 8) {
                    if o.real { SignLegend() } else { PhaseLegend() }
                    LaTeX.text("Rules: ϑ and φ define a direction; a vector of length |Y(ϑ, φ)| is drawn in that direction; the tips are joined; the sign (or the phase) is marked by the colour. The radial nodes are not seen: they belong to R_{nl}(r). The vector length is |N_{lm}Y_l^m|, the normalised spherical harmonic.", size: 10)
                        .font(.caption)
                        .foregroundStyle(.secondary)
                        .fixedSize(horizontal: false, vertical: true)
                    if !o.real && o.m != 0 {
                        LaTeX.text("A complex function: |Y_l^m| does not depend on φ (a body of revolution about z); the colour gives the phase mφ. Choose Real to draw the combinations p_x, p_y, d_{xy}, ….", size: 10)
                            .font(.caption)
                            .foregroundStyle(.orange)
                            .fixedSize(horizontal: false, vertical: true)
                    }
                }
                .frame(minWidth: 200, maxWidth: 300)
            }
        }
        .dataPanel()
        .task(id: o) {
            guard builtFor != o else { return }
            let result = await Task.detached(priority: .userInitiated) { try? HydrogenMeshes.directional(o) }.value
            if Task.isCancelled { return }
            if let result {
                mesh = result.mesh
                radius = result.radius
                serial += 1
                builtFor = o
            }
        }
    }
}

/// The directional diagram in a plane through the nucleus: r(α) = |Y| along the directions of the
/// plane, coloured by the sign (phase).
private struct PolarSection: View {
    var orbital: HydrogenOrbital
    var plane: DirectionalPlane

    private struct Curve {
        var points: [CGPoint] = []   // in the plane's coordinates (u, v)
        var colors: [Color] = []
        var plane: DirectionalPlane = .xz
        var radius = 1.0
    }

    /// directions of a plane: (u, v) → (x, y, z)
    private static func direction(_ p: DirectionalPlane, _ a: Double) -> (Double, Double, Double) {
        switch p {
        case .xy: return (cos(a), sin(a), 0)
        case .yz: return (0, cos(a), sin(a))
        default: return (cos(a), 0, sin(a))
        }
    }

    private static func curve(_ o: HydrogenOrbital, _ p: DirectionalPlane) -> Curve? {
        let count = 721
        var theta: [Double] = [], phi: [Double] = []
        for k in 0..<count {
            let a = Double(k) * 2 * Double.pi / Double(count - 1)
            let d = direction(p, a)
            theta.append(acos(max(-1, min(1, d.2))))
            phi.append(atan2(d.1, d.0))
        }
        guard let y = try? PsiLabEngine.hydrogenAngular(l: o.l, m: o.m, real: o.real, theta: theta, phi: phi) else { return nil }
        var c = Curve()
        c.plane = p
        c.radius = max(1e-12, y.map(abs).max() ?? 1)
        for k in 0..<count {
            let a = Double(k) * 2 * Double.pi / Double(count - 1)
            let r = abs(y[k])
            c.points.append(CGPoint(x: r * cos(a), y: r * sin(a)))
            let rgb = o.real ? (y[k] < 0 ? HydrogenColors.negative : HydrogenColors.positive)
                : HydrogenColors.phase(Double(o.m) * phi[k] + (y[k] < 0 ? Double.pi : 0))
            c.colors.append(Color(red: Double(rgb.0), green: Double(rgb.1), blue: Double(rgb.2)))
        }
        return c
    }

    private var chosen: Curve? {
        if plane != .automatic { return PolarSection.curve(orbital, plane) }
        // the plane in which the function is largest (xz first)
        let all = [DirectionalPlane.xz, .yz, .xy].compactMap { PolarSection.curve(orbital, $0) }
        return all.max { a, b in a.radius < b.radius * (1 - 1e-9) }
    }

    var body: some View {
        let c = chosen
        let axes: (String, String) = {
            switch c?.plane ?? .xz {
            case .xy: return ("x", "y")
            case .yz: return ("y", "z")
            default: return ("x", "z")
            }
        }()
        Canvas { ctx, size in
            guard let c else { return }
            let center = CGPoint(x: size.width / 2, y: size.height / 2)
            let scale = (min(size.width, size.height) / 2 - 22) / CGFloat(c.radius)
            var ax = Path()
            ax.move(to: CGPoint(x: 10, y: center.y))
            ax.addLine(to: CGPoint(x: size.width - 10, y: center.y))
            ax.move(to: CGPoint(x: center.x, y: size.height - 10))
            ax.addLine(to: CGPoint(x: center.x, y: 10))
            ctx.stroke(ax, with: .color(.secondary.opacity(0.6)), lineWidth: 1)
            ctx.draw(Text(axes.0).font(.callout.italic()), at: CGPoint(x: size.width - 12, y: center.y - 10))
            ctx.draw(Text(axes.1).font(.callout.italic()), at: CGPoint(x: center.x + 10, y: 14))
            for k in 1..<c.points.count {
                var p = Path()
                let a = c.points[k - 1], b = c.points[k]
                p.move(to: CGPoint(x: center.x + a.x * scale, y: center.y - a.y * scale))
                p.addLine(to: CGPoint(x: center.x + b.x * scale, y: center.y - b.y * scale))
                ctx.stroke(p, with: .color(c.colors[k]), lineWidth: 2.2)
            }
            ctx.draw(LaTeX.text(String(format: "|Y|_{max} = %.3f", c.radius), size: 10).foregroundStyle(.secondary),
                     at: CGPoint(x: 8, y: size.height - 8), anchor: .bottomLeading)
        }
        .background(Color(nsColor: .textBackgroundColor), in: RoundedRectangle(cornerRadius: 8))
        .accessibilityLabel("Directional diagram in the \(axes.0)\(axes.1) plane")
    }
}

// MARK: - |ψ|² surface

private struct HydrogenDensitySection: View {
    @Bindable var state: HydrogenViewState
    @State private var meshes: [ColoredMesh] = []
    @State private var info: HydrogenSurfaces?
    @State private var serial = 0
    @State private var computing = false
    @State private var problem: String?
    @State private var seconds = 0.0
    /// the half width of the view: where |Ψ|² reaches the smallest density of the slider (×0.01),
    /// the same for every density, so that the surface grows and shrinks on the screen
    @State private var frame = 1.0

    private struct Key: Equatable {
        var orbital: HydrogenOrbital
        var density: Double
        var points: Int
    }

    var body: some View {
        let o = state.orbital
        let density = state.density(n: o.n)
        VStack(alignment: .leading, spacing: 10) {
        FormulaLine(orbital: o)
        FittingRow(spacing: 18) {
            ZStack {
                if !meshes.isEmpty, info != nil {
                    HydrogenSceneView(meshes: meshes, extent: frame, serial: serial)
                } else if let problem {
                    Text(problem)
                        .foregroundStyle(.secondary)
                        .padding()
                } else if let info, meshes.isEmpty {
                    Text(String(format: "|ψ|² stays below %.3g (largest value %.3g): choose a smaller density.", density, info.maxDensity))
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
                LaTeX.text(o.latexName, size: 18, weight: .semibold)
                MathView(state.Z == 1
                         ? String(format: #"|\Psi|^2 = %@\cdot\frac{0.05}{\mathrm{n}^6} = %@"#, factorText, scientific(density))
                         : String(format: #"|\Psi|^2 = %@\cdot\frac{0.05\,Z^3}{\mathrm{n}^6} = %@"#, factorText, scientific(density)), size: 15)
                VStack(alignment: .leading, spacing: 2) {
                    Text("Density of the surface")
                        .font(.caption)
                        .foregroundStyle(.secondary)
                    Slider(value: $state.logDensityFactor, in: -2...2) {
                        Text("Density")
                    } minimumValueLabel: {
                        Text("×0.01").font(.caption2)
                    } maximumValueLabel: {
                        Text("×100").font(.caption2)
                    }
                    .frame(maxWidth: 280)
                    Button("Reset to 0.05/n⁶") { state.logDensityFactor = 0 }
                        .controlSize(.small)
                        .disabled(state.logDensityFactor == 0)
                }
                Picker("Grid", selection: $state.quality) {
                    ForEach(HydrogenQuality.allCases) { Text($0.rawValue + " points").tag($0) }
                }
                .fixedSize()
                if o.real { SignLegend() } else { HeightLegend() }
                if let info {
                    VStack(alignment: .leading, spacing: 3) {
                        InfoRow("Cube", String(format: "±%.1f bohr", info.halfWidth))
                        InfoRow("Largest |ψ|² on the grid", String(format: "%.3g bohr⁻³", info.maxDensity))
                        InfoRow("Triangles", "\(meshes.reduce(0) { $0 + $1.triangleCount })")
                        InfoRow("Time", String(format: "%.2f s", seconds))
                    }
                    .font(.caption)
                    .frame(maxWidth: 300)
                }
                Text("The region where |ψ|² exceeds the density (0.05/n⁶ in the middle of the slider), in a cube that reaches just beyond the surface. Nodal planes and cones of the angular part and the nodal spheres of the radial part cut the region into lobes." + (state.Z == 1 ? "" : " For Z = \(state.Z) the density is 0.05·Z³/n⁶: the surfaces of hydrogen, \(state.Z) times smaller (|ψ_Z(r)|² = Z³|ψ_H(Zr)|²)."))
                    .font(.caption)
                    .foregroundStyle(.secondary)
                    .fixedSize(horizontal: false, vertical: true)
                    .frame(maxWidth: 300)
            }
            .frame(minWidth: 260, alignment: .leading)
        }
        }
        .dataPanel()
        .task(id: Key(orbital: o, density: density, points: state.quality.points)) {
            // a short pause while the slider moves
            try? await Task.sleep(for: .milliseconds(120))
            if Task.isCancelled { return }
            computing = true
            problem = nil
            let start = Date()
            let points = state.quality.points
            do {
                let surfaces = try await Task.detached(priority: .userInitiated) {
                    try PsiLabEngine.hydrogenSurface(n: o.n, l: o.l, m: o.m, real: o.real, density: density, maxPoints: points, Z: o.Z)
                }.value
                let colored = await Task.detached(priority: .userInitiated) { HydrogenMeshes.surface(surfaces, coloring: o.real ? .sign : .height) }.value
                let reach = await Task.detached(priority: .userInitiated) {
                    HydrogenMeshes.reach(n: o.n, l: o.l, density: 0.01 * 0.05 * pow(Double(o.Z), 3) / pow(Double(o.n), 6), Z: o.Z)
                }.value
                if Task.isCancelled { return }
                frame = reach * 1.04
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

    private var factorText: String {
        let f = state.densityFactor
        return f == 1 ? "1" : String(format: "%.3g", f)
    }

    private func scientific(_ v: Double) -> String {
        let e = Int(floor(log10(v)))
        let mant = v / pow(10, Double(e))
        return String(format: "%.2f", mant) + #"\cdot 10^{"# + "\(e)}"
    }
}

/// The chosen eigenfunction in closed form (Ψ_nlm = …, LaTeX fonts) above a 3D viewer.
private struct FormulaLine: View {
    var orbital: HydrogenOrbital

    var body: some View {
        HStack(alignment: .center, spacing: 12) {
            LaTeX.text(orbital.latexName, size: 15, weight: .semibold)
            ScrollView(.horizontal, showsIndicators: false) {
                MathView(HydrogenFormula.latex(orbital), size: 16)
                    .padding(.vertical, 4)
            }
        }
    }
}

// MARK: - Panels side by side

/// 29.0: views side by side as in an HStack (aligned at the top) while their smallest widths fit, continued
/// below otherwise. As HStacks the sections of the Analytic pages needed more than the 840 pt that the
/// default window leaves beside the sidebar: the page grew under the sidebar and past the right edge, and
/// the tabs of Methods with it.
nonisolated struct FittingRow: Layout {
    var spacing: CGFloat
    var lineSpacing: CGFloat = 18

    private struct Item {
        var index: Int
        var proposal: ProposedViewSize
        var size: CGSize
    }

    /// the lines with the sizes of their views
    private func lines(_ width: CGFloat?, _ subviews: Subviews) -> [[Item]] {
        guard let width, width.isFinite else {
            return [subviews.indices.map { Item(index: $0, proposal: .unspecified, size: subviews[$0].sizeThatFits(.unspecified)) }]
        }
        let least = subviews.map { $0.sizeThatFits(ProposedViewSize(width: 0, height: nil)).width }
        var groups: [[Int]] = []
        var used: CGFloat = 0
        for k in subviews.indices {
            // half a point of tolerance for rounded widths
            if !groups.isEmpty, used + spacing + least[k] <= width + 0.5 {
                groups[groups.count - 1].append(k)
                used += spacing + least[k]
            } else {
                groups.append([k])
                used = least[k]
            }
        }
        return groups.map { group in
            // as an HStack: an equal share of what is left, the least flexible view first, but not more
            // than leaves the others their smallest widths
            let flexibility = group.map { subviews[$0].sizeThatFits(ProposedViewSize(width: 100_000, height: nil)).width - least[$0] }
            var left = width - spacing * CGFloat(group.count - 1)
            var needed = group.reduce(0) { $0 + least[$1] }
            var items: [Item] = []
            for (done, j) in group.indices.sorted(by: { flexibility[$0] < flexibility[$1] }).enumerated() {
                needed -= least[group[j]]
                let share = ProposedViewSize(width: max(0, min(left / CGFloat(group.count - done), left - needed)), height: nil)
                let size = subviews[group[j]].sizeThatFits(share)
                left -= size.width
                items.append(Item(index: group[j], proposal: share, size: size))
            }
            return items.sorted { $0.index < $1.index }
        }
    }

    func sizeThatFits(proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) -> CGSize {
        let all = lines(proposal.width, subviews)
        let widths = all.map { line in line.reduce(0) { $0 + $1.size.width } + spacing * CGFloat(max(0, line.count - 1)) }
        let heights = all.map { line in line.map(\.size.height).max() ?? 0 }
        return CGSize(width: widths.max() ?? 0,
                      height: heights.reduce(0, +) + lineSpacing * CGFloat(max(0, all.count - 1)))
    }

    func placeSubviews(in bounds: CGRect, proposal: ProposedViewSize, subviews: Subviews, cache: inout ()) {
        var y = bounds.minY
        for line in lines(proposal.width ?? bounds.width, subviews) {
            var x = bounds.minX
            for item in line {
                subviews[item.index].place(at: CGPoint(x: x, y: y), anchor: .topLeading, proposal: item.proposal)
                x += item.size.width + spacing
            }
            y += (line.map(\.size.height).max() ?? 0) + lineSpacing
        }
    }
}

// MARK: - Gallery of a shell

/// The |ψ|² surface of one function of the gallery.
struct HydrogenGalleryEntry {
    var meshes: [ColoredMesh]
    /// the half width of the cube shown (bohr)
    var halfWidth: Double
    /// the pictures in the light and in the dark appearance
    var light: NSImage?
    var dark: NSImage?
}

/// Every function of a shell. 29.0: a column for each l = 0 … n − 1, m = −l … +l downwards, m = 0 of every
/// column on the middle line (until 28.0 a row for each l). The picture under the pointer becomes a 3D
/// viewer (drag to rotate, scroll to zoom): one live SceneKit view at a time, however many functions the
/// shell has; the pictures come from one shared off-screen renderer. The surfaces (grid 50³) are computed
/// one after the other while the overview is on the page, and kept for the session.
private struct HydrogenGallerySection: View {
    @Bindable var state: HydrogenViewState
    @Environment(\.colorScheme) private var colorScheme
    @State private var hovered: String?
    private let side: CGFloat = 170

    /// what the pictures depend on
    private struct Key: Hashable {
        var n: Int
        var real: Bool
        var Z: Int
        var logDensity: Double
        var dark: Bool
    }

    private func key(_ o: HydrogenOrbital) -> String {
        "\(o.id)-\(String(format: "%.3f", state.logDensityFactor))"
    }

    var body: some View {
        let n = state.galleryN
        VStack(alignment: .leading, spacing: 10) {
            HStack(spacing: 14) {
                Picker("Shell n", selection: $state.galleryN) {
                    ForEach(1...HydrogenOrbital.maxN, id: \.self) { Text("\($0)").tag($0) }
                }
                .fixedSize()
                if state.real { SignLegend() } else { HeightLegend() }
            }
            LaTeX.text(galleryCaption, size: 10)
                .foregroundStyle(.secondary)
                .fixedSize(horizontal: false, vertical: true)
            ScrollView(.horizontal, showsIndicators: true) {
                // columns of 2l + 1 pictures, centred: m = 0 of every column on the middle line
                HStack(alignment: .center, spacing: 10) {
                    ForEach(0..<n, id: \.self) { l in
                        VStack(spacing: 10) {
                            ForEach(HydrogenOrbital.column(n: n, l: l, real: state.real, Z: state.Z)) { cell($0) }
                        }
                    }
                }
                .padding(.bottom, 10)
            }
        }
        .dataPanel()
        .task(id: Key(n: n, real: state.real, Z: state.Z, logDensity: state.logDensityFactor, dark: colorScheme == .dark)) {
            await draw(n: n, dark: colorScheme == .dark)
        }
    }

    private var galleryCaption: String {
        // in steps: a single expression is too long for the type checker
        let count = state.galleryN * state.galleryN
        var text = "\(count) \(state.real ? "real" : "complex") function\(count == 1 ? "" : "s"): the region |Ψ|² > "
        if state.densityFactor != 1 { text += String(format: "%.3g · ", state.densityFactor) }
        text += state.Z == 1 ? "0.05/n⁶" : "0.05·\(state.Z)³/n⁶"
        text += ". Columns: l = 0 … n − 1; "
        if state.real {
            text += "in a column sin |m|φ above and cos mφ below the function with m = 0, which is on the middle line."
        } else {
            text += "in a column m = −l … +l downwards, m = 0 on the middle line."
        }
        return text + " Point at a picture to turn it (drag to rotate, scroll to zoom); click a name to draw the function above."
    }

    private func cell(_ o: HydrogenOrbital) -> some View {
        let chosen = o == state.orbital
        let k = key(o)
        let entry = state.gallery[k]
        return VStack(spacing: 4) {
            ZStack {
                if let entry {
                    if entry.meshes.isEmpty {
                        Text("below the density").font(.caption2).foregroundStyle(.secondary)
                    } else if hovered == k {
                        HydrogenSceneView(meshes: entry.meshes, extent: max(entry.halfWidth, 1e-3), serial: 1, compact: true)
                    } else if let image = colorScheme == .dark ? entry.dark : entry.light {
                        Image(nsImage: image)
                            .resizable()
                            .interpolation(.high)
                    } else {
                        ProgressView().controlSize(.small)
                    }
                } else {
                    ProgressView().controlSize(.small)
                }
            }
            .frame(width: side, height: side)
            .background(Color(nsColor: .textBackgroundColor))
            .clipShape(RoundedRectangle(cornerRadius: 6))
            .onHover { inside in
                if inside {
                    hovered = k
                } else if hovered == k {
                    hovered = nil
                }
            }
            .overlay(RoundedRectangle(cornerRadius: 6)
                .strokeBorder(chosen ? Color.accentColor : Color.secondary.opacity(0.25), lineWidth: chosen ? 2.5 : 1))
            Button {
                state.select(o)
            } label: {
                LaTeX.text(o.latexName, size: 12)
            }
            .buttonStyle(.plain)
            .help("Draw " + o.plainName + " in the viewer above")
            .accessibilityLabel(o.plainName)
        }
    }

    /// The missing pictures of the shell, the middle line first.
    private func draw(n: Int, dark: Bool) async {
        // a short pause while the slider of the density moves
        try? await Task.sleep(for: .milliseconds(200))
        let density = state.density(n: n)
        let functions = (0..<n).flatMap { HydrogenOrbital.column(n: n, l: $0, real: state.real, Z: state.Z) }
            .sorted { (abs($0.m), $0.l) < (abs($1.m), $1.l) }
        // the surfaces of earlier densities, once there are many
        let current = Set(functions.map(key))
        if state.gallery.count > 400 { state.gallery = state.gallery.filter { current.contains($0.key) } }
        for o in functions {
            if Task.isCancelled { return }
            let k = key(o)
            if state.gallery[k] == nil {
                guard let surfaces = try? await Task.detached(priority: .utility, operation: {
                    try PsiLabEngine.hydrogenSurface(n: o.n, l: o.l, m: o.m, real: o.real, density: density, maxPoints: 125_000, Z: o.Z)
                }).value else { continue }
                let meshes = await Task.detached(priority: .utility) {
                    HydrogenMeshes.surface(surfaces, coloring: o.real ? .sign : .height)
                }.value
                if Task.isCancelled { return }
                state.gallery[k] = HydrogenGalleryEntry(meshes: meshes, halfWidth: surfaces.halfWidth)
            }
            guard var entry = state.gallery[k], !entry.meshes.isEmpty, (dark ? entry.dark : entry.light) == nil else { continue }
            if state.renderer == nil { state.renderer = SCNRenderer(device: MTLCreateSystemDefaultDevice(), options: nil) }
            guard let renderer = state.renderer else { return }
            let built = HydrogenSceneBuilder.scene(entry.meshes, extent: max(entry.halfWidth, 1e-3), dark: dark,
                                                   picture: true)
            let image = HydrogenSceneBuilder.snapshot(built.scene, camera: built.camera,
                                                      size: CGSize(width: side * 2, height: side * 2), renderer: renderer)
            if dark { entry.dark = image } else { entry.light = image }
            state.gallery[k] = entry
        }
    }
}
