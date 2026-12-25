//
//  CorrelatedMethodView.swift
//  PsiLab
//
//  ΨLab 29.0: the pages Methods ▸ Møller–Plesset, Configuration interaction and Quadratic configuration
//  interaction: the results of the spin-orbital engine and of the string-based code (MP2 … MP6,
//  CISD … CISDTQ56, QCISD … QCISDTQ56), laid out as the pages of Hartree–Fock, coupled cluster and Full-CI: energies, amplitudes, iterations. Coupled
//  cluster on an open-shell reference (UHF, ROHF) comes from the same engine; the Coupled cluster page shows
//  it with CorrelatedResultPage (until 28.0 that page had no result for it).
//

import SwiftUI
import Charts

/// A Methods page of the families MPn, CI and QCI.
struct CorrelatedMethodView: View {
    var model: AppModel
    var page: MethodsPage

    var body: some View {
        if let out = model.result, out.isGeneral, let c = out.correlated, c.page == page {
            CorrelatedResultPage(model: model, out: out, c: c)
        } else {
            VStack(spacing: 14) {
                if let message = model.errorMessage {
                    ErrorBanner(message: message)
                        .frame(maxWidth: 560)
                }
                ContentUnavailableView(
                    "No \(page.resultName) result",
                    systemImage: icon,
                    description: Text(placeholderText)
                )
            }
            .padding()
        }
    }

    private var icon: String {
        switch page {
        case .mollerPlesset: return "sum"                         // the perturbation series
        case .configurationInteraction: return "circle.grid.2x2"  // a part of the determinants of Full-CI
        default: return "circle.grid.cross"
        }
    }

    private var placeholderText: String {
        if !model.isGeneral {
            return "HeH⁺ in an STO-nG basis (Szabo–Ostlund) runs Hartree–Fock and Full-CI. Choose a Gaussian basis set (6-31G … aug-cc-pCV6Z) for \(page.resultName)."
        }
        if page.methods.contains(model.method), let refusal = model.refusal {
            return refusal
        }
        if let out = model.result, out.isGeneral {
            return "This result is \(out.methodTitle). " + page.choiceText
        }
        return page.choiceText
    }
}

/// The results of a method of the spin-orbital engine.
struct CorrelatedResultPage: View {
    var model: AppModel
    var out: PsiLabOutput
    var c: PsiLabCorrelated

    var body: some View {
        ScrollView {
            VStack(alignment: .leading, spacing: 18) {
                if let message = model.errorMessage {
                    ErrorBanner(message: message)
                }
                SectionTitle("Energies (E_h)")
                energies

                if c.page == .mollerPlesset, let terms = c.terms, !terms.isEmpty {
                    SectionTitle("Perturbation series (E_h)")
                    orderTable(terms)
                }
                if let amplitudes = c.amplitudes, !amplitudes.isEmpty {
                    SectionTitle(c.page == .configurationInteraction ? "CI coefficients" : "Amplitudes")
                    amplitudeTable(amplitudes)
                }
                // 29.0: MP2 with little memory has no iterations: the first-order amplitudes follow directly
                if let history = c.history, !history.isEmpty, c.integralPasses == nil {
                    SectionTitle("Iterations")
                    convergenceChart(history)
                    iterationTable(history)
                }
            }
            .padding(20)
        }
    }

    // MARK: Energies

    private var energies: some View {
        VStack(spacing: 8) {
            InfoRow("\(c.reference ?? out.referenceLabel) energy", Fmt.energy10(c.referenceEnergy))
            if c.page != .mollerPlesset, let terms = c.terms, let first = terms.first, terms.count > 1 {
                // the iterative part, then the perturbative triples (T)
                InfoRow("\(c.baseTitle) correlation energy", Fmt.energy10(first.value))
                InfoRow("\(c.baseTitle) energy", Fmt.energy10(c.referenceEnergy + first.value))
                ForEach(Array(terms.dropFirst().enumerated()), id: \.offset) { _, t in
                    InfoRow(latexLabel: t.latexLabel, Fmt.energy10(t.value))
                }
                InfoRow("(T) correction", Fmt.energy10(terms.dropFirst().reduce(0) { $0 + $1.value }))
            }
            InfoRow("\(c.title) correlation energy", Fmt.energy10(c.correlationEnergy))
            InfoRow("\(c.title) energy", Fmt.energy10(c.totalEnergy))
            if c.page == .configurationInteraction, let weight = c.referenceWeight {
                InfoRow("Weight of the reference determinant |C₀|²", String(format: "%.8f", weight))
            }
            if c.page == .quadraticCI || c.page == .coupledCluster, let t1 = c.t1Diagnostic {
                InfoRow("T₁ diagnostic", String(format: "%.6f", t1))
            }
            if let passes = c.integralPasses {
                InfoRow("Computation", "from the integrals (ia|jb) alone, with little memory (\(passes) \(passes == 1 ? "pass" : "passes") over the integrals)")
            }
        }
        .dataPanel()
    }

    /// E(2), E(3), … with the sums: the energies of MP2, MP3, … up to the chosen order.
    private func orderTable(_ terms: [PsiLabCorrelatedTerm]) -> some View {
        let prefix = c.title.hasSuffix(c.method) ? String(c.title.dropLast(c.method.count)) : ""
        var sum = 0.0
        let rows: [(name: String, value: Double, sum: Double)] = terms.enumerated().map { k, t in
            sum += t.value
            return ("\(prefix)MP\(k + 2)", t.value, sum)
        }
        return VStack(alignment: .leading, spacing: 8) {
            Grid(alignment: .trailing, horizontalSpacing: 28, verticalSpacing: 5) {
                GridRow {
                    Text("Method").gridColumnAlignment(.leading)
                    LaTeX.heading("Energy of the order E^{(n)}")
                    Text("Correlation energy")
                    Text("Total energy")
                }
                .font(.subheadline.weight(.semibold))
                .foregroundStyle(.secondary)
                Divider().gridCellUnsizedAxes(.horizontal)
                ForEach(rows, id: \.name) { row in
                    GridRow {
                        Text(row.name)
                        Text(Fmt.energy10(row.value))
                        Text(Fmt.energy10(row.sum))
                        Text(Fmt.energy10(c.referenceEnergy + row.sum))
                    }
                }
            }
            .monospacedDigit()
            .textSelection(.enabled)
            Text("Every row is a method of its own: the lower orders are part of the calculation.")
                .font(.caption)
                .foregroundStyle(.secondary)
        }
        .dataPanel()
    }

    // MARK: Amplitudes

    private func amplitudeTable(_ amplitudes: [PsiLabCorrelatedAmplitudes]) -> some View {
        VStack(alignment: .leading, spacing: 8) {
            Grid(alignment: .trailing, horizontalSpacing: 28, verticalSpacing: 5) {
                GridRow {
                    Text(c.page == .configurationInteraction ? "Coefficients" : "Amplitudes").gridColumnAlignment(.leading)
                    Text("Excitations").gridColumnAlignment(.leading)
                    Text("Number")
                    Text("Norm")
                }
                .font(.subheadline.weight(.semibold))
                .foregroundStyle(.secondary)
                Divider().gridCellUnsizedAxes(.horizontal)
                ForEach(Array(amplitudes.enumerated()), id: \.offset) { _, a in
                    GridRow {
                        LaTeX.text(a.latexName)
                        Text(a.excitation)
                        Text(Fmt.count(a.count))
                        Text(a.normText)
                    }
                }
            }
            .monospacedDigit()
            .textSelection(.enabled)
            LaTeX.text(amplitudeNote, size: 10)
                .foregroundStyle(.secondary)
                .fixedSize(horizontal: false, vertical: true)
        }
        .dataPanel()
    }

    private var amplitudeNote: String {
        let common = "Unique amplitudes in spin orbitals; all electrons correlated. "
        switch c.page {
        case .mollerPlesset:
            return common + "T_k^{(j)}: the k-fold excitations in the wave function of order j."
        case .configurationInteraction:
            return common + "Intermediate normalisation, C_0 = 1: |C_0|^2 = 1/(1 + Σ norm^2) in the normalised wave function."
        default:
            return common + (c.method.hasSuffix("(T)") ? "The triples of (T) come from one perturbative step after the iterations." : "")
        }
    }

    // MARK: Iterations

    private func convergenceChart(_ history: [PsiLabCorrelatedIteration]) -> some View {
        VStack(alignment: .leading, spacing: 8) {
            AmplitudeConvergenceChart(steps: history.map { ($0.residual, $0.stage ?? "") },
                                      quantity: c.page == .configurationInteraction ? "|ΔC|" : "|Δt|")
            LaTeX.heading(String(format: "%@ in %ld iterations%@, largest amplitude change below 1e-9 and |ΔE| below 1e-10 E_h; DIIS extrapolation.",
                                 c.converged ? "Converged" : "Not converged", c.iterations,
                                 c.seconds.map { String(format: " (%.2f s)", $0) } ?? ""), small: 7)
                .font(.caption)
                .foregroundStyle(.secondary)
        }
        .dataPanel()
    }

    private func iterationTable(_ history: [PsiLabCorrelatedIteration]) -> some View {
        let stages = c.stages
        return Grid(alignment: .trailing, horizontalSpacing: 28, verticalSpacing: 5) {
            GridRow {
                Text("Iteration").gridColumnAlignment(.leading)
                LaTeX.heading("Total energy (E_h)")
                LaTeX.heading("ΔE (E_h)")
                Text(c.page == .configurationInteraction ? "max |ΔC|" : "max |Δt|")
            }
            .font(.subheadline.weight(.semibold))
            .foregroundStyle(.secondary)
            Divider().gridCellUnsizedAxes(.horizontal)
            ForEach(Array(stages.enumerated()), id: \.offset) { _, stage in
                if stages.count > 1 {
                    GridRow {
                        Text(c.stageTitle(stage.name))
                            .font(.subheadline)
                            .foregroundStyle(.secondary)
                            .gridCellColumns(4)
                            .gridCellAnchor(.leading)
                            .padding(.top, 4)
                    }
                }
                ForEach(stage.steps) { step in
                    GridRow {
                        Text("\(step.iteration)")
                        Text(Fmt.energy10(step.totalEnergy))
                        Text(Fmt.scientific(step.deltaE))
                        Text(Fmt.scientific(step.residual))
                    }
                }
            }
        }
        .monospacedDigit()
        .textSelection(.enabled)
        .dataPanel()
    }
}

/// log10 of the largest amplitude change per iteration on a linear axis; a line for each stage (the
/// orders of MPn, the iterations and then the perturbative triples of a (T) method).
struct AmplitudeConvergenceChart: View {
    var steps: [(residual: Double, stage: String)]
    /// the change of the amplitudes, "|ΔC|" for the coefficients of a CI wave function
    var quantity = "|Δt|"

    var body: some View {
        let points = steps.enumerated().map { k, s in
            (iteration: k + 1, log: log10(max(s.residual, 1.0e-16)), stage: s.stage)
        }
        let lowest = (points.map { $0.log }.min() ?? -8).rounded(.down)
        let highest = (points.map { $0.log }.max() ?? 0).rounded(.up)
        Chart {
            ForEach(points, id: \.iteration) { p in
                LineMark(x: .value("Iteration", p.iteration), y: .value("log10 max |Δt|", p.log),
                         series: .value("Stage", p.stage))
                    .foregroundStyle(Color.blue.opacity(0.6))
                PointMark(x: .value("Iteration", p.iteration), y: .value("log10 max |Δt|", p.log))
                    .foregroundStyle(Color.blue)
                    .symbolSize(40)
            }
        }
        .chartYScale(domain: min(lowest, -8.0)...max(highest, 0.0))
        .chartXAxisLabel("Iteration")
        .chartYAxisLabel("log₁₀ max \(quantity)")
        .frame(height: 200)
    }
}
