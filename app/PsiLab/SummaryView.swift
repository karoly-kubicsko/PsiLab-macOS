//
//  SummaryView.swift
//  PsiLab
//
//  Summary tab: HF and FCI energies, correlation energy, nuclear repulsion, convergence.
//

import SwiftUI

struct SummaryView: View {
    var model: AppModel

    var body: some View {
        // 25.0: the analytic hydrogen atom (job "Exact solution", method "Analytic Solution")
        // or the summary of the calculation
        content
    }

    @ViewBuilder
    private var content: some View {
        if model.showsHydrogenAtom {
            // 27.0: also the hydrogen-like ions (He⁺, Li²⁺, …)
            HydrogenSummaryView(model: model)
        } else if model.showsH2Plus {
            // 27.0: H₂⁺ solved in prolate spheroidal coordinates
            H2PlusSummaryView(model: model)
        } else if let out = model.result, out.isGeneral {
            GeneralSummaryView(model: model, out: out)
        } else if let out = model.result, let hf = out.hf {
            ScrollView {
                VStack(alignment: .leading, spacing: 18) {
                    if let message = model.errorMessage {
                        ErrorBanner(message: message)
                    }

                    Text(String(format: "HeH⁺ · STO-%ldG · R = %@", out.input.nGaussians,
                                Fmt.lengthBoth(out.input.R)))
                        .font(.title2.weight(.semibold))

                    GlassGroup(spacing: 14) {
                        HStack(spacing: 14) {
                            EnergyCard(title: "HF total energy", value: hf.totalEnergy)
                            if let fci = out.fci {
                                EnergyCard(title: "FCI total energy", value: fci.totalEnergy)
                                EnergyCard(title: "Correlation energy", value: fci.correlationEnergy)
                            }
                            EnergyCard(title: "Nuclear repulsion", value: hf.nuclearRepulsion)
                        }
                    }

                    SectionTitle("Hartree–Fock convergence")
                    VStack(spacing: 8) {
                        InfoRow("Converged", hf.converged ? "yes" : "no")
                        InfoRow("SCF iterations", "\(hf.iterations)")
                        if let last = hf.scfHistory.last {
                            InfoRow("Final ΔP (RMS)", Fmt.scientific(last.deltaP))
                        }
                        InfoRow("Convergence threshold", Fmt.scientific(out.input.convergence))
                        InfoRow("HF electronic energy", Fmt.energyWithUnit(hf.electronicEnergy))
                        InfoRow("Error function", out.input.exactErf ? "std::erf (exact)" : "Abramowitz–Stegun (original)")
                        ForEach(Array(hf.orbitalEnergies.enumerated()), id: \.offset) { index, e in
                            InfoRow("Orbital energy ε\(index + 1)", Fmt.energyWithUnit(e))
                        }
                    }
                    .dataPanel()

                    if let fci = out.fci {
                        SectionTitle("Full-CI")
                        VStack(spacing: 8) {
                            InfoRow("Ground state", fci.states.first.map { $0.spin.capitalized } ?? "–")
                            InfoRow("FCI electronic energy", Fmt.energyWithUnit(fci.electronicEnergy))
                            InfoRow("Correlation energy", Fmt.energyWithUnit(fci.correlationEnergy))
                            InfoRow("Determinants (M_s = 0)", "\(fci.determinants.count)")
                        }
                        .dataPanel()
                    }
                }
                .padding(20)
            }
        } else {
            NoResultView(model: model)
        }
    }
}

struct EnergyCard: View {
    var title: String
    var value: Double
    var decimals: Int = 8
    var unit: String = "E_h"   // 20.0: cm⁻¹ for the nuclear-motion levels

    var body: some View {
        VStack(alignment: .leading, spacing: 6) {
            // 29.0: sub- and superscripts ("1sσ_g", "E_h"; they were written with the underscore)
            LaTeX.text(title, size: NSFont.preferredFont(forTextStyle: .subheadline).pointSize)
                .foregroundStyle(.secondary)
                .accessibilityLabel(LaTeX.plain(title))
            Text(decimals == 8 ? Fmt.energy(value) : String(format: "%.*f", Int32(decimals), value))
                .font(.title3.monospacedDigit().weight(.semibold))
                .textSelection(.enabled)
                .lineLimit(1)
                .minimumScaleFactor(0.7)
            LaTeX.text(unit, size: NSFont.preferredFont(forTextStyle: .caption1).pointSize)
                .foregroundStyle(.secondary)
                .accessibilityLabel(LaTeX.plain(unit))
        }
        .frame(maxWidth: .infinity, alignment: .leading)
        .padding(14)
        .glassPanel(cornerRadius: 16)
    }
}

/// A label/value row: label on the left, monospaced-digit value on the right.
struct InfoRow: View {
    var label: String
    var value: String
    private var isLaTeX = false
    private var isLabelLaTeX = false

    init(_ label: String, _ value: String) {
        self.label = label
        self.value = value
    }

    /// 29.0: a label with sub- and superscripts: "E^{(2)}"
    init(latexLabel: String, _ value: String) {
        label = latexLabel
        self.value = value
        isLabelLaTeX = true
    }

    /// 29.0: a value with sub- and superscripts or a φ
    init(_ label: String, latex: String) {
        self.label = label
        value = latex
        isLaTeX = true
    }

    /// 29.0: the unit E_h with its subscript; assistive software reads the text as before
    private var valueText: Text {
        if isLaTeX { return LaTeX.text(value) }
        return value.contains("E_h") ? LaTeX.heading(value, small: 9).accessibilityLabel(Text(verbatim: value)) : Text(value)
    }

    var body: some View {
        HStack(alignment: .firstTextBaseline) {
            (isLabelLaTeX ? LaTeX.text(label) : Text(label))
                .foregroundStyle(.secondary)
            Spacer(minLength: 20)
            valueText
                .monospacedDigit()
                .textSelection(.enabled)
        }
    }
}
