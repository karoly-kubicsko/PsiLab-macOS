//
//  GeneralViews.swift
//  PsiLab
//
//  Detail views of the general path (H₂, LiH, H₂O, H₂O₂, NH₃, HeH⁺ in a Gaussian
//  basis set): summary, Hartree–Fock and Full-CI pages; the
//  coupled-cluster page is in CoupledClusterView.swift, the job tabs in JobViews.swift and the
//  output file in OutputView.swift.
//

import SwiftUI
import Charts
import Foundation

// MARK: - Summary

struct GeneralSummaryView: View {
    var model: AppModel
    var out: PsiLabOutput

    var body: some View {
        ScrollView {
            VStack(alignment: .leading, spacing: 18) {
                if let message = model.errorMessage {
                    ErrorBanner(message: message)
                }
                header

                if let rhf = out.rhf {
                    GlassGroup(spacing: 14) {
                        HStack(spacing: 14) {
                            EnergyCard(title: "\(out.referenceLabel) total energy", value: rhf.totalEnergy, decimals: 10)
                            if let c = out.correlated {
                                EnergyCard(title: "\(c.title) total energy", value: c.totalEnergy, decimals: 10)
                                EnergyCard(title: "Correlation energy", value: c.correlationEnergy, decimals: 10)
                            }
                            if let fci = out.fullCI {
                                EnergyCard(title: "Full-CI total energy", value: fci.totalEnergy, decimals: 10)
                                EnergyCard(title: "Correlation energy", value: fci.correlationEnergy, decimals: 10)
                            }
                            if let cc = out.coupledCluster {
                                EnergyCard(title: "\(cc.method) total energy", value: cc.totalEnergy, decimals: 10)
                                EnergyCard(title: "Correlation energy", value: cc.totalCorrelation, decimals: 10)
                            }
                            EnergyCard(title: "Nuclear repulsion", value: rhf.nuclearRepulsion, decimals: 10)
                        }
                    }
                }

                NotesPanel(notes: out.notes ?? [], warnings: out.warnings ?? [])

                if let j = out.job, j.type != "energy" {
                    SectionTitle(j.title)
                    JobSummaryPanel(model: model, out: out)
                }

                if let mol = out.molecule {
                    SectionTitle("Molecule")
                    // ΨLab 12.0: the molecule in the 3D viewer, then its coordinates
                    Molecule3DView(atoms: mol.atoms, accessibilityText: "Molecule in 3D")
                        .viewer3DFrame(Viewer3DSize.summary, minWidth: 300)
                    // 17.0: the caption of the viewer, as on the Optimisation tab
                    Text((out.optimization != nil ? "The 3D optimised structure of the molecule." : "The 3D structure of the molecule.")
                         + " Drag to turn the molecule, pinch or ⌥-scroll to zoom; click two, three or four atoms to measure a distance, an angle or a dihedral angle.")
                        .font(.caption)
                        .foregroundStyle(.secondary)
                    moleculePanel(mol)
                }
                if let b = out.basis {
                    SectionTitle("Basis set")
                    basisPanel(b)
                }
                if let rhf = out.rhf {
                    SectionTitle("Hartree–Fock (\(out.referenceLabel))")
                    VStack(spacing: 8) {
                        InfoRow("Converged", rhf.converged ? "yes (\(rhf.iterations) iterations)" : "no")
                        if let text = rhf.algorithmText {   // 29.0
                            InfoRow("SCF algorithm", text)
                        }
                        if let na = rhf.alphaElectrons, let nb = rhf.betaElectrons, let m = rhf.multiplicity, m != 1 || out.referenceLabel != "RHF" {
                            InfoRow("Electrons", "\(na) α, \(nb) β (multiplicity \(m))")
                        }
                        if let s2 = rhf.S2, let exact = rhf.S2Exact, out.referenceLabel != "RHF" {
                            InfoRow("⟨S²⟩", String(format: "%.6f (S(S+1) = %.6f)", s2, exact))
                        }
                        if let homo = rhf.homo {
                            InfoRow("HOMO", Fmt.energyWithUnit(homo))
                        }
                        if let lumo = rhf.lumo {
                            InfoRow("LUMO", Fmt.energyWithUnit(lumo))
                        }
                        if let homo = rhf.homo, let lumo = rhf.lumo {
                            InfoRow("HOMO–LUMO gap", Fmt.energyWithUnit(lumo - homo))
                        }
                        InfoRow("Virial ratio −V/T", String(format: "%.8f", rhf.virialRatio))
                        InfoRow("Two-electron integrals",
                                Fmt.count(rhf.uniqueIntegrals) + (rhf.integralsStored ? " (kept in memory)" : " (integral-direct)"))
                        InfoRow("Time", String(format: "%.2f s (integrals %.2f s, SCF %.2f s, %ld threads)",
                                               rhf.integralSeconds + rhf.scfSeconds, rhf.integralSeconds,
                                               rhf.scfSeconds, rhf.threads))
                    }
                    .dataPanel()
                }
                if let f = out.fullCI {
                    SectionTitle("Full-CI")
                    VStack(spacing: 8) {
                        InfoRow("Determinants", Fmt.count(f.determinants) + String(
                            format: " (%@ α × %@ β strings)", Fmt.count(f.alphaStrings), Fmt.count(f.betaStrings)))
                        InfoRow("Electrons in orbitals", "\(f.alphaElectrons + f.betaElectrons) in \(f.orbitals)")
                        if let state = f.stateLabel {   // 29.0
                            InfoRow("State", state + (f.representationChosen == true ? " (chosen)" : ""))
                        }
                        InfoRow("Converged", f.converged ? "yes (\(f.iterations) Davidson iterations)" : "no")
                        InfoRow("⟨S²⟩", String(format: "%.8f", f.S2))
                        InfoRow("Weight of the \(out.fullCILabels.determinant) |C₀|²", String(format: "%.8f", f.hfWeight))
                        InfoRow("Time", String(format: "%.2f s (integral transformation %.2f s, CI %.2f s)",
                                               f.transformSeconds + f.ciSeconds, f.transformSeconds, f.ciSeconds))
                    }
                    .dataPanel()
                }
                if let c = out.coupledCluster {
                    SectionTitle("Coupled cluster \(c.method)")
                    CoupledClusterSummaryRows(cc: c)
                        .dataPanel()
                }
                if let c = out.correlated {
                    // 15.0: the spin-orbital engine (MPn, CI, QCI, open-shell coupled cluster)
                    SectionTitle(c.title)
                    VStack(spacing: 8) {
                        InfoRow("\(c.reference ?? out.referenceLabel) energy", Fmt.energy10(c.referenceEnergy))
                        ForEach(Array((c.terms ?? []).enumerated()), id: \.offset) { _, t in
                            InfoRow(latexLabel: t.latexLabel, Fmt.energy10(t.value))
                        }
                        InfoRow("Correlation energy", Fmt.energy10(c.correlationEnergy))
                        InfoRow("\(c.title) energy", Fmt.energy10(c.totalEnergy))
                        if let t1 = c.t1Diagnostic, t1 > 0 {
                            InfoRow("T₁ diagnostic", String(format: "%.6f", t1))
                        }
                        InfoRow("Converged", c.convergenceText)
                    }
                    .dataPanel()
                }
            }
            .padding(20)
        }
    }

    private var header: some View {
        VStack(alignment: .leading, spacing: 4) {
            let finalMethod = out.singlePoint?.method ?? out.input.method
            // 15.0: the reference (RHF, UHF, ROHF) and the method with its prefix (UMP2, ROCCSD(T))
            let reference = out.referenceLabel
            let scfOnly = ["RHF", "UHF", "ROHF", "HF"].contains(finalMethod)
            let label = out.singlePoint == nil ? (out.correlated?.title ?? MethodChoice.title(of: finalMethod))
                                               : MethodChoice.title(of: finalMethod)
            let method = scfOnly ? reference : "\(reference) and \(label)"
            let job = JobChoice(rawValue: out.input.job).map { $0 == .energy ? "" : " · " + $0.shortTitle } ?? ""
            // the name drawn from its LaTeX source (custom molecules: the structure file's name line)
            // 17.0: a job with a single point as Level1//Level2 (the single point at the geometry
            // optimised at Level2): "RHF and Full-CI/aug-cc-pCV5Z//Full-CI/aug-cc-pCVQZ"
            let rest: String = out.singlePoint != nil
                ? " · " + (scfOnly ? "" : reference + " and ") + out.compositeLevel + job
                : " · " + (out.basis?.name ?? out.input.basis) + " · " + method + job
            let name: Text = LaTeX.text(out.moleculeNameSource, size: 17, weight: .semibold)
            let tail: Text = Text(verbatim: rest).font(.system(size: 17, weight: .semibold))
            (name + tail)
                .accessibilityLabel(out.moleculeTitle + rest)
            if let mol = out.molecule {
                Text(geometryText(mol))
                    .foregroundStyle(.secondary)
            }
        }
    }

    private func geometryText(_ mol: PsiLabMoleculeInfo) -> String {
        Fmt.moleculeGeometry(mol) + (mol.charge != 0 ? String(format: " · charge %+ld", mol.charge) : "")
    }

    private func moleculePanel(_ mol: PsiLabMoleculeInfo) -> some View {
        Grid(alignment: .trailing, horizontalSpacing: 24, verticalSpacing: 5) {
            GridRow {
                Text("Atom").gridColumnAlignment(.leading)
                Text("x (Å)")
                Text("y (Å)")
                Text("z (Å)")
                Text("x (bohr)")
                Text("y (bohr)")
                Text("z (bohr)")
            }
            .font(.subheadline.weight(.semibold))
            .foregroundStyle(.secondary)
            Divider().gridCellUnsizedAxes(.horizontal)
            ForEach(Array(mol.atoms.enumerated()), id: \.offset) { _, atom in
                GridRow {
                    Text(atom.symbol)
                    ForEach(0..<3, id: \.self) { k in
                        Text(String(format: "%.6f", k < atom.position.count ? atom.position[k] * Units.bohrToAngstrom : 0))
                    }
                    ForEach(0..<3, id: \.self) { k in
                        Text(String(format: "%.6f", k < atom.position.count ? atom.position[k] : 0))
                            .foregroundStyle(.secondary)
                    }
                }
            }
            Divider().gridCellUnsizedAxes(.horizontal)
            GridRow {
                Text(electronsText(mol))
                    .gridCellColumns(4)
                    .gridColumnAlignment(.leading)
                LaTeX.heading("E_{nn} = " + Fmt.energy10(mol.nuclearRepulsion) + " E_h")
                    .gridCellColumns(3)
            }
        }
        .monospacedDigit()
        .textSelection(.enabled)
        .dataPanel()
    }

    /// "26 electrons (+ 28 in ECPs), charge 0, singlet".
    private func electronsText(_ mol: PsiLabMoleculeInfo) -> String {
        let core = mol.coreElectrons ?? 0
        let ecp = core > 0 ? " (+ \(core) in ECPs)" : ""
        return "\(mol.electrons) electrons\(ecp), charge \(mol.charge), singlet"
    }

    private func basisPanel(_ b: PsiLabBasisInfo) -> some View {
        VStack(alignment: .leading, spacing: 8) {
            Grid(alignment: .leading, horizontalSpacing: 24, verticalSpacing: 5) {
                GridRow {
                    Text("Atom")
                    Text("Basis set")
                    Text("Primitives")
                    Text("Contracted")
                    Text("Functions").gridColumnAlignment(.trailing)
                    Text("Core")
                }
                .font(.subheadline.weight(.semibold))
                .foregroundStyle(.secondary)
                Divider().gridCellUnsizedAxes(.horizontal)
                ForEach(Fmt.uniqueAtoms(b.atoms), id: \.symbol) { atom in
                    GridRow {
                        Text(atom.symbol)
                        Text(atom.basis)
                        Text(atom.primitives)
                        Text(atom.contraction)
                        Text("\(atom.functions)")
                        Text(atom.ecp ?? "all electrons")
                    }
                }
            }
            .monospacedDigit()
            .textSelection(.enabled)
            Text("\(b.functions) basis functions, \(b.functionTypes ?? "spherical harmonics"), in \(b.shells) shells; highest angular momentum l = \(b.maxL).")
                .font(.caption)
                .foregroundStyle(.secondary)
            if b.atoms.contains(where: { ($0.ecpElectrons ?? 0) > 0 }) {
                Text("ECPn: an effective core potential replaces n core electrons (the def2 sets beyond Kr); the nuclear charge is Z − n.")
                    .font(.caption)
                    .foregroundStyle(.secondary)
            }
        }
        .dataPanel()
    }
}

/// Notes (secondary) and warnings (orange) from the backend.
struct NotesPanel: View {
    var notes: [String]
    var warnings: [String]

    var body: some View {
        if !notes.isEmpty || !warnings.isEmpty {
            VStack(alignment: .leading, spacing: 6) {
                ForEach(warnings, id: \.self) { w in
                    Label(w, systemImage: "exclamationmark.triangle.fill")
                        .foregroundStyle(.orange)
                }
                ForEach(notes, id: \.self) { n in
                    Label(n, systemImage: "info.circle")
                        .foregroundStyle(.secondary)
                }
            }
            .font(.callout)
            .frame(maxWidth: .infinity, alignment: .leading)
            .dataPanel()
        }
    }
}

// MARK: - Hartree–Fock

struct GeneralHartreeFockView: View {
    var model: AppModel
    var out: PsiLabOutput

    var body: some View {
        if let rhf = out.rhf {
            ScrollView {
                VStack(alignment: .leading, spacing: 18) {
                    if let message = model.errorMessage {
                        ErrorBanner(message: message)
                    }
                    SectionTitle("Energy components (E_h)")
                    VStack(spacing: 8) {
                        InfoRow("Total energy", Fmt.energy10(rhf.totalEnergy))
                        InfoRow("Electronic energy", Fmt.energy10(rhf.electronicEnergy))
                        InfoRow("Nuclear repulsion", Fmt.energy10(rhf.nuclearRepulsion))
                        InfoRow("Kinetic energy T", Fmt.energy10(rhf.kineticEnergy))
                        InfoRow("Nuclear attraction", Fmt.energy10(rhf.nuclearAttractionEnergy))
                        InfoRow("Electron repulsion", Fmt.energy10(rhf.electronRepulsionEnergy))
                        InfoRow("Virial ratio −V/T", String(format: "%.10f", rhf.virialRatio))
                        InfoRow("Smallest overlap eigenvalue", Fmt.scientific(rhf.smallestOverlapEigenvalue)
                                + (rhf.removedFunctions > 0 ? " (\(rhf.removedFunctions) removed)" : ""))
                    }
                    .dataPanel()

                    SectionTitle("Orbital energies (E_h)")
                    orbitalGrid(rhf)

                    SectionTitle("SCF iterations")
                    if let text = rhf.algorithmText {   // 29.0: EDIIS, QC and the switch to it
                        Text(text + ".")
                            .foregroundStyle(.secondary)
                            .textSelection(.enabled)
                    }
                    scfTable(rhf)
                }
                .padding(20)
            }
        } else {
            NoResultView(model: model)
        }
    }

    private func orbitalGrid(_ rhf: PsiLabRHF) -> some View {
        VStack(alignment: .leading, spacing: 8) {
            LazyVGrid(columns: [GridItem(.adaptive(minimum: 190), spacing: 18, alignment: .leading)],
                      alignment: .leading, spacing: 4) {
                ForEach(Array(rhf.orbitalEnergies.enumerated()), id: \.offset) { index, e in
                    HStack {
                        Text("\(index + 1)\(index < rhf.occupiedOrbitals ? " (occ)" : "")")
                            .foregroundStyle(index < rhf.occupiedOrbitals ? Color.primary : Color.secondary)
                        Spacer(minLength: 8)
                        Text(Fmt.energy(e))
                            .monospacedDigit()
                            .textSelection(.enabled)
                    }
                }
            }
            HStack {
                Text("\(rhf.occupiedOrbitals) doubly occupied orbitals, \(rhf.orbitalEnergies.count - rhf.occupiedOrbitals) virtual orbitals.")
                    .font(.caption)
                    .foregroundStyle(.secondary)
                Spacer()
                if out.orbitals != nil {
                    Button {
                        model.show(.methods, methods: .orbitals)
                    } label: {
                        Label("Draw the orbitals", systemImage: "circle.hexagongrid")
                    }
                    .secondaryActionStyle()
                }
            }
        }
        .dataPanel()
    }

    private func scfTable(_ rhf: PsiLabRHF) -> some View {
        Grid(alignment: .trailing, horizontalSpacing: 28, verticalSpacing: 5) {
            GridRow {
                Text("Iteration").gridColumnAlignment(.leading)
                LaTeX.heading("Total energy (E_h)")
                LaTeX.heading("ΔE (E_h)")
                Text("Orbital gradient")
                // 29.0: the kind of each step if EDIIS or QC was used
                Text(rhf.algorithm == nil ? "DIIS" : "Step").gridColumnAlignment(.leading)
            }
            .font(.subheadline.weight(.semibold))
            .foregroundStyle(.secondary)
            Divider().gridCellUnsizedAxes(.horizontal)
            ForEach(rhf.scfHistory) { step in
                GridRow {
                    Text("\(step.iteration)")
                    Text(Fmt.energy10(step.totalEnergy))
                    Text(Fmt.scientific(step.deltaE))
                    Text(Fmt.scientific(step.gradient))
                    Text(rhf.algorithm == nil ? (step.diis ? "yes" : "") : step.stepText)
                }
            }
        }
        .monospacedDigit()
        .textSelection(.enabled)
        .dataPanel()
    }
}

// MARK: - Full-CI

struct GeneralFullCIView: View {
    var model: AppModel
    var out: PsiLabOutput

    var body: some View {
        if let f = out.fullCI {
            ScrollView {
                VStack(alignment: .leading, spacing: 18) {
                    if let message = model.errorMessage {
                        ErrorBanner(message: message)
                    }
                    SectionTitle("Energies (E_h)")
                    VStack(spacing: 8) {
                        if let rhf = out.rhf {
                            InfoRow("\(out.referenceLabel) energy", Fmt.energy10(rhf.totalEnergy))
                        }
                        InfoRow("Full-CI energy", Fmt.energy10(f.totalEnergy))
                        InfoRow("Correlation energy", Fmt.energy10(f.correlationEnergy))
                        InfoRow("⟨S²⟩", String(format: "%.8f", f.S2))
                        InfoRow(f.alphaElectrons == f.betaElectrons ? "Determinants (M_S = 0)" : "Determinants (M_S = S)", Fmt.count(f.determinants))
                        if let csfs = f.csfs, let spin = f.spin {
                            InfoRow("CSFs (S = \(String(format: "%g", spin)), spin-adapted)", Fmt.count(csfs))
                        }
                    }
                    .dataPanel()

                    if let state = f.stateLabel {   // 29.0
                        SectionTitle("State and symmetry")
                        stateRows(f, state: state)
                        if let list = f.representations, !list.isEmpty {
                            representationTable(f, list)
                        }
                    }

                    SectionTitle("Leading determinants")
                    determinantTable(f)

                    if let list = f.ciOrbitals, !list.isEmpty {   // 29.0
                        SectionTitle("Orbitals of the CI")
                        orbitalTable(f, list)
                    }

                    SectionTitle("Natural-orbital occupation numbers")
                    occupationChart(f)

                    SectionTitle("Davidson iterations")
                    davidsonTable(f)
                }
                .padding(20)
            }
        } else {
            VStack(spacing: 14) {
                if let message = model.errorMessage {
                    ErrorBanner(message: message)
                        .frame(maxWidth: 560)
                }
                ContentUnavailableView(
                    "No Full-CI result",
                    systemImage: "circle.grid.3x3",   // 29.0: as before the first calculation (FullCIView), not f(x)
                    description: Text(placeholderText)
                )
            }
            .padding()
        }
    }

    private var placeholderText: String {
        if let refusal = model.refusal, model.method == .fci {
            return refusal
        }
        if out.input.method != "FCI" {
            return "This result is \(out.methodTitle). Choose Full-CI in the sidebar and press Run (possible for few electrons in small basis sets; the sidebar shows size, memory and time)."
        }
        return "Full-CI needs a converged Hartree–Fock calculation."
    }

    private func orbitals(_ list: [Int]) -> String {
        list.map(String.init).joined(separator: " ")
    }

    /// 29.0: the state, the point group with its axes, and states of the same energy.
    private func stateRows(_ f: PsiLabFullCI, state: String) -> some View {
        VStack(spacing: 8) {
            InfoRow("State", state + (f.representationChosen == true ? " (representation chosen)" : " (lowest of all representations)"))
            if let species = f.linearSpecies {
                InfoRow("In the linear molecule", species)
            }
            if let group = f.group, let point = f.pointGroup, point != group {
                InfoRow("Point group of the molecule", point)
            }
            if !f.degeneratePartners.isEmpty {
                InfoRow("States of the same energy", f.degeneratePartners.joined(separator: ", "))
            }
            if let axes = f.axes, f.group != "C1" {
                InfoRow("Axes in the input frame", axes)
            }
        }
        .dataPanel()
    }

    private func representationTable(_ f: PsiLabFullCI, _ list: [PsiLabRepresentation]) -> some View {
        VStack(alignment: .leading, spacing: 8) {
            Grid(alignment: .trailing, horizontalSpacing: 26, verticalSpacing: 5) {
                GridRow {
                    Text("Representation").gridColumnAlignment(.leading)
                    Text("Determinants")
                    Text("CSFs")
                    Text("Iterations")
                    LaTeX.heading("Energy (E_h)")
                    Text("Result").gridColumnAlignment(.leading)
                }
                .font(.subheadline.weight(.semibold))
                .foregroundStyle(.secondary)
                Divider().gridCellUnsizedAxes(.horizontal)
                ForEach(list) { r in
                    GridRow {
                        Text(r.name)
                        Text(Fmt.count(r.determinants))
                        Text(Fmt.count(r.csfs))
                        Text(r.searched ? "\(r.iterations)" : "–")
                        Text(r.energy.map { String(format: "%.6f", $0) } ?? "–")
                        Text(resultText(f, r))
                    }
                    .fontWeight(r.name == f.representation ? .semibold : .regular)
                }
            }
            .monospacedDigit()
            .textSelection(.enabled)
            Text("The search in a representation ends as soon as its energy and residual show that its states lie higher; its energy is then an upper bound.")
                .font(.caption)
                .foregroundStyle(.secondary)
        }
        .dataPanel()
    }

    private func resultText(_ f: PsiLabFullCI, _ r: PsiLabRepresentation) -> String {
        if r.name == f.representation { return "state reported" }
        if !r.searched { return r.csfs > 0 ? "not searched" : "no state of this spin" }
        if r.degenerate { return "same energy" }
        return r.excluded ? "higher (search ended)" : r.converged ? "higher" : "not converged"
    }

    /// The orbitals up to the highest one in the leading determinants.
    private func orbitalTable(_ f: PsiLabFullCI, _ list: [PsiLabCIOrbital]) -> some View {
        let used = f.leadingDeterminants.flatMap { $0.alpha + $0.beta }.max() ?? 0
        let shown = Array(list.prefix(max(used, f.alphaElectrons)))
        return VStack(alignment: .leading, spacing: 8) {
            Grid(alignment: .trailing, horizontalSpacing: 26, verticalSpacing: 5) {
                GridRow {
                    Text("Number").gridColumnAlignment(.leading)
                    Text("Representation").gridColumnAlignment(.leading)
                    Text("Occupation")
                    LaTeX.heading("Energy (E_h)")
                    Text(f.naturalUHF == true ? "UHF α orbital" : "\(out.referenceLabel) orbital")
                }
                .font(.subheadline.weight(.semibold))
                .foregroundStyle(.secondary)
                Divider().gridCellUnsizedAxes(.horizontal)
                ForEach(Array(shown.enumerated()), id: \.offset) { index, o in
                    GridRow {
                        Text("\(index + 1)")
                        Text(o.representation)
                        Text(String(format: "%.6f", abs(o.occupation) < 5.0e-7 ? 0 : o.occupation))
                        Text(String(format: "%.6f", o.energy))
                        Text(o.scfOrbital.map(String.init) ?? "–")
                    }
                }
            }
            .monospacedDigit()
            .textSelection(.enabled)
            Text((f.naturalUHF == true
                  ? "Natural orbitals of the UHF density, the same for both spins; energies: averaged α and β Fock operators."
                  : "The \(out.referenceLabel) orbitals, adapted to the point group.")
                 + " The first \(shown.count) of \(list.count).")
                .font(.caption)
                .foregroundStyle(.secondary)
        }
        .dataPanel()
    }

    private func determinantTable(_ f: PsiLabFullCI) -> some View {
        VStack(alignment: .leading, spacing: 8) {
            Grid(alignment: .trailing, horizontalSpacing: 26, verticalSpacing: 5) {
                GridRow {
                    Text("Coefficient")
                    Text("Weight c²")
                    Text("α orbitals").gridColumnAlignment(.leading)
                    Text("β orbitals").gridColumnAlignment(.leading)
                    Text("Excitation")
                }
                .font(.subheadline.weight(.semibold))
                .foregroundStyle(.secondary)
                Divider().gridCellUnsizedAxes(.horizontal)
                ForEach(Array(f.leadingDeterminants.enumerated()), id: \.offset) { _, d in
                    GridRow {
                        Text(String(format: "%+.8f", d.coefficient))
                        Text(Fmt.value8(d.coefficient * d.coefficient))
                        Text(orbitals(d.alpha))
                        Text(orbitals(d.beta))
                        Text(d.excitation == 0 ? out.fullCILabels.lowest : "\(d.excitation)")
                    }
                }
            }
            .monospacedDigit()
            .textSelection(.enabled)
            Text(f.ciOrbitals == nil
                 ? "Occupied molecular orbitals (numbered by \(out.fullCILabels.orbitals) orbital energy) of the α and β spin strings."
                 : "Occupied orbitals of the CI (numbers of the table below) of the α and β spin strings.")
                .font(.caption)
                .foregroundStyle(.secondary)
        }
        .dataPanel()
    }

    /// Points and line of log10(occupation) on a linear axis (a logarithmic axis cannot hold the
    /// zero baseline of bars), strongly occupied orbitals in blue, weakly occupied in orange.
    private func occupationChart(_ f: PsiLabFullCI) -> some View {
        let values = Array(f.naturalOccupations.prefix(20))
        let points: [(index: Int, log: Double, strong: Bool)] = values.enumerated().map { item in
            (index: item.offset + 1, log: log10(max(item.element, 1.0e-12)), strong: item.element > 0.5)
        }
        let lowest = (points.map { $0.log }.min() ?? -6).rounded(.down)
        return VStack(alignment: .leading, spacing: 8) {
            Chart {
                ForEach(points, id: \.index) { p in
                    LineMark(x: .value("Natural orbital", p.index), y: .value("log10 occupation", p.log))
                        .foregroundStyle(Color.secondary.opacity(0.5))
                    PointMark(x: .value("Natural orbital", p.index), y: .value("log10 occupation", p.log))
                        .foregroundStyle(p.strong ? Color.blue : Color.orange)
                        .symbolSize(60)
                }
            }
            .chartYScale(domain: min(lowest, -1.0)...0.5)
            .chartXScale(domain: 0...(points.count + 1))
            .chartXAxisLabel("Natural orbital")
            .chartYAxisLabel("log₁₀ occupation")
            .frame(height: 220)
            Text(values.map { String(format: "%.6f", $0) }.joined(separator: "  "))
                .font(.caption.monospacedDigit())
                .textSelection(.enabled)
            Text("Largest \(values.count) of \(f.naturalOccupations.count); they sum to \(f.alphaElectrons + f.betaElectrons) electrons. Blue: occupation above 0.5, orange: weakly occupied (correlation).")
                .font(.caption)
                .foregroundStyle(.secondary)
        }
        .dataPanel()
    }

    private func davidsonTable(_ f: PsiLabFullCI) -> some View {
        Grid(alignment: .trailing, horizontalSpacing: 28, verticalSpacing: 5) {
            GridRow {
                Text("Iteration").gridColumnAlignment(.leading)
                LaTeX.heading("Total energy (E_h)")
                Text("Residual")
                Text("Subspace")
            }
            .font(.subheadline.weight(.semibold))
            .foregroundStyle(.secondary)
            Divider().gridCellUnsizedAxes(.horizontal)
            ForEach(f.history) { step in
                GridRow {
                    Text("\(step.iteration)")
                    Text(Fmt.energy10(step.totalEnergy))
                    Text(Fmt.scientific(step.residual))
                    Text("\(step.subspace)")
                }
            }
        }
        .monospacedDigit()
        .textSelection(.enabled)
        .dataPanel()
    }
}
