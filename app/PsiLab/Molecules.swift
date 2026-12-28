//
//  Molecules.swift
//  PsiLab
//
//  The molecules, job types, methods and basis sets offered in the sidebar (ΨLab 5.0).
//

import Foundation

/// HeH⁺ is the Szabo–Ostlund STO-nG calculation of versions 1 and 2, or (ΨLab 7.0) a general
/// calculation in a Gaussian basis set of the library; H₂, LiH, H₂O, H₂O₂ and NH₃ use the
/// Gaussian basis sets (correlation-consistent; 14.0 also Pople and def2).
nonisolated enum MoleculeChoice: String, CaseIterable, Identifiable, Sendable {
    case heh = "HeH+"
    case h2 = "H2"
    case lih = "LiH"
    case h2o = "H2O"
    case h2o2 = "H2O2"
    case nh3 = "NH3"
    /// ΨLab 9.0: a molecule from a structure file (the app keeps them; see CustomMolecules.swift).
    case custom = "custom"
    /// ΨLab 15.0: an atom (H–Ar) or a molecule of the menu with a fixed geometry (CO, CO₂, N₂O, H₂CO, CH₄, H₂⁺, H₃⁺, H₅⁺,
    /// N₂, O₂, F₂, Cl₂, NO, NO₂); the selected one is `AppModel.presetKey` (see `MoleculePresets`).
    case preset = "preset"

    var id: String { rawValue }

    /// The built-in molecules, in the order of the molecule menu.
    static var builtIn: [MoleculeChoice] { allCases.filter { $0 != .custom && $0 != .preset } }

    /// Name in the user interface.
    var title: String {
        switch self {
        case .heh: return "HeH⁺"
        case .h2: return "H₂"
        case .lih: return "LiH"
        case .h2o: return "H₂O"
        case .h2o2: return "H₂O₂"
        case .nh3: return "NH₃"
        case .custom: return "Custom molecule"
        case .preset: return "Atom or molecule"
        }
    }

    var electrons: Int {
        switch self {
        case .heh, .h2: return 2
        case .lih: return 4
        case .h2o, .nh3: return 10
        case .h2o2: return 18
        case .custom, .preset: return 0
        }
    }

    /// Element symbols in the order of the backend's atoms (He, H; O, H, H; O, O, H, H; N, H, H, H).
    var atomSymbols: [String] {
        switch self {
        case .heh: return ["He", "H"]
        case .h2: return ["H", "H"]
        case .lih: return ["Li", "H"]
        case .h2o: return ["O", "H", "H"]
        case .h2o2: return ["O", "O", "H", "H"]
        case .nh3: return ["N", "H", "H", "H"]
        case .custom, .preset: return []
        }
    }

    var atomCount: Int { atomSymbols.count }

    /// Atom labels with their numbers: "O1", "H2", …
    var atomLabels: [String] {
        atomSymbols.enumerated().map { "\($0.element)\($0.offset + 1)" }
    }

    /// Label of the bond length, e.g. "R(O–H)".
    var bondLabel: String {
        switch self {
        case .heh: return "R(He–H)"
        case .h2: return "R(H–H)"
        case .lih: return "R(Li–H)"
        case .h2o, .h2o2: return "R(O–H)"
        case .nh3: return "R(N–H)"
        case .custom, .preset: return "R"
        }
    }

    /// Label of the bond angle of the inputs (nil for diatomics).
    var angleLabel: String? {
        switch self {
        case .h2o: return "Angle H–O–H"
        case .h2o2: return "Angle O–O–H"
        case .nh3: return "Angle H–N–H"
        default: return nil
        }
    }

    /// Equilibrium bond length in bohr (H₂ 0.74144 Å, LiH 1.5949 Å, H₂O 0.9572 Å, H₂O₂ 0.9670 Å,
    /// NH₃ 1.012 Å, as in the backend); HeH⁺: the Szabo–Ostlund value 1.4632 bohr.
    var defaultBondLength: Double {
        switch self {
        case .heh: return 1.4632
        case .h2: return 0.74144 / Units.bohrToAngstrom
        case .lih: return 1.5949 / Units.bohrToAngstrom
        case .h2o: return 0.9572 / Units.bohrToAngstrom
        case .h2o2: return 0.9670 / Units.bohrToAngstrom
        case .nh3: return 1.012 / Units.bohrToAngstrom
        case .custom, .preset: return 1.0
        }
    }

    /// Default bond angle in degrees (H₂O 104.52°, H₂O₂ O–O–H 102.32°, NH₃ 106.7°; 0 for diatomics).
    var defaultAngle: Double {
        switch self {
        case .h2o: return 104.52
        case .h2o2: return 102.32
        case .nh3: return 106.7
        default: return 0
        }
    }

    static let defaultWaterAngle = 104.52
    /// H₂O₂: R(O–O) 1.4556 Å and the dihedral angle H–O–O–H 113.70° (the backend's defaults).
    static let defaultPeroxideOO = 1.4556 / Units.bohrToAngstrom
    static let defaultPeroxideDihedral = 113.70

    /// Allowed range of the input angle (the backend's limits).
    var angleRange: ClosedRange<Double> {
        switch self {
        case .nh3: return 60...120
        case .h2o2: return 30...175
        default: return 30...180
        }
    }

    /// Potential-curve range in bohr (H₂O, H₂O₂, NH₃: all X–H bonds stretched together at the
    /// chosen angles).
    var scanRange: ClosedRange<Double> {
        switch self {
        case .heh: return 0.8...5.0
        case .h2: return (0.40 / Units.bohrToAngstrom)...(3.00 / Units.bohrToAngstrom)
        case .lih: return (1.00 / Units.bohrToAngstrom)...(4.00 / Units.bohrToAngstrom)
        case .h2o, .h2o2, .nh3, .custom, .preset: return (0.70 / Units.bohrToAngstrom)...(2.00 / Units.bohrToAngstrom)
        }
    }

    /// Short note shown under the molecule picker (20.0: LaTeX, drawn by LaTeXText; the same form
    /// as the molecules of the menu: electrons, ground state, closed shell, point group, the
    /// reference geometry in Å and bohr, then the notes of the molecule).
    var subtitle: String {
        switch self {
        case .heh: return "2 electrons, X ^1Σ^+, closed shell, R = 0.7743 Å (1.4632 bohr); STO-nG (Szabo–Ostlund, HF and Full-CI) or a Gaussian basis set (all methods and jobs; 15.0 also STO-nG)"
        case .h2: return "2 electrons, X ^1Σ_g^+, closed shell, R = 0.7414 Å (1.40 bohr)"
        case .lih: return "4 electrons, X ^1Σ^+, closed shell, R = 1.5949 Å (3.01 bohr)"
        case .h2o: return "10 electrons, X ^1A_1, closed shell, C_{2v}, R(O–H) = 0.9572 Å (1.81 bohr), ∠HOH = 104.52°"
        case .h2o2: return "18 electrons, X ^1A, closed shell, C_2, R(O–O) = 1.4556 Å (2.75 bohr), R(O–H) = 0.9670 Å (1.83 bohr), ∠OOH = 102.32°, D(HOOH) = 113.70°"
        case .nh3: return "10 electrons, X ^1A_1, closed shell, C_{3v}, R(N–H) = 1.012 Å (1.91 bohr), ∠HNH = 106.7°"
        case .custom: return "A molecule from a structure file: .xyz (Å; the comment line is its name, LaTeX allowed) or Gaussian input (.gjf, .com)"
        case .preset: return "An atom or a molecule with a fixed geometry"
        }
    }

    /// Scan coordinates offered in the sidebar for this molecule (the first is the default).
    var scanSuggestions: [ScanSuggestion] {
        switch self {
        case .heh, .h2, .lih:
            return [ScanSuggestion(kind: .bond, atoms: [1, 2], title: "Bond " + bondLabel, steps: 10, step: 0.05, start: nil)]
        case .h2o:
            return [ScanSuggestion(kind: .angle, atoms: [2, 1, 3], title: "H–O–H bend from 100° to 180°", steps: 8, step: 10, start: 100),
                    ScanSuggestion(kind: .bond, atoms: [1, 2], title: "One O–H bond", steps: 10, step: 0.05, start: nil)]
        case .h2o2:
            return [ScanSuggestion(kind: .dihedral, atoms: [3, 1, 2, 4], title: "H–O–O–H torsion from 0° to 180°", steps: 18, step: 10, start: 0),
                    ScanSuggestion(kind: .bond, atoms: [1, 2], title: "O–O bond", steps: 10, step: 0.05, start: nil),
                    ScanSuggestion(kind: .angle, atoms: [2, 1, 3], title: "One O–O–H angle", steps: 8, step: 5, start: nil)]
        case .nh3:
            return [ScanSuggestion(kind: .dihedral, atoms: [2, 1, 3, 4], title: "Umbrella: D(H2–N1–H3–H4) from −110° to −180°", steps: 7, step: -10, start: -110),
                    ScanSuggestion(kind: .angle, atoms: [2, 1, 3], title: "One H–N–H angle", steps: 8, step: 2, start: nil),
                    ScanSuggestion(kind: .bond, atoms: [1, 2], title: "One N–H bond", steps: 10, step: 0.05, start: nil)]
        case .custom, .preset:
            return [ScanSuggestion(kind: .bond, atoms: [1, 2], title: "Bond between atoms 1 and 2", steps: 10, step: 0.05, start: nil),
                    ScanSuggestion(kind: .angle, atoms: [2, 1, 3], title: "Angle of atoms 2–1–3", steps: 8, step: 5, start: nil),
                    ScanSuggestion(kind: .dihedral, atoms: [4, 1, 2, 3], title: "Dihedral of atoms 4–1–2–3 from 0° to 180°", steps: 18, step: 10, start: 0)]
        }
    }

    /// The default scan of this molecule.
    var defaultScan: ScanSettings { scanSuggestions.first.map { ScanSettings($0) } ?? ScanSettings() }
}

/// Type of the scanned coordinate (Gaussian's B, A and D).
nonisolated enum ScanKind: String, CaseIterable, Identifiable, Sendable {
    case bond = "B"
    case angle = "A"
    case dihedral = "D"

    var id: String { rawValue }

    var title: String {
        switch self {
        case .bond: return "Bond"
        case .angle: return "Angle"
        case .dihedral: return "Dihedral"
        }
    }

    var atomCount: Int {
        switch self {
        case .bond: return 2
        case .angle: return 3
        case .dihedral: return 4
        }
    }

    var unit: String { self == .bond ? "Å" : "°" }
}

/// A scan offered in the sidebar's suggestions menu.
nonisolated struct ScanSuggestion: Identifiable, Sendable, Hashable {
    var kind: ScanKind
    var atoms: [Int]          // numbers from 1
    var title: String
    var steps: Int
    var step: Double          // Å or degrees
    var start: Double?        // nil: the value at the input geometry

    var id: String { title }
}

/// The scanned coordinate and the scan values of the sidebar (Gaussian's ModRedundant line
/// "B|A|D N1 N2 [N3 [N4]] S nsteps stepsize"; steps in Å or degrees).
nonisolated struct ScanSettings: Equatable, Sendable {
    var kind: ScanKind = .bond
    var atoms: [Int] = [1, 2, 3, 4]   // numbers from 1; the first kind.atomCount are used
    var steps: Int = 10
    var step: Double = 0.05           // Å or degrees
    var fromInput = true              // start at the value of the input geometry
    var start: Double = 0             // Å or degrees (when fromInput is false)

    init() {}

    init(_ s: ScanSuggestion) {
        kind = s.kind
        atoms = s.atoms + [1, 2, 3, 4].filter { !s.atoms.contains($0) }
        steps = s.steps
        step = s.step
        fromInput = s.start == nil
        start = s.start ?? 0
    }

    /// The atoms of the coordinate (numbers from 1).
    var usedAtoms: [Int] { Array(atoms.prefix(kind.atomCount)) }

    /// The ModRedundant line, e.g. "D 3 1 2 4 S 18 10".
    var line: String {
        let atomText = usedAtoms.map(String.init).joined(separator: " ")
        return "\(kind.rawValue) \(atomText) S \(steps) \(ScanSettings.number(step))"
    }

    /// Error in the choice of atoms (repeated or missing atoms), or nil.
    func atomProblem(atomCount: Int) -> String? {
        if atomCount < kind.atomCount {
            return "\(kind.title) needs \(kind.atomCount) atoms; this molecule has \(atomCount)."
        }
        let used = usedAtoms
        if used.contains(where: { $0 < 1 || $0 > atomCount }) { return "Choose atoms of the molecule." }
        if Set(used).count != used.count { return "An atom appears twice in the coordinate." }
        return nil
    }

    /// Shortest exact text of a number ("0.05", "10", "-2.5").
    static func number(_ x: Double) -> String {
        var t = String(format: "%.6f", x)
        while t.hasSuffix("0") { t.removeLast() }
        if t.hasSuffix(".") { t.removeLast() }
        return t == "-0" ? "0" : t
    }

    /// Parses a ModRedundant line ("[B|A|D] N1 N2 [N3 [N4]] S nsteps stepsize"; launch argument).
    init?(line: String) {
        let tokens = line.split(whereSeparator: { $0 == " " || $0 == "," }).map(String.init)
        guard let s = tokens.firstIndex(where: { $0.uppercased() == "S" }), tokens.count == s + 3,
              let n = Int(tokens[s + 1]), let size = Double(tokens[s + 2]) else { return nil }
        var head = Array(tokens[..<s])
        let kind: ScanKind
        if let first = head.first, let k = ScanKind(rawValue: first.uppercased()) {
            kind = k
            head.removeFirst()
        } else {
            switch head.count {
            case 2: kind = .bond
            case 3: kind = .angle
            case 4: kind = .dihedral
            default: return nil
            }
        }
        let numbers = head.compactMap { Int($0) }
        guard numbers.count == head.count, numbers.count == kind.atomCount else { return nil }
        self.init()
        self.kind = kind
        atoms = numbers + [1, 2, 3, 4].filter { !numbers.contains($0) }
        steps = n
        step = size
    }
}

/// Methods of the general path, in the order of the method menu. The raw value is the
/// backend's method name; all correlated methods correlate all electrons. 15.0: "HF" is the SCF
/// of the reference (RHF for closed-shell singlets, UHF otherwise, or the reference chosen in
/// the sidebar), and the Møller–Plesset, CI and QCI methods of the spin-orbital engine.
nonisolated enum MethodChoice: String, CaseIterable, Identifiable, Sendable {
    case hf = "HF"
    case mp2 = "MP2"
    case mp3 = "MP3"
    case mp4 = "MP4"
    case mp5 = "MP5"
    case mp6 = "MP6"         // 29.0
    case cisd = "CISD"
    case cisdT = "CISD(T)"   // 29.0: not offered any more (see allCases); names old output files
    case cisdt = "CISDT"
    case cisdtq = "CISDTQ"
    case cisdtq5 = "CISDTQ5"     // 29.0: "5", "6": all five-fold and all six-fold excitations
    case cisdtq56 = "CISDTQ56"
    case qcisd = "QCISD"
    case qcisdT = "QCISD(T)"
    case qcisdt = "QCISDT"
    case qcisdtq = "QCISDTQ"
    case qcisdtq5 = "QCISDTQ5"
    case qcisdtq56 = "QCISDTQ56"
    case ccsd = "CCSD"
    case ccsdT = "CCSD(T)"
    case ccsdt = "CCSDT"
    case ccsdtq = "CCSDTQ"
    case ccsdtq5 = "CCSDTQ5"
    case ccsdtq56 = "CCSDTQ56"
    case fci = "FCI"

    var id: String { rawValue }

    /// 29.0: the methods the app offers: those of the menu. CISD(T) is not among them.
    static var allCases: [MethodChoice] { families.flatMap(\.methods) }

    /// The sections of the method menu.
    static let families: [MethodFamily] = [
        MethodFamily(title: "Hartree–Fock", methods: [.hf]),
        MethodFamily(title: "Møller–Plesset perturbation theory", methods: [.mp2, .mp3, .mp4, .mp5, .mp6]),
        MethodFamily(title: "Configuration interaction", methods: [.cisd, .cisdt, .cisdtq, .cisdtq5, .cisdtq56]),
        MethodFamily(title: "Quadratic configuration interaction", methods: [.qcisd, .qcisdT, .qcisdt, .qcisdtq, .qcisdtq5, .qcisdtq56]),
        MethodFamily(title: "Coupled cluster", methods: [.ccsd, .ccsdT, .ccsdt, .ccsdtq, .ccsdtq5, .ccsdtq56]),
        // 16.0: Full-CI, the exact limit of every method above, at the end of the menu
        MethodFamily(title: "Full configuration interaction", methods: [.fci]),
    ]

    /// Name in the user interface.
    var title: String {
        switch self {
        case .hf: return "HF"
        case .fci: return "Full-CI"
        default: return rawValue
        }
    }

    /// ΨLab 10.0: an analytic Hessian beyond the SCF. 29.0: every correlated method, on every reference
    /// (until 28.0 closed-shell CCSDT and CCSDTQ had numerical derivatives only).
    var hasAnalyticCorrelatedHessian: Bool { self != .hf }

    var isCoupledCluster: Bool {
        switch self {
        case .ccsd, .ccsdT, .ccsdt, .ccsdtq, .ccsdtq5, .ccsdtq56: return true
        default: return false
        }
    }

    /// One-line description under the method menu.
    var explanation: String {
        switch self {
        case .hf: return "Hartree–Fock (no electron correlation): RHF for closed-shell singlets, UHF for open shells, or the reference chosen below."
        case .mp2: return "Second-order Møller–Plesset perturbation theory."
        case .mp3: return "Third-order Møller–Plesset perturbation theory."
        case .mp4: return "Fourth-order Møller–Plesset perturbation theory, MP4(SDTQ)."
        case .mp5: return "Fifth-order Møller–Plesset perturbation theory (singles to quadruples)."
        case .mp6: return "Sixth-order Møller–Plesset perturbation theory (all excitations that reach the sixth order)."
        case .cisd: return "Configuration interaction with single and double excitations."
        case .cisdT: return "CISD plus the perturbative triples correction (T) of the CISD amplitudes."
        case .cisdt: return "Configuration interaction up to triple excitations."
        case .cisdtq: return "Configuration interaction up to quadruple excitations."
        case .cisdtq5: return "Configuration interaction up to all quintuple (five-fold) excitations."
        case .cisdtq56: return "Configuration interaction up to all sextuple (six-fold) excitations."
        case .qcisd: return "Quadratic configuration interaction with single and double excitations (Pople 1987)."
        case .qcisdT: return "QCISD plus the perturbative triples correction (T)."
        case .qcisdt: return "Quadratic configuration interaction with full triple excitations."
        case .qcisdtq: return "Quadratic configuration interaction up to quadruple excitations."
        case .qcisdtq5: return "Quadratic configuration interaction up to all quintuple (five-fold) excitations."
        case .qcisdtq56: return "Quadratic configuration interaction up to all sextuple (six-fold) excitations."
        case .ccsd: return "Coupled cluster with single and double excitations."
        case .ccsdT: return "CCSD plus the perturbative triples correction (T)."
        case .ccsdt: return "Coupled cluster with single, double and triple excitations."
        case .ccsdtq: return "Coupled cluster up to quadruple excitations."
        case .ccsdtq5: return "Coupled cluster up to all quintuple (five-fold) excitations."
        case .ccsdtq56: return "Coupled cluster up to all sextuple (six-fold) excitations."
        case .fci: return "Full configuration interaction: exact in the basis set."
        }
    }

    /// Accepts the raw value or the title (launch arguments), in any case; "RHF" (14.0) is HF.
    init?(name: String) {
        let n = name.lowercased()
        if n == "rhf" || n == "uhf" || n == "rohf" || n == "scf" {
            self = .hf
            return
        }
        if n == "full ci" || n == "full-ci" {   // 17.0: the title is Full-CI; 28.0: also the spelling of 27.0 with a space (launch arguments)
            self = .fci
            return
        }
        guard let m = MethodChoice.allCases.first(where: { $0.rawValue.lowercased() == n || $0.title.lowercased() == n })
        else { return nil }
        self = m
    }

    /// Title of a backend method name ("RHF" -> "HF"; 15.0 labels with the reference, "UMP2",
    /// "ROHF", stay as they are).
    static func title(of backendName: String) -> String {
        if backendName == "RHF" { return "HF" }
        return MethodChoice(rawValue: backendName)?.title ?? backendName
    }
}

/// A section of the method menu (15.0).
nonisolated struct MethodFamily: Identifiable, Sendable {
    let title: String
    let methods: [MethodChoice]
    var id: String { title }
}

/// ΨLab 29.0: the algorithm of the SCF.
nonisolated enum SCFAlgorithm: String, CaseIterable, Identifiable, Sendable {
    case ediis
    case diis
    case qc

    var id: String { rawValue }

    var title: String {
        switch self {
        case .diis: return "DIIS"
        case .ediis: return "EDIIS and DIIS"
        case .qc: return "Quadratically convergent"
        }
    }

    var explanation: String {
        switch self {
        case .diis: return "DIIS from the first iteration on, as in earlier versions."
        case .ediis: return "EDIIS far from convergence, DIIS close to it: the default, as in Gaussian."
        case .qc: return "Second-order steps from the first orbitals on: reliable, but about twice as expensive as DIIS."
        }
    }
}

/// ΨLab 15.0: the reference of the SCF and of the correlated methods.
nonisolated enum ReferenceChoice: String, CaseIterable, Identifiable, Sendable {
    case automatic = ""
    case rhf = "RHF"
    case uhf = "UHF"
    case rohf = "ROHF"

    var id: String { rawValue }

    var title: String {
        switch self {
        case .automatic: return "Automatic"
        case .rhf: return "RHF"
        case .uhf: return "UHF"
        case .rohf: return "ROHF"
        }
    }

    var explanation: String {
        switch self {
        case .automatic: return "RHF for closed-shell singlets, UHF for open shells (ROHF for Full-CI), as in Gaussian."
        case .rhf: return "Restricted Hartree–Fock: closed-shell singlets only."
        case .uhf: return "Unrestricted Hartree–Fock: separate α and β orbitals; ⟨S²⟩ shows the spin contamination."
        case .rohf: return "Restricted open-shell Hartree–Fock: doubly and singly occupied orbitals, a pure spin state."
        }
    }
}

/// ΨLab 15.0: computed Hessians of optimisations (Gaussian's Opt=CalcFC, CalcAll, RecalcFC=N).
nonisolated enum HessianMode: String, CaseIterable, Identifiable, Sendable {
    case automatic = "auto"    // minimisations: the initial Hessian (analytic or model), then BFGS
    case calcFC = "calcfc"
    case calcAll = "calcall"
    case recalcFC = "recalcfc"

    var id: String { rawValue }

    var title: String {
        switch self {
        case .automatic: return "Initial"
        case .calcFC: return "CalcFC"
        case .calcAll: return "CalcAll"
        case .recalcFC: return "RecalcFC"
        }
    }
}

/// ΨLab 15.0: an atom or molecule of the menu with a fixed geometry. The backend has the
/// geometries (molecule.cpp); the app needs the atoms for the scan menu and the electron count.
nonisolated struct MoleculePreset: Identifiable, Sendable, Hashable {
    let key: String            // the backend's name, e.g. "O2", "H5+", "N"
    let title: String          // e.g. "O₂"
    let symbols: [String]      // atoms in the backend's order
    let charge: Int
    let multiplicity: Int
    let note: String

    var id: String { key }
    var atomCount: Int { symbols.count }
    var atomLabels: [String] { symbols.enumerated().map { "\($0.element)\($0.offset + 1)" } }
    var electrons: Int { symbols.reduce(0) { $0 + Elements.atomicNumber($1) } - charge }
}

nonisolated enum MoleculePresets {
    /// The spin state of a multiplicity in words ("closed shell" for a singlet).
    static func spinName(_ multiplicity: Int) -> String {
        switch multiplicity {
        case 1: return "closed shell"
        case 2: return "open shell (doublet)"
        case 3: return "open shell (triplet)"
        case 4: return "open shell (quartet)"
        default: return "multiplicity \(multiplicity)"
        }
    }

    /// The atoms H–Ar in their ground states (term symbols as in NIST's atomic spectra database).
    static let atoms: [MoleculePreset] = {
        let symbols = ["H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar"]
        let mult = [2, 1, 2, 1, 2, 3, 4, 3, 2, 1, 2, 1, 2, 3, 4, 3, 2, 1]
        // the orbital part of the ground-state term (NIST); the multiplicity is written before it
        let terms = ["S", "S", "S", "S", "P", "P", "S", "P", "P", "S", "S", "S", "P", "P", "S", "P", "P", "S"]
        return symbols.indices.map { k in
            MoleculePreset(key: symbols[k], title: symbols[k], symbols: [symbols[k]], charge: 0, multiplicity: mult[k],
                           note: "\(k + 1) electron\(k == 0 ? "" : "s"), ground state ^\(mult[k])\(terms[k]), \(MoleculePresets.spinName(mult[k])); \(symbols[k]) atom")
        }
    }()

    /// The molecules (geometries of the backend: experimental r_e of the diatomics, NO₂ 1.1934 Å
    /// and 134.1°, H₃⁺ an equilateral triangle, H₅⁺ C₂ᵥ MP2/aug-cc-pVTZ).
    static let molecules: [MoleculePreset] = [
        MoleculePreset(key: "H2+", title: "H₂⁺", symbols: ["H", "H"], charge: 1, multiplicity: 2,
                       note: "1 electron, X ^2Σ_g^+, R = 1.0569 Å (2.00 bohr)"),
        MoleculePreset(key: "H3+", title: "H₃⁺", symbols: ["H", "H", "H"], charge: 1, multiplicity: 1,
                       note: "2 electrons, X ^1A_1′, closed shell, D_{3h} equilateral triangle, R = 0.8731 Å (1.65 bohr)"),
        MoleculePreset(key: "H5+", title: "H₅⁺", symbols: ["H", "H", "H", "H", "H"], charge: 1, multiplicity: 1,
                       note: "4 electrons, X ^1A_1, closed shell, C_{2v}, H_3^+ + H_2, R(H1–H2) = 0.9696 Å (1.83 bohr), R(H2–H3) = 0.8107 Å (1.53 bohr), R(H4–H5) = 0.7614 Å (1.44 bohr) (MP2/aug-cc-pVTZ geometry)"),
        MoleculePreset(key: "N2", title: "N₂", symbols: ["N", "N"], charge: 0, multiplicity: 1,
                       note: "14 electrons, X ^1Σ_g^+, closed shell, R = r_e = 1.0977 Å (2.07 bohr)"),
        MoleculePreset(key: "O2", title: "O₂", symbols: ["O", "O"], charge: 0, multiplicity: 3,
                       note: "16 electrons, X ^3Σ_g^−, open shell (triplet), R = r_e = 1.2075 Å (2.28 bohr)"),
        MoleculePreset(key: "F2", title: "F₂", symbols: ["F", "F"], charge: 0, multiplicity: 1,
                       note: "18 electrons, X ^1Σ_g^+, closed shell, R = r_e = 1.4119 Å (2.67 bohr)"),
        MoleculePreset(key: "Cl2", title: "Cl₂", symbols: ["Cl", "Cl"], charge: 0, multiplicity: 1,
                       note: "34 electrons, X ^1Σ_g^+, closed shell, R = r_e = 1.9879 Å (3.76 bohr)"),
        MoleculePreset(key: "NO", title: "NO", symbols: ["N", "O"], charge: 0, multiplicity: 2,
                       note: "15 electrons, X ^2Π, open shell (doublet), R = r_e = 1.1508 Å (2.17 bohr)"),
        MoleculePreset(key: "NO2", title: "NO₂", symbols: ["N", "O", "O"], charge: 0, multiplicity: 2,
                       note: "23 electrons, X ^2A_1, open shell (doublet), C_{2v}, R(N–O) = 1.1934 Å (2.26 bohr), ∠ONO = 134.1°"),
        // the closed-shell molecules of the structure files in examples/ (fixed experimental geometries)
        MoleculePreset(key: "CO", title: "CO", symbols: ["C", "O"], charge: 0, multiplicity: 1,
                       note: "14 electrons, X ^1Σ^+, closed shell, R(C–O) = 1.1283 Å (2.13 bohr)"),
        MoleculePreset(key: "CO2", title: "CO₂", symbols: ["C", "O", "O"], charge: 0, multiplicity: 1,
                       note: "22 electrons, X ^1Σ_g^+, closed shell, D_{∞h} (linear), R(C–O) = 1.160 Å (2.19 bohr)"),
        MoleculePreset(key: "N2O", title: "N₂O", symbols: ["N", "N", "O"], charge: 0, multiplicity: 1,
                       note: "22 electrons, X ^1Σ^+, closed shell, C_{∞v} (linear N–N–O), R(N–N) = 1.1273 Å (2.13 bohr), R(N–O) = 1.1851 Å (2.24 bohr)"),
        MoleculePreset(key: "H2CO", title: "H₂CO", symbols: ["C", "O", "H", "H"], charge: 0, multiplicity: 1,
                       note: "16 electrons, X ^1A_1, closed shell, C_{2v}, R(C–O) = 1.2033 Å (2.27 bohr), R(C–H) = 1.1005 Å (2.08 bohr), ∠HCH = 116.2°"),
        MoleculePreset(key: "CH4", title: "CH₄", symbols: ["C", "H", "H", "H", "H"], charge: 0, multiplicity: 1,
                       note: "10 electrons, X ^1A_1, closed shell, T_d, R(C–H) = 1.0870 Å (2.05 bohr)"),
    ]

    static let all: [MoleculePreset] = atoms + molecules

    static func find(_ key: String) -> MoleculePreset? { all.first { $0.key == key } }
}

/// Job types (ΨLab 5.0 and 7.0), in the order of the job menu. The raw value is the backend's
/// job name; the number is the backend's job number.
nonisolated enum JobChoice: String, CaseIterable, Identifiable, Sendable {
    case energy = "energy"
    case opt = "opt"
    case freq = "freq"
    case optFreq = "opt+freq"
    case optFreqSP = "opt+freq+sp"
    case scan = "scan"
    case ts = "ts"
    case tsFreq = "ts+freq"
    case tsFreqSP = "ts+freq+sp"

    var id: String { rawValue }

    /// Full name (job menu, output file).
    var title: String {
        switch self {
        case .energy: return "Energy"
        case .opt: return "Geometry optimisation"
        case .freq: return "Frequencies"
        case .optFreq: return "Optimisation + frequencies"
        case .optFreqSP: return "Optimisation + frequencies + single-point energy"
        case .scan: return "Relaxed potential-energy scan"
        case .ts: return "Transition-state optimisation"
        case .tsFreq: return "TS optimisation + frequencies"
        case .tsFreqSP: return "TS optimisation + frequencies + single-point energy"
        }
    }

    /// Short name for the closed menu in the sidebar and for the result headers.
    var shortTitle: String {
        switch self {
        case .energy: return "Energy"
        case .opt: return "Optimisation"
        case .freq: return "Frequencies"
        case .optFreq: return "OPT + FREQ"
        case .optFreqSP: return "OPT + FREQ + SP"
        case .scan: return "Relaxed Scan"
        case .ts: return "TS Optimisation"
        case .tsFreq: return "TS + FREQ"
        case .tsFreqSP: return "TS + FREQ + SP"
        }
    }

    var number: Int { (JobChoice.allCases.firstIndex(of: self) ?? 0) + 1 }

    /// Optimisation to a minimum or to a transition state.
    var hasOptimization: Bool { self == .opt || self == .optFreq || self == .optFreqSP || hasTransitionState }
    var hasTransitionState: Bool { self == .ts || self == .tsFreq || self == .tsFreqSP }
    var hasFrequencies: Bool { self == .freq || self == .optFreq || self == .optFreqSP || self == .tsFreq || self == .tsFreqSP }
    var hasSinglePoint: Bool { self == .optFreqSP || self == .tsFreqSP }
    var hasScan: Bool { self == .scan }
    /// Uses the optimiser's convergence criteria and maximum number of steps.
    var usesOptimizer: Bool { hasOptimization || hasScan }

    /// One-line description under the job menu.
    var explanation: String {
        switch self {
        case .energy:
            return "Single-point energy at the input geometry."
        case .opt:
            return "Minimum-energy geometry from the input geometry (redundant internal coordinates, RFO steps, BFGS)."
        case .freq:
            return "Harmonic frequencies, IR intensities and thermochemistry at the input geometry (a warning if it is not a stationary point)."
        case .optFreq:
            return "Optimisation, then frequencies and thermochemistry at the optimised geometry."
        case .optFreqSP:
            return "Optimisation and frequencies, then a single-point energy with its own method and basis set; the final energies add the thermal corrections."
        case .scan:
            return "Gaussian's Opt=ModRedundant scan: the chosen bond, angle or dihedral is frozen at each value (start, start + step, …) and every other coordinate is optimised. Diatomics: single points."
        case .ts:
            return "Saddle point of order one (Gaussian's Opt=TS): Berny steps in redundant internal coordinates, a computed Hessian (CalcFC or CalcAll), partitioned RFO along the lowest mode, Bofill updates, trust radius 0.30."
        case .tsFreq:
            return "Transition-state search, then frequencies: the job checks that there is exactly one imaginary frequency and shows its normal mode."
        case .tsFreqSP:
            return "Transition-state search and frequencies, then a single-point energy at the transition state with its own method and basis set."
        }
    }

    /// Accepts the raw value, the title or the number (launch arguments), in any case.
    init?(name: String) {
        let n = name.lowercased()
        guard let j = JobChoice.allCases.first(where: {
            $0.rawValue == n || $0.title.lowercased() == n || "\($0.number)" == n
        }) else { return nil }
        self = j
    }
}

/// A family of basis sets: a section of the basis-set menus.
nonisolated struct BasisFamily: Sendable, Hashable {
    let title: String
    let names: [String]
}

nonisolated enum BasisSets {
    /// The Gaussian94 files in the app bundle's basis folder (from basissetexchange.org), by family
    /// (16.0: STO-nG, Pople, Dunning, then Karlsruhe). 14.0: the Pople 6-31G family (Cartesian
    /// d functions, 6D, as Gaussian uses them) and 6-311G family and the Karlsruhe def2 sets.
    static let families: [BasisFamily] = [
        // 15.0: the minimal STO-nG sets for every molecule (STO-1G H–Ca, STO-2G and STO-3G H–Xe)
        BasisFamily(title: "Pople STO-nG (minimal)", names: ["STO-1G", "STO-2G", "STO-3G"]),
        BasisFamily(title: "Pople 6-31G (Cartesian d, 6D)",
                    names: ["6-31G", "6-31G*", "6-31+G", "6-31+G*", "6-31+G**", "6-31++G*", "6-31++G**"]),
        BasisFamily(title: "Pople 6-311G",
                    names: ["6-311G", "6-311G*", "6-311+G", "6-311+G*", "6-311+G**", "6-311++G*", "6-311++G**",
                            "6-311++G(2d,2p)", "6-311++G(3df,3pd)"]),
        // 16.0: the Dunning sets (with cc-pVXZ and cc-pCVXZ) before the Karlsruhe sets; 29.0: to X = 6
        BasisFamily(title: "Dunning cc-pVXZ",
                    names: ["cc-pVDZ", "cc-pVTZ", "cc-pVQZ", "cc-pV5Z", "cc-pV6Z"]),
        BasisFamily(title: "Dunning aug-cc-pVXZ",
                    names: ["aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ", "aug-cc-pV5Z", "aug-cc-pV6Z"]),
        BasisFamily(title: "Dunning cc-pCVXZ (core-valence)",
                    names: ["cc-pCVDZ", "cc-pCVTZ", "cc-pCVQZ", "cc-pCV5Z", "cc-pCV6Z"]),
        BasisFamily(title: "Dunning aug-cc-pCVXZ (core-valence)",
                    names: ["aug-cc-pCVDZ", "aug-cc-pCVTZ", "aug-cc-pCVQZ", "aug-cc-pCV5Z", "aug-cc-pCV6Z"]),
        BasisFamily(title: "Karlsruhe def2 (ECPs beyond Kr)",
                    names: ["def2-SVP", "def2-mTZVP", "def2-mTZVPP", "def2-TZVP", "def2-TZVPP", "def2-TZVPPD",
                            "def2-QZVP", "def2-QZVPP", "def2-QZVPPD"]),
    ]

    /// All 48 basis sets of the library in menu order (15.0 with STO-1G, STO-2G, STO-3G; 16.0 cc-pVXZ, cc-pCVXZ;
    /// 29.0 the sextuple-zeta sets).
    static let all: [String] = families.flatMap(\.names)

    /// HeH⁺ in the Slater-type basis of Szabo and Ostlund, expanded in 1, 2 or 3 Gaussians.
    static let szaboOstlund = ["STO-1G", "STO-2G", "STO-3G"]

    /// 14.0: the 6-31G family, whose d functions are six Cartesian functions (6D).
    static func isCartesianD(_ name: String) -> Bool {
        families[1].names.contains { $0.lowercased() == name.lowercased() }
    }

    /// The basis sets of a molecule's menu (15.0: the same for every molecule; HeH⁺ in STO-nG is the
    /// Szabo–Ostlund calculation unless that option is switched off).
    static func choices(for molecule: MoleculeChoice) -> [String] { all }

    /// 29.0: the origin of a basis set, as the backend's basis_set_source(): the core-valence 6Z sets are not in the
    /// Basis Set Exchange.
    static func source(_ name: String) -> String {
        name.lowercased().hasSuffix("cc-pcv6z") ? "ccRepo and the EMSL library" : "basissetexchange.org"
    }

    static func isSzaboOstlund(_ name: String) -> Bool {
        name.uppercased().hasPrefix("STO")
    }

    /// Folder with the .gbs files inside the app bundle ("" if missing; the backend then reports
    /// that it cannot read the file).
    static var directory: String {
        Bundle.main.resourceURL?.appendingPathComponent("basis", isDirectory: true).path ?? ""
    }
}

nonisolated enum MachineLimits {
    static var physicalMemoryMB: Double {
        Double(ProcessInfo.processInfo.physicalMemory) / 1_048_576
    }

    /// Two-electron integrals are kept in memory up to a quarter of the RAM (at most 8 GB).
    static var integralMemoryMB: Double {
        min(max(physicalMemoryMB / 4, 512), 8192)
    }

    /// Memory limit of Full-CI and coupled cluster: 60 % of the RAM (at least 2 GB, at most
    /// 48 GB).
    static var fciMemoryMB: Double {
        min(max(physicalMemoryMB * 0.6, 2048), 49152)
    }
}
