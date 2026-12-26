//
//  PsiLabEngine.swift
//  PsiLab
//
//  Swift wrapper around the C API of the C++ backend (psilab_run / psilab_free)
//  and Codable models that mirror the JSON format documented in README.md.
//
//  All model types are marked `nonisolated` so they work unchanged whether or not
//  the project uses "Default Actor Isolation = MainActor" (the Xcode 26 template
//  default) and can be decoded on a background thread.
//

import Foundation

// MARK: - Input

/// Input JSON of `psilab_run`. HeH⁺ with `basis` "STO-1G", "STO-2G" or "STO-3G" selects the
/// Szabo–Ostlund calculation (keys R … printLevel); H₂, LiH, H₂O, H₂O₂, NH₃ and HeH⁺ with a
/// Gaussian basis set of the library the general path (R, basis, angle, method, job, …). The
/// backend echoes only the keys of the selected path (the Szabo–Ostlund echo has no "molecule"),
/// so every key is optional when decoding.
nonisolated struct PsiLabInput: Codable, Sendable, Equatable {
    var molecule: String = "HeH+"
    var R: Double = 1.4632          // bohr (H2O, H2O2: O–H; NH3: N–H)
    var zeta1: Double = 2.0925
    var zeta2: Double = 1.24
    var ZA: Double = 2
    var ZB: Double = 1
    var nGaussians: Int = 3
    var exactErf: Bool = false
    var maxIter: Int = 25
    var convergence: Double = 1.0e-4
    var printLevel: Int = 2
    // General molecules
    var basis: String = "aug-cc-pVDZ"
    var angle: Double = 104.52      // degrees: H–O–H (H2O), O–O–H (H2O2), H–N–H (NH3)
    var method: String = "HF"       // 15.0: "HF" (14.0 "RHF"), "MP2" … "MP6", "CISD" … "QCISDTQ56", "CCSD" … "CCSDTQ56", "FCI"
    var basisDirectory: String = ""
    var threads: Int = 0
    var memoryMB: Double = 1024
    var fciMemoryMB: Double = 4096
    var estimateOnly: Bool = false
    // ΨLab 5.0 job types (general molecules)
    var job: String = "energy"      // "energy", "opt", "freq", "opt+freq", "opt+freq+sp"
    var spMethod: String = ""       // opt+freq+sp ("" = method)
    var spBasis: String = ""        // opt+freq+sp ("" = basis)
    var temperature: Double = 298.15
    var pressure: Double = 101325
    var optConvergence: String = "normal"
    var maxSteps: Int = 50
    // ΨLab 7.0: H2O2, the relaxed scan and the transition-state search
    var ROO: Double? = nil          // bohr, O–O of H2O2 (nil: the default)
    var dihedral: Double? = nil     // degrees, H–O–O–H of H2O2 (nil: the default)
    var scan: String = ""           // job "scan": ModRedundant line, e.g. "D 3 1 2 4 S 18 10.0"
    var scanStart: Double? = nil    // Å or degrees (nil: the value at the input geometry)
    var tsHessian: String = "calcfc" // "calcfc" (first step) or "calcall" (every step)
    var eigenTest: Bool = true      // the TS search needs exactly one negative eigenvalue
    // ΨLab 10.0: Hessians of Full-CI, CCSD and CCSD(T): "analytic" or "numerical"
    var hessian: String = "analytic"
    var initialHessian: String = "auto"   // minimisations: "auto", "analytic" or "model"
    // ΨLab 9.0: molecule "custom" (a structure file): atoms in Å, charge, multiplicity, name (LaTeX)
    var atoms: [CustomAtom]? = nil
    var charge: Int? = nil
    var multiplicity: Int? = nil
    var title: String? = nil
    // ΨLab 15.0: the reference (nil: automatic), HeH⁺ in STO-nG as a general molecule
    // (szaboOstlund false), computed Hessians of minimisations, RecalcFC=N, the step (rfo, gediis)
    var reference: String? = nil
    var szaboOstlund: Bool? = nil
    var optHessian: String = "auto"
    var recalcFC: Int = 0
    var optAlgorithm: String = "rfo"
    // ΨLab 29.0, Full-CI: the irreducible representation of the state (nil: the lowest state of all) and the code
    // ("determinants"; nil: configuration state functions)
    var fciIrrep: String? = nil
    var fciAlgorithm: String? = nil
    // ΨLab 29.0: the algorithm of the SCF ("diis", "qc"; nil: EDIIS and DIIS), and "none" if it must not switch to the
    // quadratically convergent SCF when it stalls or does not converge (nil: it switches)
    var scfAlgorithm: String? = nil
    var scfFallback: String? = nil

    init() {}

    private enum CodingKeys: String, CodingKey {
        case molecule, R, zeta1, zeta2, ZA, ZB, nGaussians, exactErf, maxIter, convergence, printLevel
        case basis, angle, method, basisDirectory, threads, memoryMB, fciMemoryMB, estimateOnly
        case job, spMethod, spBasis, temperature, pressure, optConvergence, maxSteps
        case ROO, dihedral, scan, scanStart, tsHessian, eigenTest, hessian, initialHessian
        case atoms, charge, multiplicity, title
        case reference, szaboOstlund, optHessian, recalcFC, optAlgorithm
        case fciIrrep, fciAlgorithm
        case scfAlgorithm, scfFallback
    }

    init(from decoder: Decoder) throws {
        let c = try decoder.container(keyedBy: CodingKeys.self)
        let d = PsiLabInput()
        molecule = try c.decodeIfPresent(String.self, forKey: .molecule) ?? d.molecule
        R = try c.decodeIfPresent(Double.self, forKey: .R) ?? d.R
        zeta1 = try c.decodeIfPresent(Double.self, forKey: .zeta1) ?? d.zeta1
        zeta2 = try c.decodeIfPresent(Double.self, forKey: .zeta2) ?? d.zeta2
        ZA = try c.decodeIfPresent(Double.self, forKey: .ZA) ?? d.ZA
        ZB = try c.decodeIfPresent(Double.self, forKey: .ZB) ?? d.ZB
        nGaussians = try c.decodeIfPresent(Int.self, forKey: .nGaussians) ?? d.nGaussians
        exactErf = try c.decodeIfPresent(Bool.self, forKey: .exactErf) ?? d.exactErf
        maxIter = try c.decodeIfPresent(Int.self, forKey: .maxIter) ?? d.maxIter
        convergence = try c.decodeIfPresent(Double.self, forKey: .convergence) ?? d.convergence
        printLevel = try c.decodeIfPresent(Int.self, forKey: .printLevel) ?? d.printLevel
        basis = try c.decodeIfPresent(String.self, forKey: .basis) ?? d.basis
        angle = try c.decodeIfPresent(Double.self, forKey: .angle) ?? d.angle
        method = try c.decodeIfPresent(String.self, forKey: .method) ?? d.method
        basisDirectory = try c.decodeIfPresent(String.self, forKey: .basisDirectory) ?? d.basisDirectory
        threads = try c.decodeIfPresent(Int.self, forKey: .threads) ?? d.threads
        memoryMB = try c.decodeIfPresent(Double.self, forKey: .memoryMB) ?? d.memoryMB
        fciMemoryMB = try c.decodeIfPresent(Double.self, forKey: .fciMemoryMB) ?? d.fciMemoryMB
        estimateOnly = try c.decodeIfPresent(Bool.self, forKey: .estimateOnly) ?? d.estimateOnly
        job = try c.decodeIfPresent(String.self, forKey: .job) ?? d.job
        spMethod = try c.decodeIfPresent(String.self, forKey: .spMethod) ?? d.spMethod
        spBasis = try c.decodeIfPresent(String.self, forKey: .spBasis) ?? d.spBasis
        temperature = try c.decodeIfPresent(Double.self, forKey: .temperature) ?? d.temperature
        pressure = try c.decodeIfPresent(Double.self, forKey: .pressure) ?? d.pressure
        optConvergence = try c.decodeIfPresent(String.self, forKey: .optConvergence) ?? d.optConvergence
        maxSteps = try c.decodeIfPresent(Int.self, forKey: .maxSteps) ?? d.maxSteps
        ROO = try c.decodeIfPresent(Double.self, forKey: .ROO)
        dihedral = try c.decodeIfPresent(Double.self, forKey: .dihedral)
        scan = try c.decodeIfPresent(String.self, forKey: .scan) ?? d.scan
        scanStart = try c.decodeIfPresent(Double.self, forKey: .scanStart)
        tsHessian = try c.decodeIfPresent(String.self, forKey: .tsHessian) ?? d.tsHessian
        eigenTest = try c.decodeIfPresent(Bool.self, forKey: .eigenTest) ?? d.eigenTest
        hessian = try c.decodeIfPresent(String.self, forKey: .hessian) ?? d.hessian
        initialHessian = try c.decodeIfPresent(String.self, forKey: .initialHessian) ?? d.initialHessian
        atoms = try c.decodeIfPresent([CustomAtom].self, forKey: .atoms)
        charge = try c.decodeIfPresent(Int.self, forKey: .charge)
        multiplicity = try c.decodeIfPresent(Int.self, forKey: .multiplicity)
        title = try c.decodeIfPresent(String.self, forKey: .title)
        reference = try c.decodeIfPresent(String.self, forKey: .reference)
        szaboOstlund = try c.decodeIfPresent(Bool.self, forKey: .szaboOstlund)
        optHessian = try c.decodeIfPresent(String.self, forKey: .optHessian) ?? d.optHessian
        recalcFC = try c.decodeIfPresent(Int.self, forKey: .recalcFC) ?? d.recalcFC
        optAlgorithm = try c.decodeIfPresent(String.self, forKey: .optAlgorithm) ?? d.optAlgorithm
        fciIrrep = try c.decodeIfPresent(String.self, forKey: .fciIrrep)
        fciAlgorithm = try c.decodeIfPresent(String.self, forKey: .fciAlgorithm)
        scfAlgorithm = try c.decodeIfPresent(String.self, forKey: .scfAlgorithm)
        scfFallback = try c.decodeIfPresent(String.self, forKey: .scfFallback)
        // The echo of the Szabo–Ostlund calculation has no "molecule" and no "basis".
        if !c.contains(.molecule) {
            basis = "STO-\(nGaussians)G"
        }
    }

    /// True for the general Gaussian-basis path: H₂, LiH, H₂O, H₂O₂, NH₃, and HeH⁺ in a
    /// Gaussian basis set of the library (false: HeH⁺ in STO-nG, Szabo–Ostlund).
    var isGeneral: Bool { molecule != "HeH+" || !basis.uppercased().hasPrefix("STO") || szaboOstlund == false }

    /// ΨLab 9.0: a custom molecule (atoms from a structure file).
    var isCustom: Bool { molecule == "custom" }
}

// MARK: - Output

/// The 16 unique integrals, named exactly as in the FORTRAN program.
nonisolated struct PsiLabIntegrals: Codable, Sendable, Equatable {
    var S12: Double
    var T11: Double
    var T12: Double
    var T22: Double
    var V11A: Double
    var V12A: Double
    var V22A: Double
    var V11B: Double
    var V12B: Double
    var V22B: Double
    var V1111: Double
    var V2111: Double
    var V2121: Double
    var V2211: Double
    var V2221: Double
    var V2222: Double

    /// Name/value pairs in the order used by the printed report.
    var namedValues: [(name: String, value: Double)] {
        [
            ("S12", S12), ("T11", T11), ("T12", T12), ("T22", T22),
            ("V11A", V11A), ("V12A", V12A), ("V22A", V22A),
            ("V11B", V11B), ("V12B", V12B), ("V22B", V22B),
            ("V1111", V1111), ("V2111", V2111), ("V2121", V2121),
            ("V2211", V2211), ("V2221", V2221), ("V2222", V2222),
        ]
    }
}

nonisolated struct PsiLabSCFIteration: Codable, Sendable, Equatable, Identifiable {
    var iteration: Int
    var electronicEnergy: Double
    var deltaP: Double

    var id: Int { iteration }
}

nonisolated struct PsiLabHF: Codable, Sendable, Equatable {
    var converged: Bool
    var iterations: Int
    var electronicEnergy: Double
    var nuclearRepulsion: Double
    var totalEnergy: Double
    var orbitalEnergies: [Double]
    var C: [[Double]]
    var P: [[Double]]
    var S: [[Double]]
    var X: [[Double]]
    var H: [[Double]]
    var F: [[Double]]
    var G: [[Double]]
    var PS: [[Double]]
    var integrals: PsiLabIntegrals
    var scfHistory: [PsiLabSCFIteration]
}

nonisolated struct PsiLabFCIState: Codable, Sendable, Equatable {
    var energy: Double
    var S2: Double
    var spin: String
    var vector: [Double]
}

nonisolated struct PsiLabSingletWeight: Codable, Sendable, Equatable {
    var configuration: String
    var weight: Double
}

nonisolated struct PsiLabFCI: Codable, Sendable, Equatable {
    var totalEnergy: Double
    var electronicEnergy: Double
    var correlationEnergy: Double
    var states: [PsiLabFCIState]
    var groundStateVector: [Double]
    var determinants: [String]
    var singletWeights: [PsiLabSingletWeight]
}

// MARK: - Output of the general molecules (H2, LiH, H2O)

nonisolated struct PsiLabAtom: Codable, Sendable, Equatable {
    var symbol: String
    var Z: Int
    var position: [Double]   // bohr
    var ecp: PsiLabEcp?       // 14.0: in the orbitals object, the atom's effective core potential
}

/// 14.0: an effective core potential U = U_L + Σ_l |lm⟩[U_l − U_L]⟨lm| with Gaussian terms
/// c·exp(−a r²), each term [a, c].
nonisolated struct PsiLabEcp: Codable, Sendable, Equatable {
    var core: Int                    // core electrons replaced
    var L: Int                       // angular momentum of the local part
    var local: [[Double]]            // U_L
    var projected: [[[Double]]]      // U_l − U_L, l = 0 … L−1
}

nonisolated struct PsiLabMoleculeInfo: Codable, Sendable, Equatable {
    var name: String
    var electrons: Int
    var charge: Int
    var R: Double            // bohr
    var angle: Double?       // degrees (H2O, H2O2, NH3)
    var ROO: Double?         // bohr (H2O2)
    var dihedral: Double?    // degrees (H2O2)
    var nuclearRepulsion: Double
    var atoms: [PsiLabAtom]
    // ΨLab 9.0
    var formula: String?     // Hill order, e.g. "CO2"
    var custom: Bool?
    var title: String?       // custom molecules: the name from the structure file (LaTeX)
    var coreElectrons: Int?  // 14.0: replaced by effective core potentials (0 or nil: none)
}

nonisolated struct PsiLabAtomBasis: Codable, Sendable, Equatable {
    var symbol: String
    var basis: String
    var contraction: String
    var primitives: String
    var functions: Int
    var ecp: String?          // 14.0: "ECP28" (28 core electrons replaced), nil: all electrons
    var ecpElectrons: Int?
}

nonisolated struct PsiLabBasisInfo: Codable, Sendable, Equatable {
    var name: String
    var functions: Int
    var shells: Int
    var maxL: Int
    var atoms: [PsiLabAtomBasis]
    /// 14.0 (nil in older results: spherical): the d shells are Cartesian (6D, the 6-31G family),
    /// and the kind of functions in words, e.g. "spherical harmonics (5D, 7F)".
    var cartesianD: Bool?
    var functionTypes: String?
}

nonisolated struct PsiLabFCIEstimate: Codable, Sendable, Equatable {
    var orbitals: Int
    var alphaElectrons: Int
    var betaElectrons: Int
    var alphaStrings: Double
    var betaStrings: Double
    var determinants: Double
    var memoryMB: Double
    var seconds: Double
    var feasible: Bool
    var reason: String?
    // ΨLab 29.0: configuration state functions of the spin, and the determinants of the largest (or the chosen) representation
    var csfs: Double?
    var group: String?
    var largestDeterminants: Double?
}

nonisolated struct PsiLabEstimate: Codable, Sendable, Equatable {
    var basisFunctions: Int
    var uniqueIntegrals: Double
    var integralMemoryMB: Double
    var integralsStored: Bool
    var threads: Int
    var rhfSeconds: Double
    var totalSeconds: Double
    var longCalculation: Bool
    var fci: PsiLabFCIEstimate?
    var coupledCluster: PsiLabCCEstimate?
    var correlated: PsiLabCorrelatedEstimate?   // 29.0
    var scfSwitchSeconds: Double?               // 29.0: what a switch of an SCF to QC adds, if it is long
}

/// 29.0: size of a method of the spin-orbital engine or of the string-based code (MPn, CI, QCI, open-shell and
/// high-order coupled cluster)
nonisolated struct PsiLabCorrelatedEstimate: Codable, Sendable, Equatable {
    var method: String          // with the reference: "UMP4"
    var engine: String          // "spin-orbital, dense spin blocks", "string-based" or "integrals (ia|jb)"
    var amplitudes: Double
    var determinants: Double?   // string-based: in the longest vector
    var integralPasses: Int?    // MP2 energies: passes over the two-electron integrals
    var memoryMB: Double
    var seconds: Double
    var feasible: Bool
    var reason: String?
}

nonisolated struct PsiLabCCEstimate: Codable, Sendable, Equatable {
    var method: String
    var engine: String
    var occupied: Int
    var virtuals: Int
    var amplitudes: Double
    var memoryMB: Double
    var ladderIntegralsStored: Bool
    var iterations: Int
    var iterationSeconds: Double
    var triplesSeconds: Double
    var seconds: Double
    var feasible: Bool
    var reason: String?
}

nonisolated struct PsiLabRHFIteration: Codable, Sendable, Equatable, Identifiable {
    var iteration: Int
    var totalEnergy: Double
    var deltaE: Double
    var gradient: Double
    var diis: Bool
    // ΨLab 29.0: "EDIIS", "EDIIS+DIIS", "QC, linear search", "QC, Newton", …; nil for the ordinary iterations with or
    // without DIIS. The Fock matrices computed in the step (more than one in the steps of QC).
    var step: String?
    var fockBuilds: Int?

    var id: Int { iteration }

    /// 29.0: the last column of the iteration table, e.g. "DIIS", "EDIIS+DIIS", "QC, Newton (7 Fock builds)".
    var stepText: String {
        guard let step else { return diis ? "DIIS" : "" }
        guard step.hasPrefix("QC"), let n = fockBuilds else { return step }
        return "\(step) (\(n) Fock build\(n == 1 ? "" : "s"))"
    }
}

/// ΨLab 29.0: the switch from the ordinary SCF to the quadratically convergent SCF (QC).
nonisolated struct PsiLabSCFSwitch: Codable, Sendable, Equatable {
    var iteration: Int           // ordinary iterations before it
    var reason: String           // "stall" or "limit"
    var startIteration: Int      // the iteration whose orbitals QC starts from
    var startEnergy: Double
}

nonisolated struct PsiLabRHF: Codable, Sendable, Equatable {
    var converged: Bool
    var iterations: Int
    var totalEnergy: Double
    var electronicEnergy: Double
    var nuclearRepulsion: Double
    var kineticEnergy: Double
    var nuclearAttractionEnergy: Double
    var electronRepulsionEnergy: Double
    var virialRatio: Double
    var orbitalEnergies: [Double]
    var occupiedOrbitals: Int
    var homo: Double?
    var lumo: Double?
    var smallestOverlapEigenvalue: Double
    var removedFunctions: Int
    var integralsStored: Bool
    var uniqueIntegrals: Double
    var threads: Int
    var integralSeconds: Double
    var scfSeconds: Double
    var scfHistory: [PsiLabRHFIteration]
    // ΨLab 15.0: the reference (RHF, UHF, ROHF), spin and ⟨S²⟩ (open shells)
    var reference: String?
    var multiplicity: Int?
    var alphaElectrons: Int?
    var betaElectrons: Int?
    var S2: Double?
    var S2Exact: Double?
    // ΨLab 29.0; nil in results of earlier versions, and if DIIS alone was chosen and QC was not needed
    var algorithm: String?       // "diis", "ediis" or "qc"
    var fockBuilds: Int?
    var qcSteps: Int?
    var qcFailure: String?
    var switchToQC: PsiLabSCFSwitch?
    // ΨLab 29.0: false if an empty orbital lies below an occupied one; otherwise not given
    var aufbau: Bool?

    /// 29.0: how the SCF was done, for the result pages; nil for DIIS alone.
    var algorithmText: String? {
        guard let algorithm else { return nil }
        let name = algorithm == "ediis" ? "EDIIS and DIIS" : "DIIS"
        let steps = qcSteps.map { "\($0) step\($0 == 1 ? "" : "s")" } ?? "no steps"
        let end = converged ? "converged in \(steps)" : "did not converge either (\(qcFailure ?? "no reason given"))"
        if let s = switchToQC {
            let why = (s.reason == "stall" ? "stalled after " : "did not converge in ") + "\(s.iteration) iteration" + (s.iteration == 1 ? "" : "s")
            return "\(name) \(why); the quadratically convergent SCF (QC) continued from iteration \(s.startIteration) and \(end)"
        }
        if algorithm == "qc" || qcSteps != nil || qcFailure != nil {
            return "Quadratically convergent (QC), " + (converged ? steps : "not converged (\(qcFailure ?? "no reason given"))")
        }
        return name
    }
}

/// ΨLab 15.0: a method of the spin-orbital engine (MP2–MP5, CISD … CISDTQ, QCISD … QCISDTQ, and
/// coupled cluster on open-shell references) or, 29.0, of the string-based code (MP6, five- and six-fold
/// excitations): energies, the energy terms (E(2), E(3), (T), …).
nonisolated struct PsiLabCorrelatedTerm: Codable, Sendable, Equatable {
    var label: String
    var value: Double

    /// 29.0: the backend's label as the source of LaTeXText
    var latexLabel: String {
        switch label {
        case "E[4]_T": return "Triples E_T^{[4]}"
        case "E[5]_ST": return "Singles–triples E_{ST}^{[5]}"
        case "E_c (CI correlation)", "correlation": return "Correlation energy (iterations)"
        default:
            guard label.hasPrefix("E("), label.hasSuffix(")") else { return label }
            return "E^{" + label.dropFirst() + "}"   // E(2) -> E^{(2)}
        }
    }
}

/// 29.0: the amplitudes of one rank (and, for MPn, of one order): "T2", "T2(1)", "C3", "T3[T]"
nonisolated struct PsiLabCorrelatedAmplitudes: Codable, Sendable, Equatable {
    var name: String
    var rank: Int
    var count: Double
    var norm: Double

    /// 29.0: small norms (five- and six-fold excitations) in the scientific format
    var normText: String {
        norm > 0 && norm < 1.0e-4 ? String(format: "%.3e", norm) : String(format: "%.6f", norm)
    }

    /// T_2, T_2^{(1)}, C_3, T_3 (T)
    var latexName: String {
        guard let letter = name.first else { return name }
        let rest = name.dropFirst()
        let digits = rest.prefix { $0.isNumber }
        let tail = rest.dropFirst(digits.count)
        let base = "\(letter)_\(digits)"
        if tail.isEmpty { return base }
        return tail == "[T]" ? base + " of (T)" : base + "^{" + tail + "}"
    }

    var excitation: String {
        switch rank {
        case 1: return "single"
        case 2: return "double"
        case 3: return "triple"
        case 4: return "quadruple"
        case 5: return "quintuple"   // 29.0
        case 6: return "sextuple"
        default: return "\(rank)-fold"
        }
    }
}

/// 29.0: an iteration of the amplitude equations; the numbers start again in every stage (MPn: every
/// order; (T): the perturbative triples)
nonisolated struct PsiLabCorrelatedIteration: Codable, Sendable, Equatable, Identifiable {
    var iteration: Int
    var totalEnergy: Double
    var deltaE: Double
    var residual: Double
    var stage: String?

    var id: Int { iteration }
}

nonisolated struct PsiLabCorrelated: Codable, Sendable, Equatable {
    var method: String
    var label: String?            // with the reference prefix, e.g. "UMP2"
    var reference: String?
    var converged: Bool
    var iterations: Int
    var referenceEnergy: Double
    var correlationEnergy: Double
    var totalEnergy: Double
    var t1Diagnostic: Double?
    var terms: [PsiLabCorrelatedTerm]?
    var seconds: Double?
    // 29.0: shown on the pages of the Methods tab (the backend has written them since 15.0)
    var amplitudes: [PsiLabCorrelatedAmplitudes]?
    var history: [PsiLabCorrelatedIteration]?
    // 29.0: MP2 energies: passes over the two-electron integrals; nil for the iterative codes
    var integralPasses: Int?

    var title: String { label ?? method }

    /// 29.0: MP2 energies are computed directly
    var convergenceText: String {
        if integralPasses != nil { return "computed directly, no iterations" }
        return converged ? "yes (\(iterations) iterations)" : "no"
    }

    /// 29.0: the page of the Methods tab
    var page: MethodsPage {
        if method.hasPrefix("MP") { return .mollerPlesset }
        if method.hasPrefix("QCI") { return .quadraticCI }
        return method.hasPrefix("CI") ? .configurationInteraction : .coupledCluster
    }

    /// 29.0: the title without the perturbative triples: UQCISD of UQCISD(T)
    var baseTitle: String { title.hasSuffix("(T)") ? String(title.dropLast(3)) : title }

    /// 29.0: |C₀|² of the normalised CI wave function; the coefficients have intermediate normalisation
    /// (C₀ = 1) and their norms run over the unique excitations
    var referenceWeight: Double? {
        guard page == .configurationInteraction, let a = amplitudes, !a.isEmpty else { return nil }
        return 1 / (1 + a.reduce(0) { $0 + $1.norm * $1.norm })
    }

    /// 29.0: the iterations by stage, in the order of the calculation
    var stages: [(name: String, steps: [PsiLabCorrelatedIteration])] {
        var out: [(name: String, steps: [PsiLabCorrelatedIteration])] = []
        for step in history ?? [] {
            let name = step.stage ?? ""
            if out.last?.name == name {
                out[out.count - 1].steps.append(step)
            } else {
                out.append((name, [step]))
            }
        }
        return out
    }

    /// 29.0: "MP order 2 amplitudes" -> "Amplitudes of order 2"
    func stageTitle(_ stage: String) -> String {
        let words = stage.split(separator: " ")
        if stage.hasPrefix("MP order "), words.count > 2 { return "Amplitudes of order \(words[2])" }
        return stage.hasPrefix("(T)") ? "Perturbative triples (T)" : baseTitle
    }
}

nonisolated struct PsiLabDeterminant: Codable, Sendable, Equatable {
    var coefficient: Double
    var alpha: [Int]
    var beta: [Int]
    var excitation: Int
}

nonisolated struct PsiLabDavidsonIteration: Codable, Sendable, Equatable, Identifiable {
    var iteration: Int
    var totalEnergy: Double
    var residual: Double
    var subspace: Int

    var id: Int { iteration }
}

nonisolated struct PsiLabFullCI: Codable, Sendable, Equatable {
    var converged: Bool
    var iterations: Int
    var totalEnergy: Double
    var electronicEnergy: Double
    var correlationEnergy: Double
    var S2: Double
    var hfWeight: Double
    var orbitals: Int
    var alphaElectrons: Int
    var betaElectrons: Int
    var alphaStrings: Double
    var betaStrings: Double
    var determinants: Double
    var leadingDeterminants: [PsiLabDeterminant]
    var naturalOccupations: [Double]
    var history: [PsiLabDavidsonIteration]
    var transformSeconds: Double
    var ciSeconds: Double
    // ΨLab 15.0: spin adaptation (configuration state functions of the requested spin)
    var csfs: Double?
    var spin: Double?
    // ΨLab 29.0 (nil in older results): "csf" or "determinants"; the state, its Abelian point group, the search in every
    // representation, and the orbitals of the CI
    var algorithm: String?
    var representation: String?
    var representationChosen: Bool?
    var group: String?
    var pointGroup: String?
    var axes: String?
    var linearSpecies: String?
    var representations: [PsiLabRepresentation]?
    var ciOrbitals: [PsiLabCIOrbital]?
    var naturalUHF: Bool?

    /// 29.0: "³B1g of D2h" (nil: a result without representations).
    var stateLabel: String? {
        guard let r = representation, let g = group else { return nil }
        let superscripts = Array("⁰¹²³⁴⁵⁶⁷⁸⁹")
        let multiplicity = String(alphaElectrons - betaElectrons + 1).compactMap(\.wholeNumberValue).map { String(superscripts[$0]) }.joined()
        return multiplicity + r + " of " + g
    }

    /// 29.0: the representations with states of the same energy as the state reported.
    var degeneratePartners: [String] { (representations ?? []).filter(\.degenerate).map(\.name) }
}

/// 29.0: the search for the lowest state in one irreducible representation.
nonisolated struct PsiLabRepresentation: Codable, Sendable, Equatable, Identifiable {
    var name: String
    var determinants: Double
    var csfs: Double
    var searched: Bool
    var converged: Bool
    var excluded: Bool          // the search ended because the state reported is certainly lower
    var degenerate: Bool
    var iterations: Int
    var energy: Double?

    var id: String { name }
}

/// 29.0: an orbital of the CI: its representation, its occupation in the SCF density, its energy, and the number of the SCF
/// orbital that it equals.
nonisolated struct PsiLabCIOrbital: Codable, Sendable, Equatable {
    var representation: String
    var occupation: Double
    var energy: Double
    var scfOrbital: Int?
}

nonisolated struct PsiLabCCAmplitude: Codable, Sendable, Equatable {
    var value: Double
    var rank: Int
    var occupied: [Int]
    var virtuals: [Int]
    var spins: String
}

nonisolated struct PsiLabCCIteration: Codable, Sendable, Equatable, Identifiable {
    var iteration: Int
    var totalEnergy: Double
    var correlationEnergy: Double
    var deltaE: Double
    var residual: Double

    var id: Int { iteration }
}

/// Coupled-cluster result (CCSD, CCSD(T), CCSDT, CCSDTQ).
nonisolated struct PsiLabCoupledCluster: Codable, Sendable, Equatable {
    var method: String
    var engine: String
    var converged: Bool
    var iterations: Int
    var occupied: Int
    var virtuals: Int
    var referenceEnergy: Double
    var correlationEnergy: Double      // without (T)
    var ccEnergy: Double               // reference + correlation
    var triplesCorrection: Double?     // CCSD(T) only
    var totalEnergy: Double
    var t1Diagnostic: Double
    var amplitudeCounts: [Double]      // index = rank
    var amplitudeNorms: [Double]
    var leadingAmplitudes: [PsiLabCCAmplitude]
    var history: [PsiLabCCIteration]
    var ladder: String?
    var transformSeconds: Double
    var ccSeconds: Double
    var triplesSeconds: Double?

    /// Correlation energy including (T).
    var totalCorrelation: Double { totalEnergy - referenceEnergy }
}

// MARK: - Jobs of ΨLab 5.0 (optimisation, frequencies, thermochemistry)

/// A geometry: atoms (bohr) and the parameters of the inputs (R in bohr; H₂O: both O–H
/// distances, their mean and the H–O–H angle in degrees; H₂O₂: also R(O–O), both O–O–H angles
/// and the dihedral angle; NH₃: the three N–H distances and H–N–H angles, their means and the
/// pyramidality 360° − ΣH–N–H).
nonisolated struct PsiLabGeometry: Codable, Sendable, Equatable {
    var atoms: [PsiLabAtom]
    var R: Double?
    var R1: Double?
    var R2: Double?
    var R3: Double?
    var ROO: Double?
    var angle: Double?
    var angle1: Double?
    var angle2: Double?
    var angle3: Double?
    var dihedral: Double?
    var pyramidal: Double?
}

nonisolated struct PsiLabJobStep: Codable, Sendable, Equatable, Identifiable {
    var name: String
    var method: String
    var basis: String
    var how: String
    var analytic: Bool
    var evaluations: Int
    var evaluationKind: String      // "steps", "gradients", "energies", "Hessians"
    var seconds: Double
    var memoryMB: Double

    var id: String { name }
}

nonisolated struct PsiLabJobEstimate: Codable, Sendable, Equatable {
    var steps: [PsiLabJobStep]
    var totalSeconds: Double
    var memoryMB: Double
    var longCalculation: Bool
    var refusal: String?
    var warnings: [String]
    var notes: [String]
    // ΨLab 29.0, Full-CI (method or single point): the point group that the job keeps, and the representations to choose from
    var fciGroup: String?
    var fciRepresentations: [String]?
}

nonisolated struct PsiLabJobInfo: Codable, Sendable, Equatable {
    var type: String
    var title: String
    var termination: String          // "normal", "error", "refused", "cancelled", "estimate"
    var completed: Bool
    var message: String?
    var estimate: PsiLabJobEstimate
    var warnings: [String]
    var seconds: Double
    var initialGeometry: PsiLabGeometry?
    var finalGeometry: PsiLabGeometry?
    var finalEnergy: Double?
    var finalEnergyLabel: String?
    var singlePointMethod: String?
    var singlePointBasis: String?
}

nonisolated struct PsiLabParameter: Codable, Sendable, Equatable, Identifiable {
    var name: String
    var value: Double                // bohr or degrees
    var angle: Bool

    var id: String { name }
}

nonisolated struct PsiLabInternalCoordinate: Codable, Sendable, Equatable, Identifiable {
    var name: String
    var definition: String
    var value: Double                // bohr or radians
    var gradient: Double             // E_h/bohr or E_h/rad
    var step: Double?

    var id: String { name }
}

nonisolated struct PsiLabConvergenceItem: Codable, Sendable, Equatable, Identifiable {
    var name: String
    var value: Double?
    var threshold: Double
    var met: Bool
    var applicable: Bool

    var id: String { name }
}

/// A step of the transition-state search (ΨLab 7.0): the Hessian's eigenvalues (internal
/// coordinates), the followed mode and the shifts of the partitioned RFO step.
nonisolated struct PsiLabTSStep: Codable, Sendable, Equatable {
    var hessianEigenvalues: [Double]
    var negativeEigenvalues: Int
    var followedEigenvalue: Double?
    var followedGradient: Double?
    var followedOverlap: Double?
    var followedMode: [Double]?
    var lambdaP: Double?
    var lambdaN: Double?
    var hessianComputed: Bool
}

nonisolated struct PsiLabOptimizationStep: Codable, Sendable, Equatable, Identifiable {
    var step: Int
    var energy: Double
    var deltaE: Double?
    var geometry: PsiLabGeometry
    var coordinates: [PsiLabInternalCoordinate]
    var convergence: [PsiLabConvergenceItem]
    var converged: Bool
    var hessianUpdate: String
    var trustRadius: Double
    var stepNorm: Double
    var stepScaled: Bool
    var predictedChange: Double
    var ratio: Double?
    var warnings: [String]
    var seconds: Double
    var ts: PsiLabTSStep?             // transition-state search only

    var id: Int { step }

    /// Value of a convergence item by position: 0 max force, 1 RMS force, 2 max step, 3 RMS step.
    func criterion(_ index: Int) -> Double? {
        index < convergence.count ? convergence[index].value : nil
    }
}

nonisolated struct PsiLabCriteria: Codable, Sendable, Equatable {
    var maxForce: Double
    var rmsForce: Double
    var maxDisplacement: Double
    var rmsDisplacement: Double
    var energy: Double
}

nonisolated struct PsiLabOptimization: Codable, Sendable, Equatable {
    var converged: Bool
    var steps: Int
    var message: String
    var initialHessian: String
    var gradient: String?
    var criteria: PsiLabCriteria
    var initialEnergy: Double
    var finalEnergy: Double
    var initialGeometry: PsiLabGeometry
    var finalGeometry: PsiLabGeometry
    var initialParameters: [PsiLabParameter]
    var finalParameters: [PsiLabParameter]
    var symmetricStart: Bool
    var symmetricEnd: Bool
    var symmetryDeviation: Double
    var history: [PsiLabOptimizationStep]
    var seconds: Double
    // ΨLab 7.0: transition-state search
    var transitionState: Bool?
    var tsHessian: String?           // "calcfc" or "calcall"
    var hessianEvaluations: Int?
    var negativeEigenvalues: Int?    // of the last Hessian
    var eigenTestFailed: Bool?

    var isTransitionState: Bool { transitionState ?? false }
}

nonisolated struct PsiLabNormalMode: Codable, Sendable, Equatable {
    var wavenumber: Double           // cm⁻¹, negative = imaginary
    var imaginary: Bool
    var symmetry: String
    var reducedMass: Double          // u
    var forceConstant: Double        // mdyn/Å
    var irIntensity: Double?         // km/mol
    var displacement: [[Double]]     // normalised Cartesian displacement per atom
}

nonisolated struct PsiLabFrequencies: Codable, Sendable, Equatable {
    var analytic: Bool
    var description: String
    var numericalReason: String?
    var gradientEvaluations: Int
    var energyEvaluations: Int
    var coordinates: [String]
    var intensities: Bool
    var intensityDescription: String
    var dipole: [Double]?
    var linear: Bool
    var pointGroup: String?          // "C2v", "C2h", "D3h", … (four atoms; nil when not determined)
    var vibrations: Int
    var masses: [Double]
    var isotopes: [String]
    var geometry: PsiLabGeometry
    var energy: Double
    var lowFrequencies: [Double]
    var modes: [PsiLabNormalMode]
    var seconds: Double
}

nonisolated struct PsiLabThermoTerm: Codable, Sendable, Equatable {
    var energy: Double               // J/mol
    var entropy: Double              // J/(mol K)
    var cv: Double                   // J/(mol K)
    var q: Double
}

nonisolated struct PsiLabThermoTerms: Codable, Sendable, Equatable {
    var translation: PsiLabThermoTerm
    var rotation: PsiLabThermoTerm
    var vibration: PsiLabThermoTerm
    var electronic: PsiLabThermoTerm
    var total: PsiLabThermoTerm
}

/// Thermal corrections (J/mol) or totals (E_h).
nonisolated struct PsiLabThermoValues: Codable, Sendable, Equatable {
    var zeroPoint: Double
    var thermalEnergy: Double
    var enthalpy: Double
    var gibbs: Double
    var helmholtz: Double
}

nonisolated struct PsiLabThermochemistry: Codable, Sendable, Equatable {
    var temperature: Double
    var pressure: Double
    var symmetryNumber: Int
    var linear: Bool
    var mass: Double
    var moments: [Double]                    // u bohr²
    var rotationalConstantsGHz: [Double]
    var rotationalConstantsCm: [Double]
    var rotationalTemperatures: [Double]
    var vibrationalTemperatures: [Double]
    var excludedModes: Int
    var warnings: [String]
    var terms: PsiLabThermoTerms
    var zeroPointEnergy: Double              // J/mol
    var corrections: PsiLabThermoValues       // J/mol
    var electronicEnergy: Double             // E_h
    var totals: PsiLabThermoValues            // E_h
}

nonisolated struct PsiLabSinglePoint: Codable, Sendable, Equatable {
    var method: String
    var energy: Double
    var converged: Bool
    var rhfEnergy: Double
    var correlationEnergy: Double
    var geometry: PsiLabGeometry
    var warnings: [String]
    var seconds: Double
}

// MARK: - Relaxed scan (ΨLab 7.0)

nonisolated struct PsiLabScanCoordinate: Codable, Sendable, Equatable {
    var type: String                 // "bond", "angle", "dihedral"
    var letter: String               // "B", "A", "D"
    var atoms: [Int]                 // atom numbers from 1
    var definition: String           // "D(H3–O1–O2–H4)"
    var unit: String                 // "angstrom" or "degrees"
}

nonisolated struct PsiLabScanOptimizationStep: Codable, Sendable, Equatable {
    var step: Int
    var energy: Double
    var maxForce: Double?
}

nonisolated struct PsiLabScanPoint: Codable, Sendable, Equatable, Identifiable {
    var index: Int
    var value: Double                // target, Å or degrees
    var measured: Double             // at the optimised geometry
    var energy: Double
    var relativeEnergy: Double       // E_h above the lowest point
    var converged: Bool
    var steps: Int
    var maxForce: Double?
    var geometry: PsiLabGeometry
    var parameters: [PsiLabParameter]
    var optimizationSteps: [PsiLabScanOptimizationStep]
    var warnings: [String]
    var seconds: Double

    var id: Int { index }
}

nonisolated struct PsiLabScanExtremum: Codable, Sendable, Equatable, Identifiable {
    var kind: String                 // "minimum" or "maximum"
    var index: Int                   // scan point next to it
    var value: Double                // parabola through the point and its neighbours (Å or degrees)
    var energy: Double

    var id: String { "\(kind)\(index)" }
}

/// A relaxed potential-energy scan (Gaussian Opt=ModRedundant with S): one constrained
/// optimisation per value of the scanned coordinate.
nonisolated struct PsiLabScan: Codable, Sendable, Equatable {
    var coordinate: PsiLabScanCoordinate
    var start: Double
    var stepSize: Double
    var steps: Int
    var inputValue: Double
    var relaxed: Bool                // false for a diatomic (single points)
    var converged: Bool
    var message: String
    var lowest: Int
    var highest: Int
    var points: [PsiLabScanPoint]
    var extrema: [PsiLabScanExtremum]
    var seconds: Double

    var isAngular: Bool { coordinate.unit == "degrees" }
}

// MARK: - Molecular orbitals (ΨLab 8.0)

/// A contracted shell of real solid-harmonic Gaussians or (14.0) of Cartesian Gaussians
/// (coefficients include all normalisation).
nonisolated struct PsiLabShell: Codable, Sendable, Equatable {
    var l: Int
    var atom: Int
    var center: [Double]             // bohr
    var exponents: [Double]
    var coefficients: [Double]
    var first: Int                   // first basis function (m = -l … l, or xx, xy, xz, yy, yz, zz)
    /// 14.0: false for a Cartesian shell (the d shells of the 6-31G family, 6D); nil (older
    /// results) or true: spherical. Passed back to the backend with the orbitals.
    var pure: Bool?

    var isCartesian: Bool { pure == false }
    var size: Int { isCartesian ? (l + 1) * (l + 2) / 2 : 2 * l + 1 }
}

nonisolated struct PsiLabOrbitalInfo: Codable, Sendable, Equatable, Identifiable {
    var number: Int                  // 1-based, in energy order (canonical) or occupation order (natural)
    var energy: Double?              // E_h (canonical orbitals)
    var occupation: Double           // electrons: RHF 2/0, UHF 1/0 per spin, ROHF 2/1/0; natural occupation (Full-CI)
    var label: String                // "HOMO", "HOMO-1", "LUMO", "LUMO+2" or ""

    var id: Int { number }
}

nonisolated struct PsiLabOrbitalSet: Codable, Sendable, Equatable {
    var kind: String                 // "canonical" or "natural"
    var title: String                // e.g. "RHF canonical orbitals", "UHF canonical alpha orbitals"
    var orbitals: [PsiLabOrbitalInfo]
    var coefficients: [[Double]]     // per orbital, the AO coefficients
    /// 28.0 (OI-01): "alpha" or "beta" for the two sets of UHF; nil otherwise (and in older results).
    var spin: String? = nil
    /// 28.0 (OI-01): a remark on the set (ROHF: which canonical orbitals these are); nil if none.
    var note: String? = nil

    var isNatural: Bool { kind == "natural" }
}

/// The "orbitals" object of the output: atoms, basis and orbital sets (the canonical orbitals of
/// the SCF, all occupied and up to ten virtual ones: RHF; 28.0: UHF alpha and beta, ROHF; Full-CI
/// natural orbitals; for HeH⁺ in STO-nG the two Szabo–Ostlund orbitals). Passed back to the
/// backend to draw an orbital.
nonisolated struct PsiLabOrbitals: Codable, Sendable, Equatable {
    var basis: String
    var functions: Int
    var atoms: [PsiLabAtom]
    var shells: [PsiLabShell]
    var sets: [PsiLabOrbitalSet]
}

/// An isosurface: positions (bohr) and unit normals, three floats per vertex; three indices per
/// triangle, counter-clockwise seen from outside.
nonisolated struct OrbitalMesh: Sendable, Equatable {
    var positions: [Float] = []
    var normals: [Float] = []
    var indices: [Int32] = []

    var vertexCount: Int { positions.count / 3 }
    var triangleCount: Int { indices.count / 3 }
}

/// Output JSON of `psilab_run`. HeH+: `hf` / `fci` (null when the backend reports an error
/// before producing them). H2, LiH, H2O: `molecule`, `basis`, `estimate`, `notes`,
/// `warnings`, `refusal`, `rhf`, `fullCI`, `coupledCluster`.
nonisolated struct PsiLabOutput: Codable, Sendable, Equatable {
    var input: PsiLabInput
    var error: String?
    var hf: PsiLabHF?
    var fci: PsiLabFCI?
    var report: String
    var molecule: PsiLabMoleculeInfo?
    var basis: PsiLabBasisInfo?
    var estimate: PsiLabEstimate?
    var notes: [String]?
    var warnings: [String]?
    var refusal: String?
    var rhf: PsiLabRHF?
    var fullCI: PsiLabFullCI?
    var coupledCluster: PsiLabCoupledCluster?
    var correlated: PsiLabCorrelated?   // 15.0: the spin-orbital engine's methods
    var reference: String?             // 15.0: RHF, UHF or ROHF
    // ΨLab 5.0 (H2, LiH, H2O): the job and its output file; rhf / fullCI / coupledCluster /
    // molecule / basis describe the final energy calculation of the job.
    var job: PsiLabJobInfo?
    var optimization: PsiLabOptimization?
    var frequencies: PsiLabFrequencies?
    var thermochemistry: PsiLabThermochemistry?
    var singlePoint: PsiLabSinglePoint?
    var scan: PsiLabScan?             // ΨLab 7.0: job "scan"
    var orbitals: PsiLabOrbitals?     // ΨLab 8.0: molecular orbitals of the final calculation
    var output: String?

    /// Energy of the correlated method of this result (Full-CI or coupled cluster).
    var correlatedEnergy: Double? { coupledCluster?.totalEnergy ?? correlated?.totalEnergy ?? fullCI?.totalEnergy }

    /// 15.0: the reference of the SCF ("RHF", "UHF", "ROHF").
    var referenceLabel: String { rhf?.reference ?? reference ?? "RHF" }

    /// 29.0: the names a Full-CI page uses for the reference (28.0: "RHF" for UHF and ROHF too). The Full-CI of a UHF
    /// reference uses the alpha orbitals for both spins, so its determinant C₀ is not the UHF determinant.
    /// 29.0, with configuration state functions: the weight is that of the real UHF determinant, in the UHF natural orbitals.
    var fullCILabels: (determinant: String, lowest: String, orbitals: String, summary: String) {
        let r = referenceLabel
        if r == "UHF", fullCI?.ciOrbitals != nil {
            let natural = fullCI?.naturalUHF == true
            return (determinant: "UHF determinant", lowest: natural ? "0" : r, orbitals: natural ? "UHF natural" : r, summary: "UHF determinant")
        }
        if r == "UHF" {
            return (determinant: "determinant of the UHF α orbitals", lowest: "0", orbitals: "UHF α",
                    summary: "UHF alpha orbitals")
        }
        return (determinant: "\(r) determinant", lowest: r, orbitals: r, summary: "\(r) determinant")
    }

    /// 28.0 (OI-13): what the app shows for this output: nil without an error, "Calculation
    /// cancelled." for a cancelled run, else the backend's message as it is (a refusal, a failed
    /// calculation, the non-finite-result error of R-25, "internal error").
    var userMessage: String? {
        guard let e = error else { return nil }
        return e == "calculation cancelled" ? "Calculation cancelled." : e
    }

    /// Title of the method of this result: "HF", "CCSD(T)", "Full-CI", …
    var methodTitle: String { MethodChoice.title(of: input.method) }

    /// True for the general path (all molecules except HeH⁺ in STO-nG).
    var isGeneral: Bool { input.isGeneral }

    /// ΨLab 9.0: the name of the molecule as LaTeX source: a custom molecule's name (or its
    /// formula), "H$_2$O" for the built-in molecules.
    var moleculeNameSource: String {
        if input.isCustom {
            let t = (input.title ?? molecule?.title ?? "").trimmingCharacters(in: .whitespaces)
            if !t.isEmpty { return t }
            let f = molecule?.formula ?? "?"
            return f.replacingOccurrences(of: #"(\d+)"#, with: #"\$_{$1}\$"#, options: .regularExpression)
        }
        // 15.0: the atoms and molecules of the menu (Unicode names, e.g. "H₅⁺", "NO₂")
        if let p = MoleculePresets.find(input.molecule) { return p.title }
        let name = molecule?.name ?? input.molecule
        if name == "HeH+" { return "HeH$^+$" }
        return name.replacingOccurrences(of: #"(\d+)"#, with: #"\$_{$1}\$"#, options: .regularExpression)
    }

    /// The name in plain text with Unicode subscripts ("CO₂", "H₂O", "HeH⁺").
    var moleculeTitle: String { LaTeX.plain(moleculeNameSource) }

    /// 17.0: the level of the result as Level1//Level2 when a single point followed the
    /// optimisation ("Full-CI/aug-cc-pCV5Z//Full-CI/aug-cc-pCVQZ": the single-point energy at
    /// Level1 on the geometry optimised at Level2), else method/basis set.
    var compositeLevel: String {
        let level = MethodChoice.title(of: input.method) + "/" + input.basis
        guard let sp = singlePoint else { return level }
        let spBasis = job?.singlePointBasis ?? (input.spBasis.isEmpty ? input.basis : input.spBasis)
        return MethodChoice.title(of: sp.method) + "/" + spBasis + "//" + level
    }
}

// MARK: - Jobs (cancellation and progress)

/// Progress of a running calculation, as reported by the backend.
nonisolated struct PsiLabProgress: Sendable, Equatable {
    var stage: Int = 0        // 0 idle, 1 integrals, 2 SCF, 3 transformation, 4 Full-CI, 5 done,
                              // 6 coupled cluster, 7 (T) correction (iteration = percent);
                              // 5.0: 8 gradient, 9 Hessian, 10 CPHF, 11 Lambda, 12 optimisation,
                              // 13 numerical Hessian; 7.0: 14 scan point (iteration = point,
                              // residual = number of points)
    var iteration: Int = 0
    var energy: Double = 0
    var residual: Double = 0

    var text: String {
        switch stage {
        case 1:
            return "Integrals…"
        case 2:
            return String(format: "SCF iteration %ld · E = %.8f E_h · gradient %.1e", iteration, energy, residual)
        case 3:
            return "Transforming the integrals to the molecular orbitals…"
        case 4:
            if iteration == 0 { return "Full-CI: setting up the string Hamiltonian…" }
            return String(format: "Full-CI · Davidson iteration %ld · E = %.8f E_h · residual %.1e",
                          iteration, energy, residual)
        case 5:
            return "Done"
        case 6:
            if iteration == 0 { return "Coupled cluster: setting up…" }
            return String(format: "Coupled cluster iteration %ld · E = %.8f E_h · max |Δt| %.1e",
                          iteration, energy, residual)
        case 7:
            return String(format: "(T) correction · %ld %% done", iteration)
        case 8:
            return "Gradient…"
        case 9:
            // ΨLab 10.0: the parts of an analytic Hessian (residual: perturbation number)
            let k = Int(residual)
            switch iteration {
            case 1: return k > 0 ? "Hessian · derivative integrals (coordinate \(k))" : "Hessian · derivative integrals…"
            case 2: return "Hessian · orbital Lagrangian and Z-vector…"
            case 3: return "Hessian · second-derivative integrals…"
            case 4: return "Hessian · orbital response terms (perturbation \(k))"
            case 5: return "Hessian · Z-vector integral terms (perturbation \(k))"
            case 6: return "Hessian · response contractions (perturbation \(k))"
            case 7: return "Hessian · amplitude responses (perturbation \(k))"
            default: return "Hessian…"
            }
        case 10:
            return String(format: "Orbital response · iteration %ld · residual %.1e", iteration, residual)
        case 11:
            return String(format: "Lambda equations · iteration %ld · max change %.1e", iteration, residual)
        case 12:
            return String(format: "Optimisation step %ld", iteration)
        case 13:
            return String(format: "Numerical Hessian · displacement %ld", iteration)
        case 14:
            return String(format: "Scan point %ld of %ld", iteration, Int(residual))
        default:
            return "Starting…"
        }
    }
}

/// A backend job handle: lets another thread cancel a running calculation and read its progress.
nonisolated final class PsiLabJob: @unchecked Sendable {
    private let handle: OpaquePointer?

    init() {
        handle = psilab_job_create()
    }

    deinit {
        psilab_job_free(handle)
    }

    func cancel() {
        psilab_job_cancel(handle)
    }

    func progress() -> PsiLabProgress {
        var stage: Int32 = 0
        var iteration: Int32 = 0
        var energy = 0.0
        var residual = 0.0
        psilab_job_progress(handle, &stage, &iteration, &energy, &residual)
        return PsiLabProgress(stage: Int(stage), iteration: Int(iteration), energy: energy, residual: residual)
    }

    /// The output file written so far from byte `offset` on, and the total length in bytes
    /// (the next call passes that total as its offset).
    func output(from offset: Int) -> (text: String, total: Int) {
        var total: Int64 = 0
        guard let raw = psilab_job_output(handle, Int64(offset), &total) else { return ("", offset) }
        defer { psilab_free(raw) }
        return (String(cString: raw), Int(total))
    }

    /// One line about the current step of the job ("Optimisation step 4 · E = … · max force …").
    func progressText() -> String {
        guard let raw = psilab_job_progress_text(handle) else { return "" }
        defer { psilab_free(raw) }
        return String(cString: raw)   // 28.0: the backend writes Full-CI, as the interface (WP7)
    }

    var pointer: OpaquePointer? { handle }   // 20.0: also for the nuclear-motion engine
}

// MARK: - Engine

nonisolated enum PsiLabEngineError: LocalizedError {
    case encodingFailed
    case backendReturnedNull
    case decodingFailed(String)
    case orbital(String)
    /// 28.0 (review of 27.0, R-34): the hydrogen-like atom and H₂⁺ have their own wording (27.0 showed
    /// every error of these backends as "The orbital could not be drawn: …").
    case hydrogen(String)
    case h2plus(String)
    case structure(String)

    var errorDescription: String? {
        switch self {
        case .encodingFailed:
            return "The input could not be encoded as JSON."
        case .backendReturnedNull:
            return "The backend returned no result (out of memory?)."
        case .decodingFailed(let detail):
            return "The backend output could not be decoded: \(detail)"
        case .orbital(let message):
            return "The orbital could not be drawn: \(message)"
        case .hydrogen(let message):
            return "The hydrogen-like atom could not be computed: \(message)"
        case .h2plus(let message):
            return "The H₂⁺ calculation failed: \(message)"
        case .structure(let message):
            return "The structure file could not be read: \(message)"
        }
    }
}

nonisolated enum PsiLabEngine {

    /// ΨLab 9.0: reads a structure file (.xyz, .gjf, .com) given as text; `fileName` decides the
    /// format by its extension (otherwise it is recognised from the text). Throws the backend's
    /// explanation for a file that is not a valid structure.
    static func parseStructure(_ text: String, fileName: String) throws -> ParsedStructure {
        guard let raw = psilab_parse_structure(text, fileName) else { throw PsiLabEngineError.backendReturnedNull }
        defer { psilab_free(raw) }
        let json = String(cString: raw)
        let parsed: ParsedStructure
        do {
            parsed = try JSONDecoder().decode(ParsedStructure.self, from: Data(json.utf8))
        } catch {
            throw PsiLabEngineError.decodingFailed(String(describing: error))
        }
        if let message = parsed.error { throw PsiLabEngineError.structure(message) }
        return parsed
    }

    /// Synchronous call into the C++ backend. Blocks the calling thread, so do not call it
    /// from the main thread for long scans; use `run(_:)` instead.
    static func runSync(_ input: PsiLabInput, job: PsiLabJob? = nil) throws -> PsiLabOutput {
        let encoder = JSONEncoder()
        let inputData = try encoder.encode(input)
        guard let inputJSON = String(data: inputData, encoding: .utf8) else {
            throw PsiLabEngineError.encodingFailed
        }

        // psilab_run_job never throws and returns a malloc'ed, NUL-terminated UTF-8 string.
        guard let raw = psilab_run_job(inputJSON, job?.pointer) else {
            throw PsiLabEngineError.backendReturnedNull
        }
        defer { psilab_free(raw) }
        let outputText = String(cString: raw)

        do {
            return try JSONDecoder().decode(PsiLabOutput.self, from: Data(outputText.utf8))
        } catch {
            throw PsiLabEngineError.decodingFailed(String(describing: error))
        }
    }

    /// Runs the calculation on a background thread.
    static func run(_ input: PsiLabInput, job: PsiLabJob? = nil) async throws -> PsiLabOutput {
        let task = Task.detached(priority: .userInitiated) {
            try PsiLabEngine.runSync(input, job: job)
        }
        return try await task.value
    }

    // MARK: Orbitals (ΨLab 8.0)

    /// The orbitals object as the JSON text the backend reads.
    static func orbitalsJSON(_ orbitals: PsiLabOrbitals) throws -> String {
        let data = try JSONEncoder().encode(orbitals)
        guard let text = String(data: data, encoding: .utf8) else { throw PsiLabEngineError.encodingFailed }
        return text
    }

    private static func copyMesh(_ m: psilab_mesh) -> OrbitalMesh {
        var mesh = OrbitalMesh()
        let nv = Int(m.vertex_count) * 3, ni = Int(m.triangle_count) * 3
        if let p = m.positions, nv > 0 { mesh.positions = Array(UnsafeBufferPointer<Float>(start: p, count: nv)) }
        if let n = m.normals, nv > 0 { mesh.normals = Array(UnsafeBufferPointer<Float>(start: n, count: nv)) }
        if let i = m.indices, ni > 0 { mesh.indices = Array(UnsafeBufferPointer<Int32>(start: i, count: ni)) }
        return mesh
    }

    /// The isosurfaces psi = +isovalue and psi = -isovalue of an orbital (blocks: call it off
    /// the main thread).
    static func orbitalSurfaces(_ json: String, set setIndex: Int, orbital: Int, isovalue: Double,
                                maxPoints: Int = 400_000) throws -> (positive: OrbitalMesh, negative: OrbitalMesh) {
        var positive = psilab_mesh()
        var negative = psilab_mesh()
        if let error = psilab_orbital_surface(json, Int32(setIndex), Int32(orbital), isovalue, Int32(maxPoints),
                                              &positive, &negative) {
            defer { psilab_free(error) }
            throw PsiLabEngineError.orbital(String(cString: error))
        }
        defer {
            psilab_mesh_free(&positive)
            psilab_mesh_free(&negative)
        }
        return (copyMesh(positive), copyMesh(negative))
    }

    /// The orbital at origin + i u + j v (bohr), i < nu fastest, j < nv.
    static func orbitalPlane(_ json: String, set setIndex: Int, orbital: Int, origin: [Double], u: [Double], v: [Double],
                             nu: Int, nv: Int) throws -> [Float] {
        var values = [Float](repeating: 0, count: nu * nv)
        if let error = psilab_orbital_plane(json, Int32(setIndex), Int32(orbital), origin, u, v, Int32(nu), Int32(nv), &values) {
            defer { psilab_free(error) }
            throw PsiLabEngineError.orbital(String(cString: error))
        }
        return values
    }
}

// MARK: - Results files of ΨLab 27.0 and earlier: the method name (28.0)

/// 28.0 (review of 27.0, R-28, WP7): the backend writes the method Full-CI, as the interface does,
/// so results are shown and exported exactly as the backend wrote them. 17.0–27.0 converted the
/// backend's spelling with a space for the interface and back for files; files written by those
/// versions (archives of output files, JSON exports) therefore still contain it. When such a file
/// is opened, its labels, notes, warnings and messages are read in the Full-CI form, as 17.0–27.0
/// showed them; the output file and the report stay as they were written.
nonisolated enum OldResultsFile {
    /// The spelling of the method in files of ΨLab 27.0 and earlier (read only, never written).
    static let oldFullCI = "Full CI"

    /// The results of a saved JSON (archive or export), of any version.
    static func decodeOutput(_ json: String) throws -> PsiLabOutput {
        let decoder = JSONDecoder()
        guard json.contains(oldFullCI) else { return try decoder.decode(PsiLabOutput.self, from: Data(json.utf8)) }
        let converted = json.replacingOccurrences(of: oldFullCI, with: "Full-CI")
        var out = try decoder.decode(PsiLabOutput.self, from: Data(converted.utf8))
        let texts = try decoder.decode(BackendTexts.self, from: Data(json.utf8))
        out.output = texts.output
        out.report = texts.report ?? out.report
        return out
    }

    /// The two texts that stay as they were written.
    private struct BackendTexts: Decodable {
        var output: String?
        var report: String?
    }
}

// MARK: - ΨLab 25.0: the analytic hydrogen atom

/// The surface |ψ|² = density of a hydrogen eigenfunction (bohr), in its parts ψ > 0 and ψ < 0
/// (complex functions: R P_l^|m| ≥ 0 and < 0, the phase e^{imφ} added in the drawing).
nonisolated struct HydrogenSurfaces: Sendable {
    var positive: OrbitalMesh
    var negative: OrbitalMesh
    var halfWidth: Double
    var maxDensity: Double
}

extension PsiLabEngine {
    /// R_nl(r) at the radii (bohr); 27.0: Z the nuclear charge (hydrogen-like ions).
    nonisolated static func hydrogenRadial(n: Int, l: Int, r: [Double], Z: Int = 1) throws -> [Double] {
        var out = [Double](repeating: 0, count: r.count)
        if let error = psilab_hydrogenic_radial(Double(Z), Int32(n), Int32(l), r, Int32(r.count), &out) {
            defer { psilab_free(error) }
            throw PsiLabEngineError.hydrogen(String(cString: error))
        }
        return out
    }

    /// The angular function (real: S_l^m; complex: Y_l^m without e^{imφ}) at the directions.
    nonisolated static func hydrogenAngular(l: Int, m: Int, real: Bool, theta: [Double], phi: [Double]) throws -> [Double] {
        precondition(theta.count == phi.count)
        var out = [Double](repeating: 0, count: theta.count)
        if let error = psilab_hydrogen_angular(Int32(l), Int32(m), real ? 1 : 0, theta, phi, Int32(theta.count), &out) {
            defer { psilab_free(error) }
            throw PsiLabEngineError.hydrogen(String(cString: error))
        }
        return out
    }

    /// The surface |ψ_nlm|² = density on a cube grid of at most maxPoints points (blocks: call it
    /// off the main thread).
    nonisolated static func hydrogenSurface(n: Int, l: Int, m: Int, real: Bool, density: Double,
                                maxPoints: Int = 1_000_000, Z: Int = 1) throws -> HydrogenSurfaces {
        var positive = psilab_mesh()
        var negative = psilab_mesh()
        var half = 0.0, maxDensity = 0.0
        if let error = psilab_hydrogenic_surface(Double(Z), Int32(n), Int32(l), Int32(m), real ? 1 : 0, density,
                                                 Int32(maxPoints), &positive, &negative, &half, &maxDensity) {
            defer { psilab_free(error) }
            throw PsiLabEngineError.hydrogen(String(cString: error))
        }
        defer {
            psilab_mesh_free(&positive)
            psilab_mesh_free(&negative)
        }
        return HydrogenSurfaces(positive: copyMesh(positive), negative: copyMesh(negative), halfWidth: half,
                                maxDensity: maxDensity)
    }
}

// MARK: - ΨLab 27.0: the hydrogen molecule ion H₂⁺ solved exactly (backend/src/h2plus.cpp)

/// A state of H₂⁺: |m| (σ, π, δ, φ), the nodes of Y(η) (q) and of X(ξ) (k).
nonisolated struct H2PlusStateID: Hashable, Sendable, Codable, Identifiable {
    var m: Int
    var q: Int
    var k: Int
    var id: String { "\(m)-\(q)-\(k)" }

    static let ground = H2PlusStateID(m: 0, q: 0, k: 0)

    /// 29.0: "1sσ_g" for LaTeX.text: the united atom n = k + q + m + 1, l = q + m; g for even l
    var labelText: String {
        let l = q + m, n = k + q + m + 1
        let letters = ["s", "p", "d", "f", "g", "h", "i", "k"]
        let greek = ["σ", "π", "δ", "φ", "γ"][min(m, 4)]
        return "\(n)" + (l < letters.count ? letters[l] : "[\(l)]") + greek + "_" + (l % 2 == 0 ? "g" : "u")
    }

    /// the states of the potential-curve chart: 1sσg, 2pσu, 2sσg, 2pπu, 3dσg, 3pσu, 3dπg
    static let curveDefaults: [H2PlusStateID] = [
        .init(m: 0, q: 0, k: 0), .init(m: 0, q: 1, k: 0), .init(m: 0, q: 0, k: 1), .init(m: 1, q: 0, k: 0),
        .init(m: 0, q: 2, k: 0), .init(m: 0, q: 1, k: 1), .init(m: 1, q: 1, k: 0),
    ]
}

/// One state at the chosen R (energies in E_h; `energy` electronic, `total` with 1/R).
nonisolated struct H2PlusState: Codable, Sendable, Hashable, Identifiable {
    var m: Int
    var q: Int
    var k: Int
    var label: String          // "1sσg"
    var latex: String          // "1\mathrm{s}\upsigma_\mathrm{g}"
    var term: String           // "²Σg+"
    var termLatex: String      // "{}^2\Sigma_\mathrm{g}^+"
    var symmetry: String
    var gerade: Bool
    var unitedN: Int
    var unitedL: Int
    var separatedN: Int
    var dissociation: Double
    var energy: Double
    var total: Double
    var p: Double
    var lambda: Double
    var xi2: Double
    var eta2: Double
    var norm: Double
    var residual: Double
    var xiTerms: Int
    var etaTerms: Int

    var id: String { stateID.id }
    var stateID: H2PlusStateID { H2PlusStateID(m: m, q: q, k: k) }
    /// "²Σg+" written with sub- and superscripts for LaTeX.text
    var termText: String {
        let greek = ["Σ", "Π", "Δ", "Φ", "Γ"][min(m, 4)]
        return "^2" + greek + "_" + (gerade ? "g" : "u") + (m == 0 ? "^+" : "")
    }
    /// "1sσ_g" for LaTeX.text
    var labelText: String { stateID.labelText }
}

nonisolated struct H2PlusLcao: Codable, Sendable, Equatable {
    var S: Double
    var alpha: Double
    var beta: Double
    var bonding: Double
    var antibonding: Double
    var zeta: Double
    var bondingOptimised: Double
}

nonisolated struct H2PlusStates: Codable, Sendable, Equatable {
    var R: Double
    var nuclearRepulsion: Double
    var states: [H2PlusState]
    var lcao: H2PlusLcao?
}

nonisolated struct H2PlusCurve: Codable, Sendable, Equatable {
    var m: Int
    var q: Int
    var k: Int
    var label: String
    var latex: String
    var dissociation: Double
    var total: [Double]
    var Re: Double?
    var Ee: Double?
    var De: Double?
    var stateID: H2PlusStateID { H2PlusStateID(m: m, q: q, k: k) }
}

nonisolated struct H2PlusLcaoCurves: Codable, Sendable, Equatable {
    var bonding: [Double]
    var antibonding: [Double]
    var optimised: [Double]
}

nonisolated struct H2PlusLcaoMinimum: Codable, Sendable, Equatable {
    var Re: Double
    var Ee: Double
    var De: Double
    var ReOptimised: Double
    var EeOptimised: Double
    var DeOptimised: Double
    var zetaOptimised: Double
}

nonisolated struct H2PlusCurves: Codable, Sendable, Equatable {
    var R: [Double]
    var curves: [H2PlusCurve]
    var lcao: H2PlusLcaoCurves?
    var lcaoMinimum: H2PlusLcaoMinimum?
}

nonisolated struct H2PlusFunctions: Codable, Sendable, Equatable {
    var state: H2PlusState
    var xi: [Double]
    var X: [Double]
    var eta: [Double]
    var Y: [Double]
    var xiNodes: [Double]
    var etaNodes: [Double]
    var z: [Double]
    var psiLine: [Double]
    var offset: Double
    var extent: Double
}

nonisolated struct H2PlusPlane: Codable, Sendable, Equatable {
    var state: H2PlusState
    var uMax: Double
    var zMax: Double
    var nu: Int
    var nz: Int
    var maxAbs: Double
    var values: [Double]
}

/// The φ part of a state with m ≠ 0: cos mφ (π_x), sin mφ (π_y) or e^{imφ}.
nonisolated enum H2PlusPhi: String, CaseIterable, Identifiable, Sendable, Codable {
    case cos, sin, complex
    var id: String { rawValue }
    var code: Int32 {
        switch self {
        case .cos: return 0
        case .sin: return 1
        case .complex: return 2
        }
    }
}

/// The request of psilab_h2plus (nil fields are left out of the JSON).
private nonisolated struct H2PlusRequest: Encodable {
    var task: String
    var R: Double? = nil
    var maxN: Int? = nil
    var m: Int? = nil
    var q: Int? = nil
    var k: Int? = nil
    var phi: String? = nil
    var states: [H2PlusStateID]? = nil
    var Rmin: Double? = nil
    var Rmax: Double? = nil
    var points: Int? = nil
    var minima: Bool? = nil
    var nu: Int? = nil
    var nz: Int? = nil
}

private nonisolated struct H2PlusEnvelope: Decodable {
    var error: String?
}

extension PsiLabEngine {
    private nonisolated static func h2plusCall<T: Decodable>(_ request: H2PlusRequest, as type: T.Type) throws -> T {
        guard let data = try? JSONEncoder().encode(request), let text = String(data: data, encoding: .utf8) else {
            throw PsiLabEngineError.encodingFailed
        }
        guard let raw = psilab_h2plus(text) else { throw PsiLabEngineError.backendReturnedNull }
        defer { psilab_free(raw) }
        let reply = Data(String(cString: raw).utf8)
        if let envelope = try? JSONDecoder().decode(H2PlusEnvelope.self, from: reply), let message = envelope.error {
            throw PsiLabEngineError.h2plus(message)
        }
        do {
            return try JSONDecoder().decode(T.self, from: reply)
        } catch {
            throw PsiLabEngineError.decodingFailed("H₂⁺: \(error)")
        }
    }

    /// Every state of united-atom n ≤ maxN at R (bohr), sorted by energy, with the LCAO energies
    /// (blocks: call it off the main thread).
    nonisolated static func h2plusStates(R: Double, maxN: Int = 4) throws -> H2PlusStates {
        try h2plusCall(H2PlusRequest(task: "states", R: R, maxN: maxN), as: H2PlusStates.self)
    }

    /// E_total(R) of the states on `points` distances from Rmin to Rmax, their minima and the LCAO curves.
    nonisolated static func h2plusCurves(states: [H2PlusStateID], Rmin: Double, Rmax: Double, points: Int,
                                         minima: Bool = true) throws -> H2PlusCurves {
        try h2plusCall(H2PlusRequest(task: "curves", states: states, Rmin: Rmin, Rmax: Rmax, points: points, minima: minima),
                       as: H2PlusCurves.self)
    }

    /// X(ξ), Y(η) and ψ along the axis of a state.
    nonisolated static func h2plusFunctions(R: Double, state: H2PlusStateID, phi: H2PlusPhi) throws -> H2PlusFunctions {
        try h2plusCall(H2PlusRequest(task: "functions", R: R, m: state.m, q: state.q, k: state.k, phi: phi.rawValue),
                       as: H2PlusFunctions.self)
    }

    /// ψ on the plane through the nuclei (extent chosen by the backend).
    nonisolated static func h2plusPlane(R: Double, state: H2PlusStateID, phi: H2PlusPhi, points: Int = 241) throws -> H2PlusPlane {
        try h2plusCall(H2PlusRequest(task: "plane", R: R, m: state.m, q: state.q, k: state.k, phi: phi.rawValue,
                                     nu: points, nz: points), as: H2PlusPlane.self)
    }

    /// The surface |ψ|² = density of a state (nuclei at z = ∓R/2).
    nonisolated static func h2plusSurface(R: Double, state: H2PlusStateID, phi: H2PlusPhi, density: Double,
                                          maxPoints: Int = 1_000_000) throws -> HydrogenSurfaces {
        var positive = psilab_mesh()
        var negative = psilab_mesh()
        var half = 0.0, maxDensity = 0.0
        if let error = psilab_h2plus_surface(R, Int32(state.m), Int32(state.q), Int32(state.k), phi.code, density,
                                             Int32(maxPoints), &positive, &negative, &half, &maxDensity) {
            defer { psilab_free(error) }
            throw PsiLabEngineError.h2plus(String(cString: error))
        }
        defer {
            psilab_mesh_free(&positive)
            psilab_mesh_free(&negative)
        }
        return HydrogenSurfaces(positive: copyMesh(positive), negative: copyMesh(negative), halfWidth: half,
                                maxDensity: maxDensity)
    }
}
