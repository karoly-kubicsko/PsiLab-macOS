//
//  CustomMolecules.swift
//  PsiLab
//
//  ΨLab 9.0: custom molecules. A structure file (.xyz in Å, the comment line is the name, which may
//  contain LaTeX; or a Gaussian input .gjf/.com with charge and multiplicity) is read by the
//  backend (psilab_parse_structure) and kept by the app: the molecule menu lists every kept
//  molecule by its name, like H₂ or H₂O. An optimised geometry can be kept as well; it carries its
//  level (method/basis set, e.g. CCSD/aug-cc-pCVTZ) and its energy. The list is stored as JSON in
//  the app's Application Support folder (Molecules.json).
//

import Foundation

/// An atom of a custom molecule; coordinates in Å, as in the structure file.
nonisolated struct CustomAtom: Codable, Sendable, Equatable, Hashable {
    var symbol: String
    var Z: Int
    var x: Double
    var y: Double
    var z: Double

    /// The atom of a backend result (coordinates in bohr).
    init(_ atom: PsiLabAtom) {
        symbol = atom.symbol
        Z = atom.Z
        let p = (0..<3).map { $0 < atom.position.count ? atom.position[$0] * Units.bohrToAngstrom : 0 }
        x = p[0]
        y = p[1]
        z = p[2]
    }

    init(symbol: String, Z: Int, x: Double, y: Double, z: Double) {
        self.symbol = symbol
        self.Z = Z
        self.x = x
        self.y = y
        self.z = z
    }
}

/// A custom molecule kept by the app.
nonisolated struct SavedMolecule: Codable, Sendable, Equatable, Identifiable, Hashable {
    var id: UUID = UUID()
    /// The name: the comment line of the .xyz file or the title of the Gaussian input (LaTeX).
    var title: String
    var atoms: [CustomAtom]          // Å
    var charge: Int = 0
    var multiplicity: Int = 1
    /// Where the coordinates come from: the file name, or the calculation that optimised them.
    var source: String
    /// nil: the coordinates of the file; else the level of the optimisation, e.g. "CCSD/aug-cc-pCVTZ".
    var level: String? = nil
    var transitionState = false
    var energy: Double? = nil        // E_h at the optimised geometry
    var added = Date()
    var warnings: [String] = []
    /// 17.0: a structure along an optimisation or a relaxed scan ("optimisation step 2 of 5",
    /// "relaxed scan point 3 of 13, D(H3-O1-O2-H4) = 30.00 deg"; ASCII); nil for an input or the
    /// final geometry.
    var structureLabel: String? = nil
    /// 17.0: the end of the suggested file name of such a structure ("step2", "point03").
    var fileTag: String? = nil

    /// A level or tag as part of a file name: "Full-CI/aug-cc-pCVQZ" -> "Full-CI-aug-cc-pCVQZ".
    static func fileNamePart(_ text: String) -> String {
        text.replacingOccurrences(of: "/", with: "-").replacingOccurrences(of: " ", with: "")
            .replacingOccurrences(of: ",", with: "")
    }

    /// The suggested file name without extension: formula, level and (17.0) the step or point.
    var fileStem: String {
        var stem = formula.replacingOccurrences(of: " ", with: "")
        if let level { stem += "-" + SavedMolecule.fileNamePart(level) }
        if let fileTag { stem += "-" + SavedMolecule.fileNamePart(fileTag) }
        return stem
    }

    var electrons: Int { atoms.reduce(0) { $0 + $1.Z } - charge }

    /// Molecular formula in Hill order: "CO2", "CH4", "H2O" (with the charge: "NH4+", "SO4 2-").
    var formula: String {
        var counts: [(String, Int)] = []
        for a in atoms {
            if let k = counts.firstIndex(where: { $0.0 == a.symbol }) {
                counts[k].1 += 1
            } else {
                counts.append((a.symbol, 1))
            }
        }
        let carbon = counts.contains { $0.0 == "C" }
        func rank(_ s: String) -> Int { carbon ? (s == "C" ? 0 : (s == "H" ? 1 : 2)) : 2 }
        counts.sort { rank($0.0) != rank($1.0) ? rank($0.0) < rank($1.0) : $0.0 < $1.0 }
        var f = counts.map { $0.0 + ($0.1 > 1 ? "\($0.1)" : "") }.joined()
        if charge == 1 { f += "+" } else if charge == -1 { f += "-" } else if charge != 0 {
            f += " \(abs(charge))" + (charge > 0 ? "+" : "-")
        }
        return f
    }

    /// The name as LaTeX source (the formula with subscripts when the file gave no name).
    var nameSource: String {
        let t = title.trimmingCharacters(in: .whitespaces)
        if !t.isEmpty { return t }
        var s = ""
        var digits = ""
        for c in formula {
            if c.isNumber {
                digits.append(c)
            } else {
                if !digits.isEmpty { s += "$_{\(digits)}$"; digits = "" }
                s.append(c)
            }
        }
        if !digits.isEmpty { s += "$_{\(digits)}$" }
        return s
    }

    /// The level as shown: "CCSD/aug-cc-pCVTZ" or "TS · CCSD/aug-cc-pCVTZ".
    var levelText: String? {
        level.map { (transitionState ? "TS · " : "") + $0 }
    }

    /// Plain text for menus: "CO₂", "CO₂ · CCSD/aug-cc-pCVTZ".
    var menuTitle: String {
        LaTeX.plain(nameSource) + (levelText.map { " · " + $0 } ?? "")
    }

    /// Labels with numbers: "C1", "O2", …
    var atomLabels: [String] {
        atoms.enumerated().map { "\($0.element.symbol)\($0.offset + 1)" }
    }

    /// The molecule as an XYZ file (Å); the comment line is the name, followed by the level and
    /// the energy of an optimised geometry.
    func xyzText() -> String {
        var comment = title
        if let label = structureLabel, let l = level {
            // 17.0: "H$_2$ (optimisation step 2 of 3 at Full-CI/aug-cc-pCVQZ, E = … E_h)"
            comment += (comment.isEmpty ? "" : " ") + "(" + label + " at " + l
            if let e = energy { comment += String(format: ", E = %.10f E_h", e) }
            comment += ")"
        } else if let l = levelText {
            comment += (comment.isEmpty ? "" : " ") + "(optimised " + l
            if let e = energy { comment += String(format: ", E = %.10f E_h", e) }
            comment += ")"
        }
        var lines = ["\(atoms.count)", comment]
        for a in atoms {
            let symbol = a.symbol.padding(toLength: max(2, a.symbol.count), withPad: " ", startingAt: 0)
            lines.append(symbol + String(format: " %16.10f %16.10f %16.10f", a.x, a.y, a.z))
        }
        return lines.joined(separator: "\n") + "\n"
    }

    /// Same molecule and geometry (for not keeping a file twice).
    func sameStructure(as other: SavedMolecule) -> Bool {
        guard title == other.title, charge == other.charge, level == other.level,
              atoms.count == other.atoms.count else { return false }
        for (a, b) in zip(atoms, other.atoms) {
            if a.Z != b.Z || abs(a.x - b.x) > 1e-8 || abs(a.y - b.y) > 1e-8 || abs(a.z - b.z) > 1e-8 { return false }
        }
        return true
    }
}

/// The structure file as read by the backend.
nonisolated struct ParsedStructure: Decodable, Sendable {
    var error: String?
    var format: String?
    var title: String?
    var charge: Int?
    var multiplicity: Int?
    var hasCharge: Bool?
    var warnings: [String]
    var atoms: [CustomAtom]
}

/// The kept molecules on disk (Application Support/ΨLab/Molecules.json).
nonisolated enum MoleculeStore {
    static var fileURL: URL? {
        guard let base = FileManager.default.urls(for: .applicationSupportDirectory, in: .userDomainMask).first else {
            return nil
        }
        return base.appendingPathComponent("ΨLab", isDirectory: true).appendingPathComponent("Molecules.json")
    }

    /// 28.0 (review of 27.0, R-23): the list read from the file, and why the file could not be read.
    nonisolated struct Loaded: Sendable {
        var molecules: [SavedMolecule] = []
        /// nil, or the message for the user (the file, why it could not be read, its backup)
        var problem: String? = nil
        /// the copy of an unreadable file next to it, nil if none was made
        var backup: URL? = nil
    }

    /// Reads the list (28.0: from `url`, Molecules.json by default).
    ///
    /// 28.0 (review of 27.0, R-23): 27.0 returned an empty list for a file that did not decode, and
    /// the next save (keeping or removing a molecule) overwrote it, so every kept molecule was lost.
    /// Now a missing or empty file is an empty list, as before; a file that does not decode is left
    /// as it is, copied next to it (Molecules-unreadable-<yyyyMMdd-HHmmss>.json, or the copy of an
    /// earlier launch with the same bytes), and `problem` names the file and the copy. Loading never
    /// writes Molecules.json; it is replaced only when the user keeps, changes or removes a molecule.
    static func load(from url: URL? = fileURL, now: Date = Date()) -> Loaded {
        guard let url, FileManager.default.fileExists(atPath: url.path) else { return Loaded() }
        let data: Data
        do {
            data = try Data(contentsOf: url)
        } catch {
            return Loaded(problem: "The kept molecules in \(url.path) could not be read: \(error.localizedDescription) "
                          + "The file is left as it is; it is replaced only when a molecule is kept, changed or removed.")
        }
        // an empty file (or only white space) holds no molecules that could be lost
        if data.allSatisfy({ [0x20, 0x09, 0x0A, 0x0D].contains($0) }) { return Loaded() }
        let decoder = JSONDecoder()
        decoder.dateDecodingStrategy = .iso8601
        do {
            return Loaded(molecules: try decoder.decode([SavedMolecule].self, from: data))
        } catch {
            let reason = decodingReason(error)
            let keep = "Molecules.json is replaced only when a molecule is kept, changed or removed."
            do {
                let backup = try backUp(data, of: url, now: now)
                return Loaded(problem: "The kept molecules in \(url.path) could not be read (\(reason)). "
                              + "The file was copied to \(backup.path); the molecule menu starts empty. \(keep)",
                              backup: backup)
            } catch {
                return Loaded(problem: "The kept molecules in \(url.path) could not be read (\(reason)), "
                              + "and no copy could be made next to it (\(error.localizedDescription)). \(keep)")
            }
        }
    }

    /// A short reason for a decoding error (the JSON path and what was wrong).
    private static func decodingReason(_ error: Error) -> String {
        func path(_ c: DecodingError.Context) -> String {
            let p = c.codingPath.map { key -> String in
                if let i = key.intValue { return "[\(i)]" }
                return "." + key.stringValue
            }.joined()
            return p.isEmpty ? "" : " at \(p)"
        }
        switch error {
        case DecodingError.dataCorrupted(let c): return "invalid data\(path(c))"
        case DecodingError.keyNotFound(let key, let c): return "missing \"\(key.stringValue)\"\(path(c))"
        case DecodingError.typeMismatch(_, let c): return "a value of the wrong type\(path(c))"
        case DecodingError.valueNotFound(_, let c): return "a missing value\(path(c))"
        default: return error.localizedDescription
        }
    }

    /// Copies an unreadable file next to it, without overwriting anything; an earlier copy with the
    /// same bytes is used again (a second window or the next launch reads the same file).
    private static func backUp(_ data: Data, of url: URL, now: Date) throws -> URL {
        let folder = url.deletingLastPathComponent()
        let stem = url.deletingPathExtension().lastPathComponent + "-unreadable-"
        let names = (try? FileManager.default.contentsOfDirectory(atPath: folder.path)) ?? []
        for name in names.sorted() where name.hasPrefix(stem) && name.hasSuffix(".json") {
            let earlier = folder.appendingPathComponent(name)
            if let bytes = try? Data(contentsOf: earlier), bytes == data { return earlier }
        }
        let formatter = DateFormatter()
        formatter.locale = Locale(identifier: "en_US_POSIX")
        formatter.timeZone = TimeZone.current
        formatter.dateFormat = "yyyyMMdd-HHmmss"
        let time = formatter.string(from: now)
        var n = 1
        while true {
            let name = stem + time + (n == 1 ? "" : "-\(n)") + ".json"
            let backup = folder.appendingPathComponent(name)
            if !FileManager.default.fileExists(atPath: backup.path) {
                try data.write(to: backup, options: .withoutOverwriting)
                return backup
            }
            n += 1
        }
    }

    /// Writes the list (28.0: to `url`, Molecules.json by default); returns an error message or nil.
    @discardableResult
    static func save(_ molecules: [SavedMolecule], to url: URL? = fileURL) -> String? {
        guard let url else { return "The Application Support folder is not available." }
        do {
            try FileManager.default.createDirectory(at: url.deletingLastPathComponent(), withIntermediateDirectories: true)
            let encoder = JSONEncoder()
            encoder.dateEncodingStrategy = .iso8601
            encoder.outputFormatting = [.prettyPrinted, .sortedKeys]
            try encoder.encode(molecules).write(to: url, options: .atomic)
            return nil
        } catch {
            return error.localizedDescription
        }
    }
}
