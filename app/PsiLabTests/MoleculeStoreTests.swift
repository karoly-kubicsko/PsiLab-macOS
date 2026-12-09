//
//  MoleculeStoreTests.swift
//  PsiLabTests
//
//  28.0 (review of 27.0, R-14, R-23, WP6, test 2d): the kept molecules on disk (MoleculeStore):
//  a round trip, an empty file, a missing file, and a corrupt or foreign file. R-23: 27.0 returned
//  an empty list for a file that did not decode, and the next save overwrote it, so the molecules
//  were lost. Since 28.0 the file is kept: a copy is made next to it (Molecules-unreadable-<time>.json),
//  the message names the file and the copy, and the file is replaced only when the user keeps or
//  changes a molecule. Every test works in its own temporary folder (never the app's
//  Application Support/ΨLab/Molecules.json).
//

import XCTest
@testable import PsiLab

@MainActor
final class MoleculeStoreTests: XCTestCase {

    /// A new empty folder for one test (removed at the end of the test).
    private func temporaryFolder() throws -> URL {
        let url = FileManager.default.temporaryDirectory
            .appendingPathComponent("PsiLabTests-MoleculeStore-\(UUID().uuidString)", isDirectory: true)
        try FileManager.default.createDirectory(at: url, withIntermediateDirectories: true)
        addTeardownBlock {
            try? FileManager.default.removeItem(at: url)
        }
        return url
    }

    private func files(in folder: URL) throws -> [String] {
        try FileManager.default.contentsOfDirectory(atPath: folder.path).sorted()
    }

    private func sampleMolecules() -> [SavedMolecule] {
        var optimised = TestModels.customWater()
        optimised.title = "H$_2$O"
        optimised.level = "CCSD/aug-cc-pCVTZ"
        optimised.energy = -76.3412345678
        optimised.transitionState = false
        optimised.warnings = ["a note of the file"]
        optimised.structureLabel = "optimisation step 2 of 5"
        optimised.fileTag = "step2"
        var cation = TestModels.customWater(charge: 1, multiplicity: 2)
        cation.title = "water cation"
        cation.added = Date(timeIntervalSince1970: 1_796_000_100)
        return [optimised, cation]
    }

    // MARK: Round trip, empty and missing files

    func testRoundTrip() throws {
        let url = try temporaryFolder().appendingPathComponent("Molecules.json")
        let molecules = sampleMolecules()
        XCTAssertNil(MoleculeStore.save(molecules, to: url))
        let loaded = MoleculeStore.load(from: url)
        XCTAssertNil(loaded.problem)
        XCTAssertNil(loaded.backup)
        XCTAssertEqual(loaded.molecules, molecules, "every field survives save and load")
        XCTAssertEqual(loaded.molecules.map(\.formula), ["H2O", "H2O+"])
    }

    func testSaveCreatesTheFolder() throws {
        let url = try temporaryFolder().appendingPathComponent("ΨLab", isDirectory: true)
            .appendingPathComponent("Molecules.json")
        XCTAssertNil(MoleculeStore.save(sampleMolecules(), to: url))
        XCTAssertEqual(MoleculeStore.load(from: url).molecules.count, 2)
    }

    func testMissingFileIsAnEmptyList() throws {
        let folder = try temporaryFolder()
        let loaded = MoleculeStore.load(from: folder.appendingPathComponent("Molecules.json"))
        XCTAssertEqual(loaded.molecules, [])
        XCTAssertNil(loaded.problem, "no file: no molecules kept yet, nothing to report")
        XCTAssertNil(loaded.backup)
        XCTAssertEqual(try files(in: folder), [], "nothing is written")
    }

    func testEmptyFileIsAnEmptyList() throws {
        let folder = try temporaryFolder()
        let url = folder.appendingPathComponent("Molecules.json")
        try Data().write(to: url)
        let loaded = MoleculeStore.load(from: url)
        XCTAssertEqual(loaded.molecules, [])
        XCTAssertNil(loaded.problem, "an empty file holds no molecules that could be lost")
        XCTAssertNil(loaded.backup)
        XCTAssertEqual(try files(in: folder), ["Molecules.json"])
    }

    func testEmptyListRoundTrip() throws {
        let url = try temporaryFolder().appendingPathComponent("Molecules.json")
        XCTAssertNil(MoleculeStore.save([], to: url))
        let loaded = MoleculeStore.load(from: url)
        XCTAssertEqual(loaded.molecules, [])
        XCTAssertNil(loaded.problem)
    }

    // MARK: R-23: a file that does not decode

    /// A corrupt file (cut off in the middle, as after a crash or a full disk).
    func testCorruptFileIsKeptWithABackupAndReported() throws {
        let folder = try temporaryFolder()
        let url = folder.appendingPathComponent("Molecules.json")
        XCTAssertNil(MoleculeStore.save(sampleMolecules(), to: url))
        let whole = try Data(contentsOf: url)
        let corrupt = whole.prefix(whole.count / 2)
        try corrupt.write(to: url)

        let loaded = MoleculeStore.load(from: url)
        XCTAssertEqual(loaded.molecules, [], "the molecules cannot be read")
        assertKeptAndReported(loaded, url: url, original: Data(corrupt), folder: folder)
    }

    /// A foreign file: valid JSON, but not a list of molecules.
    func testForeignFileIsKeptWithABackupAndReported() throws {
        let folder = try temporaryFolder()
        let url = folder.appendingPathComponent("Molecules.json")
        let foreign = Data(#"{"name": "not a molecule list", "version": 3}"#.utf8)
        try foreign.write(to: url)

        let loaded = MoleculeStore.load(from: url)
        XCTAssertEqual(loaded.molecules, [])
        assertKeptAndReported(loaded, url: url, original: foreign, folder: folder)
    }

    /// A list written by a newer or older version with a field of the wrong type.
    func testWrongFieldTypeIsKeptWithABackupAndReported() throws {
        let folder = try temporaryFolder()
        let url = folder.appendingPathComponent("Molecules.json")
        XCTAssertNil(MoleculeStore.save(sampleMolecules(), to: url))
        let text = try String(contentsOf: url, encoding: .utf8)
            .replacingOccurrences(of: "\"charge\" : 1", with: "\"charge\" : \"+1\"")
        let changed = Data(text.utf8)
        try changed.write(to: url)

        let loaded = MoleculeStore.load(from: url)
        assertKeptAndReported(loaded, url: url, original: changed, folder: folder)
    }

    /// The file is not overwritten until the user saves; that save leaves the backup in place.
    func testNothingIsOverwrittenUntilTheUserSaves() throws {
        let folder = try temporaryFolder()
        let url = folder.appendingPathComponent("Molecules.json")
        let foreign = Data("[{\"title\": 42}]".utf8)
        try foreign.write(to: url)

        let first = MoleculeStore.load(from: url)
        let backup = try XCTUnwrap(first.backup, "a backup must be made (R-23)")
        // a second window, or the next launch, reads the same file: the same backup, no second copy
        let second = MoleculeStore.load(from: url)
        XCTAssertEqual(second.backup?.standardizedFileURL, backup.standardizedFileURL)
        XCTAssertEqual(try files(in: folder).count, 2, "Molecules.json and one backup")
        XCTAssertEqual(try Data(contentsOf: url), foreign, "loading never writes Molecules.json")

        // the user keeps a molecule: the list is saved, the backup stays
        XCTAssertNil(MoleculeStore.save([TestModels.customWater()], to: url))
        XCTAssertEqual(MoleculeStore.load(from: url).molecules.count, 1)
        XCTAssertEqual(try Data(contentsOf: backup), foreign, "the old file survives in its backup")
    }

    private func assertKeptAndReported(_ loaded: MoleculeStore.Loaded, url: URL, original: Data, folder: URL,
                                       file: StaticString = #filePath, line: UInt = #line) {
        // the file itself is unchanged
        XCTAssertEqual(try? Data(contentsOf: url), original, "Molecules.json must not be changed by loading", file: file, line: line)
        // a backup next to it with the same bytes
        guard let backup = loaded.backup else {
            XCTFail("R-23: no backup of the unreadable Molecules.json was made", file: file, line: line)
            return
        }
        XCTAssertEqual(backup.deletingLastPathComponent().standardizedFileURL, folder.standardizedFileURL,
                       "the backup lies next to the file", file: file, line: line)
        XCTAssertTrue(backup.lastPathComponent.hasPrefix("Molecules-unreadable-"), backup.lastPathComponent, file: file, line: line)
        XCTAssertEqual(backup.pathExtension, "json", file: file, line: line)
        XCTAssertEqual(try? Data(contentsOf: backup), original, "the backup holds the original bytes", file: file, line: line)
        // the message names the file and the backup
        guard let problem = loaded.problem else {
            XCTFail("R-23: the unreadable Molecules.json is not reported", file: file, line: line)
            return
        }
        XCTAssertTrue(problem.contains(url.path), "the message names the file: \(problem)", file: file, line: line)
        XCTAssertTrue(problem.contains(backup.path), "the message names the backup: \(problem)", file: file, line: line)
    }

    // MARK: The app model

    /// R-23 in the app: a model that read an unreadable file shows the problem (once); it saves
    /// nothing by itself.
    func testModelReportsTheProblem() throws {
        let folder = try temporaryFolder()
        let url = folder.appendingPathComponent("Molecules.json")
        try Data("not JSON".utf8).write(to: url)
        let loaded = MoleculeStore.load(from: url)
        let m = TestModels.fresh()
        m.reportMoleculeStoreProblem(loaded)
        XCTAssertTrue(m.showMoleculeStoreProblem)
        XCTAssertEqual(m.moleculeStoreProblem, loaded.problem)
        XCTAssertEqual(try Data(contentsOf: url), Data("not JSON".utf8))
        // a second window reading the same file is not shown the same alert again
        let other = TestModels.fresh()
        other.reportMoleculeStoreProblem(MoleculeStore.load(from: url))
        XCTAssertFalse(other.showMoleculeStoreProblem)
    }

    func testModelReportsNothingForAReadableFile() {
        let m = TestModels.fresh()
        m.reportMoleculeStoreProblem(MoleculeStore.Loaded())
        XCTAssertFalse(m.showMoleculeStoreProblem)
        XCTAssertNil(m.moleculeStoreProblem)
    }

}
