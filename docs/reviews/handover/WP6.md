# ΨLab 28.0 — WP6 (Swift unit tests, R-14, R-23): status and open items

Repository: karoly-kubicsko/PsiLab-macOS. Review: `docs/reviews/2026-12-review-v27.0.md` (read-only).
Times are GMT+1 (Budapest). Status as of 10 December 2026, 10:30.

You continue work package WP6 of the review of ΨLab 27.0, "Swift unit tests" (R-14, R-23). Read this
summary before you change anything.

Rules:
- Change nothing outside WP6.
- Write "Full-CI" in new text.
- Do not edit the review document.
- Use a scientific, professional style.
- Do not merge pull requests: the owner merges them.

## 1. What was corrected

The work came in four pull requests, all merged into `main`:

| PR | Content | Merged |
|----|---------|--------|
| #72 | WP6: XCTest target `PsiLabTests` and R-23 fix | 9 Dec, 01:46 |
| #73 | WP6b: defects D1 and D2 | 9 Dec, 03:28 |
| #74 | UI smoke test: export save panel (after app run 425) | 9 Dec, 06:49 |
| #81 | README: WP6 paragraph in the 28.0 entry | 10 Dec, 10:16 |

### 1.1 R-14: Swift unit tests — successful

**The target.** `app/PsiLabTests` is an XCTest bundle hosted by the app (`@testable import PsiLab`),
defined in `xcode/project.yml`. `app.yml` runs it in two steps:
- `xcodebuild build-for-testing` (Debug);
- `test-without-building`, before the Release build and the UI smoke test.

A failing test fails the job.

**Test classes.** There are 101 tests: 99 from WP6 and WP6b, and 2 added later by WP7
(`testErrorWordingOfTheOneElectronSystems`, `testNuclearAssignment`).

| Class | Tests | Content |
|-------|-------|---------|
| `RequestMatrixTests` | 28 | the `currentInput` request for every molecule × job × method × reference; potential-curve availability; presets send no R |
| `ValidationTests` | 17 | spin, RHF for an open shell, scan, refused Full-CI |
| `DecodingTests` | 16 | backend JSON fixtures |
| `FormattingTests` | 17 | numbers, units and Full-CI labels |
| `MoleculeStoreTests` | 11 | load and save, R-23 |
| `ExactSolutionTests` | 12 | reduced mass, Dirac energies (e.g. Ar¹⁷⁺) |

**Fixtures.** The JSON fixtures in `app/PsiLabTests/Fixtures` are written by the command-line program.
Regenerate them with `bash app/PsiLabTests/Fixtures/regenerate.sh`.

**Evidence that the tests work.**
- Every app run on `main` since then reports "Executed 101 tests, with 0 failures". Examples: run
  48488947377 (10 Dec) and run 48391747722 (9 Dec, WP7 branch). The test step takes 24–32 s.
- The tests caught a regression in WP7. WP7b changed the bohr to CODATA 2018, and in run 48318464565
  (9 Dec) `DecodingTests.testUHFOpenShellUMP2` failed. It found R = 2.28188209000811 bohr against
  the stored 2.2818820915561653 bohr (tolerance 10⁻¹²). WP7 then regenerated the fixtures (commits
  3baf2a5 and cb98e62).

**Problems on the way, all corrected before the merge.**
- **Swift 6 compile error.** The message was "main actor-isolated initializer … nonisolated
  overridden declaration". The fix was `SWIFT_DEFAULT_ACTOR_ISOLATION = nonisolated` for the test
  target and `@MainActor` on every test class and helper (commit f8a775f).
- **Two expected values were wrong:**
  - the O₂ fixture echoes molecule "custom" with R = 2.2818820915561653;
  - the Dirac 1s energy of H needs a tolerance of 10⁻¹¹, not tighter.

  Both were corrected in commit 01f04ed.

### 1.2 R-23: a `Molecules.json` that does not decode — successful

**Defect in 27.0.** A file that did not decode was read as an empty list, and the next save
overwrote it. Every kept molecule was lost.

**Correction.** `MoleculeStore.load(from:now:)` returns `Loaded { molecules, problem, backup }`.
- The file is left as it is.
- A copy is made next to it: `Molecules-unreadable-yyyyMMdd-HHmmss.json`. An existing copy with the
  same bytes is reused.
- The alert "Saved molecules" names the file, the reason and the copy, once per problem
  (`AppModel.reportMoleculeStoreProblem`). An example reason is `missing "title" at [0]`.
- `Molecules.json` is replaced only when a molecule is kept, changed or removed.
- A missing or empty file is still read as an empty list.

**Test first.** Commit 000b195 took the fix out, and in run 48183933657 exactly the four R-23
tests failed. Commit fe837dc restored the fix, and the tests passed.

### 1.3 WP6b: defects D1 and D2, found by the new tests — successful

**Defects in 27.0.** Both reached the backend, which refused them only when its estimate or the
calculation came back:
- **D1:** Run, `run()` and the potential curve did not check `spinProblem`. For example, H₂O as a
  doublet reached the backend.
- **D2:** the app had no check of its own for RHF with an open shell (the Li atom, or O₂ as a
  triplet).

**Correction (commit c18325b).**
- `AppModel.referenceProblem` flags RHF with multiplicity ≠ 1. It is reported only when
  `spinProblem == nil`.
- `AppModel.inputProblem` is `spinProblem ?? referenceProblem`, for general molecules.
- `inputProblem` is checked in four places:
  - `requestRun`;
  - `run()`, which sets `errorMessage`;
  - `requestScan`, which sets `scanMessage`;
  - the disabled state of the Run button.
- The sidebar shows the problem in red under Reference. The Run bar says "Not possible with these
  settings (see Charge, Multiplicity and Reference)."

**Tests.** The D1 and D2 tests ran as `XCTExpectFailure` in #72 and are ordinary tests since #73.
Five tests were added:
- `testRHFForATripletIsFlagged`
- `testValidReferencesAreNotFlagged`
- `testSpinProblemComesBeforeTheReference`
- `testRunItselfRefusesAnInputProblem`
- `testPotentialCurveIsNotStartedWithAnInputProblem`

### 1.4 App run 425: UI smoke test, text export — corrected, cause not proven

**Failure.** App run 425, the merge of #72, failed in shard 2: "exported file
PsiLab-HeH+-STO3G-R1.4632.txt NOT found". It was the only such failure in 28 failed app runs, and
the same file tree passed elsewhere.

**Change in #74** (`xcode/ci/ui_smoke.sh`, `export-text.applescript`). The fixed 3 s wait before
Return was replaced:
- the script waits up to 30 s for the save panel's window;
- it presses Return up to 5 times, 4 s apart, until the panel closes;
- it logs `export: save panel after X s; closed Y s after Return N`;
- if no file is saved, it takes the screenshot `06-export-text-not-saved` and puts the report in the
  failure message.

**Result.**
- No app run since has failed the export. In every run checked, the panel was open after 0.0–0.5 s
  and closed 0.5 s after the first Return: runs 48238936993, 48259256703, 48307021214, 48391747722,
  48488947377 and 48505791618.
- **The cause of run 425 is not proven.** A panel that appears within 0.5 s does not support the
  hypothesis that the 3 s wait was too short. The new log and screenshot are there to diagnose the
  failure if it happens again.

### 1.5 README — successful

#81 added the paragraph "Work package WP6: Swift unit tests (R-14, R-23)" to the 28.0 entry under
*Versions*, between WP5 and WP7. Before the merge, a conflict with #80 (WP4/WP5) was resolved; only
lines were added.

## 2. Unsuccessful or unconfirmed

- **No correction on `main` is known to be wrong.**
- **Unproven:** the cause of the export failure in app run 425 (see 1.4).
- **Interim states, now replaced:**
  - the compile error and the two wrong expected values (corrected before the merge);
  - the `XCTExpectFailure` markers on D1 and D2 (replaced in #73).

## 3. Open items

1. **The UI is not checked end to end.** The unit tests check the model (`AppModel`,
   `MoleculeStore`), not the views. The UI smoke test does not check:
   - the "Saved molecules" alert;
   - the red reference message;
   - the Run-bar line;
   - the disabled Run button.

   `xcode/ci/` contains none of these strings. Possible additions:
   - a smoke step that starts the app with a corrupt `Molecules.json` in its container and checks
     the alert and the backup file;
   - a step that sets RHF with multiplicity 3 and checks that Run is disabled.
2. **Fixture drift.** The fixtures are regenerated by hand (`regenerate.sh`). CI does not check that
   they match the current backend. A backend change is noticed only when a decoding test fails, as
   in WP7 run 48318464565. A CI step could regenerate the fixtures and compare them (`git diff
   --exit-code`, with a tolerance for floating-point digits).
3. **Fixtures from the CLI, not from the C++ tests.** R-14 proposed fixtures "produced by the C++
   tests"; WP6 uses the command-line program. Decide whether that is acceptable, or let `ctest`
   write them.
4. **No coverage figure.** No code-coverage report exists (e.g. `-enableCodeCoverage YES` and
   `xccov`). Whether the R-14 list is fully covered is shown by the test names, not measured.
5. **Isolation of the test target.** The test target builds with `SWIFT_DEFAULT_ACTOR_ISOLATION =
   nonisolated` while the app uses `MainActor`. New test classes and helpers must be `@MainActor`.
   If the app's isolation changes, the test target needs the same review.
6. **App run 425** (see 1.4). If a shard-2 export fails again, read the `export:` line and the
   screenshot `06-export-text-not-saved`. Do not change the script again without that evidence.
7. **Next work package.** WP8 (R-26, R-30: duplicated helpers and the thread-count global) was to
   follow once WP1–WP6 had added tests. The WP6 tests are its safety net.

## 4. How to verify

- **Unit tests.** On a push, `app.yml`, job `build-app`, step "Unit tests (XCTest, PsiLabTests)"
  must report "Executed 101 tests, with 0 failures".
- **UI smoke test.** It runs in four shards plus a check step. In shard 2, the `export:` line must
  read "closed … after Return N".
- **Fixtures.** Run `bash app/PsiLabTests/Fixtures/regenerate.sh`, then `git status`. Changed files
  mean the backend output has changed.
