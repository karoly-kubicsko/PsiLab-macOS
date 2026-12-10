# ΨLab 28.0 — WP6 (Swift unit tests, R-14, R-23): status and open items

Repository: karoly-kubicsko/PsiLab-macOS, base `main`.
Reference: [`docs/reviews/2026-12-review-v27.0.md`](../2026-12-review-v27.0.md) (read-only; findings
R-14 and R-23; Section 8, WP6).

**Status.** This note describes `main` at f3b1218: the merge of PR #89, 10 December 2026, 22:44.
All times are GMT+1 (Budapest).

**File and type names.** Names below are those on `main` after WP9 (PR #83, merged 10 Dec, 18:18;
MacQC → PsiLab). WP6 was merged before that rename, so its commits and runs before 10 Dec, 18:18
use the old names:

| Before WP9 | Now |
|------------|-----|
| `app/MacQC/` | `app/PsiLab/` |
| `build/macqc` (target `macqc_cli`) | `build/psilab-json` (target `psilab_json_cli`) |
| `build/libmacqc.a` | `build/libpsilab_core.a` |
| `MacQCOutput`, `MacQCEngine`, … | `PsiLabOutput`, `PsiLabEngine`, … |

You continue work package WP6 of the review of ΨLab 27.0, "Swift unit tests" (R-14, R-23). It is
implemented and merged. This note records what was corrected, which corrections worked and which
are unconfirmed, what other work packages changed afterwards, and what is still open.

Rules:
- Change nothing outside WP6.
- Write "Full-CI" in new text, never "Full CI".
- Do not edit the review document.
- Use a scientific, professional style.
- Use only REST `gh api`.
- Do not merge pull requests: the owner merges them.

## 1. What was corrected

| PR | Content | Merged |
|----|---------|--------|
| #72 | WP6: XCTest target `PsiLabTests` and R-23 fix | 9 Dec, 01:46 |
| #73 | WP6b: defects D1 and D2 | 9 Dec, 03:28 |
| #74 | UI smoke test: export save panel (after app run 425) | 9 Dec, 06:49 |
| #81 | README: WP6 paragraph in the 28.0 entry | 10 Dec, 10:16 |
| #90 | this handover note | open |

### 1.1 R-14: Swift unit tests — successful

**The target.** `app/PsiLabTests` is an XCTest bundle hosted by the app (`@testable import PsiLab`),
defined in `xcode/project.yml`. `.github/workflows/app.yml`, job `build-app`, runs it in two steps:
- `xcodebuild build-for-testing` (Debug);
- "Unit tests (XCTest, PsiLabTests)" (`test-without-building`, step limit 15 min), before the
  Release build and the UI smoke test.

A failing test fails the job. WP6 raised the job limit from 280 to 325 min, so that the unit tests
fit beside the build and the four UI smoke shards. WP4's handover records the same.

**Test classes.** There are 101 tests: 99 from WP6 and WP6b, and 2 added by WP7b
(`testErrorWordingOfTheOneElectronSystems`, `testNuclearAssignment`).

| Class | Tests | Content |
|-------|-------|---------|
| `RequestMatrixTests` | 28 | the `currentInput` request for every molecule × job × method × reference; potential-curve availability; presets send no R |
| `ValidationTests` | 17 | spin, RHF for an open shell, scan, refused Full-CI |
| `DecodingTests` | 16 | backend JSON fixtures |
| `FormattingTests` | 17 | numbers, units and Full-CI labels |
| `MoleculeStoreTests` | 11 | load and save, R-23 |
| `ExactSolutionTests` | 12 | reduced mass, Dirac energies (e.g. Ar¹⁷⁺) |

**Fixtures.** The 15 JSON fixtures in `app/PsiLabTests/Fixtures` are written by
`bash app/PsiLabTests/Fixtures/regenerate.sh`. The script builds what it needs in `build/`:
`build/psilab-json` (electronic structure, errors, estimates), `build/psilab` (nuclear motion) and a
small helper linked against `build/libpsilab_core.a` (H₂⁺, the internal-error fallback).

**Evidence that the tests work.**
- Every app run of the `build-app` job since WP6 reports "Executed 101 tests, with 0 failures".
  The step takes 24–32 s. Runs on `main`:

  | Run | Merge | Started |
  |-----|-------|---------|
  | 48488947377 | WP7b, #77 | 10 Dec, 07:38 |
  | 48522369147 | WP8, #78 | 10 Dec, 11:11 |
  | 48602404628 | WP9, #83 | 10 Dec, 18:19 |

- The tests caught a regression in WP7b. WP7b changed the bohr to CODATA 2018, and in run
  48318464565 (9 Dec) `DecodingTests.testUHFOpenShellUMP2` failed. It found R = 2.28188209000811
  bohr against the stored 2.2818820915561653 bohr (tolerance 10⁻¹²). WP7b then regenerated the
  fixtures (commit 3baf2a5) and updated the expected R (commit cb98e62).

**Problems on the way, all corrected before the merge.**
- **Swift 6 compile error.** The message was "main actor-isolated initializer … nonisolated
  overridden declaration". The fix was `SWIFT_DEFAULT_ACTOR_ISOLATION: nonisolated` for the test
  target (the app keeps `MainActor`) and `@MainActor` on every test class and helper (commit f8a775f).
- **Two expected values were wrong:**
  - the O₂ fixture echoes molecule "custom" with the R that was sent;
  - the Dirac 1s energy of H needs a tolerance of 10⁻¹¹.

  Both were corrected in commit 01f04ed.

### 1.2 R-23: a `Molecules.json` that does not decode — successful

**Defect in 27.0.** A file that did not decode was read as an empty list, and the next save
overwrote it. Every kept molecule was lost.

**Correction** (`app/PsiLab/CustomMolecules.swift`). `MoleculeStore.load(from:now:)` returns
`Loaded { molecules, problem, backup }`.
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

**Correction** (commit c18325b; `app/PsiLab/AppModel.swift`, `app/PsiLab/SidebarView.swift`).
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

The test step of `app.yml` still lists any `XCTExpectFailure` lines in its log. None remain.

### 1.4 App run 425: UI smoke test, text export — corrected, cause not proven

**Failure.** App run 425, the merge of #72, failed in shard 2: "exported file
PsiLab-HeH+-STO3G-R1.4632.txt NOT found". It was the only such failure in 28 failed app runs, and
the same file tree passed elsewhere. WP5's runner-retry workflow correctly did not re-run it: it was
an assertion failure, not a missing runner.

**Change in #74** (`xcode/ci/ui_smoke.sh`, `export-text.applescript`). The fixed 3 s wait before
Return was replaced:
- the script waits up to 30 s for the save panel's window;
- it presses Return up to 5 times, 4 s apart, until the panel closes;
- it logs `export: save panel after X s; closed Y s after Return N`;
- if no file is saved, it takes the screenshot `06-export-text-not-saved` and puts the report in the
  failure message.

**Result.**
- No app run since has failed the export. In every run checked, the panel was open after 0.0–0.5 s
  and closed 0.5 s after the first Return. Runs checked:
  - 9 Dec: 48238936993, 48259256703, 48307021214, 48391747722;
  - 10 Dec: 48488947377, 48505791618, 48505834156, 48506598637, 48522369147, 48539442556,
    48602404628.
- **The cause of run 425 is not proven.** A panel that appears within 0.5 s does not support the
  hypothesis that the 3 s wait was too short. The new log and screenshot are there to diagnose the
  failure if it happens again.

### 1.5 README — successful

#81 added the paragraph "Work package WP6: Swift unit tests (R-14, R-23)" to the 28.0 entry under
*Versions*, between WP5 and WP7. Before the merge, a conflict with #80 (WP4/WP5) was resolved; only
lines were added. WP9 later changed the fixture note in *Continuous integration*, **Unit tests**, to
"builds `psilab-json` if needed".

## 2. Changes by other work packages after WP6

| Work package | PR | Merged | Effect on WP6 |
|--------------|----|--------|---------------|
| WP7a: Full-CI terminology (R-28) | #76 | 9 Dec, 13:57 | The app now shows and exports the backend's texts as written. `FormattingTests`, `ValidationTests` and `TestSupport` adjusted to the new spelling; still 99 tests. |
| WP7b: CODATA 2018, masses, nuclear-level assignments (R-18, R-20, R-29, R-33, R-34) | #77 | 10 Dec, 07:38 | Fixtures regenerated with the CODATA 2018 bohr (3baf2a5); the O₂ fixture's R updated in `DecodingTests` (cb98e62); 2 tests added, giving 101. The WP6 tests caught the R change first (see 1.1). |
| WP8: shared helpers, thread count per job (R-26, R-30) | #78 | 10 Dec, 11:11 | Backend, its test programs and the README only; no change to `app/`, `xcode/` or `.github/`. The 101 tests pass (run 48522369147). WP8 was to rely on the WP6 tests as a safety net; that is now done. |
| WP9: MacQC → PsiLab (pure rename) | #83 | 10 Dec, 18:18 | Type names in five test files, `regenerate.sh`, `xcode/project.yml` and `xcode/ci/ui_smoke.sh` renamed; no test changed its logic. The 101 tests pass (run 48602404628). |
| README notes (WP4, WP5; WP1 heading) | #79, #80, #82 | 10 Dec, 09:56–10:22 | README text only. |
| Handover notes WP1–WP5, SCF stability | #84–#89 | 10 Dec, 22:04–22:44 | Documents only. WP4's note records that WP6 raised the app job limit to 325 min; WP5's note records that run 425 was correctly not re-run. |

**Fixtures after WP7–WP9: checked, unchanged.** On 10 Dec, 22:48, `regenerate.sh` was run on
Linux (Release build) at f3b1218. It built `psilab-json`, `psilab` and the helper under their WP9
names and rewrote all 15 fixtures. Compared field by field with the committed fixtures, no number,
key or label differs. The only differences are:
- the timings (`seconds`, `integralSeconds`, `scfSeconds`, and the times printed in `output` and
  `report`);
- the date in `Started` and in `archive.written`.

So WP8 and WP9 did not change the backend output that the app decodes, and the fixtures committed
by WP7b are current. The regenerated files were not committed.

Note: the fixtures record `"program": "ΨLab 27.0"`, because `kProgramVersion` in
`backend/include/psilab/jobs.h` is still "27.0". When the version is set to 28.0 (WP5, the release
steps), the fixtures change in that string only. No test reads it.

## 3. Unsuccessful or unconfirmed

- **No correction on `main` is known to be wrong.**
- **Unproven:** the cause of the export failure in app run 425 (see 1.4).
- **Interim states, now replaced:**
  - the compile error and the two wrong expected values (corrected before the merge);
  - the `XCTExpectFailure` markers on D1 and D2 (replaced in #73).

## 4. Open items

1. **The UI is not checked end to end.** The unit tests check the model (`AppModel`,
   `MoleculeStore`), not the views. The UI smoke test does not check:
   - the "Saved molecules" alert;
   - the red reference message;
   - the Run-bar line;
   - the disabled Run button.

   `xcode/ci/` still contains none of these strings. Possible additions:
   - a smoke step that starts the app with a corrupt `Molecules.json` in its container and checks
     the alert and the backup file;
   - a step that sets RHF with multiplicity 3 and checks that Run is disabled.
2. **Fixture drift.** The fixtures are regenerated by hand (`regenerate.sh`). CI does not check that
   they match the current backend. WP7b showed the risk: a backend change was noticed only because a
   decoding test failed (run 48318464565). A CI step could regenerate the fixtures and compare
   them, with a tolerance for floating-point digits and ignoring the `seconds` fields (see
   section 2).
3. **Fixtures from the CLI, not from the C++ tests.** R-14 proposed fixtures "produced by the C++
   tests"; WP6 uses the command-line programs. Decide whether that is acceptable, or let `ctest`
   write them.
4. **No coverage figure.** No code-coverage report exists (e.g. `-enableCodeCoverage YES` and
   `xccov`). Whether the R-14 list is fully covered is shown by the test names, not measured.
5. **Isolation of the test target.** The test target builds with `SWIFT_DEFAULT_ACTOR_ISOLATION:
   nonisolated` while the app uses `MainActor`. New test classes and helpers must be `@MainActor`.
   If the app's isolation changes, the test target needs the same review.
6. **App run 425** (see 1.4). If a shard-2 export fails again, read the `export:` line and the
   screenshot `06-export-text-not-saved`. Do not change the script again without that evidence.

The former item 7, "WP8 relies on the WP6 tests", is done: WP8 was merged on 10 Dec, 11:11, with
all 101 tests passing.

## 5. How to verify

- **Unit tests.** On a push, `app.yml`, job `build-app`, step "Unit tests (XCTest, PsiLabTests)"
  must report "Executed 101 tests, with 0 failures".
- **UI smoke test.** It runs in four shards plus a check step. In shard 2, the `export:` line must
  read "closed … after Return N".
- **Fixtures.** Run `bash app/PsiLabTests/Fixtures/regenerate.sh` (this also works on Linux), then
  `git status`. Changed files mean the backend output has changed. Compare the numbers, not the
  `seconds` fields, which differ from run to run.
