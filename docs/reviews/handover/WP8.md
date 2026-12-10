# ΨLab 28.0 – WP8 (duplicated helpers, nuclear masses, thread count per job): summary and open items

Repository: karoly-kubicsko/PsiLab-macOS, base `main`.
Reference: [`docs/reviews/2026-12-review-v27.0.md`](../2026-12-review-v27.0.md) (read-only; findings R-26 and R-30;
Section 8, WP8).

**Status.** This note describes `main` at 67ea0a4, the merge of PR #91, 10 December 2026, 23:05. All times are
GMT+1 (Budapest). WP8 was merged as PR #78 (merge commit c8714b1, 10 Dec, 11:11; base 062fe6b).

**Rules that still apply.**
- Maintainer decision R-30: do not split nuclear_motion.cpp, api.cpp, jobs.cpp or the large Swift files; do not move
  functions between existing files, and do not reorganise them. The only structural change permitted is the removal of
  duplicated helpers.
- Any numerical difference caused by a change is a defect of that change.
- Write "Full-CI", never "Full CI".

**Names.** WP9 (PR #83, merged 10 Dec, 18:18) renamed MacQC → PsiLab after WP8. WP8's commits, PR description and CI runs
use the old names. Names in this note are those on `main` now:

| In WP8 (PR #78) | Now |
|------------------|-----|
| `backend/include/macqc/helpers.h`, `constants.h`, `tensor.h` | `backend/include/psilab/…` |
| namespace `macqc` (`macqc::seconds_since`, `macqc::nuclear_mass`) | namespace `psilab` |
| `MACQC_PRINTF_FORMAT` | `PSILAB_PRINTF_FORMAT` |
| C API `macqc_run_job`, `macqc_job_create`, … | `psilab_run_job`, `psilab_job_create`, … |
| library target `macqc`; ctest `macqc_concurrent_jobs_tests` | `psilab_core`; `psilab_concurrent_jobs_tests` |
| `macqc_tests` (`test_macqc.cpp`) | `psilab_core_tests` (`test_psilab_core.cpp`) |

## 1. What WP8 changed

| Commit | Change |
|---|---|
| 44c4884 | One `psilab::seconds_since` (inline, `backend/include/psilab/helpers.h`) replaces 34 identical copies: 20 in the library, `seconds_since_start` in api.cpp, and 13 `static double since` in tests. |
| b0cf6a0 | printf-style helpers: `strprintf` moved unchanged from output.cpp to `helpers.h`/`backend/src/helpers.cpp`. The 7 local `format()`/`fmt()` copies were replaced by `strprintf_cut(buffer_size, fmt, ...)`, which keeps their truncation byte for byte: 1024 B in gradient, hessian, molecular, optimizer, cli/psilab_text and nuclear_motion; 2048 B in scf_stability. This covers 256 call sites (247 at 1024, 9 at 2048; the same count on `main` today). Both functions carry `PSILAB_PRINTF_FORMAT`. `helpers.cpp` is in CMakeLists.txt; xcode/project.yml picks it up through its `../backend/src` glob. |
| 850d56a | The nuclear-mass table of nuclear_motion.cpp moved to `constants.h` as `psilab::nuclear_mass::{kH, kD, k16O, k17O, k18O}`, next to the atomic masses, with a comment saying these are nuclear masses and giving their provenance. The values are bit-identical (hexfloat-checked), including 18O 17.9947710 u. cvrqd.cpp (17.9947714 u) is untouched. |
| a17c907 | R-26: the global `g_threads` / `set_tensor_threads()` in tensor.cpp were removed. The thread count is passed per call: `einsum/einsum_acc/einsum3(int threads, ...)`; `so::Engine` stores `threads_`; `cc_gradient.cpp` has `Ints::threads`. New ctest `psilab_concurrent_jobs_tests`: three CC jobs run concurrently through `psilab_run_job` and are compared with sequential runs. |
| b308cf4 | README: 28.0 WP8 note. |

In total, 41 duplicate definitions were removed. As of 67ea0a4, no copy of these helpers has come back:
- `g_threads` and `set_tensor_threads` appear only in explanatory comments;
- `seconds_since` is defined only in `helpers.h`.

## 2. Verification

**Before the merge (WP8 session, 10 Dec):**
- **Builds:** every commit gave 0 warnings under `-Wall -Wextra` (GCC 13). A full Clang build of a17c907 and the
  ThreadSanitizer builds also gave 0 warnings.
- **ctest per commit:** 35/35 for 44c4884, b0cf6a0 and 850d56a; 36/36 for a17c907. Reference on main: 35/35.
- **ThreadSanitizer** (GCC 13, `-fsanitize=thread`, separate build directories):
  - main: 3 of 3 runs reported the data race on `g_threads` at `tensor.cpp:209` (`set_tensor_threads`, called from
    `so_methods.cpp:652` and `cc_gradient.cpp:907`).
  - After the fix: 0 reports in 3 runs. Concurrent and sequential energies agree to within 4.3 × 10⁻¹⁴ E_h.
- **No number changed:**
  - With `threads=1`, main and branch are bit-identical: all 9 "Terminal version" CLI steps (38 output files), 12
    anchor runs, and the regenerated `examples/outputs/water-radau-small.out` (which is also identical to the stored
    file).
  - All Appendix A.4 values are unchanged: MP2…MP5, CISD, CCSD, CCSD(T), QCISDTQ and Full-CI for H₂O/STO-3G; RHF
    H₂O/cc-pVDZ; the NH₂ and CO₂ frequencies; the H₂¹⁶O Radau levels of WP7.
  - All 16 `reference/pyscf_*_reference.py --check` scripts exit 0 locally (Python 3.12, PySCF 2.15.1,
    geomeTRIC 1.1.1).

**CI:**

| Commit | Run | Result |
|---|---|---|
| a17c907 | backend 48494328901 | success |
| a17c907 | app 48494328961 | success: universal Release build, XCTest, UI smoke 1–4 |
| b308cf4 (PR head) | backend 48500125701 | success: Linux and macOS 36/36 |
| c8714b1 (WP8 merge, `main`) | backend 48522369095 (11:11–12:06) | success: build-and-test, build-and-test-macos, pyscf-reference; rhf-full skipped as on every push |
| c8714b1 (WP8 merge, `main`) | app 48522369147 (11:11–12:27) | success: 101 unit tests (WP6 note), UI smoke 4/4 |

- The pyscf-reference job of b308cf4 and of c8714b1 also ran `backend/tools/cc_diagrams.py --check` and
  `reference/so_brute_force.py --check`, and both passed. The earlier version of this note listed them as "not run";
  they were not run locally, but CI covered them.

**After the merge (other work packages):**
- **WP9 (#83)** is a pure rename, based on c8714b1. Its single-thread comparison against c8714b1 found every number
  identical: the 9 terminal steps, the CLI, water-radau-small, and the 15 app fixtures. That comparison includes the
  WP8 code.
  - Its local ctest: 36/36 on every commit.
  - Its CI (bd14295, runs 48539442623 and 48539442556): success; 18 reference checks, 101 app tests, UI smoke 4/4.
- **`main` after WP9:**
  - Backend run 48647095973 (5894939, the WP9 code plus a document): success in all three jobs.
    `psilab_concurrent_jobs_tests` passed on Linux (1.56 s) and on macOS with Apple clang and Accelerate (1.73 s).
    The macOS job of the WP9 merge e615342 itself (run 48602404736) was cancelled after 15 min in both attempts. The
    same code passed in run 48647095973, so this is not attributable to WP8.
- **WP6 note:** its fixtures, regenerated at f3b1218, are unchanged. So WP8 and WP9 did not change the backend output
  that the app decodes.

## 3. What was unsuccessful, or only partly achieved

None of the WP8 corrections had to be reverted, and no numerical difference was found. The following limits remain:

1. **Multi-threaded results are not bit-reproducible.** This was already true on main before WP8 and is not caused by
   it; WP9 found the same. Runs with several threads differ through scheduling-dependent reductions. The largest
   spread found was in the NO₂ ROMP2 optimisation: 7.6 × 10⁻¹¹ E_h over six runs. The no-number-changed proof
   therefore rests on threads=1 runs. For the multi-threaded runs it only shows that the branch stays inside main's
   own spread.
2. **The new ctest cannot detect the race.** `psilab_concurrent_jobs_tests` is built without sanitizer flags, so it
   checks results, not the race itself; only a ThreadSanitizer build detects it. The race showed up reliably only
   with three overlapping CC jobs (two jobs often gave no report). The values were correct even with the race,
   because the thread count does not affect results.
3. **ThreadSanitizer coverage is narrow.** It ran on Linux/GCC with the portable GEMM only. On macOS (Apple clang,
   Accelerate, which ignores the thread count) the concurrent test passes in CI, but without a sanitizer. Only CC jobs
   (UCCSD energy, CCSD optimisation with Hessian) were run concurrently.
4. **The review's counts were outdated.** It listed 13 `seconds_since` copies and 5 format helpers; 34 and 7 were
   found, and all were handled.
5. **One test-local formatter was missed.** `backend/tests/test_scf_stability.cpp:83`,
   `static std::string fmt(const char* f, double v)`, formats a single double through a 64-byte buffer. It existed at
   062fe6b and was neither removed nor mentioned in WP8 (see open item 3).
6. **The PR footer was rewritten.** On publishing, the PR tool replaced the "🤖 Generated with" line of #78 with
   "_Generated by Claude Code_". The session link is still present.

## 4. Open items

1. **Inline elapsed-time expressions** were not replaced by `seconds_since`, because they are expressions rather than
   helper definitions, and R-30 allowed only the removal of duplicated helpers. Line numbers on `main` 67ea0a4:
   - `backend/src/molecular.cpp:663/684/689`
   - `backend/src/cc_general.cpp:1121`
   - `backend/src/so_methods.cpp:771`
   - `backend/cli/psilab.cpp:372`
   - `backend/tests/test_nuclear_motion.cpp:1054`

   The previous version of this note gave the 062fe6b numbers; WP8 itself shifted them.
2. **Hidden truncation kept on purpose.** `strprintf_cut` reproduces the old behaviour: output lines longer than 1023
   bytes (2047 in scf_stability.cpp) are cut off without notice. Moving to `strprintf` (no limit) needs a maintainer
   decision, plus a check that no current output reaches the limit.
3. **Remaining formatters.**
   - The test-local `fmt(const char*, double)` in `test_scf_stability.cpp:83` (item 5 of Section 3). It could become
     `strprintf_cut(64, f, v)`, or `strprintf` if no formatted value reaches 63 characters. Check that first.
   - The specific `snprintf` formatters (`report.cpp`, `ci.cpp` `human_count`, `so_engine.cpp` `coef_key`,
     `cc_estimate.cpp` and others) are not general printf helpers and were left alone.
4. **Two 18O masses, kept as required:** `nuclear_mass::k18O` = 17.9947710 u in `constants.h`, and 17.9947714 u in
   `cvrqd.cpp:695`. The 4 × 10⁻⁷ u difference is documented but not resolved; this needs a maintainer decision.
5. **Thread safety beyond `g_threads` was not audited.** No other static or global mutable state was checked, and
   other job types (SCF, MP2, nuclear motion, scans) were not run concurrently under ThreadSanitizer.
6. **Thread-dependent calibrations.**
   - The R-19 memory estimates of the nuclear-motion module (WP2 note, open item 4) have not been re-checked since
     WP8 changed how the thread count is passed.
   - The WP3 note (open item 4) asks to re-measure its tolerances after WP7b and WP8, on Linux and macOS.

   WP8 does not change values, but these checks are still open.
7. **Stale source lists.** The hand-written source lists in `app/SETUP.md` (row "Backend sources") and in the README
   (around line 2950) were already incomplete before WP8: they name 34 and 33 of the 53 files in `backend/src`. Neither
   names `helpers.cpp`, and WP9's README/SETUP edits renamed but did not complete them. The app build is unaffected
   because it uses the `project.yml` glob.
8. **Not run:** the manual backend CI job with `full=true` (`rhf-full`, about 1.5 h) has not been run on a commit
   that contains WP8.
9. **CI of the latest `main`.** At 23:05 the backend runs of 2fc873e (48656311260, in progress) and 67ea0a4
   (48657357884, pending) had not finished. The handover merges #84–#91 change only documents, so their result
   should match 5894939.

## 5. Suggested next steps

1. Confirm that the backend run of the latest `main` passes in all three jobs, including build-and-test-macos (cf.
   the cancelled macOS job of e615342).
2. Ask the maintainer to decide:
   - open item 2 (truncation);
   - open item 4 (the two 18O masses);
   - whether items 1 and 3 may be done under R-30. Both are a removal of duplicated code without moving functions.
3. If concurrency matters beyond CC jobs: a ThreadSanitizer audit of the remaining static state, and concurrent runs
   of the other job types (SCF, MP2, nuclear motion, scans).
4. Optionally: a full CI run, `gh workflow run backend.yml --ref main -f full=true`.
