# ΨLab 28.0 – WP8 handover (status 2026-12-10, 11:16 CET)

You are continuing work on the repository karoly-kubicsko/PsiLab-macOS after work package **WP8** of the 28.0 review (docs/reviews/2026-12-review-v27.0.md, findings **R-26** and **R-30**). WP8 was merged into main as PR #78 (merge commit **c8714b1**, 2026-12-10 11:11 CET; base was 062fe6b). Read this summary before touching the same code. Maintainer decision R-30 still applies: do not split nuclear_motion.cpp, api.cpp, jobs.cpp or the large Swift files, do not move functions between existing files, and do not reorganise them; the only structural change permitted is the removal of duplicated helpers. Any numerical difference caused by a change is a defect of that change. Write "Full-CI", never "Full CI". Give times in CET (Budapest).

## 1. What WP8 changed

| Commit | Change |
|---|---|
| 44c4884 | One `macqc::seconds_since` (inline, `backend/include/macqc/helpers.h`) replaces 34 identical copies: 20 in the library, `seconds_since_start` in api.cpp, 13 `static double since` in tests. |
| b0cf6a0 | printf-style helpers: `strprintf` moved unchanged from output.cpp to `helpers.h`/`backend/src/helpers.cpp`; the 7 local `format()`/`fmt()` copies (gradient, hessian, molecular, optimizer, cli/psilab_text, nuclear_motion: 1024 B; scf_stability: 2048 B) replaced by `strprintf_cut(buffer_size, fmt, ...)`, which keeps their truncation byte for byte (256 call sites). Both carry the printf format attribute. `helpers.cpp` is in CMakeLists.txt; xcode/project.yml picks it up through its `../backend/src` glob. |
| 850d56a | The nuclear-mass table of nuclear_motion.cpp moved to `constants.h` as `macqc::nuclear_mass::{kH, kD, k16O, k17O, k18O}`, next to the atomic masses, with a comment saying these are nuclear masses and giving their provenance. Values bit-identical (hexfloat-checked), including 18O 17.9947710 u. cvrqd.cpp (17.9947714 u) untouched. |
| a17c907 | R-26: the global `g_threads` / `set_tensor_threads()` in tensor.cpp removed. The thread count is passed per call: `einsum/einsum_acc/einsum3(int threads, ...)`, `so::Engine` stores `threads_`, `cc_gradient.cpp` `Ints::threads`. New ctest `macqc_concurrent_jobs_tests` (three CC jobs concurrently through `macqc_run_job`, compared with sequential runs). |
| b308cf4 | README: 28.0 WP8 note. |

In total, 41 duplicate definitions were removed.

## 2. Verification: what succeeded

- **Builds:** every commit gave 0 warnings under `-Wall -Wextra` (GCC 13). A full Clang build of a17c907 and the ThreadSanitizer builds also gave 0 warnings.
- **ctest per commit:** 35/35 for 44c4884, b0cf6a0 and 850d56a; 36/36 for a17c907. Reference on main: 35/35.
- **ThreadSanitizer** (GCC 13, `-fsanitize=thread`, separate build directories):
  - main: 3 of 3 runs reported the data race on `g_threads` at `tensor.cpp:209` (`set_tensor_threads`, called from `so_methods.cpp:652` and `cc_gradient.cpp:907`).
  - After the fix: 0 reports in 3 runs. Concurrent and sequential energies agree to within 4.3 × 10⁻¹⁴ E_h.
- **No number changed:**
  - With `threads=1`, main and branch are bit-identical: all 9 "Terminal version" CLI steps (38 output files), 12 anchor runs, and the regenerated `examples/outputs/water-radau-small.out` (which is also identical to the stored file).
  - All Appendix A.4 values are unchanged: MP2…MP5, CISD, CCSD, CCSD(T), QCISDTQ, Full-CI for H₂O/STO-3G; RHF H₂O/cc-pVDZ; NH₂ and CO₂ frequencies; the H₂¹⁶O Radau levels of WP7.
  - All 16 `reference/pyscf_*_reference.py --check` scripts exit 0 (Python 3.12, PySCF 2.15.1, geomeTRIC 1.1.1).
- **CI:**
  - backend: passed on a17c907 and on b308cf4 (Linux and macOS 36/36, pyscf-reference).
  - app: passed on a17c907 (universal Release build, XCTest, UI smoke 1–4).

## 3. What was unsuccessful, or only partly achieved

None of the WP8 corrections had to be reverted, and no numerical difference was found. The following limits remain:

1. **Multi-threaded results are not bit-reproducible.** This was already true on main before WP8 and is not caused by it: runs with several threads differ from run to run through scheduling-dependent reductions. The largest spread found was in the NO₂ ROMP2 optimisation: 7.6 × 10⁻¹¹ E_h over six runs. The no-number-changed proof therefore rests on threads=1 runs. For the multi-threaded runs it only shows that the branch stays inside main's own spread.
2. **The new ctest cannot detect the race.** `macqc_concurrent_jobs_tests` is built without sanitizer flags, so it checks results, not the race itself; only a ThreadSanitizer build detects it. The race showed up reliably only with three overlapping CC jobs (two jobs often gave no report). The values were correct even with the race, because the thread count does not affect results.
3. **ThreadSanitizer coverage is narrow.** It ran on Linux/GCC with the portable GEMM only, not on macOS/Clang with Accelerate, which ignores the thread count. Only CC jobs (UCCSD energy, CCSD optimisation with Hessian) were run concurrently.
4. **The review's counts were outdated.** It listed 13 `seconds_since` and 5 format helpers; 34 and 7 were found. All were handled.
5. **The PR footer was rewritten.** On publishing, the PR tool replaced the "🤖 Generated with" line with "_Generated by Claude Code_". The session link is still present.

## 4. Open items, not done in WP8

1. **Inline elapsed-time expressions** were not replaced by `seconds_since`, because they are expressions rather than helper definitions, and R-30 allowed only the removal of duplicated helpers: `molecular.cpp:672/693/698`, `cc_general.cpp:1121`, `so_methods.cpp:772`, `cli/psilab.cpp:372`, `tests/test_nuclear_motion.cpp:1054` (line numbers at 062fe6b).
2. **Hidden truncation kept on purpose.** `strprintf_cut` reproduces the old behaviour: output lines longer than 1023 bytes (2047 in scf_stability.cpp) are cut off without notice. Moving to `strprintf` (no limit) needs a maintainer decision, plus a check that no current output reaches the limit.
3. **Specific `snprintf` formatters left alone:** `report.cpp`, `ci.cpp` `human_count`, `so_engine.cpp` `coef_key`, `cc_estimate.cpp` and others. They are not general printf helpers.
4. **Two 18O masses, kept as required:** `nuclear_mass::k18O` = 17.9947710 u and cvrqd.cpp's 17.9947714 u. The 4 × 10⁻⁷ u difference is documented but not resolved; this also needs a maintainer decision.
5. **Thread safety beyond `g_threads` was not audited.** No other static or global mutable state was checked, and other job types (SCF, MP2, nuclear motion, scans) were not run concurrently under ThreadSanitizer.
6. **Stale source lists.** The hand-written lists in `app/SETUP.md` and the README were already incomplete before WP8, and they still do not name `helpers.cpp`. The app build itself is unaffected because it uses the `project.yml` glob.
7. **Optional checks not run:** `so_brute_force.py` and `cc_diagrams.py --check`; the manual backend CI job with `full=true` (rhf-full, about 1.5 h).
8. **CI on the merge commit c8714b1 is not confirmed.** At 11:16 CET the backend and app push runs were queued or pending, and they are not being monitored. The Actions list also shows a cancelled backend run 554 for commit cb33feb, which is unrelated to WP8.

## 5. Suggested next steps

1. Confirm that backend and app CI pass on main c8714b1.
2. Ask the maintainer to decide on open items 2 (truncation) and 4 (the two 18O masses), and whether item 1 is acceptable under R-30.
3. If concurrency matters beyond CC jobs: a ThreadSanitizer audit of the remaining static state, and concurrent runs of the other job types.
4. Optionally: a full CI run (`gh workflow run backend.yml --ref main -f full=true`), and the two remaining reference checks.
