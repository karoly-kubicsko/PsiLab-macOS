# ΨLab 28.0 – WP4 (CI that fails when it should): status and open items

Repository: karoly-kubicsko/PsiLab-macOS, base `main`.
Reference: [`docs/reviews/2026-12-review-v27.0.md`](../2026-12-review-v27.0.md) (Appendix A; findings R-08, R-09, R-10, R-11 and R-31; Section 8, WP4).

This document describes `main` at 65381df (10 December 2026, 22:34 GMT+1, Budapest).

File and test names below are those on `main` after WP9 (PR #83, MacQC → PsiLab). WP4 itself was merged before that rename, under the old names: the test programs were `macqc_*_tests` (e.g. `macqc_job_tests`, `macqc_gradient_tests`); they are now `psilab_*_tests`. The run ids and commits below refer to the old names.

You are continuing work on ΨLab 28.0 in the repository karoly-kubicsko/PsiLab-macOS. Work package WP4 of the review of 27.0 (`docs/reviews/2026-12-review-v27.0.md`), "CI that fails when it should", covers findings R-08, R-09, R-10, R-11 and R-31. It is implemented and merged. Below is what was corrected, which corrections worked and which did not, and what is still open. Use it to verify the work or to pick up the open items. Give times in GMT+1 (Budapest).

Constraints that still apply: do not change `releases.yml` (WP5); do not rename UI strings or test strings (WP7); write "Full-CI"; use only REST `gh api`; post no GitHub comments unless asked.

## Where the work is

- PR #70 (merged 8 Dec 2026, 20:10, merge commit 8be8e0b, a merge commit, not a squash). Commits:
  - 6233ffe (R-11), dca0382 (R-10), 7f97643 (R-31), 180e63f and c6458d4 (R-09), 881b96b (R-08);
  - 2c8e26f, a deliberately wrong expected value, reverted by 3d0bd6c. Both are in `main`'s history.
- PR #79 (merged 10 Dec 2026, 09:56, 48e5800): the README entry "Work package WP4: CI that fails when it should" in the 28.0 section. README only.
- Files:
  - `.github/workflows/app.yml`, `.github/workflows/backend.yml`;
  - `xcode/ci/axtool.swift`, `xcode/ci/ui_smoke.sh`, `xcode/ci/ui_smoke_check.sh`, `xcode/ci/ui_smoke_crashes.sh`;
  - `backend/tests/test_limits.h` and the five tests that read it;
  - `reference/requirements-ci.txt`, `.gitignore`.

## What was corrected, and the result

### R-08: a smoke test killed by its time limit reported success. FIXED, verified.

- **Before:** one smoke step with `continue-on-error` under a 170-min limit. Runs 46890091549 (job 143491522682) and 46947613832 (attempt 2, job 143719505452) were cut off and showed `success`. Crash reports were collected at the end of the script and never read.
- **Change:**
  - four shard steps, each with `timeout-minutes: 60`, no `continue-on-error`, and run under `!cancelled()` so a failed shard does not stop the later ones;
  - each shard writes a sentinel file at its last line, and a check step fails the job if a sentinel is missing or any assertion failed;
  - a crash-report step with `if: always()`; any report fails the job;
  - job limit 280 min, raised by WP6 to 325 min.
- **Decision:** `continue-on-error` removed. A failing smoke test fails the app run, and `releases.yml` (WP5, tag-based) publishes a tag only when the latest app run and backend run of that commit passed.
- **Evidence:** green runs 48074625021, 48105680527 (attempt 3), 48138843792 (first run on `main`) and 48505718013. Deliberate failure in 48087840279 (attempt 2, job 147564632303).

### R-09: text dumps without assertions; scroll_shot. FIXED, verified, with one weak spot (see Open items 1).

- **Before** (run 47749305845, job 146398394027):
  - the step took 176.4 min, and its 144 text dumps alone took 99.2 min;
  - 26 dumps were killed at 90 s and left empty;
  - scroll_shot timed out in 12–13 of its 14 calls;
  - soft greps printed "NOT found" and passed;
  - the 17.0 and 20.0 sections had been stale since 25.0.
- **Change:**
  - `axtool.swift` reads and drives the window in-process through AXUIElement. An unnamed control is found by its label (AXTitleUIElement, the text in the same row, or the section header above), with up to 10 s of waiting.
  - A dump fails, naming its tab, if it is killed, empty, or its tab is not found.
  - The WP4 version has 64 `expect`, 42 `expect_line`, 7 `expect_re`, 1 `expect_absent` and 8 `frames` calls. WP7b later added two `expect_line`, giving 44.
  - scroll_shot falls back in a named order: AXScrollToVisible, then the scroll bar, then scroll-wheel events, then "partly in view, as far as the pane scrolls". A text that cannot be brought into view fails.
  - Screenshot names and matched UI strings are unchanged.
- **Durations per shard** (27.0 equivalent → 48074625021 → 48105680527):

  | shard | 27.0 | 48074625021 | 48105680527 |
  |---|---|---|---|
  | 1 | 51.8 | 10.8 | 11.0 |
  | 2 | 46.2 | 18.5 | 18.4 |
  | 3 | 42.9 | 17.7 | 17.6 |
  | 4 | 35.5 | 12.9 | 12.5 |
  | total | 176.4 | 59.8 | 59.5 |

  All times in minutes. 327 assertions passed, 0 failed.
- **Unsuccessful first attempt:** run 47799277940 on 881b96b failed 11 assertions in each of attempts 1, 2, 4 and 5, and a6 in three of them. Causes:
  - unnamed SwiftUI pop-ups ("Basis set", "SP basis set", "Method", "Step (Å)") were not found, so Run scan and checks 05 and 16 failed;
  - the "Probability density |ψ|²" heading could not be scrolled fully into view;
  - the NO₂ ROMP2 energy (a6) ends in …1213 or …1214 depending on the runner.

  Fixed in c6458d4 with label matching, the partly-in-view acceptance, and a 1e-8 regular expression for a6.
- **Proof that a wrong value fails:** commit 2c8e26f expected He⁺ = −2.00000001. Run 48087840279 failed exactly `x0-heplus-summary: expected line "-2.00000001"`, the check step failed, shards 2–4 still ran, and the run concluded failure. Reverted by 3d0bd6c, which has the same tree as c6458d4.

### R-10: rhf-full did not build macqc_job_tests (now psilab_job_tests). FIXED, verified.

- **Before:** 0 workflow_dispatch runs among 485 backend runs. The `--target` list omitted `macqc_job_tests` (now `psilab_job_tests`), which the job's last step runs.
- **Change:** `macqc_job_tests` (now `psilab_job_tests`) added to `--target`.
- **Evidence:** run 47799354329 (full = true) passed, 102.1 min, 7 Dec 11:21:45–13:03:53.

  | step | duration | cases |
  |---|---|---|
  | build | 1.8 min | |
  | RHF | 13.2 min | 23 + 8 run, 0 skipped |
  | Full-CI | 1.4 min | |
  | gradients | 8.3 min | 10 + 1 |
  | correlated gradients | 3.3 min | 2 |
  | job types | 74.1 min | 3 full-mode jobs |

### R-11: test size limits. FIXED, verified locally and in CI.

- **Before:** `PSILAB_TEST_MAX_NBF=0` or `abc` gave 31 checks instead of 81 in `macqc_gradient_tests` (now `psilab_gradient_tests`), with exit status 0.
- **Change:**
  - limits must be finite non-negative numbers (an integer for NBF), otherwise exit status 2;
  - each limited group prints `cases: <group>: N run, M skipped (<limit>)`;
  - a group checked against an external reference (PySCF, published values) fails if every case is skipped;
  - full mode is `> 200` everywhere (`test_jobs.cpp` had `>= 100`).
- **Evidence:**
  - default limits give 82 checks and exit 0;
  - `0` exits 1;
  - `abc`, `-5` and `1.5` exit 2 in all five programs;
  - `MAX_DET=0` fails both external Full-CI groups.

### R-31: workflow hygiene. FIXED, except the optional SHA pinning.

- **Change:**
  - `permissions: contents: read`;
  - Python 3.12;
  - `reference/requirements-ci.txt`: numpy 2.5.5, scipy 1.18.1, h5py 3.16.0, pyscf 2.15.1, geometric 1.1.1;
  - timeouts: build-and-test 90 min, pyscf-reference 60 min;
  - `.gitignore`: `Testing/`, `build-*/`, `ui-smoke/`, `.venv/`, `.vscode/`, `.idea/`.
- **Evidence:**
  - backend runs 47799277927, 48074624798, 48105680521, 48138843839 (`main`) and 48505715878 passed;
  - `gen_expected.py` with the pinned set leaves `backend/tests/data` unchanged;
  - a local Linux replay passed all 35 ctest tests. Tests 32–35 were re-run separately after a 30-min tool limit cut off the first replay.

## Process mistakes during WP4 (none affected code on main)

- After merging #70 I force-reset the dev branch while CI was running. That started duplicate backend run #496 (48139036311). Its macOS job could not get a runner, so the run failed; no code failed.
- I wrongly said the app workflow would not start for PR #79. The path filter compares a push with the branch's previous head (8be8e0b), so `main`'s 37 newer commits counted as changes, and app run 48505718013 started. It passed.
- I said on 8 Dec that "a release build still gets published under the new rules". That run used the old `releases.yml` and published nothing. Since WP5, releases come only from tags.

## Runner shortages (GitHub capacity; no code ran)

"The job was not acquired by Runner of type hosted even after multiple attempts":

| run | attempt | job |
|---|---|---|
| 47799277940 | 3 | 146678967247 |
| 48087840279 | 1 | 147553103337 |
| 48105680527 | 1 | 147616646630 |
| 48105680527 | 2 | 147628252320 |
| 48139036311 | build-and-test-macos | 147735266855 |

## Open items (not done, with the reason)

1. **AXScrollToVisible never works on the runners.**
   - In 48105680527 it returned success in all 13 scrolls but left the text out of view. Every scroll passed through a fallback: 5 by scroll bar, 6 by scroll wheel, and 2 accepted as "partly in view" (the |ψ|² headings, 8 px above the pane).
   - The root cause was not investigated: SwiftUI's accessibility tree or LazyVStack, or the coordinates.
   - The partly-in-view acceptance is a weaker assertion. Changes to layout or macOS can break the fallbacks.
2. **The a6 NO₂ ROMP2 energy differs between runners in the 10th–11th digit (…1213 or …1214).**
   - The tolerance was loosened to 1e-8 E_h. The source of the nondeterminism (threading or reduction order, Accelerate BLAS, CPU) was not investigated.
   - Worth checking whether other energies are reproducible only to about 1e-10.
3. **rhf-full has run once.** Nothing makes it run again, so the original R-10 failure mode (a job nobody runs goes stale) remains. Consider a schedule (e.g. weekly) or running it before each release tag. This needs a maintainer decision because it costs about 100 min of runner time.
4. **Actions are not pinned by commit SHA** (optional part of R-31). Left out because there is no Dependabot to keep pins current. If wanted, add Dependabot for github-actions together with the pins.
5. **Node.js 20 deprecation warning:** `actions/checkout@v4` and `actions/upload-artifact@v4` target Node 20, and GitHub already forces Node 24. Upgrade when v5 or v6 versions are confirmed. Not done because it was out of WP4 scope.
6. **macOS runner shortages make runs fail without a code fault.** Since `continue-on-error` is gone, a cancelled app run blocks a release until it is re-run. Partly addressed after WP4:
   - `.github/workflows/runner-retry.yml` (WP5, R-13, commit 9c45b47) re-runs a backend or app run of a push to `main` once, after about 30 min, when its macOS job found no runner.
   - Not covered: runs on other branches and pull requests, a second shortage in the re-run (attempt 2 and later are not re-run), and runs started by hand. Those still need `gh api -X POST repos/{owner}/{repo}/actions/runs/{id}/rerun-failed-jobs`.
7. **`backend.yml` runs on a push to every branch** (`branches: ["**"]`; since R-12 not on tag pushes), so every push to any branch starts the full backend matrix, including the macOS job, and app runs follow the path filter. This produced duplicate runs (#496). A branch filter or an extra concurrency rule could save macOS runner time. Not changed in WP4.
8. **Release of a README-only commit (WP5 design, documented):** a commit that changes no path under `app/`, `backend/`, `third_party/`, `xcode/` or `app.yml` gets no app run. Tagging such a commit (e.g. merge 48e5800 of #79) needs a manual `gh workflow run app.yml --ref v28.0`. `release-tags.sh` prints this hint.
9. **Smoke-test counts drift with later work packages.** The README entry gives counts "in WP4"; on `main` at 65381df the script has 64 `expect`, 44 `expect_line`, 7 `expect_re`, 1 `expect_absent` and 8 `frames` calls. If the README should show current figures, update them when the smoke script changes.

## Suggested next steps

- Investigate item 1: try `AXScrollToVisible` on the parent row, or set `AXVisibleCharacterRange`; or log the AX frames before and after the call.
- Investigate item 2 by running the a6 case repeatedly on one runner, with 1 and 4 threads.
- Ask the maintainer about items 3, 4, 6 and 7 before changing workflows.
