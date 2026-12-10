# ΨLab 28.0 – WP9 (removal of the old program name MacQC): summary and open items

Repository: karoly-kubicsko/PsiLab-macOS, base `main`.
Reference: [`docs/reviews/2026-12-review-v27.0.md`](../2026-12-review-v27.0.md) (read-only; Section 8, WP9;
Appendix A.2, row "rename"; maintainer decision R-30).

**Status.** This note describes `main` at 6c309ee, the merge of PR #92, 10 December 2026, 23:07. All times are
GMT+1 (Budapest). WP9 was merged as pull request #83 (https://github.com/karoly-kubicsko/PsiLab-macOS/pull/83) on
10 December 2026 at 18:18:49, merge commit `e615342`; base `main` at `c8714b1` (after the merges of WP1–WP8).
Commits after `e615342` on `main` add only the handover notes in `docs/reviews/handover/`.
Read this note before starting any later work package: file paths and names in the review report still use the
old names (by design, see Section 4, item 5).

## 1. What WP9 changed (a pure rename; no number, behaviour, output value or file structure changed)

Five commits, each built without warnings and passed ctest 36/36:

| commit | content |
|---|---|
| (a) `bb6f8c4` | `git mv` of folders and files; `#include "psilab/…"`; CMake targets; paths needed by xcode/project.yml, `.github/scripts/check-version.sh`, the generators, `app/icon/make_icon.py`, `regenerate.sh` |
| (b) `682544f` | C++ namespace, macros, C API, with every caller (backend tests, Swift call sites, fixture helper) |
| (c) `fa13b0d` | Swift types, functions, variables and comments |
| (d) `6edf033` | test programs and ctest names; manual `rhf-full` job of backend.yml; `regenerate.sh`; `xcode/ci/ui_smoke.sh` and `reference/*.py` comments |
| (e) `bd14295` | README.md, app/SETUP.md, comments; 28 continuation lines re-aligned (whitespace only) |

Rename table:

| old | new |
|---|---|
| `backend/include/macqc/` (48 files), `macqc_api.h` | `backend/include/psilab/`, `psilab_api.h` |
| `app/MacQC/` (61 files) | `app/PsiLab/` |
| `MacQCEngine.swift`, `MacQCApp.swift`, `MacQC-Bridging-Header.h` | `PsiLabEngine.swift`, `PsiLabApp.swift`, `PsiLab-Bridging-Header.h` |
| `backend/tests/test_macqc.cpp`, ctest `macqc_tests` | `backend/tests/test_psilab_core.cpp`, `psilab_core_tests` |
| CMake project `MacQC`; library target `macqc` (`libmacqc.a`) | `PsiLab`; `psilab_core` (`libpsilab_core.a`) |
| JSON developer program: target `macqc_cli`, executable `build/macqc` | target `psilab_json_cli`, executable `build/psilab-json` |
| 21 test programs `macqc_<name>_tests` | `psilab_<name>_tests` |
| namespace `macqc` | `psilab` (shared with `psilab_text`; no name is declared in both) |
| `MACQC_USE_ACCELERATE` (macro, CMake option, Xcode `GCC_PREPROCESSOR_DEFINITIONS`) | `PSILAB_USE_ACCELERATE` |
| `MACQC_BASIS_DIR` | `PSILAB_DEFAULT_BASIS_DIR` |
| `MACQC_TEST_DATA_DIR`, `MACQC_PRINTF_FORMAT`, header guard `MACQC_API_H` | `PSILAB_TEST_DATA_DIR`, `PSILAB_PRINTF_FORMAT`, `PSILAB_API_H` |
| C API: 23 functions `macqc_*`; types `macqc_job`, `macqc_mesh` | `psilab_*`; `psilab_job`, `psilab_mesh` (no compatibility aliases) |
| 58 Swift names `MacQC*` (e.g. `MacQCOutput`, `MacQCEngine`, `MacQCEngineError`, `MacQCEcp`, `MacQCApp`) | `PsiLab*` |

Unchanged as required: the terminal program `psilab`, the library `psilab_text`, `psilab_tests`/`test_psilab.cpp`, the
bundle identifier `org.psilab.PsiLab`, `Application Support/ΨLab/`, `third_party/`, git history, and
`docs/reviews/2026-12-review-v27.0.md`. The README keeps one history sentence (version 2.0: "the new name **ΨLab**
(formerly MacQC)") and has a new WP9 paragraph in its 28.0 section that lists only the new names.

Counts (`git grep`, without `third_party/` and `docs/reviews/`): before (`c8714b1`) macqc 1,814, MacQC 401, MACQC 68
in 195 files, plus 113 paths; after (`e615342`) one occurrence (the history sentence), 0 paths.

## 2. Successful (verified)

1. **Completeness.** `git grep -i macqc -- ':!third_party' ':!docs/reviews'` on `main` returns only README.md:1702 (the
   allowed history sentence).
2. **API clients checked before the C API rename.** Only the app (Swift sources, the bridging header, the unit
   tests through `@testable import`), the backend tests and the fixture helper of `regenerate.sh` use it; nothing
   loads the library dynamically (`dlopen` only for BLAS/GPU libraries); there is no Python/ctypes binding.
3. **No migration needed.** No UserDefaults key (all `psilab*`), saved file name, JSON key or stored reference data
   (`backend/tests/data`, `examples/`, `app/PsiLabTests/Fixtures/*.json`) contained the old name.
4. **Builds and tests (local, Linux, g++ 13.3, Release, `-Wall -Wextra`).** 0 warnings and ctest 36/36 on `main`
   `c8714b1` and on (a), (b) (= (c) for the backend), (d), (e). The number of tests is unchanged.
5. **No number changed.** Outputs recorded on `main` and on HEAD, run single-threaded (see Section 3, item 3):
   the nine "Terminal version, …" steps of backend.yml (all stdout/stderr and `.out` files), `psilab-json` vs
   `macqc` (`--json --n 2`, a text run, `--input` with an H₂O MP2/STO-3G opt+freq request), the regenerated
   `examples/outputs/water-radau-small.out`, and the 15 JSON fixtures of the Swift tests (`regenerate.sh`).
   111 files, 76 byte-identical, 55,106 JSON/archive values compared; the only differences are timings and
   wall-clock dates (every accepted line template inspected by hand) and one message containing the output path.
6. **Reference scripts.** All 18 `--check` scripts of backend.yml (16 `reference/pyscf_*_reference.py`,
   `backend/tools/cc_diagrams.py`, `reference/so_brute_force.py`) pass locally with Python 3.12 and the pinned
   packages of `reference/requirements-ci.txt` (pyscf 2.15.1, geomeTRIC 1.1.1).
7. **CI on the pull request head `bd14295`.** backend run 48539442623: success (Linux and macOS ctest 36/36, macOS
   with Accelerate, all terminal steps, `pyscf-reference`). app run 48539442556: success (Xcode build without
   compiler warnings, 101 XCTests, UI smoke 107 + 89 + 72 + 69 = 337 assertions, 0 failed, identical to `main`
   run 48522369147). The only "warning:" line is the `appintentsmetadataprocessor` notice, also present on `main`.
8. **CI on the merge commit `e615342`.** app run 48602404628: success (101 XCTests, 337 smoke assertions).
   backend run 48602404736: `build-and-test` (Linux, ctest 36/36) and `pyscf-reference` succeeded; the macOS job
   did not get a runner (Section 4, item 1).
9. **Backend on `main` after WP9, all jobs.** backend run 48647095973 (no. 561) on `5894939` (the merge of PR #84;
   it differs from `e615342` only by the new file `docs/reviews/handover/WP1.md`), 22:04–22:54: success.
   `build-and-test-macos` 36/36 with Apple Accelerate (finished 22:42), `build-and-test` (Linux) 36/36,
   `pyscf-reference` passed; `rhf-full` skipped (manual).

## 3. Unsuccessful attempts, deviations and problems met (all resolved or documented)

No correction of WP9 failed in its final form. Deviations from the brief and problems met on the way:

1. **Name collision 1:** `test_psilab.cpp`/`psilab_tests` already existed (tests of the terminal program), so
   `test_macqc.cpp`/`macqc_tests` became `test_psilab_core.cpp`/`psilab_core_tests` (after `psilab_core`).
2. **Name collision 2:** `PSILAB_BASIS_DIR` is the run-time environment variable; the compile-time macro
   `MACQC_BASIS_DIR` became `PSILAB_DEFAULT_BASIS_DIR`.
3. **Multithreaded runs are not bit-reproducible, already on `main`.** Two runs of the same `main` binary differ in
   19,661 lines (signs of MO coefficients, last digits from the threads' summation order). The first comparison
   attempt (default threads) was therefore inconclusive. It was replaced by single-threaded runs (an `LD_PRELOAD`
   shim making `get_nprocs()` return 1), which are bit-reproducible and showed no numeric difference.
4. **Comparator refinements.** The JSON archive at the end of each output file is wrapped at a fixed width, so a
   timing of another length shifted all following lines; the archives and the text reports embedded in JSON
   (`"output"`) had to be re-joined and compared as JSON or line by line.
5. **Alignment.** The longer names (`psilab` is one character longer than `macqc`) misaligned 24 continuation
   lines in C++/Swift and 4 in the README's code blocks; re-aligned in commit (e).
6. **Brief vs repository.** The C API has 23 functions (the brief said 21; 23 also at `9a4d316`); the README had 73
   lines with the old name (the brief said 64); the occurrence count on `c8714b1` was 2,283 in 195 files (2,145 in
   181 files at `9a4d316`; WP1–WP8 added code).
7. **Local tooling limits.** A local background task stops after 2 h, so some ctest runs were completed in two
   parts (`ctest -I`); every test ran once and passed.
8. **GitHub incident.** Marking the pull request ready for review showed an error in the web interface during the
   GitHub incident "Disruption with some GitHub services" (18:16–18:32 GMT+1); the change was nevertheless saved.

## 4. Open items

1. **Closed: the red backend run 48602404736 on `e615342`.** Its job `build-and-test-macos` was not given a macOS
   runner in either attempt ("The job was not acquired by Runner of type hosted even after multiple attempts";
   attempt 1 18:19–18:34, attempt 2 by runner-retry.yml 19:29–19:44). This was runner capacity (R-13), not the
   code; the Linux job and `pyscf-reference` passed. The macOS job passed on the next `main` commit with the same
   code (Section 2, item 9). That run stays red in the history; no re-run is needed. Later backend runs on `main`
   (docs-only commits, started 22:11–23:06) were cancelled by newer pushes or are still queued; for a release tag
   (since R-12 a tag publishes only a commit for which both workflows passed), check that the tagged commit has
   a green backend and app run.
2. **The manual job `rhf-full` has not run with the new names.** Its targets
   `psilab_{rhf,fci,gradient,correlated_gradient,job}_tests` exist and build; a `workflow_dispatch` with
   `full = true` (about 1.5 h) would confirm the job end to end.
3. **Run-to-run reproducibility of multithreaded results (pre-existing, outside WP9).** Orbital-coefficient signs
   and the last digits of results vary between runs with several threads. This is not a regression; whether it
   should be addressed (e.g. a fixed sign convention for the printed eigenvectors, deterministic reductions) is a
   maintainer decision.
4. **Local developer environments (no repository change needed).** Existing build folders still contain the old
   binaries (`build/macqc`, `libmacqc.a`, `macqc_*_tests`) and a cache entry `MACQC_USE_ACCELERATE`, which CMake no
   longer reads: use a clean build folder, and `-DPSILAB_USE_ACCELERATE=OFF` for the portable GEMM on macOS.
   Regenerate the Xcode project with `cd xcode && xcodegen generate` (the sources moved to `app/PsiLab/`).
5. **Using the review report after WP9.** `docs/reviews/2026-12-review-v27.0.md` deliberately keeps the old names
   (it documents `9a4d316`). Translate when following it: `backend/include/macqc/` → `backend/include/psilab/`,
   `macqc_api.h` → `psilab_api.h`, `app/MacQC/` → `app/PsiLab/`, `MacQCEngine.swift` → `PsiLabEngine.swift`,
   `test_macqc.cpp` → `test_psilab_core.cpp` (not `test_psilab.cpp`, which tests the terminal program),
   `macqc_*_tests` → `psilab_*_tests`, `build/macqc` → `build/psilab-json`, `macqc_*` (C API) → `psilab_*`,
   namespace `macqc::` → `psilab::`. Line numbers in the report refer to `9a4d316`.
6. **Noticed, outside WP9, not changed.** `app/SETUP.md` (manual Xcode set-up) says that `app/PsiLab/` holds
   "18 `.swift` files"; it holds 44. The 28.0 release itself is still open: `MARKETING_VERSION` in
   `xcode/project.yml` is "27.0", and the README's 28.0 section is "in preparation".

## 5. Rules for whoever continues

- Follow Appendix A.1 of the review (one work package per pull request, reproduce first, validate like CI, Swift
  changes are verified only by the macOS app workflow, write Full-CI, times in GMT+1, no citations in the app or
  its output).
- Do not reintroduce the old name: `git grep -i macqc -- ':!third_party' ':!docs/reviews'` must keep returning only
  the README history sentence.
- To prove that a change leaves numbers untouched, compare single-threaded runs; multithreaded runs differ from run
  to run even without a change.
