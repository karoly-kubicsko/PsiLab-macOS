# ΨLab 28.0 – WP2 (guards against silent wrong results): status and open items

Repository: karoly-kubicsko/PsiLab-macOS, base `main`.
Reference: [`docs/reviews/2026-12-review-v27.0.md`](../2026-12-review-v27.0.md) (Appendix A, findings
R-04, R-05, R-19, R-24, R-25, R-27; Section 8, WP2).

WP2 was merged before WP9 (PR #83, MacQC → PsiLab), so the text below uses the old names. On
`main` after WP9 they are:

| Old name | Name on main |
|---|---|
| `app/MacQC/…` | `app/PsiLab/…` |
| `backend/include/macqc/…` | `backend/include/psilab/…` |
| `test_macqc.cpp`, `macqc_tests` | `test_psilab_core.cpp`, `psilab_core_tests` |
| `macqc_nuclear_motion_tests`, `macqc_custom_tests` | `psilab_nuclear_motion_tests`, `psilab_custom_tests` |
| `macqc --input` | `psilab-json --input` |
| `macqc_hydrogen_angular`, `macqc_run_job` | `psilab_hydrogen_angular`, `psilab_run_job` |
| `MacQCOutput` | `PsiLabOutput` |

Unchanged: `psilab`, `psilab_tests`, `cli_status.cmake`, `internal_error_output_json()`,
`kCvrqdMaxOH`, `grid_max_oh()`, `symmetric_eigen_cancellable`.

Use the text below as the prompt for a follow-up session.

---

You are working on ΨLab (repository karoly-kubicsko/PsiLab-macOS), release 28.0. Your source is the review `docs/reviews/2026-12-review-v27.0.md`, with its Appendix A (A.1 working rules, A.2 maintainer decisions, A.4 regression anchors). Follow those rules.

This prompt hands over work package **WP2, "guards against silent wrong results"** (R-04, R-05, R-19, R-24, R-25, R-27). It states what was corrected, which corrections succeeded, which were incomplete, and what remains open. Read it before you do any follow-up work on these findings.

## 1. Status

- WP2 was merged as PR #68 (merge commit 4554e72, 7 December 2026, about 03:16 GMT+1). It consists of two commits:
  - 5921b2d: the fixes and the regression tests.
  - 14b2f77: the element-symbol test update.
- Both workflows passed on 14b2f77:
  - backend: build-and-test, build-and-test-macos and pyscf-reference;
  - app: the universal Release build and the UI smoke test.
- main has moved on since the merge:
  - WP3 (QCI definitions) is merged.
  - WP4 (CI that fails when it should) is merged.
  - WP5 (the release pipeline, R-12/R-13) is merged.
  - WP6 is merged.
  - WP7a renamed "Full CI" to "Full-CI".
  - WP7b introduced the CODATA 2018 constants, the nuclear masses including m(¹⁸O), and assignments for the nuclear-motion levels. It regenerated the stored references.
  - WP8 (PR #78) and WP9 (PR #83, the rename MacQC → PsiLab) are merged.
- All WP2 guards and tests are still on main; later packages edited the same files without removing any of them.
- Not released: `MARKETING_VERSION` is still "27.0" and the latest release is v27.0. Since WP5, a release is published only from a pushed tag (`git tag v28.0 <commit> && git push origin v28.0`) after both workflows have passed for that commit.

## 2. What was corrected, and how it was verified

Each finding was reproduced on main before the fix. The new tests were then built against the unchanged base 5bcd886 and failed there:

| Test suite | Failures on 5bcd886 |
|---|---|
| macqc_tests | 9 checks |
| psilab_tests | 10 checks |
| macqc_nuclear_motion_tests | 16 checks |
| macqc_custom_tests | 1 check |
| the new CLI ctests | 6 of 6 |

All of them pass after the fix.

**R-04: the nuclear-motion grid beyond the range of the CVRQD surface. Successful.**
- `validate()` in `nuclear_motion.cpp` refuses a grid whose largest O–H distance exceeds `kCvrqdMaxOH = 3.5` bohr.
- The largest distance is taken at the 8 corner points: R = Re ± Rmax combined with the extreme Legendre root. The function is `grid_max_oh()`.
- Why 3.5 bohr: the BREITB3lin term clamps r to 3.5 bohr, and every term computed after it sees the clamped value. Beyond 3.5 bohr the potential therefore decreases monotonically with r(O–H). On one cut it falls from 34045 cm⁻¹ at 3.5 bohr to 4425 cm⁻¹ at 7.0 bohr, and below its own minimum beyond 7.10 bohr.
- Before: the review's grid (reaching 7.2135 bohr) reported spurious levels as "converged" (547.43, 547.44 and 1356.69 cm⁻¹).
- After: the grid is refused, with exit status 2 in the terminal version.
- The default grids reach 2.97 bohr. The boundary test accepts Radau Re = 2.49 and refuses Re = 2.5 (3.5012 bohr).

**R-05: a bond length R for a molecule of the menu. Successful.**
- The backend's JSON input refuses an explicit R for such molecules. R = 0, which the app sends, and an absent R still run.
- The app's `curveUnavailableReason` returns a reason for `.preset`.
- H₂, LiH and HeH⁺ still give R-dependent energies.

**R-19: the nuclear-motion eigensolvers. Successful.**

| Item | Change | Result |
|---|---|---|
| Lanczos parameters | `max_iterations < levels` refused | — |
| (Jacobi-)Davidson parameters | `subspace_size` must be 0 or at least levels + 1 | — |
| Rayleigh-quotient iteration | a final Rayleigh–Ritz step over all locked vectors | 40 levels agree with dense diagonalisation within 1e-4 cm⁻¹; before, up to 14.09 cm⁻¹ off and not converged |
| Dense diagonalisation | limit kept at 4000 functions; can now be cancelled (`symmetric_eigen_cancellable` in `linalg.cpp`) | cancelled within 5 s; before, 113 s |
| Memory estimates | Lanczos and Davidson estimates corrected | see the table below |

Dense diagonalisation, measured on one thread:

| Functions | Time | Peak memory |
|---|---|---|
| 1280 | 8.9 s | 68 MB |
| 2304 | 117 s | 181 MB |
| 3136 | 229 s | 319 MB |
| 4000 | 603 s | 508 MB |

At 4000 functions the new estimate is 494.7 MB, against 495.5 MB measured above the process baseline.

Iterative solvers, 17280 functions, 2 threads, Linux. The measured values are above the process baseline.

| Run | Measured | Old estimate | New estimate |
|---|---|---|---|
| Lanczos, 10 levels | 27.0 MB | 148.7 MB | 31.4 MB |
| Lanczos, 40 levels | 47.5 MB | 148.7 MB | 51.2 MB |
| Davidson, 10 levels | 30.9 MB | 27.7 MB | 37.0 MB |
| Davidson, 40 levels | 66.6 MB | 43.5 MB | 68.6 MB |

**R-24: the terminal version and structure files. Successful.**
- A directory or an unreadable file as input gives a message and exit status 2 in `psilab`, `psilab --estimate` and `macqc --input`. Before, the programs crashed with exit status 134.
- A charge or multiplicity outside the int range is refused.
- An output path that cannot be written is checked before the calculation, and the error is printed once.
- A .gjf/.com route that names a method or a basis set produces a note saying it is ignored and which method and basis are used.
- Element labels follow a rule that the maintainer chose:
  - two-letter symbols are accepted only as written in the periodic table;
  - one-letter symbols are accepted in either case;
  - "HO", "CL" and "BR" are refused.
  - This deliberately changes 9.0 behaviour, which accepted all-caps symbols. `test_custom.cpp` now uses "Br" and checks that "BR" is refused.
- New ctests: `backend/tests/cli_status.cmake`.

**R-25: the C API. Successful, with one path untested.**
- The catch(...) fallback JSON now contains "input" (`internal_error_output_json()`).
- A NaN or ±Inf in a result is an error that names the JSON path, e.g. /hf/totalEnergy. The "estimate" subtrees keep the 16.0 clamping.
- A nuclear-motion result containing a NaN or ±Inf returns an error.
- `macqc_hydrogen_angular` range-checks l before computing l + 1.

**R-27: the potential-curve labels (Swift). Compiled; its texts are not checked by any test.**
- The labels come from the reference of the computed points and from `MethodChoice.title(of:)`.
- An SCF-only method gives no "X and Y" label.
- The table header is `E_<reference> (E_h)`.

## 3. What failed on the way, and how it was resolved

1. The first full ctest replay failed `macqc_custom_tests`: the existing 9.0 test accepted the all-caps "BR". The maintainer chose the exact-case rule, and the test was updated in 14b2f77.
2. The first check that the new API tests fail before the fix was built on a stale main (de79139). It was repeated on the real base, 5bcd886.
3. A.1 asks for tests before fixes. For R-05 and R-25 the tests were written after the fix in `api.cpp`. They were then confirmed to fail on the base.

No correction was abandoned or left failing.

## 4. Open items (candidates for follow-up work)

1. **R-27 and R-05 texts in the app.** The Swift code compiles and the UI smoke test passed, but the smoke test checks neither text:
   - the curve labels (E_UHF, "UHF and CCSD(T)", "HF" for an SCF-only method);
   - the reason given for menu molecules.

   Add checks to `xcode/ci/ui_smoke.sh` or to `DecodingTests`, or check the texts once by hand on macOS.
2. **R-25 in the app.** No `DecodingTests` fixture covers the new fallback JSON or the non-finite error output. A fixture would confirm that `MacQCOutput` decodes both.
3. **R-04 ⟨r⟩ per level.** Nothing was changed, because ⟨r⟩ is already in the "Expectation values" table. It is not reported for eigenvalue-only runs, which have no eigenvectors. Decide whether the review meant more, for example ⟨r⟩ in the level table itself.
4. **R-19 memory estimates.**
   - They were calibrated on Linux (glibc RSS, 2 threads). They are not checked on macOS or at higher thread counts. WP8 (#78, merged) changed how the thread count is passed; the estimates have not been checked again since then.
   - The Rayleigh–Ritz step of the Rayleigh-quotient iteration was verified on one grid (Radau ns1 = 10, np = 12, 40 levels).
5. **R-19 dense limit.** 4000 functions take about 10 min on one thread. The limit was kept because the run can now be cancelled. Revisit it if the dense path becomes multithreaded.
6. **R-24.** The behaviour change for all-caps element symbols needs a mention in the release notes of v28.0. The README 28.0 entry already states it.
7. **Not run.** A UBSan run of the `macqc_hydrogen_angular` overflow path was optional and was not done. The pyscf reference scripts were not run locally, because WP2 changes no reference values; the CI pyscf-reference job passed.
8. **Regression anchors.** The WP2 runs reproduced:
   - ZPE 4638.3055 cm⁻¹;
   - ν₂ 1595.075190, ν₁ 3657.048420, ν₃ 3755.727514 cm⁻¹;
   - `examples/outputs/water-radau-small.out`.

   These values hold at 4554e72. WP7b later changed constants and masses and regenerated the stored references, so use the current A.4 values and stored outputs, not these.
9. **Release.** Publishing v28.0 needs `MARKETING_VERSION: "28.0"` and `CURRENT_PROJECT_VERSION: "28"`, then the tag v28.0 pushed on a commit for which both workflows passed. This is the maintainer's step.

## 5. Conventions for follow-up work

- Write in a scientific and professional style.
- Give times in GMT+1 (Budapest).
- Write "Full-CI" (WP7a is done).
- Mark changes in the "28.0 (R-xx): …" comment style.
- Do not change stored reference data unless the physics changes.
- Swift changes stay unverified until app.yml passes.
- Use one draft pull request per package and mirror its test evidence: reproduced, fails on the base, passes after the fix.
