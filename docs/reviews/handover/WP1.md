# ΨLab 28.0 – WP1 (open-shell and linear-molecule correctness): status and open items

Repository: karoly-kubicsko/PsiLab-macOS, base `main`.
Reference: [`docs/reviews/2026-12-review-v27.0.md`](../2026-12-review-v27.0.md) (Appendix A, findings
R-01, R-02, R-03, R-15, R-17, R-22; Section 8, WP1). Line numbers in the review refer to commit 9a4d316.

File and test names below are those on `main` after WP9 (PR #83, MacQC → PsiLab). WP1 itself
was merged before that rename, under the old names (`backend/include/macqc/…`, `macqc_*_tests`,
`app/MacQC/…`).

## History
- WP1 code and tests: commit b4846d2, PR #65, merged 6 Dec 2026 at 17:50 (GMT+1, Budapest),
  merge commit dc1f0f7. CI on b4846d2 passed: build-and-test, build-and-test-macos,
  pyscf-reference, build-app.
- README follow-up: PR #82 (commit fac615b), merged 10 Dec 2026 at 10:22 (GMT+1), merge commit
  cb33feb. It renames the WP1 heading of the 28.0 entry to "Work package WP1: open-shell and
  linear-molecule correctness." and moves the link to the review into an introductory line.
- The WP1 fixes and tests are still present on `main`. The full CI on 062fe6b (after WP7b,
  CODATA 2018 constants) passed.
- The before/after values below were measured with the 27.0 constants.

## Findings corrected (all reproduced on main first; all fixed)
For each finding, the new tests were first confirmed to fail on the unchanged library
(test-first), then to pass after the fix.

1. R-01 – UHF restarts used the alpha orbitals for beta as well → excited UHF solutions.
   - Fix: `guess_orbitals_b` (beta orbitals, `RHFResult::Cb`) is passed at every restart site:
     optimiser steps and its Hessians, rigid and relaxed scans, the Hessian after an
     optimisation, the final single point, numerical Hessians (4 sites in hessian.cpp) and
     numerical gradients (gradient.cpp).
   - API: new defaulted trailing parameters on `run_single_point`, `run_gradient` and
     `run_hessian`, and `OptimizationOptions::guess_orbitals_b`.
   - Tests: psilab_job_tests (`test_open_shell_and_linear`), psilab_correlated_gradient_tests.
   - Before → after:
     - NH2 UHF/6-31G* opt+freq+sp, UMP2: −55.6128166806 → −55.6933734969 E_h
       (PySCF −55.6933735956).
     - Numerical Hessian frequencies: 1769.44/3619.34/3747.80 → 1711.05/3607.54/3708.15 cm⁻¹
       (analytic 1711.08/3607.47/3708.05).
     - Rough-start optimisation: failed after 50 steps → converged in 4 steps.
     - OH rigid scan: failed at point 5 → within 3.5e-9 E_h of PySCF.
     - NH2 relaxed scan: did not converge → converged.
     - Numerical UHF gradient error: 7.1e-2 → 1.0e-5 E_h/bohr.
   - Result: successful.

2. R-02 – nearly linear molecules (≈1e-6 bohr off the axis) lost one bending mode.
   - Fix: once a molecule is classified as linear, `harmonic_analysis` projects out only the two
     perpendicular rotations.
   - Tests: psilab_frequency_tests (`test_nearly_linear`), psilab_job_tests.
   - Before → after:
     - CO2: 3 → 4 vibrations; ZPE 0.01011169 → 0.01160745 E_h, now equal to the exactly linear
       molecule.
     - HCN from a bent start: 3 → 4 vibrations; ZPE 0.01581605 → 0.01782709 E_h.
   - Result: successful.

3. R-03 – thermochemistry used q_el = 1 for every multiplicity.
   - Fix: q_el = 2S+1 and S_el = R ln(2S+1); the multiplicity is passed from jobs.cpp; the
     output now says e.g. "doublet (q_el = 2)".
   - Tests: psilab_job_tests (NH2 doublet; CH2 triplet against an independent rigid-rotor /
     harmonic-oscillator evaluation).
   - Before → after, NH2: S 188.3840 → 194.1472 J mol⁻¹ K⁻¹; G correction
     0.00295012 → 0.00229566 E_h. CH2 agrees with the independent evaluation to 3e-14.
   - Result: successful (backend). The app footnote is still open, see item 1 below.

4. R-17 – CO2 bent by 0.1° got the wrong point group.
   - Fix: in the linear branch of `point_group`, the inversion is tested on the geometry with
     the atoms projected onto the axis.
   - Tests: psilab_frequency_tests, psilab_job_tests.
   - Before → after: C∞v, σ = 1, 3 vibrations → D∞h, σ = 2, 4 vibrations. A CO2 bent by 179.0°
     stays C2v; an asymmetric CO2 stays C∞v.
   - Result: successful.

5. R-22 – open-shell Full-CI gave no warning when Davidson did not converge.
   - Fix: adds the warning "The Full-CI (Davidson) did not converge in N iterations.", as the
     closed-shell branch already did.
   - Test: psilab_fci_tests (`test_open_shell_nonconvergence`: OH/STO-3G on ROHF and UHF
     orbitals with an unreachable residual threshold of 1e-30).
   - Result: successful.

6. R-15 – the regression tests it asks for were added: items 1–5, plus an NH2 numerical against
   analytic UHF gradient check.

Validation of the WP1 PR:
- Build: 0 warnings under -Wall -Wextra.
- ctest: 28/28 passed.
- gen_expected.py: no diff.
- backend.yml "Terminal version, …" steps: 9/9 passed.
- PySCF reference checks: 6/6 passed (frequency, optimization --only, scan, molecules, ts,
  custom).
- Appendix A.4 values: unchanged.

## Unsuccessful / not done within WP1
- No WP1 fix failed.
- Not done, and to be stated as such:
  - The full ctest run on `main` before the fix was cut off by the time limit at 25/28; the
    failing-first evidence came from building the final tests against the unchanged library
    (commit eed2b5c).
  - Only 6 of the 16 reference/pyscf_*_reference.py scripts were run (those in the areas WP1
    touches).

## Open items (status checked on main, e615342, 10 Dec 2026)
1. App footnote, still open: `app/PsiLab/JobViews.swift:1023` still says "electronic ground
   state a closed-shell singlet (q_el = 1)", while the backend and the JSON
   (`thermochemistry.terms.electronic.q`) now give 2S+1. This is a Swift change and needs
   macOS CI (app.yml).
2. SCF stability (R-16): implemented separately in PR #67 (commit afc9d6d), with
   `scf_stability = check` (default) / `follow` / `off`.
   - Not yet verified: the WP1 case, where OH UHF/6-31G at 1.37 Å converges from the SAD guess
     to an excited solution (−75.2854572152 E_h, 18 mE_h above the stable −75.3034313000).
   - Under the default `check` the result stays the higher solution, with only a warning; only
     `follow` changes the energy.
   - Task: confirm that the warning appears for this case and that `follow` gives
     −75.3034313000 E_h, and consider a regression test.
3. Check count depends on timing: `CHECK(offset == total)` at
   `backend/tests/test_jobs.cpp:769` runs inside a polling loop, so the number of checks varies
   between runs (2077 vs 2378). The number of checks should not depend on timing. Not fixed.
4. Coverage gaps: the 10 PySCF reference scripts not run in WP1, and the full ctest baseline
   on the pre-fix main (both under "Unsuccessful / not done" above).

## Constraints for follow-up work
- Reproduce before fixing; add a ctest regression test that fails first.
- No refactoring or renames outside the item.
- Write "Full-CI" in new text.
- Times in GMT+1 (Budapest).
- Draft PR per change.
- Releases are tag-based (since WP5): merging publishes nothing; v28.0 needs MARKETING_VERSION
  "28.0" and a pushed tag.
