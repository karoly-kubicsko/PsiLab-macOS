# ΨLab 28.0 – WP7 (terminology, constants, masses, nuclear-motion assignments): summary and open items

Repository: karoly-kubicsko/PsiLab-macOS, base `main`.
Reference: [`docs/reviews/2026-12-review-v27.0.md`](../2026-12-review-v27.0.md) (read-only; findings R-18, R-20,
R-28, R-29, R-33, R-34; Section 8, WP7).

**Status.** This note describes `main` at 2fc873e, the merge of PR #90, 10 December 2026, 22:52. All times are
GMT+1 (Budapest).

**File and type names.** Names below are those on `main` after WP9 (PR #83, merged 10 Dec, 18:18; MacQC → PsiLab)
and WP8 (R-30). WP7 was merged before both, so its commits, PR descriptions and CI runs use the old names:

| In WP7 (PRs #76, #77) | Now |
|------------------------|-----|
| `backend/include/macqc/constants.h` | `backend/include/psilab/constants.h` |
| `app/MacQC/…` (e.g. `Formatting.swift`, `MacQCEngine.swift`) | `app/PsiLab/…` (`Formatting.swift`, `PsiLabEngine.swift`) |
| `backend/tests/test_macqc.cpp` | `backend/tests/test_psilab_core.cpp` |
| `kMass18O` in `backend/src/nuclear_motion.cpp` | `nuclear_mass::k18O` in `backend/include/psilab/constants.h` (WP8, R-30) |

**Context.** You are working on ΨLab. WP7 of the review of 27.0 is finished. It was done in two pull requests, both
merged into `main`:

- **7a**: #76, merged 9 Dec 2026, 13:57 (merge commit `12411f9`).
- **7b**: #77, merged 10 Dec 2026, 07:38 (merge commit `062fe6b`).

Below: what was corrected, what worked at once and what needed a second attempt, and what is still open. Use it as
the starting point for any follow-up. Do not redo finished items.

Ground rules that still apply:
- No new citations in the UI or the output (text and JSON).
- No references to the original nuclear program (its name, `npar`, its files) in the UI or the output either.
  Comments, the README and reports may mention it.
- Do not edit the review document.

---

## 1. Corrections made

### 7a: R-28, "Full CI" → "Full-CI" (PR #76, six commits)

The rename was done in six ordered commits so that the tests stayed green at every step:
1. the tests accept both spellings;
2. backend and CLI strings;
3. the app;
4. the docs;
5. the comments;
6. the tests accept only the new spelling.

Counts (`git grep -o`, outside `third_party/`):

| String | Before (main `c225bd2`) | After |
|---|---|---|
| "Full CI" | 464 in 81 files | 17 in 3 files: 15 in the read-only review, 2 intentional exceptions |
| "FULL CI" | 12 in 5 files | 6 in 2 files: 5 in the review, 1 exception |
| "Full-CI" | 207 in 28 files | 647 in 90 files |
| "FULL-CI" | 1 in 1 file | 8 in 5 files |

The intentional exceptions are (on `main` at 2fc873e still the only code occurrences; outside the review, the old
spelling otherwise appears only as a quotation in the handover notes in `docs/reviews/handover/`):
- `app/PsiLab/PsiLabEngine.swift`, `OldResultsFile.oldFullCI`: reads results files written by 17.0–27.0.
- `backend/tests/test_psilab.cpp`, `old_spelling`: the input alias `method = Full CI` still parses, and this is
  tested.
- `backend/tests/test_psilab_core.cpp`, `old_upper`: checks that the old spelling is absent from reports.

### 7b: R-18, R-20, R-29, R-33, R-34 (PR #77)

**R-33, CODATA 2018 in one place per language.**
- C++: `backend/include/psilab/constants.h`, namespace `codata2018`. Swift: `Units` in `app/PsiLab/Formatting.swift`.
  Each value has a comment.
- Definitions and inline literals of a₀, E_h (cm⁻¹, eV), m_u/m_e, m_p/m_e and α went from 19 in 11 files (CODATA 2022
  and 2018 mixed) to 10 in 2 files.
- The nuclear-motion module now uses m_u/m_e = 1822.888486209; it used 1822.8883, the original program's value.
- The CVRQD potential keeps its own fitted constants on purpose. `cvrqd.cpp:695` is unchanged.

**R-29, isotopes.**
- 20 wrong isotope labels were corrected; a test now checks all 118.
- The comment says the table covers Z = 1–118.
- The app's ion masses H … Ar are now the backend's AME 2020 values. 14 of 18 had differed, the largest by
  1.9·10⁻⁷ u (¹¹B).

**R-18, ¹⁸O.** The ¹⁸O mass changed from 17.999161 u (the atomic mass) to 17.9947710 u (the nuclear mass). On the
converged grid the H₂¹⁸O levels rise by 0.029–0.075 cm⁻¹ and the band origins by 0.013–0.046 cm⁻¹. (WP8 later moved
the constant to `nuclear_mass::k18O`.)

**R-20, level assignments.**
- Every level with an eigenvector is labelled with (v₁ v₂ v₃), J_KaKc and ortho/para. The labels appear in the
  output file, the CLI summary, the JSON (`assignment`) and the app's level table.
- A K block is named only by its K range. `npar` was removed from the app's sidebar caption.
- `jmax` and the aliases `j`, `npar` and `parity_block` are kept.
- Block K = 0 … J holds Kc ≡ J (mod 2); for J = 1 that is 1₀₁ and 1₁₁. Block K = 1 … J holds 1₁₀.

**R-34, small items.**
- `basis.cpp`: a comment was corrected.
- `optimizer.cpp`: the initial analytic Hessian is labelled with its reference ("analytic UHF/ROHF Hessian"). There
  is a new test.
- `cc_amplitude_tol`: documented, not unified: 1e-8 for single points, 1e-9 in derivative jobs.
- App: the hydrogen-like atom and H₂⁺ have their own error messages.
- Dead Swift code removed: `effectiveSPMethod`, `effectiveSPBasis`, `unitSymbol`, `latexTitle`.
- The nuclear-motion parser refuses a unit on the energy tolerances, and integers outside the `int` range.
- README: the stale section "Version 5.0 (next version)" was renamed "Version 5.0 in detail", not deleted.

**Validation of the results.**

H₂¹⁶O on the converged Radau grid (ns1 = 20, np = 24), all in cm⁻¹:
- ZPE 4638.305272, ν₂ 1595.075112, ν₁ 3657.048242, ν₃ 3755.727332;
- 1₀₁ 23.7953 (ortho), 1₁₁ 37.1377 (para), 1₁₀ 42.3723 (ortho);
- all 40 lowest J = 0 levels carry their known labels;
- the J = 3 labels and the D₂O spins are correct.

J = 1 test: the original program computes only the block K = 1 … J. ΨLab's block K = 1 … J matches all of its 24
levels to 1.1·10⁻⁵ cm⁻¹. The union of both blocks is checked against the known levels 1₀₁, 1₁₁ and 1₁₀.

**Numbers that changed** (27.0 → 28.0):
- H₂¹⁶O ZPE 4638.305505 → 4638.305272 cm⁻¹. ν₂, ν₁ and ν₃ each fall by 0.8–1.8·10⁻⁴ cm⁻¹ (R-33, m_u/m_e).
- H₂¹⁸O ZPE on the converged grid 4623.293485 → 4623.322412 cm⁻¹ (R-18 and R-33 together).
- Geometries given in Å are 6.8·10⁻¹⁰ relative shorter in bohr (R-33). For H₂ at 0.74144 Å,
  R = 1.4011185388 → 1.4011185378 bohr, and the Full-CI/aug-cc-pVDZ energy is −1.1646244795 → −1.1646244794 E_h.
- App H₂O preset: E_nn 9.1949648480 → 9.1949648542 E_h. App HeH⁺/STO-3G with Szabo–Ostlund off:
  −2.8418364791 → −2.8418364790 E_h.
- All PySCF reference files were regenerated with the pinned PySCF 2.15.1. Total energies changed by at most
  4.6·10⁻¹¹ E_h.

The PR #77 description lists every changed value.

**Final CI** on `42470c0` (the last head of PR #77), all green:
- backend run #532: Linux ctest 35 of 35, build-and-test-macos, and every PySCF `--check` step;
- app run #444: 101 XCTests, and 337 UI smoke assertions with 0 failures.

Locally: 0 warnings with `-Wall -Wextra`; ctest 35 of 35 (9562 checks).

---

## 2. What worked at once, and what needed a second attempt

**Worked at once:**
- The whole of 7a. CI was green on the first run.
- The constants, labels, masses and assignment code in 7b. The Linux build and all C++ tests were green locally
  before the first push.

**Needed a second attempt.** Each was found by CI and fixed in its own commit.
1. **Order of the reference regeneration** (`3b0add4`). `pyscf_frequency_reference.py` reads its geometries from
   `optimization_reference.json`, but the frequencies had been regenerated first. The pyscf-reference job failed:
   H₂/aug-cc-pVTZ was off by 5.7·10⁻³ cm⁻¹. After recomputing, the H₂ frequency is 4463.445 cm⁻¹ (27.0: 4463.451).
   The change comes from a 4·10⁻⁷ Å shift of geomeTRIC's optimised R, which is within its thresholds.
2. **Tests that pinned bohr-dependent values** (found only on macOS; Swift and UI tests cannot run on Linux):
   - XCTest `testUHFOpenShellUMP2` pinned R of O₂ to 10⁻¹² bohr (`cb98e62`).
   - UI smoke shard 2 pinned the H₂O nuclear repulsion (`e03d928`).
   - UI smoke shard 4 pinned the HeH⁺/STO-3G energy (`42470c0`). The app passes these presets as Cartesian
     coordinates in Å, so the bohr change reaches the last printed digit.
3. **Assignment algorithm.** The first versions mislabelled (0 5 0), (0 8 0), (0 5 1) and the local-mode polyad.
   Bend ladders, polyad filling and the H–H exchange symmetry fixed this before the PR was opened.

**Not a code problem.** Several macOS CI jobs were cancelled because GitHub had no macOS arm64 runners ("job was not
acquired"). They passed after re-runs.

**An error outside the repository.** In the working session it was once stated that `parity = 0` gives 1₀₁ and
1₁₀. That is wrong: it gives 1₀₁ and 1₁₁. The README, the tests and the PR were correct.

---

## 3. Open items (checked against `main` at 2fc873e)

1. **`examples/outputs/h216o-j10-radau-ns1-50-np-50.out` was not regenerated.** It takes 10 h on 12 threads and is a
   version-stamped 22.0 output. Its levels would fall by about 2–6·10⁻⁴ cm⁻¹, and it has no assignment columns.
2. **The other archived example outputs were left as they are:** `h2o-ccsd-opt-freq.out` (13.0) and
   `h2-fullci-…optfreqsp.out` (16.0, which still prints R = 1.4011185388 bohr).
3. **FCI reference LiH aug-cc-pVTZ** in `backend/tests/data/fci_reference.json` is still at the 27.0 geometry
   (R = 3.0139241982 bohr, computed with PySCF 2.15.0). The run takes over 2 h. The expected change is about
   10⁻¹¹ E_h, and no test or CI run reaches this case. The script's case LiH aug-cc-pCVTZ (11 M determinants) has
   never been stored.
4. **Limits of the assignments:**
   - In Jacobi coordinates there is no exchange symmetry. From v₁ + v₃ = 3 on, v₁ and v₃ of the local-mode pairs
     can be swapped.
   - For J > 0 the vibrational quanta are the rounded spreads, which are reliable only for the lower bands.
   - The labels are approximate by design, and this is documented in the README.
5. **`cc_amplitude_tol`** is documented but not unified: 1e-8 for single points (`molecular.cpp`), 1e-9 in derivative
   jobs. Decide whether one value is wanted.
6. **README "Version 5.0 in detail".** R-34 asked about the stale "Version 5.0 (next version)" section. It was
   renamed rather than deleted, because it holds the only 5.0 verification table and the comparison with
   experiment. Confirm or delete.
7. **Version string.** `kProgramVersion` in `backend/include/psilab/jobs.h` is still "27.0", so outputs print
   "ΨLab 27.0" (for example the regenerated `examples/outputs/water-radau-small.out`). The 28.0 bump was not part of
   WP7.
8. **Outside WP7, seen in CI:** GitHub warns that Node.js 20 is deprecated for `actions/checkout@v4`,
   `actions/setup-python@v5` and `actions/upload-artifact@v4`; the workflows still use these versions.

---

## 4. Lessons for the next work package

- When a physical constant changes, search the Swift tests and `xcode/ci/ui_smoke.sh` for pinned values that depend
  on it. Check app presets given in Å in particular. Linux CI cannot catch these.
- Regenerate the reference scripts in dependency order: optimisation before frequencies.
- Expect macOS runner shortages. A "not acquired" job is not a test failure; re-run it.
