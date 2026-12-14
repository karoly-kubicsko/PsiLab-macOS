# ΨLab 28.0 – WP3 (QCI definitions, independent references, tolerances): status and open items

Repository: karoly-kubicsko/PsiLab-macOS, base `main`.
Reference: [`docs/reviews/2026-12-review-v27.0.md`](../2026-12-review-v27.0.md) (Appendix A; findings R-06, R-07 and R-32; Section 8, WP3). Line numbers in the review refer to commit 9a4d316.

This document describes `main` at d8cae55 (10 December 2026, 22:15 GMT+1, Budapest).

> **Note added 14 December 2026 (B5 of [`open-issues.md`](../open-issues.md)):** the statements below that
> macOS CI on `main` is unconfirmed after WP9 (Results, and open item 1) are superseded. Backend
> run 561 (48647095973, commit 5894939, which contains the WP9 merge e615342) passed
> build-and-test, build-and-test-macos and pyscf-reference (10 December 2026, 22:04–22:54 CET).
> The rest of this report is unchanged.

File and test names below are those on `main` after WP9 (PR #83, MacQC → PsiLab). WP3 itself was merged before that rename, under the old names:

| Old name (as merged) | Current name |
|---|---|
| `backend/include/macqc/so_methods.h` | `backend/include/psilab/so_methods.h` |
| `macqc_so_tests` | `psilab_so_tests` |
| `macqc_rhf_tests` | `psilab_rhf_tests` |
| `MACQC_TEST_DATA_DIR` | `PSILAB_TEST_DATA_DIR` |

All times are GMT+1 (Budapest).

## History

- **WP3 code, tests and README:** PR #69, merged on 7 December 2026 at 10:49 (merge commit 006a78b, last commit c2d775f).
  - CI on c2d775f passed: build-and-test (Linux, 50 min of the 60-min limit of the time), build-and-test-macos (37 min) and pyscf-reference (34 min).
- **Later work packages that touched WP3 files** (none removed a WP3 test or check):
  - **WP4 (PR #70, 8 Dec 20:10; R-08–R-11, R-31):** CI hygiene and job time limits.
    - The Linux build-and-test limit is now **90 min**, pyscf-reference and macOS 60 min.
    - Python 3.12, with pinned packages in `reference/requirements-ci.txt`: pyscf 2.15.1, geomeTRIC 1.1.1, NumPy, SciPy and h5py.
    - `test_rhf.cpp` counts its run and skipped cases (`test_limits.h`), and size limits that do not parse are errors.
  - **WP7a (PR #76, 9 Dec 13:57; R-28):** "Full CI" → "Full-CI" everywhere, including the error text `Full-CI: invalid number of electrons` in `ci.cpp`.
  - **WP7b (PR #77, 10 Dec 07:38; R-33):** CODATA 2018 constants, a₀ = 0.529177210903 Å (27.0 and WP3 used 0.529177210544 Å).
    - `reference/so_brute_force.py` (constant `BOHR`), `backend/tests/data/so_reference.json`, `rhf_reference.json` and `example_values.txt` were regenerated.
    - The nuclear-motion values in `example_values.txt` changed, e.g. ZPE 4638.305505 → 4638.305272 cm⁻¹.
  - **WP8 (PR #78, 10 Dec 11:11; R-26, R-30):** shared helpers, and the thread count is passed per job. `so::Engine` now takes `resolve_threads(opt.threads)` instead of the global `set_tensor_threads`; there is no change to the equations.
  - **WP9 (PR #83, 10 Dec 18:18):** rename only.
- **Last CI on `main` (WP9 merge e615342, run 48602404736):**
  - build-and-test (Linux) passed in 40 min (36/36 ctest; `psilab_so_tests` 461 s, `psilab_rhf_tests` 8 s, the three `psilab_example*` tests passed).
  - pyscf-reference passed, including `so_brute_force.py --check`.
  - build-and-test-macos was **cancelled** after 15 min; its log is no longer available, so the cause is unknown.
  - The last run with all three jobs green is c8714b1 (WP8 merge).
  - Runs for the README and handover merges (#79–#86) were cancelled by later pushes or were still queued when this was written.

## Findings corrected

The new tests were first confirmed to fail on the unchanged library (test-first): before the fix, only QCISDTQ failed, in 6 of the 16 cases.

1. **R-06 – QCISDTQ had ½(H̄T₂²)_C in the quadruples equation (maintainer decision: remove it).**
   - **Source, read in the papers:** the quadratic term of the quadruples equation is (H̄T₂T₄)_C alone (Cremer and He, Theor. Chim. Acta 88 (1994) 47, Eq. (83); Chem. Phys. Lett. 222 (1994) 40, Eq. (13)). The papers agree with the review.
   - **Fix:** `backend/src/so_methods.cpp`, the `included` lambda. The citations are in `backend/include/psilab/so_methods.h` and the README (definition of QCI-n; 28.0 entry, "Work package WP3").
   - **Effect** (H₂O/STO-3G; O 0 0 0; H 0.77 0.05 0.59; H −0.72 −0.03 0.64 Å; RHF, all electrons):

     | Quantity | 27.0 constants (WP3) | CODATA 2018 (stored now) |
     |---|---|---|
     | QCISDTQ before (9a4d316) | −75.016203683701 | — |
     | QCISDTQ after | −75.016166414162 | −75.016166414010 |
     | Full-CI | −75.016182853416 | −75.016182853264 |

     - The removed term was −3.727 × 10⁻⁵ E_h.
     - QCISDTQ now lies 1.64 × 10⁻⁵ E_h above Full-CI instead of 2.08 × 10⁻⁵ E_h below.
     - Other cases changed by −5.04 × 10⁻⁴ (stretched H₂O) down to −8.7 × 10⁻⁹ E_h (LiH/6-31G); OH has no quadruples.
   - **Definitions confirmed, unchanged:**
     - QCISD and QCISD(T): Pople, Head-Gordon and Raghavachari, J. Chem. Phys. 87 (1987) 5968. The factor 2 in the singles–triples term follows Gauss and Cremer, Chem. Phys. Lett. 163 (1989) 549, Eq. (1).
     - QCISDT: Cremer and He, TCA Eqs. (79)–(82).

2. **R-07 – the references were not independent of the implementation.**
   - **Fix:** `reference/so_brute_force.py` was rewritten. It evaluates every method from its published definition as matrix algebra over all determinants (Slater–Condon Hamiltonian, sparse excitation operators), with no term list from `so_equations.py` or `so_methods.cpp`.
     - **MPn:** Rayleigh–Schrödinger perturbation theory to 5th order, H₀ = Σ ε n. For ROHF, semicanonical orbitals with H₀ = f_oo + f_vv; the code confirmed this is ΨLab's partitioning.
     - **CI-n:** the root with the largest reference weight.
     - **CC-n:** e^(−T) H e^T.
     - **QCI-n:** Cremer–He Eqs. (79)–(83) and (92), with connected parts as commutators. QCISD is also solved in the unlinked form of Pople et al.; the two agree to 3.9 × 10⁻¹² E_h.
     - **(T):** f = 1 for CCSD(T); f = 2 for QCISD(T) and CISD(T).
     - **ROHF-QCI:** ⟨S|H̄|0⟩ = f_ai is kept and E = ⟨0|H̄(T₁ + T₂)|0⟩.
   - **Self-checks against PySCF 2.15.1** (largest |difference| 8.7 × 10⁻¹³ E_h):
     - Full-CI;
     - MP2, UMP2 and ROMP2 (`mp.ROMP2`, 5.7 × 10⁻¹⁴);
     - CISD;
     - CCSD and UCCSD (for ROHF: UCCSD on the semicanonical ROHF orbitals);
     - CCSD(T).
   - **Data:** `backend/tests/data/so_reference.json` has 16 cases, with RHF, UHF and ROHF cases for each family (MPn, CI-n, QCI-n, CC-n, (T)).
   - **CI:** a pyscf-reference step runs `so_brute_force.py --check`.
   - **New tests in `backend/tests/test_so_methods.cpp`:**
     - **Energies:** every method and the MP orders E(2)–E(5) against the reference. Largest deviation 2.2 × 10⁻¹² E_h (Linux, measured with the 27.0 constants).
     - **Exactness:** CI-n = CC-n = Full-CI for 2, 3 and 4 electrons with RHF, UHF and ROHF (8 cases; ≤ 4.5 × 10⁻¹⁴ E_h). QCI-n is not exact, as Cremer and He (TCA p. 63) state; its deviation is printed, e.g. QCISDTQ −1.8 × 10⁻⁷ E_h for LiH RHF.
     - **Size consistency at 100 Å:**
       - QCISD, QCISD(T), QCISDT and QCISDTQ are asserted to 1e-10 E_h; measured ≤ 1.7 × 10⁻¹¹ E_h, which is the SCF's own error. Pairs: FH⋯H₂ RHF, OH⋯H₂ UHF and ROHF; STO-3G.
       - CISD and CISD(T) are printed only (+6.3 to +6.7 × 10⁻⁴ E_h).
   - **ROHF:** ROMP2–ROMP5 (order by order), ROHF-CI-n, ROHF-QCI-n, ROHF-CC-n and ROHF-(T) agree with the reference to 2.2 × 10⁻¹² E_h.

3. **R-32 – tolerances looser than claimed, or no value checks at all.**
   - **`test_so_methods.cpp`:** 2e-8 → **1e-11 E_h** (measured 2.2 × 10⁻¹²). The README claim "1e-12" was changed to "1e-11".
   - **`test_rhf.cpp`:** the virial check (2 ± 5e-3) was replaced by the kinetic energy against PySCF to 1e-8 E_h (largest deviation 7.3 × 10⁻⁹). It needs the tight SCF of the test helper (orbital gradient 1e-9). `pyscf_rhf_reference.py` stores kinetic energies for the cases up to 130 functions.
   - **`psilab_example*`:** these tests now compare output values with `backend/tests/data/example_values.txt` (checker `backend/tests/example_values.cmake`, integer arithmetic in units of 1e-10) instead of the exit status alone:
     - HeH⁺ E_HF and Full-CI (2e-8);
     - H₂O E (2e-9) and kinetic energy (1e-7);
     - H₂¹⁶O ZPE, ν₁, ν₂ and ν₃ (1e-4 cm⁻¹).

## Verification at merge time (Linux, GCC 13.3; CI)

- **Build and tests:** no `-Wall -Wextra` warnings; 35/35 ctest; all 9 "Terminal version" steps of `backend.yml`; all 19 PySCF reference checks.
- **Appendix A.4 values unchanged at merge time:**
  - NH₂ UHF/6-31G\* frequencies 1711.08, 3607.47 and 3708.05 cm⁻¹;
  - linear CO₂ 656.56 (×2), 1407.46 and 2374.50 cm⁻¹, ZPE 0.01160745 E_h;
  - RHF H₂O/cc-pVDZ −76.02679 E_h;
  - the 12 Radau levels identical to every printed digit.
  
  WP7b later moved the nuclear-motion anchors by design (CODATA 2018).
- **Examples:** no example uses QCISDTQ, so none was regenerated.

## Not achieved, or achieved in part

1. **H₂O/6-31G QCISDTQ before/after:** not computed. The dense spin-orbital engine needs about 26.8 GB, the machine had 15 GB, and the determinant space has 1.66 × 10⁶ determinants.
2. **CISD(T) has no primary literature source.** ΨLab's CISD(T) is the QCISD(T) formula with CISD coefficients in intermediate normalisation (f = 2), documented as ΨLab's own definition. The README statement that Psi4's fnocc also uses f = 2 was not verified.
3. **Published RMP2/ROMP2 values were not reproduced** (the papers were not accessible). PySCF's ROMP2 was used instead. ROMP3–ROMP5 are checked only against the determinant-space reference.
4. **Exactness gaps:**
   - A closed-shell 3-electron case does not exist.
   - Triplet H₂ (no β electrons) is compared only with the reference's Full-CI, because ΨLab's determinant Full-CI refuses n_β = 0 (`backend/src/ci.cpp`, `run_fci_determinants`).
5. **Coverage reduced for the 60-min CI limit of the time:**
   - CCSDTQ is skipped for the stretched H₂O (RHF), CH₂ (ROHF) and H₂O⁺ (ROHF) in `test_energies` (each about 2 min).
   - CI-n and CC-n of the ≤4-electron cases run only in `test_exactness`.
   - The RHF size-consistency pair is FH⋯H₂ instead of H₂O⋯H₂ (QCISDTQ of the dimer: 129 s).
   - The LiH/6-31G quadruples (CISDTQ, CCSDTQ, QCISDTQ) have been skipped since before WP3.
6. **macOS:** the deviation under Apple clang and Accelerate was never quantified. ctest prints the "largest |PsiLab − reference|" line only on failure.
7. **The 1e-11 tolerance was measured with the 27.0 constants.** After WP7b the stored data and ΨLab use the same CODATA 2018 bohr and CI passes, but the largest deviation was not re-measured.

## Open items

Status for the review session that collects WP1–WP9; the order follows priority.

1. **macOS CI on `main` is unconfirmed after WP9.** The macOS job of run 48602404736 was cancelled, and its cause is unknown (not necessarily WP3). Re-run backend on the current `main` and confirm all three jobs are green.
2. **Restore the reduced coverage.** The Linux limit is now 90 min and the job took 40 min, with `psilab_so_tests` at 461 s.
   - Re-enable CCSDTQ for the stretched H₂O, CH₂ ROHF and H₂O⁺ ROHF (+ about 6 min on CI).
   - Consider H₂O⋯H₂ for RHF size consistency (+ about 2 min).
   - Measure `psilab_so_tests` before and after, and keep the job below about 60 min.
3. **README is inconsistent with the stored data after WP7b.**
   - The WP3 note gives the H₂O/STO-3G values with the 27.0 bohr, while `so_reference.json` now holds the CODATA 2018 values (QCISDTQ −75.016166414010, Full-CI −75.016182853264 E_h; difference 1.5 × 10⁻¹⁰ E_h). Either state in the note that the values use the 27.0 constants, or update them. The term size −3.727 × 10⁻⁵ E_h is unaffected.
   - The WP7 note says the CODATA change moves "the total energies of the reference cases by ≤ 5·10⁻¹¹ E_h". In `so_reference.json` the largest change is 5.9 × 10⁻¹⁰ E_h (stretched H₂O SCF), and 1.5 × 10⁻¹⁰ for H₂O-C1 QCISDTQ and Full-CI. The sentence should be qualified or corrected (owner: WP7).
4. **Re-measure the tolerances after WP7b and WP8 on Linux and macOS.**
   - Print the "largest |PsiLab − reference|" line in a CI step, or run `psilab_so_tests energies` directly in CI.
   - Confirm that 1e-11 E_h keeps a margin of at least 2 on both platforms.
5. **Full-CI without β electrons** (`ci.cpp`, `run_fci_determinants`): allow n_β = 0 (and n_α = 0), then test triplet H₂ against ΨLab's own Full-CI in `test_exactness`.
6. **H₂O/6-31G QCISDTQ** on a machine with at least 32 GB, to complete the R-06 before/after table.
7. **Literature:**
   - a primary source for CISD(T), or a short statement in the README that it is ΨLab's definition (the README now cites only Psi4's fnocc);
   - verify the Psi4 fnocc factor 2;
   - a published RMP2 value that can be reproduced (Knowles et al.).
8. **`psilab_example_h2o` kinetic-energy tolerance (1e-7 E_h):** loose because the example runs at the default SCF threshold (orbital gradient 1e-7). Tighten it if the example input gets a tighter threshold.
9. **`rhf-full` (manual job, up to 400 functions):** uses the tight SCF of the test helper since WP3. Its run time against the 180-min limit has not been measured since then.

## How to verify on `main`

- **Build and test:**
  - `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel`
  - `ctest --test-dir build --output-on-failure`
- **WP3 groups:** `PSILAB_BASIS_DIR=$PWD/basis ./build/psilab_so_tests energies exact size`. Expect:
  - 0 failures;
  - "largest |PsiLab - reference| … (tolerance 1e-11)";
  - "exactness cases in so_reference.json: 8";
  - QCI size-consistency errors around 1e-11 E_h.
- **Reference:** `python3 -m pip install -r reference/requirements-ci.txt`, then `python3 reference/so_brute_force.py --check` (Python 3.12). Expect "all checks passed", with 16 cases recomputed in about 20 s.
- **Rules:**
  - Change nothing outside the item being worked on, and write the test before the fix.
  - Keep the Appendix A.4 values; for the nuclear-motion anchors, use the CODATA 2018 values of WP7b.
  - No citations in the app or the program output (rule A.1.8); keep them in code comments, the README and the review.
