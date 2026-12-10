# ΨLab 28.0, WP3 (R-06, R-07, R-32): handover prompt

Repository `karoly-kubicsko/PsiLab-macOS`. WP3 was merged into `main` on 07.12.2026 at 10:49 (GMT+1, Budapest) as PR #69 (merge commit 006a78b). This prompt records:
- what WP3 changed;
- which corrections succeeded;
- what was not achieved;
- what remains open.

It describes `main` as of 10.12.2026, after the WP7a and WP7b merges. Write in a scientific and professional style, give times in GMT+1 (Budapest) and write "Full-CI".

## 1. What WP3 changed

### R-06: QCISDTQ definition (maintainer decision)
- **Fix:** removed ½(H̄T₂²)_C from the quadruples equation (`backend/src/so_methods.cpp`, the `included` lambda). The quadratic term is now (H̄T₂T₄)_C alone, as in:
  - Cremer and He, Theor. Chim. Acta 88 (1994) 47, Eq. (83);
  - Cremer and He, Chem. Phys. Lett. 222 (1994) 40, Eq. (13).
  
  The papers were read and agree with the review's summary.
- **Documentation:** the citations were added to `backend/include/macqc/so_methods.h` and to the README definition of QCI-n. The README's 28.0 section has a WP3 note.
- **Effect** (H₂O/STO-3G; O 0 0 0; H 0.77 0.05 0.59; H −0.72 −0.03 0.64 Å; RHF, all electrons; 27.0 constants):

  | Quantity | Energy (E_h) |
  |---|---|
  | QCISDTQ before (9a4d316) | −75.016203683701 |
  | QCISDTQ after | −75.016166414162 |
  | Full-CI | −75.016182853416 |

  - The removed term was −3.727 × 10⁻⁵ E_h.
  - QCISDTQ now lies 1.64 × 10⁻⁵ E_h above Full-CI; before the fix it lay 2.08 × 10⁻⁵ E_h below.
  - Other cases changed by −5.04 × 10⁻⁴ (stretched H₂O) down to −8.7 × 10⁻⁹ E_h (LiH/6-31G).
- **Pre-fix check:** the new tests, run against the unfixed code, failed only for QCISDTQ (6 cases). Every other energy agreed to 2.2 × 10⁻¹² E_h.

### R-07: independent reference and new tests
- **`reference/so_brute_force.py` rewritten.** It evaluates every method from its published definition with matrices over all determinants (Slater–Condon Hamiltonian, sparse excitation operators). It reuses no terms from `so_equations.py` or `so_methods.cpp`.
  - **MPn:** Rayleigh–Schrödinger perturbation theory to 5th order. H₀ = Σ ε n; for ROHF, semicanonical orbitals with H₀ = f_oo + f_vv, which the code confirmed is ΨLab's partitioning.
  - **CI-n:** the root with the largest reference weight.
  - **CC-n:** e^(−T) H e^T.
  - **QCI-n:** Cremer–He Eqs. (79)–(83) and (92), with connected parts evaluated as commutators. QCISD is also solved in the unlinked form of Pople, Head-Gordon and Raghavachari (1987).
  - **ROHF-QCI:** ⟨S|H̄|0⟩ = f_ai is kept and E = ⟨0|H̄(T₁ + T₂)|0⟩.
  - **(T):** f = 1 for CCSD(T); f = 2 for QCISD(T) and CISD(T).
- **Self-checks against PySCF 2.15.1** (Full-CI, MP2/UMP2/ROMP2, CISD, CCSD/UCCSD, CCSD(T)): largest |difference| 8.7 × 10⁻¹³ E_h.
- **Reference data:** `backend/tests/data/so_reference.json` has 16 cases, with RHF, UHF and ROHF cases for every family (MPn, CI-n, QCI-n, CC-n, (T)).
- **CI:** a new pyscf-reference step runs `so_brute_force.py --check`.
- **New tests in `backend/tests/test_so_methods.cpp`:**
  - **Energies:** every method and every MP order compared with the reference.
  - **Exactness:** CI-n = CC-n = Full-CI for 2, 3 and 4 electrons with RHF, UHF and ROHF (8 cases). The QCI-n deviation from Full-CI is printed, not asserted.
  - **Size consistency at 100 Å:** asserted for QCISD, QCISD(T), QCISDT and QCISDTQ; printed for CISD and CISD(T).

### R-32: tolerances
- **Spin-orbital methods vs reference:** 2e-8 → **1e-11 E_h**; measured on Linux 2.2 × 10⁻¹² E_h. The README claim of 1e-12 was corrected to 1e-11.
- **Size consistency:** 1e-10 E_h; measured 1.7 × 10⁻¹¹ E_h, which is the SCF's own error.
- **`test_rhf.cpp`:** the virial check (2 ± 5e-3) was replaced by a kinetic-energy comparison with PySCF to 1e-8 E_h (largest deviation 7.3 × 10⁻⁹). This needs tight SCF convergence in the test helper. `pyscf_rhf_reference.py` now stores kinetic energies for cases up to 130 functions.
- **`psilab_example*` tests:** they now compare key output values with stored values (`backend/tests/example_values.cmake`, `backend/tests/data/example_values.txt`), not just the exit status:
  - HeH⁺: E_HF and Full-CI;
  - H₂O: E and kinetic energy;
  - H₂¹⁶O nuclear motion: ZPE, ν₁, ν₂ and ν₃.

## 2. Corrections that succeeded (verified)

- **R-06 fix:** applied. The determinant-space reference reproduces the new QCISDTQ energies exactly; no other energy changed.
- **Definitions confirmed:**
  - QCISD and QCISD(T): Pople, Head-Gordon and Raghavachari, J. Chem. Phys. 87 (1987) 5968. The factor 2 in the singles–triples term of QCISD(T) follows Gauss and Cremer, Chem. Phys. Lett. 163 (1989) 549, Eq. (1).
  - QCISDT: Cremer and He, Theor. Chim. Acta 88 (1994) 47, Eqs. (79)–(82).
- **Exactness:** CI-n = CC-n = Full-CI to within 4.5 × 10⁻¹⁴ E_h in all 8 cases.
- **QCI-n is not exact (printed):** QCISDTQ is −1.8 × 10⁻⁷ E_h from Full-CI for LiH RHF and +2.1 × 10⁻⁸ for triplet LiH ROHF, confirming Cremer and He, TCA p. 63.
- **Size consistency:**
  - QCI methods: errors 0.8–1.7 × 10⁻¹¹ E_h (FH⋯H₂ RHF, OH⋯H₂ UHF and ROHF).
  - CISD and CISD(T): +6.3 to +6.7 × 10⁻⁴ E_h (not size-consistent, as expected).
- **ROHF:**
  - ROMP2–ROMP5, ROHF-CI-n, ROHF-QCI-n, ROHF-CC-n and ROHF-(T) agree with the reference to 2.2 × 10⁻¹² E_h.
  - ROMP2 agrees with PySCF `mp.ROMP2` to 5.7 × 10⁻¹⁴ E_h; ROHF-CCSD and CCSD(T) agree with UCCSD and UCCSD(T) on the semicanonical ROHF orbitals to 8.7 × 10⁻¹³ E_h.
- **Validation:**
  - Linux (GCC 13.3) replay: no `-Wall -Wextra` warnings; 35/35 ctest; all 9 "Terminal version" steps; all 19 PySCF checks.
  - CI on the PR head: Linux, macOS (Apple clang, Accelerate) and pyscf-reference all green.
  - Appendix A.4 anchors unchanged: NH₂ UHF frequencies 1711.08, 3607.47 and 3708.05 cm⁻¹; linear CO₂ 656.56 (×2), 1407.46 and 2374.50 cm⁻¹ with ZPE 0.01160745 E_h; RHF H₂O/cc-pVDZ −76.02679 E_h; the 12 Radau levels identical to every printed digit.
  - No example uses QCISDTQ, so none was regenerated.

## 3. Not achieved, or achieved only in part

1. **H₂O/6-31G QCISDTQ before/after:** not computed. ΨLab's dense spin-orbital engine needs about 26.8 GB, the machine had 15 GB, and the determinant space has 1.66 × 10⁶ determinants.
2. **CISD(T) has no primary literature source.** ΨLab's CISD(T) is the QCISD(T) formula with CISD coefficients in intermediate normalisation (f = 2). It is documented as ΨLab's own definition; the README cites Psi4's fnocc, which was not verified.
3. **Published RMP2/ROMP2 values were not reproduced** (the papers were not accessible). PySCF's ROMP2 was used instead. ROMP3–ROMP5 are checked only against the determinant-space reference.
4. **Exactness gaps:**
   - A closed-shell 3-electron case is impossible.
   - Triplet H₂ (no β electrons) is compared only with the reference's Full-CI, because ΨLab's determinant Full-CI refuses n_β = 0 (`backend/src/ci.cpp`, "invalid number of electrons"). This was not changed, being outside WP3.
5. **Coverage reduced to fit the CI time limit of the time (Linux job 60 min; it took 50 min):**
   - CCSDTQ is skipped for the stretched H₂O (RHF), CH₂ (ROHF) and H₂O⁺ (ROHF) in `test_energies`.
   - CI-n and CC-n of the ≤4-electron cases run only in `test_exactness`.
   - The RHF size-consistency pair is FH⋯H₂ instead of H₂O⋯H₂ (whose QCISDTQ takes 129 s).
   - The LiH/6-31G quadruples (CISDTQ, CCSDTQ, QCISDTQ) were already skipped before WP3, and are still skipped in both tests.
6. **macOS deviation:** not quantified. The CI log shows only that the test passed at 1e-11.

## 4. Open items

1. **Restore the dropped coverage.** WP R-31 later raised the Linux `build-and-test` limit to 90 min, and the latest green `main` run took 37 min. Re-enable CCSDTQ for the three skipped cases and consider H₂O⋯H₂ for size consistency again. Measure `macqc_so_tests` before and after.
2. **README WP3 note is out of date with the stored data.** WP7b (R-33, CODATA 2018 constants) regenerated `so_reference.json`. H₂O-C1 now has QCISDTQ −75.016166414010 and Full-CI −75.016182853264 E_h, about 1.5 × 10⁻¹⁰ E_h from the values in the note. Decide whether the note keeps the 27.0-constant values with a remark, or is updated. The before/after difference (−3.727 × 10⁻⁵ E_h) is unaffected.
3. **Full-CI without β electrons** (`ci.cpp`): support n_β = 0, then test triplet H₂ against ΨLab's own Full-CI.
4. **H₂O/6-31G QCISDTQ** on a machine with at least 32 GB, to complete the R-06 before/after table.
5. **Literature:** a primary source for CISD(T), and a published RMP2 value that can be reproduced. Also verify the README's statement about Psi4 fnocc's factor 2.
6. **Measure the macOS deviation:** print or collect the "largest |PsiLab − reference|" line on the macOS CI job, and confirm that 1e-11 E_h keeps a margin there.
7. **Tight SCF in the RHF tests:** the `rhf-full` job (manual, up to 400 functions) now uses the tighter SCF of the test helper. Its run time was not measured.
8. **`psilab_example_h2o` kinetic-energy tolerance (1e-7):** loose because the example runs at the default SCF threshold. Tighten it if the example input gets a tighter threshold.

## 5. How to verify the current state

- **Build and test:** `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel && ctest --test-dir build --output-on-failure`.
- **SO tests:** `PSILAB_BASIS_DIR=basis ./build/macqc_so_tests energies exact size`. Expect "largest |PsiLab - reference| … 2.2e-12" (or the post-WP7b value) and 8 exactness cases.
- **Reference:** `python3 reference/so_brute_force.py --check` (Python 3.12, `pip install pyscf geometric`). Expect "all checks passed".
- **Rules for any change:** change nothing outside the item being worked on. Write the test before the fix. Keep every Appendix A.4 value unchanged.
