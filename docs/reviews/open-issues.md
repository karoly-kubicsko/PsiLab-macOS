# ΨLab: consolidated open issues after the 27.0 review, WP1–WP9 and the SCF stability check

## Context
The review of 27.0 (`docs/reviews/2026-12-review-v27.0.md`, findings R-01 to R-34) was corrected in work packages WP1–WP9, plus a separate package for R-16 (SCF stability). Ten handover reports in `docs/reviews/handover/` record what remained uncorrected, what was only partly corrected and what was newly found. This triage merges those items, checks each one against the current code, ranks the unresolved ones, and groups them into ordered batches so that the remaining work and release 28.0 can be planned.

- **Input:** all 10 reports are present (WP1–WP9 and SCF_stability_check.md); none is missing. R-21 is the only review finding that was assigned to no work package and is covered by no report. It is triaged here as OI-41.
- **Code state:** `main` at 1d0d41b. The local copy and GitHub agreed at 23:51 CET on 10 Dec 2026. All times are in Europe/Budapest.
- **Method:** read-only. The triage read source, used `git log/show/diff`, and checked committed fixtures, reference data and the GitHub REST API. Nothing was built or run, and no repository file was changed.
- **Status of this list:** a snapshot of 10 Dec 2026, 23:51 CET. Re-check run states and line numbers before acting on an item.

**Legend**
- **Source:**
  - WPn#k = open item k of WPn.md;
  - WPn NA-k = item k under "Not achieved";
  - SCF#k = open item k of SCF_stability_check.md;
  - R-nn = review finding.
- **Status:** open, partly fixed, already fixed, or not reproducible. † = static evidence only, not confirmed by running code.
- **Severity** (the review's §1.3 rubric):
  - critical = a silent wrong numerical result, or data loss, in default use;
  - major = wrong physics in program output or the app, an unverified guard against a silent wrong result, or a release gate never exercised;
  - minor = tests, CI, developer documentation, maintainability, performance, or a maintainer decision.

## 1. Consolidated list (unresolved items, ranked)
**Critical: none.** No remaining item gives a wrong energy or loses data in default use. There are 6 major items and 40 minor items.

| ID | Issue | Source | Status | Severity | Evidence | Batch |
|---|---|---|---|---|---|---|
| OI-01 | The orbital appendix treats UHF and ROHF as RHF, in the text output, the JSON and the app: the title reads "RHF canonical orbitals", every occupied orbital holds 2.0 electrons, and the β orbitals are missing | SCF#7 | open (shown by a committed fixture) | major | **Code:** `orbitals.cpp:64` sets the title; `:70` gives occupation 2.0 for k < nocc. `scf_open.cpp:286/438` sets `n_occupied = na`. Callers pass `m.rhf` for every reference (`api.cpp:1149` JSON, `:1498` text); the output is written at `:893–895` and `:1361–1378`. The app shows it at `OrbitalViews.swift:158/165/246–247/319`. **Fixture:** `o2-ump2-sto3g.json` is triplet O₂ with 16 e⁻, but lists 9 × 2.0 = 18 e⁻. **Untested:** `test_jobs.cpp:831–855` covers closed shells only; `DecodingTests.swift:89` checks only `kind`; the smoke test (`ui_smoke.sh:1170`) uses a closed shell | B1 |
| OI-02 | The app's thermochemistry footnote says "closed-shell singlet (q_el = 1)", while the same view shows q_el = 2S+1. This is the unfinished part of R-03 | WP1#1 | open | major | Footnote: `JobViews.swift:1023`. q is decoded at `PsiLabEngine.swift:673–684` and shown at `JobViews.swift:1108`. The backend writes it at `api.cpp:699/719` | B3 |
| OI-03 | OH UHF/6-31G at 1.37 Å, started from the SAD guess, converges to an excited solution: −75.2854572152 E_h, 18 mE_h above PySCF's −75.3034313000. It is not verified that `check` warns or that `follow` reaches the lower solution. If the excited solution is a local minimum, the default analysis (saddle points only) cannot detect it, and the README does not say so. There is no regression test | WP1#2 | not reproducible; behaviour pinned and documented (B2, PR #96) | major | Comment at `test_jobs.cpp:243–245` and PySCF value at `:251`; only the rigid scan is tested (`:247–257`). There is no OH case in `stability_reference.json` (7 cases) or in `pyscf_stability_reference.py:72–81`. The default `check` is set at `molecular.h:54`; the README text is at `README.md:257–282`. **B2 result (11 Dec 2026):** the premise does not hold. From the SAD guess, ΨLab's SCF does not converge at 1.37 Å. This holds on main and on WP1's b4846d2, at 1, 2 and 4 threads, and with 100 and 500 iterations; DIIS oscillates between −75.28 and −75.30 E_h. −75.2854572152 is an unconverged iterate (b4846d2, 2 threads: −75.28554592 at iteration 100). The job stops with "SCF did not converge in 100 iterations" under both `check` and `follow`, so no analysis runs. PySCF 2.15.1 finds one UHF solution: −75.3034312991 E_h, ⟨S²⟩ 1.0627. It is a minimum, with eigenvalues 0 (the rotation of the Π hole about the axis), +0.20617 and +0.27993 E_h. A Levenberg–Marquardt search for a stationary point of any index (20 starts, including DIIS iterates and ROHF) ends at max \|g\| = 7.0e-3: no second solution was found. Every converged ΨLab variant reaches −75.3034312991 with lowest eigenvalue 0: SAD with level shift 1.0 and DIIS 4, or the core guess. Tests: the OH block of `test_scf_stability.cpp` (the SAD single point gives an error or the stable solution; the rigid scan is stable, eigenvalue vs PySCF) and `"oh"` in `stability_reference.json`. README R-16 now says that the analysis finds saddle points, not higher local minima. **New, not fixed:** the default SCF (SAD, DIIS 8, automatic shift) fails here. Proposed remedy, not implemented: on DIIS stagnation, a level shift or a smaller DIIS space, or a fallback to a second-order SCF, or a selectable core guess | B2 |
| OI-04 | `rhf-full` is the only job that runs the large RHF, Full-CI and gradient cases. It has run once, never on `main`, and not since WP7b, WP8 or WP9's renamed targets. Without a schedule, the R-10 failure mode remains | WP4#3, WP8#8, WP9#2 | open | major | The only `workflow_dispatch` run is 47799354329: run 487, 881b96b on a WP4 branch, 7 Dec 11:21 CET, success, 102.1 of 180 min. The job is gated at `backend.yml:335–338` | B4 (schedule), B6 (run) |
| OI-05 | The tag-release paths have never run on GitHub: refusal of a mismatching tag, rc/prerelease, waiting for running builds, the latest flag, an expired artifact, and catch-up of other tags | WP5 (not done), WP5#1 | open | major | Tags exist only for v23.0–v27.0. All 9 push runs of `releases.yml` were on `main` (path filter), none on a `v*` tag. A session cannot push tags (HTTP 403, WP5) | B6 |
| OI-06 | 28.0 is not released. Users still run 27.0, with the defects fixed in WP1–WP9, including the critical R-01 and R-02. The release notes must mention the all-caps element rule (R-24) | WP2#6, WP2#9, WP5#2, WP6 note, WP7#7, WP9#6 | open | major | **Versions:** `xcode/project.yml:92–93` sets 27.0 / 27; `jobs.h:218` sets `kProgramVersion` 27.0. **Release:** the latest is v27.0, published 2 Dec 23:32 CET. **Checks:** `check-version.sh:14–15` does not check `CURRENT_PROJECT_VERSION` (WP2#9 says to set it to 28). **Notes:** `README.md:311` already states R-24. **Fixtures:** they record `"program": "ΨLab 27.0"` | B6 |
| OI-07 | Determinant Full-CI refuses n_β = 0 or n_α = 0 (H atom, triplet H₂). The error appears at run time after the SCF, because the estimate does not refuse. Triplet H₂ is tested only against the reference's Full-CI | WP3#5, WP3 NA-4 | open † | minor | `ci.cpp:648` throws for `na < 1 \|\| nb < 1`. `binomial_count` returns 0 for N < 0 (`ci.cpp:580–585`), so `estimate_fci` (`:589`) passes. The open-shell call is at `gradient.cpp:163` | B1 |
| OI-08 | The number of checks depends on timing: `CHECK(offset == total)` sits inside a polling loop with 2 ms sleeps | WP1#3 | open | minor | `test_jobs.cpp:769` | B1 |
| OI-09 | Three instabilities reported by CI are not confirmed with PySCF: O₂ UMP2/6-31G opt+freq (a lower UHF solution 10.783 mE_h below); NO₂ ROMP2/STO-3G opt+freq (ROHF→ROHF −0.244218, ROHF→UHF −0.244392 E_h); and the O₂ UHF smoke case (eigenvalue −0.009972 E_h, lowering 0.048 mE_h). That eigenvalue is 10³ times the threshold, so tuning the threshold cannot change the verdict; only an independent eigenvalue can | SCF#2 | fixed: all three confirmed genuine (B2, PR #96) | minor | None of the three is among the 7 cases at `pyscf_stability_reference.py:72–81`. The threshold −1e-5 E_h is set at `scf_stability.h:36`. **B2 result:** PySCF 2.15.1 confirms all three at the final geometries of the jobs (ΨLab vs PySCF): O₂ UHF/6-31G at R 1.3428075106 Å: −0.156403795 vs −0.156403794; the lower solution is −149.5300484953 E_h in both; NO₂ ROHF/STO-3G at r 1.3081940911 Å, 126.32809549°: ROHF→ROHF −0.244218378 vs −0.244217847 (5.3e-7, within ΨLab's SCF convergence); ROHF→UHF \|Δ\| 2.0e-7; O₂ UHF/6-31G\* (the smoke case is MP2/6-31G\*) at R 1.2459532659 Å: −0.009971564 vs −0.009971570; −149.6068617510 E_h. All three are stored cases. **New:** the NO₂ ROHF→UHF follow path is not deterministic. The two largest elements of the eigenvector are −0.648 and +0.644, so ΨLab ends at −201.3360269152 or −201.3316999193 E_h (1 run in 6 at 4 threads). Both paths are PySCF-confirmed and stored, and the test accepts the path taken. A remedy (try both ±κ and keep the lower) is not implemented | B2 |
| OI-10 | The Davidson start is not proven for symmetric molecules with a large basis whose lowest root lies in a small symmetry block. There is no symmetry-adapted start | SCF#3 | fixed: no root missed (B2, PR #96) | minor | The stored cases use STO-3G to cc-pVDZ/6-31G* only. The start-vector noise (0.3/√n) is at `scf_stability.cpp:247–269`. **B2 result:** ΨLab agrees with the dense PySCF Hessian to ≤ 8.8e-8 E_h. The lowest root and its symmetry block in each case: O₂ ROHF/cc-pVTZ 41 of 473 and 68 of 830; N₂ RHF/cc-pVDZ at 4 bohr 11 of 147 and 29 of 147; NO₂ UHF/cc-pVDZ 211 of 701; also O₂ UHF/cc-pVTZ, NO₂ UHF and ROHF/cc-pVTZ, and N₂ RHF/cc-pVTZ at 4 bohr (29 of 371 and 67 of 371). The first three are stored cases. `scf_stability.cpp` is unchanged | B2 |
| OI-11 | `pyscf_stability_reference.py --check` is not run with OMP_NUM_THREADS = 1–4; it once failed only with 3 threads | SCF (l. 86, 152), WP9 (#85 row) | fixed (B2, PR #96) | minor | `backend.yml:328` runs it once, with the default thread count. **B2 result:** the pyscf-reference step runs `--check` at OMP_NUM_THREADS = 1, 2, 3 and 4, reports each, and fails at the end. `--check` also fails if the case list differs. Locally, 13 cases + OH: 0 mismatches at each thread count, about 2.8 min in all | B2 |
| OI-12 | The texts of the R-27 curve labels and of the R-05 menu-molecule reason are untested | WP2#1 | partly fixed (WP6) | minor | `RequestMatrixTests.swift:354` checks that a reason exists, not its text (`AppModelCustom.swift:342–351`). `FormattingTests.swift:152–155` and `:188–205` pass the labels in. The label derivation at `AppModel.swift:1148–1163` (E_UHF, "X and Y", "HF") is untested. No such string occurs in `xcode/ci/` | B3 |
| OI-13 | R-25: the message of the non-finite-result error, and the nuclear-motion error shape, have no Swift fixture | WP2#2 | partly fixed (WP6) | minor | **Covered:** the fallback (`internal-error.json`, `DecodingTests.swift:258–263`) and the error shape (`error-o2-rhf.json`, same `output_json(e)` path at `api.cpp:1471–1479`). **Untested:** the message (`api.cpp:1455–1465`) and the nuclear shape `{"error","levels":[]}` (`api.cpp:1852`) | B3 |
| OI-14 | CI does not check fixture drift. The fixtures come from the CLI, not from the C++ tests (R-14 decision) | WP6#2, WP6#3 | open | minor | `app.yml` has no `regenerate.sh` step | B3 |
| OI-15 | There is no Swift code-coverage figure | WP6#4 | open (optional) | minor | `app.yml` does not set `enableCodeCoverage` | B3 |
| OI-16 | The app has no control for `scf_stability` (check/follow/off); it is reachable only through JSON or the CLI | SCF#5 | open (decision) | minor | No `scfStability` in `app/PsiLab/*.swift` | B3 (if wanted) |
| OI-17 | Actions use Node 20, which is deprecated (GitHub already forces Node 24) | WP4#5, WP7#8 | open | minor | `checkout@v4`, `setup-python@v5` and `upload-artifact@v4` at `backend.yml:41,50,232,266,268,340`, `app.yml:56,182,255,262,269`, `releases.yml:108` and `runner-retry.yml:59` | B4 |
| OI-18 | Actions are not pinned by SHA, and there is no Dependabot (optional part of R-31) | WP4#4 | open (optional) | minor | No `.github/dependabot.yml` | B4 |
| OI-19 | A push to any branch starts the full backend matrix, so macOS runs are duplicated | WP4#7 | open (decision) | minor | `branches: ["**"]` at `backend.yml:7` and `app.yml:11` | B4 |
| OI-20 | The runner retry covers only push runs on `main`, and only once. Backend run 558 stayed red after its retry | WP4#6, WP5 (not done), WP9#1 | open (by design) | minor | `runner-retry.yml:24` (`branches: [main]`) and `:49` (`run_attempt == 1`) | B4 |
| OI-21 | `runner-retry.sh classify` prints "other ()" for jobs that have not finished | WP5#6 | open | minor | `.github/scripts/runner-retry.sh:69`: `KIND="other ($CONCL)"`, with `$CONCL` empty while a job runs | B4 |
| OI-22 | The README notes contradict the stored CODATA 2018 data | WP3#3 | open | minor | **`README.md:322`:** gives the H₂O/STO-3G values for the 27.0 bohr; the stored values (`so_reference.json:40`, `:52`) differ by 1.5 × 10⁻¹⁰ E_h. **`README.md:491`:** claims "≤ 5·10⁻¹¹ E_h". The largest change per file (062fe6b^1 → 062fe6b) is: so 5.9e-10, stability 5.3e-10, ecp 2.9e-10, molecules 1.5e-10, orbitals 1.4e-10, custom 1.3e-10, basis_sets 8.1e-11. 7 of 10 files exceed the claim | B5 |
| OI-23 | Literature: CISD(T) has no primary source, and "as in Psi4's fnocc" (f = 2) is unverified. No published RMP2 value was reproduced. The H₂O/6-31G QCISDTQ before/after comparison needs at least 32 GB | WP3#6, WP3#7, WP3 NA-1–3 | open † | minor | `README.md:1399` | B5 (wording), B11 (32-GB run) |
| OI-24 | The counts and source lists for the manual Xcode set-up are stale | WP8#7, WP9#6 | open | minor | **`app/SETUP.md`:** line 46 says 18 `.swift` files (44 exist); line 47 names 34 of 53 sources, missing 19 such as `helpers`, `scf_open`, `scf_stability` and `nuclear_motion`. **`README.md:2949–2956`:** "add exactly these files" names 32 of 53, also without `ecp.cpp` and `structure_file.cpp` (WP8 counted 33) | B5 |
| OI-25 | README passages await a maintainer decision | WP5#4, WP7#6, WP4#9 | open (decision) | minor | `README.md:699` ("on main every run is kept"); `:3276` "Version 5.0 in detail"; `:365` gives the smoke counts "in WP4" (42 `expect_line`), while the script now has 64/44/7/1/8 | B5 |
| OI-26 | The WP3 handover note is out of date on WP9's macOS CI | WP9#7 | open | minor | `handover/WP3.md:37` and `:127`, contradicted by run 561 | B5 |
| OI-27 | The Full-CI reference for LiH aug-cc-pVTZ is still at the 27.0 geometry, and aug-cc-pCVTZ was never stored. The claim that "no test or CI run reaches" the case is wrong | WP7#3 | open | minor | **Data:** `fci_reference.json` case 6 has `R_bohr` 3.0139241982103218 (the others 3.013924196165641) and 5.50 × 10⁶ determinants. **Test:** it uses the stored R (`test_fci.cpp:240`, tolerance 2e-9 at `:251`), so it is self-consistent. **The claim:** `rhf-full` sets `PSILAB_TEST_MAX_DET` to 2e7 and so reaches the case, against `README.md:494–495` | B5 (wording), B11 (data) |
| OI-28 | R-04: should ⟨r⟩ per level be shown in the level table? | WP2#3 | open (decision) | minor | Eigenvalue-only runs report no ⟨r⟩ | B5 (record decision) |
| OI-29 | The R-19 dense limit is 4000 functions (about 10 min on one thread); revisit it if the dense path becomes multithreaded | WP2#5 | open (deferred) | minor | `nuclear_motion.cpp:1982` and `:2632` | B5 (record decision) |
| OI-30 | No commit on `main` has both a passed backend run and a passed app run, so none can be tagged as it stands. Docs-only commits get no app run | WP4#8, WP5#3, WP8#9, WP9#1 | open (pending) | minor | **At 23:51 CET:** backend run 597 (1d0d41b) was pending with no jobs. Run 584 (2fc873e): Linux and pyscf-reference passed (22:54–23:33); macOS has been queued since 22:54. **Last green runs:** backend run 561 (5894939, all green); app run 457 (e615342, whose backend run 558 failed for lack of a runner). The diffs `5894939..1d0d41b` and `e615342..1d0d41b` touch only `docs/` | B6 |
| OI-31 | The default stability analysis builds its own `FockBuilder` and recomputes stored integrals. For SCF-only single points this costs 1.5–2 × the SCF (documented) | SCF#1 | open | minor | `scf_stability.cpp:457`; `molecular.cpp:69` (`kStabilityFockBuilds = 25`); the cost is documented at `README.md:287–292` | B7 |
| OI-32 | The UI is not checked end to end: the "Saved molecules" alert (R-23), the red reference message, the Run-bar line, and the disabled Run button (D1/D2) | WP6#1 | open | minor | None of these strings is in `xcode/ci/`. `ui_smoke.sh:1239` expects the backend message "9 electrons cannot have spin multiplicity 1" (`scf_open.cpp:255/258`), not the app's own texts (`AppModel.swift:298–305`, `:313–316`, `:323–325`) | B8 |
| OI-33 | AXScrollToVisible has no effect on the runners. Its fallbacks and the "partly in view" acceptance weaken assertions; the root cause was not investigated | WP4#1 | open † | minor | `xcode/ci/axtool.swift:393–417` | B8 |
| OI-34 | The margin of the 1e-11 E_h SO-engine tolerance was not re-measured after WP7b/WP8 and never on macOS. CI hides the printed deviation | WP3#4, WP3 NA-6/7, WP8#6 | open | minor | `test_so_methods.cpp:195` prints "largest \|PsiLab − reference\|", but `ctest --output-on-failure` (`backend.yml:69`, `:241`) shows it only on failure | B4 (print), B9 (margin) |
| OI-35 | WP3 coverage is still reduced: CCSDTQ is skipped for stretched H₂O, CH₂ and H₂O⁺ (ROHF); FH⋯H₂ stands in for H₂O⋯H₂; the LiH/6-31G quadruples are skipped | WP3#2, WP3 NA-5 | open | minor | `test_so_methods.cpp:164–167` (LiH "TQ"), `:170–174` (CCSDTQ), `:251` and `:268` (FH⋯H₂). The Linux job takes 39 of its 90 min | B9 |
| OI-36 | The R-19 memory estimates were calibrated on Linux with 2 threads, not on macOS or with more threads. The RQI Rayleigh–Ritz step was checked on one grid. The "re-check after WP8" premise does not apply: WP8 (a17c907) changed only `tensor.h` and `tensor.cpp`, and nuclear motion has had its own `thread_local` thread count since 23.0 | WP2#4, WP8#6 | open † | minor | Estimates at `nuclear_motion.cpp:2609–2630`; `tl_threads` at `:75–89` | B9 |
| OI-37 | Multithreaded results are not bit-reproducible: a6 NO₂ ROMP2 differs in the 10th–11th digit. The smoke tolerance was loosened and the cause was not investigated | WP4#2, WP8 §3.1, WP9#3 | open (decision) | minor | `ui_smoke.sh:1416` (`-201\.51739912[0-9]{2}`) | B9 |
| OI-38 | The `psilab_hydrogen_angular` overflow path has had no UBSan run, and there is no sanitizer job | WP2#7 | partly fixed | minor | A functional `l = INT_MAX` test exists at `test_psilab_core.cpp:283`. No `-fsanitize=undefined` appears in `CMakeLists.txt` or the workflows | B9 |
| OI-39 | Thread safety beyond `g_threads` was not audited. CI has no TSan, and concurrent ctest runs unsanitised | WP8#5, WP8 §3.2–3.3 | open (static scan clean †) | minor | **Mutex-guarded:** `cc_general.cpp:98–207`, `api.cpp:1812–1815` (locked at `:1844–1849/1882–1883`), `h2plus.cpp:108–109`. **thread_local:** `gemm.cpp:90`, `ecp.cpp:131/251`, `gto_derivatives.cpp`, `nuclear_motion.cpp:75`. **TSan:** only a comment at `CMakeLists.txt:347` | B9 |
| OI-40 | The `psilab_example_h2o` kinetic-energy tolerance of 1e-7 E_h is loose, because the example runs at the default SCF threshold | WP3#8 | open | minor | `backend/tests/data/example_values.txt:7`; `examples/h2o.inp` sets no threshold; the test is at `CMakeLists.txt:162–164` | B9 |
| OI-41 | R-21, nuclear-motion test anchors. Now tested: converged anchors, Radau J = 1 and J = 3, RQI and Davidson with 40 levels, and cancellation. Isotopologues with J > 0 are still untested | R-21 (no WP, no report) | partly fixed | minor | `test_nuclear_motion.cpp:319–322`, `:271–293`, `:342–360`, `:981–1014`, `:1026–1056`. The isotopologue tests (`:174–205`, `:332`, `:445`) use J = 0 only | B9 |
| OI-42 | Inline elapsed-time expressions were not replaced by `seconds_since` (R-30 scope) | WP8#1 | open | minor | `molecular.cpp:663/684/689`, `cc_general.cpp:1121`, `so_methods.cpp:771`, `cli/psilab.cpp:372`, `tests/test_nuclear_motion.cpp:1054` | B10 |
| OI-43 | `strprintf_cut` silently cuts lines longer than 1023 or 2047 bytes (kept on purpose) | WP8#2 | open (decision) | minor | 256 call sites (247 at 1024 B, 9 at 2048 B), the same count as WP8; declared at `helpers.h:35`, defined at `helpers.cpp:24` | B10 |
| OI-44 | WP8 missed a test-local `fmt()` with a 64-byte buffer | WP8#3 | open | minor | `test_scf_stability.cpp:83–87` | B10 |
| OI-45 | `cc_amplitude_tol` is 1e-8 for single points and 1e-9 for derivatives. Unifying it changes the numbers | WP7#5 | open (decision) | minor | `molecular.cpp:620`; `gradient.h:39` | B10 (own PR) |
| OI-46 | Archived example outputs from old versions were not regenerated | WP7#1, WP7#2 | open (decision) | minor | `examples/outputs/h216o-j10-…out` (22.0; 10 h on 12 threads), `h2o-ccsd-opt-freq.out` (13.0), `h2-fullci-…out:16` (16.0; R = 1.4011185388 bohr) | B11 |

**Monitor only (no batch):**
- shard times of 11.0, 18.4, 17.5 and 12.6 of 60 min in app run 457; raise a limit only within 10 % of it (SCF#4);
- the export failure of app run 425 (WP6#6);
- the retry's dependence on GitHub's annotation texts (WP5#5);
- the test target's `nonisolated` default isolation, which is a constraint, not a defect (WP6#5).

## 2. Reported items that are already fixed, not reproducible or not issues
| Item | Source | Status | Evidence |
|---|---|---|---|
| macOS CI on `main` unconfirmed after WP9 | WP3#1 | already fixed | Backend run 561 (48647095973, 5894939): build-and-test, build-and-test-macos and pyscf-reference all passed |
| Red backend run 558 (e615342) | WP9#1 | already fixed (runner shortage, not code) | Run 561 |
| Run time of `rhf-full` since WP3 | WP3#9 | already fixed (answered) | Run 487 (881b96b, which contains the WP3 merge 006a78b) took 102.1 of 180 min |
| PySCF scripts not run in WP1/WP2; ctest baseline before the fix | WP1#4, WP2#7 | already fixed (the baseline is historical) | 18 `--check` steps at `backend.yml:277–331` cover all 16 `pyscf_*` scripts, `cc_diagrams.py` and `so_brute_force.py`; they passed in runs 561 and 584 |
| Review's NO₂/O₂ stability energies | SCF (l. 59) | not reproducible | **Review:** −201.2400043094 E_h / 7.2 mE_h and −149.5280545791 (review l. 282, 473–474, 1160). **Recomputed and stored:** −201.2720400038 / 14.407 mE_h and −149.5279954358, confirmed by PySCF from five starting guesses. The review stays read-only |
| Two ¹⁸O masses | WP8#4 | not an issue (decided) | The R-18 row of review A.2 (l. 1161) keeps `cvrqd.cpp:695`; the choice is documented at `constants.h:59–67` |
| Limits of the level assignments | WP7#4 | not an issue (documented) | `README.md:511–520` |
| "New tab" smoke line | SCF#6 | already fixed | `ui_smoke.sh:1519` |
| Closed-shell 3-electron exactness case | WP3 NA-4 | not an issue | Three electrons cannot form a closed shell |
| Regression anchors; old build folders; old names in the review; specific `snprintf` formatters | WP2#8, WP9#4, WP9#5, WP8#3 | not issues | Verification records, or no repository change needed |

**Regression checks of claimed fixes, all passed:**
- `git grep -i macqc` finds only `README.md:1702`.
- "Full CI" appears only in the three documented exceptions.
- There are 101 XCTests and no `XCTExpectFailure`.
- ctest has 36 tests.
- The smoke script has 64/44/7/1/8 checks.

## 3. What I could not verify
- **Nothing was built or run.** Items marked † rest on static evidence. That includes whether `check` warns for OH, and whether that solution is a saddle point or a local minimum (OI-03). OI-01 is shown by a committed fixture, not by a new run.
- **Swift and macOS behaviour** cannot be checked here, because Xcode is not available on Linux. This affects OI-02, OI-12–OI-16, OI-32, OI-33, and the macOS parts of OI-34 and OI-36.
- **Long or large runs** were out of reach: the ≥ 32 GB QCISDTQ (OI-23), the 10-h h216o run (OI-46) and the > 2-h LiH Full-CI (OI-27).
- **CI outcomes:** at 23:51 CET, run 597 had no jobs yet and run 584's macOS job was still queued.
- **Literature (OI-23):** primary sources were not consulted.
- **PySCF confirmation:** whether the O₂ and NO₂ instabilities (OI-09) are genuine needs a PySCF run.
- **Thread safety:** checked only by a static scan (OI-39).

## 4. Batch plan (order of execution)
| Order | Batch | Items | Main files | Starts after | Model / effort | Resource |
|---|---|---|---|---|---|---|
| 1 | **B1** Backend open-shell orbitals and Full-CI | OI-01, OI-07, OI-08 | `orbitals.cpp`, `api.cpp`, `scf_open.cpp`, `ci.cpp`, `test_jobs.cpp`, exactness test, 6 fixtures, `OrbitalViews.swift`, `DecodingTests.swift` | — | Opus 5.5 / high | **medium:** backend Linux ≈ 40 min, macOS ≈ 45 min, one app run ≈ 75 runner-min |
| 1 | **B2** SCF stability verification | OI-03, OI-09, OI-10, OI-11 | `test_scf_stability.cpp`, `pyscf_stability_reference.py`, `stability_reference.json`, `backend.yml:328`, README R-16 text (local-minimum limit) | — (in parallel with B1; no shared files) | Opus 5.5 / xhigh | **high:** PySCF stability at optimised geometries and with cc-pVTZ, dense eigenvalues, and `--check` at 4 thread counts in the ≈ 34-min pyscf job |
| 2 | **B3** App texts and unit tests | OI-02, OI-12–OI-15, OI-16 if decided | `JobViews.swift`, `app/PsiLabTests/*`, `Fixtures/` (2 new error fixtures), `regenerate.sh`, `app.yml` | B1 (fixtures, `DecodingTests.swift`) | Sonnet 5.5 / medium | **medium:** about 2 app runs ≈ 150 runner-min |
| 3 | **B4** CI workflows | OI-17–OI-21, the OI-04 schedule, the OI-34 print step | `.github/workflows/*.yml`, `runner-retry.sh` | B2 (`backend.yml`); maintainer decisions on OI-04, OI-18, OI-19, OI-20 | Sonnet 5.5 / medium | **low:** one CI cycle |
| 3 | **B5** Developer documentation | OI-22–OI-29 (wording, recorded decisions) | `README.md`, `app/SETUP.md`, a dated note in `handover/WP3.md` | — (no code dependency) | Sonnet 5.5 / medium | **low** |
| 4 | **B6** Release 28.0 (the maintainer pushes the tags) | OI-04 (run), OI-05, OI-06, OI-30 | `xcode/project.yml` (28.0 / 28), `jobs.h`, fixtures' `"program"`, README 28.0 notes | B1–B5 | Sonnet 5.5 / medium | **medium:** `rhf-full` ≈ 102 min, plus backend and app runs of the tagged commit, plus the tag tests (mismatch, rc) |
| 5 | **B7** Stability cost | OI-31 | `scf_stability.cpp:457`, `molecular.cpp:69`, README cost figures | B2 (eigenvalues must stay identical) | Opus 5.5 / high | **medium:** timings with aug-cc-pVTZ |
| 5 | **B8** UI smoke end to end | OI-32, OI-33, plus open-shell orbital and footnote checks | `ui_smoke.sh`, `axtool.swift` | B1, B3 | Opus 5.5 / high | **high:** repeated macOS smoke shards of up to 60 min |
| 6 | **B9** Numerical coverage, calibrations, sanitizers | OI-34–OI-41 | `test_so_methods.cpp`, `test_nuclear_motion.cpp`, `nuclear_motion.cpp` estimates, `example_values.txt`, `examples/h2o.inp`, sanitizer options | B4 (print step), B8 (`ui_smoke.sh`) | Opus 5.5 / high | **high:** about +8 min per CI run, TSan/UBSan builds, macOS measurements |
| 7 | **B10** R-30 hygiene | OI-42–OI-45 | `molecular.cpp`, `cc_general.cpp`, `so_methods.cpp`, `cli/psilab.cpp`, `helpers.*`, `test_scf_stability.cpp`, `gradient.h` | B7, B9; decisions on OI-43 and OI-45 | Sonnet 5.5 / medium | **medium:** single-thread bit-identity proof; OI-45 changes numbers, so it goes in its own PR |
| 8 | **B11** Archived data (optional) | OI-46, OI-27 data, OI-23 32-GB run | `examples/outputs/`, `fci_reference.json`, `pyscf_fci_reference.py` | B6; maintainer decision | Sonnet 5.5 / low | **high:** 10 h on 12 threads, > 2 h of Full-CI, a machine with ≥ 32 GB |

**Order**
- The major items come first: OI-01 (B1), OI-03 (B2) and OI-02 (B3). OI-04 to OI-06 are the release gates (B6).
- Release 28.0 directly after B1–B5 rather than after every batch. The published 27.0 still has the defects fixed by WP1–WP9, including R-01 and R-02. B7–B11 hold only minor items and can follow in a later release.
- B4 comes before B6, because the tag tests exercise `releases.yml`; changing the workflows afterwards would mean repeating the tests.
- Shared files set the remaining order:
  - fixtures and `DecodingTests.swift`: B1 → B3 → B6;
  - `backend.yml`: B2 → B4 → B9;
  - `ui_smoke.sh`: B8 → B9;
  - `molecular.cpp`: B7 → B10;
  - `test_scf_stability.cpp`: B2 → B10.

**Model and effort**
- **Opus 5.5** where a wrong physical or numerical judgement could still pass the tests (B1, B2, B7, B9). Also for B8, because every failed attempt there costs a macOS runner hour.
  - Effort high; xhigh for B2, which must decide saddle point versus local minimum, and genuine versus spurious instability.
  - Set the effort explicitly, because Opus 5.5 defaults to medium.
- **Sonnet 5.5 / medium** for specified edits that a test or CI gate checks (B3–B6, B10); low for B11, where runner time dominates.
- **Haiku 5.5:** no batch, because every batch touches physics or release mechanics.
- **Fable 5.2** (twice the token price of Opus 5.5): escalate to it only if a batch fails its verification twice.

**Resource scale:** low = one CI cycle; medium = several CI cycles or app runs; high = long or repeated runs (≥ 2 h of runner time) or large reference calculations.

**Verification per batch**
- Every PR passes backend Linux and macOS.
- PRs that touch Swift or the fixtures also pass `app.yml`.
- B2 and B7 also pass pyscf-reference.
- B6 follows the WP5 tag rules.
