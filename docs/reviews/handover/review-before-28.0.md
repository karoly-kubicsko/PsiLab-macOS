# ΨLab 28.0 – review before the release: open items, new issues B1–B11, decisions, release risks

Repository: karoly-kubicsko/PsiLab-macOS. Reference: [`docs/reviews/open-issues.md`](../open-issues.md), §1.
All times are CET (Europe/Budapest, GMT+1).

## 1. Status

| | |
|---|---|
| Purpose | Decide every open item and every new issue of the handover reports B1–B5 and B7–B11 before release batch B6, under the maintainer policy of 17 Dec 2026 (fix only critical and major items before 28.0; a factually wrong sentence in published text is fixed in this review; everything else is deferred or closed by a recorded decision) |
| Code state | `main` = `95bcd22` (merge of PR #120), checked 17 Dec 2026, 15:59 CET; no pull request open |
| Method | Read-only verification against `main`: source, workflows, reference data, `git show`, GitHub REST API. Nothing was built or run |
| Approval | The plan with the table, the decisions and the release risks below was approved by the maintainer on 17 Dec 2026. Every decision below is a maintainer decision of that date |
| Left to B6 | OI-04, OI-05, OI-06, OI-30, OI-46 (not decided here; B9-N3 is added to the source of OI-04 only) |
| Result | **Class A is empty: no item is critical or major and outside B6, so no batch B12 is needed, and B6 can start once this review's PR is merged** |

**Count.** The ten reports list **39** new issues (B1 4, B2 3, B3 3, B4 3, B5 3, B7 4, B8 4, B9 5, B10 5, B11 5), not 38. All were proposed as minor. All stay minor after verification except B9-N3, which is part of OI-04's release gate (major, B6). The review found five more (four wrong README sentences and one wrong workflow comment), marked "review".

**Classes.** A: fix before 28.0 (critical or major only). B: fix in this review's PR (a factually wrong sentence in README, one or two sentences, no code). C: deferred until after 28.0. D: closed, no action.

**Line numbers** are on `95bcd22` (README before this review's edits).

## 2. Decision table (approved)

### 2a. Open items of `open-issues.md`

| Item | Description | Severity (verified) | Class | Reason |
|---|---|---|---|---|
| OI-16 | No app control for `scf_stability` (check/follow/off) | minor | C (app) | Still true: no `scfStability` in `app/PsiLab/*.swift`. The default `check` shows its warning in the app; `follow` is reachable through JSON and the CLI |
| OI-23 (+B11-N3, B11-N4) | The ≥ 32-GB QCISDTQ/6-31G before/after run; the row's pointer `README.md:1399` is stale; the script prints memory "NA" without `/usr/bin/time` | minor | D | `README.md:402–405` already says the run was not done and names the script; the STO-3G before/after was verified by B11; the run would only measure a term that is already removed |
| OI-27 (+B5-N2, B11-N5) | LiH Full-CI/aug-cc-pVTZ stored at the 27.0 R; aug-cc-pCVTZ never stored; `handover/WP7.md:169` repeats the old claim; `README.md:2154` publishes −8.0652388024 E_h for aug-cc-pCVTZ without a stored reference | minor | D | The test uses the stored R (`test_fci.cpp:240`), so it is self-consistent; the change would be about 1e-11 E_h; `README.md:599–605` documents the state; handover reports are not edited; the same Full-CI code agrees with PySCF on 7 stored cases |
| OI-34 | Regenerate `so_reference.json` with `conv_tol_grad` 1e-12? | minor | D | 2.2e-12 E_h against the tolerance 1e-11 (4.5× margin); cause known (`so_brute_force.py:208`, 1e-10) and documented (`README.md:424–429`) |
| OI-36 finding (= B9-N1) | RQI, Radau 12/14, 40 levels: level 40 flagged NOT CONVERGED, while the levels equal the dense ones within 1e-12 E_h | minor | C (nuclear motion) | Printed, not asserted (`test_nuclear_motion.cpp:1104–1135`); the flag errs on the safe side and is visible, not silent; not a default grid or solver; `README.md:356–358` calls it an open item |

### 2b. New issues (rows OI-47 to OI-82 of `open-issues.md`)

| Item | Source | Description | Severity | Class | Reason |
|---|---|---|---|---|---|
| OI-47 | B1-N1 | Open-shell Full-CI gradient and Hessian with n_β = 0 untested | minor | C (tests) | Correct by finite differences (B1: 3.1e-10, 1.2e-9); a coverage gap |
| OI-48 | B1-N2 | README:58 and :150: the app shows "canonical RHF orbitals" | minor | **B** | Wrong since OI-01 for open shells (UHF α/β, ROHF). The 8.0 entry (:1744) and the version-8.0 developer section (:2701–2703) describe 8.0 and stay |
| OI-49 | B1-N3 | ROHF note and "1 electron" caption not checked end to end | minor | C (tests) | XCTests cover them (`DecodingTests.swift:225–250`); the N ROHF smoke run opens only Output (`ui_smoke.sh:1638`) |
| OI-50 | B1-N4 | Fixture `o2-rohf-sto3g.json` holds an unstable ROHF solution | minor | D | The correct output of the default `check`, with its warning (checked in the file); the test pins the orbital format |
| OI-51 | B2-N1 | README cost sentence joins B7's whole run (0.20 → 0.94 s) and B2's pre-B7 analysis (0.94 → 1.32 s) | minor | **B** | `README.md:303–306` read as if `follow` took 1.32 s with both signs |
| OI-52 | B2-N2 | ROHF branch of the SCF second attempt and the two-failure message untested | minor | C (tests) | A failed attempt ends in an error (`calculation.cpp:153–157`), not a silent result |
| OI-53 | B2-N3 | No app test of the stability warning | minor | C (tests) | `grep -i stabil xcode/ci/ui_smoke.sh` is empty; the backend side is tested |
| OI-54 | B3-N1 | Max-norm SCF convergence test not invariant to rotations of X; iteration counts depend on the compiler | minor | C (SCF) | `rhf.cpp:751–755`; converged energies agree within 1e-8 E_h |
| OI-55 | B3-N2 | Szabo–Ostlund ζ and R without range checks | minor | C (SCF) | `api.cpp:1071–1072`; NaN ends in the R-25 error; the app's presets are in range |
| OI-37 | B3-N3 | Output differs between compilers | minor | D | Same subject as OI-37 (closed by D3); `compare_fixtures.py` handles it with stated tolerances |
| OI-56 | B4-N1 | Runner-retry log says "once" | minor | C (CI) | `runner-retry.sh:139`; a code file |
| OI-57 | B4-N2 | Comment: pull-request runs skip their jobs | minor | C (developer documentation) | `release-tags.sh:9`; the logic is right |
| OI-58 | B4-N3 | README: "The scheduled run runs only this job" | minor | **B** | `README.md:3303`; the schedule also starts both sanitizer jobs (`backend.yml:495, 549`). The workflow comment (`backend.yml:13–16`) is deferred with OI-82 |
| OI-59 | B5-N1 | Code comment: fnocc uses f = 2 for CISD(T) | minor | C (developer documentation) | `so_methods.h:25–26`; a code file |
| OI-60 | B5-N3 | H₂ RHF/aug-cc-pVTZ in `frequency_reference.json` moved 4.78e-9 E_h at the CODATA change | minor | D | Not an issue: the case sits at the Full-CI minimum by design (`pyscf_frequency_reference.py:5, :49`; R 0.7429805544 Å), not at the RHF minimum (≈ 0.734 Å), so the RHF energy changes to first order: dE/dR ≈ 6e-3 E_h/bohr × ΔR 7.6e-7 bohr ≈ 4.5e-9 E_h (estimate, not a run) |
| OI-61 | B7-N1 | Stability checks without a builder recompute stored integrals | minor | C (performance) | 2.2 % of CO₂ opt+freq (`gradient.cpp:267–274`) |
| OI-62 | B7-N2 | Stored-integral stability estimate low by up to 1.8× | minor | C (performance) | Documented at `molecular.cpp:66–75`; advisory |
| OI-63 | B7-N3 | `human_time` rounding can fail the fixture check | minor | C (tests) | Fails loudly (run 637) |
| OI-64 | B7-N4 | `FockBuilder::compatible` repeats the constructor's rule | minor | C (SCF) | `rhf.cpp:181`, `:231`; a drift stops reuse and fails the `reused()` checks; numbers stay right |
| OI-65 | B8-N1 + B8-N2 | Stale input-problem message after a correction; double message for an odd-electron custom molecule | minor | C (app) | `AppModel.swift:952–957`; no number is wrong, Run is enabled, a run clears it. B8-N2: both messages are correct |
| OI-66 | B8-N3 | H₂⁺ Analytic pane under the sidebar on a 1024-pt screen | minor | C (app) | Layout only |
| OI-67 | B8-N4 | One `::warning::` per `scroll_shot` | minor | C (CI) | `ui_smoke.sh:599` |
| OI-36 | B9-N1 | (2a) | minor | C | |
| OI-68 | B9-N2 | macOS allocator cache: footprint 1.1–1.9 × the estimate | minor | D | Advisory estimate; `README.md:351–353` documents it |
| OI-04 | B9-N3 | `psilab_so_long_tests` never ran in CI; rhf-full ≈ 145 of 180 min with it | **major** (part of OI-04's release gate) | — (B6) | 0 scheduled runs; dispatch 663 skipped rhf-full. Source added to OI-04; status left to B6. Release risk R1 |
| OI-69 | B9-N4 | OI-38 step's grep prints nothing | minor | C (CI) | `backend.yml:539` |
| OI-70 | B9-N5 | ASan "suite" 257 of 350 min | minor | C (CI) | Weekly and by hand only; does not block a tag |
| OI-71 | B10-N1 | Job-5 tolerance 5e-9 is 800× the difference | minor | D | A safe bound; tightening adds no protection in default use |
| OI-72 | B10-N2 | `CCOptions::amplitude_tol` default 1e-8 unused | minor | C (SCF and coupled cluster) | `cc.h:41`; set 1e-9 at the next edit of `cc.h` |
| OI-73 | B10-N3 | Nuclear-motion test TIMEOUT reached under local load | minor | D | Local only; CI 193 s / 374 s of 1800 s |
| OI-74 | B10-N4 | Long user-input lines printed in full, untested | minor | C (tests) | |
| OI-75 | B10-N5 | App caption states the CC threshold as a literal | minor | C (app) | `CoupledClusterView.swift:159`; correct today |
| OI-76 | B11-N1 | Runs > 1 h cannot finish in an idle cloud session | minor | C (CI) | A `workflow_dispatch` reference job if ever needed |
| OI-77 | B11-N2 | Short README source line "No other energy" | minor | D | Markdown joins the lines; the rendered text is unaffected |
| OI-78 | review | README (WP4): "partly in view as far as the pane scrolls" accepted | minor | **B** | `README.md:455–458`; since B8 such a text fails (`axtool.swift:620–622`) |
| OI-79 | review | README (WP8): helpers keep "the length at which it cut a text" | minor | **B** | `README.md:661–665`; `strprintf_cut` removed by B10 (OI-43) |
| OI-80 | review | README (WP5): a runner-less run is "re-run once" | minor | **B** | `README.md:510–511`; since B4 up to twice (`:485`, `:3382`) |
| OI-81 | review | README (WP6): 101 unit tests | minor | **B** | `README.md:524–525`; 110 in 28.0 (`func test…` in `app/PsiLabTests`; app runs 522–529) |
| OI-82 | review | `backend.yml` says rhf-full runs LiH/aug-cc-pCVTZ (11 million determinants), about 1.5 h; the schedule comment names rhf-full only (B4-N3) | minor | C (developer documentation) | `backend.yml:13–16`, `:21`, `:437–438`; `fci_reference.json` has no such case (largest 5.5 × 10⁶); a workflow file |

**Totals.** A: 0. B: 7 (OI-48, OI-51, OI-58, OI-78 to OI-81), fixed in this review's PR. C: 25. D: 10 (OI-23, OI-27, OI-34, OI-37/B3-N3, OI-50, OI-60, OI-68, OI-71, OI-73, OI-77).

## 3. Decisions (approved by the maintainer, 17 Dec 2026)

| Item | Decision | Recorded in |
|---|---|---|
| OI-16 | No app control for `scf_stability` in 28.0; deferred | OI-16 status |
| OI-34 | 1e-11 kept; `so_reference.json` not regenerated | OI-34 status |
| OI-36 finding (B9-N1) | Accepted for 28.0 (README states it); fix deferred to a nuclear-motion batch | OI-36 status |
| OI-23 | Closed without the 32-GB run | OI-23 status |
| OI-27 | Case 6 stays at the 27.0 R; aug-cc-pCVTZ not stored | OI-27 status |
| B1-N4 | The fixture is kept | OI-50 |
| B8-N2 | Both messages are intended; no change | OI-65 |
| B9-N2 | No allowance for the allocator cache in the estimate | OI-68 |
| B10-N1 | 5e-9 kept | OI-71 |
| B10-N2 | Deferred: default 1e-9 at the next edit of `cc.h` | OI-72 |
| B1: ROHF canonicalisation | PySCF's choice kept, as the note states | OI-01 status |
| B2: RHF second attempt | None until an RHF case fails | OI-03 status |
| B2: higher local minima | No global search; `README.md:309–316` states the limit | OI-03 status |
| B2: cost of the 1–4-thread check | Kept | OI-11 status |
| B3: coverage threshold | No gate; the figure stays a report | OI-15 status |
| B9: ASan + UBSan on the label `long` | Not covered (beyond the 6-h job limit; the label runs weekly unsanitised) | OI-38 status |
| B9: bit-reproducibility with several threads | D3 stands | OI-37 status |
| B7-N1 to B7-N4, B8-N1, B8-N3 | Deferred | OI-61 to OI-66 |
| B4: who is told of a failed weekly run | The maintainer sets *Settings ▸ Notifications ▸ Actions* (failed workflows); no repository change | here only (the item is OI-04, B6's) |
| B4: does a red weekly run block a release? | No; `release-tags.sh` unchanged; B6 checks the 21 Dec run by hand | here only (OI-04, B6) |

## 4. Release risks (for B6)

- **R1, rhf-full duration (B9-N3, OI-04).** Run 47799354329 took 102.1 min on 7 Dec, before the step "Long tests (ctest label long)" (`backend.yml:485–486`). That step took about 41 min locally (2158 + 134 + 190 s), so expect about 145 of the 180-min limit. **The first scheduled run has not happened:** `GET /actions/workflows/backend.yml/runs?event=schedule` returned 0 runs on Thu 17 Dec 2026, 15:59 CET. It is due on **Monday 21 Dec 2026, 01:17 CET** (cron `17 0 * * 1`). B6 need not wait for it: B6 reads the job and step durations of the first rhf-full run, whether started by hand (input `full`, on the commit to be tagged and before the tag is pushed, see R2) or by the schedule; above about 165 min, B6 raises the limit or splits the step (a workflow change inside B6).
- **R2, a dispatched `full=true` run counts for the release.** `release-tags.sh:101` takes `workflow_dispatch` runs as the commit's latest backend run. A failed or timed-out rhf-full on the tagged commit blocks the tag until another backend run of that commit passes. Dispatch rhf-full before tagging, or recover with a dispatch without `full`.
- **R3, the 21 Dec schedule also starts both sanitizer jobs.** ASan "suite" used 257 of 350 min in run 663 (B9-N5); TSan 99 of 240. A red result there does not block a tag (scheduled runs are ignored) but must not be mistaken for an rhf-full failure.
- **R4, notification of a failed scheduled run.** GitHub notifies the author of the cron line, `Claude <noreply@anthropic.com>` (`d28bb7e`), so possibly nobody. B6 checks the run by hand.
- **R5, docs-only commits get no app run (OI-30).** This review's PR is docs-only. B6's version commit changes `xcode/project.yml` and starts an app run; tag only a commit with both runs green. Merge this PR before B6 starts: both edit README's "### 28.0" section.
- **R6, Dependabot.** Its first weekly pull request is due Mon 21 Dec, 06:00; do not merge it during B6, or new runs are needed.
- **R7, stale durations.** `README.md:3300–3301` ("about 1.7 h") and `backend.yml:21` ("about 1.5 h") do not include the long step; B6 should update them from the measured run.
- **No risk:** the fixtures' `"program"` string is ignored by `compare_fixtures.py:67`, so B1's note that B6 must regenerate the fixtures is not required. The release text is fixed (`release-tags.sh:203`) and points to README's *Versions* section, so the heading "(in preparation)" cannot break publishing; README is what users read, which is why the class B sentences were corrected here.

## 5. What this review changed

- `README.md`: the 7 class B sentences (OI-48, OI-51, OI-58, OI-78 to OI-81), nothing else.
- `docs/reviews/open-issues.md`:
  - a note under §1;
  - rows OI-47 to OI-82;
  - status cells of OI-01, OI-03, OI-11, OI-15, OI-16, OI-23, OI-27, OI-34, OI-36, OI-37, OI-38;
  - source cells of OI-04, OI-23, OI-27, OI-36, OI-37.
  - Not changed: the statuses of OI-04, OI-05, OI-06, OI-30 and OI-46, and §4 (no B12).
- This document.
- No code, test, workflow, fixture, reference data or handover report changed.

## 6. Backlog after 28.0

Every item below is "closed: deferred after 28.0 (maintainer decision, 17 Dec 2026)" in `open-issues.md`.

**App**
- OI-16: a control for `scf_stability` (check / follow / off).
- OI-65 (B8-N1, B8-N2): clear `errorMessage` when the input problem is gone; then make the a1g smoke warning an `expect_absent`; optionally gate `refreshEstimate` on `inputProblem`.
- OI-66 (B8-N3): H₂⁺ Analytic pane under the sidebar at 1024 pt; then remove the hide/show in `ui_smoke.sh:839–849`.
- OI-75 (B10-N5): report the CC threshold in the JSON instead of the literal in `CoupledClusterView.swift:159`.

**Nuclear motion**
- OI-36 finding (B9-N1): RQI level 40 on Radau 12/14 stalls in the inverse-iteration fallback; flag the level as converged when the final Rayleigh–Ritz step converges it, or fix the fallback.

**SCF and coupled cluster**
- OI-54 (B3-N1): a rotation-invariant convergence measure (e.g. a norm independent of X).
- OI-55 (B3-N2): range checks for the Szabo–Ostlund ζ and R.
- OI-64 (B7-N4): store the stored/direct decision of `FockBuilder` once.
- OI-72 (B10-N2): `CCOptions::amplitude_tol` default 1e-9.

**CI**
- OI-56 (B4-N1): retry log text "once".
- OI-67 (B8-N4): `scroll_shot` warnings as plain log lines.
- OI-69 (B9-N4): the OI-38 step's grep.
- OI-70 (B9-N5): split the ASan "suite" part.
- OI-76 (B11-N1): a `workflow_dispatch` job for long reference runs.

**Tests**
- OI-47 (B1-N1): Full-CI gradient and Hessian with n_β = 0 (copy the OH block with multiplicity 3).
- OI-49 (B1-N3): ROHF note and caption end to end.
- OI-52 (B2-N2): ROHF second attempt and two-failure message.
- OI-53 (B2-N3): stability warning in the app.
- OI-63 (B7-N3): rounding of estimate notes in the fixture check.
- OI-74 (B10-N4): long user-input lines.

**Performance**
- OI-61 (B7-N1): reuse integrals in the builder-less stability checks.
- OI-62 (B7-N2): a separate number of Fock builds for stored integrals.

**Developer documentation**
- OI-57 (B4-N2): `release-tags.sh:9`.
- OI-59 (B5-N1): `so_methods.h:25–26`.
- OI-82: `backend.yml:13–16`, `:21`, `:437–438`.
