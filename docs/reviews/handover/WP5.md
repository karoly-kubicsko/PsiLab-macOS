# ΨLab 28.0 – WP5 (release pipeline): status and open items

Repository: karoly-kubicsko/PsiLab-macOS, base `main`.
Reference: [`docs/reviews/2026-12-review-v27.0.md`](../2026-12-review-v27.0.md) (read-only; findings R-12 and R-13; Section 7, F7 and F8; Appendix A.2, R-12 decision; Section 8, WP5).

This document describes `main` at 74b87a2 (10 December 2026, 22:39 GMT+1, Budapest).

File names below are those on `main` after WP9 (PR #83, merge e615342, 10 Dec 2026, 18:18; MacQC → PsiLab). WP5 was merged before that rename: the backend header was `backend/include/macqc/jobs.h`; it is now `backend/include/psilab/jobs.h`. WP9 updated `.github/scripts/check-version.sh` and the README accordingly; `release-tags.sh` and `runner-retry.sh` contain no MacQC path. Run ids and commits before 10 Dec, 18:18 refer to the old names.

You are continuing work on ΨLab 28.0 in the repository karoly-kubicsko/PsiLab-macOS. Work package WP5 of the review of 27.0, "Release pipeline", covers findings R-12 and R-13. It is implemented and merged. Below is what was corrected, which corrections worked and which did not, and what is still open. Use it to verify the work or to pick up the open items. Give times in GMT+1 (Budapest).

Constraints that still apply: use only REST `gh api`; post no GitHub comments; ask the maintainer before deleting any tag or release; never create the real `v28.0` tag in a session; write "Full-CI", never "Full CI"; do not rename existing UI or test strings (WP7).

## Where the work is

- PR #71 (merged 8 Dec 2026, 23:28, merge commit fbf8761): the pipeline.
- PR #80 (merged 10 Dec 2026, merge commit 6ef877b): the README entry "Work package WP5: the release pipeline (R-12, R-13)" in the 28.0 section. README only.
- Files:
  - `.github/workflows/releases.yml`, `.github/scripts/release-tags.sh` (new);
  - `.github/scripts/check-version.sh` (new);
  - `.github/workflows/runner-retry.yml`, `.github/scripts/runner-retry.sh` (new);
  - `.github/workflows/backend.yml`, `.github/workflows/app.yml`;
  - `README.md` ("How a release is made"; 28.0 entry for WP5).

## What WP5 changed

1. **Releases from a tag (R-12)**, `releases.yml` and `release-tags.sh`:
   - triggers: push of tags `v*`; `workflow_run` (completed) of backend and app on `main` and `v*`; `workflow_dispatch` with input `tag` (an empty input runs the old `repair` job);
   - for every tag without a release at the commit of the event: the commit must be on `main`; the tag must equal MARKETING_VERSION of that commit (numeric part only for a suffixed tag); the latest backend and app runs of the commit (push runs of `main` and `workflow_dispatch` runs only) must both have passed. A run still going → wait without error. A run that did not pass → error naming the run. An expired artifact → error with `gh workflow run app.yml --ref <tag>`;
   - publish: artifact ΨLab-app → `PsiLab-<version>.app.zip`, title "ΨLab <version>", `--verify-tag`. A suffix → `--prerelease --latest=false`; otherwise latest only if no higher version is released;
   - every run also examines the other `v*` tags without a release (notices only), because GitHub cancels a pending run of the concurrency group when a third run arrives;
   - `concurrency: releases`; `permissions: {}` at the top, rights per job; `repair` steps byte-identical.
2. **One version source (R-12)**, `check-version.sh` and `backend.yml`: MARKETING_VERSION (`xcode/project.yml`) is the source. The first step of `build-and-test` fails when `kProgramVersion` (`backend/include/psilab/jobs.h`) differs. `psilab --version` is compared as a whole line with "ΨLab <version>" (27.0 used `grep -q "27.0"`, which also matched 127.0). Chosen instead of generating the version at build time because the backend is built both by CMake and by Xcode, and the Xcode side cannot be verified on Linux.
3. **Runner retry (R-13)**, `runner-retry.yml` and `runner-retry.sh`: for a push run of `main`, attempt 1, conclusion failure or cancelled: re-run the cancelled jobs once (`rerun-failed-jobs`) after 30 min, only if every job that did not pass carries the check-run annotation "The job was not acquired by Runner of type hosted even after multiple attempts", has no runner and ran no step. Never if a job carries "The run was canceled by @…" or "Canceling since a higher priority waiting request…", never with any other failure, and never if a newer push run of the same workflow on `main` exists. The conditions are checked again after the wait. Note: a runner cancellation ends the run as `failure`, not `cancelled`.
4. **`app.yml`, `backend.yml`**: `push: branches: ["**"]` (a tag push no longer starts a second backend run and a second 3-h app run). The comment "on main every run is kept" is corrected: GitHub keeps one pending run per concurrency group, and a third push cancels it. Configuration unchanged.
5. **README**: "How a release is made" (procedure) and the 28.0 entry for WP5.

## Verified successfully (evidence)

- **Reproduction of 2 December 2026:** app run 378, attempt 1, cancelled at 20:22:19 after 15.0 min without a runner (run conclusion `failure`); releases run 16 and its re-runs at 22:51 skipped (replayed event); v27.0 published at 23:32:18 by releases run 17. Backend run 439 of the same commit lost its macOS job the same way.
- **Cancellation classifier over the record (13 Nov – 8 Dec):** 35 no-runner jobs, 46 superseded, 41 by a person; 137 attempts classified, 33 retryable (2 on `main`: app 378, backend 439), 102 not. The mixed cases backend 412 (person) and backend 344 (Linux test failure) were correctly declined.
- **Before the merge:** releases run 22 (new file, dispatched from the branch, `tag=v27.0`): "a release exists and is left unchanged". Local dry runs against the live repository: publish path with the real 18.6 MB artifact (prerelease, not latest), waiting, version mismatch, malformed name, failed run, no tag.
- **Version check:** the check and the `--version` comparison pass in backend runs since the merge, also after the WP9 rename (backend run 558, job `build-and-test`, success).
- **After the merge:**
  - the repair job ran once (releases run 24): versions 1.0–7.0 unchanged, v27.0 still latest;
  - a push to `main` alone publishes nothing: 28 releases runs since the merge, all success, no release created, no tag run ("No tag v* at <sha>: nothing to publish");
  - runner retry on a real cancellation: app run 413, attempt 1, cancelled at 23:43:16 on 8 Dec (no runner, 15.0 min); runner-retry run 1 re-ran it at 00:13:31 on 9 Dec; attempt 2 got a runner at 00:13:36 and passed at 01:21:41;
  - a re-run requested with GITHUB_TOKEN does trigger `workflow_run`: releases run 27 started at 01:21:45 on 9 Dec (this was an open question);
  - runner retry declines correctly: run 5 (app run 425, a failed UI smoke assertion); runs 15 and 16 (10 Dec, backend runs 550 and 553 of the merges of PR #80 and #81: pending runs cancelled by newer pushes, no job created, newer run exists); runs 24, 25 and 26 (10 Dec, 22:16, 22:34 and 22:38: backend runs 565, 568 and 573, each superseded by a newer run of `main`; the log names the newer run and gives `gh run rerun <id> --failed` for a commit that is to be released);
  - the corrected concurrency comment is confirmed by those runs: rapid merges cancel the pending run of `main`.
- **Second real retry:** backend run 558 (WP9 merge e615342), job `build-and-test-macos`, attempt 1 cancelled at 18:34:03 on 10 Dec without a runner. Runner-retry run 21 classified it as a runner cancellation, waited 30 min and requested attempt 2 at 19:29:44. The mechanism worked as designed, but attempt 2 also found no runner (cancelled at 19:44:49; annotation also "Due to capacity constraints, jobs targeting macOS arm64 runners may experience longer queue times"). By design there is no second retry, so backend run 558 stays `failure`. App run 457 of the same commit passed.

## Unsuccessful or not done (with reason)

- **Test tags could not be pushed from the session:** `git push origin v99.0-wp5test` → HTTP 403 from the git proxy (the session may push only its development branch). Not worked around; no tag was created.
- **Before the merge the automatic triggers could not run the new file:** `workflow_run` runs from the default branch, and a tag on a `main` commit runs that commit's old `releases.yml`.
- **`v28.0-rc1` cannot pass yet:** MARKETING_VERSION on `main` is still 27.0, so the tag would be refused as a mismatch.
- **Therefore never exercised on GitHub:** the tag-push trigger, the refusal of a mismatching tag, a tag waiting for running builds, `gh release create` with `--prerelease --latest=false`, the latest-flag decision, the expired-artifact message, the catch-up of other unreleased tags.
- **PR #71's macOS backend job found no runner three times** (21:02, 22:06 and 22:32 on 8 Dec); attempt 4 got a runner and passed. Capacity, not a code failure.
- **A single retry is not always enough:** backend run 558 (above). macOS arm64 capacity was short for more than an hour on 10 Dec.
- **Cosmetic:** `runner-retry.sh classify` on a run still in progress lists unfinished jobs as "other ()" (the workflow itself classifies only completed runs).

## Open items

1. **Tag tests** (the maintainer pushes the tags; a session may not):
   1. Mismatch: `git tag v99.0-wp5test <main sha> && git push origin v99.0-wp5test` → the run "Publish the tag v99.0-wp5test" must fail with "… MARKETING_VERSION … is 27.0"; no release.
   2. Prerelease with waiting: right after the next merge to `main`, while its backend and app runs are going, push `v27.0-rc.wp5` (or `v28.0-rc1` once the version is 28.0) on the merge commit → the tag-push run and the run after the backend wait; after the app run passes, "ΨLab …-rc…" is published as a prerelease, not latest. Check the asset name, notes and flags.
   3. Report run ids and links; then ask the maintainer before deleting any test tag or release (`git push origin :refs/tags/<tag>`, `gh release delete <tag>`).
2. **Release of 28.0** (the maintainer's decision, after all work packages): set MARKETING_VERSION and `kProgramVersion` to 28.0 in one commit, then push `v28.0` on `main`. Do not create it in a session.
3. **Commits without a completed build:** when several PRs are merged within minutes, intermediate commits of `main` may have no completed backend or app run (cancelled while pending), and a commit whose macOS job lost its runner twice (backend run 558) has no passing backend run. A tag on such a commit is refused with the run named. Before tagging, check that the commit's latest backend and app runs passed; otherwise build it with `gh workflow run backend.yml --ref <tag>` and `gh workflow run app.yml --ref <tag>`, or re-run with `gh run rerun <id> --failed`. The release then follows from `workflow_run` without a further step.
4. **README.md:699** (26.0 history entry, "on main every run is kept, as each may become a release"): the maintainer decides whether it stays as a historical record or gets a 28.0 remark. The workflow comments already say that 26.0–27.0 used this wording.
5. **Monitor:** the retry depends on GitHub's annotation texts. If GitHub changes them, runs are simply not retried (safe), but the retry stops working. Every completed run of `main` creates a short releases run and a (mostly skipped) runner-retry run; acceptable noise unless the maintainer objects.
6. **Optional:** make `classify` print "not finished" for jobs still running.

## Done since the merge

- WP9 (PR #83) updated the WP5 paths from `backend/include/macqc/jobs.h` to `backend/include/psilab/jobs.h` in `check-version.sh`, its comments and the README ("How a release is made", WP5 entry). The version check passed afterwards (backend run 558, job `build-and-test`).

## Conventions

- Scientific, professional style; times in GMT+1 (Budapest); write Full-CI, never "Full CI".
- REST only (`gh api`); no comments on GitHub; ask before deleting any tag or release; never create the real `v28.0` tag.
- Commit on the development branch given to the session, push it, open a draft pull request.
