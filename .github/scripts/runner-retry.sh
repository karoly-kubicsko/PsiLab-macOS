#!/usr/bin/env bash
# 28.0 (review of 27.0, R-13): re-runs, at most twice (B4, OI-20) and after a delay, a backend or app run of main whose
# macOS job was cancelled because GitHub found no runner for it. Called by
# .github/workflows/runner-retry.yml; also usable by hand:
#   .github/scripts/runner-retry.sh classify <run id> <attempt>     (read only)
#
# How the cause is told apart (REST only). The cause of a cancellation is not a field of the run
# or job; it is the text of the job's check-run annotations (GET /check-runs/{job id}/annotations):
#   "The job was not acquired by Runner of type hosted even after multiple attempts"
#        no runner: the job never started (runner_name empty, no steps); the run's conclusion
#        is then "failure", not "cancelled" (app run 378, attempt 1, 2 December 2026);
#   "Canceling since a higher priority waiting request for '<group>' exists"
#        superseded by a newer run of the same concurrency group;
#   "The run was canceled by @<login>."
#        cancelled by a person.
# 13 November - 8 December 2026: 35 jobs with the first text, all without a runner, after
# 15.0-194.6 min in the queue (so the queue time does not identify them); 46 with the second;
# 41 with the third. Classified by this script: 33 attempts retryable (2 of them push runs of
# main: app 378 and backend 439 of v27.0, 2 December), 102 not; two runs combined a runner
# cancellation with something else and are not retried: backend 412 (cancelled by a person) and
# backend 344 (a failed test on Linux).
# Safe behaviour: a run is re-run only when every job of the attempt that did not pass (or was
# skipped) carries the no-runner text, has no runner and ran no step, and no job carries the
# text of a person's or a newer run's cancellation. Anything else - including an annotation
# text that GitHub might change - is left alone. Further conditions:
#   - a push run of main, attempt 1 or 2 (28.0, B4, OI-20: at most two retries; until B4 only
#     attempt 1). Attempt 3 is never re-run, and after the wait an attempt that has been re-run
#     meanwhile is left alone, so each attempt starts at most one re-run and nothing loops;
#   - no newer run of the same workflow on main (re-running an older run would take the place
#     of a newer pending run of the concurrency group, which GitHub would then cancel);
#   - after the delay the same conditions are checked again (a person may have re-run it).
# The re-run is "rerun-failed-jobs": only the cancelled jobs run again; jobs that passed in
# attempt 1 are kept, and the run's conclusion covers all jobs.
#
# Environment (mode "retry", the default):
#   GH_REPO, GH_TOKEN   repository and token (actions: write, checks: read)
#   RUN_ID, ATTEMPT     the completed run and its attempt (ATTEMPT empty: the latest attempt)
#   DELAY               seconds to wait before the re-run (default 1800)
#   DRY_RUN=1           classify and wait 0 s, but do not re-run
set -euo pipefail

: "${GH_REPO:?}"
SUMMARY=${GITHUB_STEP_SUMMARY:-/dev/null}
NO_RUNNER="was not acquired by Runner"
BY_PERSON="The run was canceled by @"
SUPERSEDED="Canceling since a higher priority waiting request"

say() { echo "$1"; echo "- $1" >> "$SUMMARY"; }

# VERDICT=retry|no and WHY for one attempt of a run
classify() { # run attempt
  local RUN=$1 ATT=$2 ID NAME CONCL RUNNER STEPS CREATED COMPLETED MSGS KIND
  local BAD=0 NORUNNER=0 OTHER=()
  VERDICT=no
  WHY=""
  # fields separated by US (0x1f): with a tab, an empty field (no runner) would be skipped
  while IFS=$'\x1f' read -r ID NAME CONCL RUNNER STEPS CREATED COMPLETED; do
    [ -n "$ID" ] || continue
    case "$CONCL" in success | skipped | neutral) continue ;; esac
    BAD=$((BAD + 1))
    MSGS=$(gh api "repos/$GH_REPO/check-runs/$ID/annotations?per_page=100" \
           --jq '[.[] | select(.annotation_level == "failure") | .message] | join(" | ")')
    if [[ $MSGS == *"$BY_PERSON"* ]]; then
      KIND="cancelled by a person"
    elif [[ $MSGS == *"$SUPERSEDED"* ]]; then
      KIND="cancelled by a newer run of its concurrency group"
    elif [[ $MSGS == *"$NO_RUNNER"* ]] && [ -z "$RUNNER" ] && [ "$STEPS" = 0 ]; then
      KIND="no runner"
      NORUNNER=$((NORUNNER + 1))
    elif [ -z "$CONCL" ]; then
      # 28.0 (OI-21): a job still queued or running has no conclusion yet ("other ()" until B4)
      KIND="not finished"
    else
      KIND="other ($CONCL)"
    fi
    echo "  job $NAME (id $ID): ${CONCL:-not finished}, runner '${RUNNER:-none}', $STEPS steps, $CREATED -> ${COMPLETED:-?}: $KIND${MSGS:+; annotations: $MSGS}"
    [ "$KIND" = "no runner" ] || OTHER+=("$NAME: $KIND")
  done < <(gh api "repos/$GH_REPO/actions/runs/$RUN/attempts/$ATT/jobs?per_page=100" \
           --jq '.jobs[] | [.id, .name, (.conclusion // ""), (.runner_name // ""), (.steps | length), .created_at, (.completed_at // "")] | map(tostring) | join("\u001f")')
  if [ "$BAD" = 0 ]; then
    WHY="no job of this attempt failed or was cancelled (all passed or were skipped, or none was created)"
  elif [ ${#OTHER[@]} -gt 0 ]; then
    WHY="not only runner cancellations: ${OTHER[*]}"
  else
    VERDICT=retry
    WHY="$NORUNNER job(s) cancelled because no runner was found, nothing else"
  fi
}

if [ "${1:-}" = classify ]; then
  classify "$2" "$3"
  echo "verdict: $VERDICT ($WHY)"
  exit 0
fi

: "${RUN_ID:?}"
DELAY=${DELAY:-1800}
DRY_RUN=${DRY_RUN:-0}
[ "$DRY_RUN" = 1 ] && DELAY=0

RUN_JSON=$(gh api "repos/$GH_REPO/actions/runs/$RUN_ID" \
  --jq '{name, run_number, event, head_branch, head_sha, run_attempt, status, conclusion, workflow_id, created_at, html_url} | tojson')
f() { jq -r ".$1" <<< "$RUN_JSON"; }
ATTEMPT=${ATTEMPT:-$(f run_attempt)}
DESC="$(f name) run $(f run_number) (id $RUN_ID, attempt $ATTEMPT, $(f event) on $(f head_branch), $(f head_sha))"
echo "## Runner check of $DESC" >> "$SUMMARY"

# the conditions that do not depend on the jobs; NOGO is set when one fails
check_run() {
  NOGO=""
  RUN_JSON=$(gh api "repos/$GH_REPO/actions/runs/$RUN_ID" \
    --jq '{name, run_number, event, head_branch, head_sha, run_attempt, status, conclusion, workflow_id, created_at, html_url} | tojson')
  if [ "$(f event)" != push ] || [ "$(f head_branch)" != main ]; then
    NOGO="not a push run of main"
  elif [ "$ATTEMPT" != 1 ] && [ "$ATTEMPT" != 2 ]; then
    NOGO="attempt $ATTEMPT: only attempts 1 and 2 are retried (at most two automatic retries; attempt 3 is never re-run)"
  elif [ "$(f run_attempt)" != "$ATTEMPT" ]; then
    NOGO="the run has been re-run meanwhile (attempt $(f run_attempt))"
  elif [ "$(f status)" != completed ]; then
    NOGO="the run is $(f status)"
  else
    local NEWER
    NEWER=$(gh api "repos/$GH_REPO/actions/workflows/$(f workflow_id)/runs?branch=main&event=push&per_page=20" \
      --jq "[.workflow_runs[] | select(.created_at > \"$(f created_at)\") | .run_number] | map(tostring) | join(\", \")")
    [ -z "$NEWER" ] || NOGO="newer run(s) of main exist ($NEWER); a re-run of this one would cancel a pending newer run. Re-run it by hand if this commit is to be released: gh run rerun $RUN_ID --failed"
  fi
}

check_run
if [ -n "$NOGO" ]; then
  say "Not retried: $NOGO"
  exit 0
fi
classify "$RUN_ID" "$ATTEMPT"
if [ "$VERDICT" != retry ]; then
  say "Not retried: $WHY"
  exit 0
fi
say "Runner cancellation: $WHY. Waiting $DELAY s, then re-running the cancelled jobs once."
sleep "$DELAY"

check_run
if [ -n "$NOGO" ]; then
  say "Not retried after the wait: $NOGO"
  exit 0
fi
if [ "$DRY_RUN" = 1 ]; then
  say "DRY RUN: would call POST /repos/$GH_REPO/actions/runs/$RUN_ID/rerun-failed-jobs"
  exit 0
fi
gh api -X POST "repos/$GH_REPO/actions/runs/$RUN_ID/rerun-failed-jobs" > /dev/null
say "Re-run requested: $(f html_url) (attempt $((ATTEMPT + 1))). When it has passed, the releases workflow publishes a tag at $(f head_sha) (workflow_run)."
