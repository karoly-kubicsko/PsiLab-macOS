#!/usr/bin/env bash
# 28.0 (review of 27.0, R-12): publishes the GitHub Release of a version tag, called by the job
# "publish" of .github/workflows/releases.yml. A release is published from a tag v<version> that
# the maintainer pushes on a commit of main, and only when, for that commit,
#   - the tag's numeric part equals MARKETING_VERSION of xcode/project.yml (v28.0, v28.0-rc1: 28.0),
#   - the latest run of the backend workflow and the latest run of the app workflow both passed,
#   - the app run still has its artifact ΨLab-app (CI artifacts are kept 90 days).
# Runs considered: the push runs of main and the runs started by hand (workflow_dispatch, on any
# ref); not pull-request runs (since B4, OI-19, they build, but they test the merge of a branch with
# main, not a commit of main) and not the weekly scheduled run (rhf-full only).
# A tag with a suffix (v28.0-rc1) becomes a prerelease and is never marked as the latest release;
# a tag without one is marked as the latest unless a higher version is already released.
# A release that exists is left unchanged. The script never creates, moves or deletes a tag.
# 28.0 (B6, OI-06): the notes are a paragraph on the build (commit, app and backend runs, how to open
# the unsigned app) followed by the section "### <numeric version>" of README.md of the tagged commit
# (release-notes.sh); a tag whose README has no such section is not published.
#
# Environment:
#   GH_REPO, GH_TOKEN  repository (owner/name) and token (contents: write, actions: read)
#   EVENT              push | workflow_run | workflow_dispatch
#   TAG_IN             push and workflow_dispatch: the tag (e.g. v28.0)
#   RUN_SHA            workflow_run: the commit of the completed backend or app run
#   DRY_RUN=1          check and download, but do not create the release (for a local test)
#
# Tags examined:
#   - the tags at the commit of the event (the pushed tag's commit, or the commit of the completed
#     run): a tag that cannot be published is an error (the run fails, ::error::);
#   - every other v* tag without a release: published when it can be, otherwise only a notice.
#     This catches up with a tag whose own run was cancelled: GitHub keeps one pending run per
#     concurrency group and cancels it when a third run arrives.
# A tag whose runs are not finished (or not started) waits: the completion of the backend or app
# run starts this workflow again (workflow_run).
set -euo pipefail

: "${GH_REPO:?}" "${EVENT:?}"
TAG_IN=${TAG_IN:-}
RUN_SHA=${RUN_SHA:-}
DRY_RUN=${DRY_RUN:-0}
SUMMARY=${GITHUB_STEP_SUMMARY:-/dev/null}
SERVER=${GITHUB_SERVER_URL:-https://github.com}
APP_ARTIFACT="ΨLab-app"
SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ERRORS=0

say() { echo "$1"; echo "- $1" >> "$SUMMARY"; }
# a problem with a tag: an error for the tags of the event, a notice for the others
problem() { # strict message
  if [ "$1" = 1 ]; then
    echo "::error::$2"; echo "- **Refused**: $2" >> "$SUMMARY"; ERRORS=$((ERRORS + 1))
  else
    echo "::notice::$2"; echo "- Not published (other tag): $2" >> "$SUMMARY"
  fi
}
field() { jq -r ".$1" <<< "$2"; }
join() { local OUT="" X; for X in "$@"; do OUT+="${OUT:+; }$X"; done; printf '%s' "$OUT"; }

echo "## Releases from version tags" >> "$SUMMARY"

# ---- tags v* and the commits they point at (annotated tags are peeled) ----
declare -A TAG_SHA=()
while read -r REF TYPE SHA; do
  [ -n "$REF" ] || continue
  while [ "$TYPE" = tag ]; do
    read -r TYPE SHA < <(gh api "repos/$GH_REPO/git/tags/$SHA" --jq '.object.type + " " + .object.sha')
  done
  [ "$TYPE" = commit ] && TAG_SHA["${REF#refs/tags/}"]=$SHA
done < <(gh api "repos/$GH_REPO/git/matching-refs/tags/v" --jq '.[] | .ref + " " + .object.type + " " + .object.sha')

# ---- releases (drafts included) and the versions of the full releases ----
declare -A HAS_RELEASE=()
RELEASED=()
PAGE=1
while :; do
  LIST=$(gh api "repos/$GH_REPO/releases?per_page=100&page=$PAGE" --jq '.[] | [.tag_name, .prerelease, .draft] | @tsv')
  [ -n "$LIST" ] || break
  while IFS=$'\t' read -r NAME PRE DRAFT; do
    HAS_RELEASE["$NAME"]=1
    if [ "$PRE" = false ] && [ "$DRAFT" = false ] && [[ $NAME =~ ^v[0-9]+(\.[0-9]+)*$ ]]; then
      RELEASED+=("${NAME#v}")
    fi
  done <<< "$LIST"
  [ "$(wc -l <<< "$LIST")" -lt 100 ] && break
  PAGE=$((PAGE + 1))
done

# ---- the commit of the event ----
case "$EVENT" in
  push | workflow_dispatch)
    if [ -z "$TAG_IN" ] || [ -z "${TAG_SHA[$TAG_IN]+set}" ]; then
      problem 1 "$TAG_IN: there is no tag v* of this name in $GH_REPO"
      exit 1
    fi
    COMMIT=${TAG_SHA[$TAG_IN]}
    say "Event: $EVENT of the tag $TAG_IN at $COMMIT"
    ;;
  workflow_run)
    COMMIT=$RUN_SHA
    say "Event: a backend or app run of $COMMIT completed"
    ;;
  *) echo "::error::unknown event $EVENT"; exit 1 ;;
esac

# the latest run of a workflow for a commit (push of main, or by hand), as one line of JSON
latest_run() { # workflow-file sha
  gh api "repos/$GH_REPO/actions/workflows/$1/runs?head_sha=$2&per_page=100" --jq '
    [.workflow_runs[] | select((.event == "push" and .head_branch == "main") or .event == "workflow_dispatch")]
    | sort_by(.created_at, .id) | last // empty
    | {id, run_number, run_attempt, status, conclusion, event, head_branch, html_url} | tojson'
}

# ---- one tag: check, then publish ----
publish() { # tag strict
  local TAG=$1 STRICT=$2
  local SHA=${TAG_SHA[$TAG]} VERSION=${1#v} NUM="" SUFFIX="" REASONS=() ST MV
  if [[ $TAG =~ ^v([0-9]+(\.[0-9]+)*)(-([0-9A-Za-z][0-9A-Za-z.-]*))?$ ]]; then
    NUM=${BASH_REMATCH[1]}
    SUFFIX=${BASH_REMATCH[4]}
  else
    REASONS+=("the name is not v<MARKETING_VERSION> or v<MARKETING_VERSION>-<suffix> (e.g. v28.0 or v28.0-rc1)")
  fi
  # on main: the commit is main or an ancestor of main
  ST=$(gh api "repos/$GH_REPO/compare/main...$SHA" --jq .status 2> /dev/null || echo "unknown")
  case "$ST" in
    behind | identical) ;;
    *) REASONS+=("its commit $SHA is not on main (compared with main: $ST); push the tag on a commit of main") ;;
  esac
  MV=$(gh api -H "Accept: application/vnd.github.raw" "repos/$GH_REPO/contents/xcode/project.yml?ref=$SHA" 2> /dev/null \
       | sed -n 's/^ *MARKETING_VERSION: "\(.*\)"/\1/p' || true)
  if [ -z "$MV" ]; then
    REASONS+=("xcode/project.yml of $SHA has no MARKETING_VERSION")
  elif [ -n "$NUM" ] && [ "$NUM" != "$MV" ]; then
    REASONS+=("the tag names version $NUM, but MARKETING_VERSION of $SHA is $MV (xcode/project.yml); tag a commit whose version is $NUM, or name the tag v$MV")
  fi
  # 28.0 (B6): the notes come from the section "### $NUM" of README.md of the commit (looked up only
  # when the name, the commit and the version are right)
  local README_FILE ENTRY=""
  if [ ${#REASONS[@]} -eq 0 ]; then
    README_FILE=$(mktemp)
    if ! gh api -H "Accept: application/vnd.github.raw" "repos/$GH_REPO/contents/README.md?ref=$SHA" > "$README_FILE" 2> /dev/null; then
      REASONS+=("README.md of $SHA cannot be read")
    elif ! ENTRY=$(bash "$SCRIPTS/release-notes.sh" "$NUM" "$README_FILE" "$GH_REPO" "$TAG" 2> /dev/null); then
      REASONS+=("README.md of $SHA has no section \"### $NUM\" (section Versions), from which the release notes are taken")
    fi
    rm -f "$README_FILE"
  fi
  if [ ${#REASONS[@]} -gt 0 ]; then
    problem "$STRICT" "$TAG: not published: $(join "${REASONS[@]}"). Delete the tag (git push origin :refs/tags/$TAG) and push a correct one."
    return 0
  fi

  # the latest backend and app runs of the commit
  local WF RUN FAILED=() WAITING=() APP_RUN="" BACKEND_RUN=""
  for WF in backend app; do
    RUN=$(latest_run "$WF.yml" "$SHA")
    if [ -z "$RUN" ]; then
      if [ "$WF" = app ]; then
        WAITING+=("there is no app run for $SHA yet (the app workflow runs on a push only when app/, backend/, third_party/, xcode/ or app.yml changed; start it with: gh workflow run app.yml --ref $TAG)")
      else
        WAITING+=("there is no backend run for $SHA yet (start it with: gh workflow run backend.yml --ref $TAG)")
      fi
      continue
    fi
    local DESC
    DESC="$WF run $(field run_number "$RUN") (id $(field id "$RUN"), attempt $(field run_attempt "$RUN"), $(field event "$RUN") on $(field head_branch "$RUN"))"
    if [ "$(field status "$RUN")" != completed ]; then
      WAITING+=("$DESC is $(field status "$RUN"): $(field html_url "$RUN")")
    elif [ "$(field conclusion "$RUN")" != success ]; then
      FAILED+=("$DESC ended with '$(field conclusion "$RUN")': $(field html_url "$RUN")")
    fi
    if [ "$WF" = app ]; then APP_RUN=$RUN; else BACKEND_RUN=$RUN; fi
  done
  if [ ${#FAILED[@]} -gt 0 ]; then
    problem "$STRICT" "$TAG: not published, a workflow did not pass for $SHA: $(join "${FAILED[@]}"). If the cause was temporary (e.g. no macOS runner), re-run it (gh run rerun <id>); this workflow then publishes the tag when both have passed. Otherwise fix main and tag a new commit."
    return 0
  fi
  if [ ${#WAITING[@]} -gt 0 ]; then
    local W
    for W in "${WAITING[@]}"; do
      echo "::notice::$TAG: waiting: $W"
      echo "- $TAG waits: $W" >> "$SUMMARY"
    done
    echo "$TAG: not published yet; the completion of the run starts this workflow again."
    return 0
  fi

  # the artifact ΨLab-app of the app run
  local APP_ID ARTS LIVE
  APP_ID=$(field id "$APP_RUN")
  ARTS=$(gh api "repos/$GH_REPO/actions/runs/$APP_ID/artifacts?per_page=100" \
         --jq "[.artifacts[] | select(.name == \"$APP_ARTIFACT\")] | sort_by(.id) | tojson")
  LIVE=$(jq -c '[.[] | select(.expired | not)] | last // empty' <<< "$ARTS")
  if [ -z "$LIVE" ]; then
    if [ "$(jq length <<< "$ARTS")" -gt 0 ]; then
      problem "$STRICT" "$TAG: not published: the artifact $APP_ARTIFACT of app run $(field run_number "$APP_RUN") (id $APP_ID) has expired (CI artifacts are kept 90 days). Build the commit again: gh workflow run app.yml --ref $TAG (Actions ▸ app ▸ Run workflow ▸ Tags: $TAG); when that run has passed, this workflow publishes the tag."
    else
      problem "$STRICT" "$TAG: not published: app run $(field run_number "$APP_RUN") (id $APP_ID) has no artifact $APP_ARTIFACT. Build the commit again: gh workflow run app.yml --ref $TAG."
    fi
    return 0
  fi
  if [ "$(field workflow_run.head_sha "$LIVE")" != "$SHA" ]; then
    problem "$STRICT" "$TAG: not published: the artifact $(field id "$LIVE") was built from $(field workflow_run.head_sha "$LIVE"), not from $SHA"
    return 0
  fi

  # publish
  local ASSET="PsiLab-$VERSION.app.zip" TITLE="ΨLab $VERSION" FLAGS=() KIND NOTES WORK HIGHEST
  if [ -n "$SUFFIX" ]; then
    FLAGS=(--prerelease --latest=false)
    KIND="prerelease (not marked as the latest release)"
  else
    HIGHEST=$(printf '%s\n' "${RELEASED[@]}" "$VERSION" | sort -V | tail -n 1)
    if [ "$HIGHEST" = "$VERSION" ]; then
      FLAGS=(--latest)
      KIND="release, marked as the latest"
    else
      FLAGS=(--latest=false)
      KIND="release, not marked as the latest (v$HIGHEST is higher)"
    fi
  fi
  NOTES="ΨLab $VERSION for macOS 14 and later (Apple Silicon and Intel), built from $SHA by app run $(field run_number "$APP_RUN") (id $APP_ID); backend run $(field run_number "$BACKEND_RUN") (id $(field id "$BACKEND_RUN")) passed for the same commit. Unzip $ASSET; the app is not notarized: right-click ΨLab.app ▸ Open the first time, or run xattr -dr com.apple.quarantine ΨLab.app."
  if [ -n "$SUFFIX" ]; then
    NOTES="Prerelease $VERSION (a test build of version $NUM, not the release). $NOTES"
  fi
  local LINK="$SERVER/$GH_REPO/blob/$TAG/README.md#versions"
  NOTES+=$'\n\n'"## What is new in $NUM"$'\n\n'"From README.md, section [Versions]($LINK)."$'\n\n'"$ENTRY"
  # GitHub accepts at most 125000 characters
  if [ "${#NOTES}" -gt 120000 ]; then
    echo "::notice::$TAG: the README section of $NUM has ${#ENTRY} characters, too long for the release notes; they link to it instead"
    NOTES="${NOTES%%"## What is new in $NUM"*}## What is new in $NUM"$'\n\n'"See README.md, section [Versions]($LINK)."
  fi
  WORK=$(mktemp -d)
  printf '%s\n' "$NOTES" > "$WORK/notes.md"
  gh api "repos/$GH_REPO/actions/artifacts/$(field id "$LIVE")/zip" > "$WORK/artifact.zip"
  unzip -q "$WORK/artifact.zip" -d "$WORK/artifact"
  if [ ! -f "$WORK/artifact/ΨLab.app.zip" ]; then
    problem "$STRICT" "$TAG: not published: the artifact $APP_ARTIFACT of app run $APP_ID holds no ΨLab.app.zip"
    return 0
  fi
  mv "$WORK/artifact/ΨLab.app.zip" "$WORK/$ASSET"
  echo "$TAG: $ASSET, $(stat -c %s "$WORK/$ASSET") bytes, from artifact $(field id "$LIVE") of app run $APP_ID"
  # a run of another trigger may have published it meanwhile (the concurrency group prevents it)
  if gh release view "$TAG" > /dev/null 2>&1; then
    say "$TAG: a release exists and is left unchanged"
    return 0
  fi
  if [ "$DRY_RUN" = 1 ]; then
    say "$TAG: DRY RUN, would publish \"$TITLE\" as a $KIND: gh release create $TAG $ASSET --verify-tag ${FLAGS[*]}"
    echo "---- notes ($(wc -c < "$WORK/notes.md") bytes) ----"; cat "$WORK/notes.md"; echo "---- end of notes ----"
    return 0
  fi
  gh release create "$TAG" "$WORK/$ASSET" --verify-tag --title "$TITLE" --notes-file "$WORK/notes.md" "${FLAGS[@]}"
  [ -n "$SUFFIX" ] || RELEASED+=("$VERSION")
  HAS_RELEASE["$TAG"]=1
  say "$TAG: published \"$TITLE\" as a $KIND: $SERVER/$GH_REPO/releases/tag/$TAG"
}

# ---- the tags of the event's commit (errors), then the other tags without a release (notices) ----
SORTED=$(printf '%s\n' "${!TAG_SHA[@]}" | sort -V)
FOUND=0
while read -r T; do
  [ -n "$T" ] && [ "${TAG_SHA[$T]}" = "$COMMIT" ] || continue
  FOUND=1
  if [ -n "${HAS_RELEASE[$T]+set}" ]; then
    say "$T: a release exists and is left unchanged"
  else
    publish "$T" 1
  fi
done <<< "$SORTED"
if [ "$FOUND" = 0 ]; then
  say "No tag v* at $COMMIT: nothing to publish (a push to main alone publishes nothing)"
fi
while read -r T; do
  [ -n "$T" ] && [ "${TAG_SHA[$T]}" != "$COMMIT" ] && [ -z "${HAS_RELEASE[$T]+set}" ] || continue
  echo "Other tag without a release: $T (${TAG_SHA[$T]})"
  publish "$T" 0
done <<< "$SORTED"

if [ "$ERRORS" -gt 0 ]; then
  echo "::error::$ERRORS tag(s) at $COMMIT not published (see the messages above); nothing was published for them"
  exit 1
fi
