#!/usr/bin/env bash
# 28.0 (review of 27.0, R-12): the program version is written in two source files,
#   xcode/project.yml                  MARKETING_VERSION (the app; the source of the version)
#   backend/include/psilab/jobs.h       kProgramVersion   (output files, psilab --version, JSON)
# This check fails when they differ; it prints the version when they agree. 28.0 (B6, OI-06, WP2#9):
# it also fails when the build number CURRENT_PROJECT_VERSION (xcode/project.yml) is not the major
# number of MARKETING_VERSION (28.0 -> "28"). The backend workflow
# runs it first and compares `psilab --version` with its output (27.0: a third copy, a literal
# "27.0" in backend.yml); the releases workflow compares the tag with MARKETING_VERSION.
# Usage: .github/scripts/check-version.sh [repository root]
set -euo pipefail
ROOT=${1:-.}
PROJECT="$ROOT/xcode/project.yml"
HEADER="$ROOT/backend/include/psilab/jobs.h"

APP=$(sed -n 's/^ *MARKETING_VERSION: "\(.*\)"$/\1/p' "$PROJECT")
BUILD=$(sed -n 's/^ *CURRENT_PROJECT_VERSION: "\(.*\)"$/\1/p' "$PROJECT")
BACKEND=$(sed -n 's/^constexpr const char\* kProgramVersion = "\(.*\)";$/\1/p' "$HEADER")

if [ "$(wc -l <<< "$APP")" -ne 1 ] || [ -z "$APP" ]; then
  echo "::error file=xcode/project.yml::expected exactly one line MARKETING_VERSION: \"<version>\", found: ${APP:-none}" >&2
  exit 1
fi
if [ "$(wc -l <<< "$BACKEND")" -ne 1 ] || [ -z "$BACKEND" ]; then
  echo "::error file=backend/include/psilab/jobs.h::expected exactly one line constexpr const char* kProgramVersion = \"<version>\";, found: ${BACKEND:-none}" >&2
  exit 1
fi
if ! [[ $APP =~ ^[0-9]+(\.[0-9]+)+$ ]]; then
  echo "::error file=xcode/project.yml::MARKETING_VERSION \"$APP\" is not a version number such as 28.0" >&2
  exit 1
fi
if [ "$(wc -l <<< "$BUILD")" -ne 1 ] || [ -z "$BUILD" ]; then
  echo "::error file=xcode/project.yml::expected exactly one line CURRENT_PROJECT_VERSION: \"<build number>\", found: ${BUILD:-none}" >&2
  exit 1
fi
if [ "$BUILD" != "${APP%%.*}" ]; then
  echo "::error file=xcode/project.yml::CURRENT_PROJECT_VERSION is \"$BUILD\", but MARKETING_VERSION is \"$APP\"; set CURRENT_PROJECT_VERSION to its major number, \"${APP%%.*}\"" >&2
  exit 1
fi
if [ "$APP" != "$BACKEND" ]; then
  echo "::error file=backend/include/psilab/jobs.h::kProgramVersion is \"$BACKEND\", but MARKETING_VERSION in xcode/project.yml is \"$APP\"; set both to the new version" >&2
  exit 1
fi
echo "$APP"
