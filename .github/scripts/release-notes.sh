#!/usr/bin/env bash
# 28.0 (B6, OI-06): prints the "What is new" part of the GitHub Release notes of a version: the
# section "### <version>" of README.md (section Versions), without its heading line, up to the next
# heading of level 2 or 3. Relative links of the README are made absolute
# (https://github.com/<repo>/blob/<ref>/<path>), because a release page does not resolve them.
# Called by release-tags.sh with the numeric part of the tag (v28.0-rc1 -> 28.0) and the README of
# the tagged commit. Exits 1, with a message on stderr, when the section is missing or empty.
# Usage: .github/scripts/release-notes.sh <version> <README file> <owner/repo> <ref>
set -euo pipefail
if [ $# -ne 4 ]; then
  echo "usage: $0 <version> <README file> <owner/repo> <ref>" >&2
  exit 2
fi
VERSION=$1 README=$2 REPO=$3 REF=$4

ENTRY=$(awk -v v="$VERSION" '
  BEGIN { head = "### " v }
  inside && /^##(#)? / { exit }
  inside { print; next }
  $0 == head || index($0, head " ") == 1 { inside = 1 }
' "$README")

# no blank lines at the start or the end
ENTRY=$(sed -e '/./,$!d' <<< "$ENTRY")
if [ -z "${ENTRY//[[:space:]]/}" ]; then
  echo "README.md has no section \"### $VERSION\" (or it is empty)" >&2
  exit 1
fi

# [text](path) and [text](path#anchor) with a relative path -> the file at <ref> on GitHub
# (absolute URLs, mailto: and #anchors within the README are left as they are)
sed -E "s#\]\(([^)#:][^):]*)\)#](https://github.com/$REPO/blob/$REF/\1)#g" <<< "$ENTRY"
