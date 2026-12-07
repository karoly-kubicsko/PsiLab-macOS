#!/bin/bash
# Crash reports of ΨLab written during the UI smoke test (none expected): prints the crashed
# thread's backtrace of each and fails if there is one.
# 28.0 (review of 27.0, R-08): a step of its own (`if: always()` in .github/workflows/app.yml). In
# 27.0 it was the end of ui_smoke.sh and never ran when the time limit cut the script off.
# Reports newer than OUT/.started (written before the first shard) are collected; without that
# file, those of the last 6 hours. They are copied into OUT/crash-reports/.
#
# Usage: ui_smoke_crashes.sh output-dir

OUT="${1:-ui-smoke}"
mkdir -p "$OUT/crash-reports"
if [ -e "$OUT/.started" ]; then
    newer=(-newer "$OUT/.started")
else
    newer=(-mmin -360)
fi
count=0
echo "::group::crash reports"
while read -r report; do
    [ -n "$report" ] || continue
    count=$((count + 1))
    echo "== $report"
    cp "$report" "$OUT/crash-reports/" 2>/dev/null || true
    python3 - "$report" <<'PY' || head -c 6000 "$report"
import json, sys
text = open(sys.argv[1]).read()
header, _, body = text.partition("\n")
try:
    d = json.loads(body)
except Exception:
    print(text[:6000]); sys.exit(0)
print("exception:", d.get("exception"), "termination:", d.get("termination", {}).get("indicator"))
print("asi:", d.get("asi"))
images = d.get("usedImages", [])
for t in d.get("threads", []):
    if t.get("triggered"):
        for f in t.get("frames", [])[:40]:
            img = images[f.get("imageIndex", 0)].get("name", "?") if images else "?"
            print("  ", img, f.get("symbol", "?"), "+", f.get("symbolLocation", ""))
PY
done < <(find "$HOME/Library/Logs/DiagnosticReports" /Library/Logs/DiagnosticReports -name '*Lab*' "${newer[@]}" 2>/dev/null)
echo "::endgroup::"
if [ "$count" -gt 0 ]; then
    echo "::error::ΨLab crashed during the UI smoke test: $count crash report(s), see this step's log and the ui-smoke artifact (crash-reports/)"
    [ -n "$GITHUB_STEP_SUMMARY" ] && echo "**ΨLab crash reports during the UI smoke test: $count** (see the step \"Crash reports\")" >> "$GITHUB_STEP_SUMMARY"
    exit 1
fi
echo "no crash reports of ΨLab"
