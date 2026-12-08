#!/bin/bash
# The check step of the UI smoke test (28.0, review of 27.0, R-08): fails the job if a shard did not
# reach the last line of xcode/ci/ui_smoke.sh (its sentinel file is missing: killed by the step's
# time limit, or stopped) or if an assertion failed, and writes a table of the shards to the job
# summary. In 27.0 a smoke step cut off after 170 minutes was reported as a success.
#
# Usage: ui_smoke_check.sh output-dir number-of-shards
# SMOKE_OUTCOMES (optional): the outcomes of the shard steps, separated by spaces.

OUT="${1:-ui-smoke}"
N="${2:-4}"
read -r -a outcomes <<< "${SMOKE_OUTCOMES:-}"
summary="${GITHUB_STEP_SUMMARY:-/dev/stdout}"
status=0
{
    echo "### UI smoke test"
    echo
    echo "| shard | step | reached its last line | duration | assertions passed | failed |"
    echo "|---|---|---|---|---|---|"
} >> "$summary"
for s in $(seq 1 "$N"); do
    sentinel="$OUT/sentinel-$s.txt"
    results="$OUT/assertions-$s.txt"
    passed=$(grep -c '^PASS' "$results" 2>/dev/null)
    failed=$(grep -c '^FAIL' "$results" 2>/dev/null)
    outcome="${outcomes[$((s - 1))]:-?}"
    if [ -s "$sentinel" ]; then
        seconds=$(awk -F'\t' '{ for (i = 1; i <= NF; i++) if ($i ~ /^seconds /) { sub(/^seconds /, "", $i); print $i } }' "$sentinel")
        duration="$((seconds / 60)) min $((seconds % 60)) s"
        reached=yes
    else
        duration="—"
        reached="**no**"
        status=1
        echo "::error::UI smoke shard $s did not reach the last line of ui_smoke.sh (no $sentinel): it was killed by its time limit or stopped; the checks after the cut never ran"
    fi
    if [ "${failed:-0}" -gt 0 ]; then
        status=1
        echo "::error::UI smoke shard $s: $failed assertion(s) failed"
        grep '^FAIL' "$results" | cut -f2- | sed 's/^/  /'
    fi
    echo "| $s | $outcome | $reached | $duration | ${passed:-0} | ${failed:-0} |" >> "$summary"
done
if grep -qh '^FAIL' "$OUT"/assertions-*.txt 2>/dev/null; then
    {
        echo
        echo "Failed assertions:"
        echo
        grep -h '^FAIL' "$OUT"/assertions-*.txt | cut -f2- | sed 's/\t/: /; s/^/- /'
    } >> "$summary"
fi
exit $status
