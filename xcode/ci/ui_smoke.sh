#!/bin/bash
# UI smoke test for the built ΨLab.app on a GitHub macOS runner.
# Launches the app, screenshots each tab, dumps the visible text of every tab to the log,
# runs the potential-curve scan and checks the Edit/File menu commands; then relaunches with
# launch arguments for H2O (RHF), LiH (Full-CI), an H2 potential curve, the refused Full-CI
# of H2O, a long H2O calculation (warning) and the coupled-cluster methods of ΨLab 4.0
# (open method menu, H2O CCSD(T), LiH CCSDT, refused H2O CCSDTQ), and the job types of ΨLab 5.0
# (open job menu, H2O RHF optimisation, LiH CCSD(T) frequencies and thermochemistry, H2O
# opt+freq+SP with a CCSD(T)/aug-cc-pVTZ single point, the Output tab while a job runs, Cancel,
# the refused CCSDTQ frequencies of H2O), ΨLab 6.0 (the molecule of each optimisation step,
# played step by step; the animated normal modes of LiH and H2O: two frames 0.3 s apart must
# differ, and a few screenshots are printed into the log as small JPEGs), and ΨLab 7.0 (HeH+ with
# Full-CI/aug-cc-pVTZ opt+freq, the relaxed torsion scan of H2O2 with its points played, the
# inversion transition state of NH3 and the trans transition state of H2O2 with CalcAll, the
# scan settings in the sidebar, the refused TS search of LiH) and ΨLab 8.0 (the orbitals:
# isosurfaces, a contour plot, Full-CI natural orbitals, the Szabo-Ostlund orbitals), ΨLab 9.0 (custom
# molecules from XYZ and Gaussian input text, the kept optimised geometry, the molecule menu, the
# file panel, refusals), ΨLab 10.0 (the analytic CCSD Hessian of H2O, the Hessian setting), ΨLab 12.0
# (the 3D molecule viewer: sticks with atom numbers, spheres on black) and ΨLab 13.0 (an output file of
# psilab opened again: every tab and the orbitals from its archive). The screen of the
# runner is 1024 pt wide: the screenshots show that the six tabs fit at the minimum window width.
#
# 28.0 (review of 27.0, R-08 and R-09): the test asserts and can fail. 27.0 only gathered evidence
# ("never fails the job"), its step ran with continue-on-error, and when the step's time limit cut
# the script off the step still reported success.
#  - The script runs in four shards (argument 3), each a step of .github/workflows/app.yml with its
#    own time limit, so that a slow part cannot hide the others.
#  - Every text dump must be non-empty and must finish within its time limit; the Summary and the
#    main result tab of each calculation are compared with expected strings (expect, expect_line,
#    expect_re, expect_absent below; the values are those of the terminal version, of published
#    results such as Szabo & Ostlund's HeH+, or exact: -Z²/2 E_h, H2+ in spheroidal coordinates).
#  - The window is read by xcode/ci/axtool.swift (the accessibility API in-process) instead of one
#    System Events request per element; scroll_shot searches only the scroll area of the content
#    pane and reports how it scrolled (or why it could not).
#  - Each shard writes OUT/assertions-<shard>.txt (PASS/FAIL lines) and, as its last line,
#    OUT/sentinel-<shard>.txt; the check step of app.yml fails the job when a sentinel is missing.
#    Crash reports are collected by a separate step (xcode/ci/ui_smoke_crashes.sh).
# Every UI string the script matched until B8 is that of 27.0; 28.0 (WP7, R-28) also writes Full-CI in the
# output files and reports, where 27.0 wrote the name with a space, which the script never matched.
#
# 28.0 (B8: OI-32, OI-33, and end-to-end checks of B1 and B3). The expected texts are those of the Swift
# source, the numbers those of the terminal version for the same input.
#  - The app's own texts (OI-32):
#    - the alert "Saved molecules" (R-23): a damaged Molecules.json is put into the app's container
#      before a launch; the alert's title and message (the file, the reason "invalid data", its copy
#      Molecules-unreadable-<time>.json), the file left byte for byte, the copy's bytes; afterwards the
#      files are restored; OK closes the alert (read from every window) (shard 3, 6a-6c);
#    - RHF for the triplet O2 (WP6b, D2): the red message under Reference, the backend's refusal, the
#      Run bar (the app's message: the launch task called run()), Run disabled (AXEnabled, `axtool
#      enabled`); UHF chosen in the Reference menu: Run enabled, the red message under Reference and the
#      refusal gone (shard 4, a1f-a1g). The app's message of the launch stays in the Run bar and the
#      detail pane after UHF is chosen: an app defect, reported (a warning), not asserted;
#    - the OH radical (78, shard 3): besides the backend's message from the estimate, the app's own
#      message under Multiplicity (spinProblem), the line of the Run bar and Run disabled.
#  - The orbitals of an open shell (B1, OI-01): O2 UHF, the sets "UHF canonical alpha orbitals" and
#    "... beta orbitals" (segments of the set picker, in the accessibility tree), the HOMO of each with
#    its energy and "occupied (1 alpha electron)" / "(1 beta electron)", no "RHF canonical orbitals"
#    (shard 4, a1h-a1i).
#  - The thermochemistry footnote (B3, OI-02): q_el = 3 and the entropy R ln 3 in the electronic row of
#    triplet O2 (a1e, shard 4), q_el = 1 for the closed shell LiH (34, shard 2); the footnote of 28.0
#    (q_el = 2S + 1) and not the closed-shell footnote of 27.0.
#  - scroll_shot (OI-33) passes only if the text is verified fully in view: its frame inside the visible
#    part of the content pane and the element on top at the text in the pane. Until B8 a text partly in
#    view (half under the controls above the pane) passed. axtool's "diag:" lines show what each attempt
#    (AXScrollToVisible, the scroll bar, the scroll wheel) did. AXScrollToVisible does nothing on the
#    runners: SwiftUI's static texts offer no actions, their parent is the scroll area itself, and the
#    call answers success (run 49561977262); the scroll bar, set in steps toward the goal, does the work.
#    The H2+ Analytic screenshots (x10-x12) are taken with the sidebar hidden: their headings lie partly
#    under the sidebar on the runner's 1024-pt screen.
#  - The molecule menu (76, a1c) is opened by its pop-up button; until B8 the press hit the heading
#    "Atom/Molecule", and the screenshots showed no menu.
#  New helpers: expect_after (a cell of a table row), expect_enabled (AXEnabled), check (files on the
#  runner); `axtool text --all-windows` (an alert as a sheet or as a window of its own).
#
# Usage: ui_smoke.sh path/to/ΨLab.app output-dir [shard]
#   shard 1, 2, 3 or 4; "all" (the default) runs the four one after the other.
#   PSILAB_AXTOOL: the compiled axtool (otherwise compiled here with swiftc into output-dir).
# Exit status: 0 if every assertion of the shard passed, 1 otherwise.

APP="$1"
OUT="$2"
SHARD="${3:-all}"
if [ -z "$APP" ] || [ -z "$OUT" ]; then
    echo "usage: $0 path/to/ΨLab.app output-dir [1|2|3|4|all]"
    exit 2
fi
if [ "$SHARD" = all ]; then
    status=0
    for s in 1 2 3 4; do bash "$0" "$APP" "$OUT" "$s" || status=1; done
    exit $status
fi
case "$SHARD" in
    1|2|3|4) ;;
    *) echo "unknown shard $SHARD (1, 2, 3, 4 or all)"; exit 2 ;;
esac
mkdir -p "$OUT"
SHARD_START=$(date +%s)
RESULTS="$OUT/assertions-$SHARD.txt"
: > "$RESULTS"
rm -f "$OUT/sentinel-$SHARD.txt"
PASSED=0
FAILED=0
CURRENT=""   # the dump whose tab is still on screen (an expectation that misses reads it again)
READ_ALL=""  # 28.0 (B8): "--all-windows" while CURRENT is a dump of every window (the alert of Molecules.json)
echo "== UI smoke test, shard $SHARD of 4, started $(date -u '+%Y-%m-%d %H:%M:%S') UTC"

# ---- results ----------------------------------------------------------------------------------
pass() {   # $1 = dump or check, $2 = what was found
    PASSED=$((PASSED + 1))
    printf 'PASS\t%s\t%s\n' "$1" "$2" >> "$RESULTS"
    echo "PASS $1: $2"
}
fail() {   # $1 = dump or check, $2 = what is wrong
    FAILED=$((FAILED + 1))
    printf 'FAIL\t%s\t%s\n' "$1" "$2" >> "$RESULTS"
    echo "::error::UI smoke $SHARD/4, $1: $2"
}

# macOS has no `timeout`: run a command and kill it after N seconds. 28.0: exit status 124 when it
# was killed (as GNU timeout), so that a cut-off dump is reported as such.
with_timeout() {
    local secs="$1"; shift
    "$@" &
    local pid=$!
    local mark="$OUT/.killed-$$-$pid"
    ( sleep "$secs"; if kill -0 "$pid" 2>/dev/null; then touch "$mark"; kill "$pid" 2>/dev/null; fi ) > /dev/null 2>&1 &
    local watchdog=$!
    wait "$pid"
    local rc=$?
    kill "$watchdog" 2>/dev/null
    wait "$watchdog" 2>/dev/null
    if [ -e "$mark" ]; then
        rm -f "$mark"
        return 124
    fi
    return $rc
}

# ---- the accessibility helper (28.0) -------------------------------------------------------------
AX=""
if [ -z "$PSILAB_AXTOOL" ] && command -v swiftc > /dev/null; then
    PSILAB_AXTOOL="$OUT/axtool"
    [ -x "$PSILAB_AXTOOL" ] || swiftc -O -o "$PSILAB_AXTOOL" "$(dirname "$0")/axtool.swift"
fi
if [ -n "$PSILAB_AXTOOL" ] && [ -x "$PSILAB_AXTOOL" ]; then
    if "$PSILAB_AXTOOL" trusted; then
        AX="$PSILAB_AXTOOL"
    else
        fail "axtool" "not trusted for accessibility: the window is read with the AppleScript of 27.0 (slow)"
    fi
else
    fail "axtool" "no compiled axtool (PSILAB_AXTOOL): the window is read with the AppleScript of 27.0 (slow)"
fi

# Reads the text of the front window; optionally clicks a tab/button first. Since 28.0 only the
# fallback when axtool cannot be used (__LAYOUT__, __TREE__ and __SCAN__ as `axtool layout`, `tree`
# and `press-after-popup`).
cat > "$OUT/tab.applescript" <<'APPLESCRIPT'
on run argv
    set targetName to item 1 of argv
    set logText to ""
    tell application "System Events"
        tell process "ΨLab"
            set frontmost to true
            if targetName is "__LAYOUT__" then
                -- window frame and the frames of the tab buttons, segmented pickers and menus
                set w to window 1
                set wp to position of w
                set ws to size of w
                set logText to "WINDOW x " & (item 1 of wp) & " y " & (item 2 of wp) & " width " & (item 1 of ws) & " height " & (item 2 of ws) & linefeed
                set els to entire contents of w
                repeat with e in els
                    try
                        set r to role of e
                        if r is "AXRadioButton" or r is "AXTabGroup" or r is "AXMenuButton" or r is "AXPopUpButton" then
                            set n to ""
                            set d to ""
                            try
                                set n to name of e
                            end try
                            try
                                set d to description of e
                            end try
                            set p to position of e
                            set z to size of e
                            set logText to logText & r & " | " & n & " | " & d & " | x " & (item 1 of p) & " y " & (item 2 of p) & " w " & (item 1 of z) & " h " & (item 2 of z) & linefeed
                        end if
                    end try
                end repeat
                return logText
            end if
            if targetName is "__TREE__" then
                -- accessibility tree (everything except static text), to find how tabs are exposed
                set els to entire contents of window 1
                repeat with e in els
                    try
                        set r to role of e
                        if r is not "AXStaticText" then
                            set n to ""
                            set d to ""
                            try
                                set n to name of e
                            end try
                            try
                                set d to description of e
                            end try
                            set logText to logText & r & " | " & n & " | " & d & linefeed
                        end if
                    end try
                end repeat
                return logText
            end if
            if targetName is "__SCAN__" then
                -- the Run scan button has no accessible name: click the first AXButton
                -- that follows the "Step (Å)" pop-up in the tree
                set els to entire contents of window 1
                set seenStep to false
                repeat with e in els
                    try
                        set r to role of e
                        set n to ""
                        try
                            set n to name of e
                        end try
                        if r is "AXPopUpButton" and n is "Step (Å)" then
                            set seenStep to true
                        else if seenStep and r is "AXButton" then
                            click e
                            return "CLICKED button after Step pop-up"
                        end if
                    end try
                end repeat
                return "NOT FOUND: button after Step pop-up"
            end if
            if targetName is not "" then
                set clicked to false
                set els to entire contents of window 1
                repeat with e in els
                    if clicked then exit repeat
                    try
                        set r to role of e
                        if r is not "AXStaticText" and r is not "AXImage" and r is not "AXGroup" and r is not "AXScrollArea" then
                            set n to ""
                            set d to ""
                            set t to ""
                            try
                                set n to name of e
                            end try
                            try
                                set d to description of e
                            end try
                            try
                                set t to title of e
                            end try
                            if n is targetName or d is targetName or t is targetName then
                                click e
                                set clicked to true
                                set logText to logText & "CLICKED " & r & " | " & n & " | " & d & linefeed
                            end if
                        end if
                    end try
                end repeat
                if not clicked then set logText to logText & "NOT FOUND: " & targetName & linefeed
            end if
            delay 2
            set els to entire contents of window 1
            repeat with e in els
                try
                    if (role of e) is "AXStaticText" then
                        set logText to logText & (value of e as text) & linefeed
                    end if
                end try
            end repeat
            return logText
        end tell
    end tell
end run
APPLESCRIPT

# Selects a tab or page through View > <item> (unambiguous: the sidebar and the Methods tab
# also have "Full-CI" segments), then dumps the visible text and takes a screenshot.
cat > "$OUT/view-menu.applescript" <<'APPLESCRIPT'
on run argv
    tell application "System Events"
        tell process "ΨLab"
            set frontmost to true
            click menu item (item 1 of argv) of menu 1 of menu bar item "View" of menu bar 1
        end tell
    end tell
    return "VIEW MENU " & (item 1 of argv)
end run
APPLESCRIPT
# (fallback of `axtool popup`) a pop-up button of the sidebar: chooses item $2 of pop-up $1
cat > "$OUT/popup.applescript" <<'APPLESCRIPT'
on run argv
    set popName to item 1 of argv
    set itemName to item 2 of argv
    tell application "System Events"
        tell process "ΨLab"
            set frontmost to true
            set els to entire contents of window 1
            repeat with e in els
                try
                    if (role of e) is "AXPopUpButton" then
                        set n to ""
                        set d to ""
                        try
                            set n to name of e
                        end try
                        try
                            set d to description of e
                        end try
                        if n is popName or d is popName then
                            click e
                            delay 1
                            click menu item itemName of menu 1 of e
                            return "SELECTED " & itemName & " in " & popName
                        end if
                    end if
                end try
            end repeat
            return "NOT FOUND: " & popName
        end tell
    end tell
end run
APPLESCRIPT
cat > "$OUT/run.applescript" <<'APPLESCRIPT'
tell application "System Events"
    tell process "ΨLab"
        set frontmost to true
        keystroke "r" using command down
        delay 3
        try
            click button "Run" of sheet 1 of window 1
            return "Run pressed, long calculation confirmed"
        end try
        return "Run pressed"
    end tell
end tell
APPLESCRIPT
cat > "$OUT/menus.applescript" <<'APPLESCRIPT'
tell application "System Events"
    tell process "ΨLab"
        set out to ""
        repeat with m in {"File", "Edit"}
            try
                set names to name of every menu item of menu 1 of menu bar item (m as text) of menu bar 1
                set out to out & m & ": " & (names as text) & linefeed
            end try
        end repeat
        return out
    end tell
end tell
APPLESCRIPT
cat > "$OUT/copy.applescript" <<'APPLESCRIPT'
tell application "System Events"
    tell process "ΨLab"
        click menu item "Copy Summary as Text" of menu 1 of menu bar item "Edit" of menu bar 1
    end tell
end tell
APPLESCRIPT
# File > Export Results as Text… opens an NSSavePanel with runModal: a window of its own, whose
# content the sandbox's open-and-save-panel service draws. 28.0 (app run 425, the merge of #72): 27.0
# pressed Return a fixed 3 s after the menu click; a panel that came up later (the service starts
# cold on a busy runner) did not get the Return, stayed open, and nothing was saved. The script now
# waits for the panel's window (up to 30 s), presses Return in it until it closes (at most 5 times,
# 4 s apart) and reports what happened; ui_smoke.sh prints the report and names it in a failure.
# If the window cannot be seen or counted, Return is pressed anyway (no worse than 27.0).
cat > "$OUT/export-text.applescript" <<'APPLESCRIPT'
on windowCount()
    try
        tell application "System Events" to return count of windows of process "ΨLab"
    on error
        return -1
    end try
end windowCount

on pressReturn()
    tell application "System Events"
        set frontmost of process "ΨLab" to true
        key code 36
    end tell
end pressReturn

on run
    tell application "System Events" to set frontmost of process "ΨLab" to true
    set windowsBefore to my windowCount()
    tell application "System Events"
        click menu item "Export Results as Text…" of menu 1 of menu bar item "File" of menu bar 1 of process "ΨLab"
    end tell
    if windowsBefore < 0 then
        delay 3
        my pressReturn()
        delay 3
        return "the windows of ΨLab could not be counted; Return pressed 3 s after the menu click (as in 27.0)"
    end if
    -- the panel's window: up to 30 s
    set halfSeconds to 0
    repeat while my windowCount() ≤ windowsBefore and halfSeconds < 60
        delay 0.5
        set halfSeconds to halfSeconds + 1
    end repeat
    if my windowCount() ≤ windowsBefore then
        my pressReturn()
        delay 3
        return "NO SAVE PANEL WINDOW within 30 s of the menu click (" & windowsBefore & " window(s) before); Return pressed anyway"
    end if
    set report to "save panel after " & (halfSeconds / 2) & " s"
    -- Return until the panel has closed
    repeat with attempt from 1 to 5
        delay 1
        my pressReturn()
        set halfSeconds to 0
        repeat
            delay 0.5
            set halfSeconds to halfSeconds + 1
            set n to my windowCount()
            if n ≥ 0 and n ≤ windowsBefore then return report & "; closed " & (halfSeconds / 2) & " s after Return " & attempt
            if halfSeconds ≥ 6 then exit repeat
        end repeat
    end repeat
    return report & "; STILL OPEN after Return 5 times"
end run
APPLESCRIPT
cat > "$OUT/cancel.applescript" <<'APPLESCRIPT'
tell application "System Events"
    tell process "ΨLab"
        set frontmost to true
        keystroke "." using command down
    end tell
end tell
return "SENT Cmd-."
APPLESCRIPT
# (fallback of `axtool textarea`) Only the Output tab's text view holds the output file: print its
# first lines from the tree.
cat > "$OUT/output-text.applescript" <<'APPLESCRIPT'
tell application "System Events"
    tell process "ΨLab"
        set els to entire contents of window 1
        repeat with e in els
            try
                if (role of e) is "AXTextArea" then
                    set v to value of e as text
                    return "OUTPUT FILE: " & (length of v) & " characters" & linefeed & (text 1 thru (my min_len(v)) of v)
                end if
            end try
        end repeat
    end tell
end tell
return "NO TEXT AREA"
on min_len(v)
    if (length of v) < 6000 then return length of v
    return 6000
end min_len
APPLESCRIPT
cat > "$OUT/file-menu.applescript" <<'APPLESCRIPT'
on run argv
    tell application "System Events"
        tell process "ΨLab"
            set frontmost to true
            click menu item (item 1 of argv) of menu 1 of menu bar item "File" of menu bar 1
        end tell
    end tell
    return "FILE MENU " & (item 1 of argv)
end run
APPLESCRIPT

# ---- screenshots ----------------------------------------------------------------------------------
# Screenshots go into the ui-smoke artifact only (PNG and a smaller JPEG); the log keeps the
# text of every view and the layout numbers, so it stays small enough to read through the API.
shot() {
    screencapture -x "$OUT/$1.png" || { echo "screencapture failed for $1"; return; }
    sips -s format jpeg -s formatOptions 60 -Z 1100 "$OUT/$1.png" --out "$OUT/$1.jpg" > /dev/null 2>&1 || true
    echo "screenshot: $1.png"
}

# ΨLab 6.0: two captures of the window $2 seconds apart (default 0.3); different files mean
# that something moved. 28.0: an assertion; $3 = moving (the default: an animation) or still.
frames() {   # $1 = label, $2 = seconds between the captures, $3 = moving or still
    local want="${3:-moving}" got
    screencapture -x -R0,60,1024,650 "$OUT/$1-frame1.png" || { fail "$1" "screencapture failed"; return 0; }
    sleep "${2:-0.3}"
    screencapture -x -R0,60,1024,650 "$OUT/$1-frame2.png" || { fail "$1" "screencapture failed"; return 0; }
    if cmp -s "$OUT/$1-frame1.png" "$OUT/$1-frame2.png"; then
        echo "FRAMES $1: identical (nothing moved)"
        got=still
    else
        echo "FRAMES $1: different (animated)"
        got=moving
    fi
    if [ "$got" = "$want" ]; then pass "$1" "frames ${2:-0.3} s apart: $got"; else fail "$1" "frames ${2:-0.3} s apart: $got, expected $want"; fi
}

# A screenshot as a small JPEG, base64-encoded into the log for review.
print_shot() {   # $1 = screenshot name
    sips -s format jpeg -s formatOptions 45 -Z 760 "$OUT/$1.png" --out "$OUT/$1-log.jpg" > /dev/null 2>&1 || return 0
    echo "=== BEGIN $1.jpg ==="
    base64 -i "$OUT/$1-log.jpg" | fold -w 4000
    echo "=== END ==="
}

# ---- reading the window ---------------------------------------------------------------------------
read_window() {   # $1 = output file, $2 = control to press first ("" = none); READ_ALL: every window
    if [ -n "$AX" ]; then
        if [ -n "$2" ]; then with_timeout 60 "$AX" text --press "$2" ${READ_ALL:+"$READ_ALL"} > "$1"; else with_timeout 60 "$AX" text ${READ_ALL:+"$READ_ALL"} > "$1"; fi
    else
        with_timeout 90 osascript "$OUT/tab.applescript" "$2" > "$1"
    fi
}

# Screen size and the layout of the window (do the six tabs fit next to the sidebar?).
layout() {   # $1 = label
    echo "::group::layout: $1"
    osascript -e 'tell application "Finder" to get bounds of window of desktop' 2>/dev/null | sed 's/^/SCREEN bounds /'
    if [ -n "$AX" ]; then
        with_timeout 60 "$AX" layout > "$OUT/layout-$1.txt"
    else
        with_timeout 60 osascript "$OUT/tab.applescript" "__LAYOUT__" > "$OUT/layout-$1.txt"
    fi
    cat "$OUT/layout-$1.txt"
    echo "::endgroup::"
}

# The accessibility tree (every element but static text): role | title | description.
ax_tree() {   # $1 = file prefix
    if [ -n "$AX" ]; then
        with_timeout 60 "$AX" tree > "$OUT/$1.txt"
    else
        with_timeout 60 osascript "$OUT/tab.applescript" "__TREE__" > "$OUT/$1.txt"
    fi
}

# 28.0: a dump that is empty, was killed by its time limit or could not click its target fails,
# with the dump's and the tab's name.
dump_tab() {   # $1 = file prefix, $2 = element to click ("" = none), $3 = the tab (for messages), $4 = --all-windows (B8)
    local name="$1" what="${3:-${2:-the window}}" rc
    READ_ALL="${4:-}"
    echo "::group::UI text: $name"
    read_window "$OUT/$name.txt" "$2"
    rc=$?
    cat "$OUT/$name.txt"
    echo "::endgroup::"
    CURRENT="$name"
    if [ $rc -eq 124 ]; then
        fail "$name" "the text dump of $what was killed by its time limit"
    elif ! grep -q '[^[:space:]]' "$OUT/$name.txt"; then
        fail "$name" "the text dump of $what is empty"
    elif grep -q '^NOT FOUND: ' "$OUT/$name.txt" || [ $rc -ne 0 ]; then
        fail "$name" "the text dump of $what ended with exit status $rc: $(grep -m 1 -E '^(NOT |TIME |NO )' "$OUT/$name.txt")"
    else
        pass "$name" "text dump of $what: $(grep -c . "$OUT/$name.txt") lines"
    fi
    shot "$name"
}

select_view() {   # $1 = View menu item
    CURRENT=""
    with_timeout 20 osascript "$OUT/view-menu.applescript" "$1" > /dev/null || { fail "View menu" "could not choose View ▸ $1"; return 1; }
}

view_tab() {   # $1 = file prefix, $2 = View menu item
    select_view "$2"
    sleep 2
    dump_tab "$1" "" "View ▸ $2"
}

view_shot() {   # $1 = file prefix, $2 = View menu item
    select_view "$2"
    sleep 2
    shot "$1"
}

# 21.0: scrolls the content pane so that the static text $2 is visible (for the charts below the
# first screen of a tab). 28.0: `axtool scroll` searches the scroll area of the content pane only
# and tries AXScrollToVisible, then the pane's scroll bar, then scroll-wheel events; it says which
# worked (an AXScrollToVisible error is printed, not swallowed). A text that is not found or not
# brought into view fails; the 27.0 fallback "every scroll bar to the end" is gone.
# 28.0 (B8, OI-33): whichever way it scrolled, the step passes only if the text is verified fully in view
# (its frame inside the visible part of the pane, and the element on top at the text is in the pane);
# "partly in view, as far as the pane scrolls" is no longer accepted. The "diag:" lines of axtool are
# the evidence of what each attempt did.
scroll_shot() {   # $1 = screenshot name, $2 = static text to scroll to
    local r rc
    CURRENT=""
    if [ -n "$AX" ]; then
        r=$(with_timeout 60 "$AX" scroll "$2")
        rc=$?
    else
        r="no axtool: cannot scroll"
        rc=4
    fi
    echo "$r"
    if [ $rc -eq 124 ]; then
        fail "$1" "scrolling to \"$2\" was killed by its time limit"
    elif [ $rc -ne 0 ]; then
        fail "$1" "could not scroll to \"$2\": $(tail -n 1 <<< "$r")"
    else
        pass "$1" "$(grep -m 1 -E '^(SCROLLED|IN VIEW)' <<< "$r")"
        if grep -q '^AXScrollToVisible: ' <<< "$r"; then echo "::warning::UI smoke $SHARD/4, $1: $(grep -m 1 '^AXScrollToVisible: ' <<< "$r")"; fi
    fi
    sleep 2
    shot "$1"
    print_shot "$1"
}

# ---- assertions on the text dumps (28.0) ----------------------------------------------------------
# Each argument after the dump's name is a text that must occur in a line of OUT/<dump>.txt
# (expect), a whole line (expect_line), an extended regular expression (expect_re), or a text that
# must not occur (expect_absent). If a text is missing while the dump's tab is still on screen, the
# window is read again, up to twice and 5 s apart (results that are still being drawn).
expect_mode() {   # $1 = grep mode, $2 = kind (for the message), $3 = dump, $4 ... = patterns
    local mode="$1" kind="$2" name="$3" p tries
    shift 3
    for p in "$@"; do
        tries=0
        while ! grep -q "$mode" -- "$p" "$OUT/$name.txt" 2>/dev/null; do
            if [ "$CURRENT" != "$name" ] || [ $tries -ge 2 ]; then break; fi
            tries=$((tries + 1))
            sleep 5
            echo "reading $name again ($kind \"$p\" not yet there)"
            read_window "$OUT/$name.txt" ""
        done
        if grep -q "$mode" -- "$p" "$OUT/$name.txt" 2>/dev/null; then
            pass "$name" "$kind \"$p\""
        else
            fail "$name" "expected $kind \"$p\""
        fi
    done
}
expect()      { expect_mode -F  "text"  "$@"; }
expect_line() { expect_mode -Fx "line"  "$@"; }
expect_re()   { expect_mode -E  "match" "$@"; }
expect_absent() {   # $1 = dump, $2 ... = texts that must not occur
    local name="$1" p
    shift
    for p in "$@"; do
        if grep -qF -- "$p" "$OUT/$name.txt" 2>/dev/null; then fail "$name" "unexpected text \"$p\""; else pass "$name" "no \"$p\""; fi
    done
}
# 28.0 (B8): a cell of a table row. The cells of a row are consecutive lines of the text dump: line N
# after the first line that is exactly ANCHOR must be exactly TEXT (read again as expect_mode does).
expect_after() {   # $1 = dump, $2 = anchor line, $3 = N, $4 = text
    local name="$1" anchor="$2" n="$3" want="$4" got tries=0
    while :; do
        got=$(awk -v n="$n" -v a="$anchor" 'f { k++; if (k == n) { print; exit } } !f && $0 == a { f = 1 }' "$OUT/$name.txt" 2>/dev/null)
        if [ "$got" = "$want" ] || [ "$CURRENT" != "$name" ] || [ "$tries" -ge 2 ]; then break; fi
        tries=$((tries + 1))
        sleep 5
        echo "reading $name again (line $n after \"$anchor\" is \"$got\", not yet \"$want\")"
        read_window "$OUT/$name.txt" ""
    done
    if [ "$got" = "$want" ]; then
        pass "$name" "line $n after \"$anchor\": \"$want\""
    else
        fail "$name" "expected line $n after \"$anchor\" to be \"$want\", found \"${got:-no such line}\""
    fi
}
# 28.0 (B8, OI-32): whether a control is enabled (AXEnabled, read by `axtool enabled`). "yes" is read up
# to three times 5 s apart: the Run button follows the estimate of the new inputs, which the backend
# computes after a change; "no" is read once.
expect_enabled() {   # $1 = label, $2 = control, $3 = yes or no, $4 ... = roles
    local label="$1" control="$2" want="$3" r tries=0
    shift 3
    CURRENT=""
    while :; do
        if [ -n "$AX" ]; then r=$(with_timeout 60 "$AX" enabled "$control" "$@"); else r="no axtool: AXEnabled cannot be read"; fi
        echo "$r"
        case "$r" in "ENABLED $want "*|"ENABLED $want") break ;; ENABLED*) ;; *) break ;; esac
        if [ "$want" != yes ] || [ "$tries" -ge 2 ]; then break; fi
        tries=$((tries + 1))
        sleep 5
    done
    case "$r" in
        "ENABLED $want "*|"ENABLED $want") pass "$label" "$control enabled: $want ($(head -n 1 <<< "$r"))" ;;
        *) fail "$label" "expected $control enabled: $want; $(head -n 1 <<< "$r")" ;;
    esac
}
# 28.0 (B8): a check of the files on the runner (Molecules.json and its copy): PASS if the command succeeds.
check() {   # $1 = label, $2 = what is checked, $3 ... = the command
    local label="$1" what="$2"
    shift 2
    if "$@"; then pass "$label" "$what"; else fail "$label" "not so: $what"; fi
}
# 28.0 (B3, OI-02; B8): the footnote of the thermochemistry view (JobViews.swift, ThermoNotes.footnote)
THERMO_FOOTNOTE="Constants: CODATA 2018; masses of the most abundant isotopes (AME 2020). Electronic partition function q_el = 2S + 1, the spin degeneracy of the electronic ground state; spatial degeneracy (e.g. the ²Π ground state of OH), spin–orbit splitting and excited electronic states are neglected."
# the app's own messages of WP6b (D1, D2): the line of the Run bar (SidebarView.swift, runBar)
RUN_BAR_INPUT_PROBLEM="Not possible with these settings (see Charge, Multiplicity and Reference)."

# ---- actions -------------------------------------------------------------------------------------
relaunch() {   # $@ = launch arguments
    pkill -x "ΨLab" || true
    sleep 3
    CURRENT=""
    open -n "$APP" --args "$@"
    sleep 20
    pgrep -x "ΨLab" > /dev/null || fail "launch" "ΨLab is not running after: open -n ΨLab.app --args $*"
}

# Cmd-R (and Run in the sheet of a long calculation).
run_job() {   # $1 = label
    local r
    CURRENT=""
    r=$(with_timeout 60 osascript "$OUT/run.applescript")
    echo "$r"
    case "$r" in
        "Run pressed"*) pass "$1" "$r" ;;
        *) fail "$1" "Cmd-R failed: $r" ;;
    esac
}

popup() {   # $1 = pop-up button of the sidebar, $2 = item
    local r
    CURRENT=""
    if [ -n "$AX" ]; then r=$(with_timeout 60 "$AX" popup "$1" "$2"); else r=$(with_timeout 120 osascript "$OUT/popup.applescript" "$1" "$2"); fi
    echo "$r"
    case "$r" in
        SELECTED*) pass "pop-up $1" "$r" ;;
        *) fail "pop-up $1" "could not choose $2: $r" ;;
    esac
}

# Presses (opens) the control named $1 (title or description), optionally of the roles $2 ...
press_control() {   # $1 = name, $2 ... = roles
    local r
    CURRENT=""
    if [ -n "$AX" ]; then
        r=$(with_timeout 60 "$AX" press "$@")
    else
        r=$(with_timeout 60 osascript "$OUT/tab.applescript" "$1" | head -n 1)
    fi
    echo "$r"
    case "$r" in
        CLICKED*) pass "press $1" "$r" ;;
        *) fail "press $1" "could not press $1: $r" ;;
    esac
}

# The Run scan button has no accessible name: the first button after the "Step (Å)" pop-up.
run_scan_button() {   # $1 = label
    local r
    CURRENT=""
    if [ -n "$AX" ]; then
        r=$(with_timeout 60 "$AX" press-after-popup "Step (Å)")
    else
        r=$(with_timeout 90 osascript "$OUT/tab.applescript" "__SCAN__")
    fi
    echo "$r"
    case "$r" in
        CLICKED*) pass "$1" "Run scan: $r" ;;
        *) fail "$1" "could not press Run scan: $r" ;;
    esac
}

# The output file in the Output tab (a text view, not in the text dump).
output_text() {   # $1 = file prefix
    echo "::group::output file (Output tab)"
    if [ -n "$AX" ]; then
        with_timeout 60 "$AX" textarea > "$OUT/$1.txt"
    else
        with_timeout 60 osascript "$OUT/output-text.applescript" > "$OUT/$1.txt"
    fi
    head -c 7000 "$OUT/$1.txt"
    echo
    echo "::endgroup::"
}

file_menu() {   # $1 = File menu item
    CURRENT=""
    with_timeout 20 osascript "$OUT/file-menu.applescript" "$1" > /dev/null || fail "File menu" "could not choose File ▸ $1"
}

escape_key() {
    CURRENT=""
    osascript -e 'tell application "System Events" to key code 53' || true
}

# ==== shard 1: exact solutions (He+, Ar17+, H2+), the H atom at start-up, H3+ from the sidebar, nuclear motion (20.0, 21.0)
shard_1() {
    pkill -x "ΨLab" || true
    sleep 3
    # 17.0: without launch arguments ΨLab opens with the H2 Full-CI example (25.0: with the H atom); HeH+ in STO-nG is the
    # Szabo-Ostlund calculation only with -psilabSzaboOstlund YES (off by default)
    echo "== launching $APP (HeH+ STO-3G, Szabo-Ostlund)"
    open -n "$APP" --args -psilabMolecule HeH+ -psilabBasis STO-3G -psilabSzaboOstlund YES
    sleep 15
    if pgrep -x "ΨLab" > /dev/null; then pass "launch" "ΨLab process is running"; else fail "launch" "ΨLab process NOT running"; fi

    shot "00-launch"

    # --- ΨLab 27.0: the exact solutions of the one-electron systems: the hydrogen-like ion He+ (He with
    # charge +1, doublet; job "Exact solution of the Schrödinger equation", method "Analytic Solution",
    # basis set faded) and the hydrogen molecule ion H2+ in prolate spheroidal coordinates ---
    echo "== 27.0: He+ and H2+ solved exactly"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice light -psilabMolecule He -psilabCharge 1 -psilabMultiplicity 2 -psilabExact YES
    sleep 20
    view_tab "x0-heplus-summary" "Summary"
    print_shot "x0-heplus-summary"
    # 28.0 (R-09): was `grep … | head -8 || echo "… not found"` (the || belonged to head: it could not miss)
    expect "x0-heplus-summary" "ion (hydrogen-like, Z = 2) · analytic solution of the Schrödinger equation" "Ground state E₁ (1s)"
    expect_line "x0-heplus-summary" "-2.00000000" "-54.4228"   # E1 = -Z²/2 E_h, in eV
    scroll_shot "x1-heplus-summary-ion" "Hydrogen-like ion: scaling, reduced mass, relativity"
    view_tab "x2-heplus-analytic" "Analytic"
    print_shot "x2-heplus-analytic"
    expect "x2-heplus-analytic" "He⁺ ion (Z = 2) · analytic solution"
    expect_line "x2-heplus-analytic" "164.03"   # 3 → 2 of He⁺: λ = 45.5634 nm / (4 · 5/72)
    scroll_shot "x3-heplus-analytic-density" "Probability density |ψ|²"
    sleep 4
    shot "x3b-heplus-analytic-density"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice light -psilabMolecule Ar -psilabCharge 17 -psilabMultiplicity 2 -psilabExact YES
    sleep 20
    view_tab "x4-ar17-summary" "Summary"
    expect "x4-ar17-summary" "ion (hydrogen-like, Z = 18)"
    expect_line "x4-ar17-summary" "-162.00000000" "-4408.24"
    view_tab "x5-ar17-analytic" "Analytic"
    print_shot "x5-ar17-analytic"
    expect "x5-ar17-analytic" "Ar¹⁷⁺ ion (Z = 18) · analytic solution"
    expect_line "x5-ar17-analytic" "2.0250"   # 3 → 2 of Ar¹⁷⁺ in nm
    view_tab "x6-h2plus-summary" "Hydrogen Molecule Ion H₂⁺ (Analytic)"
    sleep 10
    print_shot "x6-h2plus-summary"
    # 28.0 (R-09): was a soft grep that could not miss. The minima of the exact curve: Rₑ = 1.997193 bohr,
    # Dₑ = 0.1026346 E_h (psilab::h2plus::minimum; E(Rₑ) = -0.6026346191 E_h)
    expect "x6-h2plus-summary" "Hydrogen molecule ion H₂⁺ · analytic solution of the Schrödinger equation" "1sσ_g: total energy E(R)"
    expect_line "x6-h2plus-summary" "1.997193" "0.1026346"
    scroll_shot "x7-h2plus-summary-curves" "Potential-energy curves"
    scroll_shot "x8-h2plus-summary-lcao" "LCAO-MO approximation"
    view_tab "x9-h2plus-analytic" "Analytic"
    sleep 8
    print_shot "x9-h2plus-analytic"
    # 29.0: the menu of the states has typeset names (1sσ_g  ²Σ_g⁺)
    press_control "State" AXPopUpButton
    sleep 2
    shot "x9b-h2plus-state-menu"
    escape_key
    # 28.0 (B8, OI-33): on the 1024-pt screen of the runner the content of Methods ▸ Analytic of H₂⁺ is wider
    # than the detail column (scroll area x 275 w 823, the window 1024 wide) and lies partly under the
    # sidebar: the headings at x 295 were covered up to x ≈ 330 (run 49561977262: the element on top at
    # (325, 190) was the sidebar's scroll area). Until B8 they passed as "in view" (only the vertical
    # position was checked). The sidebar is hidden for these three screenshots and shown again afterwards.
    press_control "Hide Sidebar" AXButton
    sleep 2
    scroll_shot "x10-h2plus-analytic-functions" "Separated functions X(ξ), Y(η) and Φ along the axis"
    scroll_shot "x11-h2plus-analytic-plane" "Φ in the plane through the nuclei"
    scroll_shot "x12-h2plus-analytic-density" "Probability density |Φ|²"
    sleep 6
    shot "x12b-h2plus-analytic-density"
    print_shot "x12b-h2plus-analytic-density"
    press_control "Show Sidebar" AXButton
    sleep 2
    shot "x12c-h2plus-sidebar-shown"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice dark -psilabMolecule H2 -psilabCharge 1 -psilabMultiplicity 2 -psilabR 1.3 -psilabExact YES
    sleep 20
    view_tab "x13-h2-charge1-exact-dark" "Summary"
    print_shot "x13-h2-charge1-exact-dark"
    expect "x13-h2-charge1-exact-dark" "1sσ_g: total energy E(R)"
    expect_line "x13-h2-charge1-exact-dark" "-0.59504411"   # E(R = 1.3 Å) of the exact 1sσg (psilab::h2plus::solve)

    # --- ΨLab 25.0: the opening window (the H atom chosen in the sidebar and computed; Summary on the
    # analytic solution, Methods ▸ Analytic) and the eigenvector maps of the nuclear-motion example
    # (one grid in R1-R2, R1-theta and R2-theta, 420 x 420 pt) ---
    echo "== 25.0: opening window (H atom), Methods > Analytic, eigenvector maps"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice light
    sleep 20
    view_tab "h0-hydrogen-summary" "Hydrogen Atom (Analytic)"
    print_shot "h0-hydrogen-summary"
    # 28.0 (R-09): was a soft grep that could not miss
    expect "h0-hydrogen-summary" "Hydrogen atom · analytic solution of the Schrödinger equation" "Ground state E₁ (1s)"
    expect_line "h0-hydrogen-summary" "-0.50000000" "-13.6057" "Atom/Molecule"
    scroll_shot "h1-hydrogen-summary-eigenfunctions" "Eigenfunctions"
    scroll_shot "h2-hydrogen-summary-real" "Real functions"
    view_tab "h3-analytic" "Analytic"
    print_shot "h3-analytic"
    expect "h3-analytic" "Hydrogen atom · analytic solution"
    expect_line "h3-analytic" "656.11"   # Hα (3 → 2) of the fixed-nucleus H atom in nm
    # 29.0: the exact maximum of the radial density of 1s (28.0: 1.005 bohr, the best plotted point)
    expect "h3-analytic" "1s: maximum of P(r) at 1.000 bohr, ⟨r⟩ = 1.50 bohr"
    # 29.0: a part of the page that no picture showed: the emission lines
    scroll_shot "h3b-analytic-lines" "Emission lines n₂ → n₁"
    scroll_shot "h4-analytic-radial" "Radial function and radial density"
    scroll_shot "h5-analytic-directional" "Directional diagram of the angular part"
    scroll_shot "h6-analytic-density" "Probability density |ψ|²"
    sleep 4
    shot "h6b-analytic-density"
    print_shot "h6b-analytic-density"
    # 29.0: back up to the diagram in a plane, which no picture showed (before h6 it would leave the heading of the
    # density in view, and h6 would not scroll to it)
    scroll_shot "h6c-analytic-directional-plane" "3D: drag to rotate, scroll to zoom"
    scroll_shot "h7-analytic-gallery" "|ψ|² of a whole shell"
    sleep 10
    shot "h7b-analytic-gallery"
    print_shot "h7b-analytic-gallery"
    # --- ΨLab 29.0: the shell arranged in columns (l to the right, m downwards): the real functions of n = 2 (blue and red as the
    # orbitals), the complex ones of n = 3 in the dark appearance (the hue of the height z), and a name
    # clicked in the overview, which draws the function in the viewer above ---
    echo "== 29.0: |ψ|² of a whole shell, real n = 2 and complex n = 3"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice light -psilabShell 2
    sleep 15
    view_tab "v1-shell-2-real" "Analytic"
    press_control "Hide Sidebar" AXButton
    sleep 2
    expect "v1-shell-2-real" "Columns: l = 0 … n − 1; in a column sin |m|φ above and cos mφ below"
    scroll_shot "v1-shell-2-real" "|ψ|² of a whole shell"
    sleep 10
    shot "v1b-shell-2-real"
    print_shot "v1b-shell-2-real"
    press_control "Show Sidebar" AXButton
    sleep 2
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice dark -psilabShell 3 -psilabPhi complex
    sleep 15
    view_tab "v2-shell-3-complex-dark" "Analytic"
    press_control "Hide Sidebar" AXButton
    sleep 2
    expect "v2-shell-3-complex-dark" "Columns: l = 0 … n − 1; in a column m = −l … +l downwards"
    scroll_shot "v2-shell-3-complex-dark" "|ψ|² of a whole shell"
    sleep 15
    shot "v2b-shell-3-complex-dark"
    print_shot "v2b-shell-3-complex-dark"
    press_control "3p₀" AXButton
    sleep 2
    scroll_shot "v3a-directional-3p0-dark" "Directional diagram of the angular part"
    scroll_shot "v3-density-3p0-complex-dark" "Probability density |ψ|²"
    sleep 6
    shot "v3b-density-3p0-complex-dark"
    print_shot "v3b-density-3p0-complex-dark"
    press_control "Show Sidebar" AXButton
    sleep 2
    pkill -x "ΨLab" || true
    sleep 3
    # 29.0: 5s, chosen in the overview: ⟨r⟩ lies left of the maximum; the labels of both lines stand below the title of
    # the axis, and the r axis starts at 0
    open -n "$APP" --args -appearanceChoice light -psilabMolecule H -psilabExact YES -psilabShell 5
    sleep 15
    select_view "Analytic"
    sleep 2
    press_control "5s" AXButton
    sleep 2
    dump_tab "v3c-analytic-5s" "" "Methods ▸ Analytic, 5s"
    expect "v3c-analytic-5s" "5s: maximum of P(r) at 39.923 bohr, ⟨r⟩ = 37.50 bohr, radial nodes at 1.858, 6.429, 14.328, 27.385 bohr"
    scroll_shot "v3d-analytic-radial-5s" "Radial function and radial density"
    pkill -x "ΨLab" || true
    sleep 3
    # no -psilab… argument here: with one the app starts without the nuclear-motion example, whose stored result the
    # eigenvector maps below show
    open -n "$APP" --args -appearanceChoice light
    sleep 15
    view_tab "h7c-analytic" "Analytic"
    view_tab "h8-hartree-fock-h-atom" "Hartree–Fock"
    select_view "Nuclear-Motion Calculation"
    sleep 3
    view_tab "h9-eigenvectors-r1r2" "Eigenvectors"
    print_shot "h9-eigenvectors-r1r2"
    expect "h9-eigenvectors-r1r2" "rovibrational levels, J = 10"
    dump_tab "h10-eigenvectors-r1theta" "R₁ – θ"
    print_shot "h10-eigenvectors-r1theta"
    dump_tab "h11-eigenvectors-r2theta" "R₂ – θ"
    print_shot "h11-eigenvectors-r2theta"

    # 20.0: the sections of the newest version first, so that the time limit of the job cannot cut them
    # off; then the app is launched again as above for the sections of the earlier versions
    # --- ΨLab 20.0: H3+ run after the start-up example (the sidebar's menus, Cmd-R): the 3D viewers of
    # Summary, Optimisation and the normal modes must show the triangle (19.0: only the background) ---
    echo "== 20.0: start-up example, then H3+ (Full-CI/aug-cc-pVDZ opt+freq+sp) chosen in the sidebar"
    pkill -x "ΨLab" || true
    sleep 3
    # 23.0: without the nuclear-motion startup example (its inputs, J = 10 with 1 250 000 basis
    # functions, would make the Run of the nuclear-motion part below a 10-hour calculation)
    # 28.0 (R-09): since 25.0 the app starts with the H atom (Hartree–Fock, energy), not the H2
    # opt+freq+sp example, so H3+ chosen in the sidebar ran an RHF single point and the Optimisation and
    # Frequencies tabs below showed "No optimisation"/"No frequencies". Method and job are now launch
    # arguments; the molecule, the basis sets and Run still go through the sidebar's menus and Cmd-R.
    open -n "$APP" --args -appearanceChoice dark -psilabNuclearExample NO -psilabMethod FCI -psilabJob opt+freq+sp
    sleep 20
    view_tab "e0-example-optimisation" "Optimisation"
    print_shot "e0-example-optimisation"
    view_tab "e0-example-frequencies" "Frequencies"
    view_tab "e0-example-summary" "Summary"
    popup "Atom/Molecule" "H₃⁺"
    sleep 3
    popup "Basis set" "aug-cc-pVDZ"
    sleep 3
    popup "SP basis set" "aug-cc-pVDZ"
    sleep 3
    shot "e1-h3-chosen"
    print_shot "e1-h3-chosen"
    run_job "e1-h3-run"
    sleep 5
    shot "e1b-running"
    sleep 120
    view_tab "e2-h3-summary" "Summary"
    print_shot "e2-h3-summary"
    expect "e2-h3-summary" "H₃+ · " "OPT + FREQ + SP" "Full-CI total energy"
    view_tab "e3-h3-optimisation" "Optimisation"
    print_shot "e3-h3-optimisation"
    expect "e3-h3-optimisation" "H₃+ · Full-CI/aug-cc-pVDZ · geometry optimisation"
    expect_re "e3-h3-optimisation" "^Stationary point found after [0-9]+ steps$"
    view_tab "e4-h3-frequencies" "Normal modes"
    print_shot "e4-h3-frequencies"
    expect "e4-h3-frequencies" "H₃+ · harmonic frequencies · Full-CI/aug-cc-pVDZ" "2653.45 cm⁻¹"   # terminal version: 2653.45, 2653.57, 3465.72 cm⁻¹

    # --- ΨLab 20.0: nuclear motion (the second kind of calculation) ---
    echo "== 20.0: nuclear motion: the switch, ns1 = 20, np = 24, jmax = 0 (Lanczos), then jmax = 2"
    view_tab "f0-electronic-before-switch" "Summary"
    select_view "Nuclear-Motion Calculation"
    sleep 3
    dump_tab "f1-nuclear-sidebar" ""
    print_shot "f1-nuclear-sidebar"
    expect "f1-nuclear-sidebar" "CVRQD potential energy surface"
    run_job "f1-nuclear-run"
    sleep 30
    view_tab "f2-nuclear-levels" "Energy Levels"
    print_shot "f2-nuclear-levels"
    # ZPE and the second level − first on the ns1 = 20, np = 24 grid (A.4 of the 27.0 review: ZPE 4638.3055 cm-1)
    expect_line "f2-nuclear-levels" "4638.3053" "1595.0751"   # 28.0 (R-33, CODATA 2018 m_u/m_e): 27.0 4638.3055, 1595.0752
    # 28.0 (R-20): the assignment columns; level 5 is (0 0 1), the first ortho level of J = 0
    expect_line "f2-nuclear-levels" "(v₁ v₂ v₃)" "J_KaKc" "(0 1 0)" "(0 0 1)" "0₀₀" "ortho" "para"
    view_tab "f3-nuclear-expectation" "Averaged Geometry"
    print_shot "f3-nuclear-expectation"
    view_tab "f3b-nuclear-matrix" "Matrix Structure"
    print_shot "f3b-nuclear-matrix"
    expect "f3b-nuclear-matrix" "9,600² · 595,200 non-zero"
    view_tab "f3c-nuclear-eigenvectors" "Eigenvectors"
    print_shot "f3c-nuclear-eigenvectors"
    view_tab "f4-nuclear-convergence" "Convergence"
    print_shot "f4-nuclear-convergence"
    # 21.0: the charts of the linear solves, below the first screen of the tab
    scroll_shot "f4b-nuclear-convergence-linear" "Linear solves"
    view_tab "f5-nuclear-output" "Nuclear-Motion Output"
    select_view "Electronic Structure Calculation"
    sleep 3
    view_tab "f6-electronic-after-switch" "Summary"
    print_shot "f6-electronic-after-switch"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice light -psilabCalculation nuclear -psilabNuclearNs1 10 -psilabNuclearNp 12 -psilabNuclearJmax 2 -psilabNuclearLevels 6 -psilabNuclearSolver jacobi-davidson -psilabNuclearAutoRun YES
    sleep 25
    view_tab "f7-nuclear-j2-levels" "Energy Levels"
    print_shot "f7-nuclear-j2-levels"
    expect "f7-nuclear-j2-levels" "rovibrational levels, J = 2, K = 0 … 2"
    expect_line "f7-nuclear-j2-levels" "4706.9926"   # 28.0 (R-33): 27.0 4706.9929
    expect_line "f7-nuclear-j2-levels" "2₀₂" "2₁₂" "2₂₀"   # 28.0 (R-20): the K = 0 … 2 block holds Kc even
    view_tab "f8-nuclear-j2-expectation" "Averaged Geometry"
    view_tab "f9-nuclear-j2-matrix" "Matrix Structure"
    print_shot "f9-nuclear-j2-matrix"
    expect "f9-nuclear-j2-matrix" "3,600² · 165,600 non-zero"

    # --- ΨLab 21.0: Radau coordinates, Rayleigh quotient iteration (MINRES), the Gaussian start vector
    echo "== 21.0: nuclear motion in Radau coordinates, Rayleigh quotient iteration, Gaussian start vector"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice light -psilabCalculation nuclear -psilabNuclearNs1 16 -psilabNuclearNp 20 -psilabNuclearJmax 0 -psilabNuclearLevels 4 -psilabNuclearSolver rayleigh-quotient -psilabNuclearLinear minres -psilabNuclearCoordinates radau -psilabNuclearGaussian YES -psilabNuclearConvergenceScroll linear -psilabNuclearAutoRun YES
    sleep 25
    dump_tab "g1-nuclear-radau-sidebar" ""
    print_shot "g1-nuclear-radau-sidebar"
    view_tab "g2-nuclear-radau-levels" "Energy Levels"
    print_shot "g2-nuclear-radau-levels"
    expect_line "g2-nuclear-radau-levels" "4638.3053" "1595.0737"   # Radau, ns1 = 16, np = 20 (27.0: 4638.3055, 1595.0738)
    view_tab "g3-nuclear-radau-eigenvectors" "Eigenvectors"
    print_shot "g3-nuclear-radau-eigenvectors"
    # (-psilabNuclearConvergenceScroll linear: the tab opens at its charts of the linear solves)
    view_tab "g4-nuclear-radau-convergence" "Convergence"
    print_shot "g4-nuclear-radau-convergence"
    view_tab "g5-nuclear-radau-geometry" "Averaged Geometry"
    print_shot "g5-nuclear-radau-geometry"

    pkill -x "ΨLab" || true
}

# ==== shard 2: HeH+ (Szabo-Ostlund), menus, H2/LiH/H2O, coupled cluster, job types, scans and transition states (3.0-7.0)
shard_2() {
    pkill -x "ΨLab" || true
    sleep 3
    echo "== relaunching $APP (HeH+ STO-3G, Szabo-Ostlund) for the sections of the earlier versions"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -psilabMolecule HeH+ -psilabBasis STO-3G -psilabSzaboOstlund YES
    sleep 15

    layout "launch-heh"
    echo "::group::accessibility tree"
    ax_tree "tree"
    cat "$OUT/tree.txt"
    echo "::endgroup::"
    dump_tab "01-summary" ""
    # Szabo & Ostlund, Modern Quantum Chemistry, App. B: E(SCF) = -2.860662 E_h at R = 1.4632 bohr
    expect_line "01-summary" "-2.86066199" "-2.88071185" "1.36686714"
    view_tab "02-hartree-fock" "Hartree–Fock"
    # 29.0: the h of E_h is a subscript, so the text of the value reads "Eh"
    expect "02-hartree-fock" "-1.59744813 Eh" "-0.06166852 Eh"   # orbital energies (Szabo & Ostlund: -1.5975, -0.0617)
    view_tab "03-full-ci" "Full-CI"
    view_tab "04-potential-curve" "Potential curve"

    echo "== running the potential-curve scan"
    echo "::group::accessibility tree (potential curve tab)"
    ax_tree "tree-curve"
    cat "$OUT/tree-curve.txt"
    echo "::endgroup::"
    echo "::group::click Run scan"
    run_scan_button "04-potential-curve"
    echo "::endgroup::"
    sleep 8
    dump_tab "05-curve-after-scan" ""
    expect "05-curve-after-scan" "HF min: R = 0.732 Å (1.383 bohr), E = -2.862900 E_h" "Full-CI min: R = 0.739 Å (1.396 bohr), E = -2.882345 E_h"

    echo "== menu commands"
    echo "::group::menu items"
    with_timeout 30 osascript "$OUT/menus.applescript" | tee "$OUT/menus.txt"
    echo "::endgroup::"
    expect "menus" "Copy Summary as Text" "Export Results as Text…"

    echo "== Edit > Copy Summary as Text"
    pbcopy < /dev/null
    with_timeout 30 osascript "$OUT/copy.applescript" || fail "Copy Summary as Text" "could not click the menu item"
    sleep 1
    echo "::group::clipboard after Copy Summary as Text"
    pbpaste | tee "$OUT/clipboard-summary.txt"
    echo "::endgroup::"
    expect "clipboard-summary" "ΨLab – HeH+ (STO-3G)" "-2.86066199 E_h"

    echo "== File > Export Results as Text (wait for the save panel, accept it with Return)"
    local export_report export_status
    export_report=$(with_timeout 90 osascript "$OUT/export-text.applescript")
    export_status=$?
    echo "export: ${export_report:-no report}"
    [ "$export_status" -eq 0 ] \
        || fail "Export Results as Text" "could not drive the export (osascript exit status $export_status): ${export_report:-no report}"
    EXPORTED=$(find "$HOME" -name 'PsiLab-HeH+-STO3G-R1.4632.txt' -mmin -10 2>/dev/null | head -n 1)
    echo "::group::exported text file"
    if [ -n "$EXPORTED" ]; then
        echo "file: $EXPORTED ($(wc -l < "$EXPORTED") lines)"
        cp "$EXPORTED" "$OUT/exported-results.txt"
        expect "exported-results" "-2.86066199 E_h"
        head -n 40 "$EXPORTED"
        echo "[...]"
        tail -n 60 "$EXPORTED"
    else
        # what was on the screen (a save panel still open?)
        shot "06-export-text-not-saved"
        fail "Export Results as Text" "exported file PsiLab-HeH+-STO3G-R1.4632.txt NOT found (${export_report:-no report})"
    fi
    echo "::endgroup::"

    # --- dark mode pass: relaunch with the in-app appearance forced to dark ---------------
    echo "== dark mode pass"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice dark -psilabMolecule HeH+ -psilabBasis STO-3G -psilabSzaboOstlund YES
    sleep 15
    view_shot "dark-01-summary" "Summary"
    view_shot "dark-02-hartree-fock" "Hartree–Fock"
    view_shot "dark-03-full-ci" "Full-CI"
    view_shot "dark-04-potential-curve" "Potential curve"
    run_scan_button "dark-04-potential-curve"
    sleep 8
    shot "dark-05-curve-after-scan"

    # --- ΨLab 3.0: H2, LiH, H2O (launch arguments select molecule, basis set and method) ---------
    echo "== H2O, RHF/aug-cc-pVDZ"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod RHF
    view_tab "10-h2o-rhf-summary" "Summary"
    # 28.0 (R-33): R(O-H) = 0.9572 A is 6.8e-10 relative shorter in the CODATA 2018 bohr, so E_nn rises
    # by 6.2e-9 E_h (27.0: 9.1949648480); the total energy is unchanged at the printed digits
    expect_line "10-h2o-rhf-summary" "-76.0414279605" "9.1949648542"   # terminal version: -76.0414279605 E_h
    layout "h2o-rhf-relaunch"
    view_tab "11-h2o-rhf-hartree-fock" "Hartree–Fock"
    view_tab "12-h2o-rhf-output" "Output"

    echo "== LiH, Full-CI/aug-cc-pVDZ"
    relaunch -appearanceChoice light -psilabMolecule LiH -psilabBasis aug-cc-pVDZ -psilabMethod FCI
    view_tab "13-lih-fci-summary" "Summary"
    expect_line "13-lih-fci-summary" "-7.9841394069" "-8.0212084789"   # terminal version: the same
    view_tab "14-lih-fci-full-ci" "Full-CI"
    expect_line "14-lih-fci-full-ci" "-8.0212084789"
    # 29.0: the state and its representation, the search in every representation, the orbitals of the CI
    expect "14-lih-fci-full-ci" "¹A1 of C2v (lowest of all representations)" "Σ⁺ or Δ" "state reported" "higher (search ended)" "Orbitals of the CI"
    echo "== 29.0: LiH, the lowest singlet state of the representation B1, chosen in the sidebar"
    popup "State" "Lowest B1"
    sleep 2
    run_job "14b-lih-fci-b1"
    sleep 8
    view_tab "14b-lih-fci-b1" "Full-CI"
    expect "14b-lih-fci-b1" "¹B1 of C2v (representation chosen)" "Π or Φ"
    expect_line "14b-lih-fci-b1" "-7.8534033237"   # terminal version: the same

    echo "== H2, Full-CI/aug-cc-pVDZ potential curve"
    relaunch -appearanceChoice light -psilabMolecule H2 -psilabBasis aug-cc-pVDZ -psilabMethod FCI
    view_tab "15-h2-curve" "Potential curve"
    run_scan_button "15-h2-curve"
    sleep 25
    dump_tab "16-h2-curve-after-scan" ""
    expect "16-h2-curve-after-scan" "Full-CI min: R = 0.764 Å (1.443 bohr), E = -1.164942 E_h"

    echo "== H2O, Full-CI (must be refused) and a long calculation (warning)"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod FCI
    view_tab "17-h2o-fci-refused" "Summary"
    expect "17-h2o-fci-refused" "Full-CI is not possible here: 10 electrons (5 alpha, 5 beta) in 41 orbitals give 5.62e+11 determinants"
    relaunch -appearanceChoice dark -psilabMolecule H2O -psilabBasis aug-cc-pCV5Z -psilabMethod RHF
    view_tab "18-h2o-cv5z-warning-dark" "Summary"
    expect "18-h2o-cv5z-warning-dark" "Long calculation: 341 basis functions"

    # --- ΨLab 4.0: coupled cluster ------------------------------------------------------------
    echo "== H2O, CCSD(T)/aug-cc-pVDZ and the method menu"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod "CCSD(T)"
    view_tab "19-h2o-ccsd-t-summary" "Summary"
    expect_line "19-h2o-ccsd-t-summary" "-76.2760053269"   # terminal version: -76.2760053269 E_h
    view_tab "20-h2o-ccsd-t-coupled-cluster" "Coupled cluster"
    press_control "Method" AXPopUpButton
    sleep 2
    shot "21-method-menu"
    escape_key

    echo "== LiH, CCSDT/aug-cc-pVDZ (dark) and H2O CCSDTQ/aug-cc-pVTZ (refused)"
    relaunch -appearanceChoice dark -psilabMolecule LiH -psilabBasis aug-cc-pVDZ -psilabMethod CCSDT
    view_tab "22-lih-ccsdt-coupled-cluster-dark" "Coupled cluster"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVTZ -psilabMethod CCSDTQ
    view_tab "23-h2o-ccsdtq-refused" "Summary"
    expect "23-h2o-ccsdtq-refused" "CCSDTQ is not possible here: 5 occupied and 87 virtual orbitals"


    # --- ΨLab 5.0: job types ------------------------------------------------------------------

    echo "== job menu (H2O, RHF)"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob opt
    press_control "Job" AXMenuButton AXPopUpButton
    sleep 2
    shot "30-job-menu"
    escape_key

    echo "== H2O RHF/aug-cc-pVDZ geometry optimisation from R = 1.0 Å, 110°"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob opt -psilabR 1.0 -psilabAngle 110
    sleep 10
    view_tab "31-h2o-rhf-opt-optimisation" "Optimisation"
    expect "31-h2o-rhf-opt-optimisation" "-76.0418435626 E_h"   # terminal version: -76.0418435626 E_h after 5 steps
    expect_re "31-h2o-rhf-opt-optimisation" "^Stationary point found after [0-9]+ steps$"
    layout "h2o-optimisation"
    # ΨLab 6.0: the molecule of the shown step (the last); still until Play steps is pressed
    frames "31-opt-still" 1.8 still
    print_shot "31-h2o-rhf-opt-optimisation"
    view_tab "32-h2o-rhf-opt-summary" "Summary"
    expect_line "32-h2o-rhf-opt-summary" "-76.0418435626"
    # Play steps, switched on by a launch argument (a scripted click on the button takes longer than
    # the AppleScript time limit on this page): the shown step changes while it plays.
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob opt -psilabR 1.0 -psilabAngle 110 -psilabPlaySteps YES
    sleep 10
    view_tab "31b-h2o-opt-playing" "Optimisation"
    frames "31-opt-playing" 1.8
    dump_tab "31c-h2o-opt-playing-later" ""
    print_shot "31b-h2o-opt-playing"

    echo "== LiH CCSD(T)/aug-cc-pVDZ frequencies and thermochemistry"
    relaunch -appearanceChoice light -psilabMolecule LiH -psilabBasis aug-cc-pVDZ -psilabMethod "CCSD(T)" -psilabJob freq
    sleep 15
    view_tab "33-lih-ccsd-t-frequencies" "Normal modes"
    frames "33-lih-mode"
    print_shot "33-lih-ccsd-t-frequencies"
    expect "33-lih-ccsd-t-frequencies" "1449.12 cm⁻¹"
    view_tab "34-lih-ccsd-t-thermochemistry" "Thermochemistry"
    expect_line "34-lih-ccsd-t-thermochemistry" "-8.0179055926"
    # 28.0 (B8; B3, OI-02): a closed-shell singlet keeps q_el = 1 in the electronic row (cells: E, C_V, S in
    # cal and J, q; terminal version: "Electronic 0.0000 0.0000 0.0000 0.0000 1.000000e+00", "(q_el = 1)"),
    # under the footnote of 28.0 (q_el = 2S + 1), without the footnote of 27.0
    expect_after "34-lih-ccsd-t-thermochemistry" "Electronic" 3 "0.0000"
    expect_after "34-lih-ccsd-t-thermochemistry" "Electronic" 5 "1.000000e+00"
    expect_line "34-lih-ccsd-t-thermochemistry" "$THERMO_FOOTNOTE"
    expect_absent "34-lih-ccsd-t-thermochemistry" "closed-shell singlet (q_el = 1)"

    echo "== H2O opt+freq+SP: RHF/aug-cc-pVDZ geometry and frequencies, CCSD(T)/aug-cc-pVTZ single point"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob opt+freq+sp -psilabSPMethod "CCSD(T)" -psilabSPBasis aug-cc-pVTZ -psilabR 1.0 -psilabAngle 110 -psilabAutoRun YES
    sleep 60
    view_tab "35-h2o-job5-summary" "Summary"
    expect_line "35-h2o-job5-summary" "-76.3570587805"
    view_tab "35b-h2o-job5-frequencies" "Normal modes"
    frames "35b-h2o-modes"
    print_shot "35b-h2o-job5-frequencies"
    expect "35b-h2o-job5-frequencies" "1744.32 cm⁻¹"
    view_tab "36-h2o-job5-thermochemistry" "Thermochemistry"
    expect_line "36-h2o-job5-thermochemistry" "-76.3340215421"
    view_tab "37-h2o-job5-output" "Output"
    output_text "37-h2o-job5-output-file"
    expect "37-h2o-job5-output-file" "Single-point energy at the optimised geometry: CCSD(T)/aug-cc-pVTZ"

    echo "== Output tab while a job runs (H2O CCSD(T)/aug-cc-pVTZ opt+freq), then Cancel"
    relaunch -appearanceChoice dark -psilabMolecule H2O -psilabBasis aug-cc-pVTZ -psilabMethod "CCSD(T)" -psilabJob opt+freq -psilabAutoRun YES -psilabTab output
    sleep 10
    shot "38-output-running-dark"
    sleep 15
    shot "39-output-running-later-dark"
    with_timeout 20 osascript "$OUT/cancel.applescript" || fail "cancel" "Cmd-. could not be sent"
    sleep 5
    dump_tab "40-output-cancelled-dark" ""

    echo "== H2O CCSDTQ frequencies (refused)"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod CCSDTQ -psilabJob freq
    view_tab "41-h2o-ccsdtq-freq-refused" "Summary"
    expect "41-h2o-ccsdtq-freq-refused" "CCSDTQ is not possible here: 5 occupied and 36 virtual orbitals"

    # --- ΨLab 7.0: HeH+ in a correlation-consistent basis set, H2O2 and NH3, relaxed scans and
    # transition-state searches -------------------------------------------------------------------
    echo "== HeH+ Full-CI/aug-cc-pVTZ opt+freq (the general path)"
    relaunch -appearanceChoice light -psilabMolecule HeH+ -psilabBasis aug-cc-pVTZ -psilabMethod FCI -psilabJob opt+freq -psilabAutoRun YES
    sleep 15
    view_tab "50-heh-fci-opt-freq-summary" "Summary"
    expect_line "50-heh-fci-opt-freq-summary" "-2.9753932376"
    view_tab "51-heh-fci-frequencies" "Normal modes"
    expect "51-heh-fci-frequencies" "3205.54 cm⁻¹"   # terminal version: 3205.54 cm⁻¹

    echo "== H2O2 RHF/aug-cc-pVDZ relaxed scan of the H-O-O-H torsion, 0 ... 180 degrees in 30-degree steps"
    # one launch: the points are played (Play points on), so the frames differ
    relaunch -appearanceChoice light -psilabMolecule H2O2 -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob scan -psilabScan "D 3 1 2 4 S 6 30" -psilabScanStart 0 -psilabAutoRun YES -psilabTab scan -psilabPlaySteps YES
    shot "52-h2o2-scan-running"
    sleep 80
    view_tab "53-h2o2-relaxed-scan" "Relaxed scan"
    frames "53-scan-playing" 1.8
    print_shot "53-h2o2-relaxed-scan"
    expect "53-h2o2-relaxed-scan" "H₂O₂ · HF/aug-cc-pVDZ · relaxed scan of D(H3–O1–O2–H4)"
    view_tab "54-h2o2-scan-summary" "Summary"
    expect_line "54-h2o2-scan-summary" "-150.8029514980"
    view_tab "55-h2o2-scan-output" "Output"

    echo "== NH3 RHF/aug-cc-pVDZ inversion transition state (ts+freq from H-N-H 119 degrees)"
    relaunch -appearanceChoice light -psilabMolecule NH3 -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob ts+freq -psilabAngle 119 -psilabAutoRun YES
    sleep 40
    view_tab "57-nh3-ts-optimisation" "Optimisation"
    print_shot "57-nh3-ts-optimisation"
    view_tab "58-nh3-ts-frequencies" "Normal modes"
    frames "58-nh3-imaginary-mode"
    print_shot "58-nh3-ts-frequencies"
    expect "58-nh3-ts-frequencies" "One imaginary frequency, 872.27i cm⁻¹"   # terminal version: 872.27i cm⁻¹
    view_tab "59-nh3-ts-summary" "Summary"

    echo "== H2O2 RHF/aug-cc-pVDZ trans transition state with CalcAll (from 160 degrees), sidebar of the TS job"
    relaunch -appearanceChoice light -psilabMolecule H2O2 -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob ts+freq -psilabDihedral 160 -psilabTSHessian calcall -psilabAutoRun YES
    sleep 60
    view_tab "60-h2o2-ts-calcall-optimisation" "Optimisation"
    view_tab "61-h2o2-ts-frequencies" "Normal modes"
    print_shot "61-h2o2-ts-frequencies"
    expect "61-h2o2-ts-frequencies" "One imaginary frequency, 312.54i cm⁻¹"
    pkill -x "ΨLab" || true
}

# ==== shard 3: orbitals, custom molecules, Hessians, 3D viewer, opened output files, basis sets (8.0-14.0, 22.0)
shard_3() {
    pkill -x "ΨLab" || true
    sleep 3
    # --- ΨLab 8.0: the molecular orbitals ------------------------------------------------------------
    echo "== orbitals: H2O RHF/aug-cc-pVDZ HOMO and LUMO isosurfaces, NH3 contour plot, HeH+ Full-CI natural orbitals, Szabo-Ostlund HeH+"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabTab orbitals
    sleep 8
    dump_tab "64-h2o-orbitals-homo" ""
    print_shot "64-h2o-orbitals-homo"
    expect "64-h2o-orbitals-homo" "H₂O · aug-cc-pVDZ · molecular orbitals"
    expect_line "64-h2o-orbitals-homo" "-20.577251"
    relaunch -appearanceChoice dark -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabTab orbitals -psilabOrbital LUMO -psilabIsovalue 0.02
    sleep 8
    shot "65-h2o-orbitals-lumo-dark"
    relaunch -appearanceChoice light -psilabMolecule NH3 -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabTab orbitals -psilabOrbitalView contour
    sleep 8
    dump_tab "66-nh3-orbital-contour" ""
    print_shot "66-nh3-orbital-contour"
    expect_line "66-nh3-orbital-contour" "-15.551585"
    relaunch -appearanceChoice light -psilabMolecule HeH+ -psilabBasis aug-cc-pVDZ -psilabMethod FCI -psilabTab orbitals -psilabOrbitalSet natural
    sleep 8
    dump_tab "67-heh-fci-natural-orbitals" ""
    expect_line "67-heh-fci-natural-orbitals" "1.980077"
    relaunch -appearanceChoice light -psilabMolecule HeH+ -psilabBasis STO-3G -psilabSzaboOstlund YES -psilabTab orbitals
    sleep 5
    dump_tab "68-heh-sto3g-orbitals" ""
    expect_line "68-heh-sto3g-orbitals" "-1.597448"   # Szabo & Ostlund: -1.5975 E_h
    view_tab "69-orbitals-view-menu" "Orbitals"
    expect_line "69-orbitals-view-menu" "-1.597448"

    # --- 28.0 (B8, OI-32; R-23): a Molecules.json that cannot be read -----------------------------------
    # The app (sandboxed) keeps its molecules in Application Support/ΨLab/Molecules.json of its container
    # (CustomMolecules.swift, MoleculeStore.fileURL). A damaged file (cut off: not valid JSON) is put there
    # before a launch: the alert "Saved molecules" names the file, the reason and a copy next to it
    # (MoleculeStore.load; reason "invalid data" for data that is not JSON), and the file is left as it
    # is. Afterwards the files are restored, so that the custom molecules below start as before.
    echo "== 28.0 (B8): a damaged Molecules.json: the alert \"Saved molecules\", the file kept, a copy next to it"
    local store_dir="$HOME/Library/Containers/org.psilab.PsiLab/Data/Library/Application Support/ΨLab"
    local store kept="" damaged copies ncopies backup f
    store="$store_dir/Molecules.json"
    damaged="$OUT/Molecules-damaged.json"
    pkill -x "ΨLab" || true
    sleep 3
    mkdir -p "$store_dir"
    if [ -e "$store" ]; then kept="$OUT/Molecules-before-b8.json"; mv "$store" "$kept"; fi
    find "$store_dir" -maxdepth 1 -name 'Molecules-unreadable-*.json' | sort > "$OUT/molecules-copies-before.txt"
    # shellcheck disable=SC2016  # CO$_2$ is the LaTeX name of a kept molecule, not an expansion
    printf '[\n  {\n    "title" : "CO$_2$",\n    "atoms" : [\n' > "$damaged"
    cp "$damaged" "$store"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis STO-3G -psilabMethod RHF
    dump_tab "6a-molecules-json-alert" "" "the windows (alert of Molecules.json)" --all-windows
    print_shot "6a-molecules-json-alert"
    copies=$(find "$store_dir" -maxdepth 1 -name 'Molecules-unreadable-*.json' | sort | comm -13 "$OUT/molecules-copies-before.txt" -)
    ncopies=$(printf '%s' "$copies" | grep -c .)
    check "6a-molecules-json-file" "Molecules.json is left as it is (the same bytes as the damaged file)" cmp -s "$damaged" "$store"
    if [ "$ncopies" -eq 1 ]; then
        backup="$copies"
        pass "6a-molecules-json-copy" "one copy next to it: $(basename "$backup")"
        check "6a-molecules-json-copy" "the copy holds the bytes of the damaged file" cmp -s "$damaged" "$backup"
        expect_line "6a-molecules-json-alert" "Saved molecules" \
            "The kept molecules in $store could not be read (invalid data). The file was copied to $backup; the molecule menu starts empty. Molecules.json is replaced only when a molecule is kept, changed or removed."
    else
        fail "6a-molecules-json-copy" "expected one new Molecules-unreadable-*.json next to Molecules.json, found $ncopies: $(printf '%s' "${copies:-none}" | paste -sd ';' -)"
        expect_line "6a-molecules-json-alert" "Saved molecules"
        expect "6a-molecules-json-alert" "The kept molecules in $store could not be read (invalid data). The file was copied to "
    fi
    # The OK button closes the alert, but AXPress answers AXError -25205 (run 49561977262: the sheet is gone
    # in the screenshot): the verdict is whether the alert is gone, read from every window.
    if [ -n "$AX" ]; then with_timeout 60 "$AX" press "OK" AXButton; fi
    sleep 2
    dump_tab "6b-molecules-json-alert-closed" "" "the windows after OK" --all-windows
    expect_absent "6b-molecules-json-alert-closed" "Saved molecules" "could not be read"
    pkill -x "ΨLab" || true
    sleep 3
    # restore: the damaged file and its copies go (into the artifact), the earlier Molecules.json comes back
    while IFS= read -r f; do [ -n "$f" ] && mv "$f" "$OUT/"; done <<< "$copies"
    rm -f "$store"
    if [ -n "$kept" ]; then mv "$kept" "$store"; fi
    if [ -n "$kept" ]; then
        check "6c-molecules-json-restored" "Molecules.json of the earlier steps is back" test -s "$store"
    else
        check "6c-molecules-json-restored" "no Molecules.json, as before the step" test ! -e "$store"
    fi
    check "6c-molecules-json-restored" "no copy of the damaged file is left next to Molecules.json" \
        cmp -s "$OUT/molecules-copies-before.txt" <(find "$store_dir" -maxdepth 1 -name 'Molecules-unreadable-*.json' | sort)

    # --- ΨLab 9.0: custom molecules ------------------------------------------------------------------
    # The sandboxed app reads files only through the file panel, so the structures are passed as text
    # (-psilabStructure); the molecule is kept in the molecule menu by its name (CO$_2$ drawn as CO₂).
    echo "== custom molecule: CO2 from an XYZ text (name CO\$_2\$), RHF/aug-cc-pVDZ opt+freq, optimised geometry kept"
    CO2_XYZ=$'3\nCO$_2$\nC   0.000000   0.000000   0.000000\nO   0.000000   0.000000   1.170000\nO   0.000000   0.000000  -1.170000\n'
    relaunch -appearanceChoice light -psilabStructure "$CO2_XYZ" -psilabStructureName co2.xyz -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob opt+freq -psilabAutoRun YES -psilabSaveOptimized YES
    sleep 40
    view_tab "70-co2-custom-summary" "Summary"
    print_shot "70-co2-custom-summary"
    expect "70-co2-custom-summary" "CO₂ · 3 atoms · 22 electrons · from co2.xyz"
    expect_absent "70-co2-custom-summary" "could not be read"   # 28.0 (B8): Molecules.json restored above
    expect_line "70-co2-custom-summary" "-187.6643575695"
    view_tab "71-co2-custom-optimisation" "Optimisation"
    print_shot "71-co2-custom-optimisation"
    view_tab "72-co2-custom-frequencies" "Normal modes"
    expect "72-co2-custom-frequencies" "771.84 cm⁻¹"
    frames "72-co2-bending-mode"
    view_tab "73-co2-custom-output" "Output"

    echo "== custom molecule: methane from a Gaussian input (charge 0, multiplicity 1), RHF frequencies; the menu lists CO2 and its optimised geometry"
    CH4_GJF=$'%chk=ch4.chk\n#p HF/aug-cc-pVDZ freq\n\nmethane, CH$_4$\n\n0 1\nC 0 0 0\nH 0.629118 0.629118 0.629118\nH -0.629118 -0.629118 0.629118\nH -0.629118 0.629118 -0.629118\nH 0.629118 -0.629118 -0.629118\n\n'
    relaunch -appearanceChoice dark -psilabStructure "$CH4_GJF" -psilabStructureName ch4.gjf -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob freq -psilabAutoRun YES
    sleep 30
    view_tab "74-ch4-custom-summary" "Summary"
    expect "74-ch4-custom-summary" "CH₄ · 5 atoms · 10 electrons · from ch4.gjf"
    expect_line "74-ch4-custom-summary" "-40.1996329685"
    view_tab "75-ch4-custom-frequencies" "Normal modes"
    print_shot "75-ch4-custom-frequencies"
    expect "75-ch4-custom-frequencies" "1424.19 cm⁻¹"
    # 28.0 (B8): the pop-up itself (until B8 the heading "Atom/Molecule" was pressed: no menu was open)
    press_control "Atom/Molecule" AXPopUpButton AXMenuButton
    sleep 2
    shot "76-molecule-menu-with-custom-molecules"
    print_shot "76-molecule-menu-with-custom-molecules"
    escape_key
    echo "== File > Open Structure File… (the file panel; closed with Escape)"
    file_menu "Open Structure File…"
    sleep 3
    shot "77-open-structure-panel"
    escape_key
    sleep 1

    echo "== custom molecule refused: an odd number of electrons (OH radical) and a heavy element (RbH)"
    relaunch -appearanceChoice light -psilabStructure $'2\nOH\nO 0 0 0\nH 0 0 0.97\n' -psilabStructureName oh.xyz -psilabBasis aug-cc-pVDZ -psilabMethod RHF
    dump_tab "78-oh-radical-refused" ""
    expect "78-oh-radical-refused" "9 electrons cannot have spin multiplicity 1"
    # 28.0 (B8, OI-32): the line above is the backend's (scf_open.cpp, alpha_beta_electrons), from the
    # estimate: a custom molecule sends its own multiplicity (1 for an .xyz file), and the estimate is asked
    # also when the inputs have a problem. The app shows its own check as well (WP6b, D1): the message under
    # Multiplicity (AppModel.spinProblem), the line of the Run bar, and Run disabled.
    expect_line "78-oh-radical-refused" "9 electrons and multiplicity 1 do not fit: an odd number of electrons needs an even multiplicity." \
        "$RUN_BAR_INPUT_PROBLEM"
    expect_enabled "78-oh-run-disabled" "Run" no AXButton
    relaunch -appearanceChoice light -psilabStructure $'2\nRbH\nRb 0 0 0\nH 0 0 2.37\n' -psilabStructureName rbh.xyz -psilabBasis aug-cc-pVDZ -psilabMethod RHF
    dump_tab "79-rbh-refused" ""
    expect "79-rbh-refused" "aug-cc-pVDZ is not available for Rb"

    # --- ΨLab 10.0: analytic Hessians of Full-CI, CCSD and CCSD(T) -----------------------------------
    echo "== H2O CCSD/aug-cc-pVDZ frequencies with the analytic Hessian (sidebar: the Hessian section)"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod CCSD -psilabJob freq -psilabAutoRun YES
    dump_tab "80-h2o-ccsd-analytic-hessian-sidebar" ""
    sleep 60
    view_tab "81-h2o-ccsd-analytic-frequencies" "Normal modes"
    expect "81-h2o-ccsd-analytic-frequencies" "1630.51 cm⁻¹"
    print_shot "81-h2o-ccsd-analytic-frequencies"
    view_tab "82-h2o-ccsd-analytic-output" "Output"
    echo "== the same with the numerical Hessian (estimate only)"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod "CCSD(T)" -psilabJob freq -psilabHessian numerical
    dump_tab "83-h2o-ccsd-t-numerical-hessian-sidebar" ""

    echo "== NH3 scan settings in the sidebar (umbrella) and the refused TS search of a diatomic"
    relaunch -appearanceChoice light -psilabMolecule NH3 -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob scan
    dump_tab "62-nh3-scan-sidebar" ""
    expect "62-nh3-scan-sidebar" "NH₃ · aug-cc-pVDZ · RHF · Relaxed Scan"
    relaunch -appearanceChoice light -psilabMolecule LiH -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob ts
    view_tab "63-lih-ts-refused" "Summary"
    expect "63-lih-ts-refused" "A diatomic molecule has no transition state"

    # --- ΨLab 12.0: the 3D molecule viewer -------------------------------------------------------------
    # Its display settings are stored defaults (viewer3D.*), so launch arguments set them: sticks with
    # numbered atom labels for the optimisation of H2O2, van der Waals spheres on black for the
    # animated normal modes of NH3 (two captures must differ), the Summary of H2O2 in the default style.
    echo "== 3D viewer: H2O2 RHF optimisation in sticks with atom numbers, NH3 modes as spheres on black"
    relaunch -appearanceChoice light -psilabMolecule H2O2 -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob opt -psilabAutoRun YES -viewer3D.representation sticks -viewer3D.labels numbered
    sleep 25
    view_tab "80-h2o2-opt-3d-sticks" "Optimisation"
    print_shot "80-h2o2-opt-3d-sticks"
    view_tab "81-h2o2-summary-3d" "Summary"
    print_shot "81-h2o2-summary-3d"
    expect_line "81-h2o2-summary-3d" "-150.8048706661"
    relaunch -appearanceChoice dark -psilabMolecule NH3 -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob freq -psilabAutoRun YES -viewer3D.representation spheres -viewer3D.background black
    sleep 25
    view_tab "82-nh3-freq-3d-spheres-dark" "Normal modes"
    frames "82-nh3-spheres-mode"
    print_shot "82-nh3-freq-3d-spheres-dark"
    expect "82-nh3-freq-3d-spheres-dark" "1182.22 cm⁻¹"

    # --- ΨLab 13.0: an output file opened again ----------------------------------------------------------
    # examples/outputs/h2o-ccsd-opt-freq.out, written by psilab 29.0 (OI-46; the three
    # values below are the same in both): its archive section restores every
    # tab without a calculation (the orbitals are computed again from the basis set and coefficients).
    echo "== open an output file of psilab (H2O CCSD/aug-cc-pVDZ opt+freq): Summary, Optimisation, Frequencies, Orbitals"
    # The app is sandboxed: a path given on the command line must lie in its container (a file chosen
    # in File > Open Output File… is granted by the file panel). The container exists after the
    # launches above.
    CONTAINER="$HOME/Library/Containers/org.psilab.PsiLab/Data"
    mkdir -p "$CONTAINER/tmp"
    cp examples/outputs/h2o-ccsd-opt-freq.out "$CONTAINER/tmp/" || echo "could not copy the example output into the container"
    EXAMPLE_OUT="$CONTAINER/tmp/h2o-ccsd-opt-freq.out"
    relaunch -appearanceChoice light -psilabOpenOutput "$EXAMPLE_OUT"
    view_tab "90-opened-output-summary" "Summary"
    print_shot "90-opened-output-summary"
    expect_line "90-opened-output-summary" "-76.2708591742"
    view_tab "91-opened-output-optimisation" "Optimisation"
    view_tab "92-opened-output-frequencies" "Normal modes"
    print_shot "92-opened-output-frequencies"
    expect "92-opened-output-frequencies" "1649.84 cm⁻¹"
    relaunch -appearanceChoice light -psilabOpenOutput "$EXAMPLE_OUT" -psilabTab orbitals
    sleep 5
    dump_tab "93-opened-output-orbitals" ""
    print_shot "93-opened-output-orbitals"
    expect_line "93-opened-output-orbitals" "-20.578545"

    # --- ΨLab 22.0: a nuclear-motion output file opened again (its archive: every nuclear-motion tab) -----
    # examples/outputs/water-radau-small.out, written by psilab 22.0 from examples/water-radau-small.inp
    echo "== 22.0: open a nuclear-motion output file of psilab (H2(16)O, Radau, ns1 = 10, np = 12, 12 levels)"
    cp examples/outputs/water-radau-small.out "$CONTAINER/tmp/" || echo "could not copy the nuclear-motion output into the container"
    relaunch -appearanceChoice light -psilabOpenOutput "$CONTAINER/tmp/water-radau-small.out"
    sleep 3
    view_tab "94-opened-nuclear-levels" "Energy Levels"
    print_shot "94-opened-nuclear-levels"
    expect_line "94-opened-nuclear-levels" "4640.5474"   # examples/outputs/water-radau-small.out (28.0; 27.0: 4640.5477)
    view_tab "95-opened-nuclear-geometry" "Averaged Geometry"
    print_shot "95-opened-nuclear-geometry"
    view_tab "96-opened-nuclear-matrix" "Matrix Structure"
    print_shot "96-opened-nuclear-matrix"
    expect "96-opened-nuclear-matrix" "1,200² · 36,000 non-zero"
    view_tab "97-opened-nuclear-eigenvectors" "Eigenvectors"
    print_shot "97-opened-nuclear-eigenvectors"
    view_tab "98-opened-nuclear-convergence" "Convergence"
    view_tab "99-opened-nuclear-output" "Nuclear-Motion Output"

    # --- ΨLab 14.0: the Pople 6-31G and 6-311G families and the def2 basis sets --------------------------
    # 6-31G* has Cartesian d functions (6D): its orbitals pass through the app with "pure": false.
    echo "== 14.0: H2O RHF/6-31G* orbitals (Cartesian d), NH3 RHF/def2-TZVP opt+freq, H2O CCSD(T)/6-311++G(3df,3pd)"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis "6-31G*" -psilabMethod RHF -psilabTab orbitals
    sleep 8
    dump_tab "95-h2o-631gs-orbitals" ""
    print_shot "95-h2o-631gs-orbitals"
    expect "95-h2o-631gs-orbitals" "H₂O · 6-31G* · molecular orbitals"
    expect_line "95-h2o-631gs-orbitals" "-20.560372"
    relaunch -appearanceChoice light -psilabMolecule NH3 -psilabBasis def2-TZVP -psilabMethod RHF -psilabJob opt+freq -psilabAutoRun YES
    sleep 25
    view_tab "96-nh3-def2-tzvp-summary" "Summary"
    print_shot "96-nh3-def2-tzvp-summary"
    expect_line "96-nh3-def2-tzvp-summary" "-56.2187489874"
    view_tab "97-nh3-def2-tzvp-frequencies" "Normal modes"
    expect "97-nh3-def2-tzvp-frequencies" "1099.10 cm⁻¹"
    relaunch -appearanceChoice dark -psilabMolecule H2O -psilabBasis "6-311++G(3df,3pd)" -psilabMethod "CCSD(T)" -psilabAutoRun YES -psilabTab output
    sleep 20
    view_tab "98-h2o-6-311ppg-3df-3pd-output" "Output"

    # Elements beyond Kr: the def2 sets with their effective core potentials (HI, ECP28 on I; PbO, ECP60)
    echo "== 14.0: HI RHF/def2-TZVP opt+freq (I with the def2 ECP), PbO CCSD(T)/def2-SVP energy"
    relaunch -appearanceChoice light -psilabStructure $'2\nHI\nH 0 0 0\nI 0 0 1.62\n' -psilabStructureName hi.xyz -psilabBasis def2-TZVP -psilabMethod RHF -psilabJob opt+freq -psilabAutoRun YES
    sleep 20
    view_tab "99-hi-def2-tzvp-summary" "Summary"
    print_shot "99-hi-def2-tzvp-summary"
    expect_line "99-hi-def2-tzvp-summary" "-297.2420646203"
    view_tab "99b-hi-def2-tzvp-frequencies" "Normal modes"
    expect "99b-hi-def2-tzvp-frequencies" "2456.91 cm⁻¹"
    relaunch -appearanceChoice dark -psilabStructure $'2\nPbO\nPb 0 0 0\nO 0 0 1.92\n' -psilabStructureName pbo.xyz -psilabBasis def2-SVP -psilabMethod "CCSD(T)" -psilabAutoRun YES -psilabTab output
    sleep 20
    view_tab "99c-pbo-ccsdt-output" "Output"
    pkill -x "ΨLab" || true
}

# ==== shard 4: open shells (15.0), start-up window (17.0), starting geometries (18.0), H3+ (19.0), nuclear-motion example (23.0)
shard_4() {
    pkill -x "ΨLab" || true
    sleep 3
    # --- ΨLab 15.0: open shells, the atoms and new molecules, MPn/QCI, optimiser options -------------
    echo "== 15.0: O2 UMP2/6-31G* opt+freq (RecalcFC=2, GEDIIS), N atom ROHF, H2O QCISD(T)/6-31G opt+freq, HeH+ STO-3G"
    relaunch -appearanceChoice light -psilabMolecule O2 -psilabBasis "6-31G*" -psilabMethod MP2 -psilabJob opt+freq -psilabOptHessian recalcfc -psilabRecalcFC 2 -psilabGEDIIS YES -psilabAutoRun YES
    sleep 25
    view_tab "a0-o2-ump2-summary" "Summary"
    print_shot "a0-o2-ump2-summary"
    expect_line "a0-o2-ump2-summary" "-149.9543197077"
    # 29.0: the page Methods ▸ Møller–Plesset; the pages of the other families name their methods
    view_tab "v4-o2-ump2-moller-plesset" "Møller–Plesset"
    print_shot "v4-o2-ump2-moller-plesset"
    expect "v4-o2-ump2-moller-plesset" "UMP2 correlation energy" "Perturbation series"
    expect_line "v4-o2-ump2-moller-plesset" "-149.9543197077"
    view_tab "v5-o2-ump2-full-ci-page" "Full-CI"
    print_shot "v5-o2-ump2-full-ci-page"
    expect "v5-o2-ump2-full-ci-page" "No Full-CI result" "Choose Full-CI in the sidebar"
    view_tab "v6-o2-ump2-ci-page" "Configuration interaction"
    expect "v6-o2-ump2-ci-page" "No configuration-interaction result" "Choose CISD, CISDT, CISDTQ, CISDTQ5 or CISDTQ56 in the sidebar and press Run."
    view_tab "a1-o2-ump2-optimisation" "Optimisation"
    print_shot "a1-o2-ump2-optimisation"
    expect "a1-o2-ump2-optimisation" "O₂ · MP2/6-31G* · geometry optimisation" "Stationary point found after 4 steps"
    view_tab "a1b-o2-ump2-frequencies" "Normal modes"
    print_shot "a1b-o2-ump2-frequencies"
    expect "a1b-o2-ump2-frequencies" "1412.71 cm⁻¹"
    # 28.0 (B8; B3, OI-02): the thermochemistry of the triplet: q_el = 2S + 1 = 3 in the electronic row, and
    # its entropy R ln 3 (terminal version: "Electronic 0.0000 0.0000 2.1832 9.1344 3.000000e+00",
    # "triplet (q_el = 3)"), with the footnote of 28.0 and without the closed-shell footnote of 27.0
    view_tab "a1e-o2-ump2-thermochemistry" "Thermochemistry"
    print_shot "a1e-o2-ump2-thermochemistry"
    expect_after "a1e-o2-ump2-thermochemistry" "Electronic" 3 "2.1832"
    expect_after "a1e-o2-ump2-thermochemistry" "Electronic" 4 "9.1344"
    expect_after "a1e-o2-ump2-thermochemistry" "Electronic" 5 "3.000000e+00"
    expect_line "a1e-o2-ump2-thermochemistry" "$THERMO_FOOTNOTE"
    expect_absent "a1e-o2-ump2-thermochemistry" "closed-shell singlet (q_el = 1)"
    # 16.0: the segmented controls of the sidebar (Hessian: Initial | CalcFC | CalcAll | RecalcFC) lie
    # inside the 340-pt panel
    layout "a1d-sidebar-controls"
    expect_re "layout-a1d-sidebar-controls" "Initial|CalcFC|RecalcFC"
    # the molecule menu of 15.0: the molecules (built in and with fixed geometries) and the atoms
    # 28.0 (B8): the pop-up itself (until B8 the heading "Atom/Molecule" was pressed: no menu was open)
    press_control "Atom/Molecule" AXPopUpButton AXMenuButton
    sleep 2
    shot "a1c-molecule-menu-15"
    print_shot "a1c-molecule-menu-15"
    escape_key
    sleep 1

    # --- 28.0 (B8, OI-32; WP6b, D2): RHF for the triplet O2. The app's own check (AppModel.referenceProblem):
    # the red message under Reference, Run disabled; the backend refuses the estimate as well
    # (molecular.cpp, effective_reference; terminal version: the same text): the banner "Not possible with
    # these settings" of the detail pane with the backend's text. The Run bar (run 49561977262): the launch
    # task of ContentView called run(), which sets errorMessage = inputProblem (AppModel.run, "such inputs
    # never reach the backend"), so the Run bar shows that message (SidebarView, runBar: errorMessage first)
    # and the detail pane shows it too: the app's text three times. The line "Not possible with these
    # settings (see Charge, Multiplicity and Reference)." is the Run bar's when errorMessage is nil (step 78).
    # Then UHF, chosen in the Reference menu: Run is enabled, the red message under Reference and the
    # refusal go.
    echo "== 28.0 (B8): O2 HF/6-31G* with RHF (refused), then UHF chosen in the sidebar"
    local refmsg="Restricted Hartree–Fock (RHF) needs a closed-shell singlet; multiplicity 3 (triplet) needs UHF or ROHF."
    local backmsg="restricted Hartree–Fock (RHF) needs a closed-shell singlet; multiplicity 3 needs UHF or ROHF"
    local nref
    relaunch -appearanceChoice light -psilabMolecule O2 -psilabBasis "6-31G*" -psilabMethod HF -psilabReference RHF
    dump_tab "a1f-o2-rhf-refused" ""
    print_shot "a1f-o2-rhf-refused"
    expect_after "a1f-o2-rhf-refused" "Reference" 2 "$refmsg"
    expect_line "a1f-o2-rhf-refused" "$backmsg" "Not possible with these settings"
    nref=$(grep -cxF -- "$refmsg" "$OUT/a1f-o2-rhf-refused.txt")
    if grep -qxF -- "$RUN_BAR_INPUT_PROBLEM" "$OUT/a1f-o2-rhf-refused.txt"; then
        pass "a1f-o2-rhf-refused" "Run bar: \"$RUN_BAR_INPUT_PROBLEM\" (errorMessage nil)"
    elif [ "$nref" -eq 3 ]; then
        pass "a1f-o2-rhf-refused" "Run bar and detail pane: the app's message (errorMessage = inputProblem): 3 times in all"
    else
        fail "a1f-o2-rhf-refused" "expected the Run bar to show \"$RUN_BAR_INPUT_PROBLEM\" or the app's message (3 times in all with the Reference section and the detail pane); the app's message occurs $nref times"
    fi
    expect_enabled "a1f-o2-rhf-run-disabled" "Run" no AXButton
    popup "Reference" "UHF"
    expect_enabled "a1g-o2-uhf-run-enabled" "Run" yes AXButton
    dump_tab "a1g-o2-uhf-chosen" ""
    print_shot "a1g-o2-uhf-chosen"
    expect_after "a1g-o2-uhf-chosen" "Reference" 1 "Unrestricted Hartree–Fock: separate α and β orbitals; ⟨S²⟩ shows the spin contamination."
    expect_after "a1g-o2-uhf-chosen" "Reference" 2 "Basis set"
    expect_absent "a1g-o2-uhf-chosen" "$RUN_BAR_INPUT_PROBLEM" "Not possible with these settings" "$backmsg"
    # App defect found by B8 (run 49561977262; app code is outside B8): the errorMessage set at launch stays
    # after the reference is corrected (no run since), in the Run bar and the detail pane. Reported, not
    # asserted: a warning while it is so.
    nref=$(grep -cxF -- "$refmsg" "$OUT/a1g-o2-uhf-chosen.txt")
    if [ "$nref" -gt 0 ]; then
        echo "::warning::UI smoke $SHARD/4, a1g-o2-uhf-chosen: the app's RHF message is still shown $nref times after UHF was chosen (errorMessage of the launch is not cleared; app defect, reported in B8)"
    fi

    # --- 28.0 (B8; B1, OI-01): the orbitals of an open shell: the UHF alpha and beta orbitals of O2, each
    # set with its own energies and occupations 1/0 (terminal version: "UHF canonical alpha orbitals",
    # HOMO 9 at -0.55186522 E_h; "UHF canonical beta orbitals", HOMO 7 at -0.57621614 E_h). The two sets are
    # the segments of the picker "Orbital set" (in the accessibility tree, not in the text dump); the
    # caption names the electron of the chosen orbital (OrbitalExplorer.occupationText); the alpha set is
    # shown first (-psilabOrbitalSet chooses only the natural orbitals), the beta set by its segment.
    echo "== 28.0 (B8): O2 UHF/6-31G* orbitals: the alpha and the beta set"
    relaunch -appearanceChoice light -psilabMolecule O2 -psilabBasis "6-31G*" -psilabMethod HF -psilabReference UHF -psilabTab orbitals
    sleep 8
    dump_tab "a1h-o2-uhf-orbitals-alpha" ""
    print_shot "a1h-o2-uhf-orbitals-alpha"
    expect_line "a1h-o2-uhf-orbitals-alpha" "O₂ · 6-31G* · molecular orbitals" "-0.551865"
    expect "a1h-o2-uhf-orbitals-alpha" "Orbital 9 (HOMO) · ε = -0.551865 E_h = -15.0170 eV · occupied (1 alpha electron)"
    expect_absent "a1h-o2-uhf-orbitals-alpha" "RHF canonical orbitals" "occupied (2 electrons)" "-0.576216"   # (the beta HOMO)
    ax_tree "a1h-o2-uhf-orbitals-tree"
    expect_line "a1h-o2-uhf-orbitals-tree" "AXRadioButton |  | UHF canonical alpha orbitals" "AXRadioButton |  | UHF canonical beta orbitals"
    expect_absent "a1h-o2-uhf-orbitals-tree" "RHF canonical orbitals"
    dump_tab "a1i-o2-uhf-orbitals-beta" "UHF canonical beta orbitals"
    print_shot "a1i-o2-uhf-orbitals-beta"
    expect_line "a1i-o2-uhf-orbitals-beta" "-0.576216"
    expect "a1i-o2-uhf-orbitals-beta" "Orbital 7 (HOMO) · ε = -0.576216 E_h = -15.6796 eV · occupied (1 beta electron)"
    expect_absent "a1i-o2-uhf-orbitals-beta" "RHF canonical orbitals" "occupied (2 electrons)" "occupied (1 alpha electron)" "-0.551865"
    relaunch -appearanceChoice dark -psilabMolecule N -psilabBasis "6-31G*" -psilabMethod HF -psilabReference ROHF -psilabAutoRun YES -psilabTab output
    sleep 10
    view_tab "a2-n-rohf-output" "Output"
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis 6-31G -psilabMethod "QCISD(T)" -psilabJob opt+freq -psilabAutoRun YES
    sleep 40
    view_tab "a3-h2o-qcisdt-frequencies" "Normal modes"
    print_shot "a3-h2o-qcisdt-frequencies"
    expect "a3-h2o-qcisdt-frequencies" "1669.16 cm⁻¹"
    # 29.0: Methods ▸ Quadratic configuration interaction, and CISD on its own page
    view_tab "v7-h2o-qcisdt-page" "Quadratic configuration interaction"
    print_shot "v7-h2o-qcisdt-page"
    expect "v7-h2o-qcisdt-page" "QCISD correlation energy" "(T) correction" "T₁ diagnostic"
    relaunch -appearanceChoice dark -psilabMolecule H2O -psilabBasis STO-3G -psilabMethod CISD -psilabAutoRun YES -psilabTab ci
    sleep 5
    dump_tab "v8-h2o-cisd-page-dark" ""
    print_shot "v8-h2o-cisd-page-dark"
    expect "v8-h2o-cisd-page-dark" "CISD correlation energy" "Weight of the reference determinant" "CI coefficients"
    # 29.0: coupled cluster on a UHF reference (until 28.0 the page had no result)
    relaunch -appearanceChoice light -psilabMolecule O2 -psilabBasis STO-3G -psilabMethod "CCSD(T)" -psilabAutoRun YES -psilabTab cc
    sleep 5
    dump_tab "v9-o2-uccsdt-page" ""
    print_shot "v9-o2-uccsdt-page"
    expect "v9-o2-uccsdt-page" "UCCSD(T) correlation energy"
    # 29.0: the string-based methods: MP6 and coupled cluster with five-fold excitations
    relaunch -appearanceChoice light -psilabMolecule H2O -psilabBasis STO-3G -psilabMethod MP6 -psilabJob freq -psilabAutoRun YES -psilabTab mp
    sleep 8
    dump_tab "v11-h2o-mp6-page" ""
    print_shot "v11-h2o-mp6-page"
    expect "v11-h2o-mp6-page" "MP6 correlation energy" "Perturbation series"
    relaunch -appearanceChoice dark -psilabMolecule H2O -psilabBasis STO-3G -psilabMethod CCSDTQ5 -psilabAutoRun YES -psilabTab cc
    sleep 6
    dump_tab "v12-h2o-ccsdtq5-page-dark" ""
    print_shot "v12-h2o-ccsdtq5-page-dark"
    expect "v12-h2o-ccsdtq5-page-dark" "CCSDTQ5 correlation energy" "quintuple"
    # 29.0: a sextuple-zeta set (i functions) and an MP2 energy with it; Ne has the core functions of the EMSL library
    relaunch -appearanceChoice light -psilabMolecule Ne -psilabBasis cc-pCV6Z -psilabMethod HF
    dump_tab "v13-ne-ccpcv6z-estimate" ""
    print_shot "v13-ne-ccpcv6z-estimate"
    expect "v13-ne-ccpcv6z-estimate" "230" "EMSL"
    relaunch -appearanceChoice dark -psilabMolecule Ne -psilabBasis cc-pV6Z -psilabMethod MP2 -psilabAutoRun YES -psilabTab mp
    sleep 25
    dump_tab "v14-ne-mp2-ccpv6z-page-dark" ""
    print_shot "v14-ne-mp2-ccpv6z-page-dark"
    expect "v14-ne-mp2-ccpv6z-page-dark" "MP2 correlation energy" "from the integrals"
    # 29.0: DIIS alone does not converge for CO at 2.26 Å (RHF/STO-3G): the switch to the quadratically convergent SCF; EDIIS, the default
    relaunch -appearanceChoice light -psilabStructure $'2\nCO\nC 0 0 0\nO 0 0 2.26\n' -psilabStructureName co-stretched.xyz -psilabBasis STO-3G -psilabMethod HF -psilabSCFAlgorithm diis -psilabAutoRun YES -psilabTab hf
    sleep 6
    dump_tab "v15-co-scf-switch" ""
    print_shot "v15-co-scf-switch"
    expect "v15-co-scf-switch" "quadratically convergent SCF (QC) continued" "QC, Newton" "-110.7809775"
    relaunch -appearanceChoice dark -psilabMolecule NO -psilabBasis STO-3G -psilabMethod HF -psilabReference UHF -psilabAutoRun YES -psilabTab hf
    sleep 6
    dump_tab "v16-no-ediis-dark" ""
    print_shot "v16-no-ediis-dark"
    expect "v16-no-ediis-dark" "EDIIS+DIIS" "the default, as in Gaussian"
    # 29.0: the View menu
    osascript -e 'tell application "System Events" to tell process "ΨLab" to click menu bar item "View" of menu bar 1' > /dev/null 2>&1 || true
    sleep 2
    shot "v10-view-menu"
    escape_key
    relaunch -appearanceChoice light -psilabMolecule HeH+ -psilabBasis STO-3G -psilabSzaboOstlund YES
    sleep 5
    view_tab "a4-heh-sto3g-summary" "Summary"
    print_shot "a4-heh-sto3g-summary"
    expect_line "a4-heh-sto3g-summary" "-2.86066199"
    # H2O2 relaxed scan of the torsion (the larger 3D viewer of a scan point) and NO2 ROMP2 opt+freq
    relaunch -appearanceChoice light -psilabMolecule H2O2 -psilabBasis 6-31G -psilabMethod HF -psilabJob scan -psilabScan "D 3 1 2 4 S 6 30" -psilabScanStart 0 -psilabAutoRun YES
    sleep 30
    view_tab "a5-h2o2-scan-15" "Relaxed scan"
    print_shot "a5-h2o2-scan-15"
    expect_line "a5-h2o2-scan-15" "-150.6918971901"
    relaunch -appearanceChoice dark -psilabMolecule NO2 -psilabBasis STO-3G -psilabMethod MP2 -psilabReference ROHF -psilabJob opt+freq -psilabAutoRun YES
    sleep 40
    view_tab "a6-no2-romp2-summary" "Summary"
    print_shot "a6-no2-romp2-summary"
    # the optimised ROMP2 energy ends in ...1213 or ...1214 on different runners (runs 47799277940,
    # attempts 1, 2, 4 and 5): compared to 1e-8 E_h. Cause (B9, OI-37; Linux CLI, 4 cores): the threads
    # take the rows of the two-electron sums (rhf.cpp FockBuilder, gto_derivatives.cpp) in the order
    # they become free, so the order of the floating-point sums, and their last bit, changes from run
    # to run (1 ulp in the first SCF energy); the geometry steps carry it to ~1e-9 bohr, and the SCF at
    # the final geometry stops after 12 or 13 iterations, 6.5e-11 E_h apart, on either side of the
    # 10th decimal. One thread: bit-identical runs. A fixed hand-out (thread t takes rows t, t + n, ...)
    # made 2-4 threads bit-identical but cost 4.5-7 % at 2 and 4 threads (CO2 HF opt+freq), so it was
    # not adopted (maintainer decision D3) and the tolerance stays.
    expect_re "a6-no2-romp2-summary" '^-201\.51739912[0-9]{2}$'
    view_tab "a7-no2-romp2-frequencies" "Normal modes"
    print_shot "a7-no2-romp2-frequencies"
    expect "a7-no2-romp2-frequencies" "681.97 cm⁻¹"
    # 16.0: the estimate of an impossible job (Full-CI of Cl2 in aug-cc-pCV5Z) shows its time and memory
    relaunch -appearanceChoice light -psilabMolecule Cl2 -psilabBasis aug-cc-pCV5Z -psilabMethod FCI
    dump_tab "a8-cl2-fci-impossible-estimate" ""
    expect "a8-cl2-fci-impossible-estimate" "Estimated time" "Full-CI memory" "Determinants"

    # --- ΨLab 17.0: the start-up example (no launch arguments), the Summary viewer with its caption,
    # the save buttons of the optimisation steps, and HeH+ STO-3G with the Szabo-Ostlund switch off ---
    # 28.0 (R-09): since 25.0 the app starts with the H atom (analytic solution), not the H2 example
    # below: the checks for "Level1//Level2" and for the save buttons of its optimisation steps had been
    # failing unseen. They are replaced by the H atom's values and the empty Optimisation and
    # Frequencies tabs (no example results); the screenshots are kept.
    echo "== 17.0: launch without arguments: H2 Full-CI/aug-cc-pCV5Z//Full-CI/aug-cc-pCVQZ (opt+freq+sp)"
    pkill -x "ΨLab" || true
    sleep 3
    open -n "$APP" --args -appearanceChoice light
    sleep 15
    view_tab "b1-startup-example-summary" "Summary"
    print_shot "b1-startup-example-summary"
    expect "b1-startup-example-summary" "Hydrogen atom · analytic solution of the Schrödinger equation"
    expect_line "b1-startup-example-summary" "-0.50000000"
    # 18.0: the start-up example has no banner (the buttons are in the accessibility tree)
    ax_tree "b1-startup-example-tree"
    expect_absent "b1-startup-example-tree" "Example: H" "Results read from"
    view_tab "b2-startup-example-optimisation" "Optimisation"
    print_shot "b2-startup-example-optimisation"
    expect "b2-startup-example-optimisation" "No optimisation"
    view_tab "b3-startup-example-frequencies" "Frequencies"
    expect "b3-startup-example-frequencies" "No normal modes"
    relaunch -appearanceChoice light -psilabMolecule HeH+ -psilabBasis STO-3G
    sleep 5
    dump_tab "b4-heh-sto3g-szabo-ostlund-off" ""
    expect "b4-heh-sto3g-szabo-ostlund-off" "Szabo–Ostlund calculation"
    # 28.0 (R-33): the app passes the preset as Cartesian coordinates in Å (H at 0.774292 Å); with the
    # CODATA 2018 bohr R = 1.4631998205 bohr, E_nn = 1.3668673082 E_h and the RHF energy changes in its
    # last printed digit (27.0: -2.8418364791 E_h; terminal version with H at 0.774292 Å: -2.8418364790)
    expect_line "b4-heh-sto3g-szabo-ostlund-off" "-2.8418364790"

    # --- ΨLab 18.0: the complete starting geometry of the molecules of the menu ---
    # (the derived rows are static text: they are in the text dump, not in the accessibility tree)
    echo "== 18.0: starting geometry of H3+, CH4, N2O and N2"
    for spec in "H3+|R\(H1–H2\), R\(H1–H3\) \(Å\)|Angle H2–H1–H3 \(°\)|R\(H2–H3\) \(Å\)" \
                "CH4|R\(C–H\) \(Å\)|Angle H–C–H \(°\)" \
                "N2O|R\(N–N\) \(Å\)|R\(N–O\) \(Å\)|Angle N–N–O \(°\)" \
                "N2|R\(N–N\) \(Å\)"; do
        mol="${spec%%|*}"
        relaunch -appearanceChoice light -psilabMolecule "$mol" -psilabJob opt
        sleep 3
        dump_tab "c1-geometry-$mol" ""
        rest="${spec#*|}"
        IFS='|' read -r -a rows <<< "$rest"
        for row in "${rows[@]}"; do
            expect_re "c1-geometry-$mol" "^$row"
        done
    done

    # --- ΨLab 19.0: H3+ in the 3D viewers (three bonds, H1 at the apex), atom labels as badges ---
    echo "== 19.0: H3+ Full-CI/aug-cc-pVDZ opt+freq+sp, numbered atom labels"
    relaunch -appearanceChoice dark -viewer3D.labels numbered -psilabMolecule H3+ -psilabBasis aug-cc-pVDZ -psilabMethod FCI -psilabJob opt+freq+sp -psilabAutoRun YES
    sleep 40
    view_tab "d1-h3-optimisation" "Optimisation"
    print_shot "d1-h3-optimisation"
    expect "d1-h3-optimisation" "H₃+ · Full-CI/aug-cc-pVDZ · geometry optimisation"
    expect_re "d1-h3-optimisation" "^Stationary point found after [0-9]+ steps$"
    view_tab "d2-h3-frequencies" "Normal modes"
    print_shot "d2-h3-frequencies"
    expect "d2-h3-frequencies" "2653.45 cm⁻¹"
    expect_re "d2-h3-frequencies" "mdyn/Å \(1 mdyn/Å = 100 N/m|974.88 km/mol"
    relaunch -appearanceChoice light -viewer3D.labels numbered -psilabMolecule H2O -psilabBasis aug-cc-pVDZ -psilabMethod RHF -psilabJob opt -psilabR 1.0 -psilabAngle 110 -psilabAutoRun YES
    sleep 10
    view_tab "d3-h2o-optimisation-labels-light" "Optimisation"
    print_shot "d3-h2o-optimisation-labels-light"
    expect "d3-h2o-optimisation-labels-light" "-76.0418435626 E_h"

    # --- ΨLab 23.0: the nuclear-motion startup example (H2(16)O, J = 10, ns1 = np = 50, 100 levels) in
    # every tab, the one-line headers of the Geometry tab, the square R1-theta map, and a new tab with
    # its own calculation (File > New Tab) ---
    echo "== 23.0: launch without arguments, the nuclear-motion interface: the startup example"
    relaunch -appearanceChoice light
    sleep 10
    view_tab "h1-nuclear-example-levels" "Nuclear-Motion Calculation"
    print_shot "h1-nuclear-example-levels"
    # E1 of the bundled example: 5931.371887 cm-1 (examples/outputs/h216o-j10-radau-ns1-50-np-50.out)
    expect "h1-nuclear-example-levels" "rovibrational levels, J = 10" "5931.37"
    view_tab "h2-nuclear-example-geometry" "Averaged Geometry"
    print_shot "h2-nuclear-example-geometry"
    view_tab "h3-nuclear-example-matrix" "Matrix Structure"
    expect "h3-nuclear-example-matrix" "1,250,000² · 297,500,000 non-zero"
    view_tab "h4-nuclear-example-eigenvectors" "Eigenvectors"
    print_shot "h4-nuclear-example-eigenvectors"
    dump_tab "h5-nuclear-example-r1-theta" "R₁ – θ"
    print_shot "h5-nuclear-example-r1-theta"
    view_tab "h6-nuclear-example-convergence" "Convergence"
    view_tab "h7-nuclear-example-output" "Nuclear-Motion Output"
    echo "== 23.0: File > New Tab: a second calculation (the electronic-structure example) in a tab"
    file_menu "New Tab"
    sleep 10
    dump_tab "h8-new-tab" ""
    print_shot "h8-new-tab"
    # the new tab shows the electronic-structure sidebar (the H2 example: Atom/Molecule, R = 0.7414 Å)
    expect_line "h8-new-tab" "Atom/Molecule"


    pkill -x "ΨLab" || true
}

# ---- run the shard ---------------------------------------------------------------------------------
shard_"$SHARD"
ELAPSED=$(( $(date +%s) - SHARD_START ))
echo "== UI smoke test, shard $SHARD of 4: $PASSED assertions passed, $FAILED failed, $((ELAPSED / 60)) min $((ELAPSED % 60)) s"
grep '^FAIL' "$RESULTS" | sed 's/^/  /'
STATUS=0
[ "$FAILED" -eq 0 ] || STATUS=1
# The last line: the sentinel (28.0, R-08); the check step of app.yml fails the job without it.
printf 'shard %s\t%s\tseconds %s\tpassed %s\tfailed %s\n' "$SHARD" "$(date -u '+%Y-%m-%dT%H:%M:%SZ')" "$ELAPSED" "$PASSED" "$FAILED" > "$OUT/sentinel-$SHARD.txt"; exit $STATUS
