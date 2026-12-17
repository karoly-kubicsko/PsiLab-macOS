#!/usr/bin/env bash
# ΨLab 28.0 (B11, OI-23): H2O at the QCISDTQ/6-31G level of theory, before and after the R-06 fix.
#
# R-06 removed ½(H T2²)_C from the QCISDTQ quadruples equation. WP3 measured the effect for
# H2O at the QCISDTQ/STO-3G level of theory only. In 6-31G (13 functions, 1.66e6 determinants)
# the dense spin-orbital engine needs about 26.8 GB, so this script refuses to run on machines
# with less than 32 GB.
#
# It builds two trees from the repository: commit 9a4d316 (27.0, before R-06) and the current
# main (or --after REV). It runs `psilab` on the same input in each tree and prints the table in
# the format of WP3.md (H2O at the QCISDTQ/STO-3G level of theory).
#
# Usage (from anywhere inside the repository):
#   backend/tools/qcisdtq_h2o_631g_before_after.sh [--basis 6-31G] [--after origin/main]
#        [--threads N] [--workdir DIR] [--skip-memory-check]
# STO-3G (--basis STO-3G --skip-memory-check) runs in seconds. It reproduces the WP3 values:
# before −75.016203683701 (27.0 constants), after −75.016166414010 (main, CODATA 2018).
# The memory check uses /proc/meminfo (Linux) or sysctl hw.memsize (macOS).
set -euo pipefail

BEFORE=9a4d316
AFTER=origin/main
BASIS=6-31G
THREADS=0
WORKDIR=
CHECK_MEM=1
while [ $# -gt 0 ]; do
    case "$1" in
        --basis) BASIS=$2; shift 2 ;;
        --after) AFTER=$2; shift 2 ;;
        --threads) THREADS=$2; shift 2 ;;
        --workdir) WORKDIR=$2; shift 2 ;;
        --skip-memory-check) CHECK_MEM=0; shift ;;
        -h|--help) sed -n '2,18p' "$0"; exit 0 ;;
        *) echo "unknown option $1" >&2; exit 2 ;;
    esac
done

REPO=$(git rev-parse --show-toplevel)
WORKDIR=${WORKDIR:-$REPO/build-qcisdtq-before-after}
mkdir -p "$WORKDIR"

if [ "$(uname)" = Darwin ]; then
    MEM_GB=$(( $(sysctl -n hw.memsize) / 1024 / 1024 / 1024 ))
    JOBS=$(sysctl -n hw.ncpu)
else
    MEM_GB=$(( $(awk '/MemTotal/ {print $2}' /proc/meminfo) / 1024 / 1024 ))
    JOBS=$(nproc)
fi
echo "machine: $(uname -sm), ${MEM_GB} GB, ${JOBS} cores"
if [ "$CHECK_MEM" = 1 ] && [ "$MEM_GB" -lt 31 ]; then
    echo "error: H2O at the QCISDTQ/$BASIS level of theory needs about 26.8 GB; this machine has ${MEM_GB} GB (need >= 32 GB)" >&2
    exit 1
fi
# Leave 3 GB to the system; the engine refuses a calculation above fci_memory.
FCI_MEM_MB=$(( (MEM_GB > 4 ? MEM_GB - 3 : 1) * 1024 ))

git -C "$REPO" fetch --quiet origin main 2>/dev/null || true
AFTER_SHA=$(git -C "$REPO" rev-parse --short "$AFTER^{commit}")
BEFORE_SHA=$(git -C "$REPO" rev-parse --short "$BEFORE^{commit}")

build() {  # $1 = label, $2 = revision
    local tree=$WORKDIR/$1
    if [ ! -d "$tree" ]; then
        git -C "$REPO" worktree add --detach --quiet "$tree" "$2"
    fi
    git -C "$tree" checkout --quiet --detach "$2"
    cmake -S "$tree" -B "$tree/build" -DCMAKE_BUILD_TYPE=Release > "$WORKDIR/$1-cmake.log"
    cmake --build "$tree/build" --parallel "$JOBS" --target psilab > "$WORKDIR/$1-build.log"
}

cat > "$WORKDIR/h2o.inp" <<EOF
# B11 (OI-23): R-06 before/after; geometry of the WP3 table (H2O at the QCISDTQ/STO-3G level of theory), RHF, all electrons
method     = QCISDTQ
basis      = $BASIS
threads    = $THREADS
fci_memory = $FCI_MEM_MB

* xyz 0 1
O   0.00   0.00   0.00
H   0.77   0.05   0.59
H  -0.72  -0.03   0.64
*
EOF
sed -e 's/^method .*/method     = FCI/' "$WORKDIR/h2o.inp" > "$WORKDIR/h2o-fci.inp"

run() {  # $1 = label, $2 = input; prints "energy seconds peak_kB"
    local tree=$WORKDIR/$1 out=$WORKDIR/$1-$(basename "$2" .inp).out t0 t1 peak
    t0=$(date +%s)
    if [ "$(uname)" = Darwin ]; then
        /usr/bin/time -l "$tree/build/psilab" "$2" > "$out" 2> "$out.time"
        peak=$(awk '/maximum resident set size/ {print int($1/1024)}' "$out.time")
    elif [ -x /usr/bin/time ]; then
        /usr/bin/time -v "$tree/build/psilab" "$2" > "$out" 2> "$out.time"
        peak=$(awk -F: '/Maximum resident set size/ {gsub(/ /,"",$2); print $2}' "$out.time")
    else
        "$tree/build/psilab" "$2" > "$out"; peak=NA
    fi
    t1=$(date +%s)
    # The text prints 10 decimals; the JSON at the end of the output (wrapped lines) holds
    # "finalEnergy" in full precision.
    local e
    e=$(tr -d '\n' < "$out" | grep -oE '"finalEnergy":-?[0-9.]+(e-?[0-9]+)?' | tail -1 | cut -d: -f2)
    if [ -z "$e" ]; then echo "error: no energy in $out" >&2; exit 1; fi
    echo "$e $((t1 - t0)) $peak"
}

echo "building $BEFORE_SHA (before) and $AFTER_SHA (after) in $WORKDIR ..."
build before "$BEFORE"
build after "$AFTER"

echo "running H2O at the QCISDTQ/$BASIS level of theory, before ..."
read -r E_BEFORE T_BEFORE M_BEFORE < <(run before "$WORKDIR/h2o.inp")
echo "running H2O at the QCISDTQ/$BASIS level of theory, after ..."
read -r E_AFTER T_AFTER M_AFTER < <(run after "$WORKDIR/h2o.inp")
echo "running H2O at the Full-CI/$BASIS level of theory, after ..."
read -r E_FCI T_FCI M_FCI < <(run after "$WORKDIR/h2o-fci.inp")

python3 - "$BASIS" "$BEFORE_SHA" "$AFTER_SHA" "$E_BEFORE" "$E_AFTER" "$E_FCI" <<'EOF'
import sys
basis, b, a = sys.argv[1:4]
eb, ea, ef = (float(x) for x in sys.argv[4:7])
print()
print(f"Effect (H2O at the QCISDTQ/{basis} level of theory; O 0 0 0; H 0.77 0.05 0.59; H -0.72 -0.03 0.64 Å; RHF, all electrons):")
print()
print("| Quantity | Energy (E_h) |")
print("|---|---|")
print(f"| QCISDTQ before ({b}, 27.0 constants) | {eb:.12f} |")
print(f"| QCISDTQ after ({a}, CODATA 2018) | {ea:.12f} |")
print(f"| Full-CI ({a}) | {ef:.12f} |")
print()
print(f"- The removed term (before - after, constants of each version) was {eb - ea:.3e} E_h.")
print(f"- QCISDTQ - Full-CI: before {eb - ef:+.3e} E_h, after {ea - ef:+.3e} E_h.")
print("- Before and after use different bohr constants (27.0 and CODATA 2018); for STO-3G that")
print("  moved every energy by 1.2-1.5e-10 E_h, far below the term.")
EOF
echo
echo "times and peak memory (kB): before ${T_BEFORE} s ${M_BEFORE}; after ${T_AFTER} s ${M_AFTER}; Full-CI ${T_FCI} s ${M_FCI}"
echo "outputs: $WORKDIR/*.out  (remove the trees with: git worktree remove $WORKDIR/before; ... /after)"
