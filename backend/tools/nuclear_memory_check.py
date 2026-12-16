#!/usr/bin/env python3
"""ΨLab 28.0 (B9, OI-36): the memory estimates of the nuclear-motion module (R-19) against the peak
resident memory measured.

For every case and thread count, the script runs `psilab --estimate` (the estimate, in MB) and then
`psilab` itself, and measures that child process:
  - Linux: its peak resident set size (getrusage through os.wait4; ru_maxrss in KB);
  - macOS: its peak memory footprint (/usr/bin/time -l), with the allocator's cache of freed large
    blocks switched off (MallocLargeCache=0). With the cache, macOS kept 15-47 MB of freed blocks
    and measured 1.1-1.9 x the estimates (run 49722187688; the peak footprint was the peak resident
    memory less 5 MB); without it, the footprint is that of the program's own data (Lanczos, 10 levels:
    27.8 MB, Linux 25.2 MB; run 49734202455). Maintainer decision of B9 (OI-36).
From it, the same measurement of the program on a tiny grid with the same thread count is subtracted
(the program itself, its libraries and its threads), as in WP2, which calibrated the estimates
(Linux, 2 threads).

The rule (maintainer decision D6 of B9): every measurement is at most its estimate, and no estimate
is more than twice its measurement. The script prints a table (also to $GITHUB_STEP_SUMMARY when
that is set) and exits with status 1 if a case breaks the rule.

The dense diagonalisation runs on one thread whatever `threads` says (its peak was 165.4-165.5 MB at
1, 2 and 4 threads, local Linux, B9), so the case dense-10 is run with the first thread count only; the
whole table takes about 7 min on Linux (11.4 min when dense-10 ran at every thread count).

Usage: nuclear_memory_check.py PSILAB [--threads 1,2,4] [--cases name,name] [--keep DIR]
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
import time

# name: the settings of the input file (Radau coordinates; the grids of WP2's calibration)
CASES = {
    "lanczos-10": dict(ns1=24, np=30, levels=10, eigensolver="lanczos"),
    "lanczos-40": dict(ns1=24, np=30, levels=40, eigensolver="lanczos"),
    "davidson-10": dict(ns1=24, np=30, levels=10, eigensolver="davidson"),
    "davidson-40": dict(ns1=24, np=30, levels=40, eigensolver="davidson"),
    "rqi-10": dict(ns1=24, np=30, levels=10, eigensolver="rayleigh-quotient"),
    "dense-10": dict(ns1=12, np=16, levels=10, eigensolver="dense"),
}
BASELINE = dict(ns1=4, np=6, levels=1, eigensolver="dense")
SINGLE_THREADED = {"dense-10"}


def input_text(c, threads):
    return (
        "calculation = nuclear\nmolecule = H2(16)O\ncoordinates = radau\n"
        f"ns1 = {c['ns1']}\nnp = {c['np']}\nlevels = {c['levels']}\neigensolver = {c['eigensolver']}\n"
        f"threads = {threads}\n"
    )


def peak_mb(ru_maxrss):  # Linux: KB
    return ru_maxrss / 1024.0


def run_case(psilab, c, threads, folder, tag):
    inp = os.path.join(folder, f"{tag}-t{threads}.inp")
    out = os.path.join(folder, f"{tag}-t{threads}.out")
    with open(inp, "w") as f:
        f.write(input_text(c, threads))
    est = subprocess.run([psilab, "--estimate", inp], capture_output=True, text=True)
    m = re.search(r"memory\s+([0-9.]+) MB", est.stdout)
    if est.returncode != 0 or not m:
        raise RuntimeError(f"{tag}: no estimate\n{est.stdout}{est.stderr}")
    t0 = time.monotonic()
    if sys.platform == "darwin":
        env = dict(os.environ, MallocLargeCache="0")
        p = subprocess.run(["/usr/bin/time", "-l", psilab, inp, out], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                           env=env, text=True)
        seconds = time.monotonic() - t0
        f = re.search(r"^\s*(\d+)\s+peak memory footprint", p.stderr, re.M)
        if p.returncode != 0 or not f:
            raise RuntimeError(f"{tag}: psilab failed or no peak footprint\n{p.stderr}")
        return float(m.group(1)), int(f.group(1)) / (1024.0 * 1024.0), seconds
    p = subprocess.Popen([psilab, inp, out], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    _, status, usage = os.wait4(p.pid, 0)
    seconds = time.monotonic() - t0
    err = p.stderr.read().decode(errors="replace")
    p.stderr.close()
    if os.waitstatus_to_exitcode(status) != 0:
        raise RuntimeError(f"{tag}: psilab failed\n{err}")
    return float(m.group(1)), peak_mb(usage.ru_maxrss), seconds


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("psilab")
    ap.add_argument("--threads", default="1,2,4")
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--keep", help="write the inputs and outputs into this folder")
    a = ap.parse_args()
    threads = [int(t) for t in a.threads.split(",")]
    names = a.cases.split(",")
    folder = a.keep or tempfile.mkdtemp(prefix="psilab-memory-")
    os.makedirs(folder, exist_ok=True)
    platform = "macOS" if sys.platform == "darwin" else "Linux"
    rows, bad = [], []
    for t in threads:
        _, base, _ = run_case(a.psilab, BASELINE, t, folder, "baseline")
        for n in names:
            if n in SINGLE_THREADED and t != threads[0]:
                continue
            est, peak, sec = run_case(a.psilab, CASES[n], t, folder, n)
            meas = peak - base
            ratio = est / meas if meas > 0 else float("inf")
            ok = meas <= est and est <= 2.0 * meas
            rows.append((n, t, est, meas, base, ratio, sec, ok))
            if not ok:
                bad.append(f"{n}, {t} threads")
    head = "| case | threads | estimate (MB) | measured (MB) | baseline (MB) | estimate / measured | time (s) | rule |"
    what = "peak footprint, MallocLargeCache=0" if platform == "macOS" else "peak resident memory"
    lines = [f"Nuclear-motion memory, {platform} ({what}, above the baseline; rule: measured <= estimate <= 2 x measured)",
             "", head, "|---|---|---|---|---|---|---|---|"]
    for n, t, est, meas, base, ratio, sec, ok in rows:
        lines.append(f"| {n} | {t} | {est:.1f} | {meas:.1f} | {base:.1f} | {ratio:.2f} | {sec:.1f} | {'ok' if ok else 'FAIL'} |")
    text = "\n".join(lines) + "\n"
    print(text)
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as f:
            f.write(text + "\n")
    if bad:
        print("memory estimate rule broken: " + "; ".join(bad), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
