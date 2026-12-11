#!/usr/bin/env python3
"""28.0 (OI-14): compares the committed JSON fixtures of the Swift unit tests with the output of
regenerate.sh (the backend's command-line programs), so that a change of the backend that the
fixtures no longer show fails CI instead of leaving the Swift tests on stale data.

    python3 app/PsiLabTests/Fixtures/compare_fixtures.py COMMITTED_DIR REGENERATED_DIR

Rules
  - every *.json file must be in both folders;
  - keys of objects and lengths of arrays exactly; strings, booleans and null exactly;
  - numbers within |a - b| <= ABS_TOL + REL_TOL * max(|a|, |b|) (multithreaded results differ in the
    10th-11th digit, OI-37; the fixtures run with threads = 1, so the tolerance has room to spare);
  - ignored: timings (keys ending in "seconds"/"Seconds"), the "program" and "written" strings of
    archives, "exportId";
  - texts (the report, the output file): the archive between @@PSILAB-ARCHIVE-BEGIN and -END is
    unwrapped and compared as JSON with these rules; in the rest, dates and times, the version in
    "ΨLab NN.N" and timings ("0.03 s") are masked, the lines aligned (difflib) and compared word for
    word, and the printed numbers within the tolerance or one unit of their last printed digit.
On a difference the script names the fixture, the key and both values (a text: the line), and
exits with status 1.
"""
import difflib
import json
import math
import re
import sys
from pathlib import Path

ABS_TOL = 1e-8
REL_TOL = 1e-8
MAX_REPORTS = 20  # per fixture

IGNORED_KEYS = {"program", "written", "exportId"}
NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][-+]?\d+)?")
DATE = re.compile(r"\d{4}-\d{2}-\d{2}[ T]\d{2}:\d{2}:\d{2}")
VERSION = re.compile(r"ΨLab \d+\.\d+")
TIMING = re.compile(r"[-+]?\d+(?:\.\d+)? s\b")
ARCHIVE = re.compile(r"@@PSILAB-ARCHIVE-BEGIN[^\n]*\n(.*?)\n@@PSILAB-ARCHIVE-END", re.S)


def ignored(key):
    return key in IGNORED_KEYS or key.endswith("seconds") or key.endswith("Seconds")


def close(a, b, printed_unit=0.0):
    if a == b:
        return True
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    return abs(a - b) <= max(ABS_TOL + REL_TOL * max(abs(a), abs(b)), 1.0001 * printed_unit)


def unit_of(token):
    """One unit of the last printed digit of a number in a text ("1.2300" -> 1e-4)."""
    m = re.match(r"[-+]?(\d*)(?:\.(\d*))?(?:[eEdD]([-+]?\d+))?$", token)
    if not m:
        return 0.0
    decimals = len(m.group(2) or "")
    exp = int(m.group(3)) if m.group(3) else 0
    return 10.0 ** (exp - decimals)


def to_float(token):
    return float(token.replace("D", "e").replace("d", "e"))


def masked(text):
    text = DATE.sub("<date>", text)
    text = VERSION.sub("ΨLab <version>", text)
    return TIMING.sub("<t> s", text)


class Comparison:
    def __init__(self, name):
        self.name = name
        self.differences = []

    def report(self, path, message):
        self.differences.append(f"{self.name}: {path or '/'}: {message}")

    def value(self, a, b, path):
        if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None:
            if a != b or type(a) is not type(b):
                self.report(path, f"committed {json.dumps(a)}, regenerated {json.dumps(b)}")
        elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
            if not close(float(a), float(b)):
                self.report(path, f"committed {a!r}, regenerated {b!r} (tolerance {ABS_TOL:g} + {REL_TOL:g}·|x|)")
        elif isinstance(a, str) and isinstance(b, str):
            if a != b:
                self.text(a, b, path)
        elif isinstance(a, dict) and isinstance(b, dict):
            for k in sorted(set(a) | set(b)):
                if ignored(k):
                    continue
                if k not in b:
                    self.report(f"{path}/{k}", "key missing in the regenerated fixture")
                elif k not in a:
                    self.report(f"{path}/{k}", "new key in the regenerated fixture")
                else:
                    self.value(a[k], b[k], f"{path}/{k}")
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                self.report(path, f"{len(a)} elements committed, {len(b)} regenerated")
            for k, (x, y) in enumerate(zip(a, b)):
                self.value(x, y, f"{path}/{k}")
        else:
            self.report(path, f"committed {type(a).__name__} {json.dumps(a)[:80]}, "
                              f"regenerated {type(b).__name__} {json.dumps(b)[:80]}")

    def text(self, a, b, path):
        # the archive of an output file: unwrap and compare as JSON
        ma, mb = ARCHIVE.search(a), ARCHIVE.search(b)
        if ma and mb:
            try:
                ja = json.loads(ma.group(1).replace("\n", ""))
                jb = json.loads(mb.group(1).replace("\n", ""))
            except ValueError as e:
                self.report(path, f"archive is not valid JSON: {e}")
            else:
                self.value(ja, jb, f"{path}<archive>")
            a = a[: ma.start()] + "<archive>" + a[ma.end():]
            b = b[: mb.start()] + "<archive>" + b[mb.end():]
        elif bool(ma) != bool(mb):
            self.report(path, "archive in only one of the two texts")
        la, lb = masked(a).split("\n"), masked(b).split("\n")
        if len(la) == 1 and len(lb) == 1:   # a label or a message: both values on one line
            nums_x, nums_y = NUMBER.findall(la[0]), NUMBER.findall(lb[0])
            if NUMBER.sub("<n>", la[0]) != NUMBER.sub("<n>", lb[0]) or not all(
                    close(to_float(p), to_float(q), max(unit_of(p), unit_of(q))) for p, q in zip(nums_x, nums_y)):
                self.report(path, f"committed {json.dumps(a, ensure_ascii=False)}, "
                                  f"regenerated {json.dumps(b, ensure_ascii=False)}")
            return
        # align the lines with their numbers masked, so that a number within the tolerance does not
        # count as a changed line and an inserted line does not shift the rest
        ka, kb = [NUMBER.sub("<n>", x) for x in la], [NUMBER.sub("<n>", y) for y in lb]
        for op, i1, i2, j1, j2 in difflib.SequenceMatcher(None, ka, kb, autojunk=False).get_opcodes():
            if op == "equal":
                for n, (x, y) in enumerate(zip(la[i1:i2], lb[j1:j2]), i1 + 1):
                    nums_x, nums_y = NUMBER.findall(x), NUMBER.findall(y)
                    if not all(close(to_float(p), to_float(q), max(unit_of(p), unit_of(q)))
                               for p, q in zip(nums_x, nums_y)):
                        self.report(f"{path} line {n}", f"a number differs beyond the tolerance\n"
                                                        f"      - {x.strip()}\n      + {y.strip()}")
            else:
                lines = [f"      - {x.strip()}" for x in la[i1:i2]] + [f"      + {y.strip()}" for y in lb[j1:j2]]
                self.report(f"{path} lines {i1 + 1}-{max(i2, i1 + 1)} (committed) / {j1 + 1}-{max(j2, j1 + 1)} (regenerated)",
                            "text differs\n" + "\n".join(lines))
            if len(self.differences) >= MAX_REPORTS:
                return


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    committed, regenerated = Path(sys.argv[1]), Path(sys.argv[2])
    names_a = {p.name for p in committed.glob("*.json")}
    names_b = {p.name for p in regenerated.glob("*.json")}
    failures = []
    for name in sorted(names_a - names_b):
        failures.append(f"{name}: committed, but regenerate.sh did not write it")
    for name in sorted(names_b - names_a):
        failures.append(f"{name}: written by regenerate.sh, but not committed")
    for name in sorted(names_a & names_b):
        c = Comparison(name)
        try:
            a = json.loads((committed / name).read_text(encoding="utf-8"))
            b = json.loads((regenerated / name).read_text(encoding="utf-8"))
        except ValueError as e:
            failures.append(f"{name}: not valid JSON: {e}")
            continue
        c.value(a, b, "")
        if c.differences:
            shown = c.differences[:MAX_REPORTS]
            more = len(c.differences) - len(shown)
            failures.extend(shown + ([f"{name}: … and {more} more differences"] if more > 0 else []))
        else:
            print(f"ok   {name}")
    if failures:
        print("\nThe committed fixtures differ from the output of the command-line programs "
              "(regenerate them with app/PsiLabTests/Fixtures/regenerate.sh and check the Swift tests):\n")
        for f in failures:
            print("FAIL " + f)
        return 1
    print(f"\nAll {len(names_a)} fixtures match the command-line programs "
          f"(numbers within {ABS_TOL:g} + {REL_TOL:g}·|x|; timings, dates and the program string ignored).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
