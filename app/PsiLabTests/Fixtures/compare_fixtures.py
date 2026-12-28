#!/usr/bin/env python3
"""28.0 (OI-14): compares the committed JSON fixtures of the Swift unit tests with the output of
regenerate.sh (the backend's command-line programs), so that a change of the backend that the
fixtures no longer show fails CI instead of leaving the Swift tests on stale data.

    python3 app/PsiLabTests/Fixtures/compare_fixtures.py COMMITTED_DIR REGENERATED_DIR [--all]

The fixtures are not bit-reproducible between compilers and processors (GCC 13 and 15, clang;
multithreaded runs differ in the 10th-11th digit, OI-37), so the comparison is exact for
structure and texts and invariant for what is defined only up to a convention:
  - every *.json file must be in both folders; keys of objects and lengths of arrays exactly;
    strings, booleans and null exactly;
  - numbers within |a - b| <= ABS_TOL + REL_TOL * max(|a|, |b|);
  - eigenvectors are defined up to sign, and within a degenerate level up to a rotation: the
    coefficients of an orbital set are compared through the projector C_g C_g^T of each group g of
    orbitals with the same energy (within DEGENERATE_E), the displacements of the normal modes
    through the projector of each group with the same wavenumber (within DEGENERATE_CM), the followed
    Hessian eigenvector of a transition-state step (29.0) through its own projector, element by
    element within PROJECTOR_TOL; the energies, occupations, wavenumbers and the other properties of
    orbitals and modes are compared as numbers;
  - dihedral angles modulo 360 degrees (-180 and 180 are the same geometry): the keys "dihedral"
    and the "value" of a scan parameter with "angle": true;
  - SIGNED_BY_VECTOR: numbers whose sign follows an eigenvector's sign (the gradient along the
    followed Hessian eigenvector of a transition-state step; 29.0: the coefficients of determinants, whose signs follow those
    of the orbitals) are compared in absolute value;
  - NOT_COMPARED: the largest element of the SCF orbital gradient X^T(FPS - SPF)X in the iteration
    history depends on the orthogonaliser X (eigenvectors of S, defined only up to rotations in
    degenerate shells); the energies of the history and the converged results are compared;
  - LOOSE (path -> tolerance): quantities that are ill-conditioned by construction: the residual
    "frequencies" of the translations and rotations (numerical zero, |x| ~ 1e-3 cm-1), the
    trust-region ratio of two energy changes of ~1e-11 E_h, the R_e of an H2+ curve from a parabola
    through nearly equal energies (the 1s sigma_u minimum near 12.5 bohr);
  - ignored: timings (keys ending in "seconds"/"Seconds"), "program", "written", "exportId";
  - texts of one line (labels, messages): word for word, the numbers within the tolerance or one
    unit of their last printed digit;
  - texts of several lines (the report, the output file): the archive between
    @@PSILAB-ARCHIVE-BEGIN and -END is unwrapped and compared as JSON with the rules above; the rest
    word for word, with every number masked. The results printed in the text are the numbers of the
    archive, compared there; the text also prints what the rules above exclude (eigenvector
    components with their signs, the orbital gradient, iteration counts of the solvers, -0.000), so
    its numbers are not compared again. The rows of the SCF iteration tables (SCF_ROW) are left out,
    because the number of SCF iterations follows the orbital gradient and differs between builds;
    dates, the version in "ΨLab NN.N", timings and the sign of "nan" are masked.
On a difference the script names the fixture, the key and both values (a text: the lines), prints
the first MAX_REPORTS differences of each fixture (all with --all) and a count by key, and exits
with status 1.
"""
import difflib
import json
import math
import re
import sys
from collections import Counter
from pathlib import Path

ABS_TOL = 1e-8
REL_TOL = 1e-8
PROJECTOR_TOL = 1e-7
DEGENERATE_E = 1e-6      # E_h
DEGENERATE_CM = 1e-2     # cm-1
MAX_REPORTS = 20         # per fixture
LOOSE = [                # (path pattern, absolute tolerance, relative tolerance)
    (re.compile(r"/frequencies/lowFrequencies/\d+$"), 1e-2, 0.0),
    (re.compile(r"/optimization/history/\d+/ratio$"), 0.0, 1e-5),
    (re.compile(r"/curves/\d+/Re$"), 0.0, 1e-6),
]
SIGNED_BY_VECTOR = [re.compile(r"/ts/followedGradient$"), re.compile(r"/leadingDeterminants/\d+/coefficient$")]
NOT_COMPARED = [re.compile(r"/scfHistory/\d+/gradient$")]
IGNORED_KEYS = {"program", "written", "exportId"}
NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][-+]?\d+)?")
# a number with its padding: right-aligned columns move by one space when the sign changes
PADDED_NUMBER = re.compile(r" *[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][-+]?\d+)?")
DATE = re.compile(r"\d{4}-\d{2}-\d{2}[ T]\d{2}:\d{2}:\d{2}")
VERSION = re.compile(r"ΨLab \d+\.\d+")
TIMING = re.compile(r"[-+]?\d+(?:\.\d+)? s\b")
NAN = re.compile(r" *-?nan\b")
ARCHIVE = re.compile(r"@@PSILAB-ARCHIVE-BEGIN[^\n]*\n(.*?)\n@@PSILAB-ARCHIVE-END", re.S)
# a row of an SCF iteration table: iteration, total energy, dE, orbital gradient, the kind of the step
SCF_ROW = re.compile(r"^\s*\d+\s+-?\d+\.\d{9,}\s+[-+]?\d\.\d+e[-+]\d+\s+\d\.\d+e[-+]\d+(\s+(\w+|EDIIS\+DIIS|QC, [\w ]+ \(\d+ Fock builds?\)))?\s*$")


def ignored(key):
    return key in IGNORED_KEYS or key.endswith("seconds") or key.endswith("Seconds")


def close(a, b, printed_unit=0.0, abs_tol=ABS_TOL, rel_tol=REL_TOL):
    if a == b:
        return True
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    return abs(a - b) <= max(abs_tol + rel_tol * max(abs(a), abs(b)), 1.0001 * printed_unit)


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
    text = NAN.sub(" nan", text)
    return TIMING.sub("<t> s", text)


def flatten(v):
    if isinstance(v, list):
        out = []
        for x in v:
            out.extend(flatten(x))
        return out
    return [float(v)]


def groups(values, width):
    """Runs of consecutive indices whose values lie within `width` of the previous one."""
    out, start = [], 0
    for k in range(1, len(values) + 1):
        if k == len(values) or abs(values[k] - values[k - 1]) > width:
            out.append(list(range(start, k)))
            start = k
    return out


def projector(vectors, members):
    n = len(vectors[members[0]])
    return [[sum(vectors[g][i] * vectors[g][j] for g in members) for j in range(n)] for i in range(n)]


class Comparison:
    def __init__(self, name):
        self.name = name
        self.differences = []   # (path, message)

    def report(self, path, message):
        self.differences.append((path or "/", message))

    def vectors(self, va, vb, levels, width, path, what):
        """Eigenvectors compared up to sign and rotations within degenerate levels."""
        a = [flatten(v) for v in va]
        b = [flatten(v) for v in vb]
        if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)) or len(levels) != len(a):
            self.report(path, f"the {what} have different shapes")
            return
        for g in groups(levels, width):
            pa, pb = projector(a, g), projector(b, g)
            worst = max(abs(x - y) for ra, rb in zip(pa, pb) for x, y in zip(ra, rb))
            if worst > PROJECTOR_TOL:
                which = f"{g[0]}" if len(g) == 1 else f"{g[0]}-{g[-1]}"
                self.report(f"{path}/{which}", f"the {what} differ beyond sign and degenerate rotations "
                                               f"(largest projector difference {worst:.2e} > {PROJECTOR_TOL:g})")

    def value(self, a, b, path):
        if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None:
            if a != b or type(a) is not type(b):
                self.report(path, f"committed {json.dumps(a)}, regenerated {json.dumps(b)}")
        elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
            self.number(float(a), float(b), path)
        elif isinstance(a, str) and isinstance(b, str):
            if a != b:
                self.text(a, b, path)
        elif isinstance(a, dict) and isinstance(b, dict):
            self.object(a, b, path)
        elif isinstance(a, list) and isinstance(b, list):
            if len(a) != len(b):
                self.report(path, f"{len(a)} elements committed, {len(b)} regenerated")
            for k, (x, y) in enumerate(zip(a, b)):
                self.value(x, y, f"{path}/{k}")
        else:
            self.report(path, f"committed {type(a).__name__} {json.dumps(a)[:80]}, "
                              f"regenerated {type(b).__name__} {json.dumps(b)[:80]}")

    def number(self, a, b, path, angle=False):
        if any(p.search(path) for p in NOT_COMPARED):
            return
        if any(p.search(path) for p in SIGNED_BY_VECTOR):
            a, b = abs(a), abs(b)
        if angle or path.endswith("/dihedral"):
            d = (a - b) % 360.0
            d = min(d, 360.0 - d)
            if d > ABS_TOL + REL_TOL * 180.0:
                self.report(path, f"committed {a!r}, regenerated {b!r} (modulo 360 degrees)")
            return
        abs_tol, rel_tol = ABS_TOL, REL_TOL
        for pattern, at, rt in LOOSE:
            if pattern.search(path):
                abs_tol, rel_tol = at, rt
        if not close(a, b, abs_tol=abs_tol, rel_tol=rel_tol):
            self.report(path, f"committed {a!r}, regenerated {b!r} (tolerance {abs_tol:g} + {rel_tol:g}·|x|)")

    def object(self, a, b, path):
        skip = set()
        # an orbital set: "orbitals" (energy, occupation, label, number) and "coefficients" (one row each)
        if isinstance(a.get("coefficients"), list) and isinstance(a.get("orbitals"), list) \
                and isinstance(b.get("coefficients"), list):
            try:
                levels = [float(o["energy"]) for o in a["orbitals"]]
            except (KeyError, TypeError, ValueError):
                levels = None
            if levels is not None:
                self.vectors(a["coefficients"], b["coefficients"], levels, DEGENERATE_E,
                             f"{path}/coefficients", "orbital coefficients")
                skip.add("coefficients")
        # normal modes: the "displacement" of each mode, grouped by wavenumber
        ma_, mb_ = a.get("modes"), b.get("modes")
        if isinstance(ma_, list) and isinstance(mb_, list) and ma_ and len(ma_) == len(mb_) \
                and all(isinstance(m, dict) and "displacement" in m and "wavenumber" in m for m in ma_ + mb_):
            levels = [float(m["wavenumber"]) * (-1.0 if m.get("imaginary") else 1.0) for m in ma_]
            self.vectors([m["displacement"] for m in ma_], [m["displacement"] for m in mb_],
                         levels, DEGENERATE_CM, f"{path}/modes/displacement", "normal-mode displacements")
            for k, (x, y) in enumerate(zip(ma_, mb_)):
                self.object({p: q for p, q in x.items() if p != "displacement"},
                            {p: q for p, q in y.items() if p != "displacement"}, f"{path}/modes/{k}")
            skip.add("modes")
        # a transition-state step: the followed Hessian eigenvector, a single vector
        fa, fb = a.get("followedMode"), b.get("followedMode")
        if isinstance(fa, list) and isinstance(fb, list) and fa and fb:
            self.vectors([fa], [fb], [0.0], 0.0, f"{path}/followedMode", "followed modes")
            skip.add("followedMode")
        # a scan parameter that is an angle: its value modulo 360 degrees
        if a.get("angle") is True and b.get("angle") is True and isinstance(a.get("value"), (int, float)) \
                and isinstance(b.get("value"), (int, float)):
            self.number(float(a["value"]), float(b["value"]), f"{path}/value", angle=True)
            skip.add("value")
        for k in sorted(set(a) | set(b)):
            if ignored(k) or k in skip:
                continue
            if k not in b:
                self.report(f"{path}/{k}", "key missing in the regenerated fixture")
            elif k not in a:
                self.report(f"{path}/{k}", "new key in the regenerated fixture")
            else:
                self.value(a[k], b[k], f"{path}/{k}")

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
            if not self.same_line(la[0], lb[0]):
                self.report(path, f"committed {json.dumps(a, ensure_ascii=False)}, "
                                  f"regenerated {json.dumps(b, ensure_ascii=False)}")
            return
        la = [x for x in la if not SCF_ROW.match(x)]
        lb = [y for y in lb if not SCF_ROW.match(y)]
        # align the lines with their numbers masked (an inserted line does not shift the rest), then
        # compare them word for word
        ka = [PADDED_NUMBER.sub(" <n>", x) for x in la]
        kb = [PADDED_NUMBER.sub(" <n>", y) for y in lb]
        for op, i1, i2, j1, j2 in difflib.SequenceMatcher(None, ka, kb, autojunk=False).get_opcodes():
            if op != "equal":
                lines = [f"      - {x.strip()}" for x in la[i1:i2]] + [f"      + {y.strip()}" for y in lb[j1:j2]]
                self.report(f"{path} lines {i1 + 1}-{max(i2, i1 + 1)} (committed) / {j1 + 1}-{max(j2, j1 + 1)} "
                            f"(regenerated, SCF iteration rows left out)", "text differs\n" + "\n".join(lines))

    @staticmethod
    def same_line(x, y):
        if PADDED_NUMBER.sub(" <n>", x) != PADDED_NUMBER.sub(" <n>", y):
            return False
        for p, q in zip(NUMBER.findall(x), NUMBER.findall(y)):
            if not close(to_float(p), to_float(q), max(unit_of(p), unit_of(q))):
                return False
        return True


def main():
    args = [a for a in sys.argv[1:] if a != "--all"]
    show_all = "--all" in sys.argv[1:]
    if len(args) != 2:
        print(__doc__)
        return 2
    committed, regenerated = Path(args[0]), Path(args[1])
    names_a = {p.name for p in committed.glob("*.json")}
    names_b = {p.name for p in regenerated.glob("*.json")}
    failures, by_key = [], Counter()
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
            shown = c.differences if show_all else c.differences[:MAX_REPORTS]
            failures.extend(f"{name}: {p}: {m}" for p, m in shown)
            more = len(c.differences) - len(shown)
            if more > 0:
                failures.append(f"{name}: … and {more} more differences (--all shows them)")
            for p, _ in c.differences:
                by_key[f"{name}: " + re.sub(r"/\d+", "/N", re.sub(r" lines? .*", " (text)", p))] += 1
        else:
            print(f"ok   {name}")
    if failures:
        print("\nThe committed fixtures differ from the output of the command-line programs "
              "(regenerate them with app/PsiLabTests/Fixtures/regenerate.sh and check the Swift tests):\n")
        for f in failures:
            print("FAIL " + f)
        if by_key:
            print("\nDifferences by key:")
            for k, n in sorted(by_key.items()):
                print(f"  {n:5d}  {k}")
        return 1
    print(f"\nAll {len(names_a)} fixtures match the command-line programs (numbers within {ABS_TOL:g} + "
          f"{REL_TOL:g}·|x|; eigenvectors up to sign and degenerate rotations; timings, dates and the "
          f"program string ignored).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
