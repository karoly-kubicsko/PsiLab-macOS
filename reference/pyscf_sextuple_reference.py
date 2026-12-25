#!/usr/bin/env python3
"""Reference values for the sextuple-zeta basis sets of ΨLab 29.0 (i functions, l = 6), computed with
PySCF from the same basis-set files (basis/*.gbs) in spherical harmonics:

  - Hartree-Fock (RHF, UHF, ROHF), MP2 (ROHF: PySCF's ROMP2, with the single excitations) and CCSD
    energies of atoms and small molecules in cc-pV6Z, aug-cc-pV6Z, cc-pCV6Z and aug-cc-pCV6Z, and of Sc
    and Zn in cc-pV5Z and aug-cc-pV5Z (i functions, new in 29.0); all electrons correlated;
  - analytic gradients of H2 (HF, MP2, CCSD), BH and N2 (HF), the HF Hessian of H2 and BH;
  - the values of the basis functions of N at points (the sums over m of the squares of every shell);
  - the Hartree-Fock energies of the atoms H-Ar in cc-pVXZ and aug-cc-pVXZ, X = 5 and 6, and of B and Ne also in the
    core-valence sets ("series").

Usage (needs: pip install pyscf):
  python3 reference/pyscf_sextuple_reference.py                  # -> backend/tests/data/sextuple_reference.json
  python3 reference/pyscf_sextuple_reference.py --check          # recompute and compare
  python3 reference/pyscf_sextuple_reference.py --only N HF      # only cases whose key contains every word
"""
import argparse
import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pyscf_rhf_reference as rr  # noqa: E402
from pyscf import cc, gto, mp, scf  # noqa: E402
from pyscf.gto.basis import parse_gaussian  # noqa: E402

OUT = rr.ROOT / "backend" / "tests" / "data" / "sextuple_reference.json"
REF = {"RHF": scf.RHF, "UHF": scf.UHF, "ROHF": scf.ROHF}

# name: (charge, multiplicity, atoms in angstrom)
SYSTEMS = {
    "He": (0, 1, [("He", (0, 0, 0))]), "Be": (0, 1, [("Be", (0, 0, 0))]), "B": (0, 2, [("B", (0, 0, 0))]),
    "N": (0, 4, [("N", (0, 0, 0))]), "Ne": (0, 1, [("Ne", (0, 0, 0))]), "S": (0, 3, [("S", (0, 0, 0))]),
    "Ar": (0, 1, [("Ar", (0, 0, 0))]), "Sc3+": (3, 1, [("Sc", (0, 0, 0))]), "Zn": (0, 1, [("Zn", (0, 0, 0))]),
    "H2": (0, 1, [("H", (0, 0, 0)), ("H", (0, 0, 0.74144))]),
    "H2-stretched": (0, 1, [("H", (0.1, 0, 0)), ("H", (0, 0.2, 0.9))]),
    "BH": (0, 1, [("B", (0, 0, 0)), ("H", (0, 0, 1.2324))]),
    "HF": (0, 1, [("F", (0, 0, 0)), ("H", (0, 0, 0.9168))]),
    "HCl": (0, 1, [("Cl", (0, 0, 0)), ("H", (0, 0, 1.2746))]),
    "N2": (0, 1, [("N", (0, 0, 0)), ("N", (0, 0, 1.0977))]),
    "H2O": (0, 1, [("O", (0, 0, 0)), ("H", (0.75695033, 0, 0.58588228)), ("H", (-0.75695033, 0, 0.58588228))]),
}

# (system, basis, method, reference, long): "long" cases run weekly (label long)
ENERGIES = [
    ("He", "aug-cc-pV6Z", "CCSD", "RHF", False), ("Be", "cc-pV6Z", "CCSD", "RHF", False), ("B", "cc-pV6Z", "MP2", "UHF", False),
    ("N", "cc-pV6Z", "MP2", "ROHF", False), ("N", "cc-pV6Z", "HF", "UHF", False), ("Ne", "cc-pV6Z", "MP2", "RHF", False),
    ("S", "cc-pV6Z", "HF", "ROHF", False), ("Ar", "cc-pV6Z", "HF", "RHF", False), ("Zn", "cc-pV5Z", "HF", "RHF", True),
    ("Sc3+", "aug-cc-pV5Z", "HF", "RHF", True), ("H2", "cc-pV6Z", "CCSD", "RHF", True), ("H2", "cc-pV6Z", "MP2", "RHF", False),
    ("Ne", "aug-cc-pV6Z", "HF", "RHF", False),
    ("H2", "aug-cc-pV6Z", "CCSD", "RHF", True), ("B", "aug-cc-pCV6Z", "MP2", "ROHF", True), ("Ne", "cc-pCV6Z", "MP2", "RHF", True),
    ("Ne", "aug-cc-pV6Z", "CCSD", "RHF", True), ("N", "aug-cc-pCV6Z", "MP2", "UHF", True), ("Ar", "aug-cc-pCV6Z", "HF", "RHF", True),
    ("S", "aug-cc-pV6Z", "MP2", "UHF", True), ("Zn", "aug-cc-pV5Z", "HF", "RHF", True), ("BH", "cc-pCV6Z", "MP2", "RHF", True),
    ("BH", "aug-cc-pV6Z", "HF", "RHF", True), ("HF", "cc-pV6Z", "CCSD", "RHF", True), ("HCl", "cc-pV6Z", "HF", "RHF", True),
    ("N2", "cc-pV6Z", "MP2", "RHF", True), ("H2O", "cc-pV6Z", "MP2", "RHF", True),
]
GRADIENTS = [("H2-stretched", "cc-pV6Z", "HF", False), ("H2-stretched", "cc-pV6Z", "MP2", True), ("H2-stretched", "cc-pV6Z", "CCSD", True),
             ("BH", "cc-pV6Z", "HF", True), ("N2", "cc-pV6Z", "HF", True)]  # N2: i functions on two atoms
HESSIANS = [("H2-stretched", "cc-pV6Z", True), ("BH", "cc-pV6Z", True)]
SERIES = {"H": 2, "He": 1, "B": 2, "C": 3, "N": 4, "O": 3, "F": 2, "Ne": 1, "Al": 2, "Si": 3, "P": 4, "S": 3, "Cl": 2, "Ar": 1}


def basis_of(basis, symbol):
    """H and He take the functions of the valence set in the core-valence sets."""
    for name in (basis, basis.replace("pCV", "pV")):
        path = rr.BASIS_DIR / (name.lower() + ".gbs")
        if rr.defines(path, symbol):
            return parse_gaussian.load(str(path), symbol)
    raise ValueError(f"{basis} is not defined for {symbol}")


def molecule(name, basis):
    charge, mult, atoms = SYSTEMS[name] if name in SYSTEMS else (0, SERIES[name], [(name, (0, 0, 0))])
    f = 1.0 / rr.BOHR_IN_ANGSTROM
    return gto.M(atom=[[s, tuple(f * x for x in r)] for s, r in atoms], unit="Bohr", charge=charge, spin=mult - 1,
                 basis={s: basis_of(basis, s) for s, _ in atoms}, cart=False, verbose=0, max_memory=8000)


def hartree_fock(name, basis, reference="RHF"):
    mf = REF[reference](molecule(name, basis))
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-8, 1e-15, 200
    mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"PySCF did not converge: {name} {basis}")
    return mf


def correlated(mf, method, reference):
    if method == "MP2":
        m = {"RHF": mp.MP2, "UHF": mp.UMP2, "ROHF": mp.ROMP2}[reference](mf)
        m.kernel(with_t2=False) if reference == "RHF" else m.kernel()
        return m
    m = cc.CCSD(mf)
    m.conv_tol, m.conv_tol_normt, m.max_cycle = 1e-11, 1e-9, 100
    m.kernel()
    if not m.converged:
        raise RuntimeError("PySCF: CCSD did not converge")
    return m


def energy(name, basis, method, reference, is_long):
    mf = hartree_fock(name, basis, reference)
    r = dict(kind="energy", system=name, basis=basis, method=method, reference=reference, long=is_long, functions=int(mf.mol.nao),
             scf=float(mf.e_tot))
    r["energy"] = float(mf.e_tot if method == "HF" else correlated(mf, method, reference).e_tot)
    return r


def gradient(name, basis, method, is_long):
    mf = hartree_fock(name, basis)
    m = mf if method == "HF" else correlated(mf, method, "RHF")
    if method == "MP2":
        m = mp.MP2(mf).run()
    g = m.nuc_grad_method().kernel()
    return dict(kind="gradient", system=name, basis=basis, method=method, long=is_long, energy=float(m.e_tot), gradient=np.ravel(g).tolist())


def hessian(name, basis, is_long):
    mf = hartree_fock(name, basis)
    h = mf.Hessian().kernel()
    n = mf.mol.natm
    return dict(kind="hessian", system=name, basis=basis, long=is_long, hessian=np.transpose(h, (0, 2, 1, 3)).reshape(3 * n, 3 * n).tolist())


def orbital_values():
    """The sum over m of the squares of each shell of N at points."""
    mol = molecule("N", "aug-cc-pV6Z")
    points = [[0.3, -0.2, 0.5], [1.1, 0.7, -0.4], [-0.6, 1.9, 0.8], [0.05, 0.02, 2.4]]
    ao = mol.eval_gto("GTOval_sph", np.array(points))
    ls, squares = [], []
    for s in range(mol.nbas):  # a PySCF shell can hold several contractions
        l = int(mol.bas_angular(s))
        for k in range(mol.bas_nctr(s)):
            first = mol.ao_loc[s] + k * (2 * l + 1)
            ls.append(l)
            squares.append(np.sum(ao[:, first:first + 2 * l + 1] ** 2, axis=1).tolist())
    return dict(kind="orbitals", system="N", basis="aug-cc-pV6Z", points=points, l=ls, squares=squares)


def series(symbol):
    """UHF energies in the 5Z and 6Z sets (core-valence sets: B and Ne): each 6Z energy must lie below its 5Z energy."""
    out = dict(kind="series", system=symbol, multiplicity=SERIES[symbol], energies={})
    for family in ("cc-pV{}Z", "aug-cc-pV{}Z") + (("cc-pCV{}Z", "aug-cc-pCV{}Z") if symbol in ("B", "Ne") else ()):
        e = [float(hartree_fock(symbol, family.format(x), "UHF").e_tot) for x in "56"]
        assert e[1] < e[0], (symbol, family, e)
        out["energies"][family.format("X")] = e
    return out


def tasks():
    for c in ENERGIES:
        yield " ".join(["energy", *c[:4]]), energy, c
    for c in GRADIENTS:
        yield " ".join(["gradient", *c[:3]]), gradient, c
    for c in HESSIANS:
        yield " ".join(["hessian", *c[:2]]), hessian, c
    yield "orbitals N aug-cc-pV6Z", orbital_values, ()
    for s in SERIES:
        yield "series " + s, series, (s,)


def numbers(x):
    if isinstance(x, bool) or isinstance(x, str) or x is None:
        return []
    if isinstance(x, (int, float)):
        return [x]
    return [v for y in (x.values() if isinstance(x, dict) else x) for v in numbers(y)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--only", nargs="*", default=[])
    args = ap.parse_args()
    stored = json.loads(OUT.read_text())["cases"] if OUT.exists() else {}
    cases, worst, done, missing = dict(stored), 0.0, 0, []
    for key, f, a in tasks():
        if not all(w in key.split() for w in args.only):
            continue
        r = f(*a)
        done += 1
        old = numbers(stored.get(key, {}))
        if len(old) != len(numbers(r)):  # not stored, or stored with other contents
            missing.append(key)
        diff = max((abs(x - y) for x, y in zip(numbers(r), old)), default=0.0)
        worst = max(worst, diff if args.check else 0.0)
        print(f"{key:45s} {r.get('energy', 0.0):18.10f}  difference from the stored values {diff:.1e}", flush=True)
        cases[key] = r
        if not args.check:
            order = [k for k, _, _ in tasks()]
            OUT.write_text(json.dumps({"program": "PySCF " + rr.pyscf.__version__, "generated_by": "reference/pyscf_sextuple_reference.py",
                                       "cases": {k: cases[k] for k in order if k in cases}}, indent=1) + "\n")
    if args.check:
        print(f"{done} cases, largest difference: {worst:.1e}" + (f"; not in the stored file: {missing}" if missing else ""))
        return 0 if done and not missing and worst < 1e-7 else 1
    return 0 if done else 1


if __name__ == "__main__":
    raise SystemExit(main())
