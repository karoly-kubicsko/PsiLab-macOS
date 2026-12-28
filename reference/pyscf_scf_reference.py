#!/usr/bin/env python3
"""Reference values for the SCF algorithms of ΨLab 29.0 (EDIIS + DIIS, the quadratically convergent SCF and the switch to it),
computed with PySCF from the same basis-set files (basis/*.gbs).

A difficult SCF problem has several solutions, and which one an algorithm finds depends on its path. So the reference of a case
is the list of the solutions that PySCF finds: from its four start densities, from the orbitals of the same molecule with
shorter or longer bonds and from randomly rotated orbitals (fixed seed), with DIIS, EDIIS (scf.EDIIS) and the second-order
solver (mf.newton()). Each solution is polished with the second-order solver to an orbital gradient of 1e-8, and its lowest
eigenvalue of the orbital Hessian inside the same kind of determinant is given (RHF, UHF or ROHF; pyscf.soscf.newton_ah, exact
diagonalisation). Only solutions that six searches with
tiny shifts of the atoms all find are kept. ΨLab must end at one of them (backend/tests/test_scf_convergence.cpp).

Published energies of the papers that the algorithms come from, for comparison:
  acetaldehyde, RHF/6-31G(d): -152.914325877 E_h (K. N. Kudin, G. E. Scuseria, E. Cances, J. Chem. Phys. 116, 8255 (2002),
    Fig. 1). The paper gives no coordinates, only that the geometry was optimised with RHF/6-31G(d,p). Its energy belongs to
    the rotational transition state (the C-H bond in the plane is anti to C=O); the geometry below is this stationary point,
    optimised with PySCF (largest gradient element 6e-8);
  cadmium(II)-imidazole, RHF/3-21G: -5663.14338 E_h (A. J. Garza, G. E. Scuseria, J. Chem. Phys. 137, 054110 (2012), Fig. 1,
    computed with Gaussian; the basis set of the Basis Set Exchange is that of Gaussian), -5663.1433914 E_h (X. Hu, W. Yang,
    J. Chem. Phys. 132, 054109 (2010), Fig. 3; PySCF's own 3-21G gives this value). The coordinates are those of the ADIIS
    example of the Q-Chem manual (https://manual.q-chem.com/6.2/sub_adiis.html).
SiH4 with three bonds of 1.48 and one of 4.00 angstrom is a test case of A. J. Garza, G. E. Scuseria, J. Chem. Phys. 137,
054110 (2012) (there with density functionals).

Usage (needs: pip install pyscf):
  python3 reference/pyscf_scf_reference.py           # -> backend/tests/data/scf_reference.json
  python3 reference/pyscf_scf_reference.py --check   # recompute and compare
"""
import argparse
import json
import math
import multiprocessing
import os
import pathlib
import sys

# four processes (compute) with one thread each: faster than threads for these small molecules
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy  # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pyscf_rhf_reference as rr  # noqa: E402
import pyscf  # noqa: E402
from pyscf import gto, scf  # noqa: E402
from pyscf.gto.basis import parse_gaussian  # noqa: E402
from pyscf.soscf import newton_ah  # noqa: E402

OUT = rr.ROOT / "backend" / "tests" / "data" / "scf_reference.json"
DATA = OUT.parent
A = rr.BOHR_IN_ANGSTROM


def diatomic(a, b, r):
    return [(a, (0.0, 0.0, 0.0)), (b, (0.0, 0.0, r))]


def bent(center, end, r, angle):
    h = math.radians(0.5 * angle)
    return [(center, (0.0, 0.0, 0.0)), (end, (r * math.sin(h), 0.0, r * math.cos(h))), (end, (-r * math.sin(h), 0.0, r * math.cos(h)))]


def ring(n, side):
    radius = side / (2.0 * math.sin(math.pi / n))
    return [("H", (radius * math.cos(2.0 * math.pi * k / n), radius * math.sin(2.0 * math.pi * k / n), 0.0)) for k in range(n)]


def silane():
    t = math.acos(-1.0 / 3.0)
    return [("Si", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 4.0))] + [
        ("H", (1.48 * math.sin(t) * math.cos(p), 1.48 * math.sin(t) * math.sin(p), 1.48 * math.cos(t)))
        for p in (0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0)]


ACETALDEHYDE = [("C", (1.50922715, 0.0, 0.0)), ("C", (0.0, 0.0, 0.0)), ("O", (-0.64970323, 0.99447488, 0.0)),
                ("H", (-0.49115764, -0.97997015, 0.0)), ("H", (1.91357137, -1.00489424, 0.0)),
                ("H", (1.86703445, 0.53080380, 0.87582391)), ("H", (1.86703445, 0.53080380, -0.87582391))]
CADMIUM = [("Cd", (0.0, 0.0, 0.0)), ("N", (0.0, 0.0, -2.260001)), ("N", (-0.685444, 0.0, -4.348035)),
           ("C", (0.676053, 0.0, -4.385069)), ("C", (1.085240, 0.0, -3.091231)), ("C", (-1.044752, 0.0, -3.060220)),
           ("H", (1.231530, 0.0, -5.300759)), ("H", (2.088641, 0.0, -2.711077)), ("H", (-2.068750, 0.0, -2.726515)),
           ("H", (-1.313170, 0.0, -5.174718))]

# name, atoms (angstrom), charge, multiplicity, reference, basis, what the test expects of diis with the switch to QC:
# "switch" (the ordinary SCF stalls or reaches 32 iterations), "ordinary", or "either" (it depends on the last bits of the arithmetic:
# F needs about 32 iterations; for the ring of 5 H atoms DIIS finds a solution by chance in some runs)
CASES = [
    ("N2 RHF/6-31G*", diatomic("N", "N", 1.10), 0, 1, "RHF", "6-31G*", "ordinary"),
    ("CO RHF/6-31G*", diatomic("C", "O", 1.13), 0, 1, "RHF", "6-31G*", "ordinary"),
    ("CO2 RHF/6-31G*", bent("C", "O", 1.16, 180.0), 0, 1, "RHF", "6-31G*", "ordinary"),
    ("NO+ RHF/6-31G*", diatomic("N", "O", 1.06), 1, 1, "RHF", "6-31G*", "ordinary"),
    ("NO UHF/6-31G*", diatomic("N", "O", 1.15), 0, 2, "UHF", "6-31G*", "ordinary"),
    ("NO2 ROHF/6-31G*", bent("N", "O", 1.19, 134.0), 0, 2, "ROHF", "6-31G*", "ordinary"),
    ("H2O RHF/cc-pVDZ", bent("O", "H", 0.96, 104.5), 0, 1, "RHF", "cc-pVDZ", "ordinary"),
    ("NH2 UHF/cc-pVDZ", bent("N", "H", 1.02, 103.0), 0, 2, "UHF", "cc-pVDZ", "ordinary"),
    ("SiH4 RHF/6-31G*, one bond of 4.00 angstrom", silane(), 0, 1, "RHF", "6-31G*", "ordinary"),
    ("B UHF/6-31G*", [("B", (0.0, 0.0, 0.0))], 0, 2, "UHF", "6-31G*", "ordinary"),
    ("C UHF/6-31G*", [("C", (0.0, 0.0, 0.0))], 0, 3, "UHF", "6-31G*", "ordinary"),
    ("N ROHF/6-31G*", [("N", (0.0, 0.0, 0.0))], 0, 4, "ROHF", "6-31G*", "ordinary"),
    ("O ROHF/cc-pVDZ", [("O", (0.0, 0.0, 0.0))], 0, 3, "ROHF", "cc-pVDZ", "ordinary"),
    ("F UHF/cc-pVDZ", [("F", (0.0, 0.0, 0.0))], 0, 2, "UHF", "cc-pVDZ", "either"),
    ("CO RHF/STO-3G, 2.26 angstrom", diatomic("C", "O", 2.26), 0, 1, "RHF", "STO-3G", "switch"),
    ("BeO RHF/6-31G, 3.99 angstrom", diatomic("Be", "O", 3.99), 0, 1, "RHF", "6-31G", "switch"),
    ("OH UHF/6-31G, 1.37 angstrom", diatomic("O", "H", 1.37), 0, 2, "UHF", "6-31G", "switch"),
    ("NO UHF/STO-3G, 1.15 angstrom", diatomic("N", "O", 1.15), 0, 2, "UHF", "STO-3G", "switch"),
    ("ring of 5 H atoms UHF/STO-3G, 3.00 angstrom", ring(5, 3.0), 0, 2, "UHF", "STO-3G", "either"),
    ("CO+ ROHF/6-31G, 1.68 angstrom", diatomic("C", "O", 1.68), 1, 2, "ROHF", "6-31G", "switch"),
    ("SO ROHF/6-31G, 2.22 angstrom", diatomic("S", "O", 2.22), 0, 3, "ROHF", "6-31G", "switch"),
    ("CN ROHF/STO-3G, 1.755 angstrom", diatomic("C", "N", 1.755), 0, 2, "ROHF", "STO-3G", "switch"),
    # from the core Hamiltonian, as in the papers
    ("acetaldehyde RHF/6-31G*", ACETALDEHYDE, 0, 1, "RHF", "6-31G*", "ordinary"),
    ("cadmium(II)-imidazole RHF/3-21G", CADMIUM, 2, 1, "RHF", "3-21G", "switch"),
]
CORE_GUESS = ("acetaldehyde RHF/6-31G*", "cadmium(II)-imidazole RHF/3-21G")
PUBLISHED = {"acetaldehyde RHF/6-31G*": -152.914325877, "cadmium(II)-imidazole RHF/3-21G": -5663.14338}


def build(atoms, charge, multiplicity, basis):
    path = DATA / "3-21g" / "6-31gs.gbs" if basis == "3-21G" else rr.BASIS_DIR / (basis.lower().replace("*", "s") + ".gbs")
    bas = {s: parse_gaussian.load(str(path), s) for s, _ in atoms}
    cart = basis.startswith(("6-31", "3-21"))  # ΨLab: Cartesian d functions (6D)
    return gto.M(atom=[[s, tuple(c / A for c in xyz)] for s, xyz in atoms], basis=bas, unit="Bohr", cart=cart, charge=charge,
                 spin=multiplicity - 1, verbose=0)


def mean_field(mol, reference):
    return {"RHF": scf.RHF, "UHF": scf.UHF, "ROHF": scf.ROHF}[reference](mol)


def lowest_eigenvalue(mf):
    """Lowest eigenvalue of the orbital Hessian inside the kind of the determinant, normalised as in ΨLab."""
    if isinstance(mf, scf.uhf.UHF):
        op = newton_ah.gen_g_hop_uhf
    elif isinstance(mf, scf.rohf.ROHF):
        op = newton_ah.gen_g_hop_rohf
    else:
        op = newton_ah.gen_g_hop_rhf
    g, h_op, _ = op(mf, mf.mo_coeff, mf.mo_occ)
    n = g.size
    if n == 0 or n > 500:
        return None
    H = numpy.array([2.0 * numpy.asarray(h_op(e)).ravel() for e in numpy.eye(n)])
    return float(numpy.linalg.eigvalsh(0.5 * (H + H.T))[0])


def polish(mol, reference, mo, occ):
    """The second-order solver from given orbitals; None if it does not converge."""
    mf = mean_field(mol, reference).newton()
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-12, 1e-8, 40
    try:
        mf.kernel(mo, occ)
    except Exception:  # noqa: BLE001 (a random start can fail)
        return None
    g = mf.get_grad(mf.mo_coeff, mf.mo_occ)
    return mf if g.size == 0 or numpy.max(numpy.abs(g)) < 1e-6 else None


def rescaled(mol, reference, factor):
    """Orbitals of the molecule with all distances scaled by the factor, orthonormalised at the geometry of mol."""
    small = mol.copy()
    small.set_geom_(mol.atom_coords() * factor, unit="Bohr")
    mf = mean_field(small, reference)
    mf.conv_tol, mf.max_cycle = 1e-9, 60
    mf.kernel()
    s = mol.intor("int1e_ovlp")

    def orthonormal(c):
        w, v = numpy.linalg.eigh(c.T @ s @ c)
        return c @ (v / numpy.sqrt(w)) @ v.T
    mo = numpy.array([orthonormal(c) for c in mf.mo_coeff]) if reference == "UHF" else orthonormal(mf.mo_coeff)
    return mo, mf.mo_occ


def solutions(mol, reference, starts):
    """The distinct solutions as (energy, lowest eigenvalue), lowest first."""
    found = {}

    def add(mf):
        if mf is None:
            return
        for e in found:
            if abs(e - mf.e_tot) < 1e-8:
                return
        plain = mean_field(mol, reference)
        plain.mo_coeff, plain.mo_occ, plain.mo_energy = mf.mo_coeff, mf.mo_occ, mf.mo_energy
        found[float(mf.e_tot)] = lowest_eigenvalue(plain)

    rng = numpy.random.default_rng(29)
    first = None
    for guess in ("minao", "atom", "1e", "huckel"):
        dm = mean_field(mol, reference).get_init_guess(key=guess)
        for diis in (scf.CDIIS, scf.EDIIS):
            mf = mean_field(mol, reference)
            mf.DIIS, mf.conv_tol, mf.max_cycle = diis, 1e-9, 60
            mf.kernel(dm)
            add(polish(mol, reference, mf.mo_coeff, mf.mo_occ))
            first = first or (mf.mo_coeff, mf.mo_occ)
        if len(starts) and guess == "atom":
            break
    for factor in (1.2, 0.9, 0.8, 0.7, 0.6) if len(starts) else ():
        add(polish(mol, reference, *rescaled(mol, reference, factor)))
    for scale in starts:
        def rotated(c):
            n = c.shape[1]
            k = numpy.triu(rng.normal(size=(n, n)) * scale, 1)
            w, v = numpy.linalg.eigh(1j * (k - k.T))
            return c @ ((v * numpy.exp(-1j * w)) @ v.conj().T).real
        mo = numpy.array([rotated(c) for c in first[0]]) if reference == "UHF" else rotated(first[0])
        add(polish(mol, reference, mo, first[1]))
    return [{"energy": round(e, 10), "lowest_eigenvalue": None if found[e] is None else round(found[e], 6)} for e in sorted(found)]


def one(definition, repeat=False):
    """repeat: the search is repeated with the atoms moved by up to 1e-13 angstrom, and only the solutions that every run finds
    are kept. High saddle points are found only by chance, depending on the last bits of the arithmetic."""
    name, atoms, charge, multiplicity, reference, basis, expected = definition
    mol = build(atoms, charge, multiplicity, basis)
    starts = [] if expected == "ordinary" or len(atoms) == 1 or basis == "3-21G" else [0.1, 0.2, 0.3] * 3
    s = solutions(mol, reference, starts)
    if repeat and len(s) > 1:
        for seed in range(1, 6):
            rng = numpy.random.default_rng(seed)
            moved = [(a, tuple(x + 1e-13 * rng.uniform(-1.0, 1.0) for x in xyz)) for a, xyz in atoms]
            again = [x["energy"] for x in solutions(build(moved, charge, multiplicity, basis), reference, starts)]
            s = [x for x in s if min(abs(x["energy"] - y) for y in again) < 1e-8]
    case = {"name": name, "atoms": [[a, *xyz] for a, xyz in atoms], "charge": charge, "multiplicity": multiplicity,
            "reference": reference, "basis": basis, "expected": expected, "functions": int(mol.nao), "solutions": s}
    if name in CORE_GUESS:
        case["guess"] = "core"
    if name in PUBLISHED:
        case["published"] = PUBLISHED[name]
    print(f"{name}: " + ", ".join(f"{x['energy']:.8f} ({x['lowest_eigenvalue']})" for x in s[:8]), flush=True)
    return case


def compute(repeat):
    with multiprocessing.Pool(4) as pool:
        return pool.starmap(one, [(c, repeat) for c in CASES], chunksize=1)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    cases = compute(repeat=not a.check)
    if not a.check:
        OUT.write_text(json.dumps({"program": f"PySCF {pyscf.__version__}", "cases": cases}, indent=1) + "\n")
        print("wrote", OUT)
        return
    old = json.loads(OUT.read_text())["cases"]
    bad = len(old) != len(cases)
    for o, n in zip(old, cases):
        if o["name"] != n["name"]:
            bad = True
            print(f"DIFFERS {o['name']}: {n['name']}")
            continue
        # every solution of the file must be found again, because ΨLab may end at any of them (new ones are only reported)
        for s in o["solutions"]:
            d = min((abs(s["energy"] - x["energy"]), k) for k, x in enumerate(n["solutions"]))
            if d[0] > 1e-8:
                bad = True
                print(f"DIFFERS {o['name']}: the solution {s['energy']:.10f} E_h was not found (nearest: {d[0]:.1e} E_h away)")
                continue
            v, w = s["lowest_eigenvalue"], n["solutions"][d[1]]["lowest_eigenvalue"]
            if (v is None) != (w is None) or (v is not None and abs(v - w) > 1e-4):
                bad = True
                print(f"DIFFERS {o['name']}, {s['energy']:.10f} E_h: lowest eigenvalue {w} instead of {v}")
        for x in n["solutions"]:
            if min(abs(s["energy"] - x["energy"]) for s in o["solutions"]) > 1e-8:
                print(f"note: {o['name']}: another solution, {x['energy']:.10f} E_h")
    print("differences" if bad else "every solution was found again, within 1e-8 E_h")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
