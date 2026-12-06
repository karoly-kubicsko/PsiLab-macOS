#!/usr/bin/env python3
"""Reference values for the SCF stability analysis of ΨLab 28.0 (review of 27.0, R-16), computed with
PySCF from the same basis-set files (basis/*.gbs) at ΨLab's geometries.

For every case:
  - the SCF energy that ΨLab converges to (PySCF's default guess reaches the same solution);
  - the lowest eigenvalue of the orbital Hessian of every kind, from the exact diagonalisation of
    PySCF's own Hessian-vector products (pyscf.soscf.newton_ah: gen_g_hop_rhf, gen_g_hop_uhf,
    gen_g_hop_rohf, and pyscf.scf.stability._gen_hop_rhf_external), in ΨLab's normalisation:
      RHF -> RHF    2 h_op of gen_g_hop_rhf (as stability.rhf_internal)
      RHF -> UHF    4 x the RHF -> UHF operator of stability.rhf_external (PySCF reports (A + B)_triplet;
                    ΨLab rotates both spins by +-kappa, the second derivative is 4 (A + B)_triplet)
      UHF -> UHF    2 h_op of gen_g_hop_uhf (as stability.uhf_internal)
      ROHF -> ROHF  2 h_op of gen_g_hop_rohf (as stability.rohf_internal)
      ROHF -> UHF   2 h_op of gen_g_hop_uhf at the ROHF determinant (PySCF has no rohf_external)
  - the solutions reached by following the instabilities as ΨLab does (internal instabilities first,
    then RHF -> UHF), each step with PySCF's mf.stability() rotation (stability.rhf_internal,
    rhf_external, uhf_internal, rohf_internal) and an SCF converged from the rotated orbitals.

Usage (needs: pip install pyscf):
  python3 reference/pyscf_stability_reference.py           # -> backend/tests/data/stability_reference.json
  python3 reference/pyscf_stability_reference.py --check   # recompute and compare
"""
import argparse
import json
import math
import pathlib
import sys

import numpy

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pyscf_rhf_reference as rr  # noqa: E402
import pyscf  # noqa: E402
from pyscf import gto, scf  # noqa: E402
from pyscf.gto.basis import parse_gaussian  # noqa: E402
from pyscf.scf import stability  # noqa: E402
from pyscf.soscf import newton_ah  # noqa: E402

OUT = rr.ROOT / "backend" / "tests" / "data" / "stability_reference.json"
A = rr.BOHR_IN_ANGSTROM
THRESHOLD = -1.0e-5  # an eigenvalue below this is an instability (as in PySCF and ΨLab)


def geometry(name):
    """Atoms (symbol, angstrom) at ΨLab's geometries."""
    if name == "NO2":  # the preset: r = 1.1934 A, O-N-O = 134.1 degrees
        r, half = 1.1934, 0.5 * 134.1 * math.pi / 180.0
        return [("N", (0.0, 0.0, 0.0)), ("O", (r * math.sin(half), 0.0, -r * math.cos(half))),
                ("O", (-r * math.sin(half), 0.0, -r * math.cos(half)))]
    if name == "O2":  # the preset: r_e = 1.20752 A
        return [("O", (0.0, 0.0, 0.0)), ("O", (0.0, 0.0, 1.20752))]
    if name == "H2-4bohr":
        return [("H", (0.0, 0.0, -2.0 * A)), ("H", (0.0, 0.0, 2.0 * A))]
    if name == "N2-4bohr":
        return [("N", (0.0, 0.0, 0.0)), ("N", (0.0, 0.0, 4.0 * A))]
    if name == "H2O":  # R = 0.9572 A, H-O-H = 104.52 degrees
        half = 0.5 * 104.52 * math.pi / 180.0
        return [("O", (0.0, 0.0, 0.0)), ("H", (0.9572 * math.sin(half), 0.0, 0.9572 * math.cos(half))),
                ("H", (-0.9572 * math.sin(half), 0.0, 0.9572 * math.cos(half)))]
    if name == "NH2":  # the UHF/6-31G* minimum of the review, Appendix A.3
        return [("N", (0.0011334408, -0.0009592578, -0.0000511175)), ("H", (1.0126780154, 0.0445431254, 0.0002459990)),
                ("H", (-0.2938114563, 0.9664161324, 0.0498051185))]
    if name == "N":
        return [("N", (0.0, 0.0, 0.0))]
    raise ValueError(name)


# name, molecule, basis, multiplicity, reference, ΨLab input (text), expected stable
CASES = [
    ("NO2 UHF/STO-3G", "NO2", "STO-3G", 2, "UHF", "molecule = NO2\nbasis = STO-3G\nreference = UHF\n"),
    ("O2 ROHF/6-31G", "O2", "6-31G", 3, "ROHF", "molecule = O2\nbasis = 6-31G\nreference = ROHF\n"),
    ("H2 UHF/cc-pVDZ, R = 4 bohr", "H2-4bohr", "cc-pVDZ", 1, "UHF",
     "molecule = H2\nR = 4 bohr\nbasis = cc-pVDZ\nreference = UHF\n"),
    ("N2 RHF/6-31G, R = 4 bohr", "N2-4bohr", "6-31G", 1, "RHF", "molecule = custom\n* xyz 0 1\nN 0 0 0\nN 0 0 %.12f\n*\n"
     "basis = 6-31G\n" % (4.0 * A)),
    ("H2O RHF/cc-pVDZ", "H2O", "cc-pVDZ", 1, "RHF", "molecule = H2O\nbasis = cc-pVDZ\nR = 0.9572 angstrom\nangle = 104.52\n"),
    ("NH2 UHF/6-31G*", "NH2", "6-31G*", 2, "UHF",
     "molecule = custom\n* xyz 0 2\nN 0.0011334408 -0.0009592578 -0.0000511175\nH 1.0126780154 0.0445431254 "
     "0.0002459990\nH -0.2938114563 0.9664161324 0.0498051185\n*\nbasis = 6-31G*\nreference = UHF\n"),
    ("N ROHF/6-31G*", "N", "6-31G*", 4, "ROHF", "molecule = N\nbasis = 6-31G*\nreference = ROHF\n"),
]


def basis_file(basis):
    return rr.BASIS_DIR / (basis.lower().replace("*", "s").replace("+", "p") + ".gbs")


def build(name, basis, multiplicity):
    at = geometry(name)
    path = basis_file(basis)
    bas = {s: parse_gaussian.load(str(path), s) for s, _ in at}
    cart = basis.startswith("6-31") and "*" in basis  # ΨLab: Cartesian d (6D) in the 6-31G family
    return gto.M(atom=[[s, tuple(c / A for c in xyz)] for s, xyz in at], basis=bas, unit="Bohr", cart=cart,
                 spin=multiplicity - 1, verbose=0)


# Largest orbital-gradient element accepted for an SCF that its solver does not flag as converged (below).
GRAD_ACCEPT = 1e-6


def max_gradient(mf):
    """Largest orbital-gradient element of the solution held by mf (not the solver's own flag)."""
    return float(numpy.max(numpy.abs(mf.get_grad(mf.mo_coeff, mf.mo_occ))))


def converge(mf, dm=None, grad=1e-8):
    # The SCFs started from rotated orbitals can end on saddle points (N2 at 4 bohr: the first UHF solution is
    # unstable itself). DIIS and the second-order solver then stall at an orbital gradient of 1e-8 to 1e-7, and
    # whether they reach conv_tol_grad depends on the summation order, i.e. on the number of OpenMP threads.
    # Such a solution is accepted when its largest orbital-gradient element is below GRAD_ACCEPT: the energy
    # error is then of the order of (1e-6)^2 / |eigenvalue| < 1e-10 E_h.
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = grad
    mf.max_cycle = 500
    mf.kernel(dm)
    if mf.converged:
        return mf
    if dm is None:
        raise RuntimeError("PySCF SCF did not converge")
    if max_gradient(mf) < GRAD_ACCEPT:
        return mf
    # DIIS stalls farther from the solution: finish with the second-order solver from the last density
    e_diis, cls = mf.e_tot, type(mf)
    so = mf.newton()
    so.conv_tol = 1e-12
    so.conv_tol_grad = grad
    so.kernel(mf.make_rdm1())
    if not (so.converged or max_gradient(so) < GRAD_ACCEPT) or abs(so.e_tot - e_diis) > 1e-6:
        raise RuntimeError("the second-order solver did not converge to the same solution")
    plain = cls(mf.mol)  # a plain SCF object at the converged density (one or two iterations)
    plain.conv_tol = 1e-12
    plain.conv_tol_grad = grad
    plain.max_cycle = 500
    plain.kernel(so.make_rdm1())
    if not (plain.converged or max_gradient(plain) < GRAD_ACCEPT) or abs(plain.e_tot - so.e_tot) > 1e-8:
        raise RuntimeError("PySCF SCF did not converge")
    return plain


def dense_lowest(op, n):
    if n == 0:
        return None
    M = numpy.array([op(e) for e in numpy.eye(n)]).T
    return float(numpy.linalg.eigvalsh(0.5 * (M + M.T))[0])


def eigenvalues(mf):
    """The lowest eigenvalue of every kind, ΨLab's normalisation (see the docstring)."""
    out = {}
    if isinstance(mf, scf.rohf.ROHF):
        g, hop, _ = newton_ah.gen_g_hop_rohf(mf, mf.mo_coeff, mf.mo_occ, with_symmetry=False)
        out["ROHF -> ROHF"] = dense_lowest(lambda x: 2.0 * hop(x).real, g.size)
        occ = (mf.mo_occ > 0, mf.mo_occ == 2)
        f = mf.get_fock()
        fock = numpy.array((f.focka, f.fockb))  # the alpha and beta Fock matrices of the ROHF determinant
        ug, uhop, _ = newton_ah.gen_g_hop_uhf(scf.UHF(mf.mol), (mf.mo_coeff,) * 2, occ, fock, with_symmetry=False)
        out["ROHF -> UHF"] = dense_lowest(lambda x: 2.0 * uhop(x).real, ug.size)
    elif isinstance(mf, scf.uhf.UHF):
        g, hop, _ = newton_ah.gen_g_hop_uhf(mf, mf.mo_coeff, mf.mo_occ, with_symmetry=False)
        out["UHF -> UHF"] = dense_lowest(lambda x: 2.0 * hop(x).real, g.size)
    else:
        g, hop, _ = newton_ah.gen_g_hop_rhf(mf, mf.mo_coeff, mf.mo_occ, with_symmetry=False)
        out["RHF -> RHF"] = dense_lowest(lambda x: 2.0 * hop(x).real, g.size)
        _, _, hop2, hdiag2 = stability._gen_hop_rhf_external(mf, with_symmetry=False)
        out["RHF -> UHF"] = dense_lowest(lambda x: 4.0 * hop2(x), hdiag2.size)
    return out


def kind_of(mf):
    return "ROHF" if isinstance(mf, scf.rohf.ROHF) else ("UHF" if isinstance(mf, scf.uhf.UHF) else "RHF")


def follow(mf, max_steps=4):
    """Follow the instabilities as ΨLab does; returns the steps and the last solution."""
    steps = []
    for _ in range(max_steps + 1):
        ev = eigenvalues(mf)
        ref = kind_of(mf)
        unstable = {k: v for k, v in ev.items() if v is not None and v < THRESHOLD}
        if not unstable or len(steps) == max_steps:
            return steps, mf, ev
        internal = ref + " -> " + ref
        if internal in unstable:
            fn = {"RHF": stability.rhf_internal, "UHF": stability.uhf_internal, "ROHF": stability.rohf_internal}[ref]
            mo, stable = fn(mf, return_status=True)
            new = converge(type(mf)(mf.mol), mf.make_rdm1(mo, mf.mo_occ), 1e-7)
            kind = internal
        elif ref == "RHF":
            mo, stable = stability.rhf_external(mf, return_status=True)
            u = scf.UHF(mf.mol)
            new = converge(u, u.make_rdm1(mo, (mf.mo_occ > 0, mf.mo_occ > 0)), 1e-7)
            kind = "RHF -> UHF"
        else:
            raise NotImplementedError("ROHF -> UHF following (PySCF has no rohf_external)")
        if new.e_tot > mf.e_tot - 1e-8:
            raise RuntimeError("following did not lower the energy")
        steps.append(dict(kind=kind, reference_after=kind_of(new), energy_after=float(new.e_tot)))
        mf = new
    return steps, mf, eigenvalues(mf)


def compute():
    cases = []
    for title, name, basis, mult, ref, text in CASES:
        mol = build(name, basis, mult)
        mf = converge(getattr(scf, ref)(mol))
        ev = eigenvalues(mf)
        steps, last, last_ev = follow(mf)
        cases.append(dict(
            name=title, input=text, nbf=mol.nao, reference=ref, energy=float(mf.e_tot),
            eigenvalues=ev, stable=all(v is None or v >= THRESHOLD for v in ev.values()),
            steps=steps, lowest_reference=kind_of(last), lowest_energy=float(last.e_tot),
            # lowest_eigenvalues: at the last solution, informational (not compared: the following SCFs are
            # converged to an orbital gradient of 1e-7, which leaves these eigenvalues uncertain by about 1e-7)
            lowering_mEh=(float(mf.e_tot) - float(last.e_tot)) * 1e3, lowest_eigenvalues=last_ev,
            lowest_rhf_energy=min([float(mf.e_tot)] + [s["energy_after"] for s in steps if s["reference_after"] == ref])))
    return {"description": "SCF stability analysis (ΨLab 28.0, R-16): SCF energies, lowest orbital-Hessian eigenvalues "
                           "of every kind (E_h, ΨLab's normalisation) and the solutions reached by following the "
                           "instabilities, from PySCF with the same basis-set files",
            "program": "PySCF " + pyscf.__version__, "threshold": THRESHOLD, "cases": cases}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="recompute and compare with the stored file")
    args = ap.parse_args()
    doc = compute()
    if not args.check:
        OUT.write_text(json.dumps(doc, indent=1) + "\n")
        print("wrote", OUT)
        for c in doc["cases"]:
            print(f"{c['name']:28s} E = {c['energy']:.10f}  lowest {c['lowest_reference']} {c['lowest_energy']:.10f}"
                  f"  ({c['lowering_mEh']:.3f} mE_h)  {c['eigenvalues']}")
        return 0
    stored = json.loads(OUT.read_text())
    bad = 0
    for new, old in zip(doc["cases"], stored["cases"]):
        for key in ("energy", "lowest_energy"):
            if abs(new[key] - old[key]) > 1e-9:
                print("MISMATCH", new["name"], key, new[key], old[key])
                bad += 1
        for k, v in new["eigenvalues"].items():
            if (v is None) != (old["eigenvalues"][k] is None) or (v is not None and abs(v - old["eigenvalues"][k]) > 1e-8):
                print("MISMATCH", new["name"], k, v, old["eigenvalues"][k])
                bad += 1
        if [s["kind"] for s in new["steps"]] != [s["kind"] for s in old["steps"]]:
            print("MISMATCH", new["name"], "steps")
            bad += 1
    print("stability reference: %d cases, %d mismatches" % (len(doc["cases"]), bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
