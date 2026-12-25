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
    then RHF -> UHF or ROHF -> UHF): each step rotates the orbitals along the lowest eigenvector of the dense
    Hessian of the chosen kind with both signs, C exp(+-kappa) (PySCF's rotation of mf.stability(),
    stability._rotate_mo; RHF -> UHF rotates the alpha orbitals only, as rhf_external; ROHF -> UHF, which
    PySCF does not have, rotates the alpha and beta orbitals of the ROHF determinant by their blocks of the
    UHF eigenvector), converges an SCF from each, and keeps the lower solution (a tie within 1e-8 E_h keeps
    the first). ΨLab does the same since batch B2: the sign of an eigenvector is arbitrary, and the two signs
    can end at different solutions (NO2 ROHF/STO-3G at its ROMP2/STO-3G minimum, ROHF -> UHF:
    -201.3360269152 or -201.3302909584 E_h), so that with one sign ΨLab's path depended on the run.

The cases (28.0, batch B2 of docs/reviews/open-issues.md added the last ten):
  - the R-16 cases: NO2 UHF/STO-3G, O2 ROHF/6-31G, H2 UHF/cc-pVDZ and N2 RHF/6-31G at 4 bohr (unstable),
    H2O RHF/cc-pVDZ, the NH2 UHF/6-31G* minimum and the N atom ROHF/6-31G* (stable);
  - OI-09, the instabilities that CI reports, at the final geometries of the jobs (written to 10 decimals in
    angstrom; NO2 symmetrised to C2v, a change of 2e-10 bohr): O2 UHF/6-31G at the UMP2/6-31G minimum and
    NO2 ROHF/STO-3G at the ROMP2/STO-3G minimum (backend.yml, "Terminal version, 15.0"), O2 UHF/6-31G* at
    the UMP2/6-31G* minimum (the app's UI smoke test, ui_smoke.sh);
  - OI-10, the Davidson start where the lowest root lies in a small symmetry block of a large basis
    (symmetry blocks of the rotation parameters, D2h for O2 and N2, C2v for NO2): O2 ROHF/cc-pVTZ
    (ROHF -> ROHF in 41 of 473 parameters, ROHF -> UHF in 68 of 830), N2 RHF/cc-pVDZ at 4 bohr (RHF -> RHF
    in 11 of 147), NO2 UHF/cc-pVDZ (UHF -> UHF in 211 of 701), N2 RHF/cc-pVTZ at 4 bohr (RHF -> RHF in 29 of
    371, RHF -> UHF in 67 of 371), and the stable NO2 UHF/cc-pVTZ (UHF -> UHF in 529 of 1805), NO2
    ROHF/cc-pVTZ and O2 UHF/cc-pVTZ;
  - OH UHF/6-31G at R = 1.37 angstrom (OI-03, the section "oh"; not a case of the list): the UHF solution,
    its lowest eigenvalues (0 for the rotation of the Pi hole about the axis, then +0.206 E_h, a minimum) and
    the search for another stationary point from the ROHF orbitals (a Levenberg-Marquardt minimisation of
    |g|^2 with the exact Hessian), which ends at max |g| = 7e-3 E_h: no second UHF solution exists near the
    region where DIIS stalls. ΨLab's DIIS from its SAD guess does not converge there; the
    quadratically convergent SCF, to which it switches (29.0; 28.0: a second attempt with a level shift), reaches this solution.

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
    # OI-09: final geometries of the CI jobs (ΨLab 28.0 on Linux, 11 Dec 2026), as in the ΨLab inputs below
    if name == "O2-UMP2-6-31G":  # molecule = O2, basis = 6-31G, method = UMP2, job = opt+freq (RecalcFC=2, GEDIIS)
        return [("O", (0.0, 0.0, -0.6714037553)), ("O", (0.0, 0.0, 0.6714037553))]
    if name == "NO2-ROMP2-STO-3G":  # molecule = NO2, basis = STO-3G, method = MP2, reference = ROHF, job = opt+freq
        return [("N", (0.0, 0.0, 0.0834854766)), ("O", (1.1673051507, 0.0, -0.5070824409)),
                ("O", (-1.1673051507, 0.0, -0.5070824409))]
    if name == "O2-UMP2-6-31Gs":  # the smoke test: O2, 6-31G*, MP2 (UHF), opt+freq (RecalcFC=2, GEDIIS)
        return [("O", (0.0, 0.0, -0.6229766330)), ("O", (0.0, 0.0, 0.6229766330))]
    if name == "OH-1.37":  # OI-03
        return [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 1.37))]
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
    # OI-09
    ("O2 UHF/6-31G, UMP2/6-31G minimum", "O2-UMP2-6-31G", "6-31G", 3, "UHF",
     "molecule = custom\n* xyz 0 3\nO 0 0 -0.6714037553\nO 0 0 0.6714037553\n*\nbasis = 6-31G\nreference = UHF\n"),
    ("NO2 ROHF/STO-3G, ROMP2/STO-3G minimum", "NO2-ROMP2-STO-3G", "STO-3G", 2, "ROHF",
     "molecule = custom\n* xyz 0 2\nN 0 0 0.0834854766\nO 1.1673051507 0 -0.5070824409\nO -1.1673051507 0 -0.5070824409\n*\n"
     "basis = STO-3G\nreference = ROHF\n"),
    ("O2 UHF/6-31G*, UMP2/6-31G* minimum", "O2-UMP2-6-31Gs", "6-31G*", 3, "UHF",
     "molecule = custom\n* xyz 0 3\nO 0 0 -0.6229766330\nO 0 0 0.6229766330\n*\nbasis = 6-31G*\nreference = UHF\n"),
    # OI-10
    ("O2 ROHF/cc-pVTZ", "O2", "cc-pVTZ", 3, "ROHF", "molecule = O2\nbasis = cc-pVTZ\nreference = ROHF\n"),
    ("N2 RHF/cc-pVDZ, R = 4 bohr", "N2-4bohr", "cc-pVDZ", 1, "RHF", "molecule = custom\n* xyz 0 1\nN 0 0 0\nN 0 0 %.12f\n*\n"
     "basis = cc-pVDZ\n" % (4.0 * A)),
    ("NO2 UHF/cc-pVDZ", "NO2", "cc-pVDZ", 2, "UHF", "molecule = NO2\nbasis = cc-pVDZ\nreference = UHF\n"),
    ("N2 RHF/cc-pVTZ, R = 4 bohr", "N2-4bohr", "cc-pVTZ", 1, "RHF", "molecule = custom\n* xyz 0 1\nN 0 0 0\nN 0 0 %.12f\n*\n"
     "basis = cc-pVTZ\n" % (4.0 * A)),
    ("NO2 UHF/cc-pVTZ", "NO2", "cc-pVTZ", 2, "UHF", "molecule = NO2\nbasis = cc-pVTZ\nreference = UHF\n"),
    ("NO2 ROHF/cc-pVTZ", "NO2", "cc-pVTZ", 2, "ROHF", "molecule = NO2\nbasis = cc-pVTZ\nreference = ROHF\n"),
    ("O2 UHF/cc-pVTZ", "O2", "cc-pVTZ", 3, "UHF", "molecule = O2\nbasis = cc-pVTZ\nreference = UHF\n"),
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
    """The lowest eigenvalue and eigenvector of the operator op on R^n (built as a dense matrix), or None."""
    if n == 0:
        return None
    M = numpy.array([op(e) for e in numpy.eye(n)]).T
    w, v = numpy.linalg.eigh(0.5 * (M + M.T))
    return float(w[0]), v[:, 0]


def analysis(mf):
    """The lowest eigenvalue and eigenvector of every kind, ΨLab's normalisation (see the docstring); the
    vectors are in the parameter order of the operator (gen_g_hop_*, _gen_hop_rhf_external)."""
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


def values(an):
    return {k: (None if x is None else x[0]) for k, x in an.items()}


def eigenvalues(mf):
    """The lowest eigenvalue of every kind, ΨLab's normalisation (see the docstring)."""
    return values(analysis(mf))


def kind_of(mf):
    return "ROHF" if isinstance(mf, scf.rohf.ROHF) else ("UHF" if isinstance(mf, scf.uhf.UHF) else "RHF")


def rotated(mf, kind, v):
    """The SCF object and starting density for an SCF from the orbitals of mf rotated along v (one sign)."""
    rot = stability._rotate_mo
    if kind in ("RHF -> RHF", "ROHF -> ROHF"):
        return type(mf)(mf.mol), mf.make_rdm1(rot(mf.mo_coeff, mf.mo_occ, v), mf.mo_occ)
    u = scf.UHF(mf.mol)
    if kind == "UHF -> UHF":
        na = int((mf.mo_occ[0] > 0).sum() * (mf.mo_occ[0] == 0).sum())
        mo = (rot(mf.mo_coeff[0], mf.mo_occ[0], v[:na]), rot(mf.mo_coeff[1], mf.mo_occ[1], v[na:]))
        return u, u.make_rdm1(mo, mf.mo_occ)
    if kind == "RHF -> UHF":  # the alpha orbitals only, as stability.rhf_external and ΨLab
        occ = (mf.mo_occ > 0, mf.mo_occ > 0)
        return u, u.make_rdm1((rot(mf.mo_coeff, mf.mo_occ, v), mf.mo_coeff), occ)
    # ROHF -> UHF: the alpha and beta vir x occ blocks of the UHF eigenvector at the ROHF determinant
    occ = (mf.mo_occ > 0, mf.mo_occ == 2)
    nmo, mo, off = len(mf.mo_occ), [], 0
    for o in occ:
        nv, no = int((~o).sum()), int(o.sum())
        k = numpy.zeros((nmo, nmo))
        k[numpy.ix_(~o, o)] = v[off:off + nv * no].reshape(nv, no)
        off += nv * no
        mo.append(mf.mo_coeff @ newton_ah.expmat(k - k.T))
    return u, u.make_rdm1(mo, [o.astype(float) for o in occ])


def follow(mf, max_steps=4, an=None):
    """Follow the instabilities as ΨLab does (see the docstring); returns the steps, the last solution and its
    eigenvalues. `an`: the analysis of mf, if already known."""
    steps = []
    for _ in range(max_steps + 1):
        an = analysis(mf) if an is None else an
        ev = values(an)
        ref = kind_of(mf)
        unstable = {k: x for k, x in ev.items() if x is not None and x < THRESHOLD}
        if not unstable or len(steps) == max_steps:
            return steps, mf, ev
        internal = ref + " -> " + ref
        kind = internal if internal in unstable else min(unstable, key=unstable.get)
        v = an[kind][1]
        tried = []
        for sign in (1.0, -1.0):
            obj, dm = rotated(mf, kind, sign * v)
            try:
                tried.append(converge(obj, dm, 1e-7))
            except RuntimeError:
                tried.append(None)
        lower = [x is not None and x.e_tot < mf.e_tot - 1e-8 for x in tried]
        if not any(lower):
            raise RuntimeError("following did not lower the energy")
        keep = 1 if lower[1] and (not lower[0] or tried[1].e_tot < tried[0].e_tot - 1e-8) else 0
        new, other = tried[keep], tried[1 - keep]
        steps.append(dict(kind=kind, reference_after=kind_of(new), energy_after=float(new.e_tot),
                          # informational (not compared): the SCF from the other sign
                          energy_other_sign=None if other is None else float(other.e_tot)))
        mf, an = new, None
    return steps, mf, eigenvalues(mf)


def compute():
    cases = []
    for title, name, basis, mult, ref, text in CASES:
        mol = build(name, basis, mult)
        mf = converge(getattr(scf, ref)(mol))
        an = analysis(mf)
        ev = values(an)
        steps, last, last_ev = follow(mf, an=an)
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
            "program": "PySCF " + pyscf.__version__, "threshold": THRESHOLD, "cases": cases, "oh": oh_section()}


def dense_uhf(mf, mo_coeff, mo_occ):
    """The UHF orbital gradient (PySCF's scale) and the dense Hessian (ΨLab's normalisation, 2 h_op)."""
    fock = mf.get_fock(dm=mf.make_rdm1(mo_coeff, mo_occ))
    g, hop, _ = newton_ah.gen_g_hop_uhf(mf, mo_coeff, mo_occ, fock, with_symmetry=False)
    M = numpy.array([2.0 * hop(e).real for e in numpy.eye(g.size)]).T
    return g, 0.5 * (M + M.T)


def gradient_norm_search(mol, mo, occ, max_steps=400):
    """A stationary point of the UHF energy of any index near the orbitals mo: Levenberg-Marquardt minimisation
    of |g|^2 with the exact Hessian H (step -(H^2 + mu)^-1 H g in PySCF's rotation parameters). Ends at max |g|
    ~ 0 if a stationary point is reached, else at a local minimum of |g| > 0."""
    so = scf.UHF(mol).newton()
    g, H = dense_uhf(so, mo, occ)
    H = 0.5 * H  # h_op: the Hessian in the scale of g
    mu = 1e-2
    for _ in range(max_steps):
        if numpy.max(numpy.abs(g)) < 1e-10:
            break
        x = -numpy.linalg.solve(H @ H + mu * numpy.eye(g.size), H @ g)
        mo2 = so.rotate_mo(mo, so.update_rotate_matrix(x, occ))
        g2, H2 = dense_uhf(so, mo2, occ)
        if numpy.linalg.norm(g2) < numpy.linalg.norm(g):
            mo, g, H, mu = mo2, g2, 0.5 * H2, max(mu / 4, 1e-14)
        else:
            mu *= 8
            if mu > 1e8:
                break
    u = scf.UHF(mol)
    return dict(energy=float(u.energy_tot(u.make_rdm1(mo, occ))), max_gradient=float(numpy.max(numpy.abs(g))),
                s2=float(u.spin_square((mo[0][:, occ[0] > 0], mo[1][:, occ[1] > 0]))[0]),
                lowest_eigenvalues=[float(x) for x in numpy.linalg.eigvalsh(2.0 * H)[:3]])


def oh_section():
    """OI-03: OH UHF/6-31G at R = 1.37 angstrom. The UHF solution (PySCF's default guess; also reached from the
    SAD-like 'atom' guess) with its lowest UHF -> UHF eigenvalues, and the search for another stationary point
    from the ROHF orbitals, where the DIIS iterations of ΨLab (SAD guess) and of PySCF (huckel, 1e, sap guesses)
    stall without converging (ΨLab's switch to the quadratically convergent SCF reaches the solution)."""
    mol = build("OH-1.37", "6-31G", 2)
    mf = converge(scf.UHF(mol))
    _, M = dense_uhf(mf, mf.mo_coeff, mf.mo_occ)
    ro = converge(scf.ROHF(mol))
    occ = numpy.array([ro.mo_occ > 0, ro.mo_occ == 2], dtype=float)
    search = gradient_norm_search(mol, numpy.array([ro.mo_coeff, ro.mo_coeff]), occ)
    search["start"] = "ROHF orbitals, E = %.10f E_h" % ro.e_tot
    return dict(
        name="OH UHF/6-31G, R = 1.37 angstrom", nbf=mol.nao,
        input="molecule = custom\n* xyz 0 2\nO 0 0 0\nH 0 0 1.37\n*\nbasis = 6-31G\nreference = UHF\n",
        scan_input="molecule = custom\n* xyz 0 2\nO 0 0 0\nH 0 0 0.97\n*\nbasis = 6-31G\nreference = UHF\njob = scan\n"
                   "scan = 1 2 S 4 0.1\n",
        energy=float(mf.e_tot), s2=float(mf.spin_square()[0]),
        # [0]: the rotation of the Pi hole about the axis (zero), then the lowest curvature (a minimum)
        eigenvalues=[float(x) for x in numpy.linalg.eigvalsh(M)[:3]],
        search=search)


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
        oh = doc["oh"]
        print(f"{oh['name']}: E = {oh['energy']:.10f}, <S^2> = {oh['s2']:.6f}, lowest eigenvalues {oh['eigenvalues']}; "
              f"search from the ROHF orbitals: max |g| = {oh['search']['max_gradient']:.1e}, E = {oh['search']['energy']:.10f}")
        return 0
    stored = json.loads(OUT.read_text())
    bad = 0
    if [c["name"] for c in doc["cases"]] != [c["name"] for c in stored["cases"]]:  # zip() would stop at the shorter list
        print("MISMATCH case list", len(doc["cases"]), len(stored["cases"]))
        bad += 1
    new, old = doc["oh"], stored.get("oh")
    if old is None or abs(new["energy"] - old["energy"]) > 1e-9 or \
            any(abs(a - b) > 1e-8 for a, b in zip(new["eigenvalues"], old["eigenvalues"])) or \
            not (new["search"]["max_gradient"] > 1e-3 and old["search"]["max_gradient"] > 1e-3) or \
            abs(new["search"]["energy"] - old["search"]["energy"]) > 1e-6:
        print("MISMATCH", new["name"], new["energy"], new["eigenvalues"], new["search"], old)
        bad += 1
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
