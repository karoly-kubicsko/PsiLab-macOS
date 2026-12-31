#!/usr/bin/env python3
"""Independent Full-CI reference energies for ΨLab 3.0, computed with PySCF.

Same molecules, geometries, basis files and linear-dependency threshold as
reference/pyscf_rhf_reference.py; all electrons are correlated (no frozen core), and the
CI uses the canonical RHF orbitals (the FCI energy does not depend on that choice).
LiH: PySCF's determinant Full-CI solver fci.direct_spin0 (singlet ground state).
H2: coupled cluster with singles and doubles (CCSD), which is exact - identical to Full-CI -
for two electrons; PySCF's determinant solver is impractically slow with 160 orbitals.

29.0: "lowest_states", the lowest energy of a given spin over all spatial symmetries, for open and closed shells
(STO-3G, two cases in 6-31G). ΨLab must find it with RHF, UHF and ROHF orbitals; until 28.0 it found the lowest state of one
symmetry only. No SCF is needed here, because the Full-CI energy does not depend on the orbitals: these
are the (symmetry-adapted) eigenvectors of the core Hamiltonian. Up to 5000 determinants the whole
Hamiltonian matrix is diagonalised; larger spaces are solved separately for every irreducible representation of the
largest Abelian subgroup (fci.direct_spin1_symm, three roots each, with a penalty for other spins).

29.0 (review of 29.0, F29-05): "stretched_states", the same for molecules with several stretched or broken bonds, where an
iteration that starts from one determinant easily misses the ground state, and for nearly free atoms with up to 14
states within 1e-5 E_h. All H clusters are small enough for the whole matrix, so none of these references depends on an
iterative search, and N2 is diagonalised completely in every representation. The number of states of the spin within 1e-5 E_h of the lowest one is stored too.

Usage:
  python3 reference/pyscf_fci_reference.py                   # -> backend/tests/data/fci_reference.json
  python3 reference/pyscf_fci_reference.py --stretched       # only "stretched_states", the other cases stay as stored
  python3 reference/pyscf_fci_reference.py --check --max-det 300000 --max-orbitals 100
"""
import argparse
import json
import math
import time
import pathlib
import sys
from math import comb

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pyscf_rhf_reference as rr  # noqa: E402  (sets the 1e-7 linear-dependency threshold)
from pyscf import cc, fci, gto, scf, symm  # noqa: E402

OUT = rr.ROOT / "backend" / "tests" / "data" / "fci_reference.json"

# Cases ΨLab allows (H2O and the largest LiH bases are refused).
CASES = [("H2", b) for b in ("aug-cc-pVDZ", "aug-cc-pVTZ", "aug-cc-pVQZ", "aug-cc-pV5Z")] + \
        [("LiH", b) for b in ("aug-cc-pVDZ", "aug-cc-pCVDZ", "aug-cc-pVTZ", "aug-cc-pCVTZ")]




def ring(n, side, moved=0.0):
    """n atoms H at the corners of a regular polygon (sides in Å), the first one moved outwards by `moved`."""
    r = side / (2.0 * math.sin(math.pi / n))
    return [("H", (r + (moved if k == 0 else 0.0)) * math.cos(2.0 * math.pi * k / n), r * math.sin(2.0 * math.pi * k / n), 0.0)
            for k in range(n)]


def bent(symbol, r, angle):
    """XH2 with bonds r (Å) and the angle in degrees."""
    a = 0.5 * math.radians(angle)
    return [(symbol, 0.0, 0.0, 0.0), ("H", 0.0, r * math.sin(a), r * math.cos(a)), ("H", 0.0, -r * math.sin(a), r * math.cos(a))]


def diatomic(a, b, r):
    return [(a, 0.0, 0.0, 0.0), (b, 0.0, 0.0, r)]


def tetrahedron(edge, moved=0.0):
    """Four atoms H at the corners of a regular tetrahedron, two of them moved by `moved` along z (Å)."""
    a = edge / math.sqrt(8.0)
    return [("H", a, a, a + moved), ("H", -a, -a, a + moved), ("H", -a, a, -a), ("H", a, -a, -a)]


# 29.0: name, charge, multiplicity, atoms (Å), and the references with which ΨLab 28.0 gave a higher state (more than 1e-9 E_h).
# In the two cases with 6-31G the two lowest states are only about 1e-7 E_h apart, in the last two 2.9e-5 (LiH4-) and
# 4.8e-4 E_h (C2: 1Sigma_g+ and 1Delta_g).
LOWEST = [
    ("CO+", 1, 2, diatomic("C", "O", 1.1283), "UHF"),
    ("CO", 0, 3, diatomic("C", "O", 1.1283), "UHF"),
    ("BN", 0, 1, diatomic("B", "N", 1.281), "RHF UHF"),
    ("C2", 0, 1, diatomic("C", "C", 1.2425), "RHF UHF"),
    ("C2+", 1, 2, diatomic("C", "C", 1.30), "UHF ROHF"),
    ("B2", 0, 3, diatomic("B", "B", 1.59), "UHF ROHF"),
    ("N2", 0, 3, diatomic("N", "N", 1.0977), "UHF ROHF"),
    ("LiH2, linear", 0, 2, bent("Li", 1.60, 180.0), "UHF"),
    ("LiH2, 179 degrees", 0, 2, bent("Li", 1.60, 179.0), "UHF"),
    ("NH2+", 1, 1, bent("N", 1.02, 104.0), "RHF UHF"),
    ("H2O2+", 2, 1, bent("O", 0.97, 104.0), "RHF"),
    ("H4, square", 0, 1, ring(4, 1.2), "RHF UHF"),
    ("H3, triangle, one atom moved by 1e-5 A", 0, 2, ring(3, 0.9, 1.0e-5), "UHF"),
    ("C atom", 0, 3, [("C", 0.0, 0.0, 0.0)], ""),
    ("C atom", 0, 1, [("C", 0.0, 0.0, 0.0)], ""),
    ("OH", 0, 2, diatomic("O", "H", 0.9697), ""),
    ("CH2", 0, 3, bent("C", 1.09, 130.0), ""),
    ("O2", 0, 3, diatomic("O", "O", 1.2075), ""),
    ("NO", 0, 2, diatomic("N", "O", 1.1508), ""),
    ("HCN+, linear", 1, 2, [("H", 0.0, 0.0, -1.08), ("C", 0.0, 0.0, 0.0), ("N", 0.0, 0.0, 1.18)], "UHF ROHF"),
    ("HCN+, bent", 1, 2, [("H", 0.05, 0.0, -1.08), ("C", 0.0, 0.0, 0.0), ("N", 0.0, 0.0, 1.18)], "UHF"),
    ("LiH/6-31G at 6.8 A", 0, 5, diatomic("Li", "H", 6.8), "ROHF"),
    ("H4/6-31G, tetrahedron, two atoms moved by 1e-7 A", 0, 1, tetrahedron(1.0, 1.0e-7), "RHF UHF"),
    ("LiH4-, square, stretched", -1, 1, [("Li", 0.0, 0.0, 0.0)] + ring(4, 4.8 * math.sqrt(2.0)), "UHF"),
    ("C2 at 1.8 A", 0, 1, diatomic("C", "C", 1.8), "RHF UHF"),
]


def pairs(*atoms):
    """H atoms from (x, y, z) in Å."""
    return [("H", float(x), float(y), float(z)) for x, y, z in atoms]


def parallel(*bonds):
    """H2 molecules along x, (bond length, z) in Å."""
    return pairs(*[a for r, z in bonds for a in ((0.0, 0.0, z), (r, 0.0, z))])


# 29.0 (F29-01, F29-05, F29-07): as LOWEST; the last entry: the calculations that gave a wrong energy (more than 1e-8 E_h too high,
# or not converged) in 29.0 before the correction (c0ad97d), c: CSFs, d: determinants.
STRETCHED = [
    ("H6, three stretched H2", 0, 1, parallel((2.50, 0.0), (2.55, 5.0), (2.50, 9.5)), "c-RHF"),
    ("H8, four stretched H2", 0, 1, parallel((2.08, 0.0), (2.11, 5.0), (2.08, 9.8), (2.08, 15.0)), "c-RHF"),
    ("H8, four stretched H2, shorter", 0, 1, parallel((2.00, 0.0), (2.06, 5.0), (2.00, 9.8), (2.00, 15.0)), "c-RHF"),
    ("H6 on a line, 4.88 A", 0, 1, pairs(*[(0, 0, z) for z in (0.0, 4.88, 13.43, 18.31, 26.86, 31.74)]), "c-RHF d-RHF d-UHF"),
    ("H6 on a line, 4.60 A", 0, 1, pairs(*[(0, 0, z) for z in (0.0, 4.60, 12.10, 16.70, 24.20, 28.80)]), "d-RHF d-UHF"),
    ("H8, no symmetry, bonds of 1.8 to 2.9 A", 0, 1, pairs((-0.45, 0.01, 0.0), (1.97, 0.01, 0.0), (0.16, -0.48, 4.56), (2.34, -0.48, 4.56),
                                                        (-0.10, 0.19, 10.42), (2.82, 0.19, 10.42), (0.39, -0.23, 14.44), (1.29, -1.85, 14.44)), "c-RHF d-RHF"),
    ("H8, no symmetry, bonds of 1.5 to 3.4 A", 0, 1, pairs((0.32, -0.04, 0.0), (2.23, -0.04, 0.0), (-0.17, 0.09, 4.03), (2.80, 0.09, 4.03),
                                                        (0.30, 0.36, 10.02), (-0.82, 1.36, 10.02), (-0.10, 0.38, 14.97), (3.32, 0.38, 14.97)), "c-RHF d-RHF d-UHF"),
    ("H8, no symmetry, bonds of 1.95 to 3.3 A", 0, 1, pairs((0.21, 0.24, 0.0), (3.07, 0.24, 0.0), (0.48, -0.35, 5.38), (2.43, -0.35, 5.38),
                                                         (-0.45, -0.41, 11.02), (2.83, -0.41, 11.02), (0.48, -0.46, 15.69), (2.70, -0.46, 15.69)), "c-RHF d-RHF d-UHF"),
    ("H8, nearly free atoms", 0, 1, pairs((-0.01, -0.17, 0.0), (3.03, 3.51, 0.0), (0.04, 0.20, 6.03), (4.40, 0.20, 6.03),
                                        (-0.30, 0.07, 13.76), (4.31, 0.07, 13.76), (-0.48, -0.19, 20.45), (3.73, -0.19, 20.45)), "c-RHF d-RHF c-UHF d-UHF"),
    ("H8, stretched", 0, 3, pairs((-0.27, -0.29, 0.0), (1.79, -0.29, 0.0), (-0.05, -0.17, 4.34), (2.78, 0.12, 4.34),
                                (0.26, -0.28, 8.48), (2.80, -1.99, 8.48), (0.38, -0.35, 12.32), (3.84, -0.35, 12.32)), "c-ROHF d-ROHF c-UHF d-UHF"),
    ("H7, stretched", 0, 2, pairs((0.07, 0.20, 0.0), (3.04, 0.20, 0.0), (0.0, -0.49, 6.28), (3.14, -0.49, 6.28),
                                (-0.33, 0.09, 11.75), (-0.89, -3.57, 11.75), (0.19, 0.16, 18.13)), "d-ROHF d-UHF"),
    ("H7, stretched", 0, 4, pairs((0.06, 0.30, 0.0), (3.48, -1.36, 0.0), (-0.06, 0.39, 4.30), (3.75, 1.73, 4.30),
                                (-0.03, 0.01, 9.44), (-4.18, -1.08, 9.44), (0.24, -0.02, 14.44)), "c-ROHF c-UHF d-UHF"),
    ("H2O, bonds of 2.87 A", 0, 1, bent("O", 2.8716, 104.52), ""),
    ("N2 at 2.5 A", 0, 1, diatomic("N", "N", 2.5), ""),
    ("O2 at 3.5 A", 0, 1, diatomic("O", "O", 3.5), ""),
]


def lowest_basis(case):
    return "6-31G" if "/6-31G" in case[0] else "STO-3G"


def build(name, basis, R=None):
    geo = dict(rr.GEOMETRIES[name])
    if R is not None:
        geo["R"] = R
    at = rr.atoms(name, geo["R"], geo.get("angle"))
    bas = {s: rr.element_basis(basis, s)[0] for s, _ in at}
    return geo, gto.M(atom=[[s, xyz] for s, xyz in at], basis=bas, unit="Bohr", cart=False, verbose=0)


def run(name, basis, R=None):
    geo, mol = build(name, basis, R)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = 1e-8
    mf.direct_scf_tol = 1e-14
    mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"RHF did not converge for {name}/{basis}")
    norb = mf.mo_coeff.shape[1]
    na = mol.nelectron // 2
    if mol.nelectron == 2:
        ccsd = cc.RCCSD(mf)
        ccsd.conv_tol = 1e-13
        ccsd.conv_tol_normt = 1e-10
        ccsd.max_cycle = 200
        ccsd.kernel()
        if not ccsd.converged:
            raise RuntimeError(f"CCSD did not converge for {name}/{basis}")
        e = mf.e_tot + ccsd.e_corr
        t1, t2 = ccsd.t1, ccsd.t2
        # |C_0|^2 of the normalised wave function (1 + T1 + T2 + T1^2/2)|0> for two electrons:
        # C_ia^ab-type amplitudes: c_ij^ab = t2 + t1 t1, singles c_i^a = t1 (each spin).
        import numpy as np
        c2 = t2[0, 0] + np.einsum("a,b->ab", t1[0], t1[0])
        norm2 = 1.0 + 2.0 * np.dot(t1[0], t1[0]) + np.sum(c2 * c2)
        return dict(molecule=name, basis=basis, R_bohr=geo["R"], orbitals=norb, determinants=comb(norb, na) ** 2,
                    rhf_energy=float(mf.e_tot), fci_energy=float(e), correlation_energy=float(e - mf.e_tot),
                    s2=0.0, hf_weight=float(1.0 / norm2), method="CCSD (exact for two electrons)")
    solver = fci.direct_spin0.FCI(mol)
    solver.conv_tol = 1e-12
    solver.max_cycle = 200
    solver.max_space = 12
    h1 = mf.mo_coeff.T @ mf.get_hcore() @ mf.mo_coeff
    eri = pyscf.ao2mo.kernel(mol, mf.mo_coeff)
    e, civec = solver.kernel(h1, eri, norb, (na, na), ecore=mol.energy_nuc())
    # PySCF's spin_square supports fewer than 64 orbitals only.
    ss = solver.spin_square(civec, norb, (na, na))[0] if norb < 64 else None
    return dict(molecule=name, basis=basis, R_bohr=geo["R"], orbitals=norb,
                determinants=comb(norb, na) ** 2, rhf_energy=float(mf.e_tot),
                fci_energy=float(e), correlation_energy=float(e - mf.e_tot), s2=None if ss is None else float(ss),
                hf_weight=float(civec[0, 0] ** 2), method="FCI (fci.direct_spin0)")


import pyscf  # noqa: E402
import pyscf.ao2mo  # noqa: E402,F401


def lowest_molecule(case, symmetry):
    name, charge, multiplicity, atoms, _ = case
    bas = {s: rr.element_basis(lowest_basis(case), s)[0] for s in {a[0] for a in atoms}}
    at = [[a[0], [c / rr.BOHR_IN_ANGSTROM for c in a[1:]]] for a in atoms]
    return gto.M(atom=at, basis=bas, unit="Bohr", cart=False, charge=charge, spin=multiplicity - 1, symmetry=symmetry, verbose=0)


def determinants(case):
    mol = lowest_molecule(case, False)
    return comb(mol.nao, mol.nelec[0]) * comb(mol.nao, mol.nelec[1])


def orbitals(mol, spaces):
    """Orthonormal eigenvectors of the core Hamiltonian in every space (columns of basis-function coefficients)."""
    import numpy as np
    h, S, C = mol.intor("int1e_kin") + mol.intor("int1e_nuc"), mol.intor("int1e_ovlp"), []
    for so in spaces:
        w, u = np.linalg.eigh(so.T @ S @ so)
        X = so @ (u / np.sqrt(w))
        C.append(X @ np.linalg.eigh(X.T @ h @ X)[1])
    C = np.hstack(C)
    n = C.shape[1]
    return C.T @ h @ C, pyscf.ao2mo.restore(1, pyscf.ao2mo.kernel(mol, C), n), n


def string_irreps(n, electrons, orbsym):
    """The irreducible representation of every occupation string of one spin (0-7, products = bitwise xor)."""
    import numpy as np
    strings = np.asarray(fci.cistring.make_strings(range(n), electrons))
    ir = np.zeros(len(strings), dtype=int)
    for k in range(n):
        ir ^= ((strings >> k) & 1) * int(orbsym[k])
    return ir


DENSE = 5000  # determinants of a matrix that is diagonalised completely


def spin_states(h, g, n, nelec, S, determinants=None):
    """All determinants, or those with the given numbers I_alpha * n_beta_strings + I_beta: the whole matrix is diagonalised.
    Returns the lowest energy of the spin S (None: no such state) and the number of states of this spin within 1e-5 E_h of it."""
    import numpy as np
    shape = (comb(n, nelec[0]), comb(n, nelec[1]))
    nd = shape[0] * shape[1]
    diagonal = fci.direct_spin1.make_hdiag(h, g, n, nelec, compress=False)
    size = nd
    if determinants is not None:
        size = len(determinants)
        outside = np.ones(nd, dtype=bool)
        outside[determinants] = False
        diagonal = diagonal + 1e6 * outside  # pspace takes the lowest diagonal elements
    address, H = fci.direct_spin1.pspace(h, g, n, nelec, hdiag=diagonal, np=size)
    if determinants is not None:
        assert np.array_equal(np.sort(address), np.sort(determinants))
    w, v = np.linalg.eigh(H)

    def of_spin(i, j):
        """The energies of the states of the spin S in the space of the eigenvectors i ... j - 1."""
        V = np.zeros((j - i, nd))
        V[:, address] = v[:, i:j].T
        SV = np.array([fci.spin_op.contract_ss(a.reshape(shape), n, nelec).ravel() for a in V])
        ss, u = np.linalg.eigh(V @ SV.T)
        u = u[:, np.abs(ss - S * (S + 1)) < 1e-6]
        return np.linalg.eigvalsh(u.T @ (w[i:j, None] * u))

    i = 0
    while i < size:  # the lowest level that contains the spin S: S^2 in every (almost) degenerate level
        j = i + 1
        while j < size and w[j] - w[i] < 1e-8:
            j += 1
        e = of_spin(i, j)
        if len(e):
            return float(e[0]), len(of_spin(int(np.sum(w < e[0] - 1e-5)), int(np.sum(w < e[0] + 1e-5))))
        i = j
    return None, 0


def lowest_state(case):
    """29.0: the lowest state of the spin S = (multiplicity - 1) / 2 over all spatial symmetries (see above)."""
    import numpy as np
    name, charge, multiplicity, atoms, wrong = case
    S = 0.5 * (multiplicity - 1)
    nd, energies, near = determinants(case), {}, {}
    if nd <= DENSE:
        mol = lowest_molecule(case, False)
        h, g, n = orbitals(mol, [np.eye(mol.nao)])
        e, near["all"] = spin_states(h, g, n, mol.nelec, S)
        energies["all"] = float(e + mol.energy_nuc())
        group, method = "", "the whole Hamiltonian matrix"
    else:
        mol = lowest_molecule(case, True)
        if mol.groupname in ("Dooh", "Coov", "SO3"):
            mol = lowest_molecule(case, {"Coov": "C2v"}.get(mol.groupname, "D2h"))
        h, g, n = orbitals(mol, mol.symm_orb)
        orbsym = np.repeat(mol.irrep_id, [so.shape[1] for so in mol.symm_orb])
        a, b = (string_irreps(n, k, orbsym) for k in mol.nelec)
        # every representation of the group, not only those of the basis functions (mol.irrep_id): B2 is B1g in D2h
        sizes = {irrep: sum(int(np.sum(a == k)) * int(np.sum(b == k ^ ir)) for k in range(8)) for irrep, ir in symm.param.IRREP_ID_TABLE[mol.groupname].items()}
        complete = case in STRETCHED  # where iterations are not reliable
        if complete and max(sizes.values()) > DENSE:
            raise RuntimeError(f"{name}: too many determinants for a complete diagonalisation")
        for irrep, ir in symm.param.IRREP_ID_TABLE[mol.groupname].items():
            if sizes[irrep] == 0:
                continue
            if complete:
                e, near[irrep] = spin_states(h, g, n, mol.nelec, S, np.flatnonzero((a[:, None] ^ b[None, :]).ravel() == ir))
                if e is not None:
                    energies[irrep] = float(e + mol.energy_nuc())
                continue
            solver = fci.direct_spin1_symm.FCI(mol)
            solver.conv_tol, solver.max_cycle, solver.max_space, solver.pspace_size = 1e-12, 400, 30, 800
            solver.nroots = min(3, sizes[irrep])
            fci.addons.fix_spin_(solver, shift=0.5, ss=S * (S + 1))
            e, c = solver.kernel(h, g, n, mol.nelec, ecore=mol.energy_nuc(), orbsym=orbsym, wfnsym=ir)
            if not np.all(solver.converged):
                raise RuntimeError(f"Full-CI did not converge for {name}, {irrep}")
            e, c = np.atleast_1d(e), c if isinstance(c, (list, tuple)) else [c]
            good = [float(x) for x, v in zip(e, c) if abs(fci.spin_op.spin_square(v, n, mol.nelec)[0] - S * (S + 1)) < 1e-4]
            if good:
                energies[irrep] = min(good)
        group = mol.groupname
        method = "the whole Hamiltonian matrix of every irreducible representation" if complete else "fci.direct_spin1_symm, every irreducible representation"
    irrep = min(energies, key=energies.get)
    r = dict(name=name, charge=charge, multiplicity=multiplicity, basis=lowest_basis(case), atoms_angstrom=[list(a) for a in atoms],
             determinants=nd, fci_energy=energies[irrep], group=group, irrep=irrep if group else "", energies=energies)
    if case in STRETCHED:
        r.update(states_within_1e_5=sum(k for x, k in near.items() if energies.get(x, 0.0) - energies[irrep] < 1e-5), wrong_before_correction=wrong.split())
    else:
        r.update(wrong_in_28=wrong.split())
    r.update(method=method)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-det", type=float, default=1e12)
    ap.add_argument("--max-orbitals", type=int, default=10**6)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--tolerance", type=float, default=2e-8)
    ap.add_argument("--stretched", action="store_true", help="only the stretched molecules (stretched_states)")
    args = ap.parse_args()
    stored = json.loads(OUT.read_text()) if OUT.exists() else None
    results, worst = [], 0.0
    for name, basis in CASES if not args.stretched else []:
        _, mol = build(name, basis)
        if comb(mol.nao, mol.nelectron // 2) ** 2 > args.max_det or mol.nao > args.max_orbitals:
            continue
        t0 = time.time()
        r = run(name, basis)
        r["pyscf_seconds"] = round(time.time() - t0, 1)
        results.append(r)
        line = f"{name:4s} {basis:13s} n={r['orbitals']:4d} det={r['determinants']:>10d}  E_FCI = {r['fci_energy']:.10f}"
        if args.check and stored:
            ref = next((c for c in stored["cases"] if c["molecule"] == name and c["basis"] == basis), None)
            if ref:
                d = abs(ref["fci_energy"] - r["fci_energy"])
                worst = max(worst, d)
                line += f"  stored {ref['fci_energy']:.10f}  |diff| = {d:.1e}"
        print(line, flush=True)
        if not args.check:
            save(results, stored)
    lowest, stretched = [], []
    for case in (LOWEST if not args.stretched else []) + STRETCHED:  # 29.0
        if determinants(case) > args.max_det:
            continue
        t0 = time.time()
        r = lowest_state(case)
        r["pyscf_seconds"] = round(time.time() - t0, 1)
        (stretched if case in STRETCHED else lowest).append(r)
        line = f"{r['name']:39s} multiplicity {r['multiplicity']} det={r['determinants']:>7d}  E_FCI = {r['fci_energy']:.10f} {r['irrep']}"
        if args.check and stored:
            key = "stretched_states" if case in STRETCHED else "lowest_states"
            ref = next((c for c in stored.get(key, []) if (c["name"], c["multiplicity"]) == (r["name"], r["multiplicity"])), None)
            if ref:
                d = abs(ref["fci_energy"] - r["fci_energy"])
                worst = max(worst, d)
                line += f"  stored {ref['fci_energy']:.10f}  |diff| = {d:.1e}"
        print(line, flush=True)
    if not args.check:
        save(results, stored, lowest, stretched)
    if args.check:
        print(f"largest difference from the stored values: {worst:.1e} E_h")
        return 0 if worst <= args.tolerance else 1
    print(f"wrote {OUT}")
    return 0


def with_stored(computed, stored, cases):
    """The computed states of a list of cases, with the stored ones that were not recomputed, in the order of the list."""
    states = list(computed or [])
    have = {(c["name"], c["multiplicity"]) for c in states}
    states += [c for c in stored if (c["name"], c["multiplicity"]) not in have]
    position = {(c[0], c[2]): i for i, c in enumerate(cases)}
    return sorted(states, key=lambda c: position[(c["name"], c["multiplicity"])])


def save(results, stored, lowest=None, stretched=None):
    """Writes the computed cases, keeping stored ones that were not recomputed."""
    cases = list(results)
    if stored:
        have = {(c["molecule"], c["basis"]) for c in cases}
        cases += [c for c in stored["cases"] if (c["molecule"], c["basis"]) not in have]
    lowest = with_stored(lowest, (stored or {}).get("lowest_states", []), LOWEST)
    stretched = with_stored(stretched, (stored or {}).get("stretched_states", []), STRETCHED)
    order = {k: i for i, k in enumerate(CASES)}
    cases.sort(key=lambda c: order[(c["molecule"], c["basis"])])
    OUT.write_text(json.dumps({
        "description": "Full-CI total energies (E_h), all electrons, from PySCF with the basis files in basis/; "
                       "generated by reference/pyscf_fci_reference.py",
        "program": f"PySCF {pyscf.__version__}",
        "settings": "RHF orbitals (conv_tol 1e-12); LiH: fci.direct_spin0, conv_tol 1e-12; H2: RCCSD "
                    "(exact for two electrons), conv_tol 1e-13, conv_tol_normt 1e-10; overlap eigenvalues "
                    "below 1e-7 removed",
        "cases": cases,
        "lowest_states_description": "29.0: the lowest state of the spin over all spatial symmetries, which ΨLab must find with "
                                     "RHF, UHF and ROHF orbitals (wrong_in_28: the references with which ΨLab 28.0 "
                                     "gave a higher state)",
        "lowest_states": lowest,
        "stretched_states_description": "29.0 (F29-05): the same for several stretched or broken bonds and for nearly free atoms "
                                        "(states_within_1e_5: states of the spin within 1e-5 E_h of the lowest one; "
                                        "wrong_before_correction: c = CSFs, d = determinants, with the reference)",
        "stretched_states": stretched}, indent=1) + "\n")


if __name__ == "__main__":
    sys.exit(main())
