#!/usr/bin/env python3
"""Independent references for the Full-CI of ΨLab 29.0 in configuration state functions (backend/tests/test_csf.cpp), with PySCF.

"states": the lowest energy of a given spin in every irreducible representation of the largest Abelian point group. The
orbitals are symmetrised here, without PySCF's own symmetry module: a reflection of a coordinate changes the signs of some
basis functions, which is found numerically from their values at random points. The axes and the names of the
representations follow Mulliken (J. Chem. Phys. 23, 1997 (1955)), as in ΨLab: the coordinates below are in that frame.
Up to 11000 determinants the whole Hamiltonian matrix of a representation is diagonalised, larger spaces are solved by
fci.direct_spin1_symm (singlets with more than 10^6: direct_spin0_symm) with a penalty for other spins.

"derivatives": gradient, second derivatives and dipole moment of the lowest state of a representation that is not the ground state
of the molecule, from differences of energies (all states of the determinant space; the state is followed by the overlap
of its vector). Displacements along orthonormal directions without translations and rotations.

Basis sets: ΨLab's own .gbs files. Usage:
  python3 reference/pyscf_csf_reference.py                 # -> backend/tests/data/csf_reference.json
  python3 reference/pyscf_csf_reference.py --missing       # only states that are not stored yet
  python3 reference/pyscf_csf_reference.py --check --max-det 100000
"""
import argparse
import json
import math
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pyscf  # noqa: E402
import pyscf.ao2mo  # noqa: E402,F401
import pyscf_rhf_reference as rr  # noqa: E402
from pyscf import fci, gto  # noqa: E402

OUT = rr.ROOT / "backend" / "tests" / "data" / "csf_reference.json"
BOHR = rr.BOHR_IN_ANGSTROM
DENSE = 11000

# Parity of a function x^a y^b z^c as a number: (a mod 2) + 2 (b mod 2) + 4 (c mod 2); the operations change the signs of the
# coordinates in the bits of their number. The product of two representations is the bitwise "exclusive or" of their numbers.
GROUPS = {
    "D2h": ([1, 2, 3, 4, 5, 6, 7], {"Ag": 0, "B1g": 3, "B2g": 5, "B3g": 6, "Au": 7, "B1u": 4, "B2u": 2, "B3u": 1}),
    "D2": ([3, 5, 6], {"A": 0, "B1": 3, "B2": 5, "B3": 6}),  # xy, xz, yz: as z, y, x here, but closed under products
    "C2v": ([1, 2, 3], {"A1": 0, "A2": 3, "B1": 1, "B2": 2}),
    "C2h": ([3, 4, 7], {"Ag": 0, "Bg": 5, "Au": 4, "Bu": 1}),
    "C2": ([3], {"A": 0, "B": 1}),
    "Cs": ([4], {"A'": 0, "A''": 4}),
    "Ci": ([7], {"Ag": 0, "Au": 4}),
    "C1": ([], {"A": 0}),
}

WATER = [("O", 0.0, 0.0, 0.1173), ("H", 0.0, 0.7572, -0.4692), ("H", 0.0, -0.7572, -0.4692)]


def symmetric(*pairs):
    """Atoms and their images under inversion."""
    return [a for s, x, y, z in pairs for a in ((s, x, y, z), (s, -x, -y, -z))]


def tetrahedron(r):
    a = r / math.sqrt(3.0)
    return [("C", 0.0, 0.0, 0.0), ("H", a, a, a), ("H", a, -a, -a), ("H", -a, a, -a), ("H", -a, -a, a)]


def ammonia():
    r, h = 0.9377, 0.3
    return [("N", 0.1, 0.0, 0.0)] + [("H", 0.1 - h, -r * math.cos(t), r * math.sin(t)) for t in (0.0, 2.0 * math.pi / 3.0, -2.0 * math.pi / 3.0)]


# name, charge, multiplicities, basis, group, atoms (Å)
STATES = [
    ("C atom", 0, (3, 1), "6-31G", "D2h", [("C", 0.0, 0.0, 0.0)]),
    ("N atom", 0, (4, 2), "6-31G", "D2h", [("N", 0.0, 0.0, 0.0)]),
    ("O2", 0, (3, 1), "STO-3G", "D2h", [("O", 0.0, 0.0, -0.60375), ("O", 0.0, 0.0, 0.60375)]),
    ("H2O", 0, (3, 5), "STO-3G", "C2v", WATER),
    ("H2O+", 1, (2, 4), "STO-3G", "C2v", WATER),
    ("NO", 0, (2, 4, 6), "STO-3G", "C2v", [("N", 0.0, 0.0, -0.61), ("O", 0.0, 0.0, 0.5408)]),
    ("LiH", 0, (1, 3, 5), "6-31G", "C2v", [("Li", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 1.595)]),
    ("N2H2, trans", 0, (1, 3), "STO-3G", "C2h", symmetric(("N", 0.62, 0.0, 0.0), ("H", 0.95, 0.98, 0.0))),
    ("H4, twisted", 0, (1, 3, 5), "6-31G", "D2",
     [("H", 0.1, 0.45, 0.6), ("H", -0.1, -0.45, 0.6), ("H", -0.1, 0.45, -0.6), ("H", 0.1, -0.45, -0.6)]),
    ("H2O2", 0, (1, 3), "STO-3G", "C2",
     [("O", 0.7, 0.0, 0.0), ("O", -0.7, 0.0, 0.0), ("H", 0.88, 0.8, 0.45), ("H", -0.88, -0.8, 0.45)]),
    ("HOF", 0, (1, 3), "STO-3G", "Cs", [("O", 0.0, 0.0, 0.0), ("F", 1.44, 0.0, 0.0), ("H", -0.13, 0.95, 0.0)]),
    ("H6, inversion", 0, (1, 3), "STO-3G", "Ci", symmetric(("H", 0.5, 0.1, 0.2), ("H", -0.3, 0.9, 0.4), ("H", 0.2, -0.5, 1.1))),
    ("H4, no symmetry", 0, (1, 3), "6-31G", "C1", [("H", 0.0, 0.0, 0.0), ("H", 0.8, 0.1, 0.0), ("H", 0.2, 1.1, 0.3), ("H", -0.7, 0.4, 0.9)]),
    ("CH4 (Td)", 0, (1,), "STO-3G", "D2", tetrahedron(1.087)),
    ("NH3 (C3v)", 0, (1, 3), "STO-3G", "Cs", ammonia()),
    ("H3+ (D3h)", 1, (1, 3), "cc-pVDZ", "C2v",
     [("H", 0.0, 0.0, 0.5), ("H", 0.0, 0.5 / math.sqrt(3.0) * 1.5, -0.25), ("H", 0.0, -0.5 / math.sqrt(3.0) * 1.5, -0.25)]),
    ("H2O", 0, (1,), "6-31G", "C2v", WATER),
    # 29.0 (review of 29.0, F29-05): several stretched bonds, where the ground state and that of another representation are easily missed
    ("H6, stretched, C2", 0, (1, 3), "STO-3G", "C2",
     [("H", 0.5, 1.2, 3.0), ("H", 2.9, 1.7, 2.8), ("H", -0.5, -1.2, 3.0), ("H", -2.9, -1.7, 2.8), ("H", 1.15, 0.3, -1.2), ("H", -1.15, -0.3, -1.2)]),
    ("H8, stretched, inversion", 0, (1, 3), "STO-3G", "Ci",
     symmetric(("H", 0.16, -0.98, 1.62), ("H", -1.76, 1.14, 1.26), ("H", 0.51, 0.86, 5.48), ("H", 1.53, 3.82, 5.84))),
    ("H8, stretched, C2", 0, (1, 3), "STO-3G", "C2",
     [("H", s * x, s * y, z) for x, y, z in ((2.71, -0.68, 0.97), (2.37, 0.81, 3.42), (7.67, -0.15, -0.28), (7.89, 0.77, -2.72)) for s in (1, -1)]),
    ("H8, stretched, D2h", 0, (1,), "STO-3G", "D2h",
     [("H", 0.0, y, z) for z in (-6.9, -2.3, 2.3, 6.9) for y in (-1.1, 1.1)]),
]

# name, charge, multiplicity, basis, group, representation, atoms (Å)
DERIVATIVES = [
    ("H2O 1B1", 0, 1, "STO-3G", "C2v", "B1", WATER),
    ("H2O 1B2", 0, 1, "STO-3G", "C2v", "B2", WATER),
    ("H2O 3A2", 0, 3, "STO-3G", "C2v", "A2", WATER),
    ("H2O+ 2A1", 1, 2, "STO-3G", "C2v", "A1", WATER),
    ("LiH 1B1", 0, 1, "6-31G", "C2v", "B1", [("Li", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 1.9)]),
    ("H4 1B2", 0, 1, "STO-3G", "D2", "B2",
     [("H", 0.1, 0.45, 0.6), ("H", -0.1, -0.45, 0.6), ("H", -0.1, 0.45, -0.6), ("H", 0.1, -0.45, -0.6)]),
]


def molecule(atoms_bohr, charge, multiplicity, basis):
    bas = {s: rr.element_basis(basis, s)[0] for s in {a[0] for a in atoms_bohr}}
    return gto.M(atom=[[s, list(x)] for s, x in atoms_bohr], basis=bas, unit="Bohr", cart=basis.startswith("6-31"), charge=charge,
                 spin=multiplicity - 1, verbose=0)


def in_bohr(atoms):
    return [(a[0], np.array(a[1:]) / BOHR) for a in atoms]


def symmetry_orbitals(mol, group):
    """Orthonormal orbitals (eigenvectors of the core Hamiltonian) with their parities."""
    flips, irreps = GROUPS[group]
    n = mol.nao
    rng = np.random.default_rng(1)
    centre = rng.integers(0, mol.natm, 60 * n)
    points = mol.atom_coords()[centre] + rng.normal(scale=1.2, size=(60 * n, 3))
    phi = mol.eval_gto("GTOval", points)
    operations = [(0, np.eye(n))]
    for f in flips:
        sign = np.array([-1.0 if f >> k & 1 else 1.0 for k in range(3)])
        P, residual = np.linalg.lstsq(phi, mol.eval_gto("GTOval", points * sign), rcond=None)[:2]
        assert np.abs(phi @ P - mol.eval_gto("GTOval", points * sign)).max() < 1e-9, "the molecule does not have the symmetry " + group
        operations.append((f, P))
    S, h = mol.intor("int1e_ovlp"), mol.intor("int1e_kin") + mol.intor("int1e_nuc")
    C, parity = [], []
    for p in irreps.values():
        projector = sum((-1.0) ** bin(p & f).count("1") * P for f, P in operations) / len(operations)
        w, u = np.linalg.eigh(projector.T @ S @ projector)
        if w[-1] < 1e-6:
            continue
        X = projector @ (u[:, w > 1e-9] / np.sqrt(w[w > 1e-9]))
        # an orthonormal basis of the range: the singular vectors with overlap 1
        w, u = np.linalg.eigh(X.T @ S @ X)
        X = X @ (u[:, w > 1e-6] / np.sqrt(w[w > 1e-6]))
        C.append(X @ np.linalg.eigh(X.T @ h @ X)[1])
        parity += [p] * C[-1].shape[1]
    C = np.hstack(C)
    assert C.shape[1] == n and np.abs(C.T @ S @ C - np.eye(n)).max() < 1e-8
    return C, np.array(parity)


def integrals(mol, C):
    n = C.shape[1]
    return C.T @ (mol.intor("int1e_kin") + mol.intor("int1e_nuc")) @ C, pyscf.ao2mo.restore(1, pyscf.ao2mo.kernel(mol, C), n), n


def string_parities(n, electrons, parity):
    strings = np.asarray(fci.cistring.make_strings(range(n), electrons))
    p = np.zeros(len(strings), dtype=int)
    for k in range(n):
        p ^= ((strings >> k) & 1) * int(parity[k])
    return p


def dense(h, g, n, nelec):
    """The Hamiltonian matrix of the determinant space."""
    size = fci.cistring.num_strings(n, nelec[0]) * fci.cistring.num_strings(n, nelec[1])
    address, H = fci.direct_spin1.pspace(h, g, n, nelec, np=size)
    order = np.argsort(address)
    H = H[np.ix_(order, order)]
    return H


def s_squared(v, n, nelec):
    return fci.spin_op.spin_square0(v, n, nelec)[0] if n < 64 else None


def state_energies(charge, multiplicity, basis, group, atoms):
    """The lowest energy of the spin in every representation (None: no state)."""
    mol = molecule(in_bohr(atoms), charge, multiplicity, basis)
    C, parity = symmetry_orbitals(mol, group)
    h, g, n = integrals(mol, C)
    nelec, S, irreps = mol.nelec, 0.5 * (multiplicity - 1), GROUPS[group][1]
    product = parity[:, None] ^ parity[None, :]
    assert np.abs(h[product != 0]).max(initial=0.0) < 1e-9
    assert np.abs(g[(product[:, :, None, None] ^ product[None, None, :, :]) != 0]).max(initial=0.0) < 1e-9
    pa, pb = string_parities(n, nelec[0], parity), string_parities(n, nelec[1], parity)
    na, nb = len(pa), len(pb)
    of = (pa[:, None] ^ pb[None, :]).ravel()
    energies, counts, full = {}, {}, None
    if na * nb <= DENSE:
        full = dense(h, g, n, nelec)
    for name, p in irreps.items():
        index = np.flatnonzero(of == p)
        counts[name] = len(index)
        energies[name] = None
        if len(index) == 0:
            continue
        if full is not None:
            e, v = np.linalg.eigh(full[np.ix_(index, index)])
            # degenerate states of different spin: S^2 is diagonalised in every level
            k = 0
            while k < len(e) and energies[name] is None:
                m = k + 1
                while m < len(e) and e[m] - e[k] < 1e-8:
                    m += 1
                block = np.zeros((na * nb, m - k))
                block[index] = v[:, k:m]
                s2 = np.array([[np.vdot(block[:, a], fci.spin_op.contract_ss(block[:, b].reshape(na, nb), n, nelec)) for b in range(m - k)] for a in range(m - k)])
                if np.abs(np.linalg.eigvalsh(s2) - S * (S + 1)).min() < 1e-5:
                    energies[name] = float(e[k] + mol.energy_nuc())
                k = m
            continue
        singlet = na * nb > 10 ** 6 and S == 0.0  # C = C^T (the spins 0, 2, 4 ...): half the work
        solver = (fci.direct_spin0_symm if singlet else fci.direct_spin1_symm).FCI(mol)
        solver.wfnsym, solver.orbsym = int(p), parity
        fci.addons.fix_spin_(solver, shift=0.5, ss=S * (S + 1))
        solver.conv_tol, solver.max_cycle, solver.max_space, solver.nroots = 1e-12, 400, 40, 1 if na * nb > 10 ** 6 else 3
        e, c = solver.kernel(h, g, n, nelec, ecore=mol.energy_nuc())
        assert np.all(solver.converged), f"{name}: the iterations did not converge"
        e, c = (e, c) if solver.nroots > 1 else ([e], [c])
        good = [float(x) for x, v in zip(e, c) if abs(s_squared(v, n, nelec) - S * (S + 1)) < 1e-4]
        energies[name] = min(good)
    return dict(determinants=na * nb, representation_determinants=counts, energies=energies)


def displacement_directions(x):
    """Orthonormal directions without translations and rotations."""
    n = len(x)
    R = []
    for k in range(3):
        t = np.zeros((n, 3))
        t[:, k] = 1.0
        R.append(t.ravel())
        e = np.zeros(3)
        e[k] = 1.0
        R.append(np.cross(e, x - x.mean(axis=0)).ravel())
    u, s, _ = np.linalg.svd(np.array(R).T, full_matrices=True)
    return u[:, int((s > 1e-8).sum()):].T


def derivatives(charge, multiplicity, basis, group, irrep, atoms):
    base = in_bohr(atoms)
    symbols, x0 = [a[0] for a in base], np.array([a[1] for a in base])
    S = 0.5 * (multiplicity - 1)
    start = state_energies(charge, multiplicity, basis, group, atoms)["energies"][irrep]

    def solve(x, reference=None):
        """The state at the geometry x: at the start the one with the energy `start`, elsewhere the one with the largest overlap with
        its vector `reference`. Loewdin's orthonormal orbitals follow the geometry smoothly, so the vectors can be compared."""
        mol = molecule([(s, r) for s, r in zip(symbols, x)], charge, multiplicity, basis)
        w, u = np.linalg.eigh(mol.intor("int1e_ovlp"))
        C = (u / np.sqrt(w)) @ u.T
        h, g, n = integrals(mol, C)
        e, v = np.linalg.eigh(dense(h, g, n, mol.nelec))
        if reference is not None:
            weight = (v.T @ reference) ** 2
            k = np.argmax(weight)
            assert weight[np.abs(e - e[k]) < 1e-8].sum() > 0.8  # both components of a degenerate state
            return float(e[k] + mol.energy_nuc())
        shape = (fci.cistring.num_strings(n, mol.nelec[0]), fci.cistring.num_strings(n, mol.nelec[1]))
        k = np.argmin(np.abs(e + mol.energy_nuc() - start))
        c = v[:, k].reshape(shape)
        assert abs(s_squared(c, n, mol.nelec) - S * (S + 1)) < 1e-6
        D = C @ sum(fci.direct_spin1.make_rdm1s(c, n, mol.nelec)) @ C.T
        mu = -np.einsum("xij,ji->x", mol.intor("int1e_r"), D) + mol.atom_charges() @ mol.atom_coords()
        return float(e[k] + mol.energy_nuc()), [float(m) for m in mu], v[:, k]

    e0, mu, c0 = solve(x0)
    assert abs(e0 - start) < 1e-9
    Q = displacement_directions(x0)
    m = len(Q)

    def differences(step):
        up = [solve(x0 + step * q.reshape(-1, 3), c0) for q in Q]
        down = [solve(x0 - step * q.reshape(-1, 3), c0) for q in Q]
        g = np.array([(a - b) / (2.0 * step) for a, b in zip(up, down)])
        H = np.diag([(a - 2.0 * e0 + b) / step ** 2 for a, b in zip(up, down)])
        for i in range(m):
            for j in range(i):
                pp = solve(x0 + step * (Q[i] + Q[j]).reshape(-1, 3), c0)
                mm = solve(x0 - step * (Q[i] + Q[j]).reshape(-1, 3), c0)
                H[i, j] = H[j, i] = (pp + mm - up[i] - down[i] - up[j] - down[j] + 2.0 * e0) / (2.0 * step ** 2)
        return g, H

    (g1, H1), (g2, H2) = differences(0.002), differences(0.004)  # the error of the order step^2 is removed
    g, H = (4.0 * g1 - g2) / 3.0, (4.0 * H1 - H2) / 3.0
    return dict(energy=e0, dipole=mu, directions=[list(map(float, q)) for q in Q], gradient=list(map(float, g)),
                second_derivatives=[list(map(float, r)) for r in H])


def all_states(max_det, stored=()):
    out = []
    for name, charge, multiplicities, basis, group, atoms in STATES:
        for multiplicity in multiplicities:
            mol = molecule(in_bohr(atoms), charge, multiplicity, basis)
            size = fci.cistring.num_strings(mol.nao, mol.nelec[0]) * fci.cistring.num_strings(mol.nao, mol.nelec[1])
            if size > max_det or (name, multiplicity, basis) in stored:
                continue
            t = time.time()
            r = state_energies(charge, multiplicity, basis, group, atoms)
            print(f"{name:18s} 2S+1 = {multiplicity} {basis:9s} {group:4s} {size:9d} {time.time() - t:6.1f} s ",
                  " ".join(f"{k} {'-' if v is None else format(v, '.6f')}" for k, v in r["energies"].items()), flush=True)
            out.append(dict(name=name, charge=charge, multiplicity=multiplicity, basis=basis, group=group,
                            atoms_angstrom=[list(a) for a in atoms], **r))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="compare with the stored values")
    ap.add_argument("--max-det", type=int, default=10 ** 9)
    ap.add_argument("--missing", action="store_true", help="add the states that are not stored yet, keep everything else as stored")
    a = ap.parse_args()
    if a.missing:
        old = json.loads(OUT.read_text())
        old["states"] += all_states(a.max_det, {(s["name"], s["multiplicity"], s["basis"]) for s in old["states"]})
        OUT.write_text(json.dumps(old, indent=1) + "\n")
        print("written:", OUT)
        return
    states = all_states(a.max_det)
    derived = []
    for name, charge, multiplicity, basis, group, irrep, atoms in DERIVATIVES:
        t = time.time()
        r = derivatives(charge, multiplicity, basis, group, irrep, atoms)
        print(f"{name:12s} E = {r['energy']:.10f} |g| = {np.linalg.norm(r['gradient']):.6f} {time.time() - t:.1f} s", flush=True)
        derived.append(dict(name=name, charge=charge, multiplicity=multiplicity, basis=basis, group=group, irrep=irrep,
                            atoms_angstrom=[list(x) for x in atoms], **r))
    if not a.check:
        OUT.write_text(json.dumps(dict(description=" ".join(__doc__.split("Basis sets:")[0].split()), program=f"PySCF {pyscf.__version__}",
                                       states=states, derivatives=derived), indent=1) + "\n")
        print("written:", OUT)
        return
    stored, worst = json.loads(OUT.read_text()), 0.0
    for s in states:
        old = next(o for o in stored["states"] if (o["name"], o["multiplicity"], o["basis"]) == (s["name"], s["multiplicity"], s["basis"]))
        for k, v in s["energies"].items():
            assert (v is None) == (old["energies"][k] is None)
            worst = max(worst, 0.0 if v is None else abs(v - old["energies"][k]))
    assert worst < 1e-8, worst
    for d in derived:
        old = next(o for o in stored["derivatives"] if o["name"] == d["name"])
        assert abs(d["energy"] - old["energy"]) < 1e-9
        H = [np.array(o["directions"]).T @ np.array(o["second_derivatives"]) @ np.array(o["directions"]) for o in (d, old)]
        assert np.abs(H[0] - H[1]).max() < 1e-5, np.abs(H[0] - H[1]).max()
    print(f"checked {len(states)} states (largest difference {worst:.1e} E_h) and {len(derived)} derivatives")


if __name__ == "__main__":
    main()
