#!/usr/bin/env python3
"""All levels of CI, QCI, CC (doubles to six-fold excitations) and MP2 to MP6 for H2O, compared with Full-CI (29.0).

An independent model of ΨLab's string-based code (backend/src/string_methods.cpp) for closed shells: H C comes from
PySCF's Full-CI (pyscf.fci.direct_spin1), everything else is written here from the published equations. Vectors are
matrices over alpha and beta strings, in blocks C[a, b] of the excitation levels a and b; products of excitation
operators are sums over all ways to divide the holes and particles of a determinant between the two operators.

  CI-n   <m|H (1 + C)|0> = E c_m
  CC-n   <m|exp(-T) H exp(T)|0> = 0
  QCI-n  He, He and Cremer, Chem. Phys. Lett. 317 (2000) 535, Eqs. (4)-(7)
  MPn    Rayleigh-Schroedinger perturbation theory with H0 = sum eps_p n_p over all determinants

  python3 reference/string_levels.py             # H2O/6-31G -> backend/tests/data/string_levels_reference.json (3 min)
  python3 reference/string_levels.py --check     # recompute and compare with the stored values
  python3 reference/string_levels.py --only MP CCSDTQ --check
  python3 reference/string_levels.py --literature   # H2O with the DZ basis (4,008,004 determinants; hours) against
                                                    # Table 1 of He, He and Cremer (2000)
"""
import argparse
import itertools
import json
import math
import pathlib
import sys
import time
from multiprocessing import get_context

import numpy as np
from pyscf import ao2mo, fci, gto, scf
from pyscf.fci import cistring
from pyscf.gto.basis import parse_gaussian

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "backend" / "tests" / "data" / "string_levels_reference.json"
CHECK_TOL = 1e-9
LEVELS = {2: "SD", 3: "SDT", 4: "SDTQ", 5: "SDTQ5", 6: "SDTQ56"}
JOBS = ["MP"] + [f + s for s in LEVELS.values() for f in ("CI", "QCI", "CC")]
# deviations from Full-CI in mE_h, all electrons, H2O at R_e: Table 1 of He, He and Cremer (2000)
LITERATURE = {"CCSD": 1.790, "CCSDT": 0.434, "QCISD": 1.482, "QCISDT": 0.072, "QCISDTQ": 0.297, "MP6": 0.087}


def parity(x):
    return -1 if bin(x).count("1") & 1 else 1


class Strings:
    """The occupation strings of one spin (N electrons in n orbitals), sorted by the excitation level."""

    def __init__(self, n, N, eps):
        self.n, self.N = n, N
        ref = (1 << N) - 1
        strings = [int(x) for x in cistring.make_strings(range(n), N)]
        level = np.array([bin(x & ~ref).count("1") for x in strings])
        self.top = min(N, n - N)
        self.address = [np.nonzero(level == a)[0] for a in range(self.top + 1)]
        self.size = [len(x) for x in self.address]
        position = {strings[i]: k for a in range(self.top + 1) for k, i in enumerate(self.address[a])}
        self.denominator = [np.array([sum(eps[p] for p in range(N, n) if strings[i] >> p & 1)
                                      - sum(eps[p] for p in range(N) if not strings[i] >> p & 1)
                                      for i in self.address[a]]) for a in range(self.top + 1)]

        def excite(x, holes, particles):
            sign = 1
            for i, p in zip(holes, particles):
                sign *= parity(x & ((1 << i) - 1))
                x ^= 1 << i
                sign *= parity(x & ((1 << p) - 1))
                x ^= 1 << p
            return x, sign

        # splits[a][k]: for every string of level a all divisions into an excitation of level k and the rest
        self.splits = []
        for a in range(self.top + 1):
            row = []
            for k in range(a + 1):
                first, second, sign = [], [], []
                for i in self.address[a]:
                    s = strings[i]
                    H = [p for p in range(N) if not s >> p & 1]
                    P = [p for p in range(N, n) if s >> p & 1]
                    f, r, g = [], [], []
                    for h in itertools.combinations(H, k):
                        for p in itertools.combinations(P, k):
                            x, g1 = excite(ref, h, p)
                            y, _ = excite(ref, [q for q in H if q not in h], [q for q in P if q not in p])
                            _, g2 = excite(y, h, p)
                            f.append(position[x])
                            r.append(position[y])
                            g.append(g1 * g2)
                    first.append(f)
                    second.append(r)
                    sign.append(g)
                shape = (self.size[a], -1)
                row.append((np.array(first).reshape(shape), np.array(second).reshape(shape),
                            np.array(sign, float).reshape(shape)))
            self.splits.append(row)


class Model:
    """Closed shells: C(I, J) = C(J, I)."""

    def __init__(self, n, nocc, eps, sigma):
        self.s = Strings(n, nocc, eps)
        self.sigma = sigma
        self.shape = (math.comb(n, nocc),) * 2
        top = self.s.top
        self.diagonal = self.full({(a, b): self.s.denominator[a][:, None] + self.s.denominator[b][None, :]
                                   for a, b in self.blocks(0, 2 * top)})
        self.level = self.full({(a, b): np.full((self.s.size[a], self.s.size[b]), a + b) for a, b in self.blocks(0, 2 * top)})

    def blocks(self, lo, hi):
        return [(a, b) for a in range(self.s.top + 1) for b in range(self.s.top + 1) if lo <= a + b <= hi]

    def full(self, C):
        M = np.zeros(self.shape)
        for (a, b), x in C.items():
            M[np.ix_(self.s.address[a], self.s.address[b])] = x
        return M

    def part(self, M, lo, hi):
        return {(a, b): M[np.ix_(self.s.address[a], self.s.address[b])] for a, b in self.blocks(lo, hi)}

    def H(self, C, lo, hi):
        """(H - <0|H|0>) C for the ranks lo ... hi"""
        return self.part(self.sigma(self.full(C)), lo, hi)

    def product(self, A, X, lo, hi, weight=lambda rank: 1.0):
        out = {}
        for a, b in self.blocks(lo, hi):
            if a > b:
                continue
            r = np.zeros((self.s.size[a], self.s.size[b]))
            for i in range(a + 1):
                for j in range(b + 1):
                    if (i, j) not in A or (a - i, b - j) not in X:
                        continue
                    P, Q, S = self.s.splits[a][i]
                    R, U, V = self.s.splits[b][j]
                    T, C = A[(i, j)] * weight(i + j), X[(a - i, b - j)]
                    for p in range(P.shape[1]):
                        left, right = T[P[:, p]] * S[:, p][:, None], C[Q[:, p]]
                        for q in range(R.shape[1]):
                            r += left[:, R[:, q]] * right[:, U[:, q]] * V[:, q]
            out[(a, b)] = r
            if a < b:
                out[(b, a)] = r.T
        return out

    def exponential(self, T, hi):
        C = {(0, 0): np.ones((1, 1))}
        for k in range(1, hi + 1):  # k C_k = sum_j j T_j C_(k-j)
            for key, x in self.product(T, C, k, k, lambda j: j).items():
                C[key] = x / k
        return C

    def solve(self, n, residual, tol, maxit=80):
        keys = self.blocks(1, n)
        t = {k: np.zeros((self.s.size[k[0]], self.s.size[k[1]])) for k in keys}
        D = {k: self.s.denominator[k[0]][:, None] + self.s.denominator[k[1]][None, :] for k in keys}
        hx, he = [], []
        for it in range(1, maxit + 1):
            R, E, shift = residual(t)
            step = {k: -R[k] / (D[k] - shift) for k in keys}
            if max(np.abs(x).max() for x in step.values() if x.size) < tol:
                return E, it
            x = np.concatenate([(t[k] + step[k]).ravel() for k in keys])
            hx, he = (hx + [x])[-8:], (he + [np.concatenate([step[k].ravel() for k in keys])])[-8:]
            m = len(hx)
            if m > 1:
                B = -np.ones((m + 1, m + 1))
                B[m, m] = 0.0
                Z = np.array([[u @ v for v in he] for u in he])
                B[:m, :m] = Z / abs(Z).max()
                rhs = np.zeros(m + 1)
                rhs[m] = -1.0
                x = np.linalg.solve(B, rhs)[:m] @ np.array(hx)
            pos = 0
            for k in keys:
                t[k] = x[pos:pos + t[k].size].reshape(t[k].shape)
                pos += t[k].size
        raise RuntimeError("the amplitude equations did not converge")

    def CC(self, n, tol):
        def residual(t):
            C = self.exponential(t, n + 2)
            Z = self.H(C, 0, n)
            E, R = Z[(0, 0)][0, 0], {}
            excited = {q: x for q, x in C.items() if sum(q) > 0}
            for k in range(1, n + 1):  # exp(T) R = Z - E exp(T)
                c = self.product(excited, R, k, k)
                for key in self.blocks(k, k):
                    R[key] = Z[key] - E * C[key] - c[key]
            return R, E, 0.0
        return self.solve(n, residual, tol)

    def CI(self, n, tol):
        def residual(t):
            C = dict(t)
            C[(0, 0)] = np.ones((1, 1))
            Z = self.H(C, 0, n)
            E = Z[(0, 0)][0, 0]
            return {k: Z[k] - E * t[k] for k in t}, E, E
        return self.solve(n, residual, tol)

    def QCI(self, n, tol):
        h0 = self.H({(0, 0): np.ones((1, 1))}, 1, 2)

        def rank(t, m):
            return {k: x for k, x in t.items() if sum(k) == m}

        def residual(t):
            R, low, E, E2 = {k: np.zeros_like(x) for k, x in t.items()}, {}, 0.0, 0.0
            for i in range(1, n + 1):  # connected linear terms H T_i (canonical orbitals: disconnected ones are not reached)
                Z = self.H(rank(t, i), 0, min(i + 1, n))
                if i <= 2:
                    E += Z[(0, 0)][0, 0]
                if i == 2:
                    E2 = Z[(0, 0)][0, 0]
                if i > 2:
                    low[i] = {k: x for k, x in Z.items() if sum(k) == i - 2}
                for k, x in Z.items():
                    if sum(k) >= 1:
                        R[k] += x
            for k in h0:
                R[k] += h0[k]
            t2 = rank(t, 2)
            for p in range(1, n + 1):  # (H T1 T2)_C, (H T2^2 / 2)_C, (H T2 T_p)_C
                A, X = (rank(t, 1), t2) if p == 1 else (t2, rank(t, p))
                Z = self.H(self.product(A, X, p + 2, p + 2), p, p)
                c = self.product(t2, low[p], p, p) if p > 2 else {}
                for k in self.blocks(p, p):
                    R[k] += (0.5 if p == 2 else 1.0) * Z[k] - E2 * t[k] - (c[k] if p > 2 else 0.0)
            return R, E, 0.0
        return self.solve(n, residual, tol)

    def MP(self, n):
        ref = np.zeros(self.shape)
        o = self.s.address[0][0]
        ref[o, o] = 1.0
        D = self.diagonal.copy()
        D[o, o] = 1.0
        psi, E = [ref], [0.0]

        def V(c):
            return self.sigma(c) - c * self.diagonal

        E.append(V(ref)[o, o])
        for k in range(1, n):
            r = V(psi[k - 1])
            for j in range(1, k + 1):
                r = r - E[j] * psi[k - j]
            r[self.level > min(2 * k, 2 * (n - k))] = 0.0  # higher ranks do not reach E(n)
            x = -r / D
            x[o, o] = 0.0
            psi.append(x)
            E.append(V(x)[o, o])
        return E[2:]


def build(literature):
    if literature:  # H2O at R_e, Dunning's DZ basis: SCF -76.009838, Full-CI -76.157866 E_h
        mol = gto.M(atom=[["O", (0, 0, 0)], ["H", (1.515263, 0, 1.049898)], ["H", (-1.515263, 0, 1.049898)]], basis="dz",
                    unit="Bohr", verbose=0)
    else:
        R, half = 0.9572, math.radians(104.52) / 2
        basis = {s: parse_gaussian.load(str(ROOT / "basis" / "6-31g.gbs"), s) for s in "OH"}
        x, z = R * math.sin(half), R * math.cos(half)
        mol = gto.M(atom=[["O", (0, 0, 0)], ["H", (x, 0, z)], ["H", (-x, 0, z)]], basis=basis, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol, mf.conv_tol_grad = 1e-13, 1e-9
    mf.kernel()
    n, nocc = mol.nao, mol.nelectron // 2
    C = mf.mo_coeff
    h, g = C.T @ mf.get_hcore() @ C, ao2mo.full(mol, C)
    return mol, mf, n, nocc, h, g


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="recompute and compare with the stored values")
    ap.add_argument("--literature", action="store_true", help="H2O/DZ against He, He and Cremer (2000)")
    ap.add_argument("--only", nargs="*", help="methods (MP: MP2 to MP6)")
    ap.add_argument("--processes", type=int, default=4)
    args = ap.parse_args()
    mol, mf, n, nocc, h, g = build(args.literature)
    nel = (nocc, nocc)
    e_nuc = mol.energy_nuc()
    link = cistring.gen_linkstr_index_trilidx(range(n), nocc)
    e2 = fci.direct_spin1.absorb_h1e(h, g, n, nel, 0.5)
    reference = mf.e_tot - e_nuc

    def sigma(c):
        return fci.direct_spin1.contract_2e(e2, c, n, nel, (link, link)) - reference * c

    solver = fci.direct_spin0.FCI()
    solver.conv_tol, solver.max_cycle = 1e-13, 200
    full = float(solver.kernel(h, g, n, nel, ecore=e_nuc)[0])
    print(f"SCF {mf.e_tot:.10f}, Full-CI {full:.10f} E_h, {math.comb(n, nocc) ** 2} determinants", flush=True)
    model = Model(n, nocc, mf.mo_energy, sigma)
    jobs = args.only or (sorted({"MP" if m == "MP6" else m for m in LITERATURE}) if args.literature else JOBS)
    tol = 1e-7 if args.literature else 1e-9

    global run  # for the worker processes

    def run(name):
        t0 = time.time()
        if name == "MP":
            E = model.MP(6)
            return {f"MP{k + 2}": mf.e_tot + sum(E[:k + 1]) for k in range(5)}, 0, time.time() - t0
        kind = "QCI" if name.startswith("QCI") else name[:2]
        level = {s: k for k, s in LEVELS.items()}[name[len(kind):]]
        E, it = getattr(model, kind)(level, tol)
        return {name: mf.e_tot + E}, it, time.time() - t0

    energies = {"SCF": float(mf.e_tot), "Full-CI": full}
    with get_context("fork").Pool(min(args.processes, len(jobs))) as pool:  # fork: the workers inherit `run` and the model
        for E, it, seconds in pool.imap_unordered(run_job, jobs):
            for k, v in E.items():
                energies[k] = float(v)
                print(f"  {k:9s} {v:.10f}  - Full-CI {(v - full) * 1e6:+11.3f} uE_h  ({it} iterations, {seconds:.0f} s)", flush=True)
    failures = []
    if args.literature:
        for k, v in LITERATURE.items():
            if k in energies:
                d = (energies[k] - full) * 1e3
                print(f"  {k:9s} {d:.3f} mE_h, published {v:.3f}")
                if abs(d - v) > 0.0055:
                    failures.append(f"{k}: {d:.3f}, published {v:.3f}")
    elif args.check:
        stored = json.loads(OUT.read_text())["energies"]
        worst = 0.0
        for k, v in energies.items():
            worst = max(worst, abs(v - stored[k]))
            if not abs(v - stored[k]) <= CHECK_TOL:
                failures.append(f"{k}: recomputed - stored {v - stored[k]:+.1e}")
        print(f"largest |recomputed - stored| {worst:.1e} E_h (tolerance {CHECK_TOL:.0e})")
    elif not args.only:
        atoms = [[mol.atom_symbol(i), [float(x) for x in mol.atom_coord(i)]] for i in range(mol.natm)]
        order = ["SCF"] + [f"MP{k}" for k in range(2, 7)] + [j for f in ("CI", "QCI", "CC") for j in (f + s for s in LEVELS.values())]
        OUT.write_text(json.dumps({"basis_file": "6-31g.gbs", "atoms_bohr": atoms, "determinants": math.comb(n, nocc) ** 2,
                                   "energies": {k: energies[k] for k in order + ["Full-CI"]}}, indent=1) + "\n")
        print("wrote", OUT.relative_to(ROOT))
    for f in failures:
        print("FAIL", f)
    print("all checks passed" if not failures else f"{len(failures)} failures")
    return 0 if not failures else 1


def run_job(name):
    return run(name)


if __name__ == "__main__":
    sys.exit(main())
