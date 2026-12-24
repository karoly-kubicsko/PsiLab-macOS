#!/usr/bin/env python3
"""Reference energies of the correlated methods of ΨLab's spin-orbital engine, from their published
definitions, by brute force in the space of all determinants (28.0 rewrite, review of 27.0, R-06/R-07).

Everything is evaluated with matrices over all determinants with the electrons' numbers of alpha and
beta spin, in the spin orbitals of a PySCF SCF (RHF, UHF or ROHF) built from ΨLab's basis-set files:
the Hamiltonian H (Slater-Condon rules from the MO integrals), H0, and every cluster or CI operator
T_p = sum_mu t_mu a+_A a_I as a sparse matrix acting on the whole space. Nothing is taken from ΨLab's
generated equations (backend/tools/so_equations.py, so_diagrams.inc) or from the term selection in
so_methods.cpp; connected parts are obtained from commutators, which hold as operator identities:
(H T_i)_C|0> = [H, T_i]|0>, (H T_a T_b)_C|0> = [[H, T_a], T_b]|0>, (H T^2/2)_C|0> = [[H, T], T]/2 |0>.
H-bar = H - <0|H|0> is the normal-ordered Hamiltonian. Definitions:

  MPn      Rayleigh-Schroedinger perturbation theory (29.0: to sixth order), intermediate normalisation, with
           H0 = sum_p eps_p n_p = f_oo + f_vv + const: canonical RHF/UHF orbitals; ROHF: semicanonical
           orbitals (alpha Fock diagonalised in the alpha occupied and virtual blocks, beta Fock in the
           beta blocks; Knowles et al., Chem. Phys. Lett. 186 (1991) 130). V = H - H0 contains f_ov.
  CI-n     the eigenvector of H in the determinants up to n-fold excited from the reference with the
           largest weight of the reference.
  CC-n     <mu| exp(-T) H exp(T) |0> = 0, E = <0|H exp(T)|0>, T = T1 + ... + Tn.
  QCI-n    the size-extensive QCI of Cremer and He, Theor. Chim. Acta 88 (1994) 47, Eqs. (79)-(83) and
           (89)-(92); Chem. Phys. Lett. 222 (1994) 40, Eqs. (10)-(17) (QCISD: Pople, Head-Gordon,
           Raghavachari, J. Chem. Phys. 87 (1987) 5968):
             E_c = <0|H-bar T2|0>                                                   (79)
             <S|H-bar(T1 + T2 + T3)|0> + <S|(H-bar T1 T2)_C|0> = 0                  (80)
             <D|H-bar(1 + T1 + T2 + T3 + T4)|0> + <D|(H-bar T2^2/2)_C|0> = 0        (81)
             <T|H-bar(T2 + T3 + T4)|0> + <T|(H-bar T2 T3)_C|0> = 0                  (82)
             <Q|H-bar(T3 + T4)|0> + <Q|(H-bar T2 T4)_C|0> = 0                       (83)
           with T_i omitted for i > n, all terms connected; in general (92): the linear terms
           T_(p-1) ... T_min(p+2,n) and (H-bar T2 T_p)_C in the p-fold equation. For a reference that is
           not a Hartree-Fock determinant (ROHF; the papers assume HF) the same equations are used with
           the connected linear terms [H, T_i]|0>, the term <S|H-bar|0> = f_ai in the singles equation
           (the "1" of the CI equations, Eq. (85)) and E_c = <0|H-bar (T1 + T2)|0>; for HF references these
           additions vanish. QCISD is also solved in the original unlinked form of Pople et al.
           (<S|H-bar(T1 + T2 + T1 T2)|0> = a_S E_c, <D|H-bar(1 + T1 + T2 + T2^2/2)|0> = a_D E_c) as a check.
  (T)      t3 = -<T|[H, T2]|0>/D3 (D3 = eps_abc - eps_ijk in the canonical or semicanonical orbitals) and
           E_(T) = sum_T t3 (<T|[H, T2]|0> + f <T|(T1 + T2) H-bar|0>), i.e. E[4]_T + f E[5]_ST, where the
           second term is the disconnected triples term t1 <jk||bc> + f_ai t2 (the f_ai part vanishes for
           HF references; Watts, Gauss and Bartlett, J. Chem. Phys. 98 (1993) 8718, for ROHF). f = 1 for
           CCSD(T) (Raghavachari, Trucks, Pople, Head-Gordon, Chem. Phys. Lett. 157 (1989) 479); f = 2 for
           QCISD(T) (Pople et al. 1987; restated as Eq. (1) of Gauss and Cremer, Chem. Phys. Lett. 163
           (1989) 549: dE(T) = 1/36 sum d (w + 2 w~)). CISD(T): the QCISD(T) formula evaluated with the CISD
           coefficients in intermediate normalisation (ΨLab's definition; see the README).

Every case is also checked against PySCF where PySCF has the method: Full-CI (pyscf.fci), MP2/UMP2,
ROMP2 (PySCF's RMP2 of Knowles et al.), CISD/UCISD, CCSD/UCCSD and (T) (UCCSD(T) on semicanonical ROHF
orbitals for ROHF), and CI-n and CC-n with n = number of electrons against Full-CI.

29.0: every definition above holds for any excitation rank n; the size-extensive QCI for every n is given by
He, He and Cremer, Chem. Phys. Lett. 317 (2000) 535, Eqs. (4)-(7). MP6 and the methods with five- and six-fold
excitations (CISDTQ5 ... CCSDTQ56) are in a second file, together with the norms of the amplitudes of every rank.
The cases marked slow (about 4000 to 5000 determinants; 1.5 to 3 minutes each) are the C atom and the stretched molecules H8
and CH3, where the highest excitations matter: there the QCI energy must change by more than MIN_EFFECT without (H T2 T5)_C
or (H T2 T6)_C. string_reference.json is written with --slow only.

  python3 reference/so_brute_force.py           # -> backend/tests/data/so_reference.json, string_reference.json
  python3 reference/so_brute_force.py --check   # recompute and compare with the stored values
  python3 reference/so_brute_force.py --only H2O-C1 [--check]
  python3 reference/so_brute_force.py --slow [--check] [--only H8 ...]   # with the slow molecules
"""
import argparse
import itertools
import json
import pathlib
import sys
import time

import numpy as np
import scipy.sparse as sps
from pyscf import ao2mo, cc, ci, fci, gto, mp, scf
from pyscf.gto.basis import parse_gaussian

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "backend" / "tests" / "data" / "so_reference.json"
OUT_HIGH = ROOT / "backend" / "tests" / "data" / "string_reference.json"  # 29.0
BOHR = 0.529177210903  # CODATA 2018, as in psilab/constants.h (28.0, R-33; 27.0: 0.529177210544)
CHECK_TOL = 1e-10     # --check: stored and recomputed energies (E_h)
PYSCF_TOL = 1e-8      # cross-checks against PySCF (its default solver thresholds limit these)
MIN_EFFECT = 1e-8     # 29.0: 100 times the tolerance of the C++ test


def popcount(x):
    return bin(x).count("1")


# ---- determinants and second quantization -----------------------------------------------------------

def apply_ops(ops, det):
    """ops = [(orbital, is_creation), ...] applied right to left; returns (det, sign) or None.
    A determinant is the bit string of its spin orbitals, |D> = a+_p1 a+_p2 ... |vac> with p1 < p2 < ..."""
    sign = 1
    for orb, creation in reversed(ops):
        bit = 1 << orb
        if creation == bool(det & bit):
            return None
        if popcount(det & (bit - 1)) & 1:
            sign = -sign
        det ^= bit
    return det, sign


def excitation_ops(A, I):
    """a+_A1 ... a+_Ar a_Ir ... a_I1"""
    return [(a, True) for a in A] + [(i, False) for i in reversed(I)]


class Space:
    """All determinants over 2n spin orbitals (alpha 0..n-1, beta n..2n-1) with na alpha, nb beta electrons;
    the reference occupies the first na alpha and nb beta orbitals."""

    def __init__(self, n, na, nb):
        self.n, self.na, self.nb = n, na, nb
        alpha = [sum(1 << i for i in c) for c in itertools.combinations(range(n), na)]
        beta = [sum(1 << (n + i) for i in c) for c in itertools.combinations(range(n), nb)]
        self.dets = [a | b for a in alpha for b in beta]
        self.dim = len(self.dets)
        self.index = {d: k for k, d in enumerate(self.dets)}
        self.ref_det = sum(1 << i for i in range(na)) | sum(1 << (n + i) for i in range(nb))
        self.ref = self.index[self.ref_det]
        self.occ = [i for i in range(2 * n) if self.ref_det >> i & 1]
        self.vir = [i for i in range(2 * n) if not self.ref_det >> i & 1]
        self.level = np.array([popcount(d & ~self.ref_det) for d in self.dets])

    def is_beta(self, p):
        return p >= self.n

    def excitations(self, rank):
        """the unique excitations (A, I), A in the virtual, I in the occupied spin orbitals of the
        reference, that conserve the spin projection"""
        out = []
        for I in itertools.combinations(self.occ, rank):
            nbeta = sum(self.is_beta(i) for i in I)
            for A in itertools.combinations(self.vir, rank):
                if sum(self.is_beta(a) for a in A) == nbeta:
                    out.append((A, I))
        return out


class ClusterRank:
    """The excitations of one rank and the sparse structure of T_p = sum t_mu a+_A a_I over all determinants."""

    def __init__(self, space, rank):
        self.space, self.rank = space, rank
        self.exc = space.excitations(rank)
        pos = {e: k for k, e in enumerate(self.exc)}
        rows, cols, mus, signs = [], [], [], []
        occ_ref, vir_ref = set(space.occ), set(space.vir)
        for col, det in enumerate(space.dets):
            occ_d = [i for i in space.occ if det >> i & 1]              # I must be occupied in det
            vir_d = [a for a in space.vir if not det >> a & 1]          # A must be empty in det
            for I in itertools.combinations(occ_d, rank):
                nb = sum(space.is_beta(i) for i in I)
                for A in itertools.combinations(vir_d, rank):
                    if sum(space.is_beta(a) for a in A) != nb:
                        continue
                    r = apply_ops(excitation_ops(A, I), det)
                    rows.append(space.index[r[0]]); cols.append(col); mus.append(pos[(A, I)]); signs.append(r[1])
        assert occ_ref and vir_ref
        self.rows, self.cols = np.array(rows, dtype=np.int64), np.array(cols, dtype=np.int64)
        self.mus, self.signs = np.array(mus, dtype=np.int64), np.array(signs, dtype=float)
        # projection <mu|v> = sign_mu v[index of the determinant a+_A a_I |0>]
        self.proj_idx = np.zeros(len(self.exc), dtype=np.int64)
        self.proj_sign = np.zeros(len(self.exc))
        for k, (A, I) in enumerate(self.exc):
            d, s = apply_ops(excitation_ops(A, I), space.ref_det)
            self.proj_idx[k], self.proj_sign[k] = space.index[d], s

    def matrix(self, t):
        D = self.space.dim
        return sps.csr_matrix((self.signs * t[self.mus], (self.rows, self.cols)), shape=(D, D))

    def project(self, v):
        return self.proj_sign * v[self.proj_idx]

    def vector(self, t):
        """T_p|0> as a determinant-space vector"""
        v = np.zeros(self.space.dim)
        v[self.proj_idx] = self.proj_sign * t
        return v


def hamiltonian_matrix(space, h, V):
    """<D'|H|D> by the Slater-Condon rules for spin-orbital h[p,q] and V[p,q,r,s] = <pq||rs>"""
    N = 2 * space.n
    rows, cols, vals = [], [], []
    for col, det in enumerate(space.dets):
        occ = [i for i in range(N) if det >> i & 1]
        emp = [a for a in range(N) if not det >> a & 1]
        diag = sum(h[i, i] for i in occ) + 0.5 * sum(V[i, j, i, j] for i in occ for j in occ)
        rows.append(col); cols.append(col); vals.append(diag)
        for i in occ:
            for a in emp:
                if (a >= space.n) != (i >= space.n):
                    continue
                v = h[a, i] + sum(V[a, j, i, j] for j in occ)
                if v != 0.0:
                    d, s = apply_ops([(a, True), (i, False)], det)
                    rows.append(space.index[d]); cols.append(col); vals.append(s * v)
        for i, j in itertools.combinations(occ, 2):
            for a, b in itertools.combinations(emp, 2):
                v = V[a, b, i, j]
                if v != 0.0:
                    d, s = apply_ops([(a, True), (b, True), (j, False), (i, False)], det)
                    rows.append(space.index[d]); cols.append(col); vals.append(s * v)
    D = space.dim
    return sps.csr_matrix((vals, (rows, cols)), shape=(D, D))


# ---- the problem: SCF, orbitals, Hamiltonian ------------------------------------------------------------

class Problem:
    def __init__(self, atoms, basis_file, charge, mult, ref, conv_tol_grad=1e-10):
        bas = {s: parse_gaussian.load(str(ROOT / "basis" / basis_file), s) for s in {a for a, _ in atoms}}
        mol = gto.M(atom=[[s, tuple(x)] for s, x in atoms], basis=bas, unit="Bohr", charge=charge, spin=mult - 1,
                    cart=False, verbose=0)
        mf = {"RHF": scf.RHF, "UHF": scf.UHF, "ROHF": scf.ROHF}[ref](mol)
        mf.conv_tol = 1e-13
        mf.conv_tol_grad = conv_tol_grad
        mf.max_cycle = 400
        mf.kernel()
        if not mf.converged:
            raise RuntimeError("SCF did not converge")
        self.mol, self.mf, self.ref = mol, mf, ref
        self.e_scf = float(mf.e_tot)
        n = mol.nao
        na, nb = mol.nelec
        hcore = mf.get_hcore()
        if ref == "RHF":
            Ca = Cb = mf.mo_coeff
        elif ref == "UHF":
            Ca, Cb = mf.mo_coeff
        else:  # ROHF: semicanonical orbitals of the alpha and beta Fock operators
            C, occ = mf.mo_coeff, mf.mo_occ
            order = np.argsort(-occ, kind="stable")   # doubly, singly occupied, virtual
            C = C[:, order]
            dma = C[:, :na] @ C[:, :na].T
            dmb = C[:, :nb] @ C[:, :nb].T
            vj, vk = mf.get_jk(mol, np.array([dma, dmb]))
            Fa = hcore + vj[0] + vj[1] - vk[0]
            Fb = hcore + vj[0] + vj[1] - vk[1]

            def semi(F, nocc):
                out = []
                for blk in (C[:, :nocc], C[:, nocc:]):
                    w, U = np.linalg.eigh(blk.T @ F @ blk)
                    out.append(blk @ U)
                return np.hstack(out)

            Ca, Cb = semi(Fa, na), semi(Fb, nb)
            self.C_semi = (Ca, Cb)
        self.space = Space(n, na, nb)
        N = 2 * n
        h = np.zeros((N, N))
        h[:n, :n] = Ca.T @ hcore @ Ca
        h[n:, n:] = Cb.T @ hcore @ Cb
        eri = mol.intor("int2e")

        def mo(C1, C2, C3, C4):
            return np.einsum("pqrs,pi,qj,rk,sl->ijkl", eri, C1, C2, C3, C4, optimize=True)

        g = np.zeros((N, N, N, N))  # (pq|rs) over spin orbitals
        g[:n, :n, :n, :n] = mo(Ca, Ca, Ca, Ca)
        g[n:, n:, n:, n:] = mo(Cb, Cb, Cb, Cb)
        g[:n, :n, n:, n:] = mo(Ca, Ca, Cb, Cb)
        g[n:, n:, :n, :n] = g[:n, :n, n:, n:].transpose(2, 3, 0, 1)
        phys = g.transpose(0, 2, 1, 3)  # <pq|rs> = (pr|qs)
        V = phys - phys.transpose(0, 1, 3, 2)
        occ = self.space.occ
        fock = h + np.einsum("pjqj->pq", V[:, occ][:, :, :, occ])
        self.eps = np.diag(fock).copy()
        vir = self.space.vir
        offdiag = max(np.max(np.abs(fock[np.ix_(occ, occ)] - np.diag(self.eps[occ]))),
                      np.max(np.abs(fock[np.ix_(vir, vir)] - np.diag(self.eps[vir]))))
        if offdiag > 1e-8:
            raise RuntimeError(f"orbitals are not (semi)canonical: |f_oo|,|f_vv| off-diagonal {offdiag:.1e}")
        self.f_ov = float(np.max(np.abs(fock[np.ix_(occ, vir)])))
        self.H = hamiltonian_matrix(self.space, h, V)
        self.e_nuc = float(mol.energy_nuc())
        self.e_ref_el = float(self.H[self.space.ref, self.space.ref])
        if abs(self.e_ref_el + self.e_nuc - self.e_scf) > 1e-9:
            raise RuntimeError("<0|H|0> differs from the SCF energy")
        D = self.space.dim
        self.Hbar = (self.H - self.e_ref_el * sps.identity(D, format="csr")).tocsr()
        self.ref_vec = np.zeros(D)
        self.ref_vec[self.space.ref] = 1.0
        self.h0 = np.array([sum(self.eps[i] for i in range(N) if d >> i & 1) for d in self.space.dets])
        self._ranks = {}

    def rank(self, p):
        if p not in self._ranks:
            self._ranks[p] = ClusterRank(self.space, p)
        return self._ranks[p]

    def denominators(self, p):
        return np.array([sum(self.eps[a] for a in A) - sum(self.eps[i] for i in I) for A, I in self.rank(p).exc])

    # -- Full-CI ------------------------------------------------------------------------------------------------
    def full_ci(self):
        if self.space.dim <= 4000:
            w = np.linalg.eigvalsh(self.H.toarray())
            return float(w[0]) + self.e_nuc
        import scipy.sparse.linalg as spla
        w = spla.eigsh(self.H, k=1, which="SA", tol=1e-13)[0]
        return float(w[0]) + self.e_nuc

    # -- Rayleigh-Schroedinger perturbation theory ------------------------------------------------------------
    def mpn(self, nmax=5):
        r = self.space.ref
        e0 = self.h0[r]
        V = (self.H - sps.diags(self.h0)).tocsr()
        denom = e0 - self.h0
        denom[r] = 1.0
        psi = [self.ref_vec.copy()]
        E = [e0, float((V @ self.ref_vec)[r])]
        for k in range(1, nmax):
            rhs = V @ psi[k - 1]
            for j in range(1, k + 1):
                rhs = rhs - E[j] * psi[k - j]
            new = rhs / denom
            new[r] = 0.0
            psi.append(new)
            E.append(float((V @ psi[k])[r]))
        orders = {f"E({k})": E[k] for k in range(2, nmax + 1)}
        totals, total = {}, self.e_nuc + E[0] + E[1]
        for k in range(2, nmax + 1):
            total += E[k]
            totals[f"MP{k}"] = total
        return totals, orders

    # -- truncated CI -------------------------------------------------------------------------------------------
    def ci(self, n):
        keep = np.nonzero(self.space.level <= n)[0]
        w, v = np.linalg.eigh(self.H[keep][:, keep].toarray())
        r = int(np.nonzero(keep == self.space.ref)[0][0])
        k = int(np.argmax(np.abs(v[r, :])))
        c = np.zeros(self.space.dim)
        c[keep] = v[:, k] / v[r, k]
        return float(w[k]) + self.e_nuc, c

    # -- nonlinear amplitude equations: Jacobi steps with orbital-energy denominators and DIIS ---------------
    def solve(self, ranks, residual, tol=1e-12, maxit=500):
        t = {p: np.zeros(len(self.rank(p).exc)) for p in ranks}
        Dn = {p: self.denominators(p) for p in ranks}
        hx, he = [], []
        for _ in range(maxit):
            R, E = residual(t)
            step = {p: -R[p] / Dn[p] for p in ranks}
            err = max(float(np.max(np.abs(step[p]))) if step[p].size else 0.0 for p in ranks)
            if err < tol:
                return t, E
            x = np.concatenate([t[p] + step[p] for p in ranks])
            hx.append(x); he.append(np.concatenate([step[p] for p in ranks]))
            hx, he = hx[-10:], he[-10:]
            m = len(hx)
            if m >= 2:
                B = -np.ones((m + 1, m + 1)); B[m, m] = 0.0
                for i in range(m):
                    for j in range(m):
                        B[i, j] = he[i] @ he[j]
                rhs = np.zeros(m + 1); rhs[m] = -1.0
                try:
                    c = np.linalg.solve(B, rhs)
                    x = sum(c[i] * hx[i] for i in range(m))
                except np.linalg.LinAlgError:
                    pass
            pos = 0
            for p in ranks:
                t[p] = x[pos:pos + len(t[p])]
                pos += len(t[p])
        raise RuntimeError("amplitude equations did not converge")

    def matrices(self, t):
        return {p: self.rank(p).matrix(t[p]) for p in t}

    def comm_ref(self, A):
        """[H-bar, A]|0> = (H A)_C|0>"""
        return self.Hbar @ (A @ self.ref_vec) - A @ (self.Hbar @ self.ref_vec)

    def dcomm_ref(self, A, B):
        """[[H-bar, A], B]|0> = (H A B)_C|0> for commuting excitation operators A, B"""
        Hb, ref = self.Hbar, self.ref_vec
        Bref = B @ ref
        return Hb @ (A @ Bref) - A @ (Hb @ Bref) - B @ (Hb @ (A @ ref)) + B @ (A @ (Hb @ ref))

    # -- coupled cluster ----------------------------------------------------------------------------------------
    def cc(self, n):
        ranks = list(range(1, n + 1))
        Hb, ref = self.Hbar, self.ref_vec
        nel = self.space.na + self.space.nb

        def expv(T, v, s):
            out, term = v.copy(), v.copy()
            for k in range(1, nel + 1):   # T^k |...> vanishes beyond the number of electrons
                term = s * (T @ term) / k
                out = out + term
            return out

        def residual(t):
            T = sum(self.matrices(t).values())
            w = expv(T, Hb @ expv(T, ref, 1.0), -1.0)
            return {p: self.rank(p).project(w) for p in ranks}, float(w[self.space.ref])

        t, E = self.solve(ranks, residual)
        return E + self.e_ref_el + self.e_nuc, t

    # -- quadratic CI: Cremer and He, TCA 88 (1994) 47, Eqs. (79)-(83), (89)-(92) ------------------------------
    @staticmethod
    def qci_linear_terms(p, n):
        """the cluster ranks i of the linear terms H-bar T_i in the p-fold equation (Eqs. (90)-(92));
        0 stands for the constant term H-bar|0> ("1"), kept in the S and D equations"""
        lo = 0 if p <= 2 else p - 1
        return [i for i in range(lo, min(p + 2, n) + 1)]

    @staticmethod
    def qci_quadratic_term(p):
        """the connected quadratic term of the p-fold equation: (weight, rank a, rank b) for (H T_a T_b)_C"""
        if p == 1:
            return 1.0, 1, 2      # (H T1 T2)_C, Eq. (80)
        if p == 2:
            return 0.5, 2, 2      # (H T2^2/2)_C, Eq. (81)
        return 1.0, 2, p          # (H T2 T_p)_C, Eqs. (82), (83), (92)

    def qci(self, n, without=0):
        """`without`: the rank p whose quadratic term is left out (0: none), to see whether a test notices it"""
        ranks = list(range(1, n + 1))
        h0 = self.Hbar @ self.ref_vec

        def residual(t):
            T = self.matrices(t)
            R = {}
            for p in ranks:
                v = np.zeros(self.space.dim)
                for i in self.qci_linear_terms(p, n):
                    v += h0 if i == 0 else self.comm_ref(T[i])
                w, a, b = self.qci_quadratic_term(p)
                if p != without:
                    v += w * self.dcomm_ref(T[a], T[b])
                R[p] = self.rank(p).project(v)
            E = float(self.ref_vec @ (self.Hbar @ (T[1] @ self.ref_vec + T[2] @ self.ref_vec)))
            return R, E

        t, E = self.solve(ranks, residual)
        return E + self.e_ref_el + self.e_nuc, t

    def qcisd_unlinked(self):
        """QCISD in the unlinked form of Pople, Head-Gordon and Raghavachari (1987), HF references"""
        Hb, ref = self.Hbar, self.ref_vec

        def residual(t):
            T = self.matrices(t)
            T1r, T2r = T[1] @ ref, T[2] @ ref
            E = float(ref @ (Hb @ T2r))
            s = Hb @ (T1r + T2r + T[1] @ T2r)
            d = Hb @ (ref + T1r + T2r + 0.5 * (T[2] @ T2r))
            return {1: self.rank(1).project(s) - E * t[1], 2: self.rank(2).project(d) - E * t[2]}, E

        t, E = self.solve([1, 2], residual)
        return E + self.e_ref_el + self.e_nuc, t

    # -- perturbative triples ---------------------------------------------------------------------------------
    def triples(self, t1, t2, f):
        T1, T2 = self.rank(1).matrix(t1), self.rank(2).matrix(t2)
        r3 = self.rank(3)
        X = r3.project(self.comm_ref(T2))                                  # (V T2)_C
        Y = r3.project((T1 + T2) @ (self.Hbar @ self.ref_vec))             # (V T1 + F_ov T2)_DC
        t3 = -X / self.denominators(3)
        return float(t3 @ X), f * float(t3 @ Y)


# ---- PySCF cross-checks ---------------------------------------------------------------------------------------

def pyscf_checks(p, energies):
    """differences (this program - PySCF) for the methods PySCF has"""
    mf, ref = p.mf, p.ref
    out = {}
    nel = sum(p.mol.nelec)
    norb = p.mol.nao
    if ref == "RHF":
        solver = fci.direct_spin1.FCI()
        mo = (mf.mo_coeff, mf.mo_coeff)
    else:
        solver = fci.direct_uhf.FCI()
        mo = p.C_semi if ref == "ROHF" else mf.mo_coeff
    solver.conv_tol = 1e-14
    hc = mf.get_hcore()
    if ref == "RHF":
        e_fci = solver.kernel(mo[0].T @ hc @ mo[0], ao2mo.full(p.mol, mo[0]), norb, p.mol.nelec, ecore=p.e_nuc)[0]
    else:
        h1 = (mo[0].T @ hc @ mo[0], mo[1].T @ hc @ mo[1])
        eri = (ao2mo.full(p.mol, mo[0]), ao2mo.general(p.mol, (mo[0], mo[0], mo[1], mo[1])), ao2mo.full(p.mol, mo[1]))
        e_fci = solver.kernel(h1, eri, norb, p.mol.nelec, ecore=p.e_nuc)[0]
    out["Full-CI"] = energies["Full-CI"] - float(e_fci)
    m = {"RHF": mp.MP2, "UHF": mp.UMP2, "ROHF": mp.ROMP2}[ref](mf)
    m.kernel()
    if "MP2" in energies:
        out["MP2"] = energies["MP2"] - float(m.e_tot)
    if "CISD" in energies:
        c = ci.CISD(mf)
        c.conv_tol = 1e-13
        c.kernel()
        out["CISD"] = energies["CISD"] - float(c.e_tot)
    if "CCSD" in energies or "CCSD(T)" in energies:
        if ref == "ROHF":
            mfu = scf.addons.convert_to_uhf(mf)
            c = cc.UCCSD(mfu, mo_coeff=p.C_semi)
        else:
            c = cc.CCSD(mf)
        c.conv_tol = 1e-13
        c.conv_tol_normt = 1e-11
        c.max_cycle = 500
        c.kernel()
        if "CCSD" in energies:
            out["CCSD"] = energies["CCSD"] - float(c.e_tot)
        if "CCSD(T)" in energies and nel >= 3:
            out["CCSD(T)"] = energies["CCSD(T)"] - float(c.e_tot + c.ccsd_t())
    return out


ALL = ["MP2", "MP3", "MP4", "MP5", "CISD", "CISD(T)", "CISDT", "CISDTQ", "QCISD", "QCISD(T)", "QCISDT", "QCISDTQ",
       "CCSD", "CCSD(T)", "CCSDT", "CCSDTQ"]
HIGH = ["CISDTQ5", "CISDTQ56", "QCISDTQ5", "QCISDTQ56", "CCSDTQ5", "CCSDTQ56"]  # 29.0
NO_TRIPLES = [m for m in ALL if not m.endswith("(T)")]
LEVELS = {2: "SD", 3: "SDT", 4: "SDTQ", 5: "SDTQ5", 6: "SDTQ56"}
EXACT = {f + s: n for f in ("CI", "CC") for n, s in LEVELS.items()}  # method: highest rank


def run_case(name, atoms, basis_file, charge, mult, ref, methods, purpose, high=False):
    t0 = time.time()
    p = Problem(atoms, basis_file, charge, mult, ref, 1e-11 if high else 1e-10)
    nel = p.space.na + p.space.nb
    out = {"name": name, "purpose": purpose, "basis_file": basis_file, "charge": charge, "multiplicity": mult,
           "reference": ref, "atoms": [[s, [float(x) for x in xyz]] for s, xyz in atoms], "scf": p.e_scf,
           "determinants": p.space.dim, "electrons": nel, "energies": {}}
    E = out["energies"]
    E["Full-CI"] = p.full_ci()
    if any(m.startswith("MP") for m in methods):
        totals, orders = p.mpn(6 if high else 5)
        E.update({k: v for k, v in totals.items() if k in methods})
        out["mp_orders"] = orders
    norms = {}

    def keep_norms(method, amplitudes):
        norms[method] = [float(np.linalg.norm(amplitudes[r])) for r in sorted(amplitudes)]

    for n, name_ci in ((n, "CI" + s) for n, s in LEVELS.items()):
        if name_ci in methods or (n == 2 and "CISD(T)" in methods):
            e, c = p.ci(n)
            if name_ci in methods:
                E[name_ci] = e
                if high:
                    keep_norms(name_ci, {r: p.rank(r).project(c) for r in range(1, n + 1)})
            if n == 2 and "CISD(T)" in methods:
                e4, e5 = p.triples(p.rank(1).project(c), p.rank(2).project(c), 2.0)
                E["CISD(T)"] = e + e4 + e5
    for n, name_q in ((n, "QCI" + s) for n, s in LEVELS.items()):
        if name_q in methods or (n == 2 and "QCISD(T)" in methods):
            e, t = p.qci(n)
            if name_q in methods:
                E[name_q] = e
                if high:
                    keep_norms(name_q, t)
                    if n >= 5 and len(t[n]):
                        out.setdefault("quadratic_term_effects", {})[name_q] = e - p.qci(n, without=n)[0]
            if n == 2 and "QCISD(T)" in methods:
                e4, e5 = p.triples(t[1], t[2], 2.0)
                E["QCISD(T)"] = e + e4 + e5
            if n == 2 and ref != "ROHF":
                out["qcisd_unlinked_minus_connected"] = p.qcisd_unlinked()[0] - e
    for n, name_c in ((n, "CC" + s) for n, s in LEVELS.items()):
        if name_c in methods or (n == 2 and "CCSD(T)" in methods):
            e, t = p.cc(n)
            if name_c in methods:
                E[name_c] = e
                if high:
                    keep_norms(name_c, t)
            if n == 2 and "CCSD(T)" in methods:
                e4, e5 = p.triples(t[1], t[2], 1.0)
                E["CCSD(T)"] = e + e4 + e5
    if high:
        out["amplitude_norms"] = norms
        for k, v in out.get("quadratic_term_effects", {}).items():
            print(f"  {name:10s} {ref:4s} {k:9s} effect of the quadratic term of the highest rank {v:+.1e}", flush=True)
    out["pyscf_differences"] = pyscf_checks(p, E)
    # exactness of CI-n and CC-n for n >= the number of electrons
    out["exact_minus_full_ci"] = {m: E[m] - E["Full-CI"] for m, n in EXACT.items() if m in E and n >= nel}
    for k, v in E.items():
        print(f"  {name:10s} {ref:4s} {k:9s} {v:.12f}", flush=True)
    for k, v in out["pyscf_differences"].items():
        print(f"  {name:10s} {ref:4s} {k:9s} - PySCF {v:+.1e}", flush=True)
    for k, v in out["exact_minus_full_ci"].items():
        print(f"  {name:10s} {ref:4s} {k:9s} - Full-CI {v:+.1e}", flush=True)
    if "qcisd_unlinked_minus_connected" in out:
        print(f"  {name:10s} {ref:4s} QCISD unlinked (PHR) - connected (Cremer-He) {out['qcisd_unlinked_minus_connected']:+.1e}")
    print(f"  {name}: {p.space.dim} determinants, max |f_ov| {p.f_ov:.1e}, {time.time() - t0:.0f} s", flush=True)
    return out


def cases():
    R = 1.0 / BOHR
    a = lambda s, x, y, z: [s, (x * R, y * R, z * R)]  # noqa: E731  (angstrom -> bohr)
    h2o_c1 = [a("O", 0, 0, 0), a("H", 0.77, 0.05, 0.59), a("H", -0.72, -0.03, 0.64)]
    oh = [a("O", 0, 0, 0), a("H", 0, 0, 0.98)]
    ch2 = [a("C", 0, 0, 0), a("H", 0, 0.9906, 0.4537), a("H", 0, -0.9906, 0.4537)]
    return [
        # every method on each reference (RHF, UHF, ROHF)
        ("H2O-C1", h2o_c1, "sto-3g.gbs", 0, 1, "RHF", ALL, "R-06 reproducer (review A.3); all methods, RHF"),
        ("H2O", [a("O", 0, 0, 0), a("H", 1.4 * 0.7570, 0, 1.4 * 0.5859), a("H", -1.4 * 0.7570, 0, 1.4 * 0.5859)],
         "sto-3g.gbs", 0, 1, "RHF", ALL, "stretched water (strong correlation); all methods, RHF"),
        ("OH", oh, "sto-3g.gbs", 0, 2, "UHF", ALL, "doublet; all methods, UHF"),
        ("CH2", ch2, "sto-3g.gbs", 0, 3, "UHF", ALL, "triplet; all methods, UHF"),
        ("LiH", [a("Li", 0, 0, 0), a("H", 0, 0, 1.75)], "6-31g.gbs", 0, 1, "RHF", ALL,
         "more virtual orbitals; all methods, RHF (quadruples not run by the C++ test)"),
        ("OH", oh, "sto-3g.gbs", 0, 2, "ROHF", ALL, "doublet; all methods, ROHF (semicanonical H0)"),
        ("CH2", ch2, "sto-3g.gbs", 0, 3, "ROHF", ALL, "triplet; all methods, ROHF (semicanonical H0)"),
        ("H2O+", [a("O", 0, 0, 0.02), a("H", 0.80, 0.03, 0.55), a("H", -0.73, 0, 0.61)], "sto-3g.gbs", 1, 2, "ROHF",
         ALL, "doublet cation, no symmetry; all methods, ROHF"),
        # exactness: CI-n = CC-n = Full-CI for n electrons (2, 3, 4), closed and open shells
        ("HeH+", [a("He", 0, 0, 0), a("H", 0, 0, 0.774)], "6-31g.gbs", 1, 1, "RHF",
         ["CISD", "CCSD", "QCISD"], "2 electrons, closed shell"),
        ("H2-t", [a("H", 0, 0, 0), a("H", 0, 0, 1.2)], "6-31g.gbs", 0, 3, "UHF", ["CISD", "CCSD"], "2 electrons, triplet"),
        ("H2-t", [a("H", 0, 0, 0), a("H", 0, 0, 1.2)], "6-31g.gbs", 0, 3, "ROHF", ["CISD", "CCSD"], "2 electrons, triplet"),
        ("Li", [a("Li", 0, 0, 0)], "6-31g.gbs", 0, 2, "UHF", ["CISDT", "CCSDT", "QCISDT"], "3 electrons, doublet"),
        ("Li", [a("Li", 0, 0, 0)], "6-31g.gbs", 0, 2, "ROHF", ["CISDT", "CCSDT", "QCISDT"], "3 electrons, doublet"),
        ("LiH-s", [a("Li", 0, 0, 0), a("H", 0, 0, 1.6)], "sto-3g.gbs", 0, 1, "RHF", ["CISDTQ", "CCSDTQ", "QCISDTQ"],
         "4 electrons, closed shell"),
        ("LiH-t", [a("Li", 0, 0, 0), a("H", 0, 0, 2.0)], "sto-3g.gbs", 0, 3, "UHF", ["CISDTQ", "CCSDTQ", "QCISDTQ"],
         "4 electrons, triplet"),
        ("LiH-t", [a("Li", 0, 0, 0), a("H", 0, 0, 2.0)], "sto-3g.gbs", 0, 3, "ROHF", ["CISDTQ", "CCSDTQ", "QCISDTQ"],
         "4 electrons, triplet"),
    ]


def high_cases():
    """29.0: (case, slow): MP6 and the methods with five- and six-fold excitations"""
    R = 1.0 / BOHR
    a = lambda s, x, y, z: [s, (x * R, y * R, z * R)]  # noqa: E731  (angstrom -> bohr)
    h8 = [a("H", 0, 0, 1.4 * k) for k in range(8)]
    r = 1.6
    ch3 = [a("C", 0, 0, 0.12)] + [a("H", r * np.cos(2 * np.pi * k / 3), (1.02 if k else 1.0) * r * np.sin(2 * np.pi * k / 3), 0)
                                  for k in range(3)]
    out = [((*c[:6], ["MP2", "MP3", "MP4", "MP5", "MP6"], "MP6, order by order"), False) for c in cases() if c[6] is ALL]
    for ref in ("UHF", "ROHF"):
        out.append((("B", [a("B", 0, 0, 0)], "6-31g.gbs", 0, 2, ref, ["CISDTQ5", "CCSDTQ5", "QCISDTQ5", "MP6"],
                     "5 electrons: CISDTQ5 = CCSDTQ5 = Full-CI"), False))
        out.append((("C", [a("C", 0, 0, 0)], "6-31g.gbs", 0, 3, ref, HIGH + ["MP6"],
                     "6 electrons, triplet: CISDTQ56 = CCSDTQ56 = Full-CI"), True))
    out.append((("BH", [a("B", 0, 0, 0), a("H", 0, 0, 2.4)], "sto-3g.gbs", 0, 1, "RHF", NO_TRIPLES + ["MP6"] + HIGH,
                 "6 electrons, stretched: CISDTQ56 = CCSDTQ56 = Full-CI"), False))
    everything = NO_TRIPLES + ["MP6"] + HIGH
    out.append((("H8", h8, "sto-3g.gbs", 0, 1, "RHF", everything, "8 electrons, stretched chain; all methods, RHF"), True))
    out.append((("CH3", ch3, "sto-3g.gbs", 0, 2, "UHF", everything, "9 electrons, stretched; all methods, UHF"), True))
    out.append((("CH3", ch3, "sto-3g.gbs", 0, 2, "ROHF", everything, "9 electrons, stretched; all methods, ROHF"), True))
    return out


def compare(res, stored, name, failures):
    """largest |recomputed - stored| of the energies of one case"""
    s = stored.get((res["name"], res["reference"]))
    if s is None:
        failures.append(f"{res['name']} {res['reference']}: not in {name}")
        return 0.0
    worst = 0.0
    for k, v in res["energies"].items():
        d = v - s["energies"].get(k, float("nan"))
        worst = max(worst, abs(d)) if d == d else float("inf")
        if not abs(d) <= CHECK_TOL:
            failures.append(f"{res['name']} {res['reference']} {k}: recomputed - stored {d:+.1e}")
    return worst


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true", help="recompute and compare with the stored values")
    ap.add_argument("--only", nargs="*", help="case names (with --check: compare only these)")
    ap.add_argument("--slow", action="store_true", help="29.0: also the slow molecules of the second file")
    ap.add_argument("--high", action="store_true", help="29.0: only the second file (MP6, five- and six-fold excitations)")
    args = ap.parse_args()
    out, high, failures = [], [], []
    todo = [] if args.high else [(c, False, False) for c in cases()]
    todo += [(c, True, slow) for c, slow in high_cases()]
    for c, second, slow in todo:
        if (args.only and c[0] not in args.only) or (slow and not args.slow):
            continue
        print(f"{c[0]} ({c[5]}, {c[2]}): {c[7]}", flush=True)
        res = run_case(*c, high=second)
        if second:
            res["slow"] = slow
        (high if second else out).append(res)
        for k, v in res.get("quadratic_term_effects", {}).items():
            if c[0] in ("H8", "CH3") and abs(v) < MIN_EFFECT:
                failures.append(f"{c[0]} {c[5]} {k}: the quadratic term of the highest rank changes the energy by only {v:+.1e}")
        bad = {k: v for k, v in res["pyscf_differences"].items() if abs(v) > PYSCF_TOL}
        bad.update({k: v for k, v in res["exact_minus_full_ci"].items() if abs(v) > CHECK_TOL})
        if abs(res.get("qcisd_unlinked_minus_connected", 0.0)) > CHECK_TOL:
            bad["QCISD unlinked - connected"] = res["qcisd_unlinked_minus_connected"]
        for k, v in bad.items():
            failures.append(f"{c[0]} {c[5]} {k}: {v:+.1e}")
    if args.check:
        worst = 0.0
        for results, path in ((out, OUT), (high, OUT_HIGH)):
            stored = {(c["name"], c["reference"]): c for c in json.loads(path.read_text())["cases"]}
            for res in results:
                worst = max(worst, compare(res, stored, path.name, failures))
        print(f"largest |recomputed - stored| {worst:.1e} E_h (tolerance {CHECK_TOL:.0e})")
    elif not args.only:
        if not args.high:
            OUT.write_text(json.dumps({"cases": out, "bohr_in_angstrom": BOHR}, indent=1) + "\n")
            print("wrote", OUT.relative_to(ROOT))
        if args.slow:
            OUT_HIGH.write_text(json.dumps({"cases": high, "bohr_in_angstrom": BOHR}, indent=1) + "\n")
            print("wrote", OUT_HIGH.relative_to(ROOT))
        else:
            print(f"{OUT_HIGH.name} is written with --slow only")
    for f in failures:
        print("FAIL", f)
    print("all checks passed" if not failures else f"{len(failures)} failures")
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
