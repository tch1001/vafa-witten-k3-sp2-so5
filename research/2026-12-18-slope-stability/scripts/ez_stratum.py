"""Slope stability, the stratum with double dual V = E_Z (+) O^(N-2), Z of length 2, no defects.

E_Z is the non-split extension 0 -> O -> E_Z -> I_Z -> 0 (Ext^1(I_Z, O) = C for len Z = 2; locally free;
strictly slope-semistable, Gieseker-unstable).  For N = 4 it is the only locally free slope-semistable
symplectic bundle with c1 = 0, c2 = 2 (by hand: h^0(V) >= 3 forces O^3 in V with quotient I_Z).

Model (by hand, see README): at a generic fibre take the basis (s, e~, u_1, ..., u_{N-2}) with s the
section of E_Z, t: E_Z -> I_Z in O with t(s) = 0, t(e~) = 1, N_E = s t.  Then End(V) is the algebra A of
matrices (columns = images)

    s   -> alpha s
    e~  -> beta s + alpha e~ + sum y_j u_j
    u_j -> x_j s + sum_i M_ij u_i

(dim 2 + 2(N-2) + 2(N-2) + (N-2)^2).  Global 2-forms: omega(s, e~) = a, omega(e~, u_j) = b_j,
omega(u_i, u_j) = c_ij, omega(s, u_j) = 0; nondegenerate iff a != 0 and c nondegenerate.
Slope-0 saturated subsheaves: rank 1 = lines in span(s, u) (sections); rank 2 = 2-planes in span(s, u)
and graphs span(s, e~ + y.u).  Weight as in slope_local.py; count

    c_EZ(q) = sum_{omega nondeg} sum_{Phi in A, omega-skew, nilpotent} w / |Aut V|,

contribution to charge 2 = e(Hilb^2 K3) c_EZ(1) = 324 c_EZ(1).
Usage: python3 ez_stratum.py N p [p ...] [--all-forms]
"""
import sys, itertools
from fractions import Fraction as F
import numpy as np


def rank(M, p):
    M = [[int(x) % p for x in r] for r in M]
    r = 0; rows = len(M); cols = len(M[0]) if M else 0
    for c in range(cols):
        pr = next((i for i in range(r, rows) if M[i][c]), None)
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [x * inv % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r


def subspaces_of(p, basis, d):
    """d-dim subspaces of span(basis) (vectors in F_p^n), as lists of spanning vectors"""
    k = len(basis); out = []
    for piv in itertools.combinations(range(k), d):
        free = [(i, c) for i, pc in enumerate(piv) for c in range(pc + 1, k) if c not in piv]
        for vals in itertools.product(range(p), repeat=len(free)):
            C = [[0] * k for _ in range(d)]
            for i, pc in enumerate(piv): C[i][pc] = 1
            for (i, c), v in zip(free, vals): C[i][c] = v
            out.append([[sum(C[i][j] * basis[j][t] for j in range(k)) % p for t in range(len(basis[0]))] for i in range(d)])
    return out


class Model:
    def __init__(s, N, p):
        s.N, s.p, s.m = N, p, N - 2
        n = N
        e = np.eye(n, dtype=np.int64)
        S, Et, U = e[0], e[1], [e[2 + j] for j in range(s.m)]
        s.lines = subspaces_of(p, [list(S)] + [list(u) for u in U], 1)
        planes = subspaces_of(p, [list(S)] + [list(u) for u in U], 2) if s.m >= 1 else []
        graphs = []
        for y in itertools.product(range(p), repeat=s.m):
            v = list(Et.copy())
            for j in range(s.m): v[2 + j] = y[j]
            graphs.append([list(S), v])
        s.planes = planes + graphs
        s.basis_A = s._algebra_basis()

    def _algebra_basis(s):
        n, m = s.N, s.m
        B = []
        def mat(entries):
            M = np.zeros((n, n), dtype=np.int64)
            for (i, j), v in entries.items(): M[i, j] = v
            return M
        B.append(mat({(0, 0): 1, (1, 1): 1}))          # alpha
        B.append(mat({(0, 1): 1}))                      # beta: e~ -> s
        for j in range(m):
            B.append(mat({(0, 2 + j): 1}))              # x_j: u_j -> s
            B.append(mat({(2 + j, 1): 1}))              # y_j: e~ -> u_j
        for i in range(m):
            for j in range(m):
                B.append(mat({(2 + i, 2 + j): 1}))      # M_ij
        return B

    def gram(s, a, b, c):
        n = s.N; O = np.zeros((n, n), dtype=np.int64)
        O[0, 1] = a; O[1, 0] = -a
        for j in range(s.m):
            O[1, 2 + j] = b[j]; O[2 + j, 1] = -b[j]
        if s.m == 2:
            O[2, 3] = c; O[3, 2] = -c
        return O % s.p

    def forms(s):
        p = s.p
        cs = range(1, p) if s.m == 2 else [0]
        for a in range(1, p):
            for b in itertools.product(range(p), repeat=s.m):
                for c in cs:
                    yield s.gram(a, b, c)

    def higgs(s, Om):
        """all omega-skew elements of A (Om^T-convention: omega(x,y) = x^T Om y; skew: Phi^T Om + Om Phi = 0)"""
        p = s.p; B = s.basis_A; k = len(B)
        eqs = []
        for i in range(s.N):
            for j in range(s.N):
                eqs.append([int(((Bm.T @ Om + Om @ Bm) % p)[i, j]) for Bm in B])
        # nullspace
        sol = nullspace(eqs, p, k)
        out = []
        for coef in itertools.product(range(p), repeat=len(sol)):
            v = [sum(cf * sv[t] for cf, sv in zip(coef, sol)) % p for t in range(k)]
            Phi = sum(int(v[t]) * B[t] for t in range(k)) % p
            out.append(Phi)
        return out

    def weight(s, Om, Phi):
        p = s.p
        if np.any(np.linalg.matrix_power(Phi, s.N) % p):
            return None
        def stable(W):
            img = [list((Phi @ np.array(w)) % p) for w in W]
            return rank(W + img, p) == rank(W, p)
        def iso(W):
            return all(int(np.array(x) @ Om @ np.array(y)) % p == 0 for x in W for y in W)
        Ls = [l for l in s.lines if stable(l)]
        if s.N == 2:
            return F(1) - F(len(Ls), 2)
        Gs = [G for G in s.planes if iso(G) and stable(G)]
        ch = sum(1 for l in Ls for G in Gs if rank(G + l, p) == 2)
        return F(1) - F(len(Ls) + len(Gs), 2) + F(3 * ch, 8)

    def aut_order(s):
        p, m = s.p, s.m
        gl = 1
        for i in range(m): gl *= (p**m - p**i)
        return (p - 1) * p * p**(2 * m) * gl


def nullspace(M, p, ncols):
    M = [[int(x) % p for x in r] for r in M]
    piv = []; r = 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(M)) if M[i][c]), None)
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], p - 2, p); M[r] = [x * inv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    out = []
    for fcol in [c for c in range(ncols) if c not in piv]:
        v = [0] * ncols; v[fcol] = 1
        for i, pc in enumerate(piv): v[pc] = (-M[i][fcol]) % p
        out.append(v)
    return out


def count(N, p, all_forms=False):
    Mo = Model(N, p)
    forms = list(Mo.forms())
    def f(Om):
        tot = F(0); nnil = 0
        for Phi in Mo.higgs(Om):
            w = Mo.weight(Om, Phi)
            if w is None: continue
            nnil += 1; tot += w
        return tot, nnil
    if all_forms:
        tot = sum((f(Om)[0] for Om in forms), F(0))
    else:
        t0, _ = f(forms[0]); tot = len(forms) * t0
    return tot / Mo.aut_order(), len(forms)


if __name__ == '__main__':
    N = int(sys.argv[1]); allf = '--all-forms' in sys.argv
    for p in [int(x) for x in sys.argv[2:] if not x.startswith('--')]:
        c, nf = count(N, p, allf)
        print('N', N, 'p', p, 'forms', nf, 'all_forms' if allf else 'one form x #forms', 'c_EZ', c, flush=True)


def left_kernel_lines(M, p):
    n = M.shape[0]
    k = n - rank([list(r) for r in M.T], p)
    return (p**k - 1) // (p - 1)


def count_defect(N, p):
    """One defect at a point p on top of V = E_Z (+) O^(N-2): F = ker(V -> O_p) via lambda in P(V_p^*),
    Phi-compatible iff lambda Phi_p = 0 (Phi nilpotent).  Slope weight does not depend on lambda.
    Fibre of Phi at p:  p not in Z: the generic-fibre matrix;  p in Z: s(p) = 0 and t_p = 0, so only the
    O^(N-2) block M survives (alpha = 0).  Returns (c_out, c_in)."""
    Mo = Model(N, p)
    forms = list(Mo.forms()); Om = forms[0]
    out = F(0); inn = F(0)
    for Phi in Mo.higgs(Om):
        w = Mo.weight(Om, Phi)
        if w is None: continue
        out += w * left_kernel_lines(Phi, p)
        Pin = Phi.copy(); Pin[0:2, :] = 0; Pin[:, 0:2] = 0
        inn += w * left_kernel_lines(Pin, p)
    a = Mo.aut_order()
    return len(forms) * out / a, len(forms) * inn / a
