#!/usr/bin/env python3
"""Stabiliser groups of monomial ADHM data for SP(n) instantons, gauge group O(k), by brute force.

Data: K = C^k with a symmetric form Q, two self-adjoint traceless maps B1, B2 of K, and J in K (x) W.
Every non-zero entry is a root of unity times a generic number (a "tag").  A group element is (g, c):
g in O(K) monomial, c in C*, acting by  B_a -> c^(wB_a) g B_a g^-1,  J_col -> c^(wJ_col) g J_col.
All exponents are kept in Z/L.  Standard library only.
"""
from fractions import Fraction as Fr
from itertools import permutations, product
from math import gcd

def lcm(a, b): return a * b // gcd(a, b)

class Pt:
    def __init__(self, k, Q, B=(None, None), J=None, wJ=(), frozen=()):
        self.k, self.Q, self.frozen = k, set(Q), set(frozen)
        self.B = [dict(b or {}) for b in B]       # (i, j) -> (exponent as Fraction mod 1, tag)
        self.J = dict(J or {})                    # (i, col) -> (exponent, tag)
        self.wJ = tuple(wJ)
    def add_points(self, m):
        """m more point defects at the origin: m orthonormal vectors with no B and no J."""
        k = self.k
        return Pt(k + m, self.Q | {(i, i) for i in range(k, k + m)}, self.B, self.J, self.wJ, self.frozen)

def stabiliser(pt, wB, L):
    """all (sigma, d, t): g e_i = zeta^d_i e_sigma(i), c = zeta^t, zeta = exp(2 pi i / L), fixing the data."""
    k = pt.k
    def ex(e):
        v = e * L
        assert v.denominator == 1, 'L too small for the data'
        return int(v) % L
    out = []
    for sg in permutations(range(k)):
        if any((sg[i], sg[j]) not in pt.Q for (i, j) in pt.Q): continue
        if any(sg[i] != i for i in pt.frozen): continue
        ok = True
        for b in pt.B:
            for (i, j), (e, tag) in b.items():
                if (sg[i], sg[j]) not in b or b[(sg[i], sg[j])][1] != tag: ok = False
        for (i, col), (e, tag) in pt.J.items():
            if (sg[i], col) not in pt.J or pt.J[(sg[i], col)][1] != tag: ok = False
        if not ok: continue
        for t in range(L):
            cand = [None] * k
            good = True
            for (i, col), (e, tag) in pt.J.items():          # t wJ + d_i + e = e'
                v = (ex(pt.J[(sg[i], col)][0]) - ex(e) - t * pt.wJ[col]) % L
                if cand[i] is None: cand[i] = {v}
                else: cand[i] &= {v}
            for (i, j) in pt.Q:
                if i == j:
                    s = {x for x in range(L) if (2 * x) % L == 0}
                    cand[i] = s if cand[i] is None else cand[i] & s
            for a, b in enumerate(pt.B):
                for (i, j), (e, tag) in b.items():
                    if i == j and (t * wB[a] + ex(e) - ex(b[(sg[i], sg[i])][0])) % L: good = False
            for i in pt.frozen: cand[i] = {0} if cand[i] is None else cand[i] & {0}
            if not good or any(c is not None and not c for c in cand): continue
            cand = [sorted(c) if c is not None else range(L) for c in cand]
            for d in product(*cand):
                if any((d[i] + d[j]) % L for (i, j) in pt.Q): continue
                bad = False
                for a, b in enumerate(pt.B):
                    for (i, j), (e, tag) in b.items():
                        if (t * wB[a] + d[i] - d[j] + ex(e) - ex(b[(sg[i], sg[j])][0])) % L: bad = True; break
                    if bad: break
                if not bad: out.append((sg, d, t))
    return out

def mul(x, y, L):
    (s1, d1, t1), (s2, d2, t2) = x, y
    k = len(s1)
    return (tuple(s1[s2[i]] for i in range(k)), tuple((d2[i] + d1[s2[i]]) % L for i in range(k)), (t1 + t2) % L)

def classes(G, L):
    S = set(G)
    inv = {}
    k = len(G[0][0])
    e = (tuple(range(k)), (0,) * k, 0)
    assert e in S
    for x in G:
        for y in G:
            if mul(x, y, L) == e: inv[x] = y; break
    assert len(inv) == len(G), 'not a group'
    seen, cls = set(), []
    for x in G:
        if x in seen: continue
        orb = {mul(mul(h, x, L), inv[h], L) for h in G}
        assert orb <= S
        seen |= orb; cls.append(sorted(orb))
    return cls

def label(x, L):
    """conjugacy class of (g, c) in O(k) x C*: c, and the eigenvalues of g (as fractions of a turn)."""
    sg, d, t = x
    k = len(sg)
    eig, seen = [], set()
    for i in range(k):
        if i in seen: continue
        cyc, j = [], i
        while j not in seen:
            seen.add(j); cyc.append(j); j = sg[j]
        D, r = sum(d[j] for j in cyc), len(cyc)
        eig += [Fr(D + L * m, r * L) % 1 for m in range(r)]
    return (Fr(t, L) % 1, tuple(sorted(eig)))

def check_data(pt):
    """Q B symmetric, B traceless, [B1, B2] = 0 (numerically, tags set to 1); J columns are pairwise
    isotropic in W by construction, so the moment map is [B1, B2] alone."""
    import cmath
    k = pt.k
    def mat(b):
        M = [[0j] * k for _ in range(k)]
        for (i, j), (e, tag) in b.items(): M[i][j] = cmath.exp(2j * cmath.pi * float(e))
        return M
    Qm = [[1.0 if (i, j) in pt.Q else 0.0 for j in range(k)] for i in range(k)]
    def mm(A, B): return [[sum(A[i][l] * B[l][j] for l in range(k)) for j in range(k)] for i in range(k)]
    Ms = [mat(b) for b in pt.B]
    for M in Ms:
        QB = mm(Qm, M)
        if any(abs(QB[i][j] - QB[j][i]) > 1e-9 for i in range(k) for j in range(k)): return False
    C = mm(Ms[0], Ms[1]); D = mm(Ms[1], Ms[0])
    return all(abs(C[i][j] - D[i][j]) < 1e-9 for i in range(k) for j in range(k))
