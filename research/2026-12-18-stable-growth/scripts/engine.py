#!/usr/bin/env python3
"""Sums over Uhlenbeck strata of twisted rank 4 sheaves on K3, all point strata at once.

strata.py (charge 6 and 7 notes) lists the strata one by one and computes one Kac polynomial
per stratum from Hua's formula.  Here the same two sums

    e-sum     = sum_T e(T) A_T(1)
    sigma-sum = sum_T e(T^sigma) (-1)^D A_T(-1)

are formed with ONE evaluation of Hua's formula per bundle part, for all numbers of points:

  * For a fixed bundle part B (one rank 4 piece; two different rank 2 pieces; one rank 2 piece
    twice) the strata are B + (points with multiplicities lambda), with
    e(configurations) = number of ways to put the multiplicities lambda on distinct points of
    a set of 24 elements.  So

        sum_lambda e(conf_lambda) A_{B + lambda}(q) y^|lambda|
            = sum over dimension vectors l in N^24 of A_{B + 24 point vertices, (d_B, l)}(q) y^|l|,

    the Kac generating function of the quiver "B plus 24 point vertices" with all point
    variables set equal to y.  (Only the Euler number 24 of K3 enters, as in strata.py.)
  * In Hua's formula the point vertices are not joined to each other, so the sum over their
    partitions factorises:  P(X, y) = sum_{pi^B} W_B(pi^B) X^|pi^B| f(pi^B; y)^24,
        f(pi^B; y) = sum_pi q^(sum_b m_b <pi, pi^b>) y^|pi| / b_pi(1/q).
    Only four patterns of f occur, and they do not depend on B:
        r_a = (f[2 l(pi)] / f[0])^24                 one rank 2 vertex with partition (1)
        r_b = (f[4 l(pi)] / f[0])^24                 rank 4 vertex (1), or two rank 2 vertices (1),(1)
        r_c = (f[2 (pi'_1 + pi'_2)] / f[0])^24       rank 2 vertex with partition (2)
        r_d = (f[4 pi'_1] / f[0])^24                 rank 2 vertex with partition (1,1)
    and with g = number of loops, m = number of edges between the two rank 2 vertices,
        R4 :  A = q^g r_b
        XY :  A = q^(g1+g2) (q^m r_b - r_a^2) / (q - 1)
        XX :  A = (q-1) [ q^(2g-1) r_c/(q-1) + q^(4g-1) r_d/((q-1)(q^2-1)) - q^(2g) r_a^2 / (2 (q-1)^2) ]
                  - (q-1)/2 * [ q^(2g) r_a / (q^2 - 1) ] evaluated at (q^2, y^2)
    (plethystic logarithm: the last term is the Adams operation psi_2).

As in kac.py everything is evaluated exactly (Fractions) at integers q0 = 2, 3, ... and the
values A(1), A(-1) are obtained by Lagrange interpolation, with spare points as a check that
A is a polynomial of the expected degree D = v^2/2 + 1.  Standard library only.
"""
from fractions import Fraction as Fr
from functools import lru_cache
from math import comb
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kac import partitions, conj

SPARE = 3

def series_prod(expfun, n):
    s = [0] * n; s[0] = 1
    for m in range(1, n):
        e = expfun(m)
        for _ in range(abs(e)):
            if e > 0:
                for i in range(n - 1, m - 1, -1): s[i] -= s[i - m]
            else:
                for i in range(m, n): s[i] += s[i - m]
    return s

def ymul(a, b):
    L = len(a); c = [Fr(0)] * L
    for i, x in enumerate(a):
        if x:
            for j in range(L - i):
                if b[j]: c[i + j] += x * b[j]
    return c
def ypow(a, n):
    r = None; base = a
    while n:
        if n & 1: r = base if r is None else ymul(r, base)
        n >>= 1
        if n: base = ymul(base, base)
    return r
def yinv(a):
    L = len(a); r = [Fr(0)] * L; r[0] = 1 / a[0]
    for n in range(1, L): r[n] = -r[0] * sum(a[k] * r[n - k] for k in range(1, n + 1))
    return r

class Universal:
    """the four ratio series r_a, r_b, r_c, r_d at q = q0, up to y^L."""
    def __init__(self, L):
        self.L = L
        self.parts = [p for k in range(L + 1) for p in partitions(k)]
        self.stats = []
        for p in self.parts:
            c = conj(p)
            c1 = c[0] if len(c) > 0 else 0
            c2 = c[1] if len(c) > 1 else 0
            mult = {}
            for x in p: mult[x] = mult.get(x, 0) + 1
            self.stats.append((sum(p), c1, c2, tuple(sorted(mult.values()))))
        self.cache = {}
    def at(self, q):
        if q in self.cache: return self.cache[q]
        L = self.L; u = Fr(1, q)
        f0 = [Fr(0)] * (L + 1); fa = list(f0); fb = list(f0); fc = list(f0); fd = list(f0)
        binv = {}
        for (n, c1, c2, ms) in self.stats:
            if ms not in binv:
                b = Fr(1)
                for m in ms:
                    for j in range(1, m + 1): b *= (1 - u ** j)
                binv[ms] = 1 / b
            w = binv[ms]
            f0[n] += w
            fa[n] += w * q ** (2 * c1)
            fb[n] += w * q ** (4 * c1)
            fc[n] += w * q ** (2 * (c1 + c2))
            fd[n] += w * q ** (4 * c1)
        # note: pattern b (4 l(pi)) and pattern d (4 pi'_1) coincide as series; kept separate for clarity
        i0 = yinv(ypow(f0, 24))
        r = tuple(ymul(ypow(f, 24), i0) for f in (fa, fb, fc, fd))
        self.cache[q] = r
        return r

@lru_cache(None)
def lagrange_weights(xs, x):
    """weights w_i with P(x) = sum w_i P(xs_i) for polynomials of degree < len(xs)."""
    ws = []
    for i, xi in enumerate(xs):
        num = den = Fr(1)
        for j, xj in enumerate(xs):
            if j != i: num *= (x - xj); den *= (xi - xj)
        ws.append(num / den)
    return tuple(ws)

class Engine:
    def __init__(self, L, Dmax):
        self.L, self.Dmax = L, Dmax
        self.U = Universal(L)
        self.qs = tuple(range(2, 2 + Dmax + 1 + SPARE))
        self.nchecked = 0
    def _values(self, kind, g, m=0):
        """values at each q0 of the y-series of A, as a list over q0 of lists over l."""
        out = []
        L = self.L
        for q in self.qs:
            ra, rb, rc, rd = self.U.at(q)
            if kind == 'R4':
                ser = [Fr(q) ** g[0] * x for x in rb]
            elif kind == 'XY':
                ra2 = ymul(ra, ra)
                pref = Fr(q) ** (g[0] + g[1]) / (q - 1)
                ser = [pref * (Fr(q) ** m * b - a2) for b, a2 in zip(rb, ra2)]
            elif kind == 'XX':
                gg = g[0]
                ra2 = ymul(ra, ra)
                A2 = self.U.at(q * q)[0]
                ser = []
                for l in range(L + 1):
                    v = (q - 1) * (Fr(q) ** (2 * gg - 1) * rc[l] / (q - 1)
                                   + Fr(q) ** (4 * gg - 1) * rd[l] / ((q - 1) * (q * q - 1))
                                   - Fr(q) ** (2 * gg) * ra2[l] / (2 * (q - 1) ** 2))
                    if l % 2 == 0:
                        v -= Fr(q - 1, 2) * Fr(q * q) ** gg * A2[l // 2] / (q * q - 1)
                    ser.append(v)
            out.append(ser)
        return out
    def eval_pm(self, kind, g, m, l, D):
        """(A(1), (-1)^D A(-1)) for the sum over all point strata with l points; D = degree."""
        key = (kind, tuple(g), m)
        if not hasattr(self, '_vals'): self._vals = {}
        if key not in self._vals: self._vals[key] = self._values(kind, g, m)
        vals = [v[l] for v in self._vals[key]]
        assert D + 1 + SPARE <= len(self.qs), (D, len(self.qs))
        xs = self.qs[:D + 1]; ys = vals[:D + 1]
        for x, y in zip(self.qs[D + 1:D + 1 + SPARE], vals[D + 1:D + 1 + SPARE]):   # polynomial of degree <= D ?
            w = lagrange_weights(xs, x)
            assert sum(a * b for a, b in zip(w, ys)) == y, ('not a polynomial of degree %d' % D, key, l)
        self.nchecked += 1
        a1 = sum(a * b for a, b in zip(lagrange_weights(xs, 1), ys))
        am = sum(a * b for a, b in zip(lagrange_weights(xs, -1), ys))
        assert a1.denominator == 1 and am.denominator == 1, (key, l, a1, am)
        return int(a1), (-1) ** D * int(am)
    def poly(self, kind, g, m, l, D):
        """the polynomial A itself (low to high), for cross-checks."""
        from kac import interpolate
        key = (kind, tuple(g), m)
        if not hasattr(self, '_vals'): self._vals = {}
        if key not in self._vals: self._vals[key] = self._values(kind, g, m)
        vals = [v[l] for v in self._vals[key]]
        return interpolate(list(self.qs[:D + 1]), vals[:D + 1])

class Class:
    """an SO5 flux class type: 'odd' or 'even'.  Conventions of strata.py."""
    def __init__(self, parity, N):
        self.parity = parity
        self.s0 = -2 if parity == 'odd' else 0
        self.off = 3 if parity == 'odd' else 4
        self.HILB = series_prod(lambda m: -24, N)
        self.LF2 = series_prod(lambda m: -24 + (48 if m % 2 == 0 else 0), N)
        s = series_prod(lambda m: 24 - (24 if m % 2 == 0 else 0), N)
        self.LEF = [(-1) ** n * s[n] for n in range(N)]
    def pair(self, x, y): return x[0] * y[0] * self.s0 + 2 * (x[0] * y[1] + y[0] * x[1])
    def half(self, x): return self.pair(x, x) // 2 + 1
    def lf2(self, j):
        n = self.half((1, j)); return self.LF2[n] if n >= 0 else 0
    def n_of_charge(self, k): return self.half((2, k - self.off))

def boundary_sums(cls, eng, M, eU, fix, rows=None):
    """boundary e-sum and sigma-sum for the class (2, M).
    eU[m], fix[m]: Euler numbers of the slope-stable locally free rank 4 sheaves of class (2, m)
    and of the self-dual ones among them, for m < M."""
    D = cls.half((2, M))
    se = ss = 0
    def add(label, eT, eTfix, a1, am):
        nonlocal se, ss
        se += eT * a1; ss += eTfix * am
        if rows is not None: rows.append((label, eT, eTfix, a1, am))
    for m in range(0, M):                                    # one rank 4 piece + l points
        if not eU.get(m): continue
        g = cls.half((2, m))
        a1, am = eng.eval_pm('R4', (g,), 0, M - m, D)
        add('R4_%d + %d pts' % (m, M - m), eU[m], fix[m], a1, am)
    for i in range(0, M + 1):
        for j in range(i, M + 1 - i):
            l = M - i - j
            ei, ej = cls.lf2(i), cls.lf2(j)
            gi, gj = cls.half((1, i)), cls.half((1, j))
            mm = cls.pair((1, i), (1, j))
            if i < j:
                assert mm >= 0
                a1, am = eng.eval_pm('XY', (gi, gj), mm, l, D)
                add('R2_%d + R2_%d + %d pts' % (i, j, l), ei * ej, ei * ej, a1, am)
            else:
                if comb(ei, 2):
                    assert mm >= 0
                    a1, am = eng.eval_pm('XY', (gi, gi), mm, l, D)
                    add('R2_%d^1,1 + %d pts' % (i, l), comb(ei, 2), comb(ei, 2), a1, am)
                a1, am = eng.eval_pm('XX', (gi,), 0, l, D)
                add('R2_%d^2 + %d pts' % (i, l), ei, ei, a1, am)
    return se, ss

def top_strata(parity, K, eng=None, verbose=False):
    """eU[k], fix[k] for charges k = off+1 .. K."""
    N = 4 * K - 15 + 2
    cls = Class(parity, N)
    Mmax = K - cls.off
    if eng is None: eng = Engine(Mmax, cls.half((2, Mmax)))
    eU, fix, info = {}, {}, {}
    for M in range(0, Mmax + 1):
        n = cls.half((2, M))
        if n < 0: continue
        rows = []
        se, ss = boundary_sums(cls, eng, M, eU, fix, rows)
        eU[M] = cls.HILB[n] - se
        fix[M] = cls.LEF[n] - ss
        info[M] = {'n': n, 'HILB': cls.HILB[n], 'LEF': cls.LEF[n], 'se': se, 'ss': ss, 'rows': rows}
    return cls, eU, fix, info
