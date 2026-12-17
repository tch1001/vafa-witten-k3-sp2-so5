#!/usr/bin/env python3
"""Uhlenbeck strata of the moduli of alpha-twisted sheaves on K3, by machine.

A point of the Uhlenbeck space of a class v is a polystable object

    (sum of slope-stable locally free pieces with multiplicities)  +  (points with multiplicities).

For each such type T this script lists the stratum, its Euler number e(T), and the
Ext quiver Q_T with dimension vector d_T.  The cohomology of the fibre of
(Gieseker moduli) -> (Uhlenbeck space) over a point of T is given by the Kac polynomial:

    sum_i b_2i(fibre) q^(D-i) = A_{Q_T,d_T}(q),    D = v^2/2 + 1 = half the dimension.

Two sums are formed over all strata:

    e-sum     = sum_T e(T) A_T(1)            (= Euler number of the moduli space / BPS number)
    sigma-sum = sum_T e(T) (-1)^D A_T(-1)    (= Lefschetz number of the duality reflection)

Classes are written x = (u, m), meaning u * b0 - m * pt with b0 the smallest rank 2
class (b0^2 = -2 in an odd flux class, 0 in an even one), <b0, pt> = -2, pt^2 = 0.
An SO5 class of charge k is (2, k-3) (odd) or (2, k-4) (even); the rank 2 worlds
(1, j) are used as a test.  Standard library only.
"""
from fractions import Fraction as Fr
from itertools import combinations_with_replacement
from math import factorial
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kac import kac, ev, partitions

NMAX = 16

def series_prod(expfun, n=NMAX):
    """prod_m (1 - q^m)^expfun(m) as a list of integers."""
    s = [0] * n; s[0] = 1
    for m in range(1, n):
        e = expfun(m)
        for _ in range(abs(e)):
            if e > 0:
                for i in range(n - 1, m - 1, -1): s[i] -= s[i - m]
            else:
                for i in range(m, n): s[i] += s[i - m]
    return s

HILB = series_prod(lambda m: -24)                         # e(K3^[n])
LF2 = series_prod(lambda m: -24 + (48 if m % 2 == 0 else 0))   # rank 2 locally free
_plus = series_prod(lambda m: 0)  # placeholder
def _lef():
    # L(n) = (-1)^n [q^n] prod (1+q^m)^-24 ; (1+q^m) = (1-q^2m)/(1-q^m)
    s = series_prod(lambda m: 24 - (24 if m % 2 == 0 else 0))
    return [(-1) ** n * s[n] for n in range(NMAX)]
LEF = _lef()

class World:
    def __init__(self, parity, e4):
        self.parity = parity
        self.s0 = -2 if parity == 'odd' else 0
        self.e4 = dict(e4)            # Euler numbers of slope-stable locally free rank 4 pieces (2, m)
    def pair(self, x, y):
        return x[0] * y[0] * self.s0 + 2 * (x[0] * y[1] + y[0] * x[1])
    def half(self, x):                # v^2/2 + 1
        return self.pair(x, x) // 2 + 1
    def lf2(self, j):                 # Euler number of locally free rank 2 sheaves of class (1, j)
        n = self.half((1, j))
        return LF2[n] if n >= 0 else 0
    def kinds(self, M):
        ks = [('pt', (0, 1), 24)]
        for j in range(0, M + 1):
            if self.lf2(j): ks.append(('R2_%d' % j, (1, j), self.lf2(j)))
        for m, e in sorted(self.e4.items()):
            if e and m <= M: ks.append(('R4_%d' % m, (2, m), e))
        return ks

def config_euler(e, mults):
    """Euler number of the space of distinct points of a space with Euler number e,
    labelled by the multiplicities in mults (unordered among equal labels)."""
    r = 1
    for i in range(len(mults)): r *= (e - i)
    for a in set(mults): r //= factorial(mults.count(a))
    return r

def strata(world, target):
    """all polystable types of class target = (u, M)."""
    U, M = target
    ks = world.kinds(M)
    out = []
    # choose the sheaf pieces: multiset of (kind, multiplicity) with total u = U
    sheaf = [k for k in ks if k[1][0] > 0]
    def rec(i, u_left, m_left, chosen):
        if u_left == 0:
            if m_left >= 0:
                for lam in partitions(m_left):
                    out.append((tuple(chosen), tuple(lam)))
            return
        if i == len(sheaf): return
        name, x, e = sheaf[i]
        # multiplicity vectors for distinct objects of this kind: partitions mu, total u = |mu| * x[0]
        maxn = u_left // x[0]
        for n in range(0, maxn + 1):
            for mu in partitions(n):
                if n * x[1] > m_left: continue
                if len(mu) > e: continue
                rec(i + 1, u_left - n * x[0], m_left - n * x[1], chosen + ([(i, mu)] if n else []))
    rec(0, U, M, [])
    res = []
    for chosen, lam in out:
        nodes = []     # (label, class, dim, loops)
        eT = 1
        label = []
        for i, mu in chosen:
            name, x, e = sheaf[i]
            eT *= config_euler(e, mu)
            for a in mu:
                nodes.append((name, x, a, world.half(x)))
            label.append(name + '^' + ','.join(map(str, mu)))
        if lam:
            eT *= config_euler(24, lam)
            for a in lam: nodes.append(('pt', (0, 1), a, 1))
            label.append('pt^' + ','.join(map(str, lam)))
        loops = [nd[3] for nd in nodes]
        edges = {}
        for a, b in [(a, b) for a in range(len(nodes)) for b in range(a + 1, len(nodes))]:
            m = world.pair(nodes[a][1], nodes[b][1])
            assert m >= 0
            if m: edges[(a, b)] = m
        d = [nd[2] for nd in nodes]
        res.append({'label': ' + '.join(label), 'e': eT, 'loops': loops, 'edges': edges, 'd': d,
                    'pieces': [(sheaf[i][0], sheaf[i][1], tuple(mu)) for i, mu in chosen], 'points': tuple(lam),
                    'top': len(nodes) == 1 and d == [1] and nodes[0][1] == tuple(target)})
    return res

def sums(world, target, verbose=False, skip_top=False):
    D = world.half(target)
    se = ss = 0
    rows = []
    for T in strata(world, target):
        if skip_top and T['top']: continue
        A = kac(T['loops'], T['edges'], T['d'])
        a1, am = ev(A, 1), (-1) ** D * ev(A, -1)
        se += T['e'] * a1; ss += T['e'] * am
        rows.append((T['label'], T['e'], a1, am, A))
    if verbose:
        for lab, e, a1, am, A in rows:
            # fibre polynomial, low to high: coefficient of q^i is b_2i = A[D - i]
            fib = [A[D - i] if 0 <= D - i < len(A) else 0 for i in range(D + 1)]
            while fib and fib[-1] == 0: fib.pop()
            print('   %-28s e(T) = %9d  fibre e = %4d  sigma = %3d   b_2i = %s' % (lab, e, a1, am, fib))
    return se, ss, rows

if __name__ == '__main__':
    fails = 0
    def check(msg, ok):
        global fails
        print(('ok   ' if ok else 'FAIL ') + msg)
        if not ok: fails += 1

    check('e(K3^[n]) n=0..5,9: 1, 24, 324, 3200, 25650, 176256, 143184000',
          HILB[:6] == [1, 24, 324, 3200, 25650, 176256] and HILB[9] == 143184000)
    check('rank 2 locally free: 1, 24, 276, 2048, 11178', LF2[:5] == [1, 24, 276, 2048, 11178])
    print('     L(n), n=0..10:', LEF[:11])
    check('L(2) = 276 = 1 + 21 + 232 + 21 + 1 (direct trace of a reflection on H^*(K3^[2]))', LEF[2] == 276)

    # 1. rank 2 worlds: both sums are known identities
    print('\n1. rank 2 test: e-sum = e(K3^[n]) and sigma-sum = L(n)')
    for parity in ('odd', 'even'):
        w = World(parity, {})
        for j in range(0, 5):
            n = w.half((1, j))
            if n < 0: continue
            se, ss, _ = sums(w, (1, j))
            check('  %s, class (1,%d), n = %d: e-sum %d, sigma-sum %d' % (parity, j, n, se, ss),
                  se == HILB[n] and ss == LEF[n])

    print('\n%d failed' % fails)
    sys.exit(1 if fails else 0)
