#!/usr/bin/env python3
"""Calibration of the self-dual complex model (work/bu-charge-investigation.md) on SU(2) = Sp(1), K3.

Standard library only.  Run:  python3 -I self_dual_calibration.py

What the script does
  1. the known SU(2) values on K3 (Tanaka-Thomas, arXiv 1702.08488, Theorem 1.7);
  2. the model at charge 0 and charge 1, from finite-field counts of its local chart;
  3. the same heart without self-duality (type A), by orbit counts of a small quiver;
  4. which numerical types of objects the model has, against the sheaf rule;
  5. the bridge, restated as one relation for odd minus even, and the counts in hand.
The geometric identifications (which chart, which objects) are by hand, see the note.
"""
import itertools, os, sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
NCHECK, FAILS = [0], []


def check(msg, ok):
    NCHECK[0] += 1
    print('  [%s] %s' % ('ok' if ok else 'FAIL', msg))
    if not ok:
        FAILS.append(msg)


# ---- small exact polynomial helpers (lists of Fractions, lowest degree first) ----------------
def padd(a, b, cb=1):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + cb * (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def pev(a, x):
    return sum(Fr(c) * Fr(x) ** i for i, c in enumerate(a))


def pdiv_Lm1(a):                       # exact division by (L - 1)
    a = [Fr(c) for c in a]
    out, carry = [Fr(0)] * (len(a) - 1), Fr(0)
    for i in range(len(a) - 1, 0, -1):
        carry = a[i] + carry
        out[i - 1] = carry
    assert a[0] + carry == 0
    return out


def limit_at_1(num, den):
    while pev(num, 1) == 0 and pev(den, 1) == 0:
        num, den = pdiv_Lm1(num), pdiv_Lm1(den)
    return pev(num, 1) / pev(den, 1)


L = [Fr(0), Fr(1)]
ONE = [Fr(1)]


def P(*c):                             # P(c0, c1, ...) = c0 + c1 L + ...
    return [Fr(x) for x in c]


# ---------------------------------------------------------------------------------------------
print('1. Known SU(2) values on K3')
N = 6
hilb = [1] + [0] * N                   # coefficients of prod (1 - q^n)^(-24)
for n in range(1, N + 1):
    for _ in range(24):
        for k in range(n, N + 1):
            hilb[k] += hilb[k - n]


def e_hilb(n):
    return hilb[n] if 0 <= n <= N else 0


def tt(k):                             # rank 2, trivial determinant, charge k
    return e_hilb(2 * k - 3) + (Fr(1, 4) * e_hilb(k // 2) if k % 2 == 0 else 0)


TT = [tt(k) for k in range(5)]
print('     charges 0..4:', ', '.join(str(x) for x in TT))
check('Euler numbers of the Hilbert schemes: 1, 24, 324, 3200, 25650, 176256', hilb[:6] == [1, 24, 324, 3200, 25650, 176256])
check('known values 1/4, 0, 30, 3200, 176337', TT == [Fr(1, 4), 0, 30, 3200, 176337])

# ---------------------------------------------------------------------------------------------
print('\n2. The self-dual complex model for Sp(1), charges 0 and 1')
PRIMES = (3, 5, 7, 11)
okcount = True
okcf0 = okcf1 = okmil = okschur = True
for p in PRIMES:
    sl2 = [(a, b, c) for a in range(p) for b in range(p) for c in range(p)]
    lines = [(1, y) for y in range(p)] + [(0, 1)]
    nSL = sum(1 for a in range(p) for b in range(p) for c in range(p) for d in range(p) if (a * d - b * c) % p == 1)
    by_rank, pairs_by_rank = [0, 0, 0], [0, 0, 0]
    for (a, b, c) in sl2:               # phi = [[a, b], [c, -a]]
        det = (-a * a - b * c) % p
        rk = 0 if (a, b, c) == (0, 0, 0) else (2 if det else 1)
        by_rank[rk] += 1
        for (x, y) in lines:
            vx, vy = (a * x + b * y) % p, (c * x - a * y) % p
            if (vx * y - vy * x) % p == 0:
                pairs_by_rank[rk] += 1
    okcount &= by_rank == [1, p * p - 1, p ** 3 - p * p]
    okcount &= pairs_by_rank == [(p + 1), (p + 1) * (p - 1), (p + 1) * (p * p - p)]
    okcount &= nSL == p * (p * p - 1)
    # charge 0: weight +1 everywhere.  F0 - F1/2, with F1 = (pairs)/|SL2| = (borel algebra)/|Borel|
    f0 = Fr(sum(by_rank), nSL) - Fr(sum(pairs_by_rank), 2 * nSL)
    okcf0 &= f0 == Fr(p, 2 * (p + 1))
    # charge 1: weight (-1)^rank
    sg = (1, -1, 1)
    f1 = Fr(sum(s * n for s, n in zip(sg, by_rank)), nSL) - Fr(sum(s * n for s, n in zip(sg, pairs_by_rank)), 2 * nSL)
    okcf1 &= f1 == Fr(p * p - 2 * p - 2, 2 * p * (p + 1))
    parts = [Fr(sg[r] * by_rank[r], nSL) - Fr(sg[r] * pairs_by_rank[r], 2 * nSL) for r in range(3)]
    okcf1 &= parts == [Fr(-1, 2 * p * (p + 1)), Fr(-1, 2 * p), Fr(p - 1, 2 * (p + 1))]
    if p <= 7:
        # Milnor fibres of f(u, Q) = u^T Q u at the three kinds of point of the reduced locus u = 0
        m0 = sum(1 for u1 in range(p) for u2 in range(p) for A in range(p) for B in range(p) for C in range(p)
                 if (A * u1 * u1 + 2 * B * u1 * u2 + C * u2 * u2) % p == 1)
        m1 = sum(1 for x in range(p) for z in range(p) for R in range(p) if (x * x + z * z * R) % p == 1)
        m2 = sum(1 for x in range(p) for y in range(p) if (2 * x * y) % p == 1)
        okmil &= (m0, m1, m2) == ((p * p - 1) * p * p, p * p + p, p - 1)
        # the change of variables that brings f to x^2 + z^2 R near a rank-one Q
        for a in range(p):
            if (1 + a) % p == 0:
                continue
            inv = pow(1 + a, p - 2, p)
            for b in range(p):
                for c in range(p):
                    for u1 in range(p):
                        for u2 in range(p):
                            lhs = ((1 + a) * u1 * u1 + 2 * b * u1 * u2 + c * u2 * u2) % p
                            rhs = ((1 + a) * (u1 + u2 * b * inv) ** 2 + u2 * u2 * (c - b * b * inv)) % p
                            okschur &= lhs == rhs
check('strata of sl2 by rank and their invariant lines have the stated sizes (p = 3, 5, 7, 11)', okcount)
check('charge 0: F0 - F1/2 = L/(2(L+1)) at p = 3, 5, 7, 11', okcf0)
check('charge 1, per point: F0 - F1/2 = (L^2-2L-2)/(2L(L+1)), split as -1/(2L(L+1)), -1/(2L), (L-1)/(2(L+1))', okcf1)
check('Milnor fibre counts (L^2-1)L^2, L^2+L, L-1 (p = 3, 5, 7)', okmil)
check('normal form near a rank-one point: f = x^2 + z^2 R after a change of variables', okschur)
chi = [pev(P(0, 0, -1, 0, 1), 1), pev(P(0, 1, 1), 1), pev(P(-1, 1), 1)]
nu = [1 - c for c in chi]             # chart dimension 5 and group dimension 3: signs cancel
check('Euler numbers of the Milnor fibres 0, 2, 0, so the weight is +1, -1, +1 = (-1)^rank', nu == [1, -1, 1])
c0 = limit_at_1(L, pmul(P(2), P(1, 1)))
per = [limit_at_1(P(-1), pmul(P(0, 2), P(1, 1))), limit_at_1(P(-1), P(0, 2)), limit_at_1(P(-1, 1), pmul(P(2), P(1, 1)))]
c1 = limit_at_1(P(-2, -2, 1), pmul(P(0, 2), P(1, 1)))
print('     charge 0: %s      charge 1 per point: %s = %s, total over K3: %s' % (c0, ' + '.join(map(str, per)), c1, 24 * c1))
check('model at charge 0 is 1/4, the known value', c0 == Fr(1, 4) == TT[0])
check('model at charge 1 is -1/4 - 1/2 + 0 = -3/4 per point, -18 on K3', per == [Fr(-1, 4), Fr(-1, 2), 0] and c1 == Fr(-3, 4) and 24 * c1 == -18)
check('the known value at charge 1 is 0: the model departs there', TT[1] == 0 and 24 * c1 != TT[1])


def binom_series(alpha, n):            # coefficients of (1 - z)^alpha
    out, c = [], Fr(1)
    for k in range(n + 1):
        out.append(c)
        c = c * (alpha - k) / (k + 1) * (-1)
    return out


s0, s1 = binom_series(Fr(-1, 4), 3), binom_series(Fr(3, 4), 3)
print('     repo formulas, all ranks: charge 0 [z^n](1-z)^(-1/4) =', ', '.join(map(str, s0[1:])),
      ';  charge 1  24[z^n](1-z)^(3/4) =', ', '.join(str(24 * x) for x in s1[1:]))
check('the repo all-rank formulas give 1/4 and -18 at rank one, 5/32 and -9/4 at SP2', s0[1] == Fr(1, 4) and 24 * s1[1] == -18 and s0[2] == Fr(5, 32) and 24 * s1[2] == Fr(-9, 4))

# ---------------------------------------------------------------------------------------------
print('\n3. The same heart without self-duality: quiver with vertices O, P, one arrow O -> P, one loop at P')


def mats(r, c, q):
    return [tuple(tuple(v[i * c:(i + 1) * c]) for i in range(r)) for v in itertools.product(range(q), repeat=r * c)]


def mm(A, B, q):
    if not A or not B or not B[0]:
        return tuple(tuple() for _ in A)
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(len(B))) % q for j in range(len(B[0]))) for i in range(len(A)))


def det(A, q):
    n = len(A)
    if n == 0:
        return 1
    if n == 1:
        return A[0][0] % q
    return (A[0][0] * A[1][1] - A[0][1] * A[1][0]) % q


def kac(d0, d1, q):
    """Number of absolutely indecomposable representations (a: F^d0 -> F^d1, b on F^d1) up to isomorphism."""
    G0, G1 = mats(d0, d0, q), mats(d1, d1, q)
    nG = sum(1 for g in G0 if det(g, q)) * sum(1 for g in G1 if det(g, q))
    total = Fr(0)
    cent = {b: [g for g in G1 if mm(g, b, q) == mm(b, g, q)] for b in G1}
    for a in mats(d1, d0, q):
        table = {}
        for g0 in G0:
            table.setdefault(mm(a, g0, q), []).append(g0)
        for b in G1:
            nend = naut = 0
            for g1 in cent[b]:
                sols = table.get(mm(g1, a, q), ())
                nend += len(sols)
                if det(g1, q):
                    naut += sum(1 for g0 in sols if det(g0, q))
            if (nend - naut) * q == nend:      # endomorphism ring local with residue field F_q
                total += Fr(naut, nG)
    return total


kacs = {}
for q in (2, 3):
    for d in ((1, 1), (2, 1), (2, 2)):
        kacs[(q, d)] = kac(d[0], d[1], q)
    print('     q = %d: A(1,1) = %s, A(2,1) = %s, A(2,2) = %s' % (q, kacs[(q, (1, 1))], kacs[(q, (2, 1))], kacs[(q, (2, 2))]))
check('absolutely indecomposable counts are q, 0, q for (rank, charge) = (1,1), (2,1), (2,2)',
      all(kacs[(q, (1, 1))] == q and kacs[(q, (2, 1))] == 0 and kacs[(q, (2, 2))] == q for q in (2, 3)))
a11, a21, a22 = 1, 0, 1                # the values at q = 1
check('type A, rank 2: charge 1 gives 24*0 = 0 and charge 2 gives 24*1 + 24/4 = 30, the known values',
      24 * a21 == TT[1] and 24 * a22 + Fr(24 * a11, 4) == TT[2])

# ---------------------------------------------------------------------------------------------
print('\n4. Numerical types: charge = c2(W) + 2 len(Q) + len(C) in the model, c2(W) + len(Q) for sheaves')


def model_types(k, bundle_charges):
    return sorted((w, lq, k - w - 2 * lq) for w in bundle_charges if w <= k for lq in range((k - w) // 2 + 1))


def sheaf_types(k, bundle_charges):
    return sorted((w, k - w) for w in bundle_charges if w <= k)


SU2 = [0, 2, 3, 4, 5]                   # second Chern numbers of slope-semistable SL2 bundles on K3 (1 is impossible)
SU2_GIESEKER = [0, 4, 5]                # of these, the ones with a Gieseker-semistable bundle (2 and 3 have none)
ODD = [3, 4, 5]                         # odd SO(5) class: first bundle at charge 3
EVEN = [4, 5]                           # even SO(5) class: first bundle at charge 4
EMPTY_SHEAF_TYPES = {(0, 1), (2, 0), (3, 0)}   # no Gieseker-semistable sheaf of these types
for k in range(5):
    mt = model_types(k, SU2)
    st = [t for t in sheaf_types(k, SU2) if t not in EMPTY_SHEAF_TYPES]
    shared = [t for t in mt if t[1] == 0 and t[2] == 0 and t[0] in SU2_GIESEKER]
    print('     SU(2) charge %d: model %s | sheaves %s | shared %s' % (k, mt, st, shared))
check('SU(2): the two models share objects only at charge 0 (the trivial bundle) and charge 4 (stable bundles)',
      [[t for t in model_types(k, SU2) if t[1] == 0 and t[2] == 0 and t[0] in SU2_GIESEKER] for k in range(5)]
      == [[(0, 0, 0)], [], [], [], [(4, 0, 0)]])
check('SU(2) charge 1: the model has one type of object, the sheaf rule none',
      model_types(1, SU2) == [(0, 0, 1)] and [t for t in sheaf_types(1, SU2) if t not in EMPTY_SHEAF_TYPES] == [])
for name, bc in (('odd', ODD), ('even', EVEN)):
    print('     SO(5) %s class, charge 5: model %s | sheaves %s' % (name, model_types(5, bc), sheaf_types(5, bc)))
check('charge 5: no defect type of the sheaf rule is a type of the model',
      model_types(5, ODD) == [(3, 0, 2), (3, 1, 0), (4, 0, 1), (5, 0, 0)] and model_types(5, EVEN) == [(4, 0, 1), (5, 0, 0)])

# ---------------------------------------------------------------------------------------------
print('\n5. The bridge as one relation for D(n) = odd(n) - even(n), and the counts in hand')
sys.path.insert(0, os.path.normpath(os.path.join(HERE, '..', '..', '2026-12-17-shift-fit', 'scripts')))
from bridge import Model as BModel, Fit
LABELS = ['e0', 'e1', 'e2', 'e3', 'o0', 'o1', 'o2', 'o3', 'X0', 'X1', 'X2', 'X3', 'e4', 'o4', 'e5']
form6 = Fit(BModel(Fr(6)), LABELS).predict('o5-e5')
dcoef = {n: form6.get('o%d' % n, 0) for n in range(5)}
check('shift 6: the prediction for D(5) only involves D(0..4), with coefficients -117504, -3990, -4096, 1836, 64',
      all(form6.get('e%d' % n, 0) == -dcoef[n] for n in range(5)) and all(form6.get(x, 0) == 0 for x in ('X0', 'X1', 'X2', 'X3'))
      and [dcoef[n] for n in range(5)] == [-117504, -3990, -4096, 1836, 64])
D3 = Fr(1, 4)


def target6(d4):
    return 64 * d4 + 1836 * D3


E4, E5_RULE, E5_ONCE = 306, 129408, 128256
O5_RULE, O5_ONE = 132093, 129561
readings = (('rule weights', 396, E5_RULE, O5_RULE), ('weight 1', 348, E5_ONCE, O5_ONE),
            ('bundle closure at 4, rule at 5', 324, E5_RULE, O5_RULE), ('bundle closure at 4, weight 1 at 5', 324, E5_ONCE, O5_ONE))
print('     shift 6 needs D(5) = 64 D(4) + 459.')
allfail = True
for name, o4, e5, o5 in readings:
    d4, d5 = o4 - E4, o5 - e5
    print('       %-36s D(4) = %3d, D(5) counted %5d, needed %5d' % (name, d4, d5, target6(d4)))
    allfail &= d5 != target6(d4)
check('targets 6219, 3147, 1611; counts 2685 or 1305: no reading fits', allfail and [target6(x) for x in (90, 42, 18)] == [6219, 3147, 1611]
      and O5_RULE - E5_RULE == 2685 and O5_ONE - E5_ONCE == 1305)
need = (Fr(1305) - 64 * 18) / 1836
form6b = Fit(BModel(Fr(6)), LABELS + ['o5']).predict('o6-e6')
d6 = sum(form6b.get('o%d' % n, 0) * v for n, v in ((3, need), (4, 18), (5, 1305)))
print('     D(3) = %s would make (18, 1305) fit, but then D(6) = %s' % (need, d6))
check('the D(3) = 1/12 coincidence is dead: it predicts a D(6) with a 3 in the denominator', need == Fr(1, 12) and d6.denominator % 3 == 0)
BASE = {'e0': 0, 'e1': 0, 'e2': 0, 'e3': 0, 'o0': 0, 'o1': 0, 'o2': 0, 'o3': D3,
        'X0': Fr(5, 32), 'X1': 0, 'X2': Fr(15, 2), 'X3': 2400, 'e4': E4}
print('     what the next shifts predict for D(6) from the counts in hand:')
d6pred = {}
for sh in ('13/2', '7'):
    for name, o4, e5, o5 in readings:
        data = {**BASE, 'o4': o4, 'e5': e5, 'o5': o5}
        f = Fit(BModel(Fr(sh)), list(data))
        d6pred[(sh, name)] = f.value('o6-e6', data) if f.consistent(data) else None
        print('       shift %-4s %-36s D(6) = %s   (X4 fixed: %s)' % (sh, name, d6pred[(sh, name)], f.predict('X4') is not None))
check('shift 13/2 predicts D(6) = 456918 (rule) or 232518 (weight 1); shift 7 predicts 336056 or 159608',
      d6pred[('13/2', 'rule weights')] == 456918 and d6pred[('13/2', 'weight 1')] == 232518
      and d6pred[('7', 'rule weights')] == 336056 and d6pred[('7', 'weight 1')] == 159608)
x3_rule = 3200 * (3 * Fr(-1, 4) + 2 * Fr(1, 2) + 0 + Fr(1, 2))
x3_one = 3200 * (Fr(-1, 4) + Fr(1, 2) + 0 + Fr(1, 2))
check('SP2 charge 3: weights (3, 2, 1, 1) and (1, 1, 1, 1) both give 2400', x3_rule == x3_one == 2400)

print('\n%d checks, %d failed' % (NCHECK[0], len(FAILS)))
for f in FAILS:
    print('   FAILED: ' + f)
sys.exit(1 if FAILS else 0)
