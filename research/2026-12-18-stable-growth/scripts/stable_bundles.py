#!/usr/bin/env python3
"""Slope-stable symplectic bundles in the two SO5 flux classes on K3, charges 4 to 10 and beyond.

Method: the one of charge6-count.md / charge7-count.md (Lefschetz number of the duality on the
moduli space of twisted rank 4 sheaves, boundary strata removed with Kac polynomials), with the
faster engine of engine.py, which sums all point strata of a given bundle part at once.

  fix(k)  = L(4k-15) - (sigma-sum over the boundary strata)      self-dual slope-stable bundles
  s(k)    = fix(k) - orth(k)                                    slope-stable SYMPLECTIC bundles
  orth(k) = orthogonal ones, A (x) B with A, B stable of rank 2, counted over the flux lattice.

New modelling step from charge 8 on (CONJECTURAL, section 2 of the note): a stratum
"stable bundle of lower charge + points" enters the sigma-sum with the Euler number of the
SELF-DUAL bundles of that charge (symplectic + orthogonal), not of all of them.  Up to charge 7
this did not matter, because the only such strata had sigma = 0.

Checks: (1) engine against strata.py, stratum sums at charges 4 to 7, both classes;
(2) the four universal series against their product formulas; (3) closed forms for the three
kinds of sigma-sum; (4) a closed formula for fix(k) at all charges; (5) the SU(2) world;
(6) the stable-bundle numbers of the earlier notes at charges 4 to 7.
Standard library only.  About two minutes.
"""
from fractions import Fraction as Fr
from math import comb
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import engine as EN
from engine import Engine, Class, top_strata, series_prod, lagrange_weights, SPARE

KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 24       # engine run
KCLOSED = 60                                               # closed formula run
NCHECK, FAILS = [0], []
def check(msg, ok):
    NCHECK[0] += 1
    if not ok: FAILS.append(msg)
    print(('ok   ' if ok else 'FAIL ') + msg)
T0 = time.time()

# ------------------------------------------------------------------------------------------
print('1. engine against strata.py (one Kac polynomial per stratum), charges 4 to 7')
# ------------------------------------------------------------------------------------------
import strata as OLD
RES = {}
for parity in ('odd', 'even'):
    cls, eU, fix, info = top_strata(parity, KMAX)
    RES[parity] = (cls, eU, fix, info)
    off = cls.off
    ok = True
    w = OLD.World(parity, {})
    for k in (4, 5, 6, 7):
        M = k - off
        if cls.half((2, M)) < 0 or M not in info: continue
        w = OLD.World(parity, {m: eU[m] for m in range(1, M) if eU.get(m)})
        se, ss, _ = OLD.sums(w, (2, M), skip_top=True)
        ok = ok and (se, ss) == (info[M]['se'], info[M]['ss'])
        print('   %-4s charge %d: boundary e-sum %d, sigma-sum %d (strata.py)   %d, %d (engine)'
              % (parity, k, se, ss, info[M]['se'], info[M]['ss']))
    check('%s class: e-sum and sigma-sum of all boundary strata agree at charges 4 to 7' % parity, ok)

# ------------------------------------------------------------------------------------------
print('\n2. the universal series against product formulas')
# ------------------------------------------------------------------------------------------
# sum_pi a^l(pi) y^|pi| / b_pi(1/q) = prod_k 1/(a y^k; 1/q)_inf  (q-binomial theorem), hence
#   r_a = prod_k [(1 - q y^k)(1 - q^2 y^k)]^-24,   r_b = r_d = prod_k prod_{e=1..4} (1 - q^e y^k)^-24,
#   r_c = r_b [(1 - q^3 y)(1 - q^4 y)]^24.
def prod_series(L, q, exps_of_k, power=-24):
    """prod_k prod_{e in exps_of_k(k)} (1 - q^e y^k)^power, up to y^L."""
    s = [Fr(0)] * (L + 1); s[0] = Fr(1)
    for k in range(1, L + 1):
        for e in exps_of_k(k):
            c = Fr(q) ** e
            for _ in range(abs(power)):
                if power > 0:
                    for i in range(L, k - 1, -1): s[i] -= c * s[i - k]
                else:
                    for i in range(k, L + 1): s[i] += c * s[i - k]
    return s
LU = 8
U = EN.Universal(LU)
ok = True
for q in (2, 3, 5, -3):
    ra, rb, rc, rd = U.at(q)
    pa = prod_series(LU, q, lambda k: (1, 2))
    pb = prod_series(LU, q, lambda k: (1, 2, 3, 4))
    pc = prod_series(LU, q, lambda k: (1, 2) if k == 1 else (1, 2, 3, 4))
    ok = ok and ra == pa and rb == pb and rd == pb and rc == pc
check('r_a, r_b, r_c, r_d (sums over partitions) equal their product formulas up to y^8 at q = 2, 3, 5, -3', ok)

# ------------------------------------------------------------------------------------------
print('\n3. closed forms for the sigma-sums')
# ------------------------------------------------------------------------------------------
cls, eU, fix, info = RES['odd']
LMAX = max(KMAX - 3, 1)
C48 = series_prod(lambda m: -48 if m % 2 == 0 else 0, LMAX + 2)       # prod (1 - y^2m)^-48
P96 = series_prod(lambda m: -96, LMAX + 2)
def Bseries(L):
    """B(y) = (1 - y^2)^24 + sum_k (24 y^k + 48 y^2k) / (1 - y^2k)."""
    b = [0] * (L + 1)
    for j in range(0, 25):
        if 2 * j <= L: b[2 * j] += (-1) ** j * comb(24, j)
    for k in range(1, L + 1):
        for r in range(0, L + 1):
            if k + 2 * k * r <= L: b[k + 2 * k * r] += 24
            if 2 * k + 2 * k * r <= L: b[2 * k + 2 * k * r] += 48
    return b
def smul(a, b, L):
    c = [0] * (L + 1)
    for i, x in enumerate(a[:L + 1]):
        if x:
            for j in range(L + 1 - i):
                if j < len(b) and b[j]: c[i + j] += x * b[j]
    return c
BS = Bseries(LMAX + 1)
C48B = smul(C48, BS, LMAX + 1)
okR4 = okXY = okXX = True
nR4 = nXY = nXX = 0
for parity in ('odd', 'even'):
    cls, eU, fix, info = RES[parity]
    for M in info:
        for (label, eT, eTf, a1, am) in info[M]['rows']:
            l = int(label.split('+')[-1].split()[0])
            if label.startswith('R4'):
                nR4 += 1; okR4 = okR4 and a1 == P96[l] and am == C48[l]
            elif '^2' in label:
                i = int(label.split('_')[1].split('^')[0]); g = cls.half((1, i))
                nXX += 1; okXX = okXX and am == (g - 1) * C48[l] + C48B[l]
            else:
                nXY += 1; okXY = okXY and am == 0
check('one rank 4 piece + points (%d cases): A(1) = [y^l] prod(1-y^m)^-96, sigma = [y^l] prod(1-y^2m)^-48' % nR4, okR4)
check('two different rank 2 pieces + points (%d cases): sigma = 0 always' % nXY, okXY)
check('one rank 2 piece twice + points (%d cases): sigma = [y^l] prod(1-y^2m)^-48 (g - 1 + B(y)),' % nXX
      + ' B = (1-y^2)^24 + sum_k (24 y^k + 48 y^2k)/(1 - y^2k)', okXX)

# ------------------------------------------------------------------------------------------
print('\n4. closed formula for the self-dual slope-stable bundles, all charges')
# ------------------------------------------------------------------------------------------
#   sum_k L(4k-15) x^k = Fix(x) prod(1-x^2m)^-48 + x^off sum_i LF2[g_i] x^2i prod(1-x^2m)^-48 (g_i - 1 + B(x))
#   =>  Fix(x) = Lser(x) prod(1 - x^2m)^48 - x^off sum_i LF2[g_i] x^2i (g_i - 1 + B(x)),   g_i = 2i (odd), 2i+1 (even)
def fix_closed(parity, K):
    N = 4 * K - 15 + 2
    c = Class(parity, N)
    lser = [0] * (K + 1)
    for k in range(4, K + 1): lser[k] = c.LEF[4 * k - 15]
    inv48 = series_prod(lambda m: 48 if m % 2 == 0 else 0, K + 1)
    first = smul(lser, inv48, K)
    b = Bseries(K)
    r1 = [0] * (K + 1); r2 = [0] * (K + 1)
    i = 0
    while c.off + 2 * i <= K:
        g = c.half((1, i))
        r1[c.off + 2 * i] = (g - 1) * c.LF2[g]; r2[c.off + 2 * i] = c.LF2[g]
        i += 1
    second = smul(r2, b, K)
    return [first[k] - r1[k] - second[k] for k in range(K + 1)]
FIXC = {}
for parity in ('odd', 'even'):
    cls, eU, fix, info = RES[parity]
    FIXC[parity] = fix_closed(parity, KCLOSED)
    ok = all(FIXC[parity][m + cls.off] == fix[m] for m in fix)
    check('%s class: closed formula = engine for fix(k), k = 4 .. %d' % (parity, KMAX), ok)
check('odd and even classes have the same L-series; fix differs only through the rank 2 terms',
      all(Class('odd', 4 * 12).n_of_charge(k) == Class('even', 4 * 12).n_of_charge(k) == 4 * k - 15 for k in range(4, 11)))

# ------------------------------------------------------------------------------------------
print('\n5. the SU(2) world (untwisted rank 2, c_2 = 3): a test of the sigma rule, and one input')
# ------------------------------------------------------------------------------------------
# strata of M(2, 0, c_2 = 3) (a deformation of K3^[3], e = 3200, L(3) = 2048): the top stratum and
# O^2 + 3 points (no stable sheaf with c_2 = 1, 2).  Every stable SU(2) bundle is self-dual, so
# e(top) = 3200 - e-sum must equal 2048 - sigma-sum.  Quiver: vertex O (no loop) with dimension 2,
# ONE arrow to each point.  Same formula as XX with the product formulas for one arrow:
def su2_O2(l, D):
    xs = tuple(range(2, 2 + D + 1 + SPARE)); vals = []
    for q in xs:
        def R(q_):
            ra = prod_series(l, q_, lambda k: (1,))
            rd = prod_series(l, q_, lambda k: (1, 2))
            rc = prod_series(l, q_, lambda k: (1,) if k == 1 else (1, 2))
            return ra, rc, rd
        ra, rc, rd = R(q)
        ra2 = EN.ymul(ra, ra)
        g = 0
        v = (q - 1) * (Fr(q) ** (2 * g - 1) * rc[l] / (q - 1) + Fr(q) ** (4 * g - 1) * rd[l] / ((q - 1) * (q * q - 1))
                       - Fr(q) ** (2 * g) * ra2[l] / (2 * (q - 1) ** 2))
        if l % 2 == 0: v -= Fr(q - 1, 2) * R(q * q)[0][l // 2] / (q * q - 1)
        vals.append(v)
    ys = vals[:D + 1]
    for x, y in zip(xs[D + 1:], vals[D + 1:]):
        assert sum(a * b for a, b in zip(lagrange_weights(xs[:D + 1], x), ys)) == y
    a1 = sum(a * b for a, b in zip(lagrange_weights(xs[:D + 1], 1), ys))
    am = sum(a * b for a, b in zip(lagrange_weights(xs[:D + 1], -1), ys))
    return int(a1), (-1) ** D * int(am)
HILB = series_prod(lambda m: -24, 8)
LEFs = series_prod(lambda m: 24 - (24 if m % 2 == 0 else 0), 8); LEFs = [(-1) ** n * LEFs[n] for n in range(8)]
a1, am = su2_O2(3, 3)
SU2LF3 = HILB[3] - a1
print('   O^2 + 3 points: e-sum %d, sigma-sum %d;  e(K3^[3]) = %d, L(3) = %d' % (a1, am, HILB[3], LEFs[3]))
print('   stable SU(2) bundles with c_2 = 3: Euler number %d (e-sum), %d (sigma-sum)' % (HILB[3] - a1, LEFs[3] - am))
check('SU(2), c_2 = 3: the e-sum and the sigma-sum give the same number of stable bundles (all are self-dual)',
      HILB[3] - a1 == LEFs[3] - am)

# ------------------------------------------------------------------------------------------
print('\n6. orthogonal slope-stable bundles A (x) B over the flux lattice')
# ------------------------------------------------------------------------------------------
E8 = [[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, -1], [0, 0, -1, 2, -1, 0, 0, 0],
      [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0], [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 0, 0, 2]]
Ublk = [[0, 1], [1, 0]]
BLOCKS = [Ublk, Ublk, Ublk, E8, E8]
def block_table(G, a):
    n = len(G); T = {}
    for m in range(2 ** n):
        x = [(m >> i) & 1 for i in range(n)]
        sq = sum(G[i][j] * x[i] * x[j] for i in range(n) for j in range(n))
        qv = (sq // 2) % 2
        e = sum(G[i][j] * x[i] * a[j] for i in range(n) for j in range(n)) % 2
        T[(qv, e)] = T.get((qv, e), 0) + 1
    return T
def lattice_counts(alpha_first):
    N = {(0, 0): 1}
    for k, G in enumerate(BLOCKS):
        T = block_table(G, alpha_first if k == 0 else [0] * len(G))
        N2 = {}
        for (q1, e1), c1 in N.items():
            for (q2, e2), c2 in T.items():
                key = ((q1 + q2) % 2, (e1 + e2) % 2); N2[key] = N2.get(key, 0) + c1 * c2
        N = N2
    return N
LF2 = series_prod(lambda m: -24 + (48 if m % 2 == 0 else 0), 4 * KCLOSED)
E0 = {1: 0, 3: SU2LF3}                      # beta = 0: stable SU(2) bundles of dimension 2n; n = 5 (c_2 = 4) not known
def orth(parity, k):
    """Euler number of the orthogonal slope-stable bundles of charge k = 6 + n + n'.
    A has flux beta and dimension 2n, B has flux alpha + beta and dimension 2n';
    n is even when q(beta) is odd (rigid at n = 0), odd when q(beta) is even (a K3 at n = 1)."""
    al, qa = ([1, 1], 1) if parity == 'odd' else ([1, 0], 0)
    N = lattice_counts(al)
    Nab = {}
    for (qb, e), c in N.items():
        key = (qb, (qa + qb + e) % 2); Nab[key] = Nab.get(key, 0) + c
    m = k - 6
    if m < 0: return 0, Nab
    def conv(pa, pb, ea=None, eb=None):
        tot = 0
        for n in range(0, m + 1):
            n2 = m - n
            if n % 2 != pa or n2 % 2 != pb: continue
            x = LF2[n] if ea is None else ea[n]
            y = LF2[n2] if eb is None else eb[n2]
            tot += x * y
        return tot
    # q odd <-> n even (parity 0); q even <-> n odd (parity 1)
    tot = (Nab[(1, 1)] // 2) * conv(0, 0) + (Nab[(0, 0)] // 2) * conv(1, 1) + Nab[(1, 0)] * conv(0, 1)
    # the pair {alpha, 0}: the member with beta = 0 has no twist; replace LF2 by the SU(2) numbers
    class E0d(dict):
        def __missing__(self, n): raise KeyError('SU(2) bundles of dimension 2 x %d not known' % n)
    e0 = E0d(E0)
    if qa == 1: tot += conv(0, 1, None, e0) - conv(0, 1)
    else:       tot += conv(1, 1, None, e0) - conv(1, 1)
    return tot, Nab
for parity in ('odd', 'even'):
    _, Nab = orth(parity, 6)
    check('%s class: flux pairs (q(beta), q(alpha+beta)): (1,1) %d, (0,0) %d, (1,0) %d, (0,1) %d = 2^20 -+ 2^10, 2^20, 2^20'
          % (parity, Nab[(1, 1)], Nab[(0, 0)], Nab[(1, 0)], Nab[(0, 1)]),
          Nab[(1, 1)] == 2 ** 20 - 2 ** 10 and Nab[(0, 0)] == 2 ** 20 + 2 ** 10 and Nab[(1, 0)] == Nab[(0, 1)] == 2 ** 20)
ORTH = {p: {k: orth(p, k)[0] for k in range(4, 11)} for p in ('odd', 'even')}
check('orthogonal bundles at charge 6: 2^19 - 2^9 in both classes; at charge 7: 24 (2^20 - 1) odd, 24 x 2^20 even (earlier notes)',
      ORTH['odd'][6] == ORTH['even'][6] == 2 ** 19 - 2 ** 9 and ORTH['odd'][7] == 24 * (2 ** 20 - 1) and ORTH['even'][7] == 24 * 2 ** 20)

# ------------------------------------------------------------------------------------------
print('\n7. slope-stable symplectic bundles')
# ------------------------------------------------------------------------------------------
S = {}
for parity in ('odd', 'even'):
    cls, eU, fix, info = RES[parity]
    S[parity] = {k: fix[k - cls.off] - ORTH[parity][k] for k in range(4, 11) if (k - cls.off) in fix}
check('charges 4 to 7, odd class: 0, 48,552, 4,842,352, 188,488,740 (earlier notes)',
      [S['odd'][k] for k in (4, 5, 6, 7)] == [0, 48552, 4842352, 188488740])
check('charges 4 to 7, even class: 0, 48,576, 4,841,728, 188,496,768 (earlier notes)',
      [S['even'][k] for k in (4, 5, 6, 7)] == [0, 48576, 4841728, 188496768])
check('all slope-stable locally free sheaves at charge 7: 28,227,306,732 odd (charge 7 output)',
      RES['odd'][1][7 - 3] == 28227306732)
print()
print('   %-6s %3s %4s %22s %20s %18s %20s %16s' % ('class', 'k', 'n', 'all slope-stable', 'self-dual (fix)', 'orthogonal', 'SYMPLECTIC', 'fix / L(n)'))
for parity in ('odd', 'even'):
    cls, eU, fix, info = RES[parity]
    for k in range(4, 11):
        m = k - cls.off
        print('   %-6s %3d %4d %22d %20d %18d %20d %16.6f'
              % (parity, k, info[m]['n'], eU[m], fix[m], ORTH[parity][k], S[parity][k], fix[m] / info[m]['LEF']))
print()
print('   odd minus even, symplectic: ' + ', '.join('%d: %d' % (k, S['odd'][k] - S['even'][k]) for k in range(4, 11)))
check('no negative number in the table', all(v >= 0 for p in S for v in S[p].values())
      and all(v >= 0 for p in RES for v in RES[p][1].values()) and all(v >= 0 for p in RES for v in RES[p][2].values()))
# sensitivity to the new modelling step: sigma-sum with ALL bundles of lower charge instead of the self-dual ones
print('\n   sensitivity: if the strata "stable bundle + points" entered with all bundles instead of the self-dual ones')
ALT = {}
for parity in ('odd', 'even'):
    cls, eU, fix, info = RES[parity]
    alt = {}
    for M in sorted(info):
        ss = 0
        for (label, eT, eTf, a1, am) in info[M]['rows']:
            if label.startswith('R4'):
                m0 = int(label.split('_')[1].split()[0]); ss += eU[m0] * am
            else: ss += eTf * am
        alt[M + cls.off] = info[M]['LEF'] - ss
    ALT[parity] = alt
    print('   %-4s: self-dual would be ' % parity + ', '.join('%d: %d' % (k, alt[k]) for k in (8, 9, 10)) + '   (negative: not possible)')
check('that alternative gives negative numbers at charges 8 to 10 in both classes, so it is ruled out',
      all(ALT[p][k] < 0 for p in ALT for k in (8, 9, 10)))
check('and it changes nothing up to charge 7', all(ALT[p][k] == RES[p][2][k - RES[p][0].off] for p in ALT for k in (5, 6, 7)))

# engine values beyond charge 10 and the closed formula further out
print('\n   self-dual slope-stable bundles fix(k), engine, both classes, k = 11 .. %d' % KMAX)
for k in range(11, KMAX + 1):
    print('   %3d %30d %30d' % (k, RES['odd'][2][k - 3], RES['even'][2][k - 4]))
import json
out = {'S': {p: {str(k): v for k, v in S[p].items()} for p in S},
       'ORTH': {p: {str(k): v for k, v in ORTH[p].items()} for p in ORTH},
       'fix_engine': {p: {str(m + RES[p][0].off): v for m, v in RES[p][2].items()} for p in RES},
       'eU_engine': {p: {str(m + RES[p][0].off): v for m, v in RES[p][1].items()} for p in RES},
       'fix_closed': {p: {str(k): FIXC[p][k] for k in range(4, KCLOSED + 1)} for p in FIXC},
       'SU2LF3': SU2LF3}
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, '..', 'output', 'stable_bundles.json'), 'w') as fh: json.dump(out, fh, indent=1)
print('\n%d checks, %d failed   (%.0f s)' % (NCHECK[0], len(FAILS), time.time() - T0))
for f in FAILS: print('   FAILED: ' + f)
sys.exit(1 if FAILS else 0)
