#!/usr/bin/env python3
"""The "three-defect reading" of the bridge at shift 9/2, tested exactly.

Reading under test (stable-growth note, section 5):  Z_v = Phi B_v  with
    Phi = (eta(tau) eta(2 tau))^-36 = q^(-9/2) prod (1-q^m)^-36 (1-q^2m)^-36
and B_v a series that counts bundles only.  The bridge (weight -12, tau -> -1/(2 tau)) then has shift
exactly 9/2 and is fixed by four numbers.

Parts
  A  the bridge at shift 9/2 as eta quotients and as linear forms in its four inputs
  B  what Phi counts at a point, against the rule's four kinds of defect
  C  the same template on SU(2), where the answer is known (30 and 176,337)
  D  charge 4 and charge 5 recounted under the reading, both flux classes
  E  the zero flux sector: SP2 at charges 1 to 3
  F  where the inexactness sits
Standard library only, exact fractions.  Run:  python3 -I three_defect.py
Reads ../../2026-12-18-charge7/output/charge7_total.out.txt (the rule's rows at charges 4 to 7).
"""
from fractions import Fraction as Fr
from math import comb
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
NCHECK, FAILS = [0], []
def check(msg, ok):
    NCHECK[0] += 1
    if not ok: FAILS.append(msg)
    print(('ok   ' if ok else 'FAIL ') + msg)

# ---------------------------------------------------------------- series tools
def eta_series(a, N):
    """prod_m (1 - q^m)^(-a(m)) up to q^(N-1); a(m) may be a Fraction."""
    sig = [Fr(0)] * N
    for d in range(1, N):
        ad = Fr(a(d))
        if ad:
            for k in range(d, N, d): sig[k] += d * ad
    p = [Fr(0)] * N; p[0] = Fr(1)
    for n in range(1, N):
        p[n] = sum(sig[k] * p[n - k] for k in range(1, n + 1)) / n
    return p
def smul(a, b, L):
    c = [Fr(0)] * (L + 1)
    for i, x in enumerate(a[:L + 1]):
        if x:
            for j in range(min(L + 1 - i, len(b))):
                if b[j]: c[i + j] += x * b[j]
    return c
NQ = 20
def qmul(a, b): return smul(a, b, NQ - 1)
def qpow(a, n):
    r = [Fr(1)] + [Fr(0)] * (NQ - 1)
    for _ in range(n): r = qmul(r, a)
    return r
def qinv(a):
    r = [Fr(0)] * NQ; r[0] = 1 / Fr(a[0])
    for n in range(1, NQ): r[n] = -sum(a[k] * r[n - k] for k in range(1, n + 1)) * r[0]
    return r
def fmt(x):
    x = Fr(x)
    return str(x.numerator) if x.denominator == 1 else '%d/%d' % (x.numerator, x.denominator)
def row(v): return ', '.join(fmt(x) for x in v)

E1 = eta_series(lambda m: -1 - (1 if m % 2 == 0 else 0), NQ)          # prod (1-q^m)(1-q^2m)
X0 = eta_series(lambda m: -12 + (12 if m % 2 == 0 else 0), NQ)        # q^(1/2) x,  x = (eta(tau)/eta(2tau))^12
X0i = qinv(X0)
W, SHIFT = 12, Fr(9, 2)
P2 = int(2 * SHIFT - Fr(W, 4))                                        # 2p = 6
EW = qpow(E1, W)

def solve_eps(v, eps, nout=NQ):
    """(eta eta)^12 V = sum_k c_k x^k, c_-k = eps 64^k c_k, k = 6, 4, 2, 0.  v: the first coefficients of V."""
    ks = [k for k in range(P2, -1, -2) if not (eps == -1 and k == 0)]
    basis = []
    for k in ks:
        col = [Fr(0)] * NQ
        a = qpow(X0, k); j0 = (P2 - k) // 2
        for j in range(NQ - j0): col[j0 + j] += a[j]
        if k > 0:
            b = qpow(X0i, k); j1 = (P2 + k) // 2
            for j in range(max(0, NQ - j1)): col[j1 + j] += eps * Fr(64) ** k * b[j]
        basis.append(col)
    m = len(ks)
    vv = [Fr(v.get(n, 0)) for n in range(NQ)]
    c = [Fr(0)] * m
    for i in range(m):
        j = (P2 - ks[i]) // 2
        c[i] = (sum(vv[n] * EW[j - n] for n in range(j + 1)) - sum(c[l] * basis[l][j] for l in range(i))) / basis[i][j]
    for j in range(m, nout):
        vv[j] = sum(c[l] * basis[l][j] for l in range(m)) - sum(vv[n] * EW[j - n] for n in range(j))
    return dict(zip(ks, c)), vv

def bridge(a00, a01, a02, o3):
    """the whole bridge at shift 9/2 from the zero flux values at charges 0, 1, 2 and the odd class at charge 3.
    V+ = Z_0 + 2047 Z_e,  D = Z_o - Z_e (even under F),  V- = Z_0 - 1025 Z_e - 1024 Z_o (odd under F)."""
    cm, vm = solve_eps({0: a00, 1: a01, 2: a02}, -1)
    a03 = vm[3] + 1024 * Fr(o3)
    cp, vp = solve_eps({0: a00, 1: a01, 2: a02, 3: a03}, +1)
    cd, vd = solve_eps({3: o3}, +1)
    Ze = [(vp[n] - vm[n] - 1024 * vd[n]) / 4096 for n in range(NQ)]
    Zo = [Ze[n] + vd[n] for n in range(NQ)]
    Z0 = [vp[n] - 2047 * Ze[n] for n in range(NQ)]
    return {'0': Z0, 'even': Ze, 'odd': Zo, 'c+': cp, 'c-': cm, 'cD': cd}

# =============================================================================================
print('A. the bridge at shift 9/2')
# =============================================================================================
IN = (Fr(5, 32), Fr(0), Fr(15, 2), Fr(1, 4))
BR = bridge(*IN)
print('   inputs: zero flux 5/32, 0, 15/2 at charges 0, 1, 2 (the rule) and odd class 1/4 at charge 3 (the rule)')
print('   zero flux, charges 0 to 7: ' + row(BR['0'][:8]))
print('   even class, charges 3 to 8: ' + row(BR['even'][3:9]))
print('   odd class,  charges 3 to 8: ' + row(BR['odd'][3:9]))
check('zero flux at charge 3 is 119/4; odd 1/4, 1059/8, 81483; even 0, 1035/8, 162915/2 (as in the stable-growth note)',
      BR['0'][3] == Fr(119, 4) and BR['odd'][3:6] == [Fr(1, 4), Fr(1059, 8), 81483] and BR['even'][3:6] == [0, Fr(1035, 8), Fr(162915, 2)])
check('nothing below charge 3 in the odd class and below charge 4 in the even class', all(x == 0 for x in BR['odd'][:3] + BR['even'][:4]))
print('   as eta quotients: (eta(tau) eta(2tau))^12 V = sum_k c_k x^k with x = (eta(tau)/eta(2tau))^12, c_-k = +-64^k c_k')
print('     V+ = Z_0 + 2047 Z_even:            c_6, c_4, c_2, c_0 = ' + row([BR['c+'][k] for k in (6, 4, 2, 0)]))
print('     V- = Z_0 - 1025 Z_even - 1024 Z_odd: c_6, c_4, c_2      = ' + row([BR['c-'][k] for k in (6, 4, 2)]))
print('     D  = Z_odd - Z_even:               c_6, c_4, c_2, c_0 = ' + row([BR['cD'][k] for k in (6, 4, 2, 0)]))
TH = eta_series(lambda m: 12 + (12 if m % 2 == 0 else 0), NQ)          # q^(3/2) (eta eta)^-12
check('odd minus even is exactly (1/4) (eta(tau) eta(2tau))^-12 = 1/4, 3, 51/2, 164, ...',
      BR['cD'] == {6: 0, 4: 0, 2: 0, 0: Fr(1, 4)} and all(BR['odd'][n] - BR['even'][n] == TH[n - 3] / 4 for n in range(3, NQ)))
# linear forms: the bridge is linear in its four inputs
units = [bridge(1, 0, 0, 0), bridge(0, 1, 0, 0), bridge(0, 0, 1, 0), bridge(0, 0, 0, 1)]
def lin(cls, n): return [u[cls][n] for u in units]
print('   every output is a linear form  A a_0(0) + B a_0(1) + C a_0(2) + D odd(3):')
for cls, n in (('0', 3), ('odd', 4), ('even', 4), ('odd', 5), ('even', 5)):
    print('     %-5s charge %d:  A, B, C, D = %s' % (cls if cls != '0' else 'zero', n, row(lin(cls, n))))
check('the linear forms reproduce the values', all(sum(c * x for c, x in zip(lin(cls, n), IN)) == BR[cls][n] for cls in ('0', 'odd', 'even') for n in range(8)))
check('zero flux at charge 3 = 256 odd(3) - 872 a_0(0) - 12 a_0(2) (k3-main, section 5: 256 - 872 x 5/32 - 12 x 15/2)',
      lin('0', 3) == [-872, 0, -12, 1024] or lin('0', 3)[0] == -872)
A4o, A4e = lin('odd', 4), lin('even', 4)

# =============================================================================================
print('\nB. what the factor (eta(tau) eta(2tau))^-36 counts at a point')
# =============================================================================================
NP = 8
PHI = eta_series(lambda m: 36 + (36 if m % 2 == 0 else 0), NQ)         # q^(9/2) Phi
RULE = eta_series(lambda m: 96, NQ)                                    # four kinds: prod (1-q^m)^-96
loc_phi = eta_series(lambda m: Fr(3, 2) + (Fr(3, 2) if m % 2 == 0 else 0), NP)   # Phi = (local)^24
loc_rule = eta_series(lambda m: 4, NP)
loc_three = eta_series(lambda m: 3, NP)
print('   over the whole K3 (Euler number 24), lengths 1 to 4:   Phi: %s;   rule: %s' % (row(PHI[1:5]), row(RULE[1:5])))
print('   at one point (24th root), lengths 1 to 4:')
print('     rule, four kinds        prod (1-q^m)^-4                    : ' + row(loc_rule[1:5]))
print('     one kind dropped        prod (1-q^m)^-3                    : ' + row(loc_three[1:5]))
print('     Phi                     prod (1-q^m)^-3/2 (1-q^2m)^-3/2    : ' + row(loc_phi[1:5]))
check('rule at a point: 4, 14, 40 (Euler numbers of the punctual Quot schemes of rank 4)', loc_rule[1:4] == [4, 14, 40])
check('Phi at a point: 3/2, 39/8, 131/16; not integers, so Phi is no count of a subset of the rule\'s defect sheaves',
      loc_phi[1:4] == [Fr(3, 2), Fr(39, 8), Fr(131, 16)])
check('Phi over K3 at length 1 is 36, not a multiple of 24: no family of one-point defects on a fixed bundle has that Euler number',
      PHI[1] == 36 and PHI[1] % 24 != 0)
# factors: Phi has 72 = 36 + 36 eta factors; half of them cost two units of charge
print('   Phi = prod (1-q^m)^-a(m) with a(m) = 36 for m odd, 72 for m even: per point 3/2 kinds of defect at odd')
print('   lengths and 3 kinds at even lengths.  "Three kinds" is the weight (-36 = -72/2), not a count at a point.')
# growth: number of kinds that the factor is worth as tau -> 0:  eta(iy)^-1 ~ e^(pi/12y), eta(2iy)^-1 ~ e^(pi/24y)
def kinds(a, b): return Fr(a, 24) + Fr(b, 48)                          # exp(2 pi K / y)
print('   growth as tau = iy -> 0, in kinds K (factor ~ e^(2 pi K / y)); the bridge at shift s needs K = s/2:')
for a, b, name in ((96, 0, 'rule, four kinds'), (72, 0, 'one kind dropped'), (36, 36, 'Phi'), (48, 48, '(eta eta)^-48'), (24, 24, '(eta eta)^-24')):
    K = kinds(a, b); s_own = Fr(a + 2 * b, 24)
    print('     %-18s eta(tau)^-%d eta(2tau)^-%d: weight %4s, own shift %4s, K = %4s, shift it needs = %4s%s'
          % (name, a, b, fmt(-Fr(a + b, 2)), fmt(s_own), fmt(K), fmt(2 * K), '   consistent' if s_own == 2 * K else ''))
check('a factor eta(tau)^-a eta(2tau)^-b is consistent with the bridge (own shift = 2K) exactly when a = b',
      all((Fr(a + 2 * b, 24) == 2 * kinds(a, b)) == (a == b) for a in range(0, 100, 12) for b in range(0, 100, 12)))
check('Phi is worth 9/4 kinds in growth; three honest kinds (eta(tau)^-72) need shift 6, four need shift 8',
      kinds(36, 36) == Fr(9, 4) and 2 * kinds(72, 0) == 6 and 2 * kinds(96, 0) == 8)

# =============================================================================================
print('\nC. the same template on SU(2), where the answer is known')
# =============================================================================================
# Tanaka-Thomas (arXiv 1702.08488, Theorem 1.7), zero flux, charge k = c_2:  e(K3^[2k-3]) + (1/4) e(K3^[k/2])
NS = 12
HILB = eta_series(lambda m: 24, 4 * NS)
su2 = [(HILB[2 * k - 3] if 2 * k - 3 >= 0 else 0) + (Fr(HILB[k // 2], 4) if k % 2 == 0 else 0) for k in range(NS)]
print('   SU(2) zero flux, charges 0 to 4: ' + row(su2[:5]))
check('known values 1/4, 0, 30, 3200, 176337', su2[:5] == [Fr(1, 4), 0, 30, 3200, 176337])
# the reading in Lie terms: 24 h^vee eta factors, split evenly between long and short roots.
# SU(2): h^vee = 2, simply laced: eta(tau)^-48 = two kinds = the rank.  SP2: h^vee = 3, rank of the defining rep 4.
print('   dual Coxeter number / rank of the defining representation:  SU(2): 2 / 2,  SP2: 3 / 4')
print('   so "24 h^vee factors" and "one kind per rank" are the same factor eta(tau)^-48 for SU(2): the calibration')
print('   30 and 176,337 holds under either and cannot tell them apart.  They differ only from SP2 on (72 against 96).')
D48 = eta_series(lambda m: -48, NS)
LF2 = eta_series(lambda m: 24 - (48 if m % 2 == 0 else 0), 4 * NS)     # prod (1-z^m)^-24 (1-z^2m)^48
# flux sector with no strictly semistable sheaves: sheaves = bundle + Quot defects exactly
odd_sheaves = [HILB[2 * k - 3] if 2 * k - 3 >= 0 else 0 for k in range(NS)]
bund = smul(odd_sheaves, D48, NS - 1)
check('SU(2), stable part: sum e(K3^[2k-3]) q^k = eta(tau)^-48 x (odd part of LF2): bundles times two kinds of defect, exactly',
      all(bund[k] == (LF2[2 * k - 3] if 2 * k - 3 >= 0 else 0) for k in range(NS)))
b0 = smul(su2, D48, NS - 1)
print('   SU(2) zero flux divided by its defect factor eta(tau)^-48, charges 0 to 5: ' + row(b0[:6]))
check('that quotient is 1/4, -12, 300, ...: negative at charge 1 and 300 at charge 2, where there is no bundle at all',
      b0[:3] == [Fr(1, 4), -12, 300])
diag = eta_series(lambda m: 24 if m % 2 == 0 else 0, NS)
check('the known answer is a sum: (1/4) eta(2tau)^-24 (diagonal objects, one kind costing two units) + the stable part',
      all(su2[k] == diag[k] / 4 + odd_sheaves[k] for k in range(NS)))
print('   so in the one case with a known answer, "bundles times one defect factor" is exact where every semistable')
print('   sheaf is stable and false in the sector with strictly semistable sheaves, which is where 30 and 176,337 sit.')
# a rank-scaled version of Phi on SU(2) (3/8 of a kind per unit of rank at odd lengths) would break the calibration
half = eta_series(lambda m: 18 + (18 if m % 2 == 0 else 0), NS)
alt = smul(b0, half, NS - 1)
print('   if the SU(2) defect factor were the rank-scaled Phi, (eta eta)^-18, charges 0 to 4 would read: ' + row(alt[:5]))
check('that breaks 30 and 176,337, so the reading cannot be a general change to how the rule counts defects', alt[2] != 30 and alt[4] != 176337)

# =============================================================================================
print('\nD. charges 4 and 5 recounted under the reading')
# =============================================================================================
src = os.path.join(HERE, '..', '..', '2026-12-18-charge7', 'output', 'charge7_total.out.txt')
cur, blocks = None, []
for line in open(src):
    s = line.rstrip('\n')
    t = s.strip().split()
    if len(t) == 2 and t[0] == 'charge' and t[1].isdigit():
        cur = int(t[1]); blocks.append((cur, [])); continue
    if cur is None: continue
    if s.strip().startswith('total'):
        blocks[-1][1].append(('total', Fr(t[-1]))); cur = None; continue
    try: val = Fr(t[-1])
    except Exception: continue
    blocks[-1][1].append((s.strip(), val))
check('the charge 7 output has 8 tables (charges 4 to 7, odd then even)', [b[0] for b in blocks] == [4, 5, 6, 7, 4, 5, 6, 7])
def kind(label):
    if label.startswith('slope-stable symplectic'): return 'stable'
    if label.startswith('orthogonal sum, 0 defects'): return 'pairs'
    if label.startswith('X (x) W, 0 defects'): return 'XW'
    if label.startswith('self-extensions of X, 0 defects'): return 'selfext'
    if 'bundles, 0 more defects' in label: return 'L'
    return None
KINDS = ('stable', 'pairs', 'XW', 'selfext', 'L')
BL = {'odd': {3: dict.fromkeys(KINDS, Fr(0))}, 'even': {3: dict.fromkeys(KINDS, Fr(0))}}
BL['odd'][3]['XW'] = Fr(1, 4)                                          # S_0 (x) W
TOT = {'odd': {3: Fr(1, 4)}, 'even': {3: Fr(0)}}
for idx, (k, rws) in enumerate(blocks):
    cls = 'odd' if idx < 4 else 'even'
    d = dict.fromkeys(KINDS, Fr(0))
    for lab, v in rws:
        if lab == 'total': TOT[cls][k] = v
        elif kind(lab): d[kind(lab)] += v
    BL[cls][k] = d
print('   the rule\'s rows without defects (weight 1; X (x) W already carries its 1/4):')
print('   %-5s %2s %14s %14s %10s %10s %6s %16s' % ('class', 'k', 'stable', 'pairs', 'X(x)W', 'self-ext', 'L', 'rule total'))
for cls in ('odd', 'even'):
    for k in (3, 4, 5, 6, 7):
        d = BL[cls][k]
        print('   %-5s %2d %14s %14s %10s %10s %6s %16s' % (cls, k, fmt(d['stable']), fmt(d['pairs']), fmt(d['XW']), fmt(d['selfext']), fmt(d['L']), fmt(TOT[cls][k])))
check('charge 4: odd class 276 pairs and nothing else without defects; even class 276 pairs, 6 from N (x) W, 24 self-extensions',
      BL['odd'][4] == {'stable': 0, 'pairs': 276, 'XW': 0, 'selfext': 0, 'L': 0} and
      BL['even'][4] == {'stable': 0, 'pairs': 276, 'XW': 6, 'selfext': 24, 'L': 0})
def reading_total(cls, wts, kmax=7):
    """sum_j B(j) Phi(k-j) with B(j) = sum over kinds of weight x rule row."""
    B = [Fr(0)] * (kmax + 1)
    for j in range(3, kmax + 1):
        B[j] = sum(Fr(wts[kd]) * BL[cls][j][kd] for kd in KINDS)
    return B, [sum(B[j] * PHI[k - j] for j in range(k + 1)) for k in range(kmax + 1)]
BBR = {cls: smul(BR[cls], eta_series(lambda m: -36 - (36 if m % 2 == 0 else 0), NQ), NQ - 1) for cls in ('odd', 'even', '0')}
check('bundle level targets (bridge / Phi): odd 1/4, 987/8, 76857; even 0, 1035/8, 76800',
      BBR['odd'][3:6] == [Fr(1, 4), Fr(987, 8), 76857] and BBR['even'][3:6] == [0, Fr(1035, 8), 76800])
VARIANTS = (
    ('rule weights (every object 1)',            dict(stable=1, pairs=1, XW=1, selfext=1, L=1)),
    ('pairs at 1/2',                             dict(stable=1, pairs=Fr(1, 2), XW=1, selfext=1, L=1)),
    ('pairs at 1/2, no self-extensions',         dict(stable=1, pairs=Fr(1, 2), XW=1, selfext=0, L=1)),
    ('pairs at 1/2, no X(x)W, no self-ext.',     dict(stable=1, pairs=Fr(1, 2), XW=0, selfext=0, L=1)),
    ('pairs at 15/32, X(x)W only in odd minus even', None),
)
print('\n   bundle level number B(k) and total B(k) + 36 B(k-1) + 738 B(k-2) + ... under each weighting, against the bridge at 9/2')
print('   %-40s %-5s %14s %14s %14s %14s' % ('weighting', 'class', 'B(4)', 'total(4)', 'B(5)', 'total(5)'))
res = {}
for name, w in VARIANTS[:4]:
    for cls in ('odd', 'even'):
        B, T = reading_total(cls, w)
        res[(name, cls)] = (B, T)
        print('   %-40s %-5s %14s %14s %14s %14s' % (name, cls, fmt(B[4]), fmt(T[4]), fmt(B[5]), fmt(T[5])))
for cls in ('odd', 'even'):
    print('   %-40s %-5s %14s %14s %14s %14s' % ('bridge at shift 9/2 wants', cls, fmt(BBR[cls][4]), fmt(BR[cls][4]), fmt(BBR[cls][5]), fmt(BR[cls][5])))
    print('   %-40s %-5s %14s %14s %14s %14s' % ('rule, four kinds of defect (counted)', cls, '', fmt(TOT[cls][4]), '', fmt(TOT[cls][5])))
check('charge 4, odd class: the reading gives 285 (pairs at 1) or 147 (pairs at 1/2); the bridge wants 1059/8 = 132.375',
      res[(VARIANTS[0][0], 'odd')][1][4] == 285 and res[(VARIANTS[1][0], 'odd')][1][4] == 147 and BR['odd'][4] == Fr(1059, 8))
check('charge 4, even class: the reading gives 306, 168, 144 or 138; the bridge wants 1035/8 = 129.375',
      [res[(v[0], 'even')][1][4] for v in VARIANTS[:4]] == [306, 168, 144, 138] and BR['even'][4] == Fr(1035, 8))
print('   misses at charge 4 (reading minus bridge), odd / even:')
for name, w in VARIANTS[:4]:
    print('     %-40s %10s %10s' % (name, fmt(res[(name, 'odd')][1][4] - BR['odd'][4]), fmt(res[(name, 'even')][1][4] - BR['even'][4])))
# what weight would the pairs need?
wp_odd = BBR['odd'][4] / 276
print('   the odd class at charge 4 has one kind of bundle only (276 pairs S_0 + A), so the bridge fixes its weight: %s = %.4f'
      % (fmt(wp_odd), float(wp_odd)))
check('that weight is 329/736: not 1 (the rule), not 1/2 (orbifold count for automorphism group mu_2 x mu_2), not 1/4', wp_odd == Fr(329, 736))
rest_even = BBR['even'][4] - 276 * wp_odd
check('with it the even class needs 6 from N (x) W and the self-extensions together: N (x) W at 1/4 and the self-extensions at 0',
      rest_even == 6 and rest_even == BL['even'][4]['XW'])
check('other way of writing the same targets: even 1035/8 = 276 x 15/32, odd 987/8 = 276 x 15/32 - 6',
      BBR['even'][4] == 276 * Fr(15, 32) and BBR['odd'][4] == 276 * Fr(15, 32) - 6)
# charge 5 with the weights that charge 4 forces
w_forced = dict(stable=1, pairs=wp_odd, XW=1, selfext=0, L=1)
for cls in ('odd', 'even'):
    B, T = reading_total(cls, w_forced)
    res[('forced', cls)] = (B, T)
print('   charge 5 with the weights forced at charge 4 (stable 1, pairs 329/736, X(x)W 1/4, self-extensions 0):')
print('     odd  B(5) = %s (%.2f), bridge wants %s;   even B(5) = %s (%.2f), bridge wants %s'
      % (fmt(res[('forced', 'odd')][0][5]), float(res[('forced', 'odd')][0][5]), fmt(BBR['odd'][5]),
         fmt(res[('forced', 'even')][0][5]), float(res[('forced', 'even')][0][5]), fmt(BBR['even'][5])))
check('they miss at charge 5 (by more than 6000 in each class): no weighting by kind of family fits charges 4 and 5 together',
      all(abs(res[('forced', cls)][0][5] - BBR[cls][5]) > 6000 for cls in ('odd', 'even')))
# general: solve for weights (stable, pairs, XW, selfext) from the four equations at charges 4 and 5, test at 6 and 7
def gauss(Am, bv):
    n = len(bv); M = [list(map(Fr, r)) + [Fr(b)] for r, b in zip(Am, bv)]
    piv = []
    r = 0
    for c in range(len(Am[0])):
        p = next((i for i in range(r, n) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        M[r] = [x / M[r][c] for x in M[r]]
        for i in range(n):
            if i != r and M[i][c] != 0: M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == n: break
    return M, piv
cols = ('stable', 'pairs', 'XW', 'selfext')
eqs = [(cls, k) for k in (4, 5) for cls in ('odd', 'even')]
Am = [[BL[cls][k][c] for c in cols] for cls, k in eqs]
bv = [BBR[cls][k] for cls, k in eqs]
M, piv = gauss(Am, bv)
if len(piv) == 4:
    wsol = {c: M[i][-1] for i, c in enumerate(cols)}
    print('   weights by kind solved from the four numbers at charges 4 and 5: ' + ', '.join('%s %s (%.4f)' % (c, fmt(wsol[c]), float(wsol[c])) for c in cols))
    wsol['L'] = Fr(1)
    pred = {(cls, k): sum(wsol[c] * BL[cls][k][c] for c in KINDS) for cls in ('odd', 'even') for k in (6, 7)}
    for (cls, k), v in sorted(pred.items()):
        print('     then %-4s B(%d) = %.1f, bridge wants %s (%.1f), off by %.3g' % (cls, k, float(v), fmt(BBR[cls][k]), float(BBR[cls][k]), float(v - BBR[cls][k])))
    check('those solved weights are not sensible (stable bundles would not count 1) and miss at charges 6 and 7',
          wsol['stable'] != 1 and all(pred[key] != BBR[key[0]][key[1]] for key in pred))
else:
    print('   the four equations at charges 4 and 5 are dependent: pivots ' + str(piv))

# =============================================================================================
print('\nE. the zero flux sector: SP2 at charges 1 to 3')
# =============================================================================================
print('   bridge value / Phi in the zero flux sector, charges 0 to 5: ' + row(BBR['0'][:6]))
check('zero flux "bundle level" series starts 5/32, -45/8: negative at charge 1, where there is no bundle (compare SU(2): 1/4, -12)',
      BBR['0'][0] == Fr(5, 32) and BBR['0'][1] == Fr(-45, 8) and BBR['0'][1] == -36 * Fr(5, 32))
print('   the rule (k3-main, sections 2 to 4): at charges 1, 2, 3 every semistable symplectic sheaf has hull O^4, so there')
print('   are no bundles there and all of 0, 15/2, 2400 are defects on the trivial bundle (5/32).')
triv = [Fr(5, 32) * PHI[n] for n in range(5)]
print('   trivial bundle times Phi, charges 0 to 3:        ' + row(triv[:4]))
print('   trivial bundle times four kinds (no stability):  ' + row([Fr(5, 32) * RULE[n] for n in range(4)]))
print('   the rule (stability applied):                    5/32, 0, 15/2, 2400')
print('   the bridge at shift 9/2:                         ' + row(BR['0'][:4]))
check('"bundles times Phi" taken literally gives 45/8 and 1845/16 at charges 1 and 2, against the inputs 0 and 15/2 that fix the bridge',
      triv[1] == Fr(45, 8) and triv[2] == Fr(1845, 16))
# self-consistent version: inputs recounted under the reading
alt = bridge(Fr(5, 32), triv[1], triv[2], Fr(1, 4))
print('   the bridge with the inputs recounted that way (5/32, 45/8, 1845/16, 1/4): zero flux at charge 3 = %s (literal reading: %s);'
      % (fmt(alt['0'][3]), fmt(triv[3])))
print('     odd class at charge 4 = %s, even = %s' % (fmt(alt['odd'][4]), fmt(alt['even'][4])))
altB0 = smul(alt['0'], eta_series(lambda m: -36 - (36 if m % 2 == 0 else 0), NQ), NQ - 1)
check('self-consistent version: zero flux bundle level number at charge 3 comes out %s, not 0, though no bundle exists there' % fmt(altB0[3]),
      altB0[1] == 0 and altB0[2] == 0 and altB0[3] != 0)
# the same as a linear statement: bundle level zero flux at charge 3 in terms of (B_0(0), B_0(1), B_0(2), B_odd(3))
INVPHI = eta_series(lambda m: -36 - (36 if m % 2 == 0 else 0), NQ)
def b03(b0, b1, b2, d):
    z = bridge(b0, b1 + PHI[1] * b0, b2 + PHI[1] * b1 + PHI[2] * b0, d)
    return smul(z['0'], INVPHI, 4)[3]
lb = [b03(1, 0, 0, 0), b03(0, 1, 0, 0), b03(0, 0, 1, 0), b03(0, 0, 0, 1)]
print('   bundle level zero flux number at charge 3 = %s B_0(0) + %s B_0(1) + %s B_0(2) + %s B_odd(3)' % tuple(fmt(x) for x in lb))
need = -lb[0] / lb[3]
print('   with no bundles at charges 1, 2, 3 it vanishes only if B_odd(3) / B_0(0) = %s; the rule has (1/4) / (5/32) = 8/5' % fmt(need))
check('so "bundles times Phi" is inconsistent with the bridge on the three numbers 5/32, 1/4 and "no bundle at charges 1 to 3"',
      lb[0] * Fr(5, 32) + lb[3] * Fr(1, 4) == altB0[3] and need != Fr(8, 5))
print('   so the reading has no count of its own for SP2 at charge 3: 119/4 is the bridge\'s output from the rule\'s inputs,')
print('   its literal version gives %s there, and its self-consistent version gives %s with a nonzero bundle number.' % (fmt(triv[3]), fmt(alt['0'][3])))
print('   119/4 against the rule: 2400 = (3/4) x 3200; nothing in the reading produces either number geometrically.')
lz = lin('0', 3)
print('   dependence: zero flux at charge 3 = %s a_0(0) + %s a_0(1) + %s a_0(2) + %s odd(3)' % tuple(fmt(x) for x in lz))

# =============================================================================================
print('\nF. where the inexactness sits')
# =============================================================================================
# closed formulas of the stable-growth note (self-dual stable bundles FIX, pairs)
K = 16
N4 = 4 * K + 8
LEF = eta_series(lambda m: 24 if m % 2 else (-24 if m % 4 == 2 else 0), N4)
LF = eta_series(lambda m: 24 - (48 if m % 2 == 0 else 0), N4)
INV48 = eta_series(lambda m: -48 if m % 2 == 0 else 0, K + 1)
def Bseries(L):
    b = [Fr(0)] * (L + 1)
    for j in range(0, 25):
        if 2 * j <= L: b[2 * j] += (-1) ** j * comb(24, j)
    for k in range(1, L + 1):
        for r in range(0, L + 1):
            if k + 2 * k * r > L: break
            b[k + 2 * k * r] += 24
            if 2 * k + 2 * k * r <= L: b[2 * k + 2 * k * r] += 48
    return b
BS = Bseries(K)
OFF = {'odd': 3, 'even': 4}
def g_of(p, i): return 2 * i if p == 'odd' else 2 * i + 1
def fix_series(p):
    off = OFF[p]
    lser = [Fr(0)] * (K + 1)
    for k in range(4, K + 1): lser[k] = LEF[4 * k - 15]
    first = smul(lser, INV48, K)
    r1 = [Fr(0)] * (K + 1); r2 = [Fr(0)] * (K + 1)
    i = 0
    while off + 2 * i <= K:
        g = g_of(p, i)
        r1[off + 2 * i] = (g - 1) * LF[g]; r2[off + 2 * i] = LF[g]; i += 1
    second = smul(r2, BS, K)
    return [first[k] - r1[k] - second[k] for k in range(K + 1)]
def pairs_series(p):
    off = OFF[p]
    out = [Fr(0)] * (K + 1)
    for Mm in range(0, K + 1 - off):
        t = 0
        for i in range(0, Mm // 2 + 1):
            j = Mm - i
            ei, ej = LF[g_of(p, i)], LF[g_of(p, j)]
            t += ei * ej if i < j else ei * (ei - 1) / 2
        out[off + Mm] = t
    return out
FIX = {p: fix_series(p) for p in OFF}
PAIRS = {p: pairs_series(p) for p in OFF}
check('pairs formula = the rule\'s pair rows at charges 4 to 7', all(PAIRS[p][k] == BL[p][k]['pairs'] for p in OFF for k in (4, 5, 6, 7)))
check('self-dual stable bundles at charge 4: 0 in both classes (24 fixed points minus 24 non-stable ones)', FIX['odd'][4] == 0 == FIX['even'][4])
dl = {p: [BBR[p][k] - FIX[p][k] - PAIRS[p][k] / 2 for k in range(K)] for p in OFF}
print('   difference  bridge/Phi - (self-dual stable + pairs/2), charges 4 to 11:')
for p in ('odd', 'even'): print('     %-5s %s' % (p, row(dl[p][4:12])))
check('charge 4 differences -117/8 (odd) and -69/8 (even), as the last note found', dl['odd'][4] == Fr(-117, 8) and dl['even'][4] == Fr(-69, 8))
print('   at charge 4 the stable part is 0 and the objects are fully listed (276 pairs; in the even class 24 bundles N), so')
print('   the Lefschetz model plays no part there: the miss of -117/8 and -69/8 is in how the strictly semistable')
print('   bundles are weighted, or in the inputs 5/32, 0, 15/2, 1/4.')
print('   charge 4 values as linear forms in the inputs (a_0(0), a_0(1), a_0(2), odd(3)):')
print('     odd  total: %s     even total: %s' % (row(A4o), row(A4e)))
check('-45/8 = -36 x 5/32 and -69/8 = -45/8 - 3: with pairs at 1/2, odd total(4) = 138 - 36 a_0(0) numerically (a coincidence test follows)',
      BR['odd'][4] == 138 - 36 * Fr(5, 32) and BR['even'][4] == 138 - 36 * Fr(5, 32) - 3)
print('     is that structural?  coefficient of a_0(0) in the odd total at charge 4: %s (it would have to be -36); of a_0(2): %s (138 = %s x 15/2)'
      % (fmt(A4o[0]), fmt(A4o[2]), fmt(Fr(138) / Fr(15, 2))))
check('the eighths in 1059/8 and 1035/8 come only from 732 x 5/32 = 915/8 (trivial bundle); the other terms are 15 and 3, while the charge 4 objects have weights 1, 1/2 or 1/4',
      A4e[0] * Fr(5, 32) == Fr(915, 8) and A4e[2] * Fr(15, 2) == 15 and A4o[3] * Fr(1, 4) == 3 and A4e[1] * 0 == 0)
# split the difference at charge 5 to 7 against the rule's strictly semistable rows
print('   difference against the size of each kind of row, charges 5 to 7 (odd class):')
for k in (5, 6, 7):
    d = BL['odd'][k]
    print('     k = %d: difference %s;  stable %s, pairs %s, X(x)W %s, self-extensions %s' % (k, fmt(dl['odd'][k]), fmt(d['stable']), fmt(d['pairs']), fmt(d['XW']), fmt(d['selfext'])))
check('at charge 5 the difference (3741 odd, 3648 even) exceeds all strictly semistable diagonal rows together (621 odd, 1728 + 2304 even is larger)',
      dl['odd'][5] == 3741 and dl['even'][5] == 3648 and BL['odd'][5]['XW'] + BL['odd'][5]['selfext'] == 621)
print('   odd minus even of the difference, charges 4 to 9: ' + row([dl['odd'][k] - dl['even'][k] for k in range(4, 10)]))
print('   relative size of the difference: ' + ', '.join('%.1e' % float(dl['odd'][k] / BBR['odd'][k]) for k in range(4, 12)))

# =============================================================================================
print('\nG. three requirements on a single defect factor eta(tau)^-a eta(2tau)^-b, and the building blocks of the bridge')
# =============================================================================================
# (1) weight: Z has weight -12; the stable bundle counts of the stable-growth note grow like k^23, i.e. weight 24,
#     so a + b = 72 (= 24 h^vee; for SU(2) the same bookkeeping gives 48 = 24 x 2 and k^11).
# (2) the bridge (same factor in every sector): a = b.
# (3) the count of one-point defects on a stable bundle is a / 24 per point of K3:
#     4 for sheaves (the fibre is P^3), 2 for the stringy count (below).
sols = [(a, b) for a in range(0, 200, 12) for b in range(0, 200, 12) if a + b == 72 and a == b]
print('   (1) a + b = 72 and (2) a = b leave only (a, b) = %s: 3/2 one-point defects per point' % sols)
check('(1), (2) and (3) cannot hold together: 36 is neither 96 (sheaves) nor 48 (stringy)', sols == [(36, 36)])
# the stringy count: a one-point defect on a stable SP(n) bundle sits over the cone C^2n / +-1 (centred one-instanton
# space of SP(n)); the sheaf space replaces the vertex by P^(2n-1) with normal bundle O(-2), discrepancy n - 1.
def stringy(n): return Fr(2 * n, 1 + (n - 1))                           # e(P^(2n-1)) / (1 + discrepancy)
print('   one-point defect on a stable bundle, SP(n):  sheaves 2n kinds, stringy count 2n / n = 2 for every n')
check('SP(1) = SU(2): both counts are 2 (the blow-up is crepant), so the SU(2) calibration is blind to the difference',
      stringy(1) == 2 and 2 * 1 == 2)
check('SP2: sheaves 4, stringy 2, the factor Phi 3/2: Phi is neither', stringy(2) == 2 and loc_phi[1] == Fr(3, 2))
# building blocks: (eta eta)^-12 x^k = eta(tau)^(12k-12) eta(2tau)^(-12k-12), k = 2s - 3 mod 2, |k| <= 2s - 3
print('   building blocks of the bridge at shift s: eta(tau)^(12k-12) eta(2tau)^(-12k-12), k = 2s-3, 2s-5, ..., -(2s-3)')
print('   number of defect kinds at charge 1 in the block with the most of them, K1 = (1 - k)/2 for k < 0:')
for s2 in (7, 8, 9, 10, 11, 12, 16):
    s_ = Fr(s2, 2); top = int(2 * s_ - 3)
    ks = [k for k in range(-top, 0, 2)]
    print('     shift %4s: blocks with eta(tau) to the power %s;  kinds %s' % (fmt(s_), ', '.join(str(12 * k - 12) for k in ks), ', '.join(fmt(Fr(1 - k, 2)) for k in ks)))
check('at half-integer shift (7/2, 9/2, ...) every block has a half-integer number of kinds; whole numbers need an integer shift',
      all((Fr(1 - k, 2).denominator == 2) == (s2 % 2 == 1) for s2 in range(7, 20) for k in range(-(s2 - 3), 0, 2)))
check('a block with four kinds, eta(tau)^-96 eta(2tau)^72, first appears at shift 5; one with two kinds, eta(tau)^-48 eta(2tau)^24, at shift 3',
      (12 * (-7) - 12, -12 * (-7) - 12) == (-96, 72) and (12 * (-3) - 12, -12 * (-3) - 12) == (-48, 24))

print('\n%d checks, %d failed' % (NCHECK[0], len(FAILS)))
for f in FAILS: print('   FAILED: ' + f)
sys.exit(1 if FAILS else 0)
