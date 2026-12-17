#!/usr/bin/env python3
"""Odd SO5 flux class at charge 5 (and 4) on K3: twisted rank-4 symplectic sheaves, 17 Dec 2026.

Run:  python3 -I charge5_odd.py        (standard library and gcc only; about half a minute)

What is computed here, and what is only assembled here:
  * BY SCRIPT: the contribution of every sheaf whose double dual is S_0 (x) P (one defect at charge 4,
    two defects at charge 5).  quot_count.c counts points of the Quot schemes over F_p for both forms
    of the plane P; the counts are fitted to polynomials in p and pushed through the rule
        Phi(q) = [N+(q) - F+(q)/2] / (2(q-1))  +  N-(q) / (2(q+1)),      count = lim_{q->1} Phi(q).
  * BY SCRIPT: the bridge comparison (the exact solver of the shift-fit note, read only).
  * BY HAND (assembled here from Euler numbers): the locally free part and the one-defect parts,
    and the table of weights (Euler obstructions) per class.  The weights 1, 2, 3 are backed by the
    Macaulay2 files next to this script; the weight 4 at S' (x) P is a hand value.
"""
import os, subprocess, sys, tempfile
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
NCHECK, FAILS = [0], []
def check(msg, ok):
    NCHECK[0] += 1
    print('   [%s] %s' % ('ok' if ok else 'FAILED', msg))
    if not ok:
        FAILS.append(msg)

# ---------------------------------------------------------------------------------------------
# 1. finite-field counts of the defect strata over S_0 (x) P
# ---------------------------------------------------------------------------------------------
PRIMES = [3, 5, 7, 11, 13, 17, 19, 23]          # seven to fit degree <= 6, the eighth as a test
tmp = tempfile.mkdtemp(prefix='quot_count_')
exe = os.path.join(tmp, 'quot_count')
subprocess.run(['gcc', '-O2', '-o', exe, os.path.join(HERE, 'quot_count.c')], check=True)

def run(mode, p, form):
    out = subprocess.run([exe, mode, str(p), form], capture_output=True, text=True, check=True).stdout
    return {int(l.split()[0]): tuple(map(int, l.split()[1:])) for l in out.splitlines() if l.strip()}

def interpolate(xs, ys):
    n, coef = len(xs), [Fr(0)] * len(xs)
    for i in range(n):
        num, den = [Fr(1)], Fr(1)
        for j in range(n):
            if j != i:
                num = [(num[k - 1] if k else 0) - xs[j] * (num[k] if k < len(num) else 0) for k in range(len(num) + 1)]
                den *= xs[i] - xs[j]
        for k, a in enumerate(num):
            coef[k] += ys[i] * a / den
    return coef
ev = lambda c, x: sum(a * Fr(x) ** k for k, a in enumerate(c))
dv = lambda c, x: sum(k * a * Fr(x) ** (k - 1) for k, a in enumerate(c) if k)

def limits(mode):
    """per class: (limit of Phi, half the Euler number of the objects with exactly one flag)"""
    data = {f: {p: run(mode, p, f) for p in PRIMES} for f in 'sn'}
    keys = sorted({k for f in 'sn' for p in PRIMES for k in data[f][p]})
    res, good = {}, True
    for k in keys:
        col = lambda f, i: [data[f][p].get(k, (0, 0, 0))[i] for p in PRIMES]
        fits = []
        for ys in (col('s', 0), col('s', 1), col('n', 0), col('s', 2)):
            c = interpolate(PRIMES[:7], ys[:7])
            good &= ev(c, PRIMES[7]) == ys[7]
            fits.append(c)
        Np, Fp, Nm, N1 = fits
        good &= ev(Np, 1) - ev(Fp, 1) / 2 == 0                     # no pole at q = 1
        res[k] = ((dv(Np, 1) - dv(Fp, 1) / 2) / 2 + ev(Nm, 1) / 4, dv(N1, 1) / 4)
    return res, good

# weights (Euler obstruction of the local model = Behrend weight of the rule) per class.
# keys of modes A and C are the bits (isotropic component invertible, rank of I as a map W -> V (x) P* is 2,
# c = 0, T = 0, T in C.N); keys of modes O and D count the defects of rank one.
NU = {'O': {0: 1, 1: 2},
      'D': {0: 1, 1: 1, 2: 2},
      'A': {0b00110: 4, 0b01000: 2, 0b11000: 2, 0b11010: 3, 0b11100: 3},
      'C': {0b00111: 2, 0b01000: 1, 0b01100: 1, 0b11000: 1, 0b11001: 2, 0b11011: 2, 0b11100: 1, 0b11101: 2}}
NAMES = {'O': 'one defect (charge 4)', 'D': 'two defects at two points', 'A': 'two defects at one point, Q = k^2',
         'C': 'two defects at one point, Q curvilinear (per direction)'}
W1, WNU, FLAG1 = {}, {}, {}
print('1. Finite-field counts over S_0 (x) P, primes %s' % PRIMES)
for mode in 'ODAC':
    res, good = limits(mode)
    check('%s: counts are polynomials in p (eighth prime reproduced), no pole at q = 1' % NAMES[mode], good)
    for k, (lim, fl) in res.items():
        print('        class %s: limit %-4s weight %d' % (format(k, '05b'), lim, NU[mode][k]))
    W1[mode] = sum(l for l, _ in res.values())
    WNU[mode] = sum(l * NU[mode][k] for k, (l, _) in res.items())
    FLAG1[mode] = sum(f for _, f in res.values())
    print('        total: %s at weight 1, %s with the weights; one-flag objects contribute %s' % (W1[mode], WNU[mode], FLAG1[mode]))
check('one defect: 3 per point at weight 1 (1 + 2), 5 with weight 2 on the rank-one defects', W1['O'] == 3 and WNU['O'] == 5)
check('two points: 12 per pair at weight 1, 20 with the weights', W1['D'] == 12 and WNU['D'] == 20)
check('one point: 7/2 + 2*5 = 27/2 at weight 1, 11 + 2*8 = 27 with the weights',
      W1['A'] + 2 * W1['C'] == Fr(27, 2) and WNU['A'] + 2 * WNU['C'] == 27)

# ---------------------------------------------------------------------------------------------
# 2. charge 4
# ---------------------------------------------------------------------------------------------
E_K3 = 24
E_M10, E_DELTA = 324, 48                  # M(v_-) of K3^[2] type; its sheaves that are not locally free
LF10 = E_M10 - E_DELTA                    # 276 locally free
print('\n2. Charge 4 (class v_0 + v_-): bundles S_0 + S, and one defect on S_0 (x) P')
o4_rule = LF10 + E_K3 * WNU['O']
o4_one = LF10 + E_K3 * W1['O']
check('rule weights: 276 + 24*5 = 396', o4_rule == 396)
check('weight 1 everywhere: 276 + 24*3 = 348', o4_one == 348)
check('bundle closure only: e(M_10) = 324', E_M10 == 324)

# ---------------------------------------------------------------------------------------------
# 3. charge 5 (class 2 v_-)
# ---------------------------------------------------------------------------------------------
print('\n3. Charge 5 (class 2 v_-)')
E_M14 = 25650                              # M(v_--), K3^[4] type
PAIRS = E_K3 * (E_K3 - 1) // 2             # 276 unordered pairs of points (Euler number of Sym^2 minus diagonal)
# sheaves of M(v_--) that are not locally free: one defect on a bundle of M_10, or two defects on S_0
nonlf14 = LF10 * E_K3 * 2 + (PAIRS * 4 + E_K3 * 5)
LF14 = E_M14 - nonlf14
check('M(v_--): 13248 + 1224 = 14472 not locally free, 11178 locally free', nonlf14 == 14472 and LF14 == 11178)
E_OG10, FIB_SIGMA, FIB_OMEGA = 176904, 2, 4   # resolution of M(2v); fibres over Sym^2 M_10 minus diagonal, and over the diagonal
E_STABLE = E_OG10 - FIB_SIGMA * (E_M10 * (E_M10 - 1) // 2) - FIB_OMEGA * E_M10
check('stable sheaves of class 2v_-: 176904 - 2*52326 - 4*324 = 70956', E_STABLE == 70956)
slope_stable = E_STABLE - E_DELTA - 2 * LF14   # minus 48 stable sheaves that are not locally free, minus extensions of S_0 by M(v_--)
check('slope-stable bundles (all symplectic): 70956 - 48 - 22356 = 48552', slope_stable == 48552)

def total(weighted):
    w = WNU if weighted else W1
    parts = [
        ('slope-stable bundles', slope_stable),
        ('S_0 + S_--, both bundles', LF14),
        ('S_1 + S_2, both bundles, distinct', LF10 * (LF10 - 1) // 2),
        ('S (x) P and its self-extensions, S a bundle', LF10 * (Fr(1, 4) * (2 if weighted else 1) + 4 * Fr(1, 2))),
        ('one defect on S_0 + S', LF10 * E_K3 * 4),
        ('one defect on the unstable bundles E_{p,w}', E_DELTA * ((E_K3 - 1) * 2 * Fr(1, 2) + Fr(1, 2))),
        ('two defects on S_0 (x) P at two points', PAIRS * w['D']),
        ('two defects on S_0 (x) P at one point', E_K3 * (w['A'] + 2 * w['C'])),
    ]
    return parts, sum(v for _, v in parts)
p1, o5_one = total(False)
pr, o5_rule = total(True)
print('        %-48s %10s %10s' % ('stratum', 'weight 1', 'rule'))
for (n, a), (_, b) in zip(p1, pr):
    print('        %-48s %10s %10s' % (n, a, b))
print('        %-48s %10s %10s' % ('total', o5_one, o5_rule))
check('charge 5 odd: 129561 at weight 1, 132162 with the rule weights', o5_one == 129561 and o5_rule == 132162)

# consistency of the object list (weight 1)
orth = LF14 + LF10 * (LF10 - 1) // 2 + LF10 * E_K3 * 4 + PAIRS * 8 + E_K3 * 6
check('orthogonal sums add up to e(M(v_--)) + C(324,2) = 77976', orth == E_M14 + E_M10 * (E_M10 - 1) // 2 == 77976)
semi = (LF10 * Fr(9, 4) + PAIRS * FLAG1['D'] + E_K3 * (FLAG1['A'] + 2 * FLAG1['C'] + Fr(1, 2))
        + E_DELTA * ((E_K3 - 1) + Fr(1, 2)))
check('strictly semistable part is uniform: 324*(1/4 + 4/2) + C(48,2)*3 = 4113',
      semi == E_M10 * Fr(9, 4) + (E_DELTA * (E_DELTA - 1) // 2) * 3 == 4113)

# ---------------------------------------------------------------------------------------------
# 4. the bridge
# ---------------------------------------------------------------------------------------------
print('\n4. Bridge (solver of the shift-fit note)')
E5_RULE, E5_ONCE, E4 = 129408, 128256, 306
sf = os.path.normpath(os.path.join(HERE, '..', '..', '2026-12-17-shift-fit', 'scripts'))
sys.path.insert(0, sf)
from bridge import Model as BModel, Fit
BASE = {'e0': 0, 'e1': 0, 'e2': 0, 'e3': 0, 'o0': 0, 'o1': 0, 'o2': 0, 'o3': Fr(1, 4),
        'X0': Fr(5, 32), 'X1': 0, 'X2': Fr(15, 2), 'X3': 2400, 'e4': E4}
pred = {}
for o4 in (324, 348, 396):
    for e5 in (E5_RULE, E5_ONCE):
        data = {**BASE, 'o4': o4, 'e5': e5}
        f = Fit(BModel(Fr(6)), list(data))
        pred[(o4, e5)] = f.value('o5', data) if f.consistent(data) else None
        print('        shift 6, odd(4) = %d, even(5) = %d: odd(5) predicted %s' % (o4, e5, pred[(o4, e5)]))
check('shift 6 predicts 131019 from odd(4) = 324 and even(5) = 129408', pred[(324, E5_RULE)] == 131019)
check('shift 6 predicts 135627 from the rule values 396 and 129408; the rule count is 132162, 3465 short',
      pred[(396, E5_RULE)] == 135627 and pred[(396, E5_RULE)] - o5_rule == 3465)
check('shift 6 predicts 131403 from the weight-1 values 348 and 128256; the weight-1 count is 129561, 1842 short',
      pred[(348, E5_ONCE)] == 131403 and pred[(348, E5_ONCE)] - o5_one == 1842)
check('neither count equals any shift-6 prediction', all(v not in (o5_rule, o5_one) for v in pred.values()))
print('        with odd(5) supplied as data:')
allbad6 = True
for name, o4, e5, o5 in (('rule', 396, E5_RULE, o5_rule), ('weight 1', 348, E5_ONCE, o5_one),
                         ('odd(4) = 324, rule at charge 5', 324, E5_RULE, o5_rule),
                         ('odd(4) = 324, weight 1 at charge 5', 324, E5_ONCE, o5_one)):
    row = []
    for sh in ('6', '25/4', '13/2', '7'):
        data = {**BASE, 'o4': o4, 'e5': e5, 'o5': o5}
        f = Fit(BModel(Fr(sh)), list(data))
        ok = f.consistent(data)
        if sh in ('6', '25/4'):
            allbad6 &= not ok
        row.append('s=%s %s' % (sh, ('fits, %d free' % f.free) if ok else 'fails'))
    print('        %-36s %s' % (name, ' | '.join(row)))
check('every reading fails at shifts 6 and 25/4', allbad6)

print('\n%d checks, %d failed' % (NCHECK[0], len(FAILS)))
for f in FAILS:
    print('   FAILED: ' + f)
print('a_odd(4) = %s (rule), %s (weight 1), %s (bundle closure)' % (o4_rule, o4_one, E_M10))
print('a_odd(5) = %s (rule), %s (weight 1)' % (o5_rule, o5_one))
sys.exit(1 if FAILS else 0)
