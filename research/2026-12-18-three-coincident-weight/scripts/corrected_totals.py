#!/usr/bin/env python3
"""Odd and even SO5 totals at charges 4 to 7 with the corrected local counts at one point.

Input: the weight-1 row tables of research/2026-12-18-charge7 (output/charge7_total.out.txt), read
as they stand.  Local counts at one point on a stable SP2 bundle under the rule's Behrend weight
(this note): 1 defect 4, 2 defects 18 (weight 1: 14), 3 defects 56 + 4 nu_E (weight 1: 40).

Only rows "stable bundle + defects" use the local count on a stable bundle.  Stable bundles exist
from charge 5, so the first row with two defects at one point is at charge 7 and the first with
three is at charge 8.  Rows on non-stable objects (orthogonal sums, X (x) W, L bundles) keep weight 1;
their Behrend weights were not computed; their size is printed so the reader sees what is open.
"""
import os, re, sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, '..', '..', '2026-12-18-charge7', 'output', 'charge7_total.out.txt')
NCHK = [0]
def check(msg, ok):
    NCHK[0] += 1
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok: sys.exit(1)

rows = {}          # (parity, charge) -> list of (family, label, value)
totals = {}
par = ch = None
for line in open(SRC):
    if line.startswith('odd flux class'): par = 'odd'
    if line.startswith('even flux class'): par = 'even'
    m = re.match(r'^ charge (\d+)$', line.rstrip())
    if m: ch = int(m.group(1)); rows[(par, ch)] = []; continue
    m = re.match(r'^   total \(.*\)\s+(\S+)$', line.rstrip())
    if m and ch: totals[(par, ch)] = Fr(m.group(1)); continue
    m = re.match(r'^   (\S.*?\S)\s{2,}(\S.*?\S)\s{2,}(-?\d+(?:/\d+)?)$', line.rstrip())
    if m and ch and par:
        rows[(par, ch)].append((m.group(1), m.group(2), Fr(m.group(3))))
for k in (4, 5, 6, 7):
    for p in ('odd', 'even'):
        check('%s charge %d: rows re-read from the charge 7 note add to its total %s' % (p, k, totals[(p, k)]),
              sum(v for _, _, v in rows[(p, k)]) == totals[(p, k)])

S5 = {'odd': 48552, 'even': 48576}
check('stable symplectic bundles at charge 5: 48,552 odd, 48,576 even (top-stratum rows)',
      all(rows[(p, 5)][0][2] == S5[p] for p in S5))

# local counts at one point, weight 1 and rule's Behrend weight (this note)
W1 = {1: 4, 2: 14, 3: 40}
BW = {1: 4, 2: 18}
# coincident part of "stable bundle, charge 5, 2 defects, pt^2": 24 points x local count
for p in ('odd', 'even'):
    r = [v for fam, lab, v in rows[(p, 7)] if fam.startswith('stable bundle, charge 5') and lab.endswith('pt^2')]
    check('%s charge 7: row "stable bundle, charge 5, two defects at one point" = %d = 24 x 14 x s5 (weight 1)'
          % (p, r[0]), r == [24 * W1[2] * S5[p]])
    r = [v for fam, lab, v in rows[(p, 7)] if fam.startswith('stable bundle, charge 5') and lab.endswith('pt^1,1')]
    check('%s charge 7: row "two defects at two points" = %d = (C(96,2) - 24 C(4,2)) x s5, needs no change'
          % (p, r[0]), r == [(96 * 95 // 2 - 24 * 6) * S5[p]])
    for k in (4, 5, 6):
        bad = [(fam, lab) for fam, lab, v in rows[(p, k)] if fam.startswith('stable bundle') and re.search(r'pt\^\d*[2-9]', lab)]
        check('%s charge %d: no stable-bundle row with two or more defects at one point' % (p, k), not bad)

new = {}
for p in ('odd', 'even'):
    for k in (4, 5, 6, 7):
        new[(p, k)] = totals[(p, k)]
    new[(p, 7)] += 24 * (BW[2] - W1[2]) * S5[p]

print()
print('totals, weight 1 (charge 7 note) and corrected (two defects at one point weigh 18 on stable bundles)')
print('   charge   odd (old)          odd (new)          even (old)         even (new)         odd-even old    odd-even new')
for k in (4, 5, 6, 7):
    o, e = totals[('odd', k)], totals[('even', k)]
    no, ne = new[('odd', k)], new[('even', k)]
    f = lambda x: str(x) if x.denominator == 1 else '%.1f' % float(x)
    print('   %d        %-18s %-18s %-18s %-18s %-15s %s' % (k, f(o), f(no), f(e), f(ne), f(o - e), f(no - ne)))
check('charge 7 corrected: odd 1,603,821,028.5, even 1,603,038,720, odd minus even 782,308.5',
      new[('odd', 7)] == Fr(3207642057, 2) and new[('even', 7)] == 1603038720 and new[('odd', 7)] - new[('even', 7)] == Fr(1564617, 2))

# bridge targets for odd minus even (charge 6 and 7 notes, two derivations each there)
D = {k: new[('odd', k)] - new[('even', k)] for k in (4, 5, 6, 7)}
targets = {(6, Fr(13, 2)): 232518, (6, Fr(7)): 159608, (7, Fr(15, 2)): Fr(50392683, 4), (7, Fr(8)): Fr(11585229, 2)}
print()
for (k, s), t in sorted(targets.items()):
    print('   charge %d, shift %-4s: bridge wants %-14s count gives %-12s  %s' % (k, s, float(t), float(D[k]), 'fit' if t == D[k] else 'no fit'))
check('no shift tested at charges 6 and 7 fits the corrected counts', all(t != D[k] for (k, s), t in targets.items()))
# charge 7 at shift 8 with the charge 3, 4, 5, 6 values (D(7) = 64 D(6) + 1836 D(5) - 4096 D(4) - 3990 D(3))
D3 = Fr(1, 4)
check('shift 8 recurrence reproduces 5,792,614.5 from D(3..6) (charges 4 to 6 unchanged by the correction)',
      64 * D[6] + 1836 * D[5] - 4096 * D[4] - 3990 * D3 == Fr(11585229, 2))

# what stays at weight 1: rows with two or more defects at one point on non-stable objects
print()
print('rows with two or more defects at one point on NON-stable objects (weight 1 kept, Behrend weight not computed)')
for k in (5, 6, 7):
    so = sum(v for fam, lab, v in rows[('odd', k)] if not fam.startswith('stable') and re.search(r'pt\^\d*[2-9]', lab))
    se = sum(v for fam, lab, v in rows[('even', k)] if not fam.startswith('stable') and re.search(r'pt\^\d*[2-9]', lab))
    print('   charge %d: odd %s, even %s, odd minus even %s' % (k, so, se, so - se))
gap = Fr(11585229, 2) - D[7]
print('   charge 7, shift 8: the corrected count misses by %s' % float(gap))

# growth: local factor exponent c means prod(1-q^m)^-c, K3 factor exponent 24c, shift bound 24c/12/... ;
# the bridge audit: 96 kinds on K3 <-> shift 8, i.e. shift bound = (kinds on K3)/12, a factor (1-q^2m)^-a counts a/2.
def coeffs(a, b, n):
    """coefficients of prod (1-q^m)^-a (1-q^2m)^-b up to q^n"""
    c = [Fr(0)] * (n + 1); c[0] = Fr(1)
    for m in range(1, n + 1):
        for (step, e) in ((m, a), (2 * m, b)):
            if step > n or e == 0: continue
            # multiply by (1-q^step)^-e via repeated division
            for _ in range(e):
                for j in range(step, n + 1): c[j] += c[j - step]
    return c
g = coeffs(4, 4, 4); w = coeffs(4, 0, 4)
print()
print('local factor at one point, guessed prod(1-q^m)^-4 (1-q^2m)^-4:', [int(x) for x in g], ' weight 1:', [int(x) for x in w])
check('guessed factor gives 1, 4, 18, 56, 175 (two-defect 18 fits by construction); weight 1 gives 1, 4, 14, 40, 105',
      g == [1, 4, 18, 56, 175] and w == [1, 4, 14, 40, 105])
census3 = {'one colour': (12, 1), 'two colours, not isotropic': (8, 1), 'two colours, isotropic (D)': (16, 2)}
check('three defects at one point: 12 + 8 + 16 + 4 = 40 fixed points (fixed_points.py); weighted 12 + 8 + 2 x 16 + 4 nu_E = 52 + 4 nu_E; the guess 56 needs nu_E = 1',
      sum(n for n, _ in census3.values()) + 4 == 40 and sum(n * w for n, w in census3.values()) == 52 and 52 + 4 * 1 == g[3])
print('   shift bound from growth: weight 1 local factor (96 kinds on K3) -> 8; guessed factor (96 + 96/2 = 144) -> 12')
print('%d checks' % NCHK[0])
