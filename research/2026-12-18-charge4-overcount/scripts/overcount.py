#!/usr/bin/env python3
"""Where the SP2 rule's odd-minus-even difference D(k) sits, against duality, charges 3 to 6.

Input: the stratum-by-stratum output of research/2026-12-18-charge6/scripts/charge6_total.py
(the repo's rule, every weight 1), passed as the first argument.  Nothing in the rule is
recomputed here; the rows are only regrouped.

Strata are split into
  O2  : polystable type is one rank 2 piece taken twice (X (x) W, its self-extensions and
        the L(i,1) bundles), i.e. the objects whose polystable point has stabiliser O(2);
  rest: everything else (slope-stable bundles, orthogonal sums of different pieces, and
        their point defects), whose stabilisers are finite.
Duality: D = kappa / E, 1/E = q^(-3/2) prod (1-q^n)^-12 (1-q^2n)^-12, kappa = 1/4.
Standard library only.
"""
from fractions import Fraction as Fr
import re, sys

N = 8
def mul(a, b):
    c = [Fr(0)] * N
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < N: c[i + j] += x * y
    return c
def inv(a):
    r = [Fr(0)] * N; r[0] = 1 / a[0]
    for n in range(1, N): r[n] = -sum(a[k] * r[n - k] for k in range(1, n + 1)) / a[0]
    return r
def eul(step, e):
    r = [Fr(1)] + [Fr(0)] * (N - 1)
    for m in range(1, N):
        if step * m >= N: break
        f = [Fr(0)] * N; f[0] = Fr(1); f[step * m] = Fr(-1)
        for _ in range(abs(e)): r = mul(r, f if e > 0 else inv(f))
    return r
KAPPA = Fr(1, 4)
invE = mul(eul(1, -12), eul(2, -12))
DUAL = {k: KAPPA * invE[k - 3] for k in range(3, 3 + N)}

fails = []
def check(msg, ok):
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok: fails.append(msg)

check('duality D(3..6) = 1/4, 3, 51/2, 166', [DUAL[k] for k in (3, 4, 5, 6)] == [Fr(1, 4), 3, Fr(51, 2), 166])

# ---- parse the rule's rows
rows = {}            # (parity, k) -> list of (family, label, value)
par = k = None
for line in open(sys.argv[1]):
    m = re.match(r'(odd|even) flux class', line)
    if m: par = m.group(1); continue
    m = re.match(r' charge (\d)$', line.rstrip())
    if m: k = int(m.group(1)); rows[(par, k)] = []; continue
    m = re.match(r'   (.+?)\s{2,}(\S.*?)\s{2,}(-?\d+(?:/\d+)?)\s*$', line)
    if m and par and k and m.group(1).strip() != 'total':
        rows[(par, k)].append((m.group(1).strip(), m.group(2).strip(), Fr(m.group(3))))
    m = re.match(r'   total\s+(-?\d+)', line)
    if m: rows[(par, k)].append(('TOTAL', '', Fr(m.group(1))))

def is_o2(fam):
    return fam.startswith('X (x) W') or fam.startswith('self-extensions') or fam.startswith('L(i,1)')
def npts(lab):
    return sum(int(a) for a in lab.split('pt^')[1].split(',')) if 'pt^' in lab else 0

split = {}
for (p, kk), rr in rows.items():
    tot = [v for f, _, v in rr if f == 'TOTAL'][0]
    o2 = sum(v for f, _, v in rr if f != 'TOTAL' and is_o2(f))
    rest = sum(v for f, _, v in rr if f != 'TOTAL' and not is_o2(f))
    assert o2 + rest == tot
    split[(p, kk)] = (o2, rest, tot)

# the rule at charge 3: odd = S0 (x) W only (kappa), even 0 (shift note)
split[('odd', 3)] = (KAPPA, Fr(0), KAPPA); split[('even', 3)] = (Fr(0), Fr(0), Fr(0))
print('\n k   rule D   duality D   rule D on O(2) strata   rule D elsewhere   O(2) strata must give')
need = {}
for kk in (3, 4, 5, 6):
    o = split[('odd', kk)]; e = split[('even', kk)]
    D, Do2, Dr = o[2] - e[2], o[0] - e[0], o[1] - e[1]
    need[kk] = DUAL[kk] - Dr
    print(' %d %9s %10s %23s %18s %20s' % (kk, D, DUAL[kk], Do2, Dr, need[kk]))
check('rule D(4), D(5), D(6) = 42, 1305, 55776',
      [split[('odd', kk)][2] - split[('even', kk)][2] for kk in (4, 5, 6)] == [42, 1305, 55776])
check('charge 4: everything outside the O(2) strata cancels between odd and even',
      split[('odd', 4)][1] == split[('even', 4)][1])

print('\nratios that do not depend on kappa (the weight of the rigid S0 (x) W at charge 3):')
for kk in (4, 5, 6):
    rr = (split[('odd', kk)][2] - split[('even', kk)][2]) / KAPPA
    print('   D(%d)/D(3): rule %s, duality %s' % (kk, rr, DUAL[kk] / KAPPA))
check('D(4)/D(3) is 168 for the rule and 12 for duality', (Fr(42) / KAPPA, DUAL[4] / KAPPA) == (168, 12))

print('\nO(2) strata by type, per object (value / (Euler number of X-moduli x configurations)):')
for (p, kk) in sorted(rows):
    for f, lab, v in rows[(p, kk)]:
        if f != 'TOTAL' and is_o2(f): print('   %-4s %d  %-36s %-22s %10s' % (p, kk, f, lab, v))

# ---- charge 4 in detail: odd = 24 points x a, even = 24 X's x b
a_rule = Fr(72, 24); b_rule = Fr(6 + 24, 24)
check('charge 4: odd = 24 x 3 (one defect on S0 (x) W, per point of K3); even = 24 x 5/4 (per X in a K3-type M)',
      (a_rule, b_rule) == (3, Fr(5, 4)))
print('   duality needs 24 a - 24 b = 3: keeping b, a = %s; keeping a, b = %s' % ((3 + 24 * b_rule) / 24, (24 * a_rule - 3) / 24))
# natural Euler numbers of the one-defect space Sym^2-type quotient [(P^1 x P^1) x B mu2 / Z2]
cands = {'naive stack (1/|G|)': Fr(1), 'coarse Sym^2 P^1 (= the rule)': Fr(3),
         'orbifold (Z2 stringy, mu2 naive)': Fr(5, 2), 'orbifold (Z2 stringy, mu2 trivial)': Fr(5),
         'orbifold (mu2 x Z2 stringy)': Fr(10)}
target_a = (3 + 24 * b_rule) / 24
for name, val in cands.items(): print('   one-defect value %-36s %5s  -> D(4) = %s' % (name, val, 24 * val - 30))
check('none of these natural Euler numbers gives the needed one-defect value 11/8', target_a not in cands.values())

# ---- the flag coefficients are forced by finiteness
# [stack of S (x) W, W 2-dim orthogonal] = L/(L^2-1) (repo), flag term [B GL1] = 1/(L-1) times L.
# count = lim_{L->1} [L^2/(L^2-1) + c1 * L/(L-1)]; the pole cancels only for c1 = -1/2.
# numerator at L = 1: 1 + 2 c1
check('the F1 coefficient -1/2 is forced: the pole of L^2/(L^2-1) + c L/(L-1) at L = 1 cancels only for c = -1/2',
      Fr(1) + 2 * Fr(-1, 2) == 0)

# ---- how many separate O(2) weights would a fit have to choose?
types = {(f.split(',')[0], lab.split(' + ')[-1] if 'pt^' in lab else 'none') for (p, kk), rr in rows.items()
         for f, lab, v in rr if f != 'TOTAL' and is_o2(f)}
print('\nO(2) stratum types (family, defect pattern) at charges 4 to 6: %d, against 3 equations D(4), D(5), D(6)' % len(types))
check('a fit that reweights O(2) types one by one is underdetermined', len(types) > 3)

print('\n%d failures' % len(fails))
sys.exit(1 if fails else 0)
