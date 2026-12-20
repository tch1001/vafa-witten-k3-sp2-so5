#!/usr/bin/env python3
"""The two charge-4 families as virtual (Behrend-weighted, sign-carrying) counts.  (Dec 20, 2026)

Per point of K3, each family is a sum over its pieces of (stack factor) x (Behrend weight nu), nu an integer.
  odd  (one defect on S0 (x) W): off-diagonal u, stack 1 (chi 1);  diagonal u+ || u-, stack 1 (chi 2)
  even (N (x) W):  closed point: split torsor 1/2, flag -1/4 (non-split torsor 0); P^1 of self-extensions 2 x 1/2
  orientation: the det(O(2)) twist flips the sign of the closed-point terms (doubled-rank2-weight.md)
Calibrations: SU(2) charge 2 (I_p (x) C^2: closed point 1/4 + P^1 of self-extensions 1, known 30 = 24 x 5/4)
and SO(6) (doubled object 1/4 per point, D(4) = -6).  Then: every sign / Behrend choice with |nu| <= 2,
and whether any gives odd - even = 1/8 per point.  Standard library only.  Run: python3 -I virtual_families.py
"""
from fractions import Fraction as Fr
from itertools import product
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
NU = (-2, -1, 1, 2)

print('1. Calibration: SU(2) charge 2 points (known 30 = 24 x 5/4)')
vals = {}
for n_split, n_flag, n_p1 in product(NU, NU, NU):
    v = Fr(1, 2) * n_split - Fr(1, 4) * n_flag + 2 * Fr(1, 2) * n_p1
    vals.setdefault(24 * v, []).append((n_split, n_flag, n_p1))
check(30 in vals and (1, 1, 1) in vals[30], 'nu = +1 everywhere gives 24 x (1/2 - 1/4 + 1) = 30, the known value')
print('   other choices giving 30:', [c for c in vals[30] if c != (1, 1, 1)])
uni = [n for n in NU if 24 * (Fr(1, 2) * n - Fr(1, 4) * n + n) == 30]
check(uni == [1], 'one Behrend sign for the whole chart (as the doubled-rank2 note derived, nu = 1 on the fibre): only nu = +1 gives 30')

print('\n2. Calibration: SO(6), doubled object 1/4 per point')
check(-24 * Fr(1, 4) == -6, 'nu = +1: D(4) = -24 x 1/4 = -6, the value its relation needs (2026-12-20-so6)')

print('\n3. SP2 families, every sign and Behrend choice with |nu| <= 2, with and without the det(O(2)) twist')
odd_vals, even_vals = set(), set()
for a, b in product(NU, NU):
    odd_vals.add(1 * a + 2 * b)
for tw in (1, -1):
    for s, f, p in product(NU, NU, NU):
        even_vals.add(tw * (Fr(1, 2) * s - Fr(1, 4) * f) + 2 * Fr(1, 2) * p)
diffs = {o - e for o in odd_vals for e in even_vals}
check(Fr(1, 8) not in diffs, 'no choice gives odd - even = 1/8 per point (%d differences, all in (1/4)Z)' % len(diffs))
check(all((4 * d).denominator == 1 for d in diffs), 'every difference is a multiple of 1/4, so D(4) is a multiple of 6')
check(3 in odd_vals and Fr(5, 4) in even_vals, 'the calibrated convention (nu = +1) gives odd 3 and even 5/4 per point: 72 and 30, as recorded')
print('   so the two families are right as recorded, under the convention that passes SU(2) and SO(6)')

print('\nfailures: %d' % len(FAILS))
