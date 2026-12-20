#!/usr/bin/env python3
"""Can any reweighting of the point defects give odd minus even = 3 at charge 4?  (Dec 20, 2026)

Every stratum of the rule's charge-4 list (both SO5 flux classes) contributes
  (number of pieces) x (stack factor) x (Behrend weight),
with the Behrend weight an integer and the stack factor fixed by the stabiliser.  So the set of
values odd - even can take, over ALL integer weights, is a lattice m*Z.  This script computes m,
checks every charge-4 value the repo has found, and calibrates the argument on SU(2).
Standard library only.  Run: python3 -I denominators.py
"""
from fractions import Fraction as Fr
from math import gcd
from functools import reduce

FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)

def lattice(gens):
    """generator m of the subgroup of Q spanned by the fractions in gens"""
    den = reduce(lambda a, b: a * b // gcd(a, b), [g.denominator for g in gens], 1)
    num = reduce(gcd, [abs(int(g * den)) for g in gens if g != 0], 0)
    return Fr(num, den)

def in_lattice(x, m): return (Fr(x) / m).denominator == 1

# ------------------------------------------------------------------------------------------
print('1. Stack factors from finite groups (orbifold Euler number of a point = 1/|stabiliser|,')
print('   or the q -> 1 limit of the class of BG for a non-finite G)')
# ------------------------------------------------------------------------------------------
# O(2) over F_q: split torsor 2(q-1) elements, non-split 2(q+1); [BO(2)] = sum 1/|O| = q/(q^2-1)
for q in (3, 5, 7, 11):
    check(Fr(1, 2 * (q - 1)) + Fr(1, 2 * (q + 1)) == Fr(q, q * q - 1), 'q = %d: 1/|O_split| + 1/|O_nonsplit| = q/(q^2-1)' % q)
# closed point of X (x) W (doubled-rank2-weight.md, local_weights.py): split torsor 1/2, non-split 0, flag -1/2 x 1/2
closed = Fr(1, 2) + 0 - Fr(1, 2) * Fr(1, 2)
check(closed == Fr(1, 4), 'closed point of X (x) W: 1/2 + 0 - 1/4 = 1/4 (kappa, and the 1/4 inside b = 5/4)')
print('   stabilisers met at charge 4: trivial or mu2 (factor 1 or 1/2), mu2 x mu2 (1/4), O(2) pieces (1/2, 1/4)')

# ------------------------------------------------------------------------------------------
print('\n2. The charge-4 strata, as (pieces, stack factor) per integer Behrend weight')
# ------------------------------------------------------------------------------------------
# odd: 276 orthogonal sums S0 _|_ A1; one defect on S0 (x) W at each of 24 points, classes:
#      off-diagonal u (limit 1), diagonal u+ || u- (limit 2)  [charge5_odd.py, mode O]
# even: 276 orthogonal sums N _|_ N'; N (x) W over the K3 of N (24): closed point split 1/2,
#      flag -1/4, P^1 of self-extensions 2 x 1/2  [doubled-rank2-weight.md]
ODD = [('S0 _|_ A1 (orthogonal sums)', 276, Fr(1)),
       ('defect on S0 (x) W, off-diagonal u', 24, Fr(1)),
       ('defect on S0 (x) W, diagonal u+ || u-', 24, Fr(2))]
EVEN = [('N _|_ N\' (orthogonal sums)', 276, Fr(1)),
        ('N (x) W, closed point, split torsor', 24, Fr(1, 2)),
        ('N (x) W, closed point, flag term', 24, Fr(-1, 4)),
        ('N (x) W, P^1 of self-extensions', 24, Fr(1))]
for side, S in (('odd', ODD), ('even', EVEN)):
    for name, n, f in S:
        print('   %-4s %-42s %4d x %-5s = %s per unit weight' % (side, name, n, f, n * f))

# A. orthogonal sums carry the same weight in both classes (smooth points, same mu2 x mu2 stabiliser)
gens_A = [n * f for _, n, f in ODD[1:]] + [n * f for _, n, f in EVEN[1:]]
mA = lattice(gens_A)
# B. let them differ too, with the mu2 x mu2 factor 1/4 made explicit
gens_B = gens_A + [Fr(276, 4)]
mB = lattice(gens_B)
print('   A (orthogonal sums cancel): odd - even ranges over %s * Z' % mA)
print('   B (orthogonal sums weighted separately, factor 1/4): %s * Z' % mB)
check(mA == 6, 'A: every reweighting of the point strata gives a multiple of 6')
check(not in_lattice(3, mA), 'A: duality\'s 3 (= 12 kappa, kappa = 1/4) is NOT reachable')
check(in_lattice(3, mB), 'B: 3 is reachable only if the 276 orthogonal sums get different weights in the two classes')

# what would be needed at the 24 points to reach 3 with the orthogonal sums cancelling
need = Fr(3, 24)
check(need == Fr(1, 8), 'with the sums cancelling, 3 needs 1/8 per point: a stack factor with denominator 8')

# ------------------------------------------------------------------------------------------
print('\n3. Every charge-4 odd-minus-even value the repo has computed')
# ------------------------------------------------------------------------------------------
FOUND = {'rule, weight 1 (charge4-overcount)': 42, 'rule, weight 2 at rank-one defects': 90,
         'slope stability': 18, 'Gieseker, rule strata': -6, 'Gieseker, full count': -282,
         'local model': 0, 'local model, det twists': 12, 'local model, det twists (other sign)': -12,
         'Bu objects': 30, 'Bu objects (other sign)': -30, 'self-dual complexes, Behrend signs': -18}
for k, v in FOUND.items():
    check(v % 6 == 0, '%-42s %5d = 6 x %d' % (k, v, v // 6))
print('   duality wants 3; every computed value is a multiple of 6, as the lattice says')

# ------------------------------------------------------------------------------------------
print('\n4. Calibration: the same lattice argument on SU(2) on K3, where the answers are known')
# ------------------------------------------------------------------------------------------
def eK3(N):
    c = [1] + [0] * N
    for m in range(1, N + 1):
        for _ in range(24):
            for i in range(m, N + 1): c[i] += c[i - m]
    return c
E = eK3(6)
# charge 2: e(K3^[1]) stable sheaves (weight 1) + 24 points with 2[I_p] stack factor 1/4
m2 = lattice([Fr(E[1]), Fr(24, 4)])
check(m2 == 6 and in_lattice(30, m2), 'SU(2) charge 2: lattice %s Z contains the known 30' % m2)
check(not in_lattice(30, Fr(E[1])), 'SU(2) charge 2: without the stack factor 1/4 the lattice 24 Z misses 30 (so factors matter)')
# charge 4: e(K3^[5]) + (1/4) e(K3^[2]) strictly semistable part
m4 = lattice([Fr(E[5]), Fr(E[2], 4)])
check(m4 == 81 and in_lattice(176337, m4), 'SU(2) charge 4: lattice %s Z contains the known 176337 = 81 x 2177' % m4)
check(not in_lattice(176337, Fr(E[5])), 'SU(2) charge 4: the stable part alone (176256 Z) misses it')
# SO(3), one point on the rigid twisted S0: 276 + 48 = 324
check(in_lattice(324, lattice([Fr(276), Fr(48)])), 'SO(3) charge 2 odd: 276 + 48 = 324 in its lattice')

print('\nfailures: %d' % len(FAILS))
