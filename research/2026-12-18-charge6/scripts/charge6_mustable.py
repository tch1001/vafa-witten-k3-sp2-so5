#!/usr/bin/env python3
"""Slope-stable symplectic SO5 bundles at charge 6, both flux classes.

Method (see the note): the duality F -> F^dual (x) L acts on the moduli space of a rank 4
class as the reflection in a class of square -v^2.  Its Lefschetz number is L(n), and it
localises on the Uhlenbeck space:

    L(n) = e(U^fix) + sum over boundary strata T of e(T) * sigma(T),
    e(moduli) = e(U) + sum over boundary strata T of e(T) * e(fibre over T),

U = slope-stable locally free sheaves, U^fix = self-dual ones = symplectic or orthogonal.
The boundary sums come from strata.py (machine list of strata, Kac polynomials).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from strata import World, strata, sums, HILB, LEF, LF2

fails = 0
def check(msg, ok):
    global fails
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok: fails += 1

def run(parity, k, e4, title):
    w = World(parity, e4)
    target = (2, k - 3 if parity == 'odd' else k - 4)
    n = w.half(target)
    print('\n%s: %s flux class, charge %d, class %s, n = %d' % (title, parity, k, target, n))
    se, ss, rows = sums(w, target, verbose=True, skip_top=True)
    return n, se, ss

NO_ORTH = 2 ** 19 - 2 ** 9   # pairs {beta, alpha+beta} of odd SO(3) classes, each a rigid (x) rigid bundle

# --- charge 4
n, se, ss = run('odd', 4, {}, 'A')
check('odd charge 4 (primitive): no slope-stable bundle; e-sum = e(K3) = 24 and sigma-sum = L(1) = 24',
      (se, ss) == (HILB[1], LEF[1]))
n, se, ss = run('even', 4, {}, 'B')
check('even charge 4 (class 2 w_0, not primitive): e-sum = 24, sigma-sum = 24', (se, ss) == (HILB[1], LEF[1]))

# --- charge 5
n, se, ss = run('even', 5, {}, 'C')
eU = HILB[n] - se
print('   e(U) = e(K3^[5]) - e-sum = %d;  L(5) - sigma-sum = %d' % (eU, LEF[n] - ss))
check('even charge 5 (primitive): slope-stable bundles 48,576 (earlier note) from the e-sum', eU == 48576)
check('even charge 5: Lefschetz count gives the same 48,576 (all are symplectic at charge 5)', LEF[n] - ss == 48576)
E5_even = eU

n, se, ss = run('odd', 5, {}, 'D')
eU = HILB[n] - se
print('   e(U) = e(K3^[5]) - e-sum = %d;  L(5) - sigma-sum = %d' % (eU, LEF[n] - ss))
check('odd charge 5 (class 2 v_1, NOT primitive): e-sum reproduces the earlier 48,552 slope-stable bundles',
      eU == 48552)
check('odd charge 5 (not primitive): Lefschetz count also gives 48,552', LEF[n] - ss == 48552)
E5_odd = eU

# --- charge 6
res = {}
for parity, e5 in (('odd', E5_odd), ('even', E5_even)):
    n, se, ss = run(parity, 6, {(2 if parity == 'odd' else 1): e5}, 'E' if parity == 'odd' else 'F')
    eU = HILB[n] - se
    fix = LEF[n] - ss
    sp = fix - NO_ORTH
    res[parity] = (eU, fix, sp)
    print('   n = %d, e(K3^[9]) = %d, L(9) = %d' % (n, HILB[n], LEF[n]))
    print('   boundary e-sum = %d, boundary sigma-sum = %d' % (se, ss))
    print('   slope-stable locally free sheaves e(U)      = %d' % eU)
    print('   self-dual ones e(U^fix) = L(9) - sigma-sum  = %d' % fix)
    print('   orthogonal ones (rigid (x) rigid)            = %d' % NO_ORTH)
    print('   slope-stable SYMPLECTIC bundles, charge 6   = %d' % sp)

check('orthogonal count: 2^19 - 2^9 = 523,776', NO_ORTH == 523776)
print('\nodd minus even, slope-stable symplectic bundles at charge 6: %d' % (res['odd'][2] - res['even'][2]))
print('\n%d failed' % fails)
sys.exit(1 if fails else 0)
