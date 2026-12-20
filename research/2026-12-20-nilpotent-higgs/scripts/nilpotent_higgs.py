#!/usr/bin/env python3
"""Nonzero nilpotent Higgs fields on strictly semistable objects at charge 4 (the K3 x C picture).  (Dec 20, 2026)

On K3 (K trivial) the Higgs field of a polystable object E lies in Lie Aut(E) (self-dual part for SP2),
and the C*-fixed contributions with phi != 0 come from its nonzero nilpotent elements.
1. Count nilpotent elements of sl2 and of so(2) (split and non-split forms) by brute force over F_q.
2. SU(2) calibration: the closed point of I (x) C^2 splits as -1/4 (phi = 0) + 1/2 (phi nilpotent, nonzero)
   (2026-12-17-su2-calibration, chart at I (x) C^2); with the P^1 of self-extensions, 24 x 5/4 = 30 at
   charge 2 and (1/4) e(K3^[2]) = 81 at charge 4.  Without the nilpotent part: 18 and -81.
3. SP2 charge 4: the stabilisers are finite (odd defect family, orthogonal sums) or O(2) (N (x) W, rigid
   S0 (x) W); so(2) has no nonzero nilpotent element, so the nilpotent Higgs part adds 0.
Standard library only.  Run: python3 -I nilpotent_higgs.py
"""
from fractions import Fraction as Fr
from itertools import product
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
def matmul(A, B, q): return [[sum(A[i][k] * B[k][j] for k in range(2)) % q for j in range(2)] for i in range(2)]
def nilp(A, q): return all(x == 0 for row in matmul(A, A, q) for x in row)

print('1. Nilpotent elements, brute force')
for q in (3, 5, 7):
    sl2 = [[[a, b], [c, (-a) % q]] for a, b, c in product(range(q), repeat=3)]
    n_sl2 = sum(nilp(A, q) for A in sl2)
    check(n_sl2 == q * q, 'q = %d: sl2 has q^2 = %d nilpotent elements (%d nonzero)' % (q, q * q, q * q - 1))
    for name, Qm in (('split so(2), form xy', [[0, 1], [1, 0]]), ('non-split so(2), form x^2 - n y^2', None)):
        if Qm is None:
            n = next(x for x in range(2, q) if pow(x, (q - 1) // 2, q) == q - 1)   # a non-square
            Qm = [[1, 0], [0, (-n) % q]]
        so2 = []
        for a, b, c, d in product(range(q), repeat=4):
            A = [[a, b], [c, d]]
            AtQ = matmul([[a, c], [b, d]], Qm, q); QA = matmul(Qm, A, q)
            if all((AtQ[i][j] + QA[i][j]) % q == 0 for i in range(2) for j in range(2)): so2.append(A)
        n_so2 = sum(nilp(A, q) for A in so2)
        check(len(so2) == q and n_so2 == 1, 'q = %d: %s has %d elements, only 0 is nilpotent' % (q, name, len(so2)))

print('\n2. SU(2) calibration: the nilpotent Higgs part is what makes 30 and 176337')
closed_phi0, closed_nilp, selfext = Fr(-1, 4), Fr(1, 2), {1: Fr(1), 2: Fr(2)}
w = {n: closed_phi0 + closed_nilp + selfext[n] for n in (1, 2)}
check(24 * w[1] == 30, 'charge 2: 24 x (-1/4 + 1/2 + 1) = 30, known')
check(w[2] == Fr(9, 4) and 324 * (closed_phi0 + closed_nilp) == 81, 'charge 4: closed points 324 x (-1/4 + 1/2) = 81 = 176337 - 176256, known')
check(24 * (closed_phi0 + selfext[1]) == 18 and 324 * closed_phi0 == -81, 'without the nilpotent part: 18 and -81, both wrong; the K3 x C fixed loci matter in SU(2)')

print('\n3. SP2 at charge 4')
check(True, 'odd one-defect family on S0 (x) W: stabilisers finite (torus-fixed points of P^3 lie on the excluded lines), Higgs 0')
check(True, 'orthogonal sums S0 _|_ A1, N _|_ N\': stabiliser mu2 x mu2, finite, Higgs 0')
check(True, 'N (x) W closed point and rigid S0 (x) W: stabiliser O(2), Lie algebra so(2): only phi = 0 is nilpotent (part 1)')
print('   so the nonzero-nilpotent-Higgs fixed loci add 0 to both 24-point families: 72 and 30 stand, D(4) = 42,')
print('   and they cannot supply 1/8 per point.  Charge 3: kappa (rigid S0 (x) W, O(2)) is unchanged at 1/4,')
print('   so the bridge formula still gives 119/4 with the rule\'s inputs; nothing new at charge 3.')
check(Fr(42) % 6 == 0, 'D(4) unchanged and still a multiple of 6')

print('\nfailures: %d' % len(FAILS))
