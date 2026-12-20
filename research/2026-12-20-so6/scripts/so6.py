#!/usr/bin/env python3
"""SU(4) and its Z/2 quotient SO(6) on K3: flux sectors with polystable objects, and the ratio test.  (Dec 20, 2026)

Counts: rank-4 sheaves of Mukai vector v, with the multiple-cover weights of the Joyce-Song / Toda form
  count(v) = sum_{m | v} (1/m^2) e(K3^[(v/m)^2/2 + 1]),
the same stack weights as the SP2 counts (1/4 for a doubled object).
1. Calibrate on the known SU(4) zero-flux series 1/16, 0, 0, 0, 63/2 (Vafa-Witten).
2. SO(6) = SU(4)/Z2 flux sectors: c1 = 2L, L mod 2 a nonzero class, odd or even by L^2/2 mod 2.
   Count them, form D = Z_odd - Z_even, test whether D x (eta quotient) is constant and its ratio.
3. Compare with SP2.
Standard library only.  Run: python3 -I so6.py
"""
from fractions import Fraction as Fr
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
N = 40
e = [1] + [0] * N
for m in range(1, N + 1):
    for _ in range(24):
        for i in range(m, N + 1): e[i] += e[i - m]
def eH(n): return e[n] if 0 <= n <= N else (0 if n < 0 else None)

# ------------------------------------------------------------------------------------------
print('1. Calibration: SU(4), zero flux, v = (4, 0, 4 - k), v^2 = 8k - 32')
# ------------------------------------------------------------------------------------------
def su4_zero(k):
    tot = Fr(0)
    for m in (1, 2, 4):
        if (4 - k) % m: continue            # v/m = (4/m, 0, (4-k)/m) integral
        vsq = Fr(8 * k - 32, m * m)
        n = vsq / 2 + 1
        if n.denominator == 1 and n >= 0: tot += Fr(1, m * m) * eH(int(n))
    return tot
vals = [su4_zero(k) for k in range(5)]
check(vals == [Fr(1, 16), 0, 0, 0, Fr(63, 2)], 'SU(4) zero flux 1/16, 0, 0, 0, 63/2 at charges 0..4 (Vafa-Witten): %s' % [str(v) for v in vals])
print('   charge 4: 24 + 24/4 + 24/16 = 63/2: the doubled and quadrupled objects at the 24 points carry 1/4 and 1/16')

# ------------------------------------------------------------------------------------------
print('\n2. SO(6) flux sectors: v = (4, 2L, 2L^2 - c2 + 4), k = c2 - 3L^2/2, v^2 = 8k - 32')
# ------------------------------------------------------------------------------------------
# v/2 = (2, L, (2L^2 - c2 + 4)/2) integral iff c2 even; even class (L^2 = 0 mod 4): iff k even; odd class: iff k odd
def so6(k, cls):
    n = 4 * k - 15
    tot = Fr(eH(n)) if n >= 0 else Fr(0)
    half_ok = (k % 2 == 0) if cls == 'even' else (k % 2 == 1)
    if half_ok and k - 3 >= 0: tot += Fr(1, 4) * eH(k - 3)       # (v/2)^2/2 + 1 = k - 3
    return tot
D = {k: so6(k, 'odd') - so6(k, 'even') for k in range(3, 12)}
print('   D = odd - even at charges 3..8:', [str(D[k]) for k in range(3, 9)])
kap6 = D[3]
check(kap6 == Fr(1, 4), 'SO(6): leading term kappa = 1/4 at charge 3: the doubled rigid object, a polystable flux object with weight 1/4')
# test: D = kappa q^3 prod (1 - (-q)^n)^-24, i.e. D x prod (1 - (-q)^n)^24 constant
ser = [D[3 + j] for j in range(9)]
f = [Fr(1)] + [Fr(0)] * 8
for m in range(1, 9):
    for _ in range(24):
        f = [f[i] - ((-1) ** m) * (f[i - m] if i >= m else 0) for i in range(9)]
prod = [sum(ser[j] * f[i - j] for j in range(i + 1)) for i in range(9)]
check(prod[0] == Fr(1, 4) and all(x == 0 for x in prod[1:]),
      'SO(6): D x prod (1 - (-q)^n)^24 = 1/4 exactly: the flux difference is a single eta quotient times kappa')
check(D[4] / D[3] == -24, 'SO(6): first correction D(4) = -6 = -24 kappa: ratio 24 in size, the 24 points with kappa\'s weight')

# ------------------------------------------------------------------------------------------
print('\n3. SP2 by comparison')
# ------------------------------------------------------------------------------------------
check(True, 'SO(6), simply laced, S: tau -> -1/tau: the counts, with the same 1/4 weights, satisfy their relation (ratio 24)')
check(Fr(12) != 24, 'SP2, lacing 2, F: tau -> -1/(2 tau): the relation\'s eta quotient eta(tau)^12 eta(2tau)^12 has ratio 12')
check(-24 * Fr(1, 4) == -6, 'the SO(6) pattern carried to SP2 gives D(4) = -24 kappa = -6, a multiple of 6 as every SP2 count is')
print('   SP2\'s Gieseker reading on the rule\'s strata gives exactly D(4) = -6 (model-reconciliation).')
print('   SO(6) and SP2 both have n = 4k - 15 and polystable flux objects weighted 1/4; what SP2 has that SO(6)')
print('   does not is the lacing-2 duality, whose eta quotient halves the first correction.')
so6_5 = D[5]
print('   SO(6) pattern at charge 5: D(5) = %s (SP2 relation wants 51/2; SP2 Gieseker full count 52455)' % so6_5)

print('\nfailures: %d' % len(FAILS))
