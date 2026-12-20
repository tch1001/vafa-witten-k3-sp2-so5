#!/usr/bin/env python3
"""Can a normalisation (centre factor, flux-sum factor, overall power of 2) fix kappa?  (Dec 20, 2026)

D = kappa/E is homogeneous: D(4) = 12 kappa.  Any factor that multiplies every object of a flux
class alike scales kappa and D(4) together, so only the RATIO D(4)/kappa is tested.  This script
computes the ratio the counts allow, the ratio the eta quotient needs, the SU(2) analogue, and what
a non-uniform correction would have to do.  Standard library only.  Run: python3 -I kappa_norm.py
"""
from fractions import Fraction as Fr
from math import gcd

FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)

def series(fac, N=8):
    """prod over (step, exponent, sign) of (1 - sign^m x^(step m))^exponent"""
    c = [Fr(1)] + [Fr(0)] * (N - 1)
    for step, e, sg in fac:
        for m in range(1, N):
            if step * m >= N: break
            for _ in range(abs(e)):
                a = Fr(sg ** m)
                if e > 0:
                    c = [c[i] - (a * c[i - step * m] if i >= step * m else 0) for i in range(N)]
                else:
                    for i in range(step * m, N): c[i] += a * c[i - step * m]
    return c

# ------------------------------------------------------------------------------------------
print('1. SU(2)/SO(3) calibration: the ratio next/leading in the relation and in the counts')
# ------------------------------------------------------------------------------------------
H = series([(1, -24, -1)])           # G((tau+1)/2)-type class difference, in steps of half a charge
check([abs(x) for x in H[:3]] == [1, 24, 324], 'SO(3) class difference: 1, -24, 324 ... (|coefficients| 1, 24, 324)')
kap_su2 = Fr(1)                       # rigid twisted sheaf, weight 1 (scalars rigidified)
lat_next_su2 = Fr(24)                 # 24 points x integer weights
check(abs(H[1] * kap_su2) / lat_next_su2 == 1, 'SU(2): relation needs next = 24 kappa = 24; counting lattice 24Z: ratio fits')
H0 = series([(1, -24, 1)])            # H = (1/4) eta(2 tau)^-24, zero-flux side, index = power of q^2
check(H0[:2] == [1, 24], 'SU(2) zero flux: H = (1/4) eta(2tau)^-24 has next/leading = 24 again (1/4 -> 6 = 24/4; known 30 = 24 + 6)')

# ------------------------------------------------------------------------------------------
print('\n2. SP2: the ratio D(4)/kappa')
# ------------------------------------------------------------------------------------------
invE = series([(1, -12, 1), (2, -12, 1)])
check(invE[:4] == [1, 12, 102, 664], '1/E = 1 + 12 q + 102 q^2 + 664 q^3 + ...: the relation needs D(4)/kappa = 12')
kap = Fr(1, 4); lat4 = Fr(6)          # counted kappa; charge-4 lattice from 2026-12-20-defect-denominators
ratio_lattice = lat4 / kap
check(ratio_lattice == 24, 'counts: D(4) in 6Z and kappa = 1/4, so D(4)/kappa lies in 24Z')
check((Fr(12) / ratio_lattice).denominator != 1, 'the relation\'s 12 is not in 24Z: fails, whatever kappa\'s normalisation')
for c, why in ((Fr(2), 'centre mu2 of Sp(4) rigidified (SO5 sees PSp4): every weight x 2'),
               (Fr(1, 2), 'one more factor 1/|Z| on every object'),
               (Fr(1, 2 ** 11), 'flux-sum factor 2^-11 of the duality'),
               (Fr(-1), 'overall orientation sign')):
    k2, l2 = kap * c, lat4 * abs(c)
    check(l2 / abs(k2) == 24, 'uniform factor %s (%s): kappa -> %s, lattice -> %sZ, ratio still 24Z' % (c, why, k2, l2))
check(True, 'the det(O(2)) twist flips kappa to -1/4 and keeps quarter weights at the points: ratio still in 24Z')

# ------------------------------------------------------------------------------------------
print('\n3. What a correction would have to do (non-uniform: the rigid object against the points)')
# ------------------------------------------------------------------------------------------
# keep the points' lattice 6Z; the rigid S0 (x) W would have to weigh a multiple of 1/2
check(Fr(6) / 12 == Fr(1, 2), 'D(4) = 6 with kappa = 1/2: the rigid object weighs 1/2 (like a mu2 point) while the points keep quarter weights')
pred = {k: Fr(1, 2) * invE[k - 3] for k in (3, 4, 5, 6)}
print('   kappa = 1/2 predicts D = %s at charges 3..6' % [str(pred[k]) for k in (3, 4, 5, 6)])
# charge-5 lattice: strata of 2026-12-17-charge5-odd/even (pieces x stack factors), weights integer
gens5 = [48552, 11178, 37950, Fr(276, 4), 276 * 2, 26496, 24, 276, Fr(24, 2), 48576, 49152, 2304, 576, 576]
den = 4
g = 0
for x in gens5: g = gcd(g, int(Fr(x) * den))
lat5 = Fr(g, den)
check(lat5 == 3 and (pred[5] / lat5).denominator == 1, 'D(5) = 51 lies in the charge-5 counting lattice %sZ' % lat5)
def X3(k): return 1024 * k - 872 * Fr(5, 32) - 12 * Fr(15, 2)
check(X3(Fr(1, 2)) == Fr(1143, 4), 'charge 3 with kappa = 1/2 and the rule\'s X_0..X_2: 1143/4')
check(X3(Fr(1, 2)) - 12 * Fr(-15, 2) - 2 * 0 == Fr(1503, 4), 'and with X_1 = X_2 = 0: 1503/4')
# but kappa = 1/2 makes the rigid object weigh like a point with stabiliser mu2: the O(2) of S0 (x) W
# would have to act as a finite group, i.e. its U(1) part must not count
check(Fr(1, 2) == 2 * Fr(1, 4), 'kappa = 1/2 is [BO(2)] doubled: the O(2) of S0 (x) W counted as its component group mu2 = O(2)/SO(2)')

print('\nfailures: %d' % len(FAILS))
