#!/usr/bin/env python3
"""The SP2 side as a sigma-twisted trace (fixed-point / Lefschetz count on rank-N moduli).  (Dec 20, 2026)

Method M: the count at Mukai vector v is the Lefschetz number of sigma (E -> E^dual) on the Gieseker
moduli space M_v, i.e. chi of its fixed locus; M_v empty if v^2 < -2.  Calibrate on SU(2) and SO(3)
first (there sigma is inner: E = E^dual for rank 2 with trivial determinant, so the trace is chi(M_v)).
Standard library only.  Run: python3 -I twisted_trace.py
"""
from fractions import Fraction as Fr
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
N = 30
def eK3():
    c = [1] + [0] * N
    for m in range(1, N + 1):
        for _ in range(24):
            for i in range(m, N + 1): c[i] += c[i - m]
    return c
E = eK3()
def chiM(n): return E[n] if n >= 0 else 0      # M_v deforms to K3^[n], n = v^2/2 + 1

print('1. Calibration on SO(3) (odd flux, twisted rank-2 sheaves: all stable)')
known_so3 = [1, 324, 25650, 1073720]            # charges 3/2, 5/2, 7/2, 9/2 (so3_calibration.py)
check([chiM(2 * j) for j in range(4)] == known_so3, 'M gives 1, 324, 25650, 1073720 = the known SO(3) odd-flux counts')

print('\n2. Calibration on SU(2), zero flux (Tanaka-Thomas: 1/4, 0, 30, 3200, 176337 at charges 0..4)')
known_su2 = [Fr(1, 4), 0, 30, 3200, 176337]
M_su2 = [chiM(2 * k - 3) for k in range(5)]      # v = (2, 0, 2 - k), n = 2k - 3
for k in range(5):
    print('   charge %d: M gives %-7s known %-7s difference %s' % (k, M_su2[k], known_su2[k], known_su2[k] - M_su2[k]))
check(M_su2[3] == 3200, 'charge 3 (no strictly semistable sheaves): 3200, right')
check(M_su2[0] != known_su2[0] and M_su2[2] != known_su2[2] and M_su2[4] != known_su2[4],
      'charges 0, 2, 4: M misses 1/4, 6 and 81, exactly the strictly semistable terms 1/4 e(K3^[k/2])')
check(all(known_su2[k] - M_su2[k] == (Fr(E[k // 2], 4) if k % 2 == 0 else 0) for k in range(5)),
      'the whole SU(2) gap is 1/4 e(K3^[k/2]) at even k: the polystable objects with continuous stabilisers')
print('   => the fixed-point count is right only where every object is stable. It FAILS the SU(2)')
print('      calibration wherever polystable objects with continuous stabilisers occur, and has no rule for them.')

print('\n3. SP2 (not trusted: shown only to say where it would point)')
n = lambda k: 4 * k - 15                         # both flux classes deform to K3^[4k-15]
for k in (3, 4, 5):
    print('   charge %d: n = %3d, Gieseker moduli %s' % (k, n(k), 'empty' if n(k) < 0 else 'deforms to K3^[%d], chi %d' % (n(k), chiM(n(k)))))
check(n(3) < 0, 'charge 3: both classes empty under M, so D(3) = 0; kappa (the polystable S0 (x) W) is invisible to M')
print('   so D(4)/D(3) is undefined: M drops kappa, the very kind of object that SU(2) shows M gets wrong.')
print('   Odd and even at charges 4, 5 have the same n, so any difference between them would come from how sigma')
print('   acts on the two moduli spaces, which this run does not derive.')

print('\nfailures: %d' % len(FAILS))
