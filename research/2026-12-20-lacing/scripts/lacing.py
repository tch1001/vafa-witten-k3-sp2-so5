#!/usr/bin/env python3
"""Does the bridge use the lacing-2 form of S-duality (tau -> -1/(2 tau)) or tau -> -1/tau?  (Dec 20, 2026)
Checks, numerically, that the bridge's E = eta(tau)^12 eta(2 tau)^12 and the duality law A1 are built on
F: tau -> -1/(2 tau), and that the same E is not covariant under S: tau -> -1/tau (so the relation could
not have been stated with S).  Calibration: SU(2)'s G = eta^-24 is covariant under S.
Standard library only.  Run: python3 -I lacing.py
"""
import cmath
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
def eta(t, N=500):
    q = cmath.exp(2j * cmath.pi * t); p = cmath.exp(2j * cmath.pi * t / 24)
    for n in range(1, N): p *= 1 - q ** n
    return p
def E(t): return eta(t) ** 12 * eta(2 * t) ** 12
t = 0.21 + 0.93j
F = -1 / (2 * t); S = -1 / t
rF = E(F) / ((2 ** 0.5 * t) ** 12 * E(t))
rS = E(S) / (t ** 12 * E(t))
check(abs(rF - 1) < 1e-10, 'E(-1/(2 tau)) = (sqrt2 tau)^12 E(tau): the bridge\'s E is built on the lacing-2 map F (|ratio - 1| = %.1e)' % abs(rF - 1))
check(abs(rS - 1) > 1e-3, 'E(-1/tau) is not tau^12 E(tau) (ratio %.4f%+.4fi): the relation could not be stated with S' % (rS.real, rS.imag))
G = lambda x: eta(x) ** -24
rG = G(S) / (t ** -12 * G(t))
check(abs(rG - 1) < 1e-10, 'calibration: SU(2)\'s G = eta^-24 is covariant under S: tau -> -1/tau (|ratio - 1| = %.1e)' % abs(rG - 1))
print('\nfailures: %d' % len(FAILS))
