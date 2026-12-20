#!/usr/bin/env python3
"""Quasi-modular fits (Dec 20, 2026): allow E2 to degree 1 and 2 in the Gamma_0(2) space.
A weight -w quasi-modular form of depth p is sum_{i<=p} E2^i g_i with g_i modular of weight -(w + 2i) on Gamma_0(2),
each g_i = (Laurent polynomial in u)/(eta quotient), with the same pole bounds as the modular scan (order >= -s at
both cusps).  Fits are linear; tested = counted charges - rank; fits with nothing to test are refused.
Uses the building blocks of ../2026-12-20-modular-scan/scripts/modular_scan.py (its own checks rerun on import).
Run: python3 -I quasimodular.py
"""
import sys, os, io, contextlib
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "2026-12-20-modular-scan", "scripts"))
with contextlib.redirect_stdout(io.StringIO()) as buf:
    import modular_scan as M
assert M.FAILS == [], M.FAILS
from fractions import Fraction as Fr
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
N = M.N
def sigma(n): return sum(d for d in range(1, n + 1) if n % d == 0)
E2 = M.L(0, [Fr(1)] + [Fr(-24 * sigma(n)) for n in range(1, N)])
check(E2.c[:4] == [1, -24, -72, -96], 'E2 = 1 - 24 q - 72 q^2 - 96 q^3 - ...')
def qbasis(w, s, depth):
    cols = []
    for i in range(depth + 1):
        b, _ = M.g2_basis(2 * (w + 2 * i), s)
        if b: cols += [M.powr(E2, i) * x for x in b]
    return cols
print('1. Calibration: SU(2), H on Gamma_0(2), shift 2, weight -12, charges 0..7')
su2 = M.su2_counts(7)
for p in (0, 1, 2):
    f = M.fit(qbasis(12, Fr(2), p), su2, Fr(2), 'SU(2)')
    check(f['fits'] and f['tested'] >= 2, 'depth %d: free %d, tested %d, fits; E2 coefficients %s' % (
        p, f['dim'], f['tested'], 'all 0' if all(x == 0 for x in f['sol'][2:]) or p == 0 else 'NONZERO'))
print('\n2. SP2 odd minus even, weight -12, c = 48, 56, 64, 72 (the tightest cases and the bridge value)')
fitted = []
for c in (48, 56, 64, 72):
    s = Fr(c, 16)
    for p in (1, 2):
        cols = qbasis(12, s, p)
        for rd, d in M.READ.items():
            f = M.fit(cols, d, s, rd)
            out = 'refused, nothing to test' if f['tested'] == 0 else ('FITS' if f['fits'] else 'fails')
            print('   c = %3d depth %d  %-15s free %2d, counted %d, tested %d: %s' % (c, p, rd, f['dim'], len(d), f['tested'], out))
            if out == 'FITS': fitted.append((c, p, rd, f))
print('   fits with a charge tested: %d' % len(fitted))
check(not fitted, 'no E2 term rescues any reading wherever a charge is left to test')
print('\nfailures: %d' % len(FAILS))
