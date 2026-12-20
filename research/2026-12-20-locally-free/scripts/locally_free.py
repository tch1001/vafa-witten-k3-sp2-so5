#!/usr/bin/env python3
"""The Schirren lead: count only locally free symplectic Higgs bundles (his minimality assumption on ch(E)
forces E locally free).  What it does to the charge-4 families, with SU(2) as the control.  (Dec 20, 2026)
Standard library only.  Run: python3 -I locally_free.py
"""
from fractions import Fraction as Fr
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)

print('1. Control: SU(2) on K3 at charge 2 (known 30, Tanaka-Thomas, torsion-free sheaves)')
# v = (2, 0, 0): v^2 = 0 but v = 2 (1, 0, 0) is not primitive; every semistable sheaf is S-equivalent to
# I_p + I_q or I_p (x) C^2 (polystable, not locally free); no stable bundle exists on a Picard-rank-1 K3
lf_su2 = 0
tt_su2 = 24 + 6                     # e(K3^[1]) + 1/4 e(K3^[1])
check(lf_su2 != tt_su2, 'locally free only: SU(2) charge 2 gets %d, the known value is %d; the restriction fails SU(2)' % (lf_su2, tt_su2))

print('\n2. SP2 charge 4, locally free only (pieces from gieseker-charge4 and doubled-rank2-weight)')
odd = {'S0 _|_ A1 (both locally free; 276 = 324 - 48)': 276, 'one defect on S0 (x) W (not locally free)': 0}
even = {'N _|_ N\' (N, N\' locally free: a v^2 = 0 rank-2 moduli has no non-locally-free points)': 276,
        'N (x) W closed point': 6, 'self-extensions of N': 24}
o, e = sum(odd.values()), sum(even.values())
print('   odd', odd, '\n   even', even)
D4 = o - e
kappa = Fr(1, 4)                     # rigid S0 (x) W is locally free: kept
check(D4 == -30, 'D(4) = %d - %d = %d' % (o, e, D4))
check(D4 % 6 == 0 and D4 != 3, 'still a multiple of 6, not 3; D(4)/kappa = %s, not 12' % (D4 / kappa))
print('   so dropping non-locally-free objects removes the odd defect family entirely; it does not give 1/8 per point')

print('\nfailures: %d' % len(FAILS))
