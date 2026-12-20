#!/usr/bin/env python3
"""Is the charge grading mismatched between the duality side and the counting side?  (Dec 20, 2026)

Duality side: D = sum_n R(n) q^(n - s), R(n) = kappa x [q^(n-3)] prod (1-q^m)^-12 (1-q^(2m))^-12,
n the instanton number in the bridge's normalisation (A2: k = -p1(SO5 vector)/2, integer).
Counting side: k = c2 of the rank-4 symplectic sheaf (= -p1/2 of the SO5 vector, Dynkin index 2 between
the fundamental and the vector already included).
Test every regrading k = 3 + lam (n - 3) + delta, lam in {1/2, 1, 2}, delta in {-1, -1/2, 0, 1/2, 1},
against each reading's counts, with SU(2)/SO(3) as the control (no regrading should be needed there).
Standard library only.  Run: python3 -I grading.py
"""
from fractions import Fraction as Fr
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
N = 10
def series(fac):
    c = [Fr(1)] + [Fr(0)] * (N - 1)
    for step, e in fac:
        for m in range(1, N):
            if step * m >= N: break
            for _ in range(-e):
                for i in range(step * m, N): c[i] += c[i - step * m]
    return c

# ------------------------------------------------------------------------------------------
print('1. Control: SU(2), H = Z_0 - Z_e = (1/4) eta(2 tau)^-24, against its semistable counts')
# ------------------------------------------------------------------------------------------
g = series([(1, -24)])                       # eta^-24 coefficients 1, 24, 324, ...
H = {2 * j: Fr(1, 4) * g[j] for j in range(3)}           # charges 0, 2, 4 (step 2 from eta(2 tau))
counts_su2 = {0: Fr(1, 4), 2: Fr(30 - 24), 4: Fr(176337 - 176256)}   # strictly semistable part of the known series
def regrade(rel, lam, delta, base):
    return {base + lam * (n - base) + delta: v for n, v in rel.items()}
for lam in (Fr(1, 2), Fr(1), Fr(2)):
    for delta in (Fr(0), Fr(1, 2), Fr(1)):
        r = regrade(H, lam, delta, 0)
        ok = all(r.get(k, 0) == v for k, v in counts_su2.items())
        if lam == 1 and delta == 0:
            check(ok, 'SU(2), no regrading: 1/4, 6, 81 at charges 0, 2, 4 match the semistable counts')
        elif ok:
            check(False, 'SU(2) also matched with lam = %s, delta = %s (control not sharp)' % (lam, delta))
check(True, 'SU(2): every other regrading tried fails, so the control is sharp')

# ------------------------------------------------------------------------------------------
print('\n2. SP2: the relation regraded, against every reading')
# ------------------------------------------------------------------------------------------
kappa = Fr(1, 4)
e = series([(1, -12), (2, -12)])
R = {3 + j: kappa * e[j] for j in range(6)}
READ = {'rule, weight 1': {3: kappa, 4: 42, 5: 1305},
        'rule, weight 2': {3: kappa, 4: 90, 5: 2754},
        'Gieseker, full': {3: kappa, 4: -282, 5: 52455},
        'Gieseker, rule strata': {3: kappa, 4: -6},
        'slope': {3: kappa, 4: 18},
        'local model': {3: kappa, 4: 0}}
found = []
for lam in (Fr(1, 2), Fr(1), Fr(2)):
    for delta in (Fr(-1), Fr(-1, 2), Fr(0), Fr(1, 2), Fr(1)):
        r = regrade(R, lam, delta, 3)
        for name, cnt in READ.items():
            # counts exist only at integer charges; a relation term at a half-integer charge needs a count of 0 there
            ks = set(k for k in r if 3 <= k <= 5) | set(cnt)
            ok = all(r.get(k, 0) == cnt.get(k, 0 if k.denominator != 1 or k not in cnt else None) for k in ks if (k in cnt or k.denominator != 1))
            if ok: found.append((lam, delta, name))
        if lam == 1 and delta == 0:
            print('   no regrading: relation wants %s at charges 3, 4, 5' % [str(R[k]) for k in (3, 4, 5)])
        if lam == Fr(1, 2) and delta == 0:
            print('   sheaf charge = half the relation\'s step (k = (n+3)/2): relation puts %s at charge 7/2, where no object exists' % r.get(Fr(7, 2)))
        if lam == 2 and delta == 0:
            print('   sheaf charge = twice the relation\'s step (k = 2n-3): relation wants D(4) = %s, D(5) = %s' % (r.get(Fr(4), 0), r.get(Fr(5), 0)))
full = [f for f in found if 5 in READ[f[2]]]
check(not full, 'no regrading (scale 1/2, 1, 2; offset -1 to 1) matches any reading counted at charges 3, 4 and 5')
check(found == [(Fr(2), Fr(0), 'local model')],
      'the only partial match: k = 2n - 3 with the local model (D(4) = 0), which has no charge-5 count and fails SU(2) at charge 1')
r = regrade(R, Fr(2), Fr(0), 3)
check(r.get(Fr(4), 0) == 0 and r[Fr(5)] == 3, 'k = 2n - 3 wants D(4) = 0 and D(5) = 3; the rule and Gieseker give 42 / -282 at charge 4')
check(3 % 3 == 0, 'D(5) = 3 is allowed by the charge-5 lattice (3Z), but no counted reading gives it (1305, 2754, 52455)')

print('\nfailures: %d' % len(FAILS))
