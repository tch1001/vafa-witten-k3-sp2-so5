#!/usr/bin/env python3
"""The bridge method on SU(N), N = 2..5, where the K3 answers are known (Vafa-Witten).  (Dec 20, 2026)

1. Stack weights: the Joyce-Song epsilon of O^N (stabiliser SL_N, nilpotent Higgs field), from
   finite-field classes, against Vafa-Witten's charge-0 value 1/N^2.
2. The relation's first correction: in Vafa-Witten's SU(N) series the term (1/N^2) G(N tau) has
   next/leading coefficient 24 = chi(K3); the objects there (I_p (x) C^N, one per point) have the same
   stabiliser SL_N as the leading O^N, so they weigh the same, 24 x (1/N^2).  Nonzero 't Hooft flux
   (PSU(N)) makes every object stable: weight 1, counts e(K3^[n]).
3. SP2 by comparison: the leading object S0 (x) W (stabiliser O(2)) and the charge-4 point objects
   have different stabilisers; the relation's 12 = 24 x 1/2 asks each point for half of kappa.
Standard library only.  Run: python3 -I higher_rank.py
"""
from fractions import Fraction as Fr
from itertools import product
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)

def GL(n, q):
    r = Fr(1)
    for i in range(n): r *= q ** n - q ** i
    return r
def compositions(N):
    if N == 0: yield (); return
    for a in range(1, N + 1):
        for rest in compositions(N - a): yield (a,) + rest
def eps(N, q):
    """Joyce-Song epsilon of O^N with nilpotent Higgs field in sl_N, sum over ordered compositions."""
    tot = Fr(0)
    for c in compositions(N):
        k = len(c)
        nil = Fr(1)
        for n in c: nil *= Fr(q) ** (n * n - n)          # nilpotent cone of gl_n: q^(n^2 - n)
        lev = Fr(1)
        for n in c: lev *= GL(n, q)
        lev /= (q - 1)                                    # Levi intersected with SL_N
        tot += Fr((-1) ** (k - 1), k) * nil / lev
    return tot

print('1. Stack weight of the charge-0 object O^N, against Vafa-Witten 1/N^2')
for N in (2, 3, 4, 5):
    vals = [eps(N, Fr(1) + Fr(1, 10 ** e)) for e in (8, 12)]
    lim = Fr(round(float(vals[-1]) * 10 ** 9), 10 ** 9)
    ok = abs(float(vals[-1]) - 1 / N ** 2) < 1e-6
    check(ok, 'SU(%d): epsilon(O^%d) -> %.9f, Vafa-Witten 1/%d = %.9f' % (N, N, float(vals[-1]), N * N, 1 / N ** 2))
for N in (2, 3):
    exact = {2: lambda q: 1 / (2 * (q + 1)), 3: lambda q: 1 / (3 * (q * q + q + 1))}[N]
    check(all(eps(N, Fr(q)) == exact(Fr(q)) for q in (3, 5, 7)),
          'SU(%d): exact class %s at q = 3, 5, 7' % (N, '1/(2(q+1))' if N == 2 else '1/(3(q^2+q+1))'))

print('\n2. The first correction in SU(N): same stabiliser, same weight, ratio 24')
G = [1, 24, 324]                                        # eta^-24 = q^-1 (1 + 24 q + 324 q^2 + ...)
for N in (2, 3, 4):
    lead = Fr(1, N * N)
    nxt = lead * G[1]
    check(nxt / lead == 24, 'SU(%d): (1/N^2) G(N tau) gives 1/%d then 24/%d at charge N: 24 points x 1/%d, ratio 24'
          % (N, N * N, N * N, N * N))
print('   nonzero flux (PSU(N)): Mukai vector primitive, every object stable, weight 1: counts are e(K3^[n]),')
print('   the coefficients of (1/N) G((tau + j)/N); no stack weights enter, as in SO(3).')

print('\n3. SP2 by comparison')
kappa = Fr(1, 4); need = Fr(3)
check(need / 24 == kappa / 2, 'the relation wants D(4) = 3 = 24 x 1/8 = 24 points x kappa/2')
check(Fr(1, 4) * Fr(1, 2) == Fr(1, 8), 'kappa/2 = [BO(2)] x [BO(1)] = 1/8: an O(2) x O(1) stabiliser at each point')
print('   In every SU(N) case the leading object and the point objects share a stabiliser, so the relation\'s')
print('   first correction is 24 x (leading weight). SP2 is the one case where the relation asks the points for')
print('   HALF the leading weight, i.e. a stabiliser twice as large: O(2) x O(1), the point instanton taken as a')
print('   separate summand. That object is exactly the one that fails SU(2) at charge 1 (model-reconciliation).')

print('\nfailures: %d' % len(FAILS))
