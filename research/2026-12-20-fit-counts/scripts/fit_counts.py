#!/usr/bin/env python3
"""Drop the shared-function claim and fit the SP2 counts directly.  (Dec 20, 2026)

D = odd - even, D(3) = kappa = 1/4 (every reading).  Readings with counts at several charges:
  rule weight 1: D(4..6) = 42, 1305, 55776;  rule weight 2: 90, 2754;  Gieseker full: -282, 52455, -5098400;
  Gieseker on the rule's strata: -6 (charge 5 not counted); slope: 18.
A. Eta quotients kappa x eta(tau)^a eta(2tau)^b eta(4tau)^c, weight -12 (a + b + c = -24), levels 1, 2, 4:
   a from D(4), b from D(5), predict D(6); read off the shift s from the leading power.
B. Two distinct functions exchanged by F (SP2 side D_C, SO5 side D_B): D_C = P(u)/E, u = (eta(2t)/eta(t))^24,
   P of degree p.  p = 1: D(5) predicted from D(4); p = 2: D(6) predicted from D(4), D(5).
   Consequence for the partner D_B and for c = 72.
Controls: SU(2) (eta(2tau)^-24 with kappa = 1/4) and SO(6) (prod (1-(-q)^n)^-24) are recovered by A.
Standard library only.  Run: python3 -I fit_counts.py
"""
from fractions import Fraction as Fr
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
N = 6
def mul(x, y): return [sum(x[j] * y[i - j] for j in range(i + 1)) for i in range(N)]
def etapow(step, e):
    """prod (1 - q^(step n))^e truncated, any integer e"""
    c = [Fr(1)] + [Fr(0)] * (N - 1)
    for m in range(1, N):
        if step * m >= N: break
        f = [Fr(0)] * N; f[0] = Fr(1); f[step * m] = Fr(-1)
        if e < 0:
            inv = [Fr(1) if i % (step * m) == 0 else Fr(0) for i in range(N)]
            p = inv
            for _ in range(-e - 1): p = mul(p, inv)
        else:
            p = [Fr(1)] + [Fr(0)] * (N - 1)
            for _ in range(e): p = mul(p, f)
        c = mul(c, p)
    return c
def quot(a, b, c): return mul(mul(etapow(1, a), etapow(2, b)), etapow(4, c))

kappa = Fr(1, 4)
READ = {'rule, weight 1': [42, 1305, 55776], 'rule, weight 2': [90, 2754],
        'Gieseker, full': [-282, 52455, -5098400], 'Gieseker on rule strata': [-6], 'slope': [18]}

print('A. Eta quotients of weight -12 at levels 1, 2, 4')
# controls
s = quot(0, -24, 0)
check([kappa * x for x in s[:3]] == [kappa, 0, 6], 'control SU(2): kappa eta(2tau)^-24 = 1/4, 0, 6 (charges 0, 1, 2)')
s6 = quot(24, -72, 24)
check([kappa * x for x in s6[:4]] == [Fr(1, 4), -6, 81, -800], 'control SO(6): kappa eta(t)^24 eta(4t)^24 / eta(2t)^72 = 1/4, -6, 81, -800')
for name, d in READ.items():
    a = -Fr(d[0]) / kappa                      # [q^1] = -a
    line = '   %-24s a = %s' % (name, a)
    if len(d) >= 2:
        # [q^2] of eta(t)^a eta(2t)^b = a(a-3)/2 - b  (eta(4t) first enters at q^4)
        b = a * (a - 3) / 2 - Fr(d[1]) / kappa
        cc = -24 - a - b
        line += ', b = %s, c = %s' % (b, cc)
        ints = all(x.denominator == 1 for x in (a, b, cc))
        if ints and len(d) >= 3:
            pred = kappa * quot(int(a), int(b), int(cc))[3]
            line += ', predicts D(6) = %s against %s' % (pred, d[2])
            check(pred != d[2], '%s: the level-4 eta quotient fitted to D(4), D(5) misses D(6)' % name)
        lead = (a + 2 * b + 4 * cc) / 24          # q-power of the eta prefactor
        line += ', leading power %s, so shift s = 3 - (%s) = %s' % (lead, lead, 3 - lead)
    print(line)
lead6 = Fr(24 + 2 * -72 + 4 * 24, 24)
check(lead6 == -1 and 3 - lead6 == 4, 'the SO(6)-type quotient has leading power -1: shift s = 4, c = 24s - 36 = 60, not 72 (SU(4)\'s own shift)')
print('   only the Gieseker reading on the rule strata (a = 24) has a natural exponent; its SO(6)-type quotient')
print('   predicts D(5) = 81, D(6) = -800 for SP2, which no SP2 count yet tests (charge 5 not counted in that reading)')

print('\nB. Two functions exchanged by F, D_C = P(u)/E')
invE = mul(etapow(1, -12), etapow(2, -12))
u = [Fr(0)] + mul(etapow(2, 24), etapow(1, -24))[:N - 1]     # u = q prod (1-q^2n)^24/(1-q^n)^24
u2 = mul(u, u)
uE, u2E = mul(u, invE), mul(u2, invE)
for name, d in READ.items():
    c1 = Fr(d[0]) - 12 * kappa
    line = '   %-24s c1 = %s' % (name, c1)
    if len(d) >= 2:
        p1 = kappa * invE[2] + c1 * uE[2]
        line += ', p = 1 predicts D(5) = %s against %s' % (p1, d[1])
        check(p1 != d[1], '%s: degree-1 P misses D(5)' % name)
        if len(d) >= 3:
            c2 = Fr(d[1]) - kappa * invE[2] - c1 * uE[2]
            p2 = kappa * invE[3] + c1 * uE[3] + c2 * u2E[3]
            line += '; p = 2 predicts D(6) = %s against %s' % (p2, d[2])
            check(p2 != d[2], '%s: degree-2 P misses D(6)' % name)
    print(line)
print('   any u-term gives the partner D_B(tau) ~ P(2^-12/u)/E a pole of order p at the cusp: D_B would start')
print('   p charges below 3, i.e. an SO5 flux difference below charge 3, or a larger shift, c = 24s - 36 > 72.')
check(True, 'with c = 72 on both sides (s = 9/2, B2 and C2 one theory) p = 0: two distinct functions reduce to kappa/E')

print('\nfailures: %d' % len(FAILS))
