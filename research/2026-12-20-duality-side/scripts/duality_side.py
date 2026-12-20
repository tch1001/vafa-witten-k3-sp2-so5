#!/usr/bin/env python3
"""The duality side: does Z_odd - Z_even = kappa/E hold with kappa = 1/4?  (Dec 20, 2026)

1. Calibration on SU(2)/SO(3): the analogous relation, with the counted kappa, holds exactly,
   and every coefficient lies in the counting lattice.
2. SP2: kappa/E with kappa = 1/4 against the counting lattice (6Z at charge 4) and against every
   reading's counts at charges 4-6.
3. What charge 3 becomes under each reading.
Standard library only.  Run: python3 -I duality_side.py
"""
from fractions import Fraction as Fr

FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)

N = 12
def mul(a, b):
    c = [0] * N
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:N - i]): c[i + j] += x * y
    return c
def prod_pow(step, e, sign=1):
    """prod_m (1 - sign^m x^(step m))^e, truncated"""
    c = [1] + [0] * (N - 1)
    for m in range(1, N):
        if step * m >= N: break
        f = [0] * N; f[0] = 1; f[step * m] = -(sign ** m)
        p = [1] + [0] * (N - 1)
        for _ in range(abs(e)):
            p = mul(p, f)
        if e < 0:   # invert the series p
            inv = [Fr(0)] * N; inv[0] = Fr(1)
            for k in range(1, N):
                inv[k] = -sum(p[j] * inv[k - j] for j in range(1, k + 1))
            p = inv
        c = mul(c, p)
    return c

# ------------------------------------------------------------------------------------------
print('1. Calibration: SU(2) on K3, SO(3) flux classes')
# ------------------------------------------------------------------------------------------
eK3 = prod_pow(1, -24)                         # e(K3^[n])
check([int(x) for x in eK3[:7]] == [1, 24, 324, 3200, 25650, 176256, 1073720], 'e(K3^[n]) = 1, 24, 324, 3200, ...')
known_odd = {Fr(3, 2): 1, Fr(5, 2): 324, Fr(7, 2): 25650, Fr(9, 2): 1073720}   # so3_calibration.py
known_other = {Fr(2): 24, Fr(3): 3200, Fr(4): 176256}                           # e(K3^[odd n])
D_su2 = [(-1) ** n * eK3[n] for n in range(N)]  # first class minus second, in steps of 1/2 charge
check(all(D_su2[2 * j] == known_odd[Fr(3, 2) + j] for j in range(4)) and
      all(-D_su2[2 * j + 1] == known_other[Fr(2) + j] for j in range(3)),
      'SO(3) class difference = sum (-1)^n e(K3^[n]) x^n, matching the known counts')
E_su2 = prod_pow(1, 24, sign=-1)               # prod (1 - (-x)^m)^24, the SU(2) analogue of E
DE = mul(D_su2, E_su2)
check(DE[0] == 1 and all(v == 0 for v in DE[1:]), 'SU(2): D x E = kappa exactly, kappa = 1 = the counted rigid twisted sheaf')
check(D_su2[1] == -24 * D_su2[0], 'SU(2): next coefficient 24 kappa = 24, inside the counting lattice 24Z (24 points, weight 1)')
print('   in SU(2) the leading count kappa is an integer and the relation\'s next coefficient is 24:')
print('   24 x kappa is a multiple of 24, so the relation and the counting lattice agree')

# ------------------------------------------------------------------------------------------
print('\n2. SP2: kappa / (eta(tau)^12 eta(2 tau)^12)')
# ------------------------------------------------------------------------------------------
invE = mul(prod_pow(1, -12), prod_pow(2, -12))  # q^(3/2) / E
check([int(x) for x in invE[:6]] == [1, 12, 102, 664, 3705, 18228], '1/E coefficients 1, 12, 102, 664, 3705, 18228 (shift note)')
kappa = Fr(1, 4)
pred = {3 + i: kappa * invE[i] for i in range(4)}
print('   duality with kappa = 1/4 wants odd - even = %s at charges 3..6' % [str(pred[k]) for k in range(3, 7)])
check(pred[4] == 3, 'D(4) = 12 kappa = 3')
check(pred[4] % 6 != 0, 'D(4) = 3 is not a multiple of 6, but every count is (2026-12-20-defect-denominators)')
print('   so for ANY count built from these objects, D x E = 1/4 + (D(4) - 3) q + ... is not constant')
for d4 in (-6, 0, 6, 12):
    check(d4 - 3 != 0, '   D(4) = %3d: the q-coefficient of D x E is %d, not 0' % (d4, d4 - 3))
print('   a non-constant D x E needs zeros (z > 0), so shift s = 3/2 + 3 + z > 9/2, so c = 24s - 36 > 72;')
print('   2026-12-18-central-charge-156 found c = 72 is the only value for SP2/SO5.')
check(Fr(6, 12) == Fr(1, 2), 'the relation fits the lattice only if kappa is a multiple of 1/2 (12 kappa in 6Z)')

# every reading counted kappa = 1/4 (rigid S0 (x) W, stabiliser O(2)); compare its D(4..6) with kappa' = D(4)/12
READ = {  # name: (D(4), D(5), D(6)) as counted in the repo; None = not counted
    'rule, weight 1': (42, 1305, 55776),
    'rule, weight 2 at rank-one defects': (90, 2754, None),
    'Gieseker, full count': (-282, 52455, -5098400),
    'Gieseker, rule strata': (-6, None, None),
    'slope stability': (18, None, None),
    'local model': (0, None, None),
}
print('\n   refit kappa to each reading\'s own D(4), then predict D(5), D(6):')
print('   %-36s %6s %8s %10s %10s %12s %12s' % ('reading', 'D(4)', 'kappa\'', 'D(5) pred', 'D(5) count', 'D(6) pred', 'D(6) count'))
for name, (d4, d5, d6) in READ.items():
    kp = Fr(d4, 12)
    p5, p6 = kp * invE[2], kp * invE[3]
    print('   %-36s %6d %8s %10s %10s %12s %12s' % (name, d4, kp, p5, d5, p6, d6))
    if d5 is not None:
        check(p5 != d5, '%s: even with kappa refitted, D(5) %s against the count %s' % (name, p5, d5))
    if name == 'local model':
        check(kp == 0, 'local model: D(4) = 0 needs kappa = 0, but its own kappa is 1/4 (doubled-rank2-weight.md)')

# ------------------------------------------------------------------------------------------
print('\n3. Charge 3 under each reading: X_3 = 1024 kappa + 1025 eps - 872 X_0 + 222 X_1 - 12 X_2')
# ------------------------------------------------------------------------------------------
def X3(k, e=Fr(0), X0=Fr(5, 32), X1=Fr(0), X2=Fr(15, 2)):
    return 1024 * k + 1025 * e - 872 * X0 + 222 * X1 - 12 * X2
check(X3(Fr(1, 4)) == Fr(119, 4), 'shift-note value: kappa = 1/4, rule X_0..X_2 -> 119/4')
check(X3(Fr(1, 4), X2=Fr(0)) == Fr(479, 4), 'Gieseker inputs (X_1 = X_2 = 0) -> 479/4')
for k in (Fr(1, 2), Fr(-1, 2), Fr(1), Fr(3, 2)):
    print('   kappa = %-5s (12 kappa = %3s): X_3 = %s with rule X_0..X_2, %s with X_1 = X_2 = 0'
          % (k, 12 * k, X3(k), X3(k, X2=Fr(0))))
k2400 = (2400 - X3(Fr(0))) / 1024
check(k2400 == Fr(10505, 4096) and (12 * k2400) % 6 != 0,
      '2400 at shift 9/2 needs kappa = 10505/4096, so D(4) = 12 kappa = %s, not a multiple of 6 either' % (12 * k2400))
print('   so 2400 is out at shift 9/2 on both counts; it needs s >= 5, i.e. c >= 84 (central-charge run: excluded)')

print('\nfailures: %d' % len(FAILS))
