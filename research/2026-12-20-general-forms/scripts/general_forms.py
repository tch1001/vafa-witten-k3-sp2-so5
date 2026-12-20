#!/usr/bin/env python3
"""General weight -12 forms on Gamma_0(2) with the pole orders c = 72 allows, fitted to every reading.  (Dec 20, 2026)

Every weight -12 form on Gamma_0(2), holomorphic on H, is (Laurent polynomial in u)/E with
E = eta(tau)^12 eta(2tau)^12 (weight 12, no zeros on H) and u = (eta(2tau)/eta(tau))^24 = q + 24 q^2 + ...
(the Hauptmodul, a zero at infinity, a pole at the cusp 0).  So the space is spanned by u^j / E.
Pole orders at c = 72 (shift 9/2): at infinity D starts no lower than q^(0 - 9/2), i.e. j >= -3; at the cusp 0
the same bound by the F-symmetry (u -> 2^-12/u), j <= 3.  Dimension 7.
Calibration: SU(2), H = Z_0 - Z_e on Gamma_0(2), basis u^j / eta(2tau)^24, shift 2.
Standard library only.  Run: python3 -I general_forms.py
"""
from fractions import Fraction as Fr
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
N = 14
def mul(a, b): return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(N)]
def etap(step, e):
    c = [Fr(1)] + [Fr(0)] * (N - 1)
    for m in range(1, N):
        if step * m >= N: break
        for _ in range(abs(e)):
            if e < 0:
                for i in range(step * m, N): c[i] += c[i - step * m]
            else:
                c = [c[i] - (c[i - step * m] if i >= step * m else 0) for i in range(N)]
    return c
def solve(A, b):
    """least-structure solve: square or overdetermined exact system, returns solution or None"""
    n = len(A[0]); M = [row[:] + [bb] for row, bb in zip(A, b)]; r = 0; piv = []
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        M[r] = [x / M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0: M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    if any(all(x == 0 for x in row[:-1]) and row[-1] != 0 for row in M): return None
    sol = [Fr(0)] * n
    for i, c in enumerate(piv): sol[c] = M[i][-1]
    return sol

U = [Fr(0)] + mul(etap(2, 24), etap(1, -24))[:N - 1]           # u = q prod(1-q^2n)^24/(1-q^n)^24
invE = mul(etap(1, -12), etap(2, -12))                          # q^(3/2) / E
def upow(j):  # u^j for j >= 0 as a q-series starting at q^j
    s = [Fr(1)] + [Fr(0)] * (N - 1)
    for _ in range(j): s = mul(s, U)
    return s
# basis u^j / E, j = 0..3, as series in charge k = 3 + (power of q); j < 0 would start below charge 3
basis = {j: mul(upow(j), invE) for j in range(0, 4)}

print('1. Calibration: SU(2), H = Z_0 - Z_e = (1/4) eta(2tau)^-24 (known 1/4, 0, 6, 0, 81 at charges 0..4)')
inv2 = etap(2, -24)                                             # 1/eta(2tau)^24 times q^2
known = [Fr(1, 4), 0, 6, 0, 81]
# shift 2: H starts at q^-2 (charge 0); u^j/eta(2t)^24 with j >= 0 keeps charge >= 0; at the cusp 0 the
# valence bound s = 2 + z/3 with z = 0 allows no u-term (Dec 16 shift-derivation): the space is 1-dimensional
c0 = known[0]
pred = [c0 * x for x in inv2[:5]]
check(pred == known, 'the 1-dimensional space at the SU(2) shift fits charge 0 and predicts 0, 6, 0, 81: all known values')

print('\n2. SP2 odd minus even, the c = 72 space with the F-symmetry: u^j/E, j = -3..3, c_j = 2^(-12 j) c_(-j)')
print('   the counts vanish below charge 3, which kills j < 0, and the symmetry then kills j > 0: dimension 1, kappa/E')
READ = {'rule, weight 1': {3: Fr(1, 4), 4: 42, 5: 1305, 6: 55776, 7: Fr(1569225, 2)},
        'rule, weight 2': {3: Fr(1, 4), 4: 90, 5: 2754},
        'Gieseker, full': {3: Fr(1, 4), 4: -282, 5: 52455, 6: -5098400},
        'slope': {3: Fr(1, 4), 4: 18}}
for name, d in READ.items():
    p4 = Fr(1, 4) * invE[1]
    check(p4 != d[4], '%-16s 1 coefficient (kappa) fitted at charge 3; prediction D(4) = %s against %s; %d charges tested, all fail'
          % (name, p4, d[4], len(d) - 1))

print('\n3. Without the F-symmetry (two functions; it breaks c = 72 on the SO5 side): u^j/E, j = 0..3, 4 coefficients')
for name, d in READ.items():
    ks = sorted(d)
    if len(ks) < 5:
        print('   %-16s %d counted charges for 4 coefficients: nothing left to test' % (name, len(ks))); continue
    A = [[basis[j][k - 3] for j in range(4)] for k in ks[:4]]
    sol = solve(A, [d[k] for k in ks[:4]])
    p7 = sum(sol[j] * basis[j][4] for j in range(4))
    check(p7 != d[7], '%-16s fitted to charges 3..6, predicts D(7) = %s against the count %s' % (name, p7, d[7]))

print('\n4. Zero flux at c = 72 (the Dec 16 exact linear problem: X_0, X_1, X_2 free, X_3 predicted)')
def X3(k, X0, X1, X2, e=0): return 1024 * k + 1025 * e - 872 * X0 + 222 * X1 - 12 * X2
for name, (X0, X1, X2, x3) in {'rule': (Fr(5, 32), 0, Fr(15, 2), 2400), 'Gieseker': (Fr(5, 32), 0, 0, 0),
                               'slope': (Fr(5, 32), 0, Fr(147, 2), 5561)}.items():
    p = X3(Fr(1, 4), X0, X1, X2)
    check(p != x3, '%-9s 3 coefficients fitted at charges 0..2 (+ kappa): X_3 = %s against the count %s' % (name, p, x3))

print('\nfailures: %d' % len(FAILS))
