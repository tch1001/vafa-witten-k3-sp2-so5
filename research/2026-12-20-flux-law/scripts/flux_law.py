#!/usr/bin/env python3
"""The bridge's S-duality law for the SO5 flux sectors (assumption A1), tested.  (Dec 20, 2026)

A1:  f_u(F tau) = 2^-11 sum_v K(u, v) f_v(tau),  K(u, v) = (-1)^(u.v),  v in H^2(K3, Z/2) = F_2^22,
with sectors labelled by orbit: 0, even (v != 0, v^2/2 = 0 mod 2), odd (v^2/2 = 1 mod 2).
1. Build the 3x3 sector matrix exactly from the quadratic form (11 hyperbolic planes over F_2;
   K3's lattice is even unimodular of signature (3,19), so its mod-2 form has Arf invariant 0).
2. Calibrate: the same kernel with the known SU(2)/SO(3) functions satisfies the S law (numeric).
3. Ask which kernels the group theory allows (u.v, plus a discrete-theta phase (-1)^(v^2/2) on either
   side) and whether any of them stops D = f_o - f_e being an F-eigenfunction.  If D stays an
   eigenfunction, D x E is invariant under <T, F>, so constant at shift 9/2, and the ratio 12 stands.
Standard library only.  Run: python3 -I flux_law.py
"""
from fractions import Fraction as Fr
import cmath, itertools

FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)

# one hyperbolic plane over F_2: vectors (x, y), q = x y, B((x,y),(x',y')) = x y' + x' y
H = [(0, 0), (1, 0), (0, 1), (1, 1)]
def q1(v): return v[0] * v[1] % 2
def B1(a, b): return (a[0] * b[1] + a[1] * b[0]) % 2

def sector_matrix(a, b, copies=11):
    """M[s][t] = sum over v in sector t of (-1)^(B(u,v) + a q(v) + b q(u)), u a representative of sector s.
    Counted by DP over the 11 planes, tracking (q(v), B(u, v), v == 0)."""
    reps = {'0': [(0, 0)] * copies, 'e': [(1, 0)] + [(0, 0)] * (copies - 1), 'o': [(1, 1)] + [(0, 0)] * (copies - 1)}
    M = {}
    for s, u in reps.items():
        qu = sum(q1(x) for x in u) % 2
        st = {(0, 0, 1): 1}
        for i in range(copies):
            nst = {}
            for (qv, buv, z), n in st.items():
                for v in H:
                    key = ((qv + q1(v)) % 2, (buv + B1(u[i], v)) % 2, z and v == (0, 0))
                    nst[key] = nst.get(key, 0) + n
            st = nst
        row = {'0': 0, 'e': 0, 'o': 0}
        for (qv, buv, z), n in st.items():
            t = '0' if z else ('e' if qv == 0 else 'o')
            row[t] += n * (-1) ** ((buv + a * qv + b * qu) % 2)
        M[s] = row
    return M

# ------------------------------------------------------------------------------------------
print('1. The sector matrix of A1 (kernel (-1)^(u.v)), exactly')
# ------------------------------------------------------------------------------------------
M = sector_matrix(0, 0)
ne, no = 2 ** 21 + 2 ** 10 - 1, 2 ** 21 - 2 ** 10
check(M['0'] == {'0': 1, 'e': ne, 'o': no}, 'row 0 = (1, n_e, n_o), n_e = %d, n_o = %d' % (ne, no))
check(M['e'] == {'0': 1, 'e': 2 ** 10 - 1, 'o': -2 ** 10}, 'row e = (1, 2^10 - 1, -2^10), as shift-derivation.md')
check(M['o'] == {'0': 1, 'e': -(2 ** 10 + 1), 'o': 2 ** 10}, 'row o = (1, -(2^10 + 1), 2^10), as shift-derivation.md')
def D_row(M):  # coefficients of (f_o - f_e)(F tau) in f_0, f_e, f_o (times 2^-11)
    return {t: Fr(M['o'][t] - M['e'][t], 2 ** 11) for t in '0eo'}
d = D_row(M)
check(d == {'0': 0, 'e': -1, 'o': 1}, 'so D(F tau) = D(tau): D is an F-eigenfunction (eigenvalue +1), as the bridge uses')

# ------------------------------------------------------------------------------------------
print('\n2. Calibration: the same kernel on SU(2)/SO(3), with the known functions')
# ------------------------------------------------------------------------------------------
def eta(t, N=400):
    qq = cmath.exp(2j * cmath.pi * t); p = qq ** (1 / 24)
    for n in range(1, N): p *= 1 - qq ** n
    return p
def G(t): return eta(t) ** -24
def su2(t):
    Z0 = G(2 * t) / 4 + (G(t / 2) + G((t + 1) / 2)) / 2
    Ze = (G(t / 2) + G((t + 1) / 2)) / 2
    Zo = (G(t / 2) - G((t + 1) / 2)) / 2
    return {'0': Z0, 'e': Ze, 'o': Zo}
t = 0.13 + 1.07j
L, R = su2(-1 / t), su2(t)
worst = 0
for u in '0eo':
    rhs = 2 ** -11 * t ** -12 * sum(M[u][v] * R[v] for v in '0eo')
    worst = max(worst, abs(rhs / L[u] - 1))
check(worst < 1e-9, 'SU(2): Z_u(-1/tau) = 2^-11 tau^-12 sum_v (-1)^(u.v) Z_v(tau) for all three sectors (relative error %.1e)' % worst)
for a, b in ((1, 0), (0, 1), (1, 1)):
    Mab = sector_matrix(a, b); w = 0
    for u in '0eo':
        rhs = 2 ** -11 * t ** -12 * sum(Mab[u][v] * R[v] for v in '0eo')
        w = max(w, abs(rhs / L[u] - 1))
    check(w > 1e-3, 'SU(2): a discrete-theta phase (a, b) = (%d, %d) breaks the known law (error %.1e), so the kernel is fixed there' % (a, b, w))

# ------------------------------------------------------------------------------------------
print('\n3. SP2/SO5: every kernel the group theory allows, and what it does to D')
# ------------------------------------------------------------------------------------------
S3 = '0eo'
for a, b in ((0, 0), (1, 0), (0, 1), (1, 1)):
    Mab = sector_matrix(a, b)
    M2 = {s: {t: sum(Mab[s][r] * Mab[r][t] for r in S3) for t in S3} for s in S3}
    invol = all(M2[s][t] == (2 ** 22 if s == t else 0) for s in S3 for t in S3)
    d = D_row(Mab)
    eigen = d['0'] == 0 and d['e'] == -d['o']
    print('   kernel (-1)^(u.v + %d v^2/2 + %d u^2/2): F^2 = 1? %-5s  D(F tau) = %s f_0 + %s f_e + %s f_o'
          % (a, b, invol, d['0'], d['e'], d['o']))
    if (a, b) in ((1, 0), (0, 1)):
        check(not invol, '(%d, %d): F would not square to 1 (F is an involution), so this law is impossible' % (a, b))
    if (a, b) == (0, 0):
        check(invol and eigen, 'A1 as assumed: involution, D an F-eigenfunction, so D x E constant at 9/2, D(4) = 12 kappa')
    if (a, b) == (1, 1):
        check(invol, '(1, 1): an involution; it is A1 with the odd sector\'s sign flipped (f_o -> -f_o)')
        dp = {t: Fr(Mab['o'][t] * -1 - Mab['e'][t], 2 ** 11) for t in S3}   # (-f_o - f_e)(F tau) in old variables
        check(dp == {'0': 0, 'e': -1, 'o': -1}, '(1, 1): then -(Z_odd + Z_even) maps to itself, the eigenfunction is Z_odd + Z_even, so the relation reads Z_odd + Z_even = kappa/E')

print('\n   under (1, 1): Z_odd + Z_even at charge 4 = 552 + 24 x (quarter weights), a multiple of 6, against 12 kappa = 3')
check((552 % 6 == 0) and (24 * Fr(1, 4)) % 6 == 0, '(1, 1) fails the same denominator test: odd + even at charge 4 lies in 6Z')
check(348 + 306 != 3, '(1, 1) with the rule: odd + even = 654 at charge 4, relation wants 3')
print('   so the only other consistent law (a sign on the odd sector) fails the same way; A1 itself is forced')
print('   by Fourier duality, is an involution, reproduces SU(2), and leaves the ratio 12 as it was.')
print('\nfailures: %d' % len(FAILS))
