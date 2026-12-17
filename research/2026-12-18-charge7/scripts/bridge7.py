#!/usr/bin/env python3
"""The bridge's prediction for D(7) = odd(7) - even(7), derived again from the statement.

Does not import bridge.py or bridge_d6.py, and uses a different parametrisation (a general
Laurent polynomial in x, solved by Gaussian elimination, no use of t or of x + 64/x).

Statement of the bridge (A1 of the audit):
    Z_u(F tau) = 2^-11 (sqrt2 tau)^-12 sum_v (-1)^(u.v) Z_v(tau),   F: tau -> -1/(2 tau),
the sum over all 2^22 flux classes v, Z_v depending only on the type of v (zero, even, odd).

Step 1 (brute force over the lattice mod 2):  sum_v (-1)^(u.v) Z_v  =
    u odd :  Z_0 - (2^10 + 1) Z_e + 2^10 Z_o
    u even:  Z_0 + (2^10 - 1) Z_e - 2^10 Z_o
so (Z_o - Z_e)(F tau) = 2^-11 (sqrt2 tau)^-12 2^11 (Z_o - Z_e)(tau) = 2^-6 tau^-12 (Z_o - Z_e)(tau).
Step 2:  E = eta(tau)^12 eta(2 tau)^12 has E(F tau) = 2^6 tau^12 E(tau), so
    f := E (Z_o - Z_e) = q^(3/2 - s) sum_n D(n) q^n     is invariant under F.
Step 3:  x = (eta(tau)/eta(2 tau))^12 = q^(-1/2) prod (1 + q^m)^-12 has x(F tau) = 64/x and
    x(tau + 1) = -x; it has no zero or pole in the upper half plane.  If f has a pole of order
    p = s - 3/2 at the cusp and none elsewhere (an INPUT of the bridge, not proven), then
        f = sum_k c_k x^k,   |k| <= 2p,  k = 2p mod 2,   c_(-k) = 64^k c_k.
    The c_k with k >= 0 are p + 1 (p integer) or p + 1/2 (p half-integer) unknowns; they are
    fixed by the first D(n), and the next D(n) is then predicted.
Exact integer / rational arithmetic, standard library only.
"""
from fractions import Fraction as Fr
import sys

NQ = 14

def smul(a, b):
    c = [0] * NQ
    for i, x in enumerate(a):
        if x:
            for j in range(NQ - i):
                if b[j]: c[i + j] += x * b[j]
    return c
def spow(a, n):
    r = [1] + [0] * (NQ - 1)
    for _ in range(n): r = smul(r, a)
    return r
def sinv(a):
    assert a[0] == 1
    r = [0] * NQ; r[0] = 1
    for n in range(1, NQ): r[n] = -sum(a[k] * r[n - k] for k in range(1, n + 1))
    return r
def one_plus(e):
    """prod (1 + q^m)^e, e >= 0."""
    r = [1] + [0] * (NQ - 1)
    for m in range(1, NQ):
        for _ in range(e):
            r = [r[i] + (r[i - m] if i >= m else 0) for i in range(NQ)]
    return r
def one_minus(step, e):
    r = [1] + [0] * (NQ - 1)
    for m in range(1, NQ):
        if step * m >= NQ: break
        for _ in range(e):
            r = [r[i] - (r[i - step * m] if i >= step * m else 0) for i in range(NQ)]
    return r

XI = one_plus(12)            # 1/x = q^(1/2) XI
X = sinv(XI)                 # x   = q^(-1/2) X
EP = smul(one_minus(1, 12), one_minus(2, 12))     # E = q^(3/2) EP
EPI = sinv(EP)

def xpow_series(k, p2):
    """coefficients of q^(n - p), n = 0.., of x^k (p2 = 2p); x^k = q^(-k/2) X^k."""
    ser = spow(X, k) if k >= 0 else spow(XI, -k)
    lead = (p2 - k) // 2                      # x^k starts at q^(-k/2) = q^(-p + (2p - k)/2)
    return ([0] * lead + ser)[:NQ]

def solve(rows, rhs):
    n = len(rows); M = [[Fr(x) for x in r] + [Fr(b)] for r, b in zip(rows, rhs)]
    for c in range(n):
        k = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[k] = M[k], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return [M[i][n] for i in range(n)]

def predict_next(s, known):
    """known = [D(0), ..., D(k-1)] with k = number of unknowns; returns (D(k), {n: coefficient of D(n)})."""
    p2 = int(2 * (s - Fr(3, 2)))
    ks = [k for k in range(p2 % 2, p2 + 1, 2)]
    nun = len(ks)
    if len(known) != nun: raise ValueError('shift %s needs D(0..%d) as input' % (s, nun - 1))
    basis = []
    for k in ks:
        b = xpow_series(k, p2)
        if k > 0:
            m = xpow_series(-k, p2); b = [x + 64 ** k * y for x, y in zip(b, m)]
        basis.append(b)
    def run(Dvals):
        F = [sum(Fr(Dvals[i]) * EP[n - i] for i in range(min(n, len(Dvals) - 1) + 1)) for n in range(NQ)]
        c = solve([[basis[j][n] for j in range(nun)] for n in range(nun)], F[:nun])
        f = [sum(c[j] * basis[j][n] for j in range(nun)) for n in range(NQ)]
        out = [sum(f[i] * EPI[n - i] for i in range(n + 1)) for n in range(NQ)]
        assert out[:nun] == [Fr(d) for d in Dvals]
        return out[nun]
    val = run(known)
    cf = {n: run([1 if i == n else 0 for i in range(nun)]) for n in range(nun)}
    assert sum(cf[n] * Fr(known[n]) for n in range(nun)) == val
    return val, cf

# ---- step 1: the flux sums, by brute force over U^3 + E8^2 mod 2 (factorised over the blocks)
E8 = [[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, -1], [0, 0, -1, 2, -1, 0, 0, 0],
      [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0], [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 0, 0, 2]]
U = [[0, 1], [1, 0]]
def flux_sums(u_first):
    """(S_zero, S_even, S_odd): sum of (-1)^(u.v) over v of each type; u lives in the first U."""
    N = {(0, 0, 1): 1}                               # (q, u.v, is zero so far)
    for k, G in enumerate([U, U, U, E8, E8]):
        n = len(G); a = u_first if k == 0 else [0] * n
        T = {}
        for m in range(2 ** n):
            x = [(m >> i) & 1 for i in range(n)]
            q = (sum(G[i][j] * x[i] * x[j] for i in range(n) for j in range(n)) // 2) % 2
            e = sum(G[i][j] * x[i] * a[j] for i in range(n) for j in range(n)) % 2
            T[(q, e, int(m == 0))] = T.get((q, e, int(m == 0)), 0) + 1
        N2 = {}
        for (q1, e1, z1), c1 in N.items():
            for (q2, e2, z2), c2 in T.items():
                key = ((q1 + q2) % 2, (e1 + e2) % 2, z1 * z2); N2[key] = N2.get(key, 0) + c1 * c2
        N = N2
    sz = sum((-1) ** e * c for (q, e, z), c in N.items() if z)
    se = sum((-1) ** e * c for (q, e, z), c in N.items() if q == 0 and not z)
    so = sum((-1) ** e * c for (q, e, z), c in N.items() if q == 1)
    return sz, se, so

if __name__ == '__main__':
    fails = 0
    def check(msg, ok):
        global fails
        print(('ok   ' if ok else 'FAIL ') + msg)
        if not ok: fails += 1
    so_ = flux_sums([1, 1]); se_ = flux_sums([1, 0])
    check('flux sums, u odd : Z_0 - 1025 Z_e + 1024 Z_o  (brute force)', so_ == (1, -1025, 1024))
    check('flux sums, u even: Z_0 + 1023 Z_e - 1024 Z_o  (brute force)', se_ == (1, 1023, -1024))
    check('so Z_o - Z_e goes to 2^11 (Z_o - Z_e): the D-sector closes on itself',
          (so_[0] - se_[0], so_[1] - se_[1], so_[2] - se_[2]) == (0, -2048, 2048))
    check('x = q^(-1/2) (1 - 12 q + 66 q^2 - 232 q^3 ...), the hand expansion of prod (1 + q^m)^-12', X[:4] == [1, -12, 66, -232])
    known = [0, 0, 0, Fr(1, 4), 42, 1305, 55776]
    # earlier shifts, as a regression of this derivation against the notes
    v, cf = predict_next(Fr(6), known[:5]); check('shift 6: D(5) = 64 D(4) + 459 = 3,147 at weight 1', v == 3147 and cf[4] == 64)
    v, _ = predict_next(Fr(13, 2), known[:6]); check('shift 13/2: D(6) = 232,518 at weight 1', v == 232518)
    v, _ = predict_next(Fr(7), known[:6]); check('shift 7: D(6) = 159,608 at weight 1', v == 159608)
    for sh in (Fr(15, 2), Fr(8)):
        v, cf = predict_next(sh, known)
        print('shift %s: D(7) = %s = %s' % (sh, ' + '.join('%s D(%d)' % (c, n) for n, c in sorted(cf.items(), reverse=True) if c), v))
    v8, cf8 = predict_next(Fr(8), known)
    check('shift 8: D(7) = 64 D(6) + 1836 D(5) - 4096 D(4) - 3990 D(3) = 11,585,229/2',
          (cf8[6], cf8[5], cf8[4], cf8[3]) == (64, 1836, -4096, -3990) and v8 == Fr(11585229, 2))
    check('all coefficients are integers: the half is -3990 x D(3) with D(3) = 1/4 (one object S_0 (x) W, weight 1/4)',
          all(c.denominator == 1 for c in cf8.values()) and (cf8[3] * Fr(1, 4)).denominator == 2)
    print('\n%d failed' % fails)
    sys.exit(1 if fails else 0)
