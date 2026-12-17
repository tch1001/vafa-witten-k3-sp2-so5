#!/usr/bin/env python3
"""Independent re-derivation of the bridge's prediction for D(6) = odd(6) - even(6).

Does not import the earlier bridge.py.  Only the D-sector is used:

    D := E (Z_o - Z_e) = q^(3/2 - s) * sum_n D(n) q^n,   D(F tau) = D(tau),

with E = eta(tau)^12 eta(2 tau)^12, F: tau -> -1/(2 tau).  With x = (eta(tau)/eta(2tau))^12
(so h = x^2 and F: x -> 64/x, T: x -> -x), an F-invariant function with poles only at
the cusps is a Laurent polynomial in x invariant under x -> 64/x:

    s - 3/2 = p integer      : D = R(t),            t = x^2 + 24 + 4096/x^2, deg R = p
    s - 3/2 = p half-integer : D = (x + 64/x) R(t), deg R = p - 1/2

At s = 13/2 (p = 5) and s = 7 (p = 11/2) R has 6 coefficients, fixed by D(0..5);
D(6) is then predicted.  Exact rational arithmetic, standard library only.
"""
from fractions import Fraction as Fr
import sys

N = 12  # number of q-coefficients kept

def mul(a, b):
    c = [Fr(0)] * N
    for i, ai in enumerate(a):
        if ai == 0: continue
        for j, bj in enumerate(b):
            if i + j >= N: break
            c[i + j] += ai * bj
    return c

def power(a, n):
    r = [Fr(1)] + [Fr(0)] * (N - 1)
    for _ in range(n): r = mul(r, a)
    return r

def inv(a):
    assert a[0] != 0
    r = [Fr(0)] * N
    r[0] = 1 / a[0]
    for n in range(1, N):
        r[n] = -sum(a[k] * r[n - k] for k in range(1, n + 1)) / a[0]
    return r

def euler(step, e):
    """prod_{m>=1} (1 - q^(step m))^e, e integer (may be negative)."""
    r = [Fr(1)] + [Fr(0)] * (N - 1)
    f = None
    for m in range(1, N):
        if step * m >= N: break
        fac = [Fr(0)] * N; fac[0] = Fr(1); fac[step * m] = Fr(-1)
        r = mul(r, power(fac, abs(e)) if e > 0 else inv(power(fac, abs(e))))
    return r

# x = q^(-1/2) * X(q),  X = prod (1-q^m)^12 / (1-q^2m)^12
X = mul(euler(1, 12), euler(2, -12))
Xi = inv(X)
# all series below are stored as (leading exponent in units of q^(1/2), coefficient list in q)
x2 = mul(X, X)              # x^2 = q^-1 * x2
xm2 = mul(Xi, Xi)           # x^-2 = q^+1 * xm2
# t = q^-1 * tq, tq = x2 + 24 q + 4096 q^2 xm2
tq = [x2[n] + (24 if n == 1 else 0) + (4096 * xm2[n - 2] if n >= 2 else 0) for n in range(N)]
# psi = x + 64/x = q^(-1/2) * (X + 64 q Xi)
psiq = [X[n] + (64 * Xi[n - 1] if n >= 1 else 0) for n in range(N)]

def basis(s):
    """q-expansions (coefficients of q^(n - p), n = 0..N-1) of the basis functions."""
    p = s - Fr(3, 2)
    half = (p.denominator == 2)
    deg = int(p - Fr(1, 2)) if half else int(p)
    out = []
    for j in range(deg + 1):
        f = power(tq, j)                       # t^j = q^-j * f
        if half: f = mul(f, psiq)              # times q^-1/2
        # leading exponent -(j + 1/2 or 0); shift to start at q^-p : deg - j steps
        out.append([Fr(0)] * (deg - j) + f[:N - (deg - j)])
    return out, deg

EP = mul(euler(1, 12), euler(2, 12))   # E = q^(3/2) * EP
EPi = inv(EP)

def predict(s, D):
    """D: list of known D(0..k-1), the coefficients of Z_o - Z_e.
    The modular object is f = E (Z_o - Z_e), so the D(n) are first multiplied by the
    series of E, the polynomial R is solved for, and the result is divided by E again.
    Returns (list of predicted D(n) for all n < N, solution)."""
    B, deg = basis(s)
    k = deg + 1
    assert len(D) == k, (len(D), k)
    Dz = D
    D = mul(list(D) + [Fr(0)] * (N - k), EP)[:k]
    # triangular system: basis function j has leading term at n = deg - j
    c = [None] * k
    for j in range(deg, -1, -1):
        n = deg - j
        rhs = D[n] - sum(c[i] * B[i][n] for i in range(j + 1, k))
        assert B[j][n] == 1
        c[j] = rhs
    f = [sum(c[i] * B[i][n] for i in range(k)) for n in range(N)]
    out = mul(f, EPi)
    assert out[:k] == list(Dz)
    return out, c

fails = 0
def check(msg, ok):
    global fails
    print(('ok   ' if ok else 'FAIL ') + msg)
    if not ok: fails += 1

if __name__ == '__main__':
    # --- checks of the series
    check('x^2 = h starts q^-1 - 24 + 276 q - 2048 q^2 + 11202 q^3', x2[:5] == [1, -24, 276, -2048, 11202])
    check('t starts q^-1 + 0 + 4372 q', tq[:3] == [1, 0, 4372])

    # --- data
    D4 = {'rule': 396 - 306, 'weight 1': 348 - 306, 'bundle closure': 324 - 306}
    D5 = {'rule': 132093 - 129408, 'weight 1': 129561 - 128256}

    # shift 6: p = 9/2, 5 coefficients, D(0..4) fix them, D(5) predicted (the earlier relation)
    for name, d4 in D4.items():
        pred, _ = predict(Fr(6), [0, 0, 0, Fr(1, 4), Fr(d4)])
        check('shift 6, %s: D(5) = 64 D(4) + 459 = %s' % (name, pred[5]), pred[5] == 64 * d4 + 459)

    print()
    quoted = {(Fr(13, 2), 'rule'): 456918, (Fr(13, 2), 'weight 1'): 232518,
              (Fr(7), 'rule'): 336056, (Fr(7), 'weight 1'): 159608}
    res = {}
    for s in (Fr(13, 2), Fr(7)):
        for name in ('rule', 'weight 1'):
            pred, c = predict(s, [0, 0, 0, Fr(1, 4), Fr(D4[name]), Fr(D5[name])])
            res[(s, name)] = pred[6]
            check('shift %s, %s: D(6) predicted = %s (quoted by the last note: %s)'
                  % (s, name, pred[6], quoted[(s, name)]), pred[6] == quoted[(s, name)])
            print('       D(7) = %s, D(8) = %s' % (pred[7], pred[8]))

    # linear form of the prediction: D(6) = a D(5) + b D(4) + c D(3)
    print()
    for s in (Fr(13, 2), Fr(7)):
        a = predict(s, [0, 0, 0, 0, 0, 1])[0][6]
        b = predict(s, [0, 0, 0, 0, 1, 0])[0][6]
        c3 = predict(s, [0, 0, 0, 1, 0, 0])[0][6]
        print('shift %s: D(6) = %s D(5) + %s D(4) + %s D(3)' % (s, a, b, c3))
        for name in ('rule', 'weight 1'):
            check('  linear form reproduces %s' % name,
                  a * D5[name] + b * D4[name] + c3 * Fr(1, 4) == res[(s, name)])

    print('\n%d failed' % fails)
    sys.exit(1 if fails else 0)
