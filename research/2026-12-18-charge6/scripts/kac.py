#!/usr/bin/env python3
"""Kac polynomials A_{Q,d}(q) of a quiver with loops, from Hua's formula.

    sum_d A_d(q) X^d = (q - 1) Log sum_{pi} [ prod_{i->j} q^<pi^i,pi^j> ]
                         / [ prod_i q^<pi^i,pi^i> b_{pi^i}(1/q) ]  X^{|pi|}

pi runs over tuples of partitions (one per vertex), <l,m> = sum_k l'_k m'_k,
b_l(u) = prod_k prod_{j=1}^{m_k(l)} (1 - u^j), Log = plethystic logarithm.

No computer algebra: the right side is evaluated exactly (Fractions) at integer q0
and at q0^n for the Adams operations, and A_d is recovered by Lagrange interpolation
with two spare points as a check.  Standard library only.

A quiver is (loops, edges): loops[i] = number of loops at vertex i, edges[(i,j)] with
i < j = number of arrows between i and j (the orientation does not matter).
"""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product

@lru_cache(None)
def partitions(n, maxpart=None):
    if maxpart is None: maxpart = n
    if n == 0: return ((),)
    out = []
    for k in range(min(n, maxpart), 0, -1):
        for p in partitions(n - k, k):
            out.append((k,) + p)
    return tuple(out)

def conj(p):
    return tuple(sum(1 for x in p if x > k) for k in range(p[0])) if p else ()

def pair(l, m):
    a, b = conj(l), conj(m)
    return sum(x * y for x, y in zip(a, b))

def bfac(l, u):
    r = Fr(1)
    mult = {}
    for x in l: mult[x] = mult.get(x, 0) + 1
    for m in mult.values():
        for j in range(1, m + 1): r *= (1 - u ** j)
    return r

def smul(a, b, d):
    c = {}
    for ea, va in a.items():
        for eb, vb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            if all(x <= y for x, y in zip(e, d)):
                c[e] = c.get(e, 0) + va * vb
    return c

def slog(a, d):
    """log of a series with constant term 1, truncated at d."""
    zero = tuple(0 for _ in d)
    assert a[zero] == 1
    x = {e: v for e, v in a.items() if e != zero}
    out, pw, n = {}, {zero: Fr(1)}, 0
    tot = sum(d)
    for n in range(1, tot + 1):
        pw = smul(pw, x, d)
        for e, v in pw.items():
            out[e] = out.get(e, 0) + Fr((-1) ** (n + 1), n) * v
    return out

def mobius(n):
    r, p, m = 1, 2, n
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            r = -r
        p += 1
    if m > 1: r = -r
    return r

def hua_series(loops, edges, d, q):
    nv = len(d)
    lists = [[p for k in range(d[i] + 1) for p in partitions(k)] for i in range(nv)]
    s = {}
    u = Fr(1) / q
    for pi in product(*lists):
        e = tuple(sum(p) for p in pi)
        expo = 0
        for i in range(nv):
            expo += (loops[i] - 1) * pair(pi[i], pi[i])
        for (i, j), m in edges.items():
            expo += m * pair(pi[i], pi[j])
        val = Fr(q) ** expo
        for i in range(nv): val /= bfac(pi[i], u)
        s[e] = s.get(e, 0) + val
    return s

def kac_value(loops, edges, d, q0):
    d = tuple(d)
    tot = sum(d)
    res = Fr(0)
    g = 0
    for x in d:
        from math import gcd
        g = gcd(g, x)
    for n in range(1, tot + 1):
        if g % n: continue                      # psi_n contributes only if n | d
        if mobius(n) == 0: continue
        dn = tuple(x // n for x in d)
        ser = slog(hua_series(loops, edges, dn, q0 ** n), dn)
        res += Fr(mobius(n), n) * ser.get(dn, 0)
    return (q0 - 1) * res

def interpolate(xs, ys):
    """coefficients (low to high) of the polynomial through the points."""
    n = len(xs)
    coef = [Fr(0)] * n
    for i in range(n):
        num = [Fr(1)]
        den = Fr(1)
        for j in range(n):
            if j == i: continue
            num = [Fr(0)] + num
            for k in range(len(num) - 1): num[k] -= xs[j] * num[k + 1]
            den *= (xs[i] - xs[j])
        for k in range(len(num)): coef[k] += ys[i] * num[k] / den
    return coef

_cache = {}
def kac(loops, edges, d):
    """A_{Q,d}(q) as a list of integer coefficients, low to high."""
    key = (tuple(loops), tuple(sorted(edges.items())), tuple(d))
    if key in _cache: return _cache[key]
    nv = len(d)
    # degree = 1 - <d,d>_Euler form of Q
    deg = 1 - sum(d[i] * d[i] * (1 - loops[i]) for i in range(nv)) \
            + sum(m * d[i] * d[j] for (i, j), m in edges.items())
    if deg < 0:
        _cache[key] = [0]; return [0]
    xs = list(range(2, 2 + deg + 3))
    ys = [kac_value(loops, edges, d, x) for x in xs]
    coef = interpolate(xs[:deg + 1], ys[:deg + 1])
    for x, y in zip(xs[deg + 1:], ys[deg + 1:]):
        assert sum(c * x ** k for k, c in enumerate(coef)) == y, 'interpolation check failed'
    assert all(c.denominator == 1 for c in coef), coef
    out = [int(c) for c in coef]
    _cache[key] = out
    return out

def ev(poly, x):
    return sum(c * x ** k for k, c in enumerate(poly))

if __name__ == '__main__':
    fails = 0
    def check(msg, ok):
        global fails
        print(('ok   ' if ok else 'FAIL ') + msg)
        if not ok: fails += 1
    check('Jordan quiver, d=1..4: A = q', all(kac([1], {}, [n]) == [0, 1] for n in range(1, 5)))
    check('one vertex no loops, d=1: 1; d=2: 0', kac([0], {}, [1]) == [1] and ev(kac([0], {}, [2]), 3) == 0)
    check('Kronecker, d=(1,1): q+1', kac([0, 0], {(0, 1): 2}, [1, 1]) == [1, 1])
    check('Kronecker, d=(2,2): q+1 (imaginary root)', kac([0, 0], {(0, 1): 2}, [2, 2]) == [1, 1])
    check('Kronecker, d=(1,2): 1 (real root)', kac([0, 0], {(0, 1): 2}, [1, 2]) == [1])
    check('four parallel edges, d=(1,1): q^3+q^2+q+1', kac([0, 0], {(0, 1): 4}, [1, 1]) == [1, 1, 1, 1])
    check('doubled triangle with loops (0,4,1), d=(1,1,1): q^5 (q+1)^2 (q^2+2)',
          kac([0, 4, 1], {(0, 1): 2, (0, 2): 2, (1, 2): 2}, [1, 1, 1]) == [0, 0, 0, 0, 0, 2, 4, 3, 2, 1])
    check('two loops, d=2: q^5+q^3', kac([2], {}, [2]) == [0, 0, 0, 1, 0, 1])
    print('%d failed' % fails)
    raise SystemExit(1 if fails else 0)
