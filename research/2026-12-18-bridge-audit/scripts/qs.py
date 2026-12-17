"""Exact q-series helpers for the bridge audit (18 Dec 2026). Standard library only.

A series is a list of Fractions c[0..N-1] meaning sum c[n] q^n; leading q-powers are tracked by the caller.
"""
from fractions import Fraction as Fr

N = 16


def one(n=N):
    a = [Fr(0)] * n
    a[0] = Fr(1)
    return a


def mul(a, b):
    n = min(len(a), len(b))
    c = [Fr(0)] * n
    for i in range(n):
        x = a[i]
        if x:
            for j in range(n - i):
                y = b[j]
                if y:
                    c[i + j] += x * y
    return c


def add(a, b, cb=1):
    return [x + cb * y for x, y in zip(a, b)]


def scal(a, c):
    return [c * x for x in a]


def shift(a, k):
    """multiply by q^k, k >= 0"""
    return ([Fr(0)] * k + a)[:len(a)]


def powr(a, alpha):
    """a[0] == 1; any rational exponent"""
    assert a[0] == 1
    alpha = Fr(alpha)
    n = len(a)
    g = [Fr(0)] * n
    g[0] = Fr(1)
    for m in range(1, n):
        acc = Fr(0)
        for k in range(1, m + 1):
            acc += (alpha * k - (m - k)) * a[k] * g[m - k]
        g[m] = acc / m
    return g


def euler(step, power, n=N):
    """prod_{m>=1} (1 - q^(step m))^power, power rational"""
    base = one(n)
    for m in range(step, n, step):
        f = one(n)
        f[m] = Fr(-1)
        base = mul(base, f)
    return powr(base, power)


def eta_quot(exps, n=N):
    """exps = {level: exponent}; returns (leading exponent, series) of prod eta(level*tau)^exponent"""
    lead = sum(Fr(l) * Fr(e) / 24 for l, e in exps.items())
    s = one(n)
    for l, e in exps.items():
        if e:
            s = mul(s, euler(l, e, n))
    return lead, s


# level 2 building blocks (conventions of shift-derivation.md)
P1 = mul(euler(1, 12), euler(2, -12))          # h^(1/2) = q^(-1/2) P1
P1inv = powr(P1, -1)
PE = mul(euler(1, 12), euler(2, 12))           # E = q^(3/2) PE
TSER = add(add(mul(P1, P1), shift(one(), 1), 24), shift(mul(P1inv, P1inv), 2), 4096)   # t = q^-1 TSER
WSER = add(P1, shift(P1inv, 1), 64)            # psi_4^2 = q^(-1/2) WSER
VSER = add(P1, shift(P1inv, 1), -64)           # psi_2   = q^(-1/2) VSER

# the counts, charges 0..6 (weight 1 column of charge6-count.md; charge 3 from the repo's rule)
ODD = [Fr(0), Fr(0), Fr(0), Fr(1, 4), Fr(348), Fr(129561), Fr(19087936)]
EVEN = [Fr(0), Fr(0), Fr(0), Fr(0), Fr(306), Fr(128256), Fr(19032160)]
DIFF = [o - e for o, e in zip(ODD, EVEN)]
SUM = [o + e for o, e in zip(ODD, EVEN)]
X0 = [Fr(5, 32), Fr(0), Fr(15, 2), Fr(2400)]   # zero flux, unhalved, charges 0..3
NE = 2**21 + 2**10 - 1
NO = 2**21 - 2**10


def solve(A, b):
    """Solve square system exactly; returns None if singular."""
    n = len(A)
    M = [list(r) + [bb] for r, bb in zip(A, b)]
    for c in range(n):
        k = next((i for i in range(c, n) if M[i][c] != 0), None)
        if k is None:
            return None
        M[c], M[k] = M[k], M[c]
        x = M[c][c]
        M[c] = [y / x for y in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [u - f * v for u, v in zip(M[i], M[c])]
    return [M[i][n] for i in range(n)]
