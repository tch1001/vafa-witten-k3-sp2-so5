"""Mod-2 flux lattice of K3 and the charge-3 weight kappa.

Run:  python3 -I flux_lattice.py
Standard library only, exact arithmetic.

1. H^2(K3, Z) = U^3 + E8(-1)^2.  For v in H^2(K3, Z/2) put q2(v) = xi^2/2 mod 2
   (xi any integral lift).  Count classes with q2 = 0 ("even") and q2 = 1 ("odd"),
   and check the Gauss sums used in the duality matrix.
2. kappa = lim_{L->1} [ L^2/(L^2-1) - L/(2(L-1)) ] = 1/4, the repo's weight of the
   rigid bundle O^2 + G with symmetry group O(2), one orbit of isotropic-line flags.
"""
from fractions import Fraction
from itertools import product

# ---------- lattice part ----------
E8 = [[2, -1, 0, 0, 0, 0, 0, 0],
      [-1, 2, -1, 0, 0, 0, 0, 0],
      [0, -1, 2, -1, 0, 0, 0, -1],
      [0, 0, -1, 2, -1, 0, 0, 0],
      [0, 0, 0, -1, 2, -1, 0, 0],
      [0, 0, 0, 0, -1, 2, -1, 0],
      [0, 0, 0, 0, 0, -1, 2, 0],
      [0, 0, -1, 0, 0, 0, 0, 2]]
Uform = [[0, 1], [1, 0]]


def det(m):
    m = [[Fraction(x) for x in r] for r in m]
    n, d = len(m), Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c]), None)
        if p is None:
            return Fraction(0)
        if p != c:
            m[c], m[p] = m[p], m[c]
            d = -d
        d *= m[c][c]
        for r in range(c + 1, n):
            f = m[r][c] / m[c][c]
            m[r] = [a - f * b for a, b in zip(m[r], m[c])]
    return d


def table(gram):
    """For each v mod 2: (q2(v), v) with q2 = v.Gv/2 mod 2."""
    n = len(gram)
    out = {}
    for v in product((0, 1), repeat=n):
        sq = sum(gram[i][j] * v[i] * v[j] for i in range(n) for j in range(n))
        assert sq % 2 == 0
        out[v] = (sq // 2) % 2
    return out


def gauss(gram, tab):
    """Check sum_v (-1)^(q2(v) + u.v) = 2^(n/2) (-1)^(q2(u)) for every u."""
    n = len(gram)
    for u in tab:
        s = 0
        for v, qv in tab.items():
            pair = sum(gram[i][j] * u[i] * v[j] for i in range(n) for j in range(n)) % 2
            s += (-1) ** (qv + pair)
        assert s == 2 ** (n // 2) * (-1) ** tab[u], (u, s)
    return True


assert det(E8) == 1
tU, tE = table(Uform), table(E8)
assert gauss(Uform, tU) and gauss(E8, tE)
# counts (zeros, ones) of q2 on each block, then convolve over U^3 + E8^2
def zo(tab):
    z = sum(1 for x in tab.values() if x == 0)
    return (z, len(tab) - z)


def conv(a, b):
    return (a[0] * b[0] + a[1] * b[1], a[0] * b[1] + a[1] * b[0])


tot = (1, 0)
for blk in (zo(tU),) * 3 + (zo(tE),) * 2:
    tot = conv(tot, blk)
n_even_nonzero, n_odd = tot[0] - 1, tot[1]
print("block counts (q2=0, q2=1):  U", zo(tU), " E8", zo(tE))
print("H^2(K3, Z/2): classes with q2 = 0:", tot[0], " with q2 = 1:", tot[1])
print("even nonzero =", n_even_nonzero, "= 2^21 + 2^10 - 1:", n_even_nonzero == 2**21 + 2**10 - 1)
print("odd          =", n_odd, "= 2^21 - 2^10:", n_odd == 2**21 - 2**10)
assert n_even_nonzero == 2**21 + 2**10 - 1 and n_odd == 2**21 - 2**10
# Gauss sum on the full lattice is multiplicative over blocks: 2^(3 + 8) = 2^11.
print("Gauss sums hold blockwise, so sum_v (-1)^(q2(v)+u.v) = 2^11 (-1)^(q2(u)) on K3")

# ---------- kappa ----------
# rational functions in L as (num, den) coefficient lists, lowest degree first
def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def peval(a, x=1):
    return sum(c * x**i for i, c in enumerate(a))


def div_Lm1(a):
    """Divide by (L - 1), exact."""
    out, carry = [], Fraction(0)
    for c in reversed(a):
        carry = carry + c
        out.append(carry)
    assert out[-1] == 0
    return list(reversed(out[:-1]))


def limit_at_one(num, den):
    num, den = [Fraction(x) for x in num], [Fraction(x) for x in den]
    while peval(den) == 0:
        assert peval(num) == 0, "pole at L = 1"
        num, den = div_Lm1(num), div_Lm1(den)
    return peval(num) / peval(den)


def radd(x, y):
    return (padd(pmul(x[0], y[1]), pmul(y[0], x[1])), pmul(x[1], y[1]))


L = [0, 1]
first = ([0, 0, 1], [-1, 0, 1])                  # L^2/(L^2-1)   = [so_2 / O_2]
second = ([0, Fraction(-1, 2)], [-1, 1])         # -(1/2) L/(L-1) = -(1/2)[so_2 / C^*]
kappa = limit_at_one(*radd(first, second))
print("kappa = lim [ L^2/(L^2-1) - L/(2(L-1)) ] =", kappa)
assert kappa == Fraction(1, 4)
print("odd-flux total at charge 3: kappa * (2^21 - 2^10) =", kappa * n_odd)
assert kappa * n_odd == 524032
