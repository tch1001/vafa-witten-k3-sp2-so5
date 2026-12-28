"""Exact coefficient checks for the conditional K3 cluster argument."""
from fractions import Fraction as F
from math import comb


def mul(a, b):
    return [sum(a[i] * b[n-i] for i in range(n+1))
            for n in range(min(len(a), len(b)))]


def div(a, b):
    assert b[0] == 1 and len(a) <= len(b)
    out = []
    for n, x in enumerate(a):
        out.append(x - sum(out[n-i] * b[i] for i in range(1, n+1)))
    return out


def product(sign, limit):
    out = [1] + [0]*limit
    for n in range(1, limit+1):
        factor = [0]*(limit+1)
        for j in range(limit//n+1):
            factor[n*j] = comb(23+j, j) * sign**j
        out = mul(out, factor)
    return out


def pretty(row):
    return ", ".join(map(str, row))


N = 20
g = product(1, 2*N+2)  # q G(q)
h = product(-1, N)     # q h(q)
assert mul(h, g) == [g[n//2] if n%2 == 0 else 0 for n in range(N+1)]
e = div(g[1::2], g)    # J_even / q
o = div(g[0::2], g)    # J_odd / sqrt(q)
assert e[:2] == [24, 2624] and o[:3] == [1, 300, 18126]
ce = [0] + [F(n, 4) for n in mul(h, mul(e, e))]
co = [F(n, 4) for n in mul(h, mul(o, o))]
assert ce[:3] == [0, 144, 28032] and co[0] == F(1, 4)
assert ce[1:N+1] == co[1:N+1]
print(f"Two-cluster even through q^2: {pretty(ce[:3])}")
print(f"Two-cluster odd through q^2:  {pretty(co[:3])}")
print(f"Difference 1/4 checked through q^{N}")

# q^3 times the temporal zero sector before adding any rank-three states.
h2, h3 = mul(h, h), mul(mul(h, h), h)
a = [F(h3[n], 192) + (F(h[n//3], 6) if n%3 == 0 else 0)
     for n in range(4)]
b = [0, 0] + [F(x, 8) for x in mul(h2, e)[:2]]
t = [x+y for x, y in zip(a, b)]
assert t == [F(11, 64), F(-3, 8), F(261, 16), -131]
print(f"Four singletons: {pretty(a)}")
print(f"2+1+1:           {pretty(b)}")
print(f"Sum before 3+1:  {pretty(t)}")

# Change basis to h powers by triangular elimination. The regular even
# sector of the temporal chart has no q^0 term.
u = div([1]+[0]*N, h)  # (1/h)/q
basis = [h3[:4], [0]+h2[:3], [0, 0]+h[:2]]
polars = []
for i, row in enumerate(basis):
    polars.append(t[i])
    t = [x - polars[-1]*y for x, y in zip(t, row)]
assert t == [0, 0, 0, 268] and polars == [F(11, 64), 12, 153]
print(f"Temporal h^3, h^2, h coefficients: {pretty(polars)}")
print(f"Temporal h^0 before 3+1: {t[-1]}")
solutions = []
for trace in range(-24, 25, 2):
    a3 = (t[-1] + F(trace, 2) - 256)/2048
    if (64*a3).denominator == 1:
        solutions.append((trace, a3))
assert solutions == [(-24, 0)]
assert sum((a[3], b[3], F(-24, 2))) == -143
print("With 24 states and spatial denominator dividing 64: trace = -24, a = 0")
s = [p * 4096**j / 2048 for j, p in enumerate(reversed(polars), 1)]
assert s == [306, 98304, 5767168]
s4, s5 = s[0], s[0]*u[1] + s[1]
assert (s4, s5) == (306, 105648)
print(f"Spatial u, u^2, u^3 coefficients: {pretty(s)}")
print(f"Spatial R through q^2 when a = 0: {pretty([4*s4, 4*s5])}")
assert 4*s5 - 307392 == 4*28800
