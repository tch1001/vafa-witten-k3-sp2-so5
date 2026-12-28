"""Formal Laurent series check, starting from the projected time trace."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions for the checks.")
N = 20
ONE = {0: F(1)}


def add(*terms):
    s = {}
    for scale, a in terms:
        for j, c in a.items():
            s[j] = s.get(j, 0) + c * scale
    return {j: c for j, c in s.items() if c}


def mul(a, b):
    s = {}
    for j, c in a.items():
        for k, d in b.items():
            if j + k <= N + 8:
                s[j+k] = s.get(j+k, 0) + c*d
    return {j: c for j, c in s.items() if c}


def power(a, n):
    s = ONE
    for _ in range(n):
        s = mul(s, a)
    return s


def check(a, b):
    assert all(a.get(i, 0) == b.get(i, 0) for i in set(a) | set(b) if i <= N)


def coeffs(a, start, end):
    return ' '.join(str(a.get(i, 0)) for i in range(start, end+1))


def euler(multiplicity, step=1, sign=1, size=N+8):
    """Product of (1 - sign*q^(step*j))^(-multiplicity) starting at j=1."""
    p = [1]+[0]*size
    for m in range(step, size+1, step):
        for _ in range(abs(multiplicity)):
            if multiplicity > 0:
                for i in range(m, size+1):
                    p[i] += sign*p[i-m]
            else:
                for i in range(size, m-1, -1):
                    p[i] -= sign*p[i-m]
    return {k: F(c) for k, c in enumerate(p) if c}


def shift(a, k):
    return {j+k: c for j, c in a.items()}


h = shift(euler(24, sign=-1, size=4*(N+8)+1), -1)
inv = shift(euler(-24, sign=-1), 1)
check(mul(h, inv), ONE)
H = {j: power(h if j > 0 else inv, abs(j)) for j in range(-3, 4)}


def project(d, r=0):
    return {(j-r)//d: c for j, c in h.items() if j % d == r}


p2, p3, p4 = (project(d) for d in (2, 3, 4))
h3 = {3*j: c for j, c in h.items()}
odd_sq = shift(power(project(2, 1), 2), 1)
check(add((1, odd_sq), (-1, power(p2, 2))), h)
check(p2, add((-24, ONE), (-2048, inv)))
check(p4, add((-24, ONE), (2048, mul(p2, inv))))
check(add((3, p3), (1, h3)), add((1, H[3]), (72, H[2]), (900, h)))

e = mul(inv, add((-1, p4), (F(1, 4), power(p2, 2))))
o = mul(inv, add((-1, p4), (F(1, 4), odd_sq)))
x = add((1, e), (F(1, 192), H[3]), (-F(1, 8), mul(h, p2)),
        (F(1, 2), p3), (F(1, 6), h3))


def laurent(s):
    """Extract the seven coefficients in h, then test all remaining q powers."""
    a = {}
    for j in range(3, -4, -1):
        a[j] = s.get(-j, F(0))
        s = add((1, s), (-a[j], H[j]))
    check(s, {})
    return a


def expand(a):
    return add(*[(c, H[j]) for j, c in a.items()])


M = ((1, 2098175, 2096128), (1, 1023, -1024), (1, -1025, 1024))


def exchange(v):
    return tuple({-j: F(4096)**j * sum(F(c, 2048)*u.get(j, 0)
                  for c, u in zip(row, v)) for j in range(-3, 4)} for row in M)


f = tuple(map(laurent, (x, e, o)))
g = exchange(f)
assert exchange(g) == f
for name, v in [('temporal', f), ('spatial', g)]:
    print(name)
    for label, s in zip('0eo', v):
        print(label, 'h^(-3..3)', coeffs(s, -3, 3))
    x, e, o = map(expand, v)
    check(add((1, o), (-1, e)), {0: F(1, 4)})
    print('relative zero sector k=0..5', coeffs(x, -3, 2))
    print('e / (o-e), q^1..q^3', coeffs(add((4, e)), 1, 3))
    assert (4*e[1], 4*e[2]) == ((672, 311040) if v == f else (1224, 422592))
    for p in (0, 12, 24):
        # Leading constants and monomials removed separately on each chart.
        norm = mul(euler(p), euler(24-p, step=2))
        assert norm.get(1, 0) == p
        print('eta(tau) exponent', -p, 'zero k=0..3', coeffs(mul(x, norm), -3, 0),
              'D k=3..5', coeffs(add((F(1, 4), norm)), 0, 2))
for even5 in (128256, 129408):
    ratio = (4*306, 4*(even5-4*42*306))
    print('geometry with e5 =', even5, 'e / (o-e)', ratio)
    assert ratio not in ((672, 311040), (1224, 422592))
print('Identities checked through q^%d. All checks passed.' % N)
