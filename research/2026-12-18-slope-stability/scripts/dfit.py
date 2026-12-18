"""Fit D_n(Phi) as exact polynomials in q from dcount at many primes (overdetermined: fit
degree d through d+1 primes, check the rest), then the slope local constants c_tau for SP2
(N = 4) as N(q)/|Sp4(F_q)| and their limits q -> 1.  Weights and class sizes are the closed
forms read off slope_local.py's output (checked here against it at p = 3, 5).  No sympy."""
from fractions import Fraction as Fr
from dcount import D
from dcache import load
CACHE = load()
from slope_local import punctual_quot

PR = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]

# polynomials: lists of Fractions, low degree first
def padd(a, b):
    r = [Fr(0)] * max(len(a), len(b))
    for i, x in enumerate(a): r[i] += x
    for i, x in enumerate(b): r[i] += x
    return trim(r)
def pmul(a, b):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return trim(r)
def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0: a.pop()
    return a
def pev(a, x):
    return sum(c * x**i for i, c in enumerate(a))
def pscale(a, s): return trim([x * s for x in a])
def interp(pts):
    res = [Fr(0)]
    for i, (xi, yi) in enumerate(pts):
        term = [Fr(yi)]
        for j, (xj, _) in enumerate(pts):
            if j != i:
                term = pmul(term, [Fr(-xj, xi - xj), Fr(1, xi - xj)])
        res = padd(res, term)
    return res
def fit(vals):
    pts = list(vals.items())
    for d in range(len(pts) - 1):   # at least one spare prime
        poly = interp(pts[:d + 1])
        if all(pev(poly, x) == y for x, y in pts):
            return poly
    raise RuntimeError('no fit with a spare prime')
def show(a):
    return ' + '.join(f'{c}q^{i}' for i, c in enumerate(a) if c)
def divq1(a):            # divide by (q - 1); returns quotient, remainder
    n = len(a) - 1; b = [Fr(0)] * n; r = a[n]
    for i in range(n - 1, -1, -1):
        b[i] = r; r = a[i] + r
    return trim(b) if b else [Fr(0)], r

JT = {'211': [2, 1, 1], '22': [2, 2], '4': [4]}
Dpol = {}
for nm, jt in JT.items():
    for n in (1, 2, 3):
        Dpol[nm, n] = fit({p: CACHE[f"{p}|{n}|{' '.join(map(str, jt))}"] for p in PR if f"{p}|{n}|{' '.join(map(str, jt))}" in CACHE})
        print('D', nm, n, ':', show(Dpol[nm, n]), '| q=1:', pev(Dpol[nm, n], 1))
for n in (1, 2, 3):
    Dpol['0', n] = fit({x: punctual_quot(4, x, n) for x in range(2, 30)})  # closed form, any integer q
    print('D 0', n, ':', show(Dpol['0', n]), '| q=1:', pev(Dpol['0', n], 1))
for p in (3, 5):
    for n in (1, 2, 3):
        assert D(p, n, [1, 1, 1, 1]) == punctual_quot(4, p, n)

Q = [Fr(0), Fr(1)]
def P(*c): return trim([Fr(x) for x in c])
L4 = P(1, 1, 1, 1)
W = {'0': padd(P(1), padd(pscale(L4, -1), pscale(pmul(L4, P(1, 1)), Fr(3, 8)))),
     '211': padd(P(1), padd(pscale(P(2, 2, 1), Fr(-1, 2)), pscale(P(1, 2, 1), Fr(3, 8)))),
     '22s': padd(P(1), padd(pscale(P(2, 3), Fr(-1, 2)), pscale(P(1, 3), Fr(3, 8)))),
     '22a': padd(P(1), padd(pscale(P(2, 1), Fr(-1, 2)), pscale(P(1, 1), Fr(3, 8)))),
     '4': P(Fr(3, 8))}
SP4 = pmul(P(0, 0, 0, 0, 1), pmul(P(-1, 0, 1), P(-1, 0, 0, 0, 1)))
SIZE = {'0': P(1), '211': P(-1, 0, 0, 0, 1),
        '22s': pscale(pmul(P(0, 1), pmul(P(-1, 0, 0, 0, 1), P(1, 1))), Fr(1, 2)),
        '22a': pscale(pmul(P(0, 1), pmul(P(-1, 0, 0, 0, 1), P(-1, 1))), Fr(1, 2)),
        '4': P(0, 0, 1, 0, -1, 0, -1, 0, 1)}  # |Sp4|/q^2 = q^2 (q^2-1)(q^4-1)
DK = {'0': '0', '211': '211', '22s': '22', '22a': '22', '4': '4'}
ENGINE = {(): (Fr(21, 640), Fr(49, 3744)), (1, 1): (Fr(3, 16), Fr(5, 24)), (2,): (Fr(-3, 64), Fr(-5, 144)),
          (1, 1, 1): (Fr(327, 16), Fr(1709, 24)), (2, 1): (Fr(411, 8), Fr(2657, 8)), (3,): (Fr(951, 8), Fr(8471, 6))}
LIM = {}
for tau in [(), (1,), (1, 1), (2,), (1, 1, 1), (2, 1), (3,)]:
    num = [Fr(0)]
    for cl in W:
        t = pmul(SIZE[cl], W[cl])
        for n in tau:
            t = pmul(t, Dpol[DK[cl], n])
        num = padd(num, t)
    vals = (pev(num, 3) / pev(SP4, 3), pev(num, 5) / pev(SP4, 5))
    if tau in ENGINE:
        assert vals == ENGINE[tau], (tau, vals, ENGINE[tau])
    n1, r1 = divq1(num); assert r1 == 0, ('pole of order 2', tau)
    n2, r2 = divq1(n1)
    # SP4 = q^4 (q-1)^2 (q+1)^2 (q^2+1): at q = 1 the rest is 8
    if r2 != 0:
        LIM[tau] = None; print('c', tau, 'has a simple pole at q = 1, residue', r2 / 8)
    else:
        LIM[tau] = pev(n2, 1) / 8; print('c', tau, 'q->1:', LIM[tau], '| p=3,5:', vals)
X3 = 2024 * LIM[(1, 1, 1)] + 552 * LIM[(2, 1)] + 24 * LIM[(3,)]
print('trivial-hull part of X3:', X3, ' plus hull strata 150 - 247 ->', X3 + 150 - 247)
print('X2 check:', 276 * LIM[(1, 1)] + 24 * LIM[(2,)], '+ 324/8 ->', 276 * LIM[(1, 1)] + 24 * LIM[(2,)] + Fr(324, 8))
