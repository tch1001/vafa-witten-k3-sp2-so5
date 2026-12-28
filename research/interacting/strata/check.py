"""Two small-length defect calculations, using exact arithmetic and no interpolation."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parents[1]/'2026-12-18-charge6/output/charge6_total.out.txt'


def rows(q):
    for k in range(4):
        for tail in product(range(q), repeat=3-k):
            yield (0,)*k + (1,) + tail


def planes(q):
    for i, j in combinations(range(4), 2):
        indices = [(0, k) for k in range(i+1, 4) if k != j] + [(1, k) for k in range(j+1, 4)]
        for values in product(range(q), repeat=len(indices)):
            mat = [[0]*4, [0]*4]
            mat[0][i] = mat[1][j] = 1
            for (a, k), v in zip(indices, values):
                mat[a][k] = v
            yield mat


def jets(q):
    for r in rows(q):
        i = r.index(1)
        for v in product(range(q), repeat=3):
            yield r, v[:i] + (0,) + v[i:]


def counts(q):
    """Columns are split semistable count, split flags, nonsplit count.
    Both nonsplit isotropic lines are conjugate. No rational destabilizer is possible.
    The determinant-zero condition works in any basis of the multiplicity plane.
    """
    n = Counter()
    def record(kind, cut, a, b):
        for use in range(1 + int(cut)):
            n[kind, use, 2] += 1
            if a and b:
                n[kind, use, 0] += 1
                if kind != 'one':
                    n[kind, use, 1] += int(a == 1) + int(b == 1)

    def det(u):
        return (u[0]*u[3] - u[1]*u[2]) % q

    def mixed(u, v):
        return (u[0]*v[3]+v[0]*u[3]-u[1]*v[2]-v[1]*u[2]) % q

    def rank(u, v):
        return 2 if (u[0]*v[1]-u[1]*v[0]) % q else int(any(u) or any(v))

    def length(u, v):
        return 2 if any(u) else int(any(v))

    simple = [(det(u) == 0, int(any(u[:2])), int(any(u[2:]))) for u in rows(q)]
    for c, a, b in simple:
        record('one', c, a, b)
        for d, i, j in simple:
            record('pair', c and d, a+i, b+j)
    for u, v in planes(q):
        record('plane', not (det(u) or det(v) or mixed(u, v)),
               rank(u[:2], v[:2]), rank(u[2:], v[2:]))
    for u, v in jets(q):
        record('jet', not (det(u) or mixed(u, v)),
               length(u[:2], v[:2]), length(u[2:], v[2:]))
    return {(s, i): tuple(n[s, i, k] for k in range(3)) for s in KINDS for i in (0, 1)}


KINDS = ('one', 'pair', 'plane', 'jet')


def formulas(q, cut):
    a, b = q+1, q-1
    p = a*a if cut else a*(q*q+1)
    g = 2*a if cut else (q*q+1)*(q*q+q+1)
    dim = 2 if cut else 3
    jets_all = p*q**dim
    return {
        'one': (p-2*a, 0, p),
        'pair': (p*p-2*a*a, 4*a*(p-a), p*p),
        'plane': (g-2, 2*a if cut else 2*q*a*a, g),
        'jet': (jets_all-2*a*q, 2*a*(q**dim-q), jets_all),
    }


def cancel(q, cut):
    """Values of (N_plus - flags/2)/(q-1), after polynomial division."""
    a = q+1
    p = a*a if cut else a*(q*q+1)
    return (a, p*a, 1, a*(q*q+q)) if cut else (
        a*a, p*a*a, (q+1)*(q*q+1), a*a*(q**3+q))


for p in [3, 5, 7]:
    direct = counts(p)
    for cut in (0, 1):
        for s, expected in formulas(p, cut).items():
            assert direct[s, cut] == expected, (p, cut, s)
print('Direct counts agree for both forms of O(2) at primes 3, 5, 7.')
# Each polynomial has degree <= 6, hence seven evaluations prove equality.
for q in range(1, 8):
    for cut in (0, 1):
        for s, v in zip(KINDS, cancel(q, cut)):
            n, f, _ = formulas(q, cut)[s]
            assert 2*n-f == 2*(q-1)*v


def limit(cut):
    return tuple(F(v, 2) + F(formulas(1, cut)[s][2], 4) for s, v in zip(KINDS, cancel(1, cut)))


raw, new = limit(0), limit(1)
print('Lengths 1, 1+1, k^2, jet per direction')
for name, result in [('audited', raw), ('restricted', new)]:
    print(name, *result)
assert raw == (3, 12, F(7, 2), 5) and new == (2, 8, F(3, 2), 3)

# Sum the checked-in strata independently of their printed totals.
strata = {}
for line in AUDIT.read_text().splitlines():
    if line.startswith(('odd flux class:', 'even flux class:')):
        parity = line.split()[0]
    if re.fullmatch(' charge [456]', line):
        section = strata[parity, int(line[-1])] = []
    if re.fullmatch(r'   .+\s+\d+', line) and 'total' not in line:
        section.append((line.strip().startswith('X (x) W,'), int(line.split()[-1])))


def mass(i, k, doubled=False):
    return sum(x for d, x in strata[i, k] if d or not doubled)


x, pairs = 24, comb(24, 2)
one = x*(raw[0]-new[0])
two = pairs*(raw[1]-new[1]) + x*(raw[2]-new[2]+2*(raw[3]-new[3]))
assert mass('odd', 4, True) == x*raw[0] and mass('even', 5, True) == x*x*raw[0]
assert mass('odd', 5, True) == 69 + pairs*raw[1] + x*(raw[2]+2*raw[3])
assert mass('even', 6, True) == 512 + x*(mass('odd', 5, True)-69)
o4, e4, o5, e5, e6 = (mass(p, k) for k, p in [(4,'odd'),(4,'even'),(5,'odd'),(5,'even'),(6,'even')])
assert (o4,e4,o5,e5,e6) == (348,306,129561,128256,19032160)
# Spatial g = 306u + 98304u^2 + 5767168u^3, u = q prod (1+q^n)^24.
t1 = 306
t2 = 306*x+98304
t3 = 306*(pairs+x)+2*x*98304+5767168
assert e4 == t1 and e5-4*t1*(o4-e4) == 76848
o4 -= one
e5 -= x*one
d4 = o4-e4
print('Restricted odd4, even5, D4:', o4, e5, d4)
assert e5-4*t1*d4 == t2 == 105648
print('Second test:', t2)
residual = lambda c: e6-x*c-4*t1*(o5-c-e5)-4*t2*d4-t3
required = F(-residual(0), 4*t1-x)
print('Removed per hull at two defects, needed:', two, required)
print('Restricted odd5, even6, D5:', o5-two, e6-x*two, o5-two-e5)
print('Third test, target, excess:', t3+residual(two), t3, residual(two))
assert (two, required, residual(two)) == (1248, 1212, 43200)
needed = (required-pairs*(raw[1]-new[1]))/x
print('Required deletion per punctual length-two defect:', needed)
assert needed == F(9, 2)
