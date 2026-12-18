"""K8 (four single boxes of four colours): exact weighted count of {l = 1} by Moebius inversion over set partitions."""
import itertools, sys
from fractions import Fraction
from math import factorial
from cl import Point, NONISO
import run4  # noqa  (only for PTS)
def set_partitions(s):
    if not s: yield []; return
    first, rest = s[0], s[1:]
    for part in set_partitions(rest):
        for i in range(len(part)): yield part[:i] + [[first] + part[i]] + part[i+1:]
        yield [[first]] + part
def refines(a, b):  # a finer than b
    return all(any(set(x) <= set(y) for y in b) for x in a)
def mu(a, b):  # Moebius function on the partition lattice, a <= b
    r = 1
    for y in b:
        n = sum(1 for x in a if set(x) <= set(y))
        r *= (-1)**(n-1) * factorial(n-1)
    return r
def wclust(B):
    if len(B) == 1: return 1
    if len(B) == 2: return 1 if frozenset(B) in NONISO else 2
    if len(B) == 3: return 3
    return None
def poly(alpha, beta, p=None):
    """weighted count as {exponent: coeff}"""
    parts = list(set_partitions([0,1,2,3]))
    def cons(rho):
        if len(rho) < 2: return False
        n = [len(B) for B in rho]; a = [sum(alpha[c] for c in B) for B in rho]; b = [sum(beta[c] for c in B) for B in rho]
        def prop(v):  # v proportional to n ?
            return all(((v[i]*n[0] - v[0]*n[i]) % p if p else (v[i]*n[0] - v[0]*n[i])) == 0 for i in range(len(n)))
        return not (prop(a) and prop(b))
    P = {}
    for pi in parts:
        if len(pi) == 1: continue
        w = 1
        for B in pi: w *= wclust(B)
        for rho in parts:
            if refines(pi, rho) and cons(rho):
                e = 2*len(rho) - 3
                P[e] = P.get(e, 0) + w * mu(pi, rho)
    return P
if __name__ == '__main__':
    pt = run4.PTS['K8']().setup(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    alpha = {c: 0 for c in range(4)}; beta = {c: 0 for c in range(4)}
    for (c, v), a in pt.lcoef.items(): (alpha if v == 'x0' else beta)[c] = a
    print('l:', alpha, beta)
    P = poly(alpha, beta); print('P(q) =', sorted(P.items()), ' P(1) =', sum(P.values()))
    for p in (7, 11):
        Pp = poly(alpha, beta, p); val = sum(c * p**e for e, c in Pp.items())
        cnt, n = pt.count(p)
        print(f'p={p}: formula {val}, count {cnt}')
