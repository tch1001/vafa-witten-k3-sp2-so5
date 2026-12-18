import sys
from su2 import *
from fit import *
k = int(sys.argv[1]); primes = [int(x) for x in sys.argv[2:]]
e = 24
from math import comb, factorial
def conf(tau):
    from collections import Counter
    m = len(tau); c = 1
    for i in range(m): c *= (e - i)
    for v in Counter(tau).values(): c //= factorial(v)
    return c
X = 0
for tau in TAUS[k]:
    vals = {}
    for p in primes:
        G, nil, ss = su2_classes(p)
        vals[p] = [f_full(p, 2, k, tau, Phi) for Phi, _ in nil]
    polys = []
    for i in range(3):
        P, d = fit_poly([(p, vals[p][i]) for p in primes])
        polys.append(P); print(tau, 'class', i, 'deg', d, P)
    Gq = q * (q**2 - 1)
    R = (polys[0] + (q**2 - 1) / 2 * (polys[1] + polys[2])) / Gq
    lim = sp.limit(sp.simplify(R), q, 1)
    print(tau, 'R =', sp.factor(R), ' limit', lim, ' chi(conf)', conf(tau))
    X += conf(tau) * lim
print('X_%d =' % k, X)
