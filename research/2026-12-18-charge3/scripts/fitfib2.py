import json, re, sys
import sympy as sp
from fractions import Fraction as F
from fit import fit_poly, q
res = {}
for fn in sys.argv[1:]:
    for line in open(fn):
        m = re.match(r'FIB (\d+) (\[.*?\]) (\d+) (\{.*\}) f211 (\w+)', line)
        if not m: continue
        tau, p, d, cl = m.group(2), int(m.group(3)), json.loads(m.group(4)), m.group(5)
        res.setdefault((tau, cl), {})[p] = {g: F(v[0]) for g, v in d.items()}
for key, byp in res.items():
    primes = sorted(byp); print(key, 'primes', primes)
    for g in byp[primes[0]]:
        P, deg = fit_poly([(p, byp[p][g]) for p in primes])
        print('  ', g, 'deg', deg, 'slack', len(primes) - 1 - deg if deg is not None else None, sp.factor(P) if P is not None else None)
