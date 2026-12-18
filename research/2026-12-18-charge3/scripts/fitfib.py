import json, re, sys
import sympy as sp
from fractions import Fraction as F
from fit import fit_poly, q
res = {}
for fn in sys.argv[1:]:
    for line in open(fn):
        if not line.startswith('FIB'): continue
        m = re.match(r'FIB (\d+) (\[.*?\]) (\d+) (\{.*\}) f0', line)
        tau, p, d = m.group(2), int(m.group(3)), json.loads(m.group(4))
        res.setdefault(tau, {})[p] = {g: F(v[0]) for g, v in d.items()}
for tau, byp in res.items():
    primes = sorted(byp); print('tau', tau, 'primes', primes)
    for g in byp[primes[0]]:
        P, deg = fit_poly([(p, byp[p][g]) for p in primes])
        print('  ', g, 'deg', deg, 'slack', len(primes) - 1 - (deg if deg is not None else 99), sp.factor(P) if P is not None else None)
