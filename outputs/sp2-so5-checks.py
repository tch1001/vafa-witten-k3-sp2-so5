"""Checks for the conditional B2/C2 K3 duality analysis; not computed VW invariants."""
import cmath
import json
from fractions import Fraction
from math import pi
from pathlib import Path

N_EVEN = 2**21 + 2**10 - 1
N_ODD = 2**21 - 2**10
A = [[1, N_EVEN, N_ODD], [1, 1023, -1024], [1, -1025, 1024]]
S = [[Fraction(x, 2048) for x in row] for row in A]

def mv(m, v):
    return [sum(a*b for a, b in zip(row, v)) for row in m]

assert [[sum(S[i][k]*S[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)] == [[int(i == j) for j in range(3)] for i in range(3)]

# The K3 mod-2 quadratic space is of plus type, hence isometric to 11
# hyperbolic planes. Enumerate it to independently verify the class sums.
rows = [[0,0,0] for _ in range(3)]
for a in range(2048):
    for b in range(2048):
        q = (a & b).bit_count() % 2
        col = 0 if a == b == 0 else (2 if q else 1)
        signs = [1, 1-2*(b & 1), 1-2*((a ^ b) & 1)]
        for i in range(3):
            rows[i][col] += signs[i]
assert rows == A

def eta(tau, terms=500):
    q = cmath.exp(2j*pi*tau)
    out = cmath.exp(2j*pi*tau/24)
    qn = q
    for _ in range(terms):
        out *= 1-qn
        qn *= q
    return out

def normfactor(tau):
    return eta(tau)**12 * eta(2*tau)**12

def h(tau):
    return (eta(tau)/eta(2*tau))**24

def candidate(tau, m):
    # An automatically covariant function, NOT identified with VW invariants.
    z = h(tau)
    a = [1,0,0]
    sa = mv(S, a)
    return [a[i]*z**m + float(sa[i])*(4096/z)**m for i in range(3)]

def rel(a,b):
    return abs(a-b)/max(1,abs(a),abs(b))

results = []
for tau in [0.3+0.8j, -0.2+1.1j, 0.1+0.55j, 0.45+0.9j]:
    wtau = -1/(2*tau)
    row = {'tau':str(tau),
           'eta_Fricke_error':rel(normfactor(wtau), 64*tau**12*normfactor(tau)),
           'hauptmodul_error':rel(h(wtau), 4096/h(tau))}
    for m in [1,2,3]:
        z = candidate(tau,m)
        lhs = candidate(wtau,m)
        rhs = mv(S,z)
        row[f'formal_m{m}_S_error'] = max(rel(x,y) for x,y in zip(lhs,rhs))
        row[f'formal_m{m}_T_error'] = max(rel(x,y) for x,y in zip(candidate(tau+1,m),z))
        # Wu symmetric normalization: physical Sp partition = Z_0/2;
        # adjoint partition = sum over individual flux sectors.
        sp_lhs = lhs[0]/(2*normfactor(wtau))
        so_rhs = (z[0]+N_EVEN*z[1]+N_ODD*z[2])/normfactor(tau)
        row[f'formal_m{m}_global_error'] = rel(sp_lhs, 2**(-18)*tau**(-12)*so_rhs)
    results.append(row)
assert max(v for r in results for k,v in r.items() if k.endswith('error')) < 1e-9

out = {'status':'conditional algebraic and numerical checks only; no VW coefficients computed',
       'flux_counts':[1,N_EVEN,N_ODD], 'S_numerator':A,'S_denominator':2048,
       'enumerated_fluxes':2**22,'S_squared':'identity exactly',
       'numerical_checks':results}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
