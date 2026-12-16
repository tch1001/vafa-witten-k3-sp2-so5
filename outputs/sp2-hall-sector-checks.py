"""Exact checks for the trivial-bundle Higgs Hall calculation.

These are rank-generating series at fixed instanton charge, not the desired
physical instanton q-series. The one-point model below is PROVISIONAL and
fails the physical SU(2) charge-one calibration. No third-party dependencies.
"""
from fractions import Fraction as F
from itertools import permutations
from math import factorial, prod
from pathlib import Path
import json

def mul(a, b, n):
    return [sum((a[j]*b[i-j] for j in range(i+1)), F(0))
            for i in range(n+1)]

def hall_direct(L, n):
    # a_j=[gl_j/GL_j], b_j=[sp_(2j)/Sp_(2j)].
    a = [F(1)] + [L**(j*(j+1)//2) /
          prod(L**i-1 for i in range(1,j+1)) for j in range(1,n+1)]
    b = [F(1)] + [L**(j*(j+1)) /
          prod(L**(2*i)-1 for i in range(1,j+1)) for j in range(1,n+1)]
    # Expand a^(-1/2) using exactly the Hall subtraction binomial coefficients.
    u = [F(0)] + a[1:]
    power = [F(1)] + [F(0)]*n
    inverse_root = power.copy()
    binomial = F(1)
    for j in range(1,n+1):
        power = mul(power,u,n)
        binomial *= (F(-1,2)-(j-1))/j
        inverse_root = [x+binomial*y for x,y in zip(inverse_root,power)]
    return mul(b,inverse_root,n), a, b, inverse_root

def hall_log(L, n):
    # log C = sum_{m>=1} t^m / (2m(1+L^(-m))).
    c = [F(1)]
    for j in range(1,n+1):
        c.append(sum((c[j-m]/(2*(1+L**(-m)))
                      for m in range(1,j+1)), F(0))/j)
    return c

def rising_quarter(n):
    c = [F(1)]
    for j in range(1,n+1):
        c.append(c[-1]*(F(1,4)+(j-1))/j)
    return c

def permutation_cycles(p):
    visited=set(); cycles=0
    for i in range(len(p)):
        if i in visited: continue
        cycles+=1; j=i
        while j not in visited:
            visited.add(j); j=p[j]
    return cycles

finite_checks=[]
for L in [F(2),F(3),F(5,4),F(7,3)]:
    direct,a,b,inv=hall_direct(L,8)
    assert direct == hall_log(L,8)
    assert direct[1] == L/(2*(L+1))
    assert direct[2] == L**2*(3*L**2+4*L+3)/(8*(L**2+1)*(L+1)**2)
    finite_checks.append(str(L))

limits = rising_quarter(12)
assert hall_log(F(1),12) == limits
weyl=[]
for n in range(1,8):
    # Signed permutations with every cycle negative are exactly the elliptic
    # Weyl elements. Summing their signs reduces the normalized sum to this.
    value=sum((F(1,4**permutation_cycles(p))
               for p in permutations(range(n))), F(0))/factorial(n)
    assert value == limits[n]
    weyl.append(str(value))

# Conditional one-point moment-map model. This is an audit of the proposed
# model's algebra, NOT a proof identifying it with the global K3 invariant.
onepoint=[F(24)]
for n in range(1,7):
    onepoint.append(onepoint[-1]*(F(-1,4)+(n-1))/n)
assert onepoint[1] == -6 and onepoint[2] == F(-9,4)

# A control calculation in the corresponding ordinary GL model:
# A0(t/L)/A0(t)=1-t, so the one-point logarithm only has ranks 0 and 1.
for L in [F(2),F(3)]:
    _,a,_,_=hall_direct(L,6)
    shifted=[a[i]*L**(-i) for i in range(7)]
    expected=[a[i]-(a[i-1] if i else 0) for i in range(7)]
    assert shifted == expected

out={
 'status':'Verified trivial-bundle Higgs Hall model; physical VW identification unresolved.',
 'variable':'t counts half the fundamental rank for Sp; it is NOT instanton q.',
 'zero_charge_model_by_symplectic_rank':{str(n):str(v) for n,v in enumerate(limits)},
 'sp2_zero_charge_hall_value':'5/32',
 'checks':{
   'direct_flag_sum_equals_log_formula_through_rank':8,
   'rational_L_values':finite_checks,
   'weyl_sum_checked_through_rank':7,
   'weyl_values':weyl,
   'rank_one_zero_charge_matches_SU2':True},
 'provisional_one_point_model':{
   'status':'WITHDRAWN as evidence for physical coefficients: direct local audit disagrees with this historical ansatz; see sp2-compactification-audit.html.',
   'rank_series':'24*(1-t)^(1/4)',
   'values_by_rank':{str(n):str(v) for n,v in enumerate(onepoint)},
   'physical_SU2_charge_one_coefficient':'0',
   'model_SU2_charge_one_coefficient':'-6',
   'physical_calibration_passed':False,
   'ordinary_GL_control_has_zero_rank_two_charge_one_term':True},
 'literature_comparison':{
   'Sp2_matrix_integral_D4_D6':'9/64',
   'Sp2_QM_bulk_index_N4_N8':'5/32',
   'difference':'1/64',
   'warning':'Neither is identified here with the compact K3 physical VW coefficient.'}
}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
