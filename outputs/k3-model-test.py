"""Exact checks of the low-charge models in k3-model-test.html.
Python 3.9+, standard library. No analytic or geometric input is proved here.
"""
from fractions import Fraction as F
from math import comb
import json


def jet_at_one(fun, degree, order):
    """Exact Lagrange interpolation of the requested Taylor coefficient at 1."""
    total = F(0)
    for i in range(degree+1):
        terms = [F(1)]+[F(0)]*order
        for j in range(degree+1):
            if i != j:
                # For L=1+x the basis factor is (x-j)/(i-j).
                terms = [(-j * terms[m] + (terms[m-1] if m else 0))/(i-j)
                         for m in range(order+1)]
        total += fun(F(i+1))*terms[order]
    return total


def numerator(L, weighted):
    """Sp4 epsilon times [Sp4], a polynomial of degree at most 10."""
    lines = 1 + L + L**2 + L**3
    complete = lines * (L+1)
    if weighted:
        # Signed rank enumerators of symmetric matrices.
        h = [1, 2-L]
        for d in [2, 3, 4]:
            x = L**(d-1)
            h.append((1-(L-1)*x)*h[-1] + x*(x-1)*h[-2])
        gl2 = (L**2-1)*(L**2-L)
        group = h[4]
        line = h[3]+(L-1)*L**3*h[2]
        plane = h[2]+(L**4-1-gl2)*L**2*h[1]+gl2*L**3
        borel = h[2]+(L**3-1-L*(L-1)**2)*L**2*h[1]+L**4*(L-1)**2
    else:
        group, line, plane, borel = L**10, L**7, L**7, L**6
    return group - F(1, 2)*lines*(line+plane) + F(3, 8)*complete*borel


def regularized_sp4(weighted):
    jets = [jet_at_one(lambda L: numerator(L, weighted), 10, k) for k in range(3)]
    assert jets[:2] == [0, 0]
    # [Sp4] = L^4 (L²-1)(L⁴-1) = 8 (L-1)² + ...
    return jets[2]/8


def geometric_inputs():
    # Göttsche product through k=3
    e = 24
    hilb3 = comb(e+2, 3) + e*e + e
    assert hilb3 == 3200
    # SL2 flag integrals on zero, nonzero nilpotent and invertible sets
    # (before any Behrend weight)
    zero, nil, invertible = F(-1,4), F(1,2), F(0)
    rank_one_0 = zero + nil + invertible
    rank_one_2 = 0 + e*zero + e*3*F(1,2)
    assert (rank_one_0, rank_one_2) == (F(1,4), 30)
    c0 = regularized_sp4(False)
    # Binomial flag shuffle for a plane and its two complete flags.
    assert -F(1,2)+2*F(3,8) == F(1,4)
    c2 = rank_one_0*rank_one_2
    split = 3*zero + 2*nil + invertible
    nonsplit = F(1,2)
    c3 = hilb3*(split+nonsplit)
    assert (c0, c2, c3) == (F(5,32), F(15,2), 2400)
    bu1 = e*(zero - nil + invertible)
    bu2 = e*regularized_sp4(True)
    assert (bu1, bu2) == (-18, F(-9,4))
    return [c0, 0, c2, c3], [bu1, bu2]


def vector_model():
    # L-series for the oriented O4 block of the liftable vector-sheaf model.
    # Use the denominator 8 L² (L²-1)(L⁴-1), leading term 64 (L-1)².
    def numerator_o4(L, only_zero):
        u = 0 if only_zero else 1
        x = (L+1)**2*(L*L+1)
        y = (L+1)*(L*L+1)
        return (8*L**(2+6*u) - 4*(L**(1+4*u)+L**(5*u))*y + 3*L**(4*u)*x)
    def o4(only_zero):
        a,b,c = [jet_at_one(lambda t:numerator_o4(t,only_zero),8,j)
                 for j in range(3)]
        assert a == b == 0
        return c/64
    assert o4(False) == F(5,32)
    assert o4(True) == F(-3,32)
    rank4 = F(3,8)-F(1,2)*(F(1,2)+1)+F(3,8)
    rank2 = o4(False)-o4(True)-rank4
    assert (rank2,rank4)==(F(1,4),0)
    hilb2 = 24 + comb(25,2)
    term4 = hilb2*(-o4(True)+0*rank2+rank4)
    term3a = -F(24*23+48,8)
    term3b = -F(comb(24,2)+48,8)
    term22 = F(24,16)*(-3)
    assert 8*(term4+term3a+term3b)==-681
    assert term4+term3a+term3b+term22 == F(-717,8)
    return dict(extra_half_charge=24*o4(False),
                charge_one_terms=[term4,term3a,term3b,term22],
                charge_one=term4+term3a+term3b+term22)


def check():
    x, point = geometric_inputs()
    # Count odd classes by adjoining eleven hyperbolic planes over F_2.
    even, odd = 1, 0
    for _ in range(11):
        even, odd = 3*even+odd, even+3*odd
    assert even + odd == 2**22 and odd == 2096128
    nonzero = odd*F(1,4)
    # Derive the four weights afresh from the first three product coefficients.
    p = [1, 0, 0, 0]
    d = [1, 0, 0, 0]
    for m in (1, 2, 3):
        for j in range(1, 3//m+1):
            d[m*j] += 24*m*(-1)**(j-1)
        for step in (m, 2*m):
            p = [sum(p[i-step*j]*comb(12,j)*(-1)**j
                     for j in range(i//step+1)) for i in range(4)]
    weights = [sum(d[j]*p[i-j] for j in range(i+1)) for i in range(3,-1,-1)]
    assert weights == [872, -222, 12, 1]
    def ell(c):
        return sum(i*j for i,j in zip(weights,c))
    a = [F(j)/2 for j in x]
    b = x.copy()
    b[3] += nonzero
    target = nonzero / 2047
    required3 = target - ell(x[:3])
    assert required3 == F(119,4) and x[3] != required3
    assert ell(b)-4096*ell(a) == 2047*(required3-x[3])
    assert ell(x) == F(10505,4)
    return dict(strict_Sp2_zero_sector=x, liftable_vector=vector_model(), complex_model_charge_one_Sp1_Sp2=point,
                odd_fluxes=odd, sum_nonzero_fluxes_at_3=nonzero, weights=weights,
                target_if_common_zero_sector=target, direct_linear_combination=ell(x),
                required_charge_three=required3, direct_charge_three=x[3],
                charge_three_difference=x[3]-required3,
                global_residual=ell(b)-4096*ell(a))


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, default=str))
