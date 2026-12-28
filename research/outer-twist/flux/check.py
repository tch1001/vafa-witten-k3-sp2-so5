"""Exact checks for the finite flux, two cusps and coefficient obstructions.

Run with python3 -I research/outer-twist/flux/check.py. Only the standard
library is used. The sewing and analytic hypotheses are stated in README.md.
"""

from fractions import Fraction as F
from itertools import product
from math import factorial, prod

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

# Local coefficients. The signs are monodromies, not phases of a trace.
A, B, C = (1, -1), (-1, 1), (-1, -1)


def orbit(rho, xy):
    return frozenset(tuple((x + (s - 1) * j) % 4 for x, s in zip(xy, rho))
                     for j in range(4))


def label(rho, v, w):
    return {A: (2*v, w), B: (w, 2*v), C: (w, w+2*v)}[rho]


def check_torus():
    pairs = list(product(range(2), repeat=2))
    for rho in (A, B, C):
        a, b = rho
        cocycles = {(x, y) for x, y in product(range(4), repeat=2)
                    if ((1-b)*x - (1-a)*y) % 4 == 0}
        classes = {orbit(rho, xy) for xy in cocycles}
        assert len(cocycles) == 8 and len(classes) == 4
        assert classes == {orbit(rho, label(rho, *vw)) for vw in pairs}
        for v, w in pairs:
            for x, y in orbit(rho, label(rho, v, w)):
                # S sends (a,b) cycles to (b,-a), T sends them to (a,a+b).
                assert (y, (-a*x) % 4) in orbit((b,a), label((b,a), v,w))
                assert (x, (x + a*y) % 4) in orbit((a,a*b), label((a,a*b), v,w))
                for vv, ww in pairs:
                    for xx, yy in orbit(rho, label(rho, vv, ww)):
                        # Cup product evaluated on [a|b]-[b|a], in quarters.
                        assert 3*(x*a*yy-y*b*xx) % 4 == 2*((v*ww-w*vv) % 2)
    print("Twisted torus A, B, C: 4 classes each. S, T and the mixed cup product pass.")


def check_lattice():
    # D3 coordinates in units of 1/2, with the first two coordinates retained.
    for a, b in product(range(-8, 9), repeat=2):
        if (a+b) % 2 == 0:
            v = a % 2
            r, s = (a+b)//2, (a-b)//2
            assert (r+s) % 2 == v and r-s == b
            assert 2*(r*r+s*s) == a*a+b*b
        r, s = a, b
        x, y = r+s, r-s
        assert x % 2 == y % 2 and (x+y, x-y) == (2*r, 2*s)
    # Verify the cross terms too, for tensoring with any real metric.
    for a, b, c, d in product(range(-2, 3), repeat=4):
        assert (a+b)*(c+d)+(a-b)*(c-d) == 2*(a*c+b*d)
    print("D3 zero-mode change of variables: inverse, congruence and doubled form pass.")


def check_theta_characteristics():
    # One hyperbolic plane. The formulas tensor over the 11 planes of K3 mod 2.
    V = range(4)
    pairs = list(product(V, repeat=2))
    q = lambda x: (x & 1)*(x >> 1)
    dot = lambda x, y: q(x^y) ^ q(x) ^ q(y)
    vec_a = [[int(x == y == v) for x, y in pairs] for v in V]
    vec_b = [[int(x^y == v) for x, y in pairs] for v in V]
    def t(row):
        return [z*(-1)**(q(x)+q(y)) for z, (x,y) in zip(row, pairs)]
    def s(row):
        return [F(sum(z*(-1)**(dot(x,u)+dot(y,v))
                      for z, (x,y) in zip(row,pairs)), 4) for u,v in pairs]
    def transform(v, rows):
        return [sum((-1)**dot(v,w)*rows[w][i] for w in V) for i in range(16)]
    for v in V:
        a, b = vec_a[v], vec_b[v]
        c = t(b)
        assert t(a) == a and t(c) == b and s(c) == c
        assert s(a) == [F(z,4) for z in transform(v,vec_b)]
        assert s(b) == transform(v,vec_a)
        for row in (a, b, c):
            assert s(s(row)) == row and s(t(s(t(s(t(row)))))) == row
    print("Poisson S and T on three characteristics: exact hyperbolic-plane checks pass.")


def check_k3():
    # Direct finite calculation in U^3 + E8(-1)^2, independent of the Arf label.
    u = lambda v: v[0]*v[1]
    e8 = lambda v: (sum(v)+sum(v[i]*v[i+1] for i in range(6))+v[2]*v[7]) % 2
    gauss = lambda n, q: sum((-1)**q(v) for v in product(range(2),repeat=n))
    g = gauss(2,u)**3 * gauss(8,e8)**2
    N = 2**22
    assert g == 2**11 and g*g == N
    ne, no = (N+g)//2-1, (N-g)//2
    rows = [[1,ne,no], [1,g//2-1,-g//2], [1,-g//2-1,g//2]]
    assert [[sum(a*b for a,b in zip(row,col)) for col in zip(*rows)]
            for row in rows] == [[N*int(i==j) for j in range(3)] for i in range(3)]
    assert [a-b for a,b in zip(rows[2], rows[1])] == [0,-g,g]
    print("K3 Gauss sum", g, "and unnormalized Fourier rows",rows)


# Formal series with constant coefficient first. All operations truncate at q^4.
LENGTH = 5
ONE = [F(1)] + [F(0)]*(LENGTH-1)


def mul(a, b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(LENGTH)]


def choose(x, n):
    return prod(F(x)-i for i in range(n))/F(factorial(n))


def power_unit(a, exponent):
    assert a[0] == 1
    y = [F(0)] + a[1:]
    out, term = ONE[:], ONE[:]
    for i in range(1, LENGTH):
        term = mul(term, y)
        out = [x+choose(exponent,i)*z for x,z in zip(out,term)]
    return out


def eta_unit(p):
    # E_p stripped of its leading power q^(2-p/24).
    out = ONE[:]
    for k in range(1, LENGTH):
        factor = ONE[:]
        factor[k] = -1
        out = mul(out,power_unit(factor, p if k%2 else 24))
    return out


def hauptmodul():
    # u/q = product (1+q^n)^24
    out = ONE[:]
    for k in range(1, LENGTH):
        factor = ONE[:]
        factor[k] = 1
        out = mul(out,power_unit(factor,24))
    return out


V = hauptmodul()
U = [F(0)] + V[:-1]
R2 = [F(1)] + [64*x for x in U[1:]]
DLOG = [a+b for a,b in zip(ONE, mul([i*x for i,x in enumerate(V)], power_unit(V,-1)))]
assert V == [1,24,300,2624,18126] and DLOG == [1,24,24,96,24]

# Source for these four nonzero charges: ../../2026-12-18-charge7/charge7-count.md
ODD = [F(1,4),348,129561,19087936,F(3198320073,2)]
EVEN = [0,306,128256,19032160,1598375424]
D4 = [4*(x-y) for x,y in zip(ODD,EVEN)]
assert D4 == [1,168,5220,223104,3138450]


def check_gap():
    for p in (0,12,24,48,-24,168,360,-1128):
        pred = power_unit(eta_unit(p),-1)
        assert pred[:3] == [1,p,24+p*(p+1)//2]
        print("p = %5s, shifts (%s, %s), D(3..5) = %s" %
              (p, 5-F(p,24), 4+F(p,24), ", ".join(str(x/4) for x in pred[:3])))
    assert power_unit(eta_unit(12),-1)[:4] == [1,12,102,664]
    assert power_unit(eta_unit(24),-1) == [1,24,324,3200,25650]
    assert power_unit(eta_unit(0),-1) == [1,0,24,0,324]
    # A constant term in u, for q^-3 times a power series, is [q^3] f dlog(u)/dlog(q).
    for p in (0,1,12,24,-24,F(1,3),168):
        coeff = mul(eta_unit(p), DLOG)
        assert coeff[:4] == [1,24-p,choose(p,2)-24*p,
                             -choose(p,3)+24*choose(p,2)-p-480]
    x = [F(5,32),0,F(15,2),F(119,4),0]
    assert mul(mul(x,eta_unit(12)),DLOG)[3] == 1024*F(1,4)
    print("Two-cusp constant-term identity: X_A(3) = 119/4 with the stated lower inputs.")


def check_ratios():
    # Direct series division and a second test by cross multiplication.
    # EVEN starts at q, so its quotient through q^4 is independent of D(7).
    for d7 in (0, D4[4], -123):
        denominator = [F(x,4) for x in D4[:4]] + [F(d7,4)]
        ratio = mul(EVEN, power_unit([4*x for x in denominator],-1))
        ratio = [4*x for x in ratio]
        assert ratio == [0,1224,307392,18097504,1475455488]
        assert mul(denominator,ratio) == EVEN
        coeff = [mul(mul(ratio,DLOG),power_unit(V,-n))[n] for n in range(5)]
        assert all(isinstance(c,F) for c in coeff)
        assert coeff == [0,1224,278016,4385536,829538304]
        cubic = [0]*LENGTH
        u_power = ONE[:]
        for n in range(1,4):
            u_power = mul(u_power,U)
            cubic = [x+coeff[n]*y for x,y in zip(cubic,u_power)]
        implied = mul(cubic,denominator)
        assert implied[:4] == EVEN[:4] and implied[4] == 1390990848
        assert implied[4]+coeff[4]/4 == EVEN[4]
    print("R=e/D in u, degrees 1..4:", ", ".join(str(x) for x in coeff[1:]))
    print("A cubic would require e(7) = 1390990848. Recorded e(7) = 1598375424.")
    # Y=(X-e)/D. Compare the logarithmic residue with direct Laurent subtraction.
    # The first four coefficients of q^3 Y do not involve e(4) or higher.
    for x3 in (0,F(119,4),2400,417376):
        x = [F(5,32),0,F(15,2),x3,0]
        y = [4*z for z in mul(x,power_unit(D4,-1))]
        y0 = mul(y,DLOG)[3]
        assert y0 == 4*x3-1668480
        residual = y[:]
        for j in range(3):
            unit = power_unit(V,j-3)
            term = [0]*j + unit[:LENGTH-j]
            residual = [a-residual[j]*b for a,b in zip(residual,term)]
        assert residual[3] == y0
        assert (y0 == 1024) == (x3 == 417376)
    print("Constant part of Y in u = 4 X3 - 1668480. The isolated condition gives 417376.")


def obstruction(n, p, delta, data):
    # [u^n] by changing the residue variable, checked again by triangular elimination.
    series = mul(mul(data,eta_unit(p)),power_unit(R2,F(-delta,2)))
    coefficient = mul(mul(series,DLOG),power_unit(V,-n))[n]
    basis = ONE[:]
    for i in range(n+1):
        c = series[i]
        series = [a-c*b for a,b in zip(series,basis)]
        basis = mul(basis,U)
    assert c == coefficient and all(x == 0 for x in series[:n+1])
    return coefficient


def polynomial(n, delta, data, scale):
    # Degree <= n by the generalized binomial theorem. Use Newton interpolation.
    samples = [scale*obstruction(n,p,delta,data) for p in range(n+1)]
    coeff = [F(0)]*(n+1)
    falling = ONE[:]
    for i in range(n+1):
        for j in range(n+1):
            coeff[j] += samples[0]*falling[j]/factorial(i)
        falling = mul(falling,[-i,1,0,0,0])
        samples = [x-y for x,y in zip(samples[1:],samples)]
    assert all(c.denominator == 1 for c in coeff)
    for p in (-24,12,24,F(1,3)):
        assert sum(x*p**j for j,x in enumerate(coeff)) == scale*obstruction(n,p,delta,data)
    while coeff and not coeff[-1]:
        coeff.pop()
    return [int(c) for c in coeff]


def no_common_root(a, b, prime):
    # A nonzero resultant modulo a prime proves it is nonzero over Q.
    assert a[-1] % prime and b[-1] % prime
    a,b = [x%prime for x in a], [x%prime for x in b]
    while b:
        while len(a) >= len(b):
            m = a[-1]*pow(b[-1],-1,prime) % prime
            d = len(a)-len(b)
            for i,x in enumerate(b):
                a[i+d] = (a[i+d]-m*x) % prime
            while a and a[-1] == 0:
                a.pop()
        a,b = b,a
    assert len(a) == 1 and a[0]


def check_obstructions():
    print("Polynomials in p, ascending coefficient order. Scales n! on 4D, (n-1)! on even.")
    for n in (2,3,4):
        for delta in (0,1):
            a = polynomial(n,delta,D4,factorial(n))
            b = polynomial(n,delta,EVEN,factorial(n-1))
            no_common_root(a,b,13)
            print("n = %s, delta = %s, gcd mod 13 is 1:" % (n,delta), a,b)
            if (n,delta) == (4,0):
                assert a == [-166028976,-4561782,-54253,-390,1]
                assert b == [6*x for x in [506996544,-10541584,53265,-51]]
                for poly in (a,b):
                    assert all(sum(c*p**j for j,c in enumerate(poly)) % 7 for p in range(7))
                no_common_root(a,b,7)
            if n == 4:
                # A dual gap for D sharpens the bound on the allowed degree.
                assert a[-1] == 1
                assert all(sum(c*p**j for j,c in enumerate(a)) % 11 for p in range(11))
                no_common_root(a,polynomial(3,delta,D4,6),11)
            # Positive control. Build an admissible polynomial times the character
            # and verify that it gives zero obstruction at its actual p.
            for p in (0,12,24,F(13,2)):
                series, basis = ONE[:], ONE[:]
                for i in range(1,n):
                    basis = mul(basis,U)
                    series = [x+(3*i-7)*y for x,y in zip(series,basis)]
                data = mul(mul(series,power_unit(R2,F(delta,2))),power_unit(eta_unit(p),-1))
                assert obstruction(n,p,delta,data) == 0
    print("Both D quartics are monic with no root mod 11 and coprime to their D cubics mod 11.")
    print("Positive controls pass for both characters and four splits.")


if __name__ == "__main__":
    check_torus()
    check_lattice()
    check_theta_characteristics()
    check_k3()
    check_gap()
    check_ratios()
    check_obstructions()
    print("All checks passed.")
