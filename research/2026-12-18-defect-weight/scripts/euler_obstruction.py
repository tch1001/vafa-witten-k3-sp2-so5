#!/usr/bin/env python3
"""Euler obstruction at the vertex of the affine cone over Gr(2,5), and the two-defect tally.

For the affine cone C(X) over a smooth projective X in P^N the Euler obstruction at the vertex is
    Eu = chi(X) - chi(X cut by a general hyperplane)
(the complex link of the vertex is X minus a general hyperplane section).

X = Gr(2,5) in P^9.  A hyperplane is a skew form w on k^5; a general one has rank 4, and the
section is the set of 2-planes on which w vanishes.  Both Euler numbers are read off from point
counts over the fields with 2, 3 and 5 elements: the count is a polynomial in q and the Euler
number is its value at q = 1 (no odd cohomology here).

The count is by brute force; the same number is derived by hand in the note (section 7).
"""
from fractions import Fraction
from itertools import product

def planes(q, n=5):
    """all 2-planes in F_q^n as reduced row echelon 2 x n matrices"""
    out = []
    for p1 in range(n):
        for p2 in range(p1 + 1, n):
            free1 = [j for j in range(p1 + 1, n) if j != p2]
            free2 = [j for j in range(p2 + 1, n)]
            for v1 in product(range(q), repeat=len(free1)):
                r1 = [0] * n; r1[p1] = 1
                for j, a in zip(free1, v1): r1[j] = a
                for v2 in product(range(q), repeat=len(free2)):
                    r2 = [0] * n; r2[p2] = 1
                    for j, a in zip(free2, v2): r2[j] = a
                    out.append((r1, r2))
    return out

def w(u, v, q):
    # a general skew form on k^5 has rank 4: e1^e2 + e3^e4 (kernel e5)
    return (u[0]*v[1] - u[1]*v[0] + u[2]*v[3] - u[3]*v[2]) % q

checks = 0
def check(name, cond):
    global checks
    assert cond, name
    checks += 1
    print(f"  PASS  {name}")

print("== Euler obstruction of the cone over Gr(2,5) ==")
for q in (2, 3, 5):
    P = planes(q)
    nG = len(P)
    nH = sum(1 for (a, b) in P if w(a, b, q) == 0)
    # Gr(2,5): 1 + q + 2q^2 + 2q^3 + 2q^4 + q^5 + q^6 ; section: 1 + q + 2q^2 + 2q^3 + q^4 + q^5
    eG = 1 + q + 2*q**2 + 2*q**3 + 2*q**4 + q**5 + q**6
    eH = 1 + q + 2*q**2 + 2*q**3 + q**4 + q**5
    print(f"q = {q}: 2-planes in F_q^5: {nG},  those on which the form vanishes: {nH}")
    check(f"q = {q}: count of Gr(2,5) is 1+q+2q^2+2q^3+2q^4+q^5+q^6", nG == eG)
    check(f"q = {q}: count of the hyperplane section is 1+q+2q^2+2q^3+q^4+q^5", nH == eH)
chiG = 1 + 1 + 2 + 2 + 2 + 1 + 1
chiH = 1 + 1 + 2 + 2 + 1 + 1
Eu = chiG - chiH
print(f"chi(Gr(2,5)) = {chiG}, chi(general hyperplane section) = {chiH}, Euler obstruction at the vertex = {Eu}")
check("Euler obstruction of the cone over Gr(2,5) at its vertex is 2", Eu == 2)

# by hand: a 2-plane P with w|P != 0 projects isomorphically onto a plane P' of k^5/ker w = k^4
# that is not isotropic; there are q^2 + q^4 such P' and q^2 lifts of each, so the complex link
# has q^4 + q^6 points and is a C^2-bundle over Sp(4)/(Sp(2) x Sp(2)), which retracts to a
# 4-sphere: Euler number 2 without using the point counts.
for q in (2, 3, 5):
    P = planes(q)
    comp = sum(1 for (a, b) in P if w(a, b, q) != 0)
    check(f"q = {q}: complex link count is q^4 + q^6 (two cells, Euler number 2)", comp == q**4 + q**6)

print()
print("== tally: two defects at one point of a stable SP(n) bundle, the rule's own Behrend weights ==")
def chi_gr(k, n):
    from math import comb
    return comb(n, k)
def chi_ig2(n):          # isotropic planes in a symplectic space of dimension 2n
    return 2*n*(n - 1)   # = number of short roots of C_n; LG(2,4) has 4
for n in (1, 2):
    N = 2*n
    cyc = N * 2                     # P^{N-1} of first covectors times P^1 of directions (rest has Euler number 0)
    iso = chi_ig2(n)
    non = chi_gr(2, N) - iso
    plain = cyc + iso + non
    weighted = cyc*1 + non*1 + iso*2
    print(f"SP({n}): cyclic {cyc} x 1, planes not isotropic {non} x 1, isotropic planes {iso} x 2:"
          f"  weight-1 total {plain},  Behrend-weighted total {weighted}")
    if n == 1:
        check("SP(1) = SU(2): 5 either way", plain == 5 and weighted == 5)
    if n == 2:
        check("SP(2): weight-1 total 14 (the earlier notes' count)", plain == 14)
        check("SP(2): Behrend-weighted total 18", weighted == 18)

# the weight-1 count is the q^2 coefficient of prod (1-q^m)^-2n
def series(expo, order=4):
    """coefficients of prod_m (1-q^(m*d))^(-e) for (d, e) in expo"""
    c = [Fraction(0)] * (order + 1); c[0] = Fraction(1)
    for d, e in expo:
        for m in range(1, order + 1):
            if m*d > order: break
            for _ in range(e):
                for i in range(m*d, order + 1):
                    c[i] += c[i - m*d]
    return c
a = series([(1, 4)])
b = series([(1, 4), (2, 4)])
print("prod (1-q^m)^-4               :", [int(x) for x in a])
print("prod (1-q^m)^-4 (1-q^2m)^-4   :", [int(x) for x in b])
check("weight-1 local series starts 1, 4, 14, 40", [int(x) for x in a[:4]] == [1, 4, 14, 40])
check("the simplest product matching 1, 4, 18 is prod (1-q^m)^-4 (1-q^2m)^-4, next term 56 (a guess, one coefficient)", [int(x) for x in b[:4]] == [1, 4, 18, 56])
print()
print(f"{checks} checks, all passed")
