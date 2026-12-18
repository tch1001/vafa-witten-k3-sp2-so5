#!/usr/bin/env python3
"""Bookkeeping for the weight of the E point (exact integers).

Inputs (from the Macaulay2 scripts in this folder):
  * Euler obstruction of the cone over Gr(2,5) is 2 (grEu.m2).
  * On the plane of diagonal pairs (B1, B2) (traceless, w = 0), the germ is smooth except on the
    collision lines (0,2) and (1,2), where it is Gr(2,5) cone x smooth (diagchk.m2, p2germ.m2, grlocal.m2).
  * l = a1 + b5 is a generic linear form at 0 in the sense of Brasselet-Le-Seade (genchk.m2, dualgr.m2,
    diagchk.m2, grlocal.m2): no point of X1 - 0 where dl is a limit of conormals.
Brasselet-Le-Seade + conic structure: Eu(0) = chi(X1 n {l = 1}, Eu).  The stabiliser of l in the torus is the
2-torus (a, b), whose fixed points on {l = 1} are the diagonal pairs with l = 1, an affine 3-space.
"""
from fractions import Fraction as F

EU_GR = 2
# strata of the fixed affine 3-space {diagonal pairs, a1 + b5 = 1}: each collision locus is an affine line
chi_total = 1                     # affine 3-space
lines = {'(0,1)': 1, '(0,2)': EU_GR, '(1,2)': EU_GR}   # Euler obstruction on each collision line
chi_lines = {k: 1 for k in lines}                      # each is an affine line; pairwise disjoint (triple = 0)
chi_generic = chi_total - sum(chi_lines.values())
eu0 = chi_generic * 1 + sum(chi_lines[k] * lines[k] for k in lines)
print('generic part chi =', chi_generic, '; Eu(E) =', eu0)

# cross-check through two other fixed-point sets: Eu(0) = chi(V, Eu) - chi(V n H, Eu), V = P(X1), H = {l = 0}
# full torus fixed points of V: 5 smooth coordinate points, 8 Gr(2,5) coordinate points, two diagonal P^1's,
# each carrying one smooth collision point (0,1) and two Gr points (0,2), (1,2)
chi_V = 5 * 1 + 8 * EU_GR + 2 * ((2 - 3) * 1 + 1 * 1 + 2 * EU_GR)
# torus {t1 = t2} fixed points of V n H: lines L_i for i = a2,a3,a4,a6 (Gr everywhere), a7,a8 (smooth),
# the w point, and the plane {diagonal pairs, l = 0} with one point on each collision line
chi_VH = 4 * 2 * EU_GR + 2 * 2 * 1 + 1 + ((3 - 3) * 1 + 1 + 2 * EU_GR)
print('chi(V, Eu) =', chi_V, '; chi(V n H, Eu) =', chi_VH, '; difference =', chi_V - chi_VH)
assert chi_V - chi_VH == eu0 == 3

# calibration of the same bookkeeping on the two-defect germ with the trace kept (Gr(2,5) x smooth):
# fixed line {B1 = diag(1, s)}, generic part chi(C - pt) = 0, collision point Eu 2  ->  2
assert 0 * 1 + 1 * EU_GR == 2

# three defects at one point on a stable SP2 bundle: 20 smooth, 16 Gr(2,5), 4 of kind E
nu_E = eu0
three = 20 * 1 + 16 * EU_GR + 4 * nu_E
print('three defects at one point:', three)

# the guessed local factor prod (1-q^m)^-4 (1-q^2m)^-4
N = 6
def series_prod(exps):
    c = [F(0)] * (N + 1); c[0] = F(1)
    for step, e in exps:
        for m in range(1, N + 1):
            if step * m > N: break
            # multiply by (1 - q^(step m))^(-e)
            from math import comb
            new = [F(0)] * (N + 1)
            for i in range(N + 1):
                if c[i] == 0: continue
                j = 0
                while i + step * m * j <= N:
                    new[i + step * m * j] += c[i] * comb(e + j - 1, j)
                    j += 1
            c = new
    return c
g = series_prod([(1, 4), (2, 4)])
print('guess coefficients:', [int(x) for x in g[:5]])
assert [int(x) for x in g[:4]] == [1, 4, 18, 56]
print('guess survives:', int(g[3]) == three)
