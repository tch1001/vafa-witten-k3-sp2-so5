#!/usr/bin/env python3
"""Point counts over F_q of the strata of repeated-point defects (type (iii), Q = k_p^2) that carry
different Behrend weights in the corrected local model.

Run:  python3 -I strata_count.py        (standard library only, exact, under a minute)

Set-up as in research/2026-12-16-shift-and-flux/charge4-flux-count.md, section 5.2.  V = U + G of rank 2 + 3 with its quadratic
form, a defect is a plane R in V (the plane of normals).  The symmetry group is O(U) = O(2); over F_q it has
two forms, U hyperbolic (split) or anisotropic, and the groupoid count needs both:
   objects mod O(2)   ->  N_split'(1)/2 + N_aniso(1)/4     (Euler number of the quotient)
   object-flag pairs  ->  N_eq'(1)
so "torus quotient" = N_split'(1), "reflection-fixed" = N_aniso(1)/2, "flags" = N_eq'(1).

Strata of the semistable planes R that are not torus-fixed:
   a != 0   : R meets G only in 0          (the gluing function a = det(i|_U) is a unit)
   special  : a = 0 and R isotropic         (the 48 points: e = 2 per point of K3)
   D1       : a = 0 and R not isotropic
The script counts them by brute force from the definitions and compares with closed forms.
"""
import sys
from fractions import Fraction as Fr
from itertools import product

OK = []


def check(label, cond):
    OK.append(label)
    print("   [%s] %s" % ("ok" if cond else "FAIL", label))
    if not cond:
        sys.exit("STOP: a check failed: " + label)


def planes(p):
    """All planes in F_p^5 as reduced echelon pairs of rows."""
    for c1 in range(5):
        for c2 in range(c1 + 1, 5):
            free1 = [j for j in range(c1 + 1, 5) if j != c2]
            free2 = list(range(c2 + 1, 5))
            for v1 in product(range(p), repeat=len(free1)):
                r1 = [0] * 5
                r1[c1] = 1
                for j, x in zip(free1, v1):
                    r1[j] = x
                for v2 in product(range(p), repeat=len(free2)):
                    r2 = [0] * 5
                    r2[c2] = 1
                    for j, x in zip(free2, v2):
                        r2[j] = x
                    yield tuple(r1), tuple(r2)


def nonsquare(p):
    sq = {(x * x) % p for x in range(1, p)}
    return next(x for x in range(2, p) if x not in sq)


def make_form(p, kind):
    """Symmetric bilinear form on F_p^5: U on coordinates 0,1 and G on 2,3,4 (hyperbolic plane + a unit)."""
    n = nonsquare(p)
    half = pow(2, -1, p)
    B = [[0] * 5 for _ in range(5)]
    if kind == "split":
        B[0][1] = B[1][0] = half            # q(x) = x0 x1, isotropic lines e1 = (1,0), e2 = (0,1)
    else:
        B[0][0] = 1                         # q(x) = x0^2 - n x1^2, no isotropic line over F_p
        B[1][1] = (-n) % p
    B[2][3] = B[3][2] = half
    B[4][4] = 1
    return B


def bil(B, x, y, p):
    return sum(B[i][j] * x[i] * y[j] for i in range(5) for j in range(5) if B[i][j]) % p


def in_span(r1, r2, v, p):
    """Is v in the plane spanned by the echelon rows r1, r2?"""
    c1 = next(i for i, x in enumerate(r1) if x)
    c2 = next(i for i, x in enumerate(r2) if x)
    a, b = v[c1], v[c2]
    return all((a * r1[i] + b * r2[i] - v[i]) % p == 0 for i in range(5))


def count(p, kind):
    B = make_form(p, kind)
    e1, e2 = (1, 0, 0, 0, 0), (0, 1, 0, 0, 0)
    out = dict(a_ne=0, a_eq=0, special=0, fixed=0, unstable=0, eq_a_ne=0, eq_a_eq=0, eq_special=0, total=0)
    for r1, r2 in planes(p):
        out["total"] += 1
        inG = all(r[0] == 0 and r[1] == 0 for r in (r1, r2))
        isU = (r1 == e1 and r2 == e2)
        a_nonzero = (r1[0] * r2[1] - r1[1] * r2[0]) % p != 0          # R meets G only in 0
        iso = bil(B, r1, r1, p) == 0 and bil(B, r1, r2, p) == 0 and bil(B, r2, r2, p) == 0
        if kind == "split":
            has1, has2 = in_span(r1, r2, e1, p), in_span(r1, r2, e2, p)
            perp1 = bil(B, r1, e1, p) == 0 and bil(B, r2, e1, p) == 0   # R inside e1-perp
            perp2 = bil(B, r1, e2, p) == 0 and bil(B, r2, e2, p) == 0
            unstable = (has1 and perp1) or (has2 and perp2)
            eq1 = (has1 and not perp1) or (perp1 and not has1)          # l1 is an equality flag
        else:
            unstable, eq1 = False, False
        if unstable:
            out["unstable"] += 1
            continue
        if inG or isU:
            out["fixed"] += 1
            continue
        if a_nonzero:
            out["a_ne"] += 1
            out["eq_a_ne"] += eq1
        else:
            out["a_eq"] += 1
            out["eq_a_eq"] += eq1
            if iso:
                out["special"] += 1
                out["eq_special"] += eq1
    return out


def closed(q, kind):
    if kind == "split":
        return dict(a_ne=q**6 - 1, a_eq=q**5 + 2*q**4 + 2*q**3 - q**2 - 2*q - 2, special=q**2 - 1,
                    fixed=q**2 + q + 2, unstable=2*(q**2 + q + 1),
                    eq_a_ne=q**3 - 1, eq_a_eq=(q**2 - 1)*(q**2 + q + 1), eq_special=0)
    return dict(a_ne=q**6 - 1, a_eq=q**5 + 2*q**4 + 2*q**3 + q**2, special=(q + 1)**2,
                fixed=q**2 + q + 2, unstable=0, eq_a_ne=0, eq_a_eq=0, eq_special=0)


print("=" * 96)
print("1. Brute-force counts of planes R in F_q^5, both forms of O(2), against closed forms")
for p in (3, 5, 7):
    for kind in ("split", "anisotropic"):
        c = count(p, kind)
        cf = closed(p, kind)
        print("   q = %d, %-11s: a != 0: %d   a = 0: %d (special %d)   fixed %d   unstable %d   flags: %d, %d, %d"
              % (p, kind, c["a_ne"], c["a_eq"], c["special"], c["fixed"], c["unstable"],
                 c["eq_a_ne"], c["eq_a_eq"], c["eq_special"]))
        check("q = %d, %s: all eight counts agree with the closed forms" % (p, kind),
              all(c[k] == cf[k] for k in cf))

print("=" * 96)
print("2. Euler numbers per point of K3 (q -> 1)")


def d1(f):          # derivative at q = 1 of an integer polynomial given as a function, by exact differences
    # the closed forms have degree <= 6: use a 7-point exact interpolation derivative
    xs = [Fr(k) for k in range(-2, 5)]
    ys = [Fr(f(int(x))) for x in xs]
    # Lagrange derivative at 1
    tot = Fr(0)
    for i, xi in enumerate(xs):
        s = Fr(0)
        for j, xj in enumerate(xs):
            if j == i:
                continue
            term = Fr(1) / (xi - xj)
            for k, xk in enumerate(xs):
                if k in (i, j):
                    continue
                term *= (Fr(1) - xk) / (xi - xk)
            s += term
        tot += ys[i] * s
    return tot


rows = {}
for name, key, eqkey in (("a != 0", "a_ne", "eq_a_ne"), ("a = 0", "a_eq", "eq_a_eq"), ("special", "special", "eq_special")):
    torus = d1(lambda q: closed(q, "split")[key])
    refl = Fr(closed(1, "anisotropic")[key], 2)
    flags = d1(lambda q: closed(q, "split")[eqkey])
    check("%s: the split count vanishes at q = 1 (free torus action)" % name, closed(1, "split")[key] == 0)
    rows[name] = (torus, refl, flags)
rows["D1"] = tuple(rows["a = 0"][k] - rows["special"][k] for k in range(3))
for name in ("a != 0", "a = 0", "special", "D1"):
    t, r, f = rows[name]
    print("   %-8s torus quotient %2s, reflection-fixed %s, objects (%s + %s)/2 = %s, flags %s"
          % (name, t, r, t, r, (t + r) / 2, f))
check("a != 0 : 6, 0, 3", rows["a != 0"] == (6, 0, 3))
check("a = 0  : 15, 3, 6", rows["a = 0"] == (15, 3, 6))
check("special: 2, 2, 0", rows["special"] == (2, 2, 0))
check("D1     : 13, 1, 6", rows["D1"] == (13, 1, 6))
check("the three strata add up to the earlier type (iii) numbers 21, 3, 9",
      tuple(rows["a != 0"][k] + rows["a = 0"][k] for k in range(3)) == (21, 3, 9))

print("=" * 96)
print("3. Assembly of the repeated-point term with the weights of the local model")
obj = {k: (rows[k][0] + rows[k][1]) / 2 for k in rows}
flg = {k: rows[k][2] for k in rows}
W = {"a != 0": -2, "D1": 1, "special": 2}
per_point = sum(W[k] * (obj[k] - flg[k] / 2) for k in W)
for k in W:
    print("   %-8s weight %+d: objects %s, flags %s, contribution %s" % (k, W[k], obj[k], flg[k], W[k] * (obj[k] - flg[k] / 2)))
B_new = 24 * per_point
B_old = 24 * (-2) * ((Fr(21) + 3) / 2 - Fr(9, 2))
print("   per point of K3: %s;  B_new = 24 * %s = %s   (earlier, weight -2 everywhere: %s)" % (per_point, per_point, B_new, B_old))
check("B_old = -360", B_old == -360)
check("B_new = 120", B_new == 120)
fixed_RG = Fr(72, 4) * 3          # 72 torus-fixed planes R inside G, symmetry factor 1/4, weight +3
vertex = Fr(24, 4) * (-3)         # 24 vertices R = U, symmetry factor 1/4, weight -3 (unchanged)
A = -5736                         # cyclic defects (unchanged: t = 0 there)
bundles = 276
odd = bundles + A + B_new + fixed_RG + vertex
print("   fixed planes inside G: 72/4 * (+3) = %s   (earlier 0);   vertices: 24/4 * (-3) = %s (unchanged)" % (fixed_RG, vertex))
print("   a_odd(4) = %d + (%d) + %s + %s + (%s) = %s      (earlier -5838)" % (bundles, A, B_new, fixed_RG, vertex, odd))
print("   odd - even = %s - 306 = %s                        (earlier -6144; bridge wants 3 or 16)" % (odd, odd - 306))
check("a_odd(4) = -5304 and odd - even = -5610", odd == -5304 and odd - 306 == -5610)
print("   if only the 48 points change (w = +2, weight -2 kept on D1 and 0 on fixed planes): -6144 + 48*4 = %d" % (-6144 + 48 * 4))
print("=" * 96)
print("ALL %d CHECKS PASSED." % len(OK))
