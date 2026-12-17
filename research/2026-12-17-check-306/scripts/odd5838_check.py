#!/usr/bin/env python3
"""How far a script reaches into the ODD-class number  -5838 = 276 - 5736 - 360 - 18  (charge 4, strict vector rule).

Run:  python3 -I odd5838_check.py          (standard library only, exact arithmetic, about two minutes)

The earlier derivation (collab/notes/charge4-flux-count.md, section 5) builds the odd-class count from
   (1) six Euler numbers of strata of defect sheaves             58, 26, 15, 7, 21, 9      (script-checked there)
   (2) three Euler numbers of reflection-fixed loci              8, 1, 3                   (by hand there)
   (3) Behrend weights -1, -2 on the free part, and the fixed-point term C = -18            (by hand there)
   (4) the bundle count 324 - 48 = 276 and the weight -2 on 48 special points               (by hand, weight open)

This script re-does (1) with independent code and machine-checks (2), in one stroke: it counts the defect sheaves
as a GROUPOID over F_p.  The symmetry group O(2) has two forms over F_p (the plane U = O^2 hyperbolic or
anisotropic); the anisotropic form is exactly what produces the reflection-fixed terms.  Everything is computed
from the definition  d(L) = length of the image of L in Q  with honest arithmetic in F_{p^2} for the anisotropic
form, where the two isotropic lines are conjugate.

It does NOT reach (3) and (4): those need the full local model of the moduli stack at the defect points, with
Higgs fields.  They are taken over unchanged and marked as such in the output.

Set-up.  V = U + G (rank 2 + 3), functionals phi = (x1, x2, y1, y2, y3) in coordinates dual to e1, e2, g1, g2, g3,
e1 and e2 the isotropic lines of U.  Torus weights on functionals (-1, +1, 0, 0, 0).
   type (i)    Q = k_p + k_q   : a pair of points of P(V*)
   type (ii)   Q = O_Z         : (a, b), a in P(V*), b in V*/a
   type (iii)  Q = k_p^2       : a plane R in V*
Semistable (Gomez-Sols, as in the repo): d(l) + d(l-perp) >= 2 for l = l1, l2; equality = "equality flag".
"""
from fractions import Fraction as Fr
from itertools import product
import sys
import time

T0 = time.time()
OK = []


def check(label, cond):
    OK.append(label)
    print("   [%s] %s" % ("ok" if cond else "FAIL", label))
    if not cond:
        print("STOP: a check failed:", label)
        sys.exit(1)


def pev(a, x):
    return sum(Fr(c) * Fr(x) ** i for i, c in enumerate(a))


def pder1(a):
    return sum(i * Fr(c) for i, c in enumerate(a))


def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def psub(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]


# ----------------------------------------------------------------------------- the field F_{p^2} = F_p(tau)
class Field:
    """Elements (a, b) = a + b tau, tau^2 = n a non-square.  F_p sits inside as (a, 0)."""

    def __init__(self, p):
        self.p = p
        sq = {(x * x) % p for x in range(1, p)}
        self.n = next(x for x in range(2, p) if x not in sq)

    def mul(self, x, y):
        p = self.p
        return ((x[0] * y[0] + self.n * x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)

    def inv(self, x):
        p = self.p
        d = pow((x[0] * x[0] - self.n * x[1] * x[1]) % p, -1, p)
        return ((x[0] * d) % p, (-x[1] * d) % p)

    def sub(self, x, y):
        p = self.p
        return ((x[0] - y[0]) % p, (x[1] - y[1]) % p)

    def rank(self, rows):
        rows = [list(r) for r in rows]
        if not rows:
            return 0
        r = 0
        for c in range(len(rows[0])):
            k = next((i for i in range(r, len(rows)) if rows[i][c] != (0, 0)), None)
            if k is None:
                continue
            rows[r], rows[k] = rows[k], rows[r]
            iv = self.inv(rows[r][c])
            rows[r] = [self.mul(iv, x) for x in rows[r]]
            for i in range(len(rows)):
                if i != r and rows[i][c] != (0, 0):
                    f = rows[i][c]
                    rows[i] = [self.sub(x, self.mul(f, y)) for x, y in zip(rows[i], rows[r])]
            r += 1
            if r == len(rows):
                break
        return r


ZERO = (0, 0)
SUBSPACES = {"l1": [0], "l1p": [0, 2, 3, 4], "l2": [1], "l2p": [1, 2, 3, 4]}       # coordinates spanning each L
XI = (-1, 1, 0, 0, 0)                                                              # torus weights on functionals


def to_e(v, form, F):
    """Rational functional (p, r, y) -> coordinates in the isotropic basis e1, e2 (entries in F_{p^2})."""
    p = F.p
    if form == "split":
        return ((v[0], 0), (v[1], 0), (v[2], 0), (v[3], 0), (v[4], 0))
    # anisotropic: e1 = tau u1 + u2, e2 = -tau u1 + u2, so phi(e1) = r + tau p, phi(e2) = r - tau p
    return ((v[1], v[0]), (v[1], (-v[0]) % p), (v[2], 0), (v[3], 0), (v[4], 0))


def xi(v, F):
    p = F.p
    return tuple(((w * x[0]) % p, (w * x[1]) % p) for w, x in zip(XI, v))


def proj_points(p, n=5):
    for v in product(range(p), repeat=n):
        if next((x for x in v if x), None) == 1:
            yield v


def planes(p):
    """Reduced echelon 2 x 5 matrices over F_p."""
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


def classify(dvals):
    """dvals: dict L -> d(L).  Returns (semistable, l1 equality, l2 equality)."""
    s1, s2 = dvals["l1"] + dvals["l1p"], dvals["l2"] + dvals["l2p"]
    return (s1 >= 2 and s2 >= 2, s1 == 2, s2 == 2)


def count_form(p, form, do=("i", "ii", "iii")):
    F = Field(p)
    res = {}
    pts = list(proj_points(p))
    E = {v: to_e(v, form, F) for v in pts}
    # ---- type (i): pairs of points; d(L) = [phi_p restricted to L nonzero] + [phi_q restricted to L nonzero]
    if "i" in do:
        prof = {}
        for v in pts:
            e = E[v]
            dv = tuple(int(any(e[j] != ZERO for j in SUBSPACES[L])) for L in ("l1", "l1p", "l2", "l2p"))
            fixed = F.rank([e, xi(e, F)]) <= 1
            prof[(dv, fixed)] = prof.get((dv, fixed), 0) + 1
        tot = eq1 = eq2 = nfix = uns = 0
        for (da, fa), na in prof.items():
            for (db, fb), nb in prof.items():
                d = dict(zip(("l1", "l1p", "l2", "l2p"), (x + y for x, y in zip(da, db))))
                ss, e1, e2 = classify(d)
                if not ss:
                    uns += na * nb
                    continue
                if fa and fb:
                    nfix += na * nb
                    continue
                tot += na * nb
                eq1 += na * nb * e1
                eq2 += na * nb * e2
        res["i"] = dict(obj=tot, eq1=eq1, eq2=eq2, fixed=nfix, unstable=uns)
    # ---- type (ii): (a, b); image of L (x) O_Z in O_Z = k + k eps is spanned by a(v) + eps b(v) and eps a(v)
    if "ii" in do:
        tot = eq1 = eq2 = nfix = uns = 0
        allv = list(product(range(p), repeat=5))
        Eall = {v: to_e(v, form, F) for v in allv}
        for a in pts:
            ea = E[a]
            piv = next(i for i, x in enumerate(a) if x)
            xa = xi(ea, F)
            a_fixed = F.rank([ea, xa]) <= 1
            lam = None
            if a_fixed:
                j = next(i for i, x in enumerate(ea) if x != ZERO)
                lam = XI[j]
            for b in allv:
                if b[piv]:
                    continue                                   # one representative of b modulo a
                eb = Eall[b]
                d = {}
                for L, idx in SUBSPACES.items():
                    gens = []
                    for j in idx:
                        gens.append((ea[j], eb[j]))
                        gens.append((ZERO, ea[j]))
                    d[L] = F.rank(gens)
                ss, e1, e2 = classify(d)
                if not ss:
                    uns += 1
                    continue
                fixed = False
                if a_fixed:                                    # xi b - lam b must be a multiple of a
                    diff = tuple((((w - lam) * x[0]) % p, ((w - lam) * x[1]) % p) for w, x in zip(XI, eb))
                    fixed = F.rank([ea, diff]) <= 1
                if fixed:
                    nfix += 1
                    continue
                tot += 1
                eq1 += e1
                eq2 += e2
        res["ii"] = dict(obj=tot, eq1=eq1, eq2=eq2, fixed=nfix, unstable=uns)
    # ---- type (iii): planes R; d(L) = rank of R restricted to L
    if "iii" in do:
        tot = eq1 = eq2 = nfix = uns = npl = 0
        for r1, r2 in planes(p):
            npl += 1
            e1v, e2v = to_e(r1, form, F), to_e(r2, form, F)
            d = {L: F.rank([[e1v[j] for j in idx], [e2v[j] for j in idx]]) for L, idx in SUBSPACES.items()}
            ss, q1, q2 = classify(d)
            if not ss:
                uns += 1
                continue
            if F.rank([e1v, e2v, xi(e1v, F), xi(e2v, F)]) == 2:
                nfix += 1
                continue
            tot += 1
            eq1 += q1
            eq2 += q2
        res["iii"] = dict(obj=tot, eq1=eq1, eq2=eq2, fixed=nfix, unstable=uns, planes=npl)
    return res


# ----------------------------------------------------------------------------- reference polynomials in q
P2 = [1, 1, 1]
P4 = [1, 1, 1, 1, 1]
GR25 = pmul(P4, [1, 0, 1])
REF = {
    # split form: objects off the torus-fixed locus, and those with l1 an equality flag (charge4_count.py, expanded)
    ("i", "split", "obj"): [-4, -4, -4, -2, 4, 4, 3, 2, 1],
    ("i", "split", "eq"): [-3, -2, -2, 0, 4, 2, 1],
    ("ii", "split", "obj"): [0, 0, -1, -3, 0, 1, 1, 1, 1],
    ("ii", "split", "eq"): [0, 0, -1, -2, 1, 1, 1],
    ("iii", "split", "obj"): [-3, -2, -1, 2, 2, 1, 1],
    ("iii", "split", "eq"): [-2, -1, 0, 2, 1],
    # anisotropic form (new here): everything is semistable, the fixed locus is what lies in P(G*), plus R = U*
    ("i", "anisotropic", "obj"): psub(pmul(P4, P4), pmul(P2, P2)),
    ("ii", "anisotropic", "obj"): psub(pmul([0, 0, 0, 0, 1], P4), pmul([0, 0, 1], P2)),
    ("iii", "anisotropic", "obj"): psub(psub(GR25, P2), [1]),
}

print("=" * 96)
print("1. Brute-force groupoid counts of the defect strata, both forms of O(2), from the definition of d(L)")
RUNS = [(3, ("i", "ii", "iii")), (5, ("i", "ii", "iii")), (7, ("i", "iii"))]
for p, do in RUNS:
    for form in ("split", "anisotropic"):
        got = count_form(p, form, do)
        for typ in do:
            g = got[typ]
            print("   p = %d, %-11s type %-3s: objects %d, with l1 equality %d, with l2 equality %d, fixed %d, unstable %d"
                  % (p, form, typ, g["obj"], g["eq1"], g["eq2"], g["fixed"], g["unstable"]))
            good = g["obj"] == pev(REF[(typ, form, "obj")], p)
            if form == "split":
                good = good and g["eq1"] == g["eq2"] == pev(REF[(typ, "split", "eq")], p)
            else:
                good = good and g["unstable"] == 0
            check("p = %d, %s, type (%s): counts agree with the closed forms" % (p, form, typ), good)

print("=" * 96)
print("2. Euler numbers per base point (q -> 1)")
print("   objects mod O(2):  lim [ N_split / (2(q-1)) + N_aniso / (2(q+1)) ] = N_split'(1)/2 + N_aniso(1)/4")
print("   object-flag pairs: lim [ 2 N_eq / (2(q-1)) ] = N_eq'(1)")
EUL = {}
for typ in ("i", "ii", "iii"):
    s, a, e = REF[(typ, "split", "obj")], REF[(typ, "anisotropic", "obj")], REF[(typ, "split", "eq")]
    check("type (%s): the split counts vanish at q = 1 (free torus action)" % typ, pev(s, 1) == 0 and pev(e, 1) == 0)
    free, refl, flags = pder1(s), pev(a, 1) / 2, pder1(e)
    EUL[typ] = dict(free=free, refl=refl, flags=flags, objects=(free + refl) / 2)
    print("   type %-3s: torus quotient %s, reflection-fixed %s, objects (%s + %s)/2 = %s, flags %s"
          % (typ, free, refl, free, refl, (free + refl) / 2, flags))
check("the six stratum numbers are 58, 26, 15, 7, 21, 9 (as in the note, now from independent code)",
      [EUL[t][k] for t in ("i", "ii", "iii") for k in ("free", "flags")] == [58, 26, 15, 7, 21, 9])
check("the reflection-fixed numbers are 8, 1, 3 (hand-derived in the note, machine-checked here)",
      [EUL[t]["refl"] for t in ("i", "ii", "iii")] == [8, 1, 3])

print("=" * 96)
print("3. Two of the Behrend weights, as far as arithmetic goes")
# cyclic defects: Quot is smooth there.  hom(K, Q) = hom(V, Q) - hom(Q, Q) + ext^1(Q, Q)
tan_cyclic = 5 * 2 - 2 + 4
tan_iii = 5 * 2 - 4 + 8
print("   tangent space of Quot: cyclic Q: 10 - 2 + 4 = %d = dim Quot;  Q = k_p^2: 10 - 4 + 8 = %d > 12" % (tan_cyclic, tan_iii))
check("cyclic defect points are smooth points of Quot (dim 12), so the stack weight is (-1)^11 = -1", tan_cyclic == 12)
# Q = k_p^2: transversally Quot is the cone of 3 x 2 matrices of rank <= 1 (commuting traceless 2 x 2 pairs).
# Euler obstruction of the cone over the Segre threefold P^2 x P^1: e(P^2 x P^1) - e(hyperplane section).
hyp = []
for p in (2, 3, 5, 7):
    n = 0
    for x in proj_points(p, 3):
        for y in proj_points(p, 2):
            if (x[0] * y[0] + x[1] * y[1]) % p == 0:
                n += 1
    hyp.append((p, n))
check("a smooth (1,1) section of P^2 x P^1 has q^2 + 2q + 1 points, Euler number 4",
      all(n == p * p + 2 * p + 1 for p, n in hyp))
eu = 6 - 4
print("   Euler obstruction at the vertex of the Segre cone: 6 - 4 = %d;  stack weight (-1)^(dim O_2) * %d = %d"
      % (eu, eu, -eu))
check("this reproduces the weight -2 used for type (iii) (if the Quot chart is the whole local model there)", -eu == -2)

print("=" * 96)
print("4. Assembly, with the pieces this script does not reach taken from the note")
eS, e_pairs, e_PT, e_M10 = 24, 276, 48, 324
bundles = e_M10 - e_PT
A = -(e_pairs * (EUL["i"]["objects"] - EUL["i"]["flags"] / 2) + e_PT * (EUL["ii"]["objects"] - EUL["ii"]["flags"] / 2))
B = -2 * eS * (EUL["iii"]["objects"] - EUL["iii"]["flags"] / 2)
C = Fr(eS, 4) * (-3)                       # NOT checked here: torus-fixed vertices, weight -3, factor 1/4
print("   bundles           324 - 48 = %s          (taken from the note)" % bundles)
print("   cyclic defects    A = -[276 (%s - %s/2) + 48 (%s - %s/2)] = %s"
      % (EUL["i"]["objects"], EUL["i"]["flags"], EUL["ii"]["objects"], EUL["ii"]["flags"], A))
print("   repeated point    B = -2 * 24 (%s - %s/2) = %s" % (EUL["iii"]["objects"], EUL["iii"]["flags"], B))
print("   fixed vertices    C = %s                  (taken from the note, not checked)" % C)
odd = bundles + A + B + C
print("   a_odd(4) = %s + (%s) + (%s) + (%s) = %s" % (bundles, A, B, C, odd))
check("A = -5736, B = -360, and with the note's 276 and -18 the total is -5838", (A, B, odd) == (-5736, -360, -5838))
print("   odd - even = %s - 306 = %s      (the duality bridge wants 3 at shift 9/2 and 16 at shift 5)" % (odd, odd - 306))
print("   with an unknown weight w on the 48 limit points instead of -2: odd - even = %s + 48 (w + 2)" % (odd - 306))
print("=" * 96)
print("ALL %d CHECKS PASSED in %.0f s." % (len(OK), time.time() - T0))
print("Reached by script: the nine stratum numbers, A and B given the weights -1 and -2.")
print("Not reached: the bundle count 276, the fixed-point term C, the weight at the 48 limit points,")
print("and whether the Quot chart is the whole local model (the weights themselves).")
