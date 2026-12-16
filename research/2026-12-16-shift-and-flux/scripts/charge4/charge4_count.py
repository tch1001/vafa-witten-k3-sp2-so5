"""Charge 4, one nonzero SO(5) flux class on K3, in the repo's strict-sheaf rule.

Run:  python3 -I charge4_count.py        (standard library, exact arithmetic)

Notation.  S = K3, e(S) = 24.  V = U + G with U a hyperbolic plane spanned by the
isotropic lines l1 = <e1>, l2 = <e2> (e1.e2 = 1) and G the fibre of a rank-3 bundle.
The symmetry group is O(2): its torus C^* acts with weights (1, -1) on (e1, e2) and
trivially on G; a reflection r swaps e1, e2 and acts by -1 on G.

EVEN class: only bundles occur.  ODD class: bundles, plus sheaves E in O^2 + G_rigid
with a length-2 quotient Q (a Quot scheme of dimension 12).  For the second kind the
semistable locus is described by "normals" in the fibres V_p:
   type (i)   Q = k_p + k_q, p != q : normals a in P(V_p), b in P(V_q)
   type (ii)  Q = O_Z, Z of length 2 at p : a + eps b, a in P(V_p), b in V_p/a
   type (iii) Q = k_p^2 : a plane R in V_p
Semistability (Gomez-Sols, as in the repo): for l = l1, l2,
   d(l) + d(l-perp) >= 2,   d(L) = length of the image of L in Q;
equality means l is an "equality flag" (coefficient -1/2 in the rule).

The script (A) derives the classes of the strata as polynomials in the Lefschetz
class L, (B) checks them by brute-force point counts over F_2, F_3, F_5 using only
the definition of d(L), (C) assembles the count.
"""
from fractions import Fraction as Fr
from itertools import product

# ------------------------------------------------------------------ polynomials in L
def P(*c):                       # P(c0, c1, ...) = c0 + c1 L + ...
    return [Fr(x) for x in c]


def add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def sub(a, b):
    return add(a, [-x for x in b])


def mul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def ev(a, x):
    return sum(c * Fr(x) ** i for i, c in enumerate(a))


def d1(a):                       # derivative at L = 1
    return sum(i * c for i, c in enumerate(a))


L = P(0, 1)
ONE = P(1)
def Lp(n):
    return [Fr(0)] * n + [Fr(1)]
P2 = P(1, 1, 1)                  # [P^2]

# ------------------------------------------------------------------ (A) cells of P(V) = P^4
# n = [n1 : n2 : nu], nu in G.  c1(n), c2(n) = contribution of one simple normal n to
# d(l)+d(l-perp) for l = l1, l2:   c1 = 2 if n2 != 0; 1 if n2 = 0 and n != e1; 0 if n = e1.
cells = {
    "T0":  dict(cls=sub(Lp(4), Lp(3)), c=(2, 2), fixed=False),   # n1 n2 != 0
    "T1":  dict(cls=sub(Lp(3), ONE),   c=(1, 2), fixed=False),   # n2 = 0, n1 != 0, nu != 0
    "T1'": dict(cls=sub(Lp(3), ONE),   c=(2, 1), fixed=False),   # n1 = 0, n2 != 0, nu != 0
    "e1":  dict(cls=ONE,               c=(0, 2), fixed=True),
    "e2":  dict(cls=ONE,               c=(2, 0), fixed=True),
    "PG":  dict(cls=P2,                c=(1, 1), fixed=True),    # n in P(G)
}
_tot = P(0)
for _c in cells.values():
    _tot = add(_tot, _c["cls"])
assert all(ev(_tot, x) == ev(P(1, 1, 1, 1, 1), x) for x in range(8))

# type (i): ordered pairs of normals
Xi, Xi_fix, Xi_l1, Xi_l1_fix = P(0), P(0), P(0), P(0)
for A, B in product(cells, repeat=2):
    cA, cB = cells[A], cells[B]
    s1, s2 = cA["c"][0] + cB["c"][0], cA["c"][1] + cB["c"][1]
    if s1 < 2 or s2 < 2:
        continue
    cl = mul(cA["cls"], cB["cls"])
    fx = cA["fixed"] and cB["fixed"]
    Xi = add(Xi, cl)
    if fx:
        Xi_fix = add(Xi_fix, cl)
    if s1 == 2:
        Xi_l1 = add(Xi_l1, cl)
        if fx:
            Xi_l1_fix = add(Xi_l1_fix, cl)
Ni, Ni_l1 = sub(Xi, Xi_fix), sub(Xi_l1, Xi_l1_fix)

# type (ii): a + eps b.  Fibre of b over each a-cell (semistable part), and its l1-equality part
Xii = add(add(mul(cells["T0"]["cls"], Lp(4)), mul(P(2), mul(cells["T1"]["cls"], Lp(4)))),
          add(mul(P(2), mul(sub(L, ONE), Lp(3))), mul(P2, Lp(4))))
Xii_fix = mul(P2, Lp(2))                                   # a in P(G), b in G/a
Xii_l1 = add(add(mul(cells["T1"]["cls"], Lp(3)), mul(sub(L, ONE), Lp(3))), mul(P2, Lp(3)))
Nii, Nii_l1 = sub(Xii, Xii_fix), sub(Xii_l1, Xii_fix)

# type (iii): planes R in V_p
Gr25 = mul(P(1, 1, 1, 1, 1), P(1, 0, 1))
Xiii = sub(Gr25, mul(P(2), P2))                            # unstable: R = <e_i, g>
Xiii_fix = add(P2, ONE)                                    # R in G, or R = U
Xiii_l1 = add(mul(Lp(2), P2), Lp(3))                       # R in l1-perp without e1, or e1 in R not in l1-perp
Niii, Niii_l1 = sub(Xiii, Xiii_fix), sub(Xiii_l1, Xiii_fix)

for name, n in [("Ni", Ni), ("Ni_l1", Ni_l1), ("Nii", Nii), ("Nii_l1", Nii_l1),
                ("Niii", Niii), ("Niii_l1", Niii_l1)]:
    assert ev(n, 1) == 0, name                             # free C^* action: Euler number 0

# ------------------------------------------------------------------ (B) brute force over F_q
def vecs(q, n):
    return product(range(q), repeat=n)


def proj_points(q, n):
    for v in vecs(q, n):
        nz = next((x for x in v if x), None)
        if nz == 1:
            yield v


PAIR = lambda n, m, q: (n[0] * m[1] + n[1] * m[0] + sum(x * y for x, y in zip(n[2:], m[2:]))) % q
E1, E2 = (1, 0, 0, 0, 0), (0, 1, 0, 0, 0)
GB = [(0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1)]
LINES = {1: ([E1], [E1] + GB), 2: ([E2], [E2] + GB)}       # (l, l-perp) as spanning sets


def rank_mod(rows, q):
    rows = [list(r) for r in rows]
    r = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        p = next((i for i in range(r, len(rows)) if rows[i][c] % q), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = pow(rows[r][c], -1, q)
        rows[r] = [(x * inv) % q for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % q:
                f = rows[i][c]
                rows[i] = [(x - f * y) % q for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def nonzero_on(n, span, q):
    return any(PAIR(n, s, q) for s in span)


def weight_ok(n, q):
    """n spans a C^*-fixed point of P(V): pure e1, pure e2, or in G."""
    return (n[1] == 0 and not any(n[2:])) or (n[0] == 0 and not any(n[2:])) or (n[0] == 0 and n[1] == 0)


def brute(q):
    pts = list(proj_points(q, 5))
    res = {}
    # type (i)
    d = {}
    for n in pts:
        d[n] = tuple((int(nonzero_on(n, LINES[i][0], q)), int(nonzero_on(n, LINES[i][1], q))) for i in (1, 2))
    tot = l1 = 0
    for a in pts:
        for b in pts:
            s = [d[a][i][0] + d[b][i][0] + d[a][i][1] + d[b][i][1] for i in (0, 1)]
            if min(s) < 2 or (weight_ok(a, q) and weight_ok(b, q)):
                continue
            tot += 1
            l1 += s[0] == 2
    res["Ni"], res["Ni_l1"] = tot, l1
    # type (ii)
    tot = l1 = 0
    for a in pts:
        piv = next(i for i, x in enumerate(a) if x)
        wa = (1, -1, 0, 0, 0)[piv] if weight_ok(a, q) else None
        for b in vecs(q, 5):
            if b[piv]:
                continue                                    # representative of b mod a
            s = []
            for i in (1, 2):
                dd = 0
                for span in LINES[i]:
                    if nonzero_on(a, span, q):
                        dd += 2
                    elif nonzero_on(b, span, q):
                        dd += 1
                s.append(dd)
            if min(s) < 2:
                continue
            fixed = False
            if wa is not None:                              # torus acts on b with weights (1,-1,0,0,0)
                diff = [((w - wa) * x) % q for w, x in zip((1, -1, 0, 0, 0), b)]
                fixed = rank_mod([list(a), diff], q) <= 1 if q > 2 else all(
                    (x == 0) for w, x in zip((1, -1, 0, 0, 0), b) if w != wa)
            if fixed:
                continue
            tot += 1
            l1 += s[0] == 2
    res["Nii"], res["Nii_l1"] = tot, l1
    # type (iii): planes R = row space of a reduced 2x5 matrix
    planes = set()
    vs = [v for v in vecs(q, 5) if any(v)]
    for a in pts:
        for b in vs:
            if rank_mod([a, b], q) < 2:
                continue
            m = [list(a), list(b)]
            # canonical reduced echelon form
            rows, r = m, 0
            for c in range(5):
                p = next((i for i in range(r, 2) if rows[i][c] % q), None)
                if p is None:
                    continue
                rows[r], rows[p] = rows[p], rows[r]
                inv = pow(rows[r][c], -1, q)
                rows[r] = [(x * inv) % q for x in rows[r]]
                for i in range(2):
                    if i != r and rows[i][c] % q:
                        f = rows[i][c]
                        rows[i] = [(x - f * y) % q for x, y in zip(rows[i], rows[r])]
                r += 1
            planes.add((tuple(rows[0]), tuple(rows[1])))
    assert len(planes) == ev(Gr25, q)
    tot = l1 = 0
    for R in planes:
        s = []
        for i in (1, 2):
            dd = 0
            for span in LINES[i]:
                dd += rank_mod([[PAIR(x, y, q) for y in R] for x in span], q)
            s.append(dd)
        if min(s) < 2:
            continue
        # torus-fixed planes: R in G, R = U, R = <e_i, g>
        inG = all(v[0] == 0 and v[1] == 0 for v in R)
        isU = all(not any(v[2:]) for v in R)
        mixed = any(rank_mod([list(R[0]), list(R[1]), list(e)], q) == 2 for e in (E1, E2)) and \
            rank_mod([list(R[0]), list(R[1]), E1 if rank_mod([list(R[0]), list(R[1]), list(E1)], q) == 2 else E2] + GB, q) == 4
        if inG or isU or mixed:
            continue
        tot += 1
        l1 += s[0] == 2
    res["Niii"], res["Niii_l1"] = tot, l1
    return res


polys = dict(Ni=Ni, Ni_l1=Ni_l1, Nii=Nii, Nii_l1=Nii_l1, Niii=Niii, Niii_l1=Niii_l1)
print("(B) brute-force check of the stratum classes against the definition of d(L)")
for q in (2, 3, 5):
    got = brute(q)
    for k, pol in polys.items():
        assert got[k] == ev(pol, q), (q, k, got[k], ev(pol, q))
    print("   F_%d: all six point counts agree" % q, got)

# ------------------------------------------------------------------ (C) assemble
eS, eS2, ePT = 24, 24 * 23, 48          # e(K3), e(S x S minus diagonal), e(P(T_S))
e_hilb2 = 324

print("\n(C) derivatives at L = 1 (= Euler numbers of the C^*-quotients of the fibres)")
for k, pol in polys.items():
    print("   %-8s %s" % (k, d1(pol)))

# Euler numbers of reflection-fixed loci in the C^*-quotients (derived in the note):
r_i, r_ii, r_iii = 8, 1, 3

# ---- even class: bundles only, all intrinsic weights +1
even_stable = Fr(eS * eS - eS, 2)        # O + S_plus (x) S_minus, G_plus != G_minus, group mu_2
even_nonsplit = Fr(ePT, 2)               # non-split extensions: P(T_M), one flag: 1 - 1/2
even_split = Fr(eS, 4)                   # O^2 + G: kappa-type factor 1/4 over M = K3
even = even_stable + even_nonsplit + even_split
print("\nEVEN class at charge 4:  %s + %s + %s = %s" % (even_stable, even_nonsplit, even_split, even))

# ---- odd class
odd_bundles = Fr(e_hilb2 - ePT)          # O + S_0 (x) S_minus, S_minus locally free in M(10)
# cyclic defects (types i, ii), free C^* orbits, intrinsic weight -1 (smooth of dim 11)
cyc_objects = Fr(eS2, 2) * (d1(Ni) + r_i) / 2 + ePT * (d1(Nii) + r_ii) / 2
cyc_flags = Fr(eS2, 2) * d1(Ni_l1) + ePT * d1(Nii_l1)
A = -(cyc_objects - cyc_flags / 2)
# repeated-point defects (type iii), free orbits, weight -2 (Segre-cone point of Quot)
iii_objects = eS * (d1(Niii) + r_iii) / 2
iii_flags = eS * d1(Niii_l1)
B = -2 * (iii_objects - iii_flags / 2)
# torus-fixed defects: only R = U_p at z = 0 survives, weight -3, factor 1/4 per point of S
C = Fr(eS, 4) * (-3)
print("ODD class at charge 4, piece by piece")
print("   bundles                         %s" % odd_bundles)
print("   cyclic defects       A =        %s   (objects %s, flags %s)" % (A, cyc_objects, cyc_flags))
print("   repeated-point       B =        %s   (objects %s, flags %s)" % (B, iii_objects, iii_flags))
print("   torus-fixed vertices C =        %s" % C)
odd = odd_bundles + A + B + C
print("   total (Quot chart assumed everywhere, weight -2 also on the 48 limits of bundles): %s" % odd)
print("\nodd - even = %s   (bridge: 3 at shift 9/2, 16 at shift 5)" % (odd - even))
print("with an unknown weight w on the 48 limit points instead of -2: odd - even = %s + 48 (w + 2)"
      % (odd - even))
print("bundles only, both classes (no point defects at all): %s" % (odd_bundles - even))
