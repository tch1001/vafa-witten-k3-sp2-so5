#!/usr/bin/env python3
"""Machine check of the charge-4 count for one EVEN SO(5) flux class on K3:  276 + 24 + 6 = 306.

Run:  python3 -I even306_check.py          (standard library only, exact arithmetic, about a minute)

What is checked, and how.  The hand derivation (collab/notes/charge4-flux-count.md, section 4) says the
semistable SO(5) bundles with c_2 = 8 and even flux are
    stable     O + S_plus (x) S_minus, G_plus != G_minus   unordered pairs of points of M   symmetry mu_2
    non-split  the non-trivial extensions V_e               P(T_M)                           trivial, one flag
    split      O^2 + G                                      M                                O(2), two flags
with M a K3-type surface (e = 24), and that the repo's rule gives 276, 24 and 6 for them.

Nothing below reuses the earlier script.  The three numbers are rebuilt from two explicit models of the
moduli stack near the diagonal, counted by brute force over finite fields F_p as GROUPOIDS (every form of
the symmetry group, each object weighted by 1/|Aut|), which is the point count that matches the repo's
conventions [B mu_2] = 1 and [B O_2] = L/(L^2-1).

  A  Riemann-Roch bookkeeping, by enumeration: which bundles can occur at all.
  B  Model 1 (bundle side).  P = plane of sections of O^2 + G with its quadratic form, T = H^1(G) = T_G M
     with Mukai's symplectic form.  Deformations x = p1 (x) t1 + p2 (x) t2 in P (x) T, Higgs field z in so(P),
     potential f = z * (p1 ^ p2).  The stack is [Crit(f) / O(P)] (times T).  Brute force over F_p:
     critical points, orbits, stabilisers, flags, Hessian ranks, Milnor fibre.
  C  Model 2 (spinor side).  "Orthogonal length-two sheaves on a plane": a rank-2 quadratic space U,
     commuting self-adjoint A, B (the two coordinates of the points of M), a skew Higgs field Phi commuting
     with both, flags = invariant isotropic lines.  This model is global on the affine plane, so it also
     counts the pairs of distinct points, rational and conjugate.
  D  Calibration.  The same counting with SL_2 instead of O_2 is the strict Sp(1) problem at charge two.
     It must return the repo's (and Vafa-Witten's) 30.
  E  Assembly of 276, 24, 6 for a surface with e = 24, and what other conventions would give.
"""
from fractions import Fraction as Fr
from itertools import product
import sys
import time

T0 = time.time()
OK = []


def check(label, cond):
    OK.append((label, bool(cond)))
    print("   [%s] %s" % ("ok" if cond else "FAIL", label))
    if not cond:
        print("STOP: a check failed:", label)
        sys.exit(1)


# ----------------------------------------------------------------------------- small exact tools
def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def pscale(a, c):
    return [Fr(c) * x for x in a]


def pev(a, x):
    return sum(Fr(c) * Fr(x) ** i for i, c in enumerate(a))


def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def pstr(a):
    a = ptrim(a)
    terms = []
    for i, c in enumerate(a):
        if c == 0:
            continue
        mon = "" if i == 0 else ("q" if i == 1 else "q^%d" % i)
        if i == 0:
            terms.append(str(c))
        elif c == 1:
            terms.append(mon)
        elif c == -1:
            terms.append("-" + mon)
        else:
            terms.append("%s*%s" % (c, mon))
    return " + ".join(terms).replace("+ -", "- ") if terms else "0"


def lagrange(points):
    """Polynomial of degree < len(points) through the given (x, y) points, exact."""
    out = [Fr(0)]
    for i, (xi, yi) in enumerate(points):
        term = [Fr(yi)]
        for j, (xj, _) in enumerate(points):
            if j != i:
                term = pmul(term, [Fr(-xj, xi - xj), Fr(1, xi - xj)])
        out = padd(out, term)
    return ptrim(out)


def div_qm1(a):
    """Exact division of a polynomial by (q - 1)."""
    out, carry = [], Fr(0)
    for c in reversed(a):
        carry = carry + c
        out.append(carry)
    assert out[-1] == 0, "not divisible by q - 1"
    return list(reversed(out[:-1])) or [Fr(0)]


def limit_at_one(num, den):
    num, den = [Fr(x) for x in num], [Fr(x) for x in den]
    while pev(den, 1) == 0:
        assert pev(num, 1) == 0, "pole at q = 1"
        num, den = div_qm1(num), div_qm1(den)
    return pev(num, 1) / pev(den, 1)


def radd(x, y):
    return (padd(pmul(x[0], y[1]), pmul(y[0], x[1])), pmul(x[1], y[1]))


def rscale(x, c):
    return (pscale(x[0], c), x[1])


def rmul(x, y):
    return (pmul(x[0], y[0]), pmul(x[1], y[1]))


Q1 = [Fr(0), Fr(1)]                 # the variable q (the Lefschetz class L in the note)
ONE = [Fr(1)]

# ----------------------------------------------------------------------------- 2x2 matrices mod p
def mm(a, b, p):
    return ((a[0] * b[0] + a[1] * b[2]) % p, (a[0] * b[1] + a[1] * b[3]) % p,
            (a[2] * b[0] + a[3] * b[2]) % p, (a[2] * b[1] + a[3] * b[3]) % p)


def tr(a):
    return (a[0], a[2], a[1], a[3])


def det(a, p):
    return (a[0] * a[3] - a[1] * a[2]) % p


def mv(a, v, p):
    return ((a[0] * v[0] + a[1] * v[1]) % p, (a[2] * v[0] + a[3] * v[1]) % p)


def bil(g, u, v, p):
    return (u[0] * (g[0] * v[0] + g[1] * v[1]) + u[1] * (g[2] * v[0] + g[3] * v[1])) % p


def all_mats(p):
    return product(range(p), repeat=4)


def lines(p):
    return [(1, y) for y in range(p)] + [(0, 1)]


def parallel(u, v, p):
    return (u[0] * v[1] - u[1] * v[0]) % p == 0


def forms(p):
    """The two rank-2 quadratic spaces over F_p (p odd): hyperbolic and anisotropic."""
    sq = {(x * x) % p for x in range(1, p)}
    n = next(x for x in range(2, p) if x not in sq)
    return [("split", (0, 1, 1, 0)), ("anisotropic", (1, 0, 0, (-n) % p))]


def orth_group(g, p):
    return [m for m in all_mats(p) if mm(mm(tr(m), g, p), m, p) == g]


def rank_mod(rows, p):
    rows = [list(r) for r in rows]
    r = 0
    for c in range(len(rows[0])):
        k = next((i for i in range(r, len(rows)) if rows[i][c] % p), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        inv = pow(rows[r][c], -1, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % p:
                f0 = rows[i][c]
                rows[i] = [(x - f0 * y) % p for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


# =============================================================================================
print("=" * 96)
print("A. Riemann-Roch bookkeeping on K3 (chi(O) = 2, bundles with c_1 = 0: chi = 2 rank - c_2)")


def chi(rank, c2):
    return 2 * rank - c2


c2V = 8                                              # charge 4 in the vector representation
check("chi(V) = 2, V self-dual so h^0(V) >= 1: there is always a section", chi(5, c2V) == 2)
c2_L2V = (5 - 2) * c2V                               # ch_2(Lambda^2 V) = (r - 2) ch_2(V)
check("chi(Lambda^2 V) = -4, so h^1 = 4 + 2 h^0 (moduli of dimension 4 where there are no Higgs fields)",
      chi(10, c2_L2V) == -4)


def splittings(c2, parity):
    """V = O + S_plus (x) S_minus: c_2(G_plus) + c_2(G_minus) = 2 c_2(V), c_2(G) = -xi^2 mod 4,
    G has no sections so chi(G) = 6 - c_2(G) <= 0."""
    res = 0 if parity == "even" else 2
    return [(a, 2 * c2 - a) for a in range(0, c2 + 1)
            if a % 4 == res and (2 * c2 - a) % 4 == res and a >= 6 and 2 * c2 - a >= 6]


def isotropic_types(c2, parity):
    """All sections isotropic: V from an extension of N_1 by N, c_2(V) = c_2(G_N) + 2 colength(N_1 in N)."""
    res = 0 if parity == "even" else 2
    return [(a, (c2 - a) // 2) for a in range(6, c2 + 1) if a % 4 == res and (c2 - a) % 2 == 0]


for c2, par in [(6, "even"), (6, "odd"), (8, "even"), (8, "odd")]:
    print("   c_2(V) = %d, %-4s flux:  (c_2 G_plus, c_2 G_minus) in %-12s  (c_2 G_N, colength) in %s"
          % (c2, par, splittings(c2, par), isotropic_types(c2, par)))
check("charge 3: nothing in the even class, one type (6,6) in the odd class (the repo's statement)",
      splittings(6, "even") == [] and isotropic_types(6, "even") == [] and splittings(6, "odd") == [(6, 6)])
check("charge 4, even class: only (8,8) and the extension type (8, colength 0)",
      splittings(8, "even") == [(8, 8)] and isotropic_types(8, "even") == [(8, 0)])
check("charge 4, odd class: only (6,10) and the extension type (6, colength 1)",
      splittings(8, "odd") == [(6, 10)] and isotropic_types(8, "odd") == [(6, 1)])
# Sheaves with point defects: E inside its double dual, c_2(E) = c_2(E**) + length(Q), E** a bundle with the
# same flux.  In the even class c_2(E**) would be 0, 2, 4 or 6, and there is no such bundle.
check("even class: no bundle with c_2 = 0, 2, 4, 6, so no sheaves with point defects at charge 4 (unlike the odd class)",
      all(splittings(c, "even") == [] and isotropic_types(c, "even") == [] for c in (0, 2, 4, 6)))
check("odd class for contrast: the charge-3 bundle plus two defect points reaches c_2 = 8",
      splittings(6, "odd") == [(6, 6)] and 6 + 2 == 8)
dimM = lambda c2G: c2G - 6
check("dim M(G) = c_2(G) - 6: a point at 6, a surface at 8, a fourfold at 10",
      (dimM(6), dimM(8), dimM(10)) == (0, 2, 4))
# the one even class with trivial Brauer class, v = H mod 2 on a quartic (H^2 = 4): honest bundles (2, H, c_2 = 3)
H2, r, c2S = 4, 2, 3
check("for v = H on a quartic: c_2(End_0 S) = 4 c_2 - H^2 = 8", 4 * c2S - H2 == 8)
mukai = (r, 1, Fr(H2, 2) - c2S + r)                  # (rank, multiple of H, ch_2 + rank)
check("its Mukai vector is (2, H, 1): primitive, square H^2 - 2*2*1 = 0, so M is a K3 surface, e(M) = 24",
      mukai == (2, 1, 1) and H2 - 2 * mukai[0] * mukai[2] == 0)
# tangent spaces per stratum, from chi of the summands of Lambda^2 V
chi_W, chi_G = chi(4, 8), chi(3, 8)
check("stable: Lambda^2 V = W + G_plus + G_minus, chi = 0 - 2 - 2, h^0 = 0, tangent space of dimension 4",
      chi_W + 2 * chi_G == -4)
check("split: Lambda^2(O^2 + G) = O + G^2 + G, chi = 2 - 6, h^0 = h^2 = 1, h^1 = 6 = dim(P (x) T) + dim T",
      chi(1, 0) + 3 * chi_G == -4 and 4 + 2 * 1 == 6)

# =============================================================================================
print("=" * 96)
print("B. Model 1 (bundle side): critical locus of f = z (p1 ^ p2) on so(P) x P x P, group O(P), over F_p")
print("   action of m in O(P):  z -> det(m) z,  p_i -> det(m) m p_i   (the element (m, det m) of SO(5))")

PRIMES_B = [3, 5, 7, 11, 13]
dataB = {}
for p in PRIMES_B:
    acc = {k: Fr(0) for k in ("stable", "nonsplit", "split")}
    accF = {k: Fr(0) for k in ("stable", "nonsplit", "split")}
    stab_seen = {"stable": set(), "nonsplit": set(), "split0": set(), "splitz": set()}
    hess_seen = {"stable": set(), "nonsplit": set(), "split0": set(), "splitz": set()}
    flag_seen = {"stable": set(), "nonsplit": set(), "split": set()}
    ncrit = 0
    vec = list(product(range(p), repeat=2))
    for fname, g in forms(p):
        O = orth_group(g, p)
        check("p = %2d, %-11s form: |O(P)(F_p)| = 2(p %s 1) = %d" % (p, fname, "-" if fname == "split" else "+", len(O)),
              len(O) == 2 * (p - 1 if fname == "split" else p + 1))
        iso = [u for u in lines(p) if bil(g, u, u, p) == 0]
        assert len(iso) == (2 if fname == "split" else 0)
        do_stab = p <= 7
        for z in range(p):
            for p1 in vec:
                for p2 in vec:
                    d = (p1[0] * p2[1] - p1[1] * p2[0]) % p
                    grad = (d, z * p2[1] % p, -z * p2[0] % p, -z * p1[1] % p, z * p1[0] % p)
                    if any(grad):
                        continue
                    ncrit += 1
                    if p1 == (0, 0) and p2 == (0, 0):
                        typ, sub = "split", ("split0" if z == 0 else "splitz")
                    else:
                        v = p1 if p1 != (0, 0) else p2
                        typ = "nonsplit" if bil(g, v, v, p) == 0 else "stable"
                        sub = typ
                    nfl = sum(1 for u in iso if bil(g, u, p1, p) == 0 and bil(g, u, p2, p) == 0)
                    acc[typ] += Fr(1, len(O))
                    accF[typ] += Fr(nfl, len(O))
                    flag_seen[typ].add((fname, nfl))
                    # Hessian of f in (z, x1, y1, x2, y2)
                    x1, y1 = p1
                    x2, y2 = p2
                    Hs = [[0, y2, -x2, -y1, x1],
                          [y2, 0, 0, 0, z],
                          [-x2, 0, 0, -z, 0],
                          [-y1, 0, -z, 0, 0],
                          [x1, z, 0, 0, 0]]
                    hess_seen[sub].add(rank_mod(Hs, p))
                    if do_stab:
                        st = 0
                        for m in O:
                            dm = det(m, p)
                            if (dm * z - z) % p:
                                continue
                            q1 = mv(m, p1, p)
                            q2 = mv(m, p2, p)
                            if ((dm * q1[0] - p1[0]) % p == 0 and (dm * q1[1] - p1[1]) % p == 0 and
                                    (dm * q2[0] - p2[0]) % p == 0 and (dm * q2[1] - p2[1]) % p == 0):
                                st += 1
                        stab_seen[sub].add((fname, st))
    dataB[p] = dict(F0=acc, F1=accF, ncrit=ncrit)
    print("   p = %2d: masses  stable %s   non-split %s   split %s   |  flag masses  %s  %s  %s"
          % (p, acc["stable"], acc["nonsplit"], acc["split"], accF["stable"], accF["nonsplit"], accF["split"]))
    check("p = %2d: Hessian ranks: 2 at stable and non-split points (smooth, dim 3 of 5), 4 on the Higgs line, 0 at the origin" % p,
          hess_seen["stable"] == {2} and hess_seen["nonsplit"] == {2} and hess_seen["splitz"] == {4}
          and hess_seen["split0"] == {0})
    check("p = %2d: flags: none on stable points, exactly one on every non-split point, two on split points (split form only)" % p,
          {n for _, n in flag_seen["stable"]} == {0} and flag_seen["nonsplit"] == {("split", 1)}
          and flag_seen["split"] == {("split", 2), ("anisotropic", 0)})
    if p <= 7:
        check("p = %2d: stabilisers: order 2 at stable points (the residual mu_2), trivial at non-split points, "
              "SO(P) on the Higgs line, O(P) at the origin" % p,
              {s for _, s in stab_seen["stable"]} == {2} and {s for _, s in stab_seen["nonsplit"]} == {1}
              and stab_seen["splitz"] == {("split", p - 1), ("anisotropic", p + 1)}
              and stab_seen["split0"] == {("split", 2 * (p - 1)), ("anisotropic", 2 * (p + 1))})

# fit closed forms from the data at 3, 5, 7, 11 and test them at 13
fitp = [3, 5, 7, 11]
fit = {}
fit["stable"] = lagrange([(p, dataB[p]["F0"]["stable"]) for p in fitp])
fit["nonsplit"] = lagrange([(p, dataB[p]["F0"]["nonsplit"]) for p in fitp])
fit["nonsplit_flags"] = lagrange([(p, dataB[p]["F1"]["nonsplit"]) for p in fitp])
fit["split_times_q2m1"] = lagrange([(p, dataB[p]["F0"]["split"] * (p * p - 1)) for p in fitp])
fit["splitflags_times_qm1"] = lagrange([(p, dataB[p]["F1"]["split"] * (p - 1)) for p in fitp])
print("   fitted from p = 3, 5, 7, 11 (per centre of mass, i.e. per point G of M):")
print("      stable points        F0 = %s" % pstr(fit["stable"]))
print("      non-split points     F0 = %s        F1 = %s" % (pstr(fit["nonsplit"]), pstr(fit["nonsplit_flags"])))
print("      split points         F0 = (%s)/(q^2 - 1)   F1 = (%s)/(q - 1)"
      % (pstr(fit["split_times_q2m1"]), pstr(fit["splitflags_times_qm1"])))
check("the fits are  q^2 - 1,  q + 1,  q + 1,  q^2/(q^2-1),  q/(q-1)",
      fit["stable"] == [-1, 0, 1] and fit["nonsplit"] == [1, 1] and fit["nonsplit_flags"] == [1, 1]
      and fit["split_times_q2m1"] == [0, 0, 1] and fit["splitflags_times_qm1"] == [0, 1])
p = 13
check("the fits predict the independent count at p = 13",
      pev(fit["stable"], p) == dataB[p]["F0"]["stable"] and pev(fit["nonsplit"], p) == dataB[p]["F0"]["nonsplit"]
      and pev(fit["nonsplit_flags"], p) == dataB[p]["F1"]["nonsplit"]
      and pev(fit["split_times_q2m1"], p) == dataB[p]["F0"]["split"] * (p * p - 1)
      and pev(fit["splitflags_times_qm1"], p) == dataB[p]["F1"]["split"] * (p - 1)
      and dataB[p]["F1"]["stable"] == 0)

# Milnor fibre at the origin: f is homogeneous, so the fibre is {f = 1}
mil = []
for p in [2, 3, 5, 7, 11, 13]:
    n = 0
    for z in range(1, p):
        zi = pow(z, -1, p)
        for x1, y1, x2, y2 in product(range(p), repeat=4):
            if (x1 * y2 - y1 * x2) % p == zi:
                n += 1
    mil.append((p, n))
milpoly = lagrange(mil)
print("   Milnor fibre {z (p1 ^ p2) = 1}: point counts %s" % mil)
print("      interpolating polynomial: %s,  value at q = 1: %s" % (pstr(milpoly), pev(milpoly, 1)))
check("Milnor fibre at the origin has Euler number 0 (polynomial q^4 - q^3 - q^2 + q)",
      milpoly == [0, 1, -1, -1, 1] and pev(milpoly, 1) == 0)
print("   Behrend weight of the quotient stack: nu = (-1)^(dim O_2) (-1)^(5+2) (1 - e(Milnor fibre)).")
print("      Morse-Bott point with Hessian rank r: e(Milnor fibre) = e(S^(r-1)), so nu = (-1)^r.")
nu = {"stable": (-1) ** 2, "nonsplit": (-1) ** 2, "splitz": (-1) ** 4, "split0": 1 - pev(milpoly, 1)}
print("      nu =", {k: str(v) for k, v in nu.items()})
check("all intrinsic weights are +1 on the three strata", all(v == 1 for v in nu.values()))

# =============================================================================================
print("=" * 96)
print("C. Model 2 (spinor side): rank-2 quadratic space U, commuting self-adjoint A, B, skew Phi commuting with both")
print("   = orthogonal length-two sheaves on the affine plane, with Higgs field.  Group O(U), both forms.")
dataC = {}
for p in [3, 5, 7]:
    sq = {(x * x) % p for x in range(1, p)}
    half = pow(2, -1, p)
    acc = {k: Fr(0) for k in ("pair_rational", "pair_conjugate", "nonsplit", "split")}
    accF = {k: Fr(0) for k in acc}
    for fname, g in forms(p):
        O = orth_group(g, p)
        SA = [a for a in all_mats(p) if (lambda ga: ga[1] == ga[2])(mm(g, a, p))]
        SK = [a for a in all_mats(p) if (lambda ga: ga[0] == 0 and ga[3] == 0 and (ga[1] + ga[2]) % p == 0)(mm(g, a, p))]
        assert len(SA) == p ** 3 and len(SK) == p
        iso = [u for u in lines(p) if bil(g, u, u, p) == 0]
        for A in SA:
            for B in SA:
                if mm(A, B, p) != mm(B, A, p):
                    continue
                nphi = sum(1 for F in SK if mm(F, A, p) == mm(A, F, p) and mm(F, B, p) == mm(B, F, p))
                nfl = 0
                for u in iso:
                    if parallel(mv(A, u, p), u, p) and parallel(mv(B, u, p), u, p):
                        # Phi-invariance: count pairs (Phi, line)
                        nfl += sum(1 for F in SK if mm(F, A, p) == mm(A, F, p) and mm(F, B, p) == mm(B, F, p)
                                   and parallel(mv(F, u, p), u, p))
                ta, tb = (A[0] + A[3]) * half % p, (B[0] + B[3]) * half % p
                A0 = ((A[0] - ta) % p, A[1], A[2], (A[3] - ta) % p)
                B0 = ((B[0] - tb) % p, B[1], B[2], (B[3] - tb) % p)
                if A0 == (0, 0, 0, 0) and B0 == (0, 0, 0, 0):
                    typ = "split"
                else:
                    N = A0 if A0 != (0, 0, 0, 0) else B0
                    disc = (-det(N, p)) % p              # N^2 = disc
                    typ = "nonsplit" if disc == 0 else ("pair_rational" if disc in sq else "pair_conjugate")
                acc[typ] += Fr(nphi, len(O))
                accF[typ] += Fr(nfl, len(O))
    dataC[p] = (acc, accF)
    print("   p = %d: F0 masses %s" % (p, {k: str(v) for k, v in acc.items()}))
    print("          F1 masses %s" % {k: str(v) for k, v in accF.items()})
    check("p = %d: pairs of distinct points: mass 1 each: %d rational pairs + %d conjugate pairs = p^4 - p^2, no flags"
          % (p, p * p * (p * p - 1) // 2, (p ** 4 - p * p) // 2),
          acc["pair_rational"] == Fr(p * p * (p * p - 1), 2) and acc["pair_conjugate"] == Fr(p ** 4 - p * p, 2)
          and accF["pair_rational"] == 0 and accF["pair_conjugate"] == 0)
    check("p = %d: per point of the plane the punctual strata agree with model 1 (non-split, split, and their flags)" % p,
          acc["nonsplit"] == p * p * dataB[p]["F0"]["nonsplit"] and accF["nonsplit"] == p * p * dataB[p]["F1"]["nonsplit"]
          and acc["split"] == p * p * dataB[p]["F0"]["split"] and accF["split"] == p * p * dataB[p]["F1"]["split"])
    check("p = %d: pairs per centre of mass agree with model 1 (p^2 - 1)" % p,
          acc["pair_rational"] + acc["pair_conjugate"] == p * p * dataB[p]["F0"]["stable"])

# =============================================================================================
print("=" * 96)
print("D. Calibration: the same counting with SL_2 (strict Sp(1) at charge two).  Expected total 30 on K3.")
dataD = {}
for p in [3, 5, 7]:
    sq = {(x * x) % p for x in range(1, p)}
    SL = [a for a in all_mats(p) if (a[0] + a[3]) % p == 0]
    order = p * (p * p - 1)                               # |SL_2(F_p)|, connected group: one form only
    LN = lines(p)
    acc = {k: Fr(0) for k in ("pair_rational", "pair_conjugate", "nonsplit", "split")}
    accF = {k: Fr(0) for k in acc}
    for A in SL:
        for B in SL:
            if mm(A, B, p) != mm(B, A, p):
                continue
            Phis = [F for F in SL if mm(F, A, p) == mm(A, F, p) and mm(F, B, p) == mm(B, F, p)]
            inv = [u for u in LN if parallel(mv(A, u, p), u, p) and parallel(mv(B, u, p), u, p)]
            nfl = sum(1 for F in Phis for u in inv if parallel(mv(F, u, p), u, p))
            if A == (0, 0, 0, 0) and B == (0, 0, 0, 0):
                typ = "split"
            else:
                N = A if A != (0, 0, 0, 0) else B
                disc = (-det(N, p)) % p
                typ = "nonsplit" if disc == 0 else ("pair_rational" if disc in sq else "pair_conjugate")
            acc[typ] += Fr(len(Phis), order)
            accF[typ] += Fr(nfl, order)
    dataD[p] = (acc, accF)
    print("   p = %d: F0 %s   F1 %s" % (p, {k: str(v) for k, v in acc.items()}, {k: str(v) for k, v in accF.items()}))
    n_pairs = Fr(p * p - 1, 2)
    check("p = %d: rational pair: q/(q-1) with two flags; conjugate pair: q/(q+1) with none; non-split: 1 with one flag; "
          "split: q^2/(q^2-1) with flag mass q/(q-1)" % p,
          acc["pair_rational"] == n_pairs * Fr(p, p - 1) and accF["pair_rational"] == 2 * acc["pair_rational"]
          and acc["pair_conjugate"] == n_pairs * Fr(p, p + 1) and accF["pair_conjugate"] == 0
          and acc["nonsplit"] == p + 1 and accF["nonsplit"] == p + 1
          and acc["split"] == Fr(p * p, p * p - 1) and accF["split"] == Fr(p, p - 1))

# =============================================================================================
print("=" * 96)
print("E. Assembly on a surface M with e(M) = 24")
# Point-count polynomial of a K3-type surface; only its value at 1 (the Euler number) matters in the end.
PM = [Fr(1), Fr(22), Fr(1)]                                # q^2 + 22 q + 1
PM_q2 = [Fr(1), Fr(0), Fr(22), Fr(0), Fr(1)]               # the same polynomial at q^2
eM = pev(PM, 1)
rat_pairs = pscale(padd(pmul(PM, PM), pscale(PM, -1)), Fr(1, 2))        # unordered rational pairs
conj_pairs = pscale(padd(PM_q2, pscale(PM, -1)), Fr(1, 2))              # conjugate pairs
e_pairs = pev(rat_pairs, 1) + pev(conj_pairs, 1)
e_PT = pev(pmul(PM, [1, 1]), 1)                                         # P(T_M): a P^1 bundle
print("   e(M) = %s,  e(pairs of distinct points) = %s + %s = %s,  e(P(T_M)) = %s"
      % (eM, pev(rat_pairs, 1), pev(conj_pairs, 1), e_pairs, e_PT))
check("e(Sym^2 M minus diagonal) = 276, e(P(T_M)) = 48, e(M) = 24", (e_pairs, e_PT, eM) == (276, 48, 24))

half = Fr(1, 2)
# rule: C = lim [F0 - 1/2 F1 + 3/8 F2], all weights +1 here, no two-step flags in rank-two symmetry
term_stable = (padd(rat_pairs, conj_pairs), ONE)                        # mass 1 per pair, no flags
ns = (pmul(PM, padd(fit["nonsplit"], pscale(fit["nonsplit_flags"], -half))), ONE)
sp = radd((pmul(PM, fit["split_times_q2m1"]), [-1, 0, 1]),
          (pscale(pmul(PM, fit["splitflags_times_qm1"]), -half), [-1, 1]))
t1, t2, t3 = limit_at_one(*term_stable), limit_at_one(*ns), limit_at_one(*sp)
print("   stable pairs      : %s" % t1)
print("   non-split         : e(P(T_M)) * (1 - 1/2) = %s" % t2)
print("   split             : e(M) * lim [q^2/(q^2-1) - q/(2(q-1))] = e(M) * %s = %s"
      % (limit_at_one(*radd((fit["split_times_q2m1"], [-1, 0, 1]), (pscale(fit["splitflags_times_qm1"], -half), [-1, 1]))), t3))
total = t1 + t2 + t3
print("   a_even(4) = %s + %s + %s = %s" % (t1, t2, t3, total))
check("the three terms are 276, 24, 6 and the total is 306", (t1, t2, t3, total) == (276, 24, 6, 306))

# calibration total
accs = dataD[3]
calib_pairs = limit_at_one(pmul(conj_pairs, Q1), [1, 1])                 # conjugate pairs * q/(q+1); rational pairs cancel
calib_ns = eM * 2 * half
calib_sp = eM * limit_at_one(*radd(([0, 0, 1], [-1, 0, 1]), ([0, -half], [-1, 1])))
print("   calibration (SL_2): pairs %s + non-split %s + split %s = %s   (repo and Vafa-Witten: 30)"
      % (calib_pairs, calib_ns, calib_sp, calib_pairs + calib_ns + calib_sp))
check("SL_2 calibration returns 30, the strict Sp(1) value at charge two", calib_pairs + calib_ns + calib_sp == 30)

print("   universal form:  a_even(4) = e(e-1)/2 + (5/4) e   for a surface with Euler number e")
check("e(e-1)/2 + 5e/4 at e = 24 is 306", Fr(24 * 23, 2) + Fr(5, 4) * 24 == 306)

print("   other conventions, for comparison only (none of them is the repo's rule):")
alts = [("repo rule ([B mu_2] = 1)", Fr(306)),
        ("stable pairs divided by their mu_2 (orbifold count)", Fr(276, 2) + 30),
        ("Euler number of the coarse space Sym^2 M", Fr(300)),
        ("Euler number of the resolution Hilb^2 M", Fr(324)),
        ("bundles with trivial symmetry only", Fr(24))]
for name, val in alts:
    print("      %-52s %s" % (name, val))
print("   shift 9/2 needs 1035/8 = %.3f, shift 5 with X_3 = 2400 needs 2249/32 = %.3f" % (1035 / 8, 2249 / 32))
check("no listed convention gives 1035/8 or 2249/32", all(v not in (Fr(1035, 8), Fr(2249, 32)) for _, v in alts))
w = (Fr(1035, 8) - 30) / 276
print("   weight on a stable pair that would give 1035/8 with the diagonal terms kept: %s" % w)

print("=" * 96)
print("ALL %d CHECKS PASSED in %.0f s.   a_even(4) = 276 + 24 + 6 = 306" % (len(OK), time.time() - T0))
