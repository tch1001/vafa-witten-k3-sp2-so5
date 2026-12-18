#!/usr/bin/env python3
"""Reconciling the rule, the local (Bu-complex) model and Gieseker stability for SP2 on K3.

Standard library only. Run: python3 -I reconcile.py [outfile]

Parts
  A. Known answers: the Vafa-Witten SU(N) zero-flux series on K3 (N = 2 proved by Tanaka-Thomas,
     N = 4 the Vafa-Witten formula), from G = eta^-24.
  B. Gieseker moduli of rank r, c1 = 0 on K3 (Picard rank 1): which Mukai vectors (r, 0, r - k)
     have any semistable sheaf. Rank 2 and rank 4, charges 0..4.
  C. The local model's point-instanton step (O_p[-1] with an O(1) form as a same-phase summand),
     applied to Sp(1) = SU(2) and to Sp(2) at charge 1, with and without an O(1) sign twist.
  D. The charge 4 flux difference D(4) = 24 (a - b) under every reading on the table.
  E. The duality bridge at charge 3 fed with each reading's zero-flux values.
"""
import sys
from fractions import Fraction as Fr
from itertools import product

out = []
def say(*a):
    s = " ".join(str(x) for x in a)
    out.append(s); print(s)

def limit(f):
    h = Fr(1, 10 ** 40)
    v = f(1 + h)
    r = Fr(round(v * 4096), 4096)
    assert abs(v - r) < Fr(1, 10 ** 30), (v, r)
    return r

# ---------------- A. known answers ----------------
M = 40
def p24(n_max):
    c = [0] * (n_max + 1); c[0] = 1
    for m in range(1, n_max + 1):
        for _ in range(24):
            for i in range(m, n_max + 1):
                c[i] += c[i - m]
    return c
P = p24(M)            # G(q) = q^-1 sum_n P[n] q^n

def vw_su(N, kmax):
    """Z_SU(N) = sum_{ad=N, 0<=b<d} (d/N^2) G((a tau + b)/d); coefficient at charge k (= q-exponent + N)."""
    Z = {}
    for d in range(1, N + 1):
        if N % d: continue
        a = N // d
        for n in range(M + 1):
            if (n - 1) % d: continue           # sum over b kills the rest; leaves factor d
            e = a * (n - 1) // d
            Z[e] = Z.get(e, Fr(0)) + Fr(d * d, N * N) * P[n]
    return [Z.get(k - N, Fr(0)) for k in range(kmax + 1)]

say("== A. Known answers (Vafa-Witten formula from eta^-24) ==")
su2 = vw_su(2, 4); su4 = vw_su(4, 5)
say("SU(2), zero flux, charges 0..4:", [str(x) for x in su2])
assert su2 == [Fr(1, 4), 0, 30, 3200, 176337]
say("SU(4), zero flux, charges 0..5:", [str(x) for x in su4])
say("  -> SU(4) has nothing at charges 1, 2, 3")

# ---------------- B. Gieseker moduli ----------------
def has_stable(r, s):
    """stable sheaf with Mukai vector (r, 0, s), r > 0, Picard rank 1, c1 = 0: w^2 = -2rs.
    Exists iff w^2 >= 0, or w^2 = -2 and w primitive (Mukai, Yoshioka, Kuleshov)."""
    w2 = -2 * r * s
    if w2 >= 0: return True
    from math import gcd
    return w2 == -2 and gcd(r, abs(s)) == 1

def semistable_types(r, s):
    """all multisets of JH factor vectors (r_i, 0, s_i), each with a stable sheaf, summing to (r, s),
    with s_i / r_i = s / r (Gieseker: equal reduced Hilbert polynomials; c1 = 0 throughout)."""
    res = []
    def rec(rr, ss, minr, acc):
        if rr == 0:
            if ss == 0: res.append(tuple(acc))
            return
        for ri in range(minr, rr + 1):
            if (s * ri) % r: continue
            si = s * ri // r
            if has_stable(ri, si):
                rec(rr - ri, ss - si, ri, acc + [(ri, si)])
    rec(r, s, 1, [])
    return res

say("\n== B. Gieseker-semistable sheaves of rank r, c1 = 0, charge k: Mukai vector (r, 0, r - k) ==")
for r in (2, 4):
    for k in range(0, 5):
        t = semistable_types(r, r - k)
        say(f"rank {r}, charge {k}: v^2 = {-2*r*(r-k)}, JH types {t if t else 'none (moduli empty)'}")
say("rank 4, charges 1..3: empty, matching SU(4) = 0 there; rank 2 charge 1 empty, matching SU(2) = 0")

say("\nEvery rule object at zero-flux charge k <= 3 is F = ker(O^4 -> Q), len Q = k (by hand):")
say("  the constant sections k^4 -> H^0(Q) have a kernel of dimension >= 4 - k >= 1, so O (x) v lies in F;")
say("  reduced chi: O gives 2, F gives (8 - k)/4 < 2, so F is Gieseker-unstable as a sheaf.")
for k in (1, 2, 3):
    say(f"  k={k}: kernel dim >= {4-k}; p(O) = 2 > p(F) = {Fr(8-k,4)}")

# ---------------- C. the point-instanton step ----------------
def GLo(k, q):
    r = 1
    for i in range(k): r *= q ** k - q ** i
    return r
def Spo(m, q):
    r = q ** (m * m)
    for i in range(1, m + 1): r *= q ** (2 * i) - 1
    return r
A_ = lambda k, q: Fr(q ** (k * k - k), GLo(k, q))
S_ = lambda m, q: Fr(q ** (2 * m * m), Spo(m, q))
X0 = {1: lambda q: S_(1, q) - Fr(1, 2) * A_(1, q),
      2: lambda q: S_(2, q) - Fr(1, 2) * (A_(1, q) * S_(1, q) + A_(2, q)) + Fr(3, 8) * A_(1, q) ** 2}

say("\n== C. The local model's charge 1 step: O^{2m} + O_p[-1], moment map u (x) u kills u ==")
say("weight per point = X_0(Sp(m)) x [O(1)-torsor sum]; torsor sum = 1/2 + 1/2 (untwisted) or 1/2 - 1/2 (O(1) sign twist)")
for m, name, known in ((1, "Sp(1) = SU(2)", "0 (Tanaka-Thomas)"), (2, "Sp(2)", "rule 0")):
    x0 = limit(X0[m])
    say(f"{name}: X_0 = {x0}; charge 1 = 24 x {x0} = {24*x0} untwisted, 0 with the O(1) twist; known {known}")
assert limit(X0[1]) == Fr(1, 4) and limit(X0[2]) == Fr(5, 32)
say("Sp(1) with the Behrend signs (-1)^rank(phi) instead of nu = 1 (repo note defect-strata-self-dual-model.md):")
say("  strata -1/4, -1/2, 0 per point -> 24 x (-3/4) = -18. Either way not 0: the step fails SU(2).")

# ---------------- D. D(4) ----------------
say("\n== D. Charge 4, odd minus even flux: D(4) = 24 (a - b) ==")
# Gieseker reading of the odd defect stratum: u = (u+, u-) both nonzero and not parallel, mod torus, scale, swap
def gies_odd(q):
    pts = (q + 1) * (q + 1) - (q + 1)        # P1 x P1 minus diagonal, over F_q
    return Fr(pts, 2)                         # the swap acts freely there
a_g = limit(gies_odd)
say(f"Gieseker reading of the odd defect family: (P1 x P1 minus diagonal)/swap, count (q^2+q)/2 -> {a_g}")
rows = [("rule (Gomez-Sols, isotropic subsheaves only)", Fr(3), Fr(5, 4)),
        ("local model, untwisted", Fr(5, 4), Fr(5, 4)),
        ("local model, det(O(2)) twist on odd side", Fr(3, 4), Fr(5, 4)),
        ("local model, det(O(2)) twist on even side", Fr(5, 4), Fr(3, 4)),
        ("local model, O(1) sign twist (rescues charge 1)", Fr(0), Fr(5, 4)),
        ("local model, O(1) twist + det twist on even side", Fr(0), Fr(3, 4)),
        ("Gieseker stability of the underlying sheaf", a_g, Fr(5, 4))]
for name, a, b in rows:
    say(f"  {name:52s} a = {str(a):4s} b = {str(b):4s} D(4) = {24*(a-b)}")
say("  duality at s = 9/2: D(4) = 12 kappa = 3 (needs a - b = 1/8)")

# ---------------- E. bridge at charge 3 ----------------
say("\n== E. Bridge at s = 9/2: X3 = 1024 kappa + 1025 eps - 872 X0 + 222 X1 - 12 X2 ==")
kappa, eps = Fr(1, 4), Fr(0)
def bridge(X0v, X1, X2): return 1024 * kappa + 1025 * eps - 872 * X0v + 222 * X1 - 12 * X2
for name, x0, x1, x2, x3 in (("rule", Fr(5, 32), Fr(0), Fr(15, 2), Fr(2400)),
                             ("Gieseker", Fr(5, 32), Fr(0), Fr(0), Fr(0))):
    say(f"  {name:9s}: X0..X2 = {x0}, {x1}, {x2} -> bridge predicts X3 = {bridge(x0,x1,x2)}; the reading itself gives {x3}")
say("  local model: X1 = 15/4 but X2 never computed and the model fails SU(2) at charge 1, so no entry")
need = Fr(872, 1024) * Fr(5, 32)
say(f"  for Gieseker's X1 = X2 = X3 = 0 the bridge would need kappa = 872 X0 / 1024 = {need} (X0 = 5/32)")
say("  ratio test (no kappa): D(4)/D(3) duality 12, rule 168, Gieseker", 24 * (a_g - Fr(5, 4)) / kappa)

if len(sys.argv) > 1:
    open(sys.argv[1], "w").write("\n".join(out) + "\n")
