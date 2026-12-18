#!/usr/bin/env python3
"""Bridge objects test (Dec 18, 2026).  Exact arithmetic, standard library.

Part A  Self-dual (isometry) chart S0 _|_ O_p[-1] for Sp(1), the chart that replaces the
        P^1 of non-locally-free sheaves ker(S0 -> k_p) once only derived self-dual objects
        are allowed.  Groupoid count = |X| / |G| with X = (form on S0, form on O_p, u) and
        G = plain automorphisms rescaling the two forms; brute force over F_q.
        w = weight of one self-dual point object, torsor-summed (w=1) or O(1)-twisted (w=0).
Part B  The two Sp(1) calibrations as functions of w:
        SU(2) charge 1 (known 0)       = 24 * X0(Sp1) * w   (X0(Sp1) = 1/4; u obstructed by u (x) u)
        SO(3) odd flux, charge 5/2      = 276 + 24 * w * chart   (known 324 = 276 + 24 * 2)
Part C  SP2 charge 4 odd minus even in the same framework: odd chart S0(x)W + O_p[-1] weighs
        (5/4) w per point (doubled-rank2 note; every point of that chart has O_p[-1] as a
        factor), even chart X(x)W weighs 5/4 (no point object).
Part D  The bridge (plain kernel, weight -12, pole only at the cusp of order s) against each
        count: what it wants at charges 4..6 for s = 9/2 .. 8, given D(3) = 1/4.
Part E  Growth: which counts carry the rank-4 punctual Quot factor prod (1-q^m)^-96, the shift
        it forces, and the central charge c_L = 24 (s - 3/2) that shift would need.
"""
import sys, os, math, itertools
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "2026-12-18-bridge-audit", "scripts"))
import qs  # read-only reuse of the audit's q-series library

fails = 0
def check(ok, msg):
    global fails
    print(("ok   " if ok else "FAIL ") + msg)
    if not ok:
        fails += 1

def legendre(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

print("Part A: self-dual chart S0 _|_ O_p[-1] for Sp(1), groupoid counts over F_q")
for p in (3, 5, 7, 11):
    # X: c1 (Sp form scale on S0), c2 (orthogonal form on O_p), u in F_q^2 (self-dual mixed deformation)
    # G = F_q^* x F_q^* (lambda1, lambda2) acts by c1 -> l1^2 c1, c2 -> l2^2 c2, u -> l2 u / l1 (free on c's)
    G = (p - 1) ** 2
    plain = Fr(0); twisted = Fr(0); stable_only = Fr(0)
    for c1 in range(1, p):
        stable_only += Fr(1, p - 1)                # S0 alone: X = {c1}, G = F_q^*
        for c2 in range(1, p):
            for u in itertools.product(range(p), repeat=2):
                plain += Fr(1, G)
                twisted += Fr(legendre(c2, p), G)
    print(f"  q={p}: S0 alone {stable_only}, chart torsor-summed {plain} (= q^2), O(1)-twisted {twisted}")
    check(stable_only == 1 and plain == p * p and twisted == 0, f"q={p}: stable 1, chart q^2, twisted 0")
print("  q -> 1: the chart weighs w per point, w = 1 (torsor-summed) or 0 (twisted).")
print("  The ordinary (non-self-dual) chart is [C^2_u x C^2_v / C^*] and weighs 2 = e(P^1) per point;")
print("  the self-dual chart keeps only the diagonal (u, sigma u) and the finite isometry group.\n")

print("Part B: Sp(1) calibrations as functions of the point weight w")
X0sp1 = Fr(1, 4)
for w, name in ((Fr(1), "torsor-summed"), (Fr(0), "O(1)-twisted"), (Fr(2), "w = 2")):
    c1 = 24 * X0sp1 * w
    so3 = 276 + 24 * w
    print(f"  w = {w} ({name}): SU(2) charge 1 = {c1} (known 0), SO(3) charge 5/2 = {so3} (known 324)")
check(all(not (24 * X0sp1 * w == 0 and 276 + 24 * w == 324) for w in [Fr(n, 8) for n in range(-40, 41)]),
      "no single w passes both (scanned w = -5 .. 5 in steps of 1/8; analytically w=0 vs w=2)")

print("\nPart C: SP2 charge 4, odd minus even with derived self-dual objects")
b = Fr(5, 4)
for w in (Fr(1), Fr(0), Fr(2)):
    a = Fr(5, 4) * w
    D4 = 24 * (a - b)
    print(f"  w = {w}: odd chart a = {a}, even chart b = {b}, D(4) = 24(a-b) = {D4}")
wneed = (Fr(3, 24) + b) / Fr(5, 4)
print(f"  D(4) = 3 needs a - b = 1/8, i.e. w = {wneed}")
check(wneed == Fr(11, 10), "w for D(4) = 3 is 11/10")
print("  det(O(2)) orientation twists move the closed-point term 1/4 -> -1/4 on either side:")
for se in (1, -1):
    for so in (1, -1):
        bb = Fr(se, 4) + 1
        aa = Fr(so, 4) + 1
        print(f"    w=1, even twist {se:+d}, odd twist {so:+d}: D(4) = {24 * (aa - bb)}")

print("\nPart D: bridge predictions (plain kernel, weight -12), D(3) = 1/4 fixed")
import importlib.util
spec = importlib.util.spec_from_file_location("bv", os.path.join(HERE, "..", "..", "2026-12-18-bridge-audit", "scripts", "bridge_variants.py"))
bv = importlib.util.module_from_spec(spec); spec.loader.exec_module(bv)
counts = {
    "rule (weight 1)": [None, None, None, Fr(1, 4), Fr(42), Fr(1305), Fr(55776)],
    "Gieseker": [None, None, None, Fr(1, 4), Fr(-282), Fr(52455), Fr(-5098400)],
    "slope": [None, None, None, Fr(1, 4), Fr(18), None, None],
    "derived self-dual, w=1": [None, None, None, Fr(1, 4), Fr(0), None, None],
    "derived self-dual, w=0": [None, None, None, Fr(1, 4), Fr(-30), None, None],
}
for s in (Fr(9, 2), Fr(5), Fr(11, 2), Fr(6), Fr(13, 2), Fr(7), Fr(15, 2), Fr(8)):
    cols = bv.columns(s, 1)
    m = len(cols)
    print(f"  s = {s}: {m} free number(s), fixed by charges 0..{m-1} (0 at charges 0, 1, 2 in nonzero flux)")
    for name, D in counts.items():
        T = [Fr(0)] * 3 + [D[n] for n in range(3, 7)]
        known = [n for n in range(7) if n < 3 or D[n] is not None]
        if any(n not in known for n in range(m)):
            print(f"     {name:24s}: no test (free numbers need charges up to {m-1})"); continue
        c = qs.solve([[cols[i][n] for i in range(m)] for n in range(m)], T[:m])
        if c is None:
            print(f"     {name:24s}: singular"); continue
        pred = {n: sum(c[i] * cols[i][n] for i in range(m)) for n in range(7)}
        tests = [n for n in known if n >= m]
        if not tests:
            print(f"     {name:24s}: no test"); continue
        verdict = "fits" if all(pred[n] == T[n] for n in tests) else "FAILS"
        txt = ", ".join(f"ch{n}: wants {pred[n]} has {T[n]}" for n in tests if n >= 3)
        print(f"     {name:24s}: {verdict}  {txt}")

print("\nPart E: growth")
# coefficient growth of prod (1-q^m)^-N ~ exp(pi sqrt(2 N n / 3)); a shift s allows exp(4 pi sqrt(s n / 2)) for SP2 (F has the factor 2)
for N, what in ((96, "rank-4 punctual Quot over K3 (rule, Gieseker, slope: same weights on stable hulls)"),
                (24, "one self-dual point object per point (derived self-dual, w = 1)")):
    smin = Fr(N, 12)   # pi sqrt(2Nn/3) <= 4 pi sqrt(s n /2)  <=>  s >= N/12
    cL = 24 * (smin - Fr(3, 2))
    print(f"  N = {N:3d} ({what}): needs s >= {smin}, i.e. c_L >= {cL} (6d A3 origin gives 72, s = 9/2)")
check(Fr(96, 12) == 8, "rank-4 Quot growth forces s >= 8 (the audit's bound)")
check(Fr(24, 12) <= Fr(9, 2), "a single point object per point is compatible with s = 9/2 growth-wise")
# SU(2) control: tau -> -1/tau, rank-2 Quot prod(1-q)^-48 -> s >= 2 (true value 2)
print("  control SU(2): N = 48 with tau -> -1/tau gives s >= 2 (true 2); SU(4): N = 96 gives s >= 4 (true 4)")

# kappa/E coefficients for reference
PEinv = qs.powr(qs.PE, -1)
print("\n  kappa/E, kappa = 1/4, charges 3..8:", [str(Fr(1, 4) * PEinv[i]) for i in range(6)])
check([Fr(1, 4) * PEinv[i] for i in range(4)] == [Fr(1, 4), Fr(3), Fr(51, 2), Fr(166)], "kappa/E = 1/4, 3, 51/2, 166")
print(f"\nfailures: {fails}")
