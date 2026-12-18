#!/usr/bin/env python3
"""Does a shift of 8 or more (central charge 156 or more) hold together for SP2 / SO5 on K3?

Part A  The six-dimensional central charge, redone without assuming the answer: what c the
        twisted A3 theory gives, what a shift s needs, and whether 156 has a natural form.
Part B  Wu's 14 central charges (arXiv 0802.2047, (4.11)) under the six-dimensional reading and
        under three readings that give 156 for C2.
Part C  The bridge at shifts 9/2 to 9: how many free numbers, whether SP2 charge 3 or odd minus
        even at charges 4-6 is predicted, and the tests against the rule, Gieseker and slope.
Part D  Where the 7/2 zeros of the lower bound would sit at shift 8 (the rule's fit).
Part E  Size: the bridge at shift 8 against the Euler number of the whole moduli space of
        rank-4 sheaves, with SU(2) as the control.

Exact rationals except where marked numerical. Standard library only. Reuses the bridge audit's
qs.py and bridge_variants.py (research/2026-12-18-bridge-audit/scripts/), unchanged.
Run from anywhere: python3 -I central_charge_156.py
"""
import os, math, cmath, importlib.util
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
AUDIT = os.path.join(HERE, "..", "..", "2026-12-18-bridge-audit", "scripts")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


qs = load("qs", os.path.join(AUDIT, "qs.py"))
import sys
sys.modules["qs"] = qs
bv = load("bv", os.path.join(AUDIT, "bridge_variants.py"))

fails = 0


def check(ok, msg):
    global fails
    print(("  [ok]   " if ok else "  [FAIL] ") + msg)
    if not ok:
        fails += 1


CHI = 24
# ------------------------------------------------------------------------------------------
print("Part A: six-dimensional central charges, chi = 24")
# ------------------------------------------------------------------------------------------


def twisted(R, n, eig):
    """parent rank R, twist order n, eig = phases a (0<a<1) of sigma on the parent Cartan.
    c = c_L of T[K3, g'] = R chi; E_sigma = chi sum a(1-a)/4 (free bosons); c_check = n (c - 24 E_sigma)."""
    c = Fr(R * CHI)
    es = CHI * sum(a * (1 - a) for a in eig) / 4
    return c, es, n * (c - 24 * es)


c, es, cc = twisted(3, 2, [Fr(1, 2)])
print(f"  A3 with the Z2 flip: c = {c}, E_sigma = {es}, c_check = {cc}")
check((c, es, cc) == (72, Fr(3, 2), 72), "A3 / Z2 gives c = 72, E_sigma = 3/2, c_check = 72 (the shift run's values)")

# B2 = C2 is one theory, so the two cusps carry the same pole: c = c_check, i.e. c = 48 E_sigma.
# For a Z2 twist with n_odd sigma-odd Cartan directions: E_sigma = (3/2) n_odd, c = 24 R.
sols = []
for R in range(1, 25):
    for nodd in range(1, R + 1):
        c, es, cc = twisted(R, 2, [Fr(1, 2)] * nodd)
        if c == cc:
            sols.append((R, nodd, R - nodd, c))
print("  Z2 twists with c = c_check (parent rank R, odd directions, fixed rank, c):", sols[:6], "...")
check(all(R == 3 * nodd for R, nodd, _, _ in sols), "c = c_check exactly when R = 3 n_odd, so c = 72 n_odd")
fixed2 = [t for t in sols if t[2] == 2]
check(fixed2 == [(3, 1, 2, 72)], "with fixed rank 2 (C2 / B2) the only self-dual Z2 twist is R = 3, n_odd = 1: c = 72")
check(Fr(156) % 24 != 0 and Fr(156) % 72 != 0, "156 is neither 24 R (a parent rank) nor 72 n_odd (a self-dual Z2 twist)")
c156_check = 2 * (156 - 24 * Fr(3, 2))
check(c156_check == 240, f"with c = 156 and the A3 twist energy 3/2 the dual side has c_check = {c156_check}, not 156: "
      "the two cusps would carry different poles")
# E_sigma that 156 would need for c = c_check
check(Fr(156, 48) == Fr(13, 4) and Fr(13, 4) / Fr(3, 2) == Fr(13, 6),
      "c = c_check = 156 needs E_sigma = 13/4, i.e. 13/6 odd Cartan directions: not a twist")

print("\n  Shift from the six-dimensional side: Z = N(tau) Zhat(tau), N = 1/E (pole 3/2, T-phase -1),")
print("  Zhat = sigma-twined trace, exponents L0 - c/24 in Z (integer spin) and >= -c/24 (unitarity).")
print("  So s = 3/2 + (pole of Zhat), s in Z + 1/2, s <= 3/2 + floor(c/24).")
for N in range(2, 7):
    cL = 24 * (N - 1)
    s_bound = 1 + cL // 24          # counterterm eta^-24 has pole 1 and T-phase 1
    check(s_bound == N, f"SU({N}) control: c_L = {cL}, counterterm eta^-24, s <= 1 + floor(c_L/24) = {s_bound} = N "
          "(true value, shift_bound.py); s integer, as the SU(N) series are")
for s in (Fr(8), Fr(17, 2), Fr(9)):
    cmin_nospin = 24 * (s - Fr(3, 2))
    halfint = (s - Fr(1, 2)).denominator == 1
    cmin_spin = 24 * (s - Fr(3, 2)) if halfint else None
    print(f"   s = {s}: c >= {cmin_nospin} if c/24 may be fractional; with integer spin "
          + (f"c >= {cmin_spin}" if halfint else "impossible (s must be in Z + 1/2)"))
check(Fr(8) - Fr(1, 2) not in [Fr(k) for k in range(20)], "s = 8 is excluded by the T-phase of 1/E with integer spins")
check(24 * (Fr(17, 2) - Fr(3, 2)) == 168 == 7 * CHI, "the smallest allowed shift >= 8 is 17/2, which needs c >= 168 = 7 chi")
# twisted-sector side with c = 72: pole 2 (c/24 - E_sigma) + 3/2, E_sigma >= 0 in a unitary theory
check(2 * (Fr(72, 24) - 0) + Fr(3, 2) == Fr(15, 2), "with c = 72 the twisted side reaches at most 15/2 even with no twist "
      "energy (E_sigma = 0): below 8")
# What 8 is: SU(4) through F
s_su4 = 1 + 72 // 24
check(2 * s_su4 == 8 and Fr(96, 12) == 8, "8 = 2 x 4 = twice the SU(4) shift: the SU(4) function (c = 72, counterterm "
      "eta^-24, no twist) read in the variable tau/2; the same 8 as the growth bound of the rank-4 defects (96/12)")

# ------------------------------------------------------------------------------------------
print("\nPart B: Wu's (4.11) central charges, c = (r_long + n r_short) chi, c_check = (r_short + n r_long) chi")
# ------------------------------------------------------------------------------------------
cases = []
for m in range(2, 8):
    cases.append((f"C{m}", 2 * m - 1, 2, [Fr(1, 2)] * (m - 1), 1, m - 1))     # parent A_{2m-1}
    cases.append((f"B{m}", m + 1, 2, [Fr(1, 2)], m - 1, 1))                  # parent D_{m+1}
cases.append(("F4", 6, 2, [Fr(1, 2)] * 2, 2, 2))                               # parent E6
cases.append(("G2", 4, 3, [Fr(1, 3), Fr(2, 3)], 1, 1))                         # parent D4, Z3


def reading_6d(R, n, eig):
    c, es, cc = twisted(R, n, eig)
    return c / CHI, cc / CHI


def reading_suF(R, n, eig):
    # the parent's untwisted SU-type shift (rank + 1) seen through F's factor n, c = 24 s - 36
    s = n * (R + 1)
    v = (24 * Fr(s) - 36) / CHI
    return v, v


def reading_double(R, n, eig):
    c, es, cc = twisted(R, n, eig)
    return 2 * c / CHI + Fr(1, 2), 2 * cc / CHI + Fr(1, 2)


def reading_scale(R, n, eig):
    c, es, cc = twisted(R, n, eig)
    return Fr(13, 6) * c / CHI, Fr(13, 6) * cc / CHI


readings = [("six-dimensional: c = rank(parent) chi", reading_6d),
            ("parent shift through F: c = 24 n (R+1) - 36", reading_suF),
            ("doubled: c = 2 c_6d + chi/2", reading_double),
            ("rescaled: c = (13/6) c_6d", reading_scale)]
res = {}
for label, f in readings:
    mc = mcc = 0
    c2 = None
    for name, R, n, eig, rl, rs in cases:
        a, b = f(R, n, eig)
        wc, wcc = Fr(rl + n * rs), Fr(rs + n * rl)
        mc += (a == wc)
        mcc += (b == wcc)
        if name == "C2":
            c2 = (a * CHI, b * CHI)
    res[label] = (mc, mcc, c2)
    print(f"  {label:45s}: matches Wu's c in {mc}/14, c_check in {mcc}/14; C2 gives c = {c2[0]}, c_check = {c2[1]}")
check(res[readings[0][0]][:2] == (14, 14), "the six-dimensional reading reproduces all 14 of Wu's c and c_check (C2: 72)")
check(all(res[l][2][0] == 156 for l, _ in readings[1:]), "each of the three alternative readings gives 156 for C2")
check(all(res[l][0] <= 1 and res[l][1] <= 1 for l, _ in readings[1:]),
      "none of them reproduces more than one of Wu's 14 values on either side: Wu favours 72")

# ------------------------------------------------------------------------------------------
print("\nPart C: the bridge (plain kernel, weight -12) at shifts 9/2 to 9")
# ------------------------------------------------------------------------------------------
E1 = qs.PE                      # E = q^(3/2) PE
X0 = qs.P1                      # q^(1/2) x = P1
X0i = qs.P1inv
NQ = qs.N


def basis(s, eps):
    """columns of E^-1 (x^k + eps 64^k x^-k), k = 2p, 2p-2, ... (k > 0 when eps = -1), p = s - 3/2,
    as series in q^(n - s), n = charge 0..NQ-1."""
    p2 = int(2 * s - 3)
    assert p2 == 2 * s - 3
    ks = [k for k in range(p2, -1, -2) if not (eps == -1 and k == 0)]
    PEinv = qs.powr(E1, -1)
    cols = []
    for k in ks:
        col = [Fr(0)] * NQ
        a = qs.mul(PEinv, qs.powr(X0, k))
        lo = (p2 - k) // 2
        for i in range(NQ - lo):
            col[lo + i] += a[i]
        if k > 0:
            b = qs.mul(PEinv, qs.powr(X0i, k))
            hi = (p2 + k) // 2
            for i in range(max(0, NQ - hi)):
                col[hi + i] += eps * Fr(64) ** k * b[i]
        cols.append(col)
    return ks, cols


def pivots_ok(cols):
    m = len(cols)
    return all(cols[i][i] != 0 and all(cols[i][j] == 0 for j in range(i)) for i in range(m))


print("  combinations under F: D = Z_odd - Z_even and V+ = Z_0 + 2047 Z_even (even), V- = Z_0 - 1025 Z_even - 1024 Z_odd (odd)")
print("  shift | free numbers D, V+, V- | inputs | SP2 charge 3 predicted? | odd - even at 4,5,6 predicted?")
free = {}
for s2 in range(9, 19):
    s = Fr(s2, 2)
    kD, cD = basis(s, 1)
    km, cm = basis(s, -1)
    free[s] = (len(cD), len(cm))
    tri = pivots_ok(cD) and pivots_ok(cm)
    pred3 = len(cm) <= 3
    pred456 = [n for n in (4, 5, 6) if n >= len(cD)]
    print(f"  {str(s):5s} | {len(cD)}, {len(cD)}, {len(cm)} | charges 0..{max(len(cD), len(cm)) - 1}"
          f" | {'yes' if pred3 else 'no (input)'} | {pred456 if pred456 else 'none'}  (triangular: {tri})")
check(free[Fr(9, 2)] == (4, 3), "shift 9/2: D needs 4 numbers, V- needs 3 (the shift run's count)")
check(free[Fr(8)] == (7, 7) and free[Fr(15, 2)] == (7, 6), "shifts 15/2 and 8: 7 free numbers in D and V+ "
      "(6 or 7 in V-), fixed by charges 0..6")
check(all(free[s][1] > 3 for s in free if s >= Fr(15, 2)), "from 15/2 up the SP2 charge 3 number is an input, not a prediction")

# regression: s = 9/2, a_0(3) = 119/4 from the rule's inputs
km, cm = basis(Fr(9, 2), -1)
a0 = [Fr(5, 32), Fr(0), Fr(15, 2)]
coef = qs.solve([[cm[i][n] for i in range(3)] for n in range(3)], a0)
vm3 = sum(coef[i] * cm[i][3] for i in range(3))
check(vm3 + 1024 * Fr(1, 4) == Fr(119, 4), "regression: at shift 9/2, V-(3) + 1024 x 1/4 = a_0(3) = 119/4")

# at s = 8 two different charge-3 values are both consistent with everything below charge 7
km, cm = basis(Fr(8), -1)
Zo = [0, 0, 0, Fr(1, 4), Fr(348), Fr(129561), Fr(19087936)]
Ze = [0, 0, 0, 0, Fr(306), Fr(128256), Fr(19032160)]
ok = True
for a03 in (Fr(119, 4), Fr(2400), Fr(0), Fr(5561)):
    a0v = [Fr(5, 32), Fr(0), Fr(15, 2), a03, Fr(0), Fr(0), Fr(0)]
    V = [a0v[n] - 1025 * Ze[n] - 1024 * Zo[n] for n in range(7)]
    cf = qs.solve([[cm[i][n] for i in range(7)] for n in range(7)], V)
    ok &= cf is not None and all(sum(cf[i] * cm[i][n] for i in range(7)) == V[n] for n in range(7))
check(ok, "shift 8: a_0(3) = 119/4, 2400, 0 or 5561 each extend to a full solution; the bridge says nothing about it")

counts = {
    "rule (weight 1)": [0, 0, 0, Fr(1, 4), Fr(42), Fr(1305), Fr(55776), Fr(1569225, 2)],
    "Gieseker": [0, 0, 0, Fr(1, 4), Fr(-282), Fr(52455), Fr(-5098400), None],
    "slope": [0, 0, 0, Fr(1, 4), Fr(18), None, None, None],
}
want = {}
for s in (Fr(9, 2), Fr(5), Fr(11, 2), Fr(6), Fr(13, 2), Fr(7), Fr(15, 2), Fr(8), Fr(17, 2), Fr(9)):
    kD, cD = basis(s, 1)
    m = len(cD)
    line = []
    for name, D in counts.items():
        known = [n for n in range(len(D)) if D[n] is not None]
        if any(n not in known for n in range(m)):
            line.append(f"{name}: no test"); continue
        cf = qs.solve([[cD[i][n] for i in range(m)] for n in range(m)], D[:m])
        pred = {n: sum(cf[i] * cD[i][n] for i in range(m)) for n in range(NQ)}
        want[(s, name)] = pred
        tests = [n for n in known if n >= m]
        if not tests:
            line.append(f"{name}: no test (would want {pred[m]} at charge {m})"); continue
        verdict = "fits" if all(pred[n] == D[n] for n in tests) else "FAILS"
        line.append(f"{name}: {verdict} (" + ", ".join(f"ch{n} wants {pred[n]}, has {D[n]}" for n in tests) + ")")
    print(f"  s = {s}:")
    for l in line:
        print("      " + l)
check(want[(Fr(9, 2), "rule (weight 1)")][4] == 3 and want[(Fr(9, 2), "rule (weight 1)")][5] == Fr(51, 2)
      and want[(Fr(9, 2), "rule (weight 1)")][6] == 166, "regression: shift 9/2 wants 3, 51/2, 166 at charges 4-6")
check(want[(Fr(8), "rule (weight 1)")][7] == Fr(11585229, 2), "regression: shift 8 with the rule's charges 0-6 wants "
      "11,585,229/2 at charge 7 (the audit's number); the count is 1,569,225/2")
print(f"  Gieseker at shift 8 would want odd minus even = {want[(Fr(8), 'Gieseker')][7]} at charge 7 (not counted)")

# ------------------------------------------------------------------------------------------
print("\nPart D: the lower bound at shift 8 (s = 3/2 + k* + z, k* = 3)")
# ------------------------------------------------------------------------------------------
z = Fr(8) - Fr(3, 2) - 3
check(z == Fr(7, 2), "shift 8 needs z = 7/2 zeros of Z_odd - Z_even: the lower bound allows it, it does not cap s")


def eta(t, terms=200):
    q = cmath.exp(2j * math.pi * t)
    v = cmath.exp(2j * math.pi * t / 24)
    for n in range(1, terms):
        v *= 1 - q ** n
    return v


def xfun(t):
    return (eta(t) / eta(2 * t)) ** 12


kD, cD = basis(Fr(8), 1)
cf = qs.solve([[cD[i][n] for i in range(7)] for n in range(7)], counts["rule (weight 1)"][:7])
P = lambda xx: sum(float(cf[i]) * (xx ** kD[i] + 64 ** kD[i] * xx ** (-kD[i])) for i in range(7))
xF = xfun(1j / math.sqrt(2))       # fixed point of F
xE = xfun((1 + 1j) / 2)             # fixed point of F T^-1 type (elliptic of order 4 in <T, F>)
print(f"  x at i/sqrt2 = {xF:.6f}, x at (1+i)/2 = {xE:.6f}")
print(f"  the rule's shift-8 fit, D E = P(x): P at i/sqrt2 = {P(xF):.4e}, P at (1+i)/2 = {P(xE):.4e}")
check(abs(xF - 8) < 1e-9, "x = 8 at the F-fixed point (numerical)")
check(abs(P(xF)) > 1, "the rule's fit does not vanish at the F-fixed point i/sqrt2 (numerical)")
check(abs(xE + 8j) < 1e-9 and abs(P(xE)) < 1e-6, "it vanishes at (1+i)/2, where x = -8i (numerical)")
# structural: at x = -8i, 64/x = -x, so x^k + (64/x)^k = 0 for every odd k; odd k is exactly 2s - 3 odd, s an integer
ok = all((1j * -8) ** k + (64 / (-8j)) ** k == 0 for k in range(1, 20, 2))
check(ok, "for every integer shift, D E is odd under x -> 64/x at x = -8i and vanishes there: the zero is forced by "
      "the shift being an integer (simple zero in x), not chosen by the data")

# ------------------------------------------------------------------------------------------
print("\nPart E: size against the Euler number of the whole moduli space")
# ------------------------------------------------------------------------------------------
NP = 1300
p24 = [0] * NP                  # e(K3^[n]) = coefficients of prod (1-q^m)^-24
p24[0] = 1
sig = [0] * NP                  # sigma_1
for d in range(1, NP):
    for m in range(d, NP, d):
        sig[m] += d
for n in range(1, NP):
    p24[n] = sum(24 * sig[k] * p24[n - k] for k in range(1, n + 1)) // n
check(p24[1:6] == [24, 324, 3200, 25650, 176256], "e(K3^[n]) = 24, 324, 3200, 25650, 176256")


def su2(k):
    return Fr(p24[2 * k - 3]) if 2 * k - 3 >= 0 else Fr(0)


su2z = [su2(k) + (Fr(p24[k // 2], 4) if k % 2 == 0 else 0) for k in range(0, 40)]
check(su2z[:5] == [Fr(1, 4), 0, 30, 3200, 176337], "SU(2) zero flux = e(K3^[2k-3]) + e(K3^[k/2])/4: 1/4, 0, 30, 3200, 176337")
r = [float(su2z[k]) / p24[2 * k - 3] for k in (3, 10, 30)]
print(f"  SU(2) control: count over e(moduli) at charges 3, 10, 30: {r}")
check(abs(r[-1] - 1) < 1e-12, "SU(2): the true count is the Euler number of its moduli space to leading order (ratio -> 1)")


def S(y):
    """sum_k e(K3^[4k-15]) x^k at x = exp(-2 pi y), numerical (logs to avoid overflow)."""
    tot = 0.0
    lead = None
    for k in range(4, (NP + 15) // 4):
        n = 4 * k - 15
        if n >= NP:
            break
        lt = math.log(p24[n]) - 2 * math.pi * y * k
        lead = lt if lead is None else max(lead, lt)
    for k in range(4, (NP + 15) // 4):
        n = 4 * k - 15
        if n >= NP:
            break
        tot += math.exp(math.log(p24[n]) - 2 * math.pi * y * k - lead)
    return lead + math.log(tot)


for y in (0.5, 0.35, 0.25):
    logasym = -26 * math.log(2) + 12 * math.log(y) + 8 * math.pi / y - 8 * math.pi * y
    print(f"  y = {y}: sum e(K3^[4k-15]) x^k over 2^-26 y^12 e^(8 pi/y - 8 pi y) = {math.exp(S(y) - logasym):.8f}")
L025 = -26 * math.log(2) + 12 * math.log(0.25) + 8 * math.pi / 0.25 - 8 * math.pi * 0.25
check(abs(math.exp(S(0.25) - L025) - 1) < 1e-4,
      "rank-4 moduli of the odd class: e grows like 2^-26 y^12 e^(8 pi/y) (numerical)")
ratio8 = Fr(5, 1024) / Fr(1, 2 ** 26)
check(ratio8 == 327680, "the bridge at shift 8, (5/1024) y^12 e^(8 pi/y), is 327,680 = 5 x 2^16 times that Euler number; "
      "at 17/2 and above it is exponentially more")
tot_odd = {4: Fr(348), 5: Fr(129561), 6: Fr(19087936), 7: Fr(3198320073, 2)}
rr = [float(tot_odd[k]) / p24[4 * k - 15] for k in (4, 5, 6, 7)]
print("  rule's odd totals over e(K3^[4k-15]) at charges 4-7:", [round(v, 3) for v in rr])
check(all(rr[i] > rr[i + 1] for i in range(3)) and rr[-1] < 0.05,
      "the rule's counts fall below the Euler number of the moduli space (14.5, 0.74, 0.13, 0.04)")

print(f"\nfailures: {fails}")
