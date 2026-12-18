"""Shift = pole of the counterterm + pole of the 2d trace, calibrated on SU(N).

Part 1: SU(N) on K3 (Vafa-Witten / Tanaka-Thomas Hecke formula).  Check that
        eta^24 * Z_SU(N) has pole exactly N-1 = rank = c_L(T[K3,A_{N-1}])/24,
        so s = 1 (from eta^-24) + rank.  Also reproduce 1/4, 0, 30, 3200, 176337.
Part 2: the counterterm for SP2.  1/E, E = eta(t)^12 eta(2t)^12, has weight -12
        under F: t -> -1/(2t) and no zeros; pole 3/2.  (Uniqueness is by hand.)
Part 3: bounds.  s <= 3/2 + c/24 = 9/2 (this note), s >= 3/2 + k* = 9/2 (bridge).
Part 4: at s = 9/2, Z_odd - Z_even = kappa/E exactly; compare with the rule.
Exact rationals except the numerical modular check in part 2.
"""
from fractions import Fraction as Fr
import cmath, math

M = 40  # series length

def pmul(a, b, n=M):
    c = [Fr(0)] * n
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[:n - i]):
                c[i + j] += x * y
    return c

def euler_pow(e, step=1, n=M):
    """prod_m (1 - q^{step m})^e as a list of coefficients."""
    s = [Fr(0)] * n; s[0] = Fr(1)
    # use log-free repeated multiplication via generating recursion
    for m in range(1, n):
        if step * m >= n: break
        # multiply by (1 - x)^e with x = q^{step m}, binomial series
        f = [Fr(0)] * n
        k = 0; coef = Fr(1)
        while step * m * k < n:
            f[step * m * k] = coef
            coef = coef * (e - k) / (k + 1) * (-1)
            k += 1
        s = pmul(s, f, n)
    return s

# ---------- Part 1: SU(N) ----------
print("Part 1. SU(N) on K3: pole of eta^24 * Z_SU(N)")
# G(q) = eta^-24 = q^-1 prod (1-q^m)^-24 ; coefficients p24[n] of q^{n-1}
p24 = euler_pow(-24)
for N in (2, 3, 4, 5, 6):
    # Z_SU(N) = (1/N^2) sum_{ad=N, 0<=b<d} d * G((a tau + b)/d)
    # Work in variable x = q^{1/N}: exponent of G((a t+b)/d) term q^{(a/d)(n-1)} = x^{a^2 (n-1)} since a/d = a^2/N
    # Leading exponent of Z: max over a of a/d = a^2/N  -> a = N, d = 1: q^{-N}
    terms = {}
    for d in range(1, N + 1):
        if N % d: continue
        a = N // d
        for b in range(d):
            for n in range(len(p24)):
                ex = Fr(a, d) * (n - 1)  # power of q
                ph = cmath.exp(2j * math.pi * b * (n - 1) / d)
                terms[ex] = terms.get(ex, 0) + Fr(d, N * N) * p24[n] * Fr(round(ph.real * 10**9), 10**9)
    lead = min(e for e, v in terms.items() if abs(v) > 1e-12)
    # eta^24 = q * prod(1-q^m)^24 : multiplies by q^{+1} at leading order
    print(f"  N={N}: Z_SU(N) starts at q^{lead}, so eta^24 Z starts at q^{lead+1};"
          f" rank = {N-1}; s = 1 + rank = {N}: {lead == -N}")
# SU(2) zero-flux counts
Z2 = {}
for d, a in ((1, 2), (2, 1)):
    for b in range(d):
        for n in range(len(p24)):
            ex = Fr(a, d) * (n - 1)
            sign = (-1) ** (b * (n - 1)) if d == 2 else 1
            Z2[ex] = Z2.get(ex, 0) + Fr(d, 4) * p24[n] * sign
print("  SU(2) zero flux, charges 0..4:", [Z2.get(Fr(k - 2), 0) for k in range(5)])

# ---------- Part 2: counterterm for SP2 ----------
print("\nPart 2. Counterterm 1/E for SP2, E = eta(t)^12 eta(2t)^12")
def eta(t, terms=400):
    q = cmath.exp(2j * math.pi * t)
    p = 1
    for m in range(1, terms):
        p *= (1 - q**m)
    return cmath.exp(2j * math.pi * t / 24) * p
def E(t): return eta(t)**12 * eta(2*t)**12
for t in (0.13 + 0.71j, -0.31 + 0.52j, 0.4 + 1.1j):
    lhs = 1 / E(-1 / (2 * t)); rhs = (math.sqrt(2) * t) ** (-12) / E(t)
    print(f"  t={t}: (1/E)(F t) / [(sqrt2 t)^-12 (1/E)(t)] = {lhs/rhs:.12f}")
print("  E(t+1)/E(t) at t=0.2+0.6j:", f"{E(1.2+0.6j)/E(0.2+0.6j):.12f}", "(= exp(2 pi i 3/2) = -1)")
print("  1/E = q^{-3/2}(1 + ...): pole 3/2; no zeros or poles in the upper half plane (eta products)")

# ---------- Part 3: bounds ----------
print("\nPart 3. Shift bounds")
rows = [
    ("SU(2) <-> SO(3)", Fr(1), Fr(1), "Gamma0(2), k*=3/2: s >= 1 + 2k*/3 = 2", Fr(2), Fr(2)),
    ("SU(N), general",  Fr(1), None, "known s = N", None, None),
    ("SP2 <-> SO5",     Fr(3, 2), Fr(3), "group <T,F>, k*=3: s >= 3/2 + k* = 9/2", Fr(9, 2), None),
]
for name, ct, cl, low, lowv, known in rows:
    if cl is None:
        print(f"  {name:16s}: counterterm pole {ct}, c_L/24 = N-1, upper bound N; {low}")
        continue
    up = ct + cl
    print(f"  {name:16s}: counterterm pole {ct} + c_L/24 {cl} -> s <= {up};  {low};  so s = {up if up == lowv else '?'}"
          + (f"  (known: {known})" if known else ""))

# ---------- Part 4: kappa / E ----------
print("\nPart 4. At s = 9/2: Z_odd - Z_even = kappa/E, kappa = 1/4")
# 1/E = q^{-3/2} prod (1-q^m)^-12 (1-q^{2m})^-12 ; Z = q^{-9/2} sum a(n) q^n, so kappa/E = q^{-9/2} * kappa * q^3 * prod...
inv = pmul(euler_pow(-12), euler_pow(-12, step=2))
kap = Fr(1, 4)
rule = {3: Fr(1, 4), 4: Fr(42), 5: Fr(1305), 6: Fr(55776)}  # weight-1 odd minus even (charge6-count.md)
for k in range(3, 9):
    dual = kap * inv[k - 3]
    r = rule.get(k)
    print(f"  charge {k}: duality {dual}" + (f",  rule {r}" if r is not None else ""))
