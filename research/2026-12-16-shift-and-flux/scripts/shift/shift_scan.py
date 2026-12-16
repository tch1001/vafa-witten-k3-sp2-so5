#!/usr/bin/env python3
"""
shift_scan.py  --  which normalization shift s can the SP2 <-> SO5 bridge on K3 carry?

Standard library only, exact rationals.  Run:  python3 -I shift_scan.py

Conventions (same as the repo's first-test report):
  q = exp(2 pi i tau),  F: tau -> -1/(2 tau)   (the repo calls it W)
  E(tau) = eta(tau)^12 eta(2 tau)^12 = q^{3/2} P(q),  P = prod (1-q^m)^12 (1-q^{2m})^12
  h(tau) = (eta(tau)/eta(2tau))^24 = q^{-1} prod (1+q^m)^{-24},   h(F tau) = 4096 / h(tau)
  Z_v(tau) = q^{-s} sum_n a_v(n) q^n   for the three kinds of SO5 flux on K3:
       v = 0 (one class), even nonzero (n_e classes), odd (n_o classes)
  a_0(n) = X_n are the UNHALVED zero-flux counts (repo: 5/32, 0, 15/2, 2400).
  f_v = E * Z_v  has weight zero and pole order p = s - 3/2 at the cusp.

ASSUMED (not derived here):
  A1  flux-refined duality  f_u(F tau) = 2^-11 sum_v (-1)^{u.v} f_v(tau)   (Vafa-Witten form, K3 lattice)
  A2  every flux sector has integer charge, so tau -> tau+1 is one common phase
  A3  each f_v is holomorphic on the upper half plane, meromorphic at the two cusps
Then for 2s an integer every f_v is a Laurent polynomial in h^{1/2} with exponents p, p-1, ..., -p.
"""
from fractions import Fraction as Fr
import cmath, math

N = 12  # q-orders kept


# ---------- exact q-series helpers ----------
def mul(a, b):
    out = [Fr(0)] * N
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if i + j >= N:
                break
            if y:
                out[i + j] += x * y
    return out


def binom_series(sign, m, k):
    """(1 + sign q^m)^k for any integer k, truncated."""
    out = [Fr(0)] * N
    c = Fr(1)
    j = 0
    while j * m < N:
        out[j * m] = c * (sign ** j)
        c = c * (k - j) / (j + 1)
        j += 1
    return out


def prod_pow(sign, step, k):
    """prod_{m>=1} (1 + sign q^{step m})^k."""
    out = [Fr(1)] + [Fr(0)] * (N - 1)
    m = 1
    while step * m < N:
        out = mul(out, binom_series(sign, step * m, k))
        m += 1
    return out


def shift(a, j):
    return ([Fr(0)] * j + a)[:N]


P = mul(prod_pow(-1, 1, 12), prod_pow(-1, 2, 12))
INVP = mul(prod_pow(-1, 1, -12), prod_pow(-1, 2, -12))

NE = 2 ** 21 + 2 ** 10 - 1  # even nonzero flux classes on K3
NO = 2 ** 21 - 2 ** 10      # odd flux classes
# F acting on (f_0, f_even, f_odd), from the Gauss sums on the K3 lattice mod 2
M = [[Fr(1, 2 ** 11) * x for x in row] for row in
     ([1, NE, NO], [1, 2 ** 10 - 1, -2 ** 10], [1, -(2 ** 10 + 1), 2 ** 10])]


# ---------- tiny exact linear algebra ----------
class System:
    def __init__(self, nv):
        self.nv = nv
        self.rows = []

    def copy(self):
        s = System(self.nv)
        s.rows = [r[:] for r in self.rows]
        return s

    def add(self, coeffs, rhs):
        self.rows.append([Fr(c) for c in coeffs] + [Fr(rhs)])

    def rref(self):
        rows = [r[:] for r in self.rows]
        piv = []
        r = 0
        for c in range(self.nv):
            k = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
            if k is None:
                continue
            rows[r], rows[k] = rows[k], rows[r]
            pv = rows[r][c]
            rows[r] = [x / pv for x in rows[r]]
            for i in range(len(rows)):
                if i != r and rows[i][c] != 0:
                    fct = rows[i][c]
                    rows[i] = [x - fct * y for x, y in zip(rows[i], rows[r])]
            piv.append(c)
            r += 1
        consistent = all(not (all(x == 0 for x in row[:-1]) and row[-1] != 0) for row in rows[r:])
        return rows[:r], piv, consistent

    def consistent(self):
        return self.rref()[2]

    def dim(self):
        rows, piv, ok = self.rref()
        return self.nv - len(piv) if ok else None

    def value(self, functional):
        """('fixed', val) if the linear functional is determined, ('free', None) otherwise."""
        rows, piv, ok = self.rref()
        if not ok:
            return ("inconsistent", None)
        f = [Fr(x) for x in functional]
        val = Fr(0)
        for row, c in zip(rows, piv):
            if f[c] != 0:
                k = f[c]
                f = [x - k * y for x, y in zip(f, row[:-1])]
                val += k * row[-1]
        if all(x == 0 for x in f):
            return ("fixed", val)
        return ("free", None)


class Bridge:
    """All (f_0, f_e, f_o) allowed by A1-A3 at shift s."""

    def __init__(self, s):
        self.s = Fr(s)
        p = self.s - Fr(3, 2)
        J = int(2 * p)
        assert 2 * p == J and J >= 0, "needs 2s integer and s >= 3/2"
        self.p, self.J = p, J
        # Z-series of the basis function h^{p-j}/E :  q^{-s} * [ q^j prod(1+q^m)^{-24(p-j)} / P ]
        self.z = []
        for j in range(J + 1):
            e24 = 24 * (p - j)
            assert e24.denominator == 1
            self.z.append(mul(INVP, shift(prod_pow(+1, 1, -int(e24)), j)))
        self.nv = 3 * (J + 1)
        self.sys = System(self.nv)
        for u in range(3):
            for j in range(J + 1):
                row = [Fr(0)] * self.nv
                row[self.idx(u, J - j)] += Fr(64) ** (2 * j - J)
                for v in range(3):
                    row[self.idx(v, j)] -= M[u][v]
                self.sys.add(row, 0)

    def idx(self, v, j):
        return v * (self.J + 1) + j

    def coef(self, v, n):
        """functional giving a_v(n), the charge-n coefficient of flux kind v (0 zero, 1 even, 2 odd)."""
        row = [Fr(0)] * self.nv
        for j in range(self.J + 1):
            row[self.idx(v, j)] = self.z[j][n]
        return row

    def diff(self, n):
        return [a - b for a, b in zip(self.coef(2, n), self.coef(1, n))]


RULE = [Fr(5, 32), Fr(0), Fr(15, 2), Fr(2400)]   # repo's SP2 rule counts, charges 0..3
KAPPA = Fr(1, 4)                                 # repo: one rigid odd-flux bundle at charge 3, weight 1/4
SHIFTS = [Fr(3), Fr(7, 2), Fr(4), Fr(9, 2), Fr(5), Fr(11, 2), Fr(6)]


def show(x):
    return "inconsistent" if x[0] == "inconsistent" else ("free" if x[0] == "free" else str(x[1]))


print("=" * 78)
print("0. sanity: series used")
print("   P      =", [str(x) for x in P[:5]])
print("   1/P    =", [str(x) for x in INVP[:5]])

# ---------------------------------------------------------------------------
print("=" * 78)
print("1. LOWER BOUND.  Impose only A1-A3 plus: odd-flux and even-flux counts agree below")
print("   charge 3 and differ by 1 at charge 3.  Is there any solution?")
for s in SHIFTS:
    B = Bridge(s)
    S = B.sys.copy()
    for n in range(3):
        S.add(B.diff(n), 0)
    S.add(B.diff(3), 1)
    print(f"   s = {str(s):>4}   pole order p = {str(B.p):>3}   ->  {'solutions exist' if S.consistent() else 'NO solution'}")
print("   (analytic statement: s = 3/2 + 3 + number of zeros of Z_odd - Z_even, so s >= 9/2)")

# ---------------------------------------------------------------------------
print("=" * 78)
print("2. s = 9/2 in detail (repo flux data: odd 0,0,0,1/4 ; even 0,0,0,0 for charges 0..3)")
B = Bridge(Fr(9, 2))
S = B.sys.copy()
for n in range(3):
    S.add(B.coef(2, n), 0)
S.add(B.coef(2, 3), KAPPA)
for n in range(4):
    S.add(B.coef(1, n), 0)
print("   free parameters left after flux data:", S.dim())
for n in range(3):
    print(f"   X_{n} before imposing it: {show(S.value(B.coef(0, n)))}")
    S.add(B.coef(0, n), RULE[n])
print("   free parameters after X_0, X_1, X_2 :", S.dim())
for n in range(3, 8):
    print(f"   predicted X_{n} = {show(S.value(B.coef(0, n)))}")
for n in range(3, 8):
    print(f"   predicted odd - even at charge {n} = {show(S.value(B.diff(n)))}"
          f"    (kappa * coefficient of 1/P: {KAPPA * INVP[n - 3]})")
def unit(B, v, j):
    row = [Fr(0)] * B.nv
    row[B.idx(v, j)] = 1
    return row


print("   coefficients of D = f_odd - f_even on h^3..h^-3:",
      [show(S.value([a - b for a, b in zip(unit(B, 2, j), unit(B, 1, j))])) for j in range(B.J + 1)])
print("   coefficients of f_0 - f_even on h^3..h^-3:",
      [show(S.value([a - b for a, b in zip(unit(B, 0, j), unit(B, 1, j))])) for j in range(B.J + 1)])

# X_3 as a function of kappa (odd count) and eps (even count) at charge 3
def x3(kappa, eps):
    B = Bridge(Fr(9, 2))
    S = B.sys.copy()
    for n in range(3):
        S.add(B.coef(2, n), 0)
        S.add(B.coef(1, n), 0)
        S.add(B.coef(0, n), RULE[n])
    S.add(B.coef(2, 3), kappa)
    S.add(B.coef(1, 3), eps)
    return S.value(B.coef(0, 3))[1]


c0 = x3(Fr(0), Fr(0))
ck = x3(Fr(1), Fr(0)) - c0
ce = x3(Fr(0), Fr(1)) - c0
print(f"   X_3 = {ck} * kappa + {ce} * eps + ({c0})     [kappa, eps: one odd / one even class at charge 3]")
print(f"   check at kappa=1/4, eps=0: {ck * KAPPA + c0}")
print(f"   kappa needed for X_3 = 2400 (eps = 0): {(Fr(2400) - c0) / ck} = {float((Fr(2400) - c0) / ck):.6f}")

# ---------------------------------------------------------------------------
print("=" * 78)
print("3. SCAN.  Repo flux data, then walk up the zero-flux charges.")
print("   'predicted' = fixed by the bridge from what was imposed before; 'free' = an input.")
for s in SHIFTS:
    B = Bridge(s)
    S = B.sys.copy()
    for n in range(3):
        S.add(B.coef(2, n), 0)
    S.add(B.coef(2, 3), KAPPA)
    for n in range(4):
        S.add(B.coef(1, n), 0)
    tag = ""
    if not S.consistent():
        tag = "  [no solution with the odd-flux bundle; rerun with kappa = 0]"
        S = B.sys.copy()
        for n in range(4):
            S.add(B.coef(2, n), 0)
            S.add(B.coef(1, n), 0)
    print(f" s = {str(s):>4} (p = {B.p}){tag}")
    if S.dim() == 0:
        print("     only the zero solution")
        continue
    line = []
    for n in range(6):
        kind, val = S.value(B.coef(0, n))
        if kind == "free":
            if n < 4:
                S.add(B.coef(0, n), RULE[n])
                line.append(f"X_{n}: free, set to {RULE[n]}")
            else:
                line.append(f"X_{n}: free")
        else:
            cmp = ""
            if n < 4:
                cmp = " (rule count %s%s)" % (RULE[n], "" if val == RULE[n] else ", MISMATCH")
            line.append(f"X_{n}: predicted {val}{cmp}")
        if not S.consistent():
            line.append("-> inconsistent")
            break
    for l in line:
        print("     " + l)
    print(f"     free parameters still left: {S.dim()}")

# ---------------------------------------------------------------------------
print("=" * 78)
print("4. SU(2) / SO(3) on K3: the same counting gives shift 2 and the known series")
NN = 40
g = [1] + [0] * (NN - 1)          # G = eta^-24 = q^-1 sum g_n q^n
for m in range(1, NN):
    for _ in range(24):
        for i in range(m, NN):
            g[i] += g[i - m]
print("   G coefficients:", g[:6])
zero = [Fr(g[n // 2], 4) if n % 2 == 0 else Fr(0) for n in range(8)]     # (1/4) G(2tau) in q^-2 * q^n
even = [Fr(0), Fr(0)] + [Fr(g[2 * m + 1]) for m in range(6)]             # q^-2 * q^(m+2)
print("   saturated bound: Z_0 - Z_even = X_0 / eta(2tau)^24 with X_0 = 1/4, shift 2")
print("   zero-flux counts, charges 0..5:", [str(a + b) for a, b in zip(zero, even)][:6])
print("   even-flux counts, charges 2..5:", [str(x) for x in even[2:6]])
print("   odd-flux counts, charges 3/2, 5/2, 7/2:", [g[0], g[2], g[4]])


def eta(tau, terms=400):
    qq = cmath.exp(2j * math.pi * tau)
    out = cmath.exp(2j * math.pi * tau / 24)
    for n in range(1, terms):
        out *= (1 - qq ** n)
    return out


def G(tau):
    return eta(tau) ** -24


def su2(tau):
    z0 = G(2 * tau) / 4 + (G(tau / 2) + G((tau + 1) / 2)) / 2
    ze = (G(tau / 2) + G((tau + 1) / 2)) / 2
    zo = (G(tau / 2) - G((tau + 1) / 2)) / 2
    return z0, ze, zo


for tau in (0.21 + 0.93j, -0.37 + 1.21j):
    z0, ze, zo = su2(tau)
    lhs = su2(-1 / tau)
    rhs0 = (z0 + NE * ze + NO * zo) / 2 ** 11 / tau ** 12
    rhse = (z0 + (2 ** 10 - 1) * ze - 2 ** 10 * zo) / 2 ** 11 / tau ** 12
    rhso = (z0 - (2 ** 10 + 1) * ze + 2 ** 10 * zo) / 2 ** 11 / tau ** 12
    print(f"   tau = {tau}: |S-law mismatch| zero, even, odd flux = "
          f"{abs(lhs[0] / rhs0 - 1):.1e}, {abs(lhs[1] / rhse - 1):.1e}, {abs(lhs[2] / rhso - 1):.1e}")

# ---------------------------------------------------------------------------
print("=" * 78)
print("5. numeric checks of the SP2 building blocks (floats)")


def Efun(tau):
    return (eta(tau) * eta(2 * tau)) ** 12


def hfun(tau):
    return (eta(tau) / eta(2 * tau)) ** 24


for tau in (0.21 + 0.93j, -0.37 + 0.71j):
    Ft = -1 / (2 * tau)
    print(f"   tau = {tau}: E(F tau)/(64 tau^12 E(tau)) - 1 = {abs(Efun(Ft) / (64 * tau ** 12 * Efun(tau)) - 1):.1e},"
          f"  h(F tau) h(tau)/4096 - 1 = {abs(hfun(Ft) * hfun(tau) / 4096 - 1):.1e}")

print("   orbit of 1/E(3 tau) under T and F (weight -12 action):")
names = ["1/E(3tau)", "1/E(tau/3)", "1/E((tau+1)/3)", "1/E((tau+2)/3)"]
funs = [lambda t: 1 / Efun(3 * t), lambda t: 1 / Efun(t / 3),
        lambda t: 1 / Efun((t + 1) / 3), lambda t: 1 / Efun((t + 2) / 3)]
taus = (0.21 + 0.93j, -0.37 + 0.71j, 0.11 + 1.37j)
for a in range(4):
    for b in range(4):
        ratios = [64 * t ** 12 * funs[a](-1 / (2 * t)) / funs[b](t) for t in taus]
        if max(abs(r - ratios[0]) for r in ratios) < 1e-6 * abs(ratios[0]):
            r = ratios[0]
            print(f"     F: {names[a]:>15} -> {r.real:.6g} * {names[b]}   (3^12 = {3 ** 12}, 3^-12 = {3.0 ** -12:.6g})")
    for b in range(4):
        ratios = [funs[a](t + 1) / funs[b](t) for t in taus]
        if max(abs(r - ratios[0]) for r in ratios) < 1e-6 * abs(ratios[0]):
            r = ratios[0]
            print(f"     T: {names[a]:>15} -> {r.real:+.3f} * {names[b]}")
