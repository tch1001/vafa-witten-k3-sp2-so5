"""Throwaway check: what does the repo's S-duality bridge say at charges 0, 1, 2?

Exact arithmetic, standard library only. Conventions follow
outputs/sp2-so5-first-test.py and outputs/sp2-so5-checks.py in the repo:
  z_v = eta(tau)^12 eta(2tau)^12 Z_v  (weight zero), v in {zero, even, odd}
  z(W tau) = S z(tau),  W tau = -1/(2 tau),  h(W tau) = 4096/h(tau)
  z_0 = q^-3 P X,  z_e = q^-3 P U_e,  z_o = q^-3 P U_o.
"""
from fractions import Fraction as F
from math import comb

N = 12  # series length

# ---------- q-series helpers ----------

def mul(a, b):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(N)]


def binom_series(step, exponent, sign):
    """(1 + sign q^step)^exponent."""
    out = [F(0)] * N
    for i in range(0, (N - 1) // step + 1):
        c = comb(exponent, i) if exponent >= 0 else (-1) ** i * comb(i - exponent - 1, i)
        out[i * step] = F(c * sign ** i)
    return out


def product(pairs):
    out = [F(1)] + [F(0)] * (N - 1)
    for step, exponent, sign in pairs:
        out = mul(out, binom_series(step, exponent, sign))
    return out


P = product([(m, 12, -1) for m in range(1, N)] + [(2 * m, 12, -1) for m in range(1, N)])
Pinv = product([(m, -12, -1) for m in range(1, N)] + [(2 * m, -12, -1) for m in range(1, N)])
# H = q h = prod (1+q^m)^-24 ; Hinv = 1/H
H = product([(m, -24, +1) for m in range(1, N)])
Hinv = product([(m, 24, +1) for m in range(1, N)])


def power(series, n):
    out = [F(1)] + [F(0)] * (N - 1)
    for _ in range(n):
        out = mul(out, series)
    return out


def shift(series, k):
    """Multiply by q^k, k >= 0."""
    return ([F(0)] * k + series)[:N]


# ---------- 1. The global relation and what feeds 119/4 ----------
Dlog = [F(1)] + [F(0)] * (N - 1)
for m in range(1, N):
    for i in range(1, (N - 1) // m + 1):
        Dlog[i * m] += 24 * m * (-1) ** (i - 1)
DP = mul(Dlog, P)
weights = DP[3::-1]
print("L0 weights (charges 0..3):", [int(w) for w in weights])
x = [F(5, 32), F(0), F(15, 2)]
target = F(256)
x3 = target - sum(w * xi for w, xi in zip(weights, x))
print("Required X3 from (5/32, 0, 15/2):", x3)
print("  = 256 - 872*X0 + 222*X1 - 12*X2; sensitivities dX3/d(X0,X1,X2) = (-872, +222, -12)")
assert x3 == F(119, 4)

# ---------- 2. Flux-refined law: how many free numbers, and which ----------
N_EVEN = 2 ** 21 + 2 ** 10 - 1
N_ODD = 2 ** 21 - 2 ** 10
S = [[F(v, 2048) for v in row] for row in
     [[1, N_EVEN, N_ODD], [1, 1023, -1024], [1, -1025, 1024]]]

M = 6  # allow Laurent polynomials in h with exponents -M..M
EXPS = list(range(-M, M + 1))
# unknowns: coefficient of h^j in z_v, index (v, j)
idx = {(v, j): n for n, (v, j) in enumerate((v, j) for v in range(3) for j in EXPS)}
rows, rhs = [], []


def add(eq, value=F(0)):
    row = [F(0)] * len(idx)
    for key, coeff in eq.items():
        row[idx[key]] += coeff
    rows.append(row)
    rhs.append(F(value))


# Duality: coefficient of h^j in z_v(W tau) is 4096^(-j) * coeff_{v,-j}
for v in range(3):
    for j in EXPS:
        eq = {(v, -j): F(4096) ** (-j)}
        for u in range(3):
            eq[(u, j)] = eq.get((u, j), F(0)) - S[v][u]
        add(eq)
# Pole order at infinity at most three in every sector (charges start at 0)
for v in range(3):
    for j in EXPS:
        if j > 3:
            add({(v, j): F(1)})


def solve_rank(rows, rhs):
    """Row reduce [rows | rhs]; return (rank, consistent, reduced matrix, pivots)."""
    m = [r[:] + [b] for r, b in zip(rows, rhs)]
    ncol = len(rows[0])
    piv, r = [], 0
    for c in range(ncol):
        p = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        pv = m[r][c]
        m[r] = [a / pv for a in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        piv.append(c)
        r += 1
    consistent = all(any(a != 0 for a in row[:-1]) or row[-1] == 0 for row in m)
    return r, consistent, m, piv


rank0, ok0, _, _ = solve_rank(rows, rhs)
print("\nFlux-refined law with pole order <= 3 at infinity in all three sectors:")
print("  free parameters =", len(idx) - rank0, "(consistent:", ok0, ")")

# Now add the repo's nonzero-flux counts: U_e = O(q^4), U_o = q^3/4 + O(q^4).
# In h-language: z_e has no h^j with j >= 0; z_o has none with j >= 1 and constant 1/4.
rows1, rhs1 = [r[:] for r in rows], rhs[:]


def add1(eq, value=F(0)):
    row = [F(0)] * len(idx)
    for key, coeff in eq.items():
        row[idx[key]] += coeff
    rows1.append(row)
    rhs1.append(F(value))


for j in range(0, 4):
    add1({(1, j): F(1)})
for j in range(1, 4):
    add1({(2, j): F(1)})
add1({(2, 0): F(1)}, F(1, 4))
rank1, ok1, red, piv = solve_rank(rows1, rhs1)
free = [k for k in idx if idx[k] not in piv]
print("After imposing the repo's nonzero-flux counts through charge 3:")
print("  free parameters =", len(idx) - rank1, "(consistent:", ok1, ")")
print("  free unknowns (sector, power of h):", free)


def solve_with(c3, c2, c1):
    rows2, rhs2 = [r[:] for r in rows1], rhs1[:]
    for j, val in ((3, c3), (2, c2), (1, c1)):
        row = [F(0)] * len(idx)
        row[idx[(0, j)]] = F(1)
        rows2.append(row)
        rhs2.append(F(val))
    rank2, ok2, red2, piv2 = solve_rank(rows2, rhs2)
    assert ok2 and rank2 == len(idx), (rank2, ok2)
    sol = {}
    for r, c in enumerate(piv2):
        sol[c] = red2[r][-1]
    return {k: sol[idx[k]] for k in idx}


def c_from_x(x0, x1, x2):
    """Match the q^-3, q^-2, q^-1 terms of z_0 = q^-3 P X = sum c_j h^j."""
    lead = mul(P, [x0, x1, x2] + [F(0)] * (N - 3))  # coefficients of q^-3 .. upward
    h3, h2, h1 = power(H, 3), power(H, 2), H
    c3 = lead[0]
    c2 = lead[1] - c3 * h3[1]
    c1 = lead[2] - c3 * h3[2] - c2 * h2[1]
    return c3, c2, c1


def series_from_sol(sol, v):
    """q^3 * z_v as a q-series, then divide by P to get the charge series."""
    out = [F(0)] * N
    for j in EXPS:
        c = sol[(v, j)]
        if c == 0:
            continue
        # h^j = q^-j H^j ; q^3 h^j = q^(3-j) H^j
        base = power(H, j) if j >= 0 else power(Hinv, -j)
        term = shift(base, 3 - j)
        out = [a + c * b for a, b in zip(out, term)]
    return mul(out, Pinv)


# Any (X0, X1, X2) is allowed: try a few arbitrary triples
for trial in [(F(5, 32), F(0), F(15, 2)), (F(1), F(0), F(0)), (F(0), F(1), F(0)),
              (F(0), F(0), F(1)), (F(-7, 3), F(11, 5), F(13))]:
    sol = solve_with(*c_from_x(*trial))
    X = series_from_sol(sol, 0)
    assert X[:3] == list(trial)
    assert X[3] == 256 - 872 * trial[0] + 222 * trial[1] - 12 * trial[2]
print("  every tried (X0,X1,X2) gives a unique, consistent solution; X3 follows the linear rule.")

# ---------- 3. What the repo's inputs imply elsewhere ----------
c3, c2, c1 = c_from_x(*x)
print("\nRepo inputs (5/32, 0, 15/2): c3, c2, c1 =", c3, c2, c1)
sol = solve_with(c3, c2, c1)
print("  z_0 coefficients of h^3..h^-3:", [str(sol[(0, j)]) for j in range(3, -4, -1)])
print("  z_e coefficients of h^0..h^-3:", [str(sol[(1, j)]) for j in range(0, -4, -1)])
print("  z_o coefficients of h^0..h^-3:", [str(sol[(2, j)]) for j in range(0, -4, -1)])
X = series_from_sol(sol, 0)
Ue = series_from_sol(sol, 1)
Uo = series_from_sol(sol, 2)
print("  predicted Sp(2) zero sector X, charges 0..7:", [str(v) for v in X[:8]])
print("  predicted one even nonzero SO(5) flux, charges 0..7:", [str(v) for v in Ue[:8]])
print("  predicted one odd SO(5) flux, charges 0..7:", [str(v) for v in Uo[:8]])

# Triangular map: X0, X1, X2 <-> nonzero-flux counts at charges 6, 5, 4
print("\nDependence of dual-side numbers on the low Sp(2) charges (even flux):")
basis = {}
for name, trial in (("X0", (F(1), F(0), F(0))), ("X1", (F(0), F(1), F(0))), ("X2", (F(0), F(0), F(1)))):
    s = solve_with(*c_from_x(*trial))
    s0 = solve_with(*c_from_x(F(0), F(0), F(0)))
    ue = [a - b for a, b in zip(series_from_sol(s, 1), series_from_sol(s0, 1))]
    basis[name] = ue
    print("  d U_e[4..6] / d", name, "=", [str(v) for v in ue[4:7]])

# ---------- 4. SO(5) zero sector at charge zero (same Lie algebra) ----------

class Poly:
    """Polynomials in x = L - 1 with Fraction coefficients."""
    def __init__(self, c):
        self.c = [F(v) for v in c]
        while len(self.c) > 1 and self.c[-1] == 0:
            self.c.pop()

    def __add__(self, o):
        o = o if isinstance(o, Poly) else Poly([o])
        n = max(len(self.c), len(o.c))
        return Poly([(self.c[i] if i < len(self.c) else 0) + (o.c[i] if i < len(o.c) else 0) for i in range(n)])
    __radd__ = __add__

    def __neg__(self):
        return Poly([-v for v in self.c])

    def __sub__(self, o):
        o = o if isinstance(o, Poly) else Poly([o])
        return self + (-o)

    def __mul__(self, o):
        o = o if isinstance(o, Poly) else Poly([o])
        out = [F(0)] * (len(self.c) + len(o.c) - 1)
        for i, a in enumerate(self.c):
            for j, b in enumerate(o.c):
                out[i + j] += a * b
        return Poly(out)
    __rmul__ = __mul__

    def __pow__(self, n):
        out = Poly([1])
        for _ in range(n):
            out = out * self
        return out

    def order(self):
        return next(i for i, v in enumerate(self.c) if v != 0)


Lp = Poly([1, 1])  # L = 1 + x


def lim(terms):
    """terms: list of (coefficient, numerator Poly, denominator Poly). Limit of the sum at x=0."""
    den = Poly([1])
    for _, _, d in terms:
        den = den * d
    num = Poly([0])
    for coef, n, d in terms:
        rest = Poly([1])
        for _, _, d2 in terms:
            if d2 is not d:
                rest = rest * d2
        num = num + coef * n * rest
    k = den.order()
    assert all(v == 0 for v in num.c[:k]), "pole does not cancel"
    return (num.c[k] if k < len(num.c) else F(0)) / den.c[k]


L = Lp
# Sp(4): empty, line (GL1 x Sp2), Lagrangian plane (GL2), full flag (GL1^2)
sp4 = lim([(F(1), L ** 6, (L ** 2 - 1) * (L ** 4 - 1)),
           (F(-1, 2), L ** 3, (L - 1) * (L ** 2 - 1)),      # a1*b1
           (F(-1, 2), L ** 3, (L - 1) * (L ** 2 - 1) * Poly([1])),  # a2
           (F(3, 8), L ** 2, (L - 1) ** 2)])
# SO(5): [so5/SO5] = L^10/[SO5], [SO5] = L^4 (L^2-1)(L^4-1);
# isotropic line: Levi GL1 x SO3, [SO3] = L (L^2-1); isotropic plane: Levi GL2; full flag GL1^2.
so5 = lim([(F(1), L ** 6, (L ** 2 - 1) * (L ** 4 - 1)),
           (F(-1, 2), L * L ** 3, (L - 1) * L * (L ** 2 - 1)),
           (F(-1, 2), L ** 4, L * (L - 1) * (L ** 2 - 1) * Poly([1])),
           (F(3, 8), L ** 2, (L - 1) ** 2)])
print("\nCharge zero, same flag rule on the trivial bundle: Sp(4) ->", sp4, ", SO(5) ->", so5)
assert sp4 == so5 == F(5, 32)

# Rank series at charge zero: is 1/4, 5/32 the start of (1-z)^(-1/4)?
coef = [F(1)]
for n in range(1, 4):
    coef.append(coef[-1] * (F(1, 4) + n - 1) / n)
print("(1-z)^(-1/4) coefficients:", [str(v) for v in coef])


# ---------- 5. Linear dependence of the completed series on (X0, X1, X2) ----------

def series(trial, v):
    return series_from_sol(solve_with(*c_from_x(*trial)), v)


zero = (F(0), F(0), F(0))
units = [(F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(1))]
print("\nCompleted series as linear forms in (X0, X1, X2):")
for v, name in ((0, "X, Sp(2) zero sector"), (1, "U_e, one even nonzero flux"), (2, "U_o, one odd flux")):
    base = series(zero, v)
    cols = [[a - b for a, b in zip(series(u, v), base)] for u in units]
    print(" ", name)
    for k in range(3, 8):
        print(f"    charge {k}: {base[k]} + ({cols[0][k]})*X0 + ({cols[1][k]})*X1 + ({cols[2][k]})*X2")
X = series((F(5, 32), F(0), F(15, 2)), 0)
assert X[5] == -218448 and X[4] == F(546939, 32)
print("  With X0 = 5/32, X1 = 0: X5 = -215088 - 448*X2, negative for every X2 > -480.1")
print("  With X1 = 0, X2 >= 0: X5 >= 0 needs X0 <=", F(26112, 1543680), "~", float(F(26112, 1543680)))

# ---------- 6. Cross-check against the repo's one-sided identities ----------
for trial in [(F(5, 32), F(0), F(15, 2)), (F(-7, 3), F(11, 5), F(13))]:
    sol = solve_with(*c_from_x(*trial))
    Xs = series_from_sol(sol, 0)
    a = [v / 2 for v in Xs]
    C3 = a[6] - 60*a[5] + 1470*a[4] - 12184*a[3] - 312255*a[2] + 13668252*a[1] - 289053890*a[0]
    C4 = (a[7] - 84*a[6] + 3186*a[5] - 66072*a[4] + 519963*a[3] + 14067756*a[2]
          - 658721402*a[1] + 15496965864*a[0])
    assert C3 == 2 ** 24 * Xs[0] and C4 == 0
    Ue, Uo = series_from_sol(sol, 1), series_from_sol(sol, 2)
    B = [x + N_EVEN * e + N_ODD * o for x, e, o in zip(Xs, Ue, Uo)]
    w = [872, -222, 12, 1]
    assert sum(wi * bi for wi, bi in zip(w, B)) == 4096 * sum(wi * ai for wi, ai in zip(w, a))
print("\nCompleted series satisfy the repo's identities C3(A) = 2^24 b0, C4(A) = 0 and L(B) = 4096 L(A).")
