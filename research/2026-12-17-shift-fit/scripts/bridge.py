"""Duality bridge for SP2 / SO5 Vafa-Witten on K3, written from scratch for the shift fit (17 Dec 2026).

Two independent solvers, exact rational arithmetic, standard library only.

  eigen form   (any shift s in Z/4):  D = f_o - f_e,  A_+,  A_-  as  psi_4^b R(t),  psi_4^b R_+(t),
               psi_2 psi_4^b' R_-(t)   (sp2-zeros-check.md, section 2).  The duality matrix is never imposed.
  Laurent form (2s integer):  f_v = sum_j c_v[j] h^j,  j = p, p-1, ..., -p,  with the 3x3 duality matrix imposed
               (shift-derivation.md, section 2).

Conventions:  q = exp(2 pi i tau),  F: tau -> -1/(2 tau),  E = eta(tau)^12 eta(2 tau)^12,  h = (eta(tau)/eta(2tau))^24,
Z_v = q^(-s) sum_n a_v(n) q^n,  f_v = E Z_v,  p = s - 3/2,  v = zero flux '0', one even class 'e', one odd class 'o'.
a_0(n) = X_n is the unhalved zero-flux (SP2) count.
"""
from fractions import Fraction as Fr

NE = 2**21 + 2**10 - 1     # number of even nonzero flux classes
NO = 2**21 - 2**10         # number of odd flux classes
ORDER = 16                 # power-series length


# ---------- power series in q (lists of Fractions, length ORDER) ----------
def ps_one():
    a = [Fr(0)] * ORDER
    a[0] = Fr(1)
    return a


def ps_mul(a, b):
    c = [Fr(0)] * ORDER
    for i, x in enumerate(a):
        if x:
            for j in range(ORDER - i):
                if b[j]:
                    c[i + j] += x * b[j]
    return c


def ps_shift(a, k):          # multiply by q^k, k >= 0
    return [Fr(0)] * k + a[:ORDER - k]


def ps_add(a, b, cb=1):
    return [x + cb * y for x, y in zip(a, b)]


def ps_pow(a, alpha):        # a[0] == 1, any rational exponent
    assert a[0] == 1
    alpha = Fr(alpha)
    g = [Fr(0)] * ORDER
    g[0] = Fr(1)
    for n in range(1, ORDER):
        acc = Fr(0)
        for k in range(1, n + 1):
            acc += (alpha * k - (n - k)) * a[k] * g[n - k]
        g[n] = acc / n
    return g


def euler_prod(step, power):  # prod_m (1 - q^(step m))^power
    a = ps_one()
    base = ps_one()
    for m in range(step, ORDER, step):
        f = ps_one()
        f[m] = Fr(-1)
        base = ps_mul(base, f)
    return ps_pow(base, power)


P1 = ps_mul(euler_prod(1, 12), euler_prod(2, -12))     # h^(1/2) = q^(-1/2) P1
PE = ps_mul(euler_prod(1, 12), euler_prod(2, 12))      # E       = q^(3/2)  PE
PEinv = ps_pow(PE, -1)
P1inv = ps_pow(P1, -1)
TSER = ps_add(ps_add(ps_mul(P1, P1), ps_shift(ps_one(), 1), 24),
              ps_shift(ps_mul(P1inv, P1inv), 2), 4096)   # t     = q^(-1)   TSER,  t = h + 24 + 4096/h
WSER = ps_add(P1, ps_shift(P1inv, 1), 64)                # psi_4^2 = q^(-1/2) WSER = h^(1/2) + 64 h^(-1/2)
VSER = ps_add(P1, ps_shift(P1inv, 1), -64)               # psi_2   = q^(-1/2) VSER = h^(1/2) - 64 h^(-1/2)


class Basis:
    """A basis function g = q^(-e) G(q); coefficient of q^(n-s) in g/E is [G/PE]_(n - p + e)."""

    def __init__(self, e, G):
        self.e = Fr(e)
        self.GE = ps_mul(G, PEinv)

    def coeff(self, n, p):
        m = n - p + self.e
        assert m.denominator == 1, (n, p, self.e)
        m = int(m)
        if m < 0:
            return Fr(0)
        assert m < ORDER, "raise ORDER"
        return self.GE[m]


# ---------- exact linear algebra ----------
def rref(rows):
    rows = [list(r) for r in rows]
    piv = []
    r = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        k = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        x = rows[r][c]
        rows[r] = [y / x for y in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
        if r == len(rows):
            break
    return rows[:r], piv


def left_null(A):
    """Vectors y with y^T A = 0 (A a list of rows)."""
    m = len(A)
    aug = [list(A[i]) + [Fr(int(i == j)) for j in range(m)] for i in range(m)]
    n = len(A[0])
    red, piv = rref(aug)
    out = []
    for row in red:
        if all(x == 0 for x in row[:n]):
            out.append(row[n:])
    # rref stops at len(rows); rows that are zero in the first n columns appear with pivots in the identity part
    return out


class Model:
    """Solution space of the bridge at shift s, as rows giving a_v(n) in terms of free parameters."""

    def __init__(self, s, form="eigen"):
        self.s = Fr(s)
        self.p = self.s - Fr(3, 2)
        assert (4 * self.p).denominator == 1 and self.p >= 0
        self.form = form
        if form == "eigen":
            self._build_eigen()
        else:
            self._build_laurent()

    # eigen form ---------------------------------------------------------
    def _build_eigen(self):
        p = self.p
        fl = p.numerator // p.denominator
        b = int(4 * (p - fl))
        bp = int((4 * p - 2) % 4)
        dm = p - Fr(1, 2) - Fr(bp, 4)
        assert dm.denominator == 1
        dm = int(dm)
        psi4b = ps_pow(WSER, Fr(b, 2))
        psi4bp = ps_pow(WSER, Fr(bp, 2))
        tp = [ps_one()]
        for i in range(1, fl + 2):
            tp.append(ps_mul(tp[-1], TSER))
        self.names = []
        funcs = []          # (name, kind, Basis)
        for i in range(fl + 1):
            funcs.append(("D", Basis(Fr(b, 4) + i, ps_mul(psi4b, tp[i]))))
            self.names.append("D:t^%d" % i)
        for i in range(fl + 1):
            funcs.append(("A+", Basis(Fr(b, 4) + i, ps_mul(psi4b, tp[i]))))
            self.names.append("A+:t^%d" % i)
        for i in range(dm + 1):
            funcs.append(("A-", Basis(Fr(1, 2) + Fr(bp, 4) + i, ps_mul(ps_mul(VSER, psi4bp), tp[i]))))
            self.names.append("A-:t^%d" % i)
        self.b, self.bp, self.fl, self.dm = b, bp, fl, dm
        self.funcs = funcs
        self.nparam = len(funcs)

    def _row_eigen(self, v, n):
        # f_0 = (A+ + A-)/2 ; S = 2^10 (A+ - A-) ; f_e = (S - f_0 - NO D)/(2^22 - 1) ; f_o = f_e + D
        row = []
        tot = Fr(2**22 - 1)
        for kind, bas in self.funcs:
            c = bas.coeff(n, self.p)
            if kind == "D":
                w = {"0": Fr(0), "e": -Fr(NO) / tot, "o": 1 - Fr(NO) / tot}[v]
            elif kind == "A+":
                w0 = Fr(1, 2)
                we = (Fr(2**10) - Fr(1, 2)) / tot
                w = {"0": w0, "e": we, "o": we}[v]
            else:
                w0 = Fr(1, 2)
                we = (-Fr(2**10) - Fr(1, 2)) / tot
                w = {"0": w0, "e": we, "o": we}[v]
            row.append(w * c)
        return row

    # Laurent form -------------------------------------------------------
    def _build_laurent(self):
        p = self.p
        assert (2 * p).denominator == 1, "Laurent form needs 2s integer"
        js = []
        j = p
        while j >= -p:
            js.append(j)
            j -= 1
        self.js = js
        # unknowns c_v[j]; duality:  c_u[-j] 4096^(-j) = sum_v M_uv c_v[j]
        M = [[Fr(1), Fr(NE), Fr(NO)],
             [Fr(1), Fr(2**10 - 1), Fr(-2**10)],
             [Fr(1), Fr(-(2**10 + 1)), Fr(2**10)]]
        M = [[x / 2**11 for x in r] for r in M]
        nv = 3 * len(js)
        idx = {(u, j): 3 * k + u for k, j in enumerate(js) for u in range(3)}
        cons = []
        for j in js:
            for u in range(3):
                row = [Fr(0)] * nv
                row[idx[(u, -j)]] += Fr(64) ** int(-2 * j)      # 4096^(-j), j may be a half-integer
                for v in range(3):
                    row[idx[(v, j)]] -= M[u][v]
                cons.append(row)
        # null space of the constraints = solution space
        red, piv = rref(cons)
        free = [c for c in range(nv) if c not in piv]
        basis = []
        for f in free:
            vec = [Fr(0)] * nv
            vec[f] = Fr(1)
            for r, pc in zip(red, piv):
                vec[pc] = -r[f]
            basis.append(vec)
        self.lbasis = basis
        self.nparam = len(basis)
        self.names = ["L%d" % i for i in range(len(basis))]
        # h^j / E = q^(-j-3/2) P1^(2j)/PE : Basis with e = j
        self.hb = {j: Basis(j, ps_pow(P1, 2 * j)) for j in js}
        self.idx = idx

    def _row_laurent(self, v, n):
        u = {"0": 0, "e": 1, "o": 2}[v]
        row = []
        for vec in self.lbasis:
            acc = Fr(0)
            for j in self.js:
                c = vec[self.idx[(u, j)]]
                if c:
                    acc += c * self.hb[j].coeff(n, self.p)
            row.append(acc)
        return row

    def row(self, label):
        """label like 'X3', 'e4', 'o5', or 'o5-e5'."""
        if "-" in label:
            a, b = label.split("-")
            return [x - y for x, y in zip(self.row(a), self.row(b))]
        v = {"X": "0", "e": "e", "o": "o"}[label[0]]
        n = int(label[1:])
        return self._row_eigen(v, n) if self.form == "eigen" else self._row_laurent(v, n)



class Fit:
    """Impose data (label -> value) on a Model; report freedom, consistency conditions and predictions."""

    def __init__(self, model, labels):
        self.m = model
        self.labels = list(labels)
        self.A = [model.row(l) for l in self.labels]
        red, piv = rref(self.A)
        self.rank = len(piv)
        self.free = model.nparam - self.rank

    def constraints(self):
        """Linear relations sum_i y_i * value(label_i) = 0 the data must satisfy; returned as dicts label -> coeff."""
        out = []
        for y in left_null(self.A):
            out.append({l: c for l, c in zip(self.labels, y) if c != 0})
        return out

    def consistent(self, values):
        for con in self.constraints():
            if sum(c * Fr(values[l]) for l, c in con.items()) != 0:
                return False
        return True

    def predict(self, target):
        """Return dict label -> weight with target = sum weight * value(label), or None if target is not fixed."""
        r = self.m.row(target)
        # solve y^T A = r
        m = len(self.A)
        n = len(r)
        # columns: unknown y (m); equations: n
        eqs = [[self.A[i][c] for i in range(m)] + [r[c]] for c in range(n)]
        red, piv = rref(eqs)
        for row in red:
            if all(x == 0 for x in row[:m]) and row[m] != 0:
                return None
        y = [Fr(0)] * m
        for row, pc in zip(red, piv):
            if pc < m:
                y[pc] = row[m]
        return {l: c for l, c in zip(self.labels, y) if c != 0}

    def value(self, target, values):
        w = self.predict(target)
        if w is None:
            return None
        return sum(c * Fr(values[l]) for l, c in w.items())


def fmt_form(d, const_labels=()):
    parts = []
    for l, c in d.items():
        parts.append("(%s) %s" % (c, l))
    return " + ".join(parts) if parts else "0"
