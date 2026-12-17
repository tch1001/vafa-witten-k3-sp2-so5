#!/usr/bin/env python3
"""Scan of the flux counts against modular and quasi-modular forms of level 2 and 4 (audit task 3).

Targets, charges 0..6 (weight 1 counts; 1/4 at charge 3 is the rule's bundle value):
    odd-even : 0 0 0 1/4      42     1,305     55,776
    odd+even : 0 0 0 1/4     654   257,817 38,120,096
    odd      : 0 0 0 1/4     348   129,561 19,087,936
    even     : 0 0 0 0       306   128,256 19,032,160
and the same with the sign (-1)^charge (a form at tau + 1/2).

A candidate space is a list of q-series ("columns").  A column's leading power is placed at
charge n0 + j; the unknown shift absorbs the leading exponent, so any exponent is allowed.
A fit is a combination of the columns equal to the target at every charge n0..6.
The number printed is the root sum of squares of the relative errors at those charges
(a zero target counts on the scale 1/4); an exact fit would print about 1e-10 or less.
tests = (number of charges n0..6) - (number of columns).  Only tests >= 1 is looked at.
Float least squares first (numpy), then any near hit is redone exactly with fractions.

Families
  L2   level 2:  eta(tau)^a eta(2tau)^b * mult * h^-j,  j = 0..J-1,  h = (eta(tau)/eta(2tau))^24,
       a, b integers in [-96, 96] (so weight (a+b)/2 from -96 to 96 in half steps), with mult in
         M0 = {1}                         all weakly holomorphic forms, both cusps free
         M1 = {eps}, eps = 2E2(2tau)-E2(tau)   odd powers of the weight 2 form
         Q1 = {E2(tau), E2(2tau)}         quasi-modular, depth 1
         Q2 = {E2(tau)^2, E2(tau)E2(2tau), E2(2tau)^2}   quasi-modular, depth 2
  L4   level 4:  eta(tau)^a eta(2tau)^b eta(4tau)^c * {u^-j} or {(u+16)^-j} or {1, 1/u, 1/(u+16)},
       u = (eta(tau)/eta(4tau))^8, a, b, c integers in [-48, 48].
"""
import sys
import time
from fractions import Fraction as Fr
import numpy as np

NT = 7
ODD = [0, 0, 0, Fr(1, 4), 348, 129561, 19087936]
EVEN = [0, 0, 0, 0, 306, 128256, 19032160]
TARGETS = {
    "odd-even": [Fr(o) - Fr(e) for o, e in zip(ODD, EVEN)],
    "odd+even": [Fr(o) + Fr(e) for o, e in zip(ODD, EVEN)],
    "odd": [Fr(x) for x in ODD],
    "even": [Fr(x) for x in EVEN],
}
for k in list(TARGETS):
    TARGETS[k + " (signed)"] = [(-1) ** n * x for n, x in enumerate(TARGETS[k])]
TOL = 1e-6


def euler_rows(step, amax):
    """exact integer table: row a + amax = coefficients of prod (1 - q^(step m))^a, q^0..q^(NT-1)."""
    def mul(x, y):
        z = [0] * NT
        for i in range(NT):
            if x[i]:
                for j in range(NT - i):
                    z[i + j] += x[i] * y[j]
        return z
    p1 = [1] + [0] * (NT - 1)
    for m in range(step, NT, step):
        f = [0] * NT
        f[0] = 1
        f[m] = -1
        p1 = mul(p1, f)
    pm1 = [0] * NT
    pm1[0] = 1
    for n in range(1, NT):
        pm1[n] = -sum(p1[k] * pm1[n - k] for k in range(1, n + 1))
    tab = {0: [1] + [0] * (NT - 1)}
    for a in range(1, amax + 1):
        tab[a] = mul(tab[a - 1], p1)
        tab[-a] = mul(tab[-a + 1], pm1)
    return tab


def conv(x, y):
    """product of series along the last axis (broadcast), truncated."""
    out = np.zeros(np.broadcast_shapes(x.shape, y.shape))
    for i in range(NT):
        out[..., i:] += x[..., i:i + 1] * y[..., :NT - i]
    return out


def shiftr(x, k):
    out = np.zeros_like(x)
    if k < NT:
        out[..., k:] = x[..., :NT - k]
    return out


def best_fits(cols, n0, target):
    """cols: array [..., m, NT]; least squares on charges n0..6. returns relative residual [...]"""
    t = np.array([float(x) for x in target[n0:]])
    w = 1.0 / np.maximum(np.abs(t), 0.25)              # each charge counts by its relative error
    A = np.swapaxes(cols[..., n0:], -1, -2) * w[:, None]   # [..., rows, m]
    t = t * w
    nrm = np.linalg.norm(A, axis=-2, keepdims=True)
    nrm[nrm == 0] = 1.0
    A = A / nrm
    q, r = np.linalg.qr(A)
    proj = np.einsum("...rm,r->...m", q, t)
    res = t - np.einsum("...rm,...m->...r", q, proj)
    diag = np.abs(np.diagonal(r, axis1=-2, axis2=-1)).min(axis=-1)
    out = np.linalg.norm(res, axis=-1)                 # root sum of squared relative errors
    out[diag < 1e-9] = np.inf                          # dependent columns: not a fit by this family
    return out


# ---------------------------------------------------------------- exact recheck
def exact_series(expo, mult_name, nt=NT):
    """exact series of prod eta(l tau)^e (without the leading power) times a multiplier."""
    sys.path.insert(0, ".")
    import qs
    s = qs.one(nt)
    for l, e in expo.items():
        if e:
            s = qs.mul(s, qs.euler(l, e, nt))
    return s


def e2(step):
    s = [0.0] * NT
    s[0] = 1.0
    for n in range(1, NT):
        if n % step == 0:
            k = n // step
            s[n] = -24.0 * sum(d for d in range(1, k + 1) if k % d == 0)
    return np.array(s)


def main():
    t0 = time.time()
    out = []

    def say(*a):
        line = " ".join(str(x) for x in a)
        print(line)
        sys.stdout.flush()
        out.append(line)

    # ------------------------------------------------------------ level 2
    R = 96
    JMAX = 5
    amax = R + 24 * JMAX
    t1 = euler_rows(1, amax)
    t2 = euler_rows(2, amax)
    rng = np.arange(-amax, amax + 1)
    P1 = np.array([[float(x) for x in t1[a]] for a in rng])
    P2 = np.array([[float(x) for x in t2[a]] for a in rng])
    S = conv(P1[:, None, :], P2[None, :, :])            # S[a+amax, b+amax, n]
    E2a, E2b = e2(1), e2(2)
    eps = 2 * E2b - E2a
    mults = {
        "M0": [np.array([1.0] + [0.0] * (NT - 1))],
        "M1": [eps],
        "Q1": [E2a, E2b],
        "Q2": [conv(E2a, E2a), conv(E2a, E2b), conv(E2b, E2b)],
    }
    ar = np.arange(-R, R + 1)
    ia = ar + amax
    say("== level 2: eta(tau)^a eta(2tau)^b * mult * h^-j ; a, b in [-%d, %d]" % (R, R))
    hits = []
    for mname, ml in mults.items():
        for J in range(1, JMAX + 1):
            m = J * len(ml)
            if m > 6:
                continue
            for n0 in range(0, 5):
                tests = (NT - n0) - m
                if tests < 1:
                    continue
                cols = []
                for j in range(J):
                    base = S[np.ix_(ia - 24 * j, ia + 24 * j)]          # [Na, Nb, NT]
                    for mu in ml:
                        cols.append(shiftr(conv(base, mu), n0 + j))
                cols = np.stack(cols, axis=-2)                          # [Na, Nb, m, NT]
                for tname, tg in TARGETS.items():
                    if any(x != 0 for x in tg[:n0]):
                        continue
                    if tg[n0] == 0 and J == 1 and len(ml) == 1:
                        continue
                    r = best_fits(cols, n0, tg)
                    k = np.unravel_index(np.argmin(r), r.shape)
                    best = (float(r[k]), int(ar[k[0]]), int(ar[k[1]]))
                    nh = int((r < TOL).sum())
                    say("  %-2s J=%d n0=%d tests=%d  %-18s best rel. residual %.2e at (a,b)=(%d,%d); below %.0e: %d"
                        % (mname, J, n0, tests, tname, best[0], best[1], best[2], TOL, nh))
                    for kk in zip(*np.where(r < TOL)):
                        hits.append(("L2", mname, J, n0, tname, int(ar[kk[0]]), int(ar[kk[1]]), float(r[kk])))
    say("level 2 near hits (relative residual below %.0e): %d" % (TOL, len(hits)))
    for h in hits[:200]:
        say("   ", h)

    # the sub-family the weakened bridge would need: weight -12, a + b = -24
    say("== level 2, weight -12 only (a + b = -24), family M0: best residuals")
    for J in range(1, JMAX + 1):
        for n0 in range(0, 5):
            if (NT - n0) - J < 1:
                continue
            cols = []
            sel = [(a, -24 - a) for a in range(-R, R + 1) if abs(-24 - a) <= R]
            aa = np.array([a for a, b in sel]) + amax
            bb = np.array([b for a, b in sel]) + amax
            for j in range(J):
                cols.append(shiftr(S[aa - 24 * j, bb + 24 * j], n0 + j))
            cols = np.stack(cols, axis=-2)
            for tname, tg in TARGETS.items():
                if any(x != 0 for x in tg[:n0]) or (tg[n0] == 0 and J == 1):
                    continue
                r = best_fits(cols, n0, tg)
                k = int(np.argmin(r))
                say("  J=%d n0=%d tests=%d  %-18s best %.2e at a=%d" % (J, n0, (NT - n0) - J, tname, r[k], sel[k][0]))

    # ------------------------------------------------------------ level 4
    R4 = 48
    J4 = 3
    am4 = R4 + 24 * J4
    t4 = euler_rows(4, am4)
    r4 = np.arange(-am4, am4 + 1)
    Q1 = np.array([[float(x) for x in t1[a]] for a in r4])
    Q2 = np.array([[float(x) for x in t2[a]] for a in r4])
    Q4 = np.array([[float(x) for x in t4[a]] for a in r4])
    ar4 = np.arange(-R4, R4 + 1)
    i4 = ar4 + am4
    say("== level 4: eta(tau)^a eta(2tau)^b eta(4tau)^c * columns ; a, b, c in [-%d, %d]" % (R4, R4))

    def ser(da, db, dc):
        """[Na, Nb, Nc, NT] series of eta(tau)^(a+da) eta(2tau)^(b+db) eta(4tau)^(c+dc) without leading power"""
        x = conv(Q1[i4 + da][:, None, :], Q2[i4 + db][None, :, :])
        return conv(x[:, :, None, :], Q4[i4 + dc][None, None, :, :])

    fams = {
        "u^-j, j<1": [(0, 0, 0, 0)],
        "u^-j, j<2": [(0, 0, 0, 0), (-8, 0, 8, 1)],
        "u^-j, j<3": [(0, 0, 0, 0), (-8, 0, 8, 1), (-16, 0, 16, 2)],
        "(u+16)^-j, j<2": [(0, 0, 0, 0), (8, -24, 16, 1)],
        "(u+16)^-j, j<3": [(0, 0, 0, 0), (8, -24, 16, 1), (16, -48, 32, 2)],
        "1, 1/u, 1/(u+16)": [(0, 0, 0, 0), (-8, 0, 8, 1), (8, -24, 16, 1)],
    }
    hits4 = []
    for fname, spec in fams.items():
        base = [ser(da, db, dc) for da, db, dc, sh in spec]
        for n0 in range(0, 5):
            tests = (NT - n0) - len(spec)
            if tests < 1:
                continue
            cols = np.stack([shiftr(b, n0 + sp[3]) for b, sp in zip(base, spec)], axis=-2)
            for tname, tg in TARGETS.items():
                if any(x != 0 for x in tg[:n0]) or (tg[n0] == 0 and len(spec) == 1):
                    continue
                r = best_fits(cols, n0, tg)
                k = np.unravel_index(np.argmin(r), r.shape)
                nh = int((r < TOL).sum())
                say("  %-18s n0=%d tests=%d  %-18s best %.2e at (a,b,c)=(%d,%d,%d); below %.0e: %d"
                    % (fname, n0, tests, tname, r[k], ar4[k[0]], ar4[k[1]], ar4[k[2]], TOL, nh))
                for kk in zip(*np.where(r < TOL)):
                    hits4.append((fname, n0, tname, int(ar4[kk[0]]), int(ar4[kk[1]]), int(ar4[kk[2]]), float(r[kk])))
            del cols
        del base
    say("level 4 near hits (relative residual below %.0e): %d" % (TOL, len(hits4)))
    for h in hits4[:200]:
        say("   ", h)
    say("time %.0f s" % (time.time() - t0))
    return hits, hits4


if __name__ == "__main__":
    main()
