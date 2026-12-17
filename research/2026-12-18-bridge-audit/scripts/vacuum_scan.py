#!/usr/bin/env python3
"""Scan for a "vacuum sum": the flux counts as a combination of at most three weight -12 eta
products at rescaled arguments (audit task 3, second part).

Base functions (all of weight -12):
    eta(r1 tau)^x eta(r2 tau)^y,   (x, y) in {(-24, 0), (-12,-12), (-8,-16), (-16,-8), (-36, 12), (12,-36)},
    r1, r2 in {1/6, 1/4, 1/3, 1/2, 2/3, 3/4, 1, 4/3, 3/2, 2, 3, 4, 6}.
This contains eta^-24 and 1/E = eta(tau)^-12 eta(2tau)^-12 at every argument a tau / d with a, d | 12
(the Vafa-Witten and Hecke-type sums), products mixing two arguments, and h^(+-1)/E.

An element is the part of a base function with exponents in one class modulo 1 (these parts
span the translates tau -> tau + b), optionally with the sign (-1)^n along the class
(tau -> tau + 1/2 on that part).  Elements in the same class can be added; the class fixes the
shift modulo 1 and the common T phase.  For every class, every shift s in [3, 12] in that class
and every target, the script looks for 1, 2 or 3 elements whose combination equals the target at
all charges up to 6, including the zeros at charges 0..2 and at negative charge.

tests = (number of charges where the target or an element is nonzero) - (number of elements).
Only tests >= 1 counts.  Float prefilter (Gram matrices), then least squares, then exact fractions.
"""
import sys
import time
from fractions import Fraction as Fr
from math import gcd
import numpy as np

ODD = [0, 0, 0, Fr(1, 4), 348, 129561, 19087936]
EVEN = [0, 0, 0, 0, 306, 128256, 19032160]
TARGETS = {
    "odd-even": [Fr(o) - Fr(e) for o, e in zip(ODD, EVEN)],
    "odd+even": [Fr(o) + Fr(e) for o, e in zip(ODD, EVEN)],
    "odd": [Fr(x) for x in ODD],
    "even": [Fr(x) for x in EVEN],
}
RS = [Fr(1, 6), Fr(1, 4), Fr(1, 3), Fr(1, 2), Fr(2, 3), Fr(3, 4), Fr(1), Fr(4, 3), Fr(3, 2), Fr(2), Fr(3), Fr(4), Fr(6)]
SPLITS = [(-12, -12), (-8, -16), (-16, -8), (-36, 12), (12, -36)]
E_HI = 3          # exponents kept: e <= 6 - s with s >= 3
S_LO, S_HI = 3, 12
NMAX = 130


def poly_mul(a, b, n):
    c = [0] * n
    for i, x in enumerate(a):
        if x:
            for j in range(min(len(b), n - i)):
                if b[j]:
                    c[i + j] += x * b[j]
    return c


def euler_pow(x, n):
    """integer coefficients of prod (1 - z^m)^x up to z^(n-1)."""
    p1 = [0] * n
    p1[0] = 1
    for m in range(1, n):
        for i in range(n - 1, m - 1, -1):
            p1[i] -= p1[i - m]
    if x >= 0:
        base = p1
    else:
        base = [0] * n
        base[0] = 1
        for i in range(1, n):
            base[i] = -sum(p1[k] * base[i - k] for k in range(1, i + 1))
    out = [0] * n
    out[0] = 1
    for _ in range(abs(x)):
        out = poly_mul(out, base, n)
    return out


EP = {x: euler_pow(x, NMAX) for x in (-36, -24, -16, -12, -8, 12)}


def dilate(p, k, n):
    out = [0] * n
    for i, x in enumerate(p):
        if i * k >= n:
            break
        out[i * k] = x
    return out


def base_series(r1, x, r2, y):
    """dict exponent -> integer coefficient, exponents <= E_HI."""
    L = r1.denominator * r2.denominator // gcd(r1.denominator, r2.denominator) if y else r1.denominator
    k1 = int(r1 * L)
    lead = r1 * x / 24
    p = dilate(EP[x], k1, NMAX)
    if y:
        k2 = int(r2 * L)
        lead += r2 * y / 24
        p = poly_mul(p, dilate(EP[y], k2, NMAX), NMAX)
    out = {}
    for n, c in enumerate(p):
        e = lead + Fr(n, L)
        if e > E_HI:
            assert n < NMAX - 1
            break
        if c:
            out[e] = c
    else:
        raise AssertionError("series too short")
    return out


def build_elements():
    bases = []
    for r in RS:
        bases.append(("eta(%s t)^-24" % r, base_series(r, -24, Fr(1), 0)))
    for x, y in SPLITS:
        for r1 in RS:
            for r2 in RS:
                if r1 == r2 or (x == y and r1 > r2):
                    continue
                bases.append(("eta(%s t)^%d eta(%s t)^%d" % (r1, x, r2, y), base_series(r1, x, r2, y)))
    classes = {}
    for name, ser in bases:
        by = {}
        for e, c in ser.items():
            rho = e - (e.numerator // e.denominator)
            by.setdefault(rho, {})[e.numerator // e.denominator] = c
        for rho, d in by.items():
            for tw in (0, 1):
                v = {m: (c if (tw == 0 or m % 2 == 0) else -c) for m, c in d.items()}
                classes.setdefault(rho, []).append((name + (" [part %s mod 1]" % rho) + (" signed" if tw else ""), v))
    return bases, classes


def main():
    t0 = time.time()
    bases, classes = build_elements()
    nel = sum(len(v) for v in classes.values())
    print("base functions: %d, exponent classes: %d, elements: %d" % (len(bases), len(classes), nel))
    exact_hits = []
    stats = {}
    for rho in sorted(classes):
        els = classes[rho]
        mlow = min(min(v) for _, v in els)
        mhi = E_HI - (1 if rho > 0 else 0)
        ms = list(range(mlow, mhi + 1))
        full = np.array([[float(v.get(m, 0)) for m in ms] for _, v in els])
        # shifts s = k - rho in [S_LO, S_HI]
        ks = [k for k in range(S_LO, S_HI + 2) if S_LO <= k - rho <= S_HI]
        for k in ks:
            top = 6 - k                       # exponent offset m of charge 6
            if top < mlow:
                continue
            rows = [m for m in ms if m <= top]
            idx = [ms.index(m) for m in rows]
            U0 = full[:, idx]
            for tname, tg in TARGETS.items():
                t = np.array([float(tg[m + k]) if 0 <= m + k <= 6 else 0.0 for m in rows])
                w = 1.0 / np.maximum(np.abs(t), 0.25)
                tw_ = t * w
                # drop empty and duplicate elements (up to scale)
                seen = {}
                keep = []
                for i in range(len(els)):
                    u = U0[i]
                    nz = np.nonzero(u)[0]
                    if len(nz) == 0:
                        continue
                    key = tuple(np.round(u / u[nz[0]], 6))
                    if key in seen:
                        continue
                    seen[key] = i
                    keep.append(i)
                if not keep:
                    continue
                U = U0[keep] * w
                nrm = np.linalg.norm(U, axis=1)
                Un = U / nrm[:, None]
                supp = (U0[keep] != 0)
                tsupp = (t != 0)
                n = len(keep)
                cands = []
                # singles and pairs and triples through Gram matrices
                G = Un @ Un.T
                g = Un @ tw_
                tt = float(tw_ @ tw_)
                r1 = tt - g ** 2
                for i in np.where(r1 < 1e-9 * tt)[0]:
                    cands.append((int(i),))
                det = 1 - G ** 2
                with np.errstate(divide="ignore", invalid="ignore"):
                    r2 = tt - (g[:, None] ** 2 - 2 * g[:, None] * g[None, :] * G + g[None, :] ** 2) / det
                r2[det < 1e-9] = np.inf
                ii, jj = np.where(np.triu(r2 < 1e-9 * tt, 1))
                cands += [(int(a), int(b)) for a, b in zip(ii, jj)]
                for i in range(n):
                    ui = Un[i]
                    U1 = Un - np.outer(G[:, i], ui)
                    t1 = tw_ - g[i] * ui
                    n1 = np.linalg.norm(U1, axis=1)
                    ok = n1 > 1e-6
                    ok[:i + 1] = False
                    sel = np.where(ok)[0]
                    if len(sel) < 2:
                        continue
                    V = U1[sel] / n1[sel][:, None]
                    GG = V @ V.T
                    gg = V @ t1
                    t1t = float(t1 @ t1)
                    d2 = 1 - GG ** 2
                    with np.errstate(divide="ignore", invalid="ignore"):
                        r3 = t1t - (gg[:, None] ** 2 - 2 * gg[:, None] * gg[None, :] * GG + gg[None, :] ** 2) / d2
                    r3[d2 < 1e-9] = np.inf
                    a_, b_ = np.where(np.triu(r3 < 1e-9 * tt, 1))
                    cands += [(i, int(sel[a]), int(sel[b])) for a, b in zip(a_, b_)]
                stats[(rho, k, tname)] = (n, len(cands))
                # refine by least squares, then exact
                for c in cands:
                    A = U[list(c)].T
                    sol, res, rk, sv = np.linalg.lstsq(A, tw_, rcond=None)
                    rr = np.linalg.norm(A @ sol - tw_)
                    used = np.any(supp[list(c)], axis=0) | tsupp
                    tests = int(used.sum()) - len(c)
                    if rr < 1e-7 and tests >= 1 and rk == len(c):
                        # exact check
                        vec = [[Fr(els[keep[i]][1].get(m, 0)) for m in rows] for i in c]
                        tex = [tg[m + k] if 0 <= m + k <= 6 else Fr(0) for m in rows]
                        ok_exact = exact_fit(vec, tex)
                        line = ("class %s, shift %s, %s: %s  | tests %d, float residual %.1e, exact: %s"
                                % (rho, k - rho, tname, " + ".join(els[keep[i]][0] for i in c), tests, rr, ok_exact))
                        print(line)
                        sys.stdout.flush()
                        if ok_exact:
                            exact_hits.append(line)
    tot_c = sum(v[1] for v in stats.values())
    print("class/shift/target cases: %d; candidate subsets sent to least squares: %d" % (len(stats), tot_c))
    big = sorted(stats.items(), key=lambda kv: -kv[1][0])[:5]
    print("largest cases (elements after removing duplicates):", [(str(k[0]), k[1], k[2], v[0]) for k, v in big])
    print("exact fits with at least one test: %d" % len(exact_hits))
    for h in exact_hits:
        print("  ", h)
    print("time %.0f s" % (time.time() - t0))


def exact_fit(vecs, target):
    """is target an exact combination of the vectors? (fractions, Gaussian elimination)"""
    m = len(vecs)
    rows = [[v[r] for v in vecs] + [target[r]] for r in range(len(target))]
    piv = 0
    for col in range(m):
        k = next((i for i in range(piv, len(rows)) if rows[i][col] != 0), None)
        if k is None:
            continue
        rows[piv], rows[k] = rows[k], rows[piv]
        x = rows[piv][col]
        rows[piv] = [y / x for y in rows[piv]]
        for i in range(len(rows)):
            if i != piv and rows[i][col] != 0:
                f = rows[i][col]
                rows[i] = [u - f * v for u, v in zip(rows[i], rows[piv])]
        piv += 1
    return all(r[m] == 0 for r in rows[piv:])


if __name__ == "__main__":
    main()
