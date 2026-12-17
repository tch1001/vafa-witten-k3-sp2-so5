#!/usr/bin/env python3
"""Level 1: what if the two sides were related by tau -> -1/tau (as for a simply laced group)
instead of tau -> -1/(2 tau)?  Then odd minus even (plain kernel) or odd plus even (twisted kernel)
would be a weakly holomorphic form for the full modular group with a character:

    eta(tau)^e * Q(tau),     Q in M_k(SL2(Z)),     weight e/2 + k.

Part 1: weight -12 (e + 2k = -24), shift by shift, with predictions against the counts.
        The shift is s = 3 - e/24 - n0 where n0 is the order of vanishing of Q.
Part 2: scan with the weight free, e in [-240, 48], k <= 72, and quasi-modular Q
        (polynomials in E2, E4, E6 of degree <= 2 in E2), any order of vanishing up to 6.
        Reported: exact fits that leave at least one count as a test.
Exact arithmetic.  Targets: odd - even, odd + even, odd, even at charges 3..6 (weight 1 counts).
"""
import sys, time
from fractions import Fraction as Fr
import qs

L = 12
t0 = time.time()


def sig(k, n):
    return sum(d ** k for d in range(1, n + 1) if n % d == 0)


def trunc(a):
    return a[:L] + [Fr(0)] * (L - len(a))


def mul(a, b):
    c = [Fr(0)] * L
    for i, x in enumerate(a):
        if x:
            for j in range(L - i):
                if b[j]:
                    c[i + j] += x * b[j]
    return c


E2 = [Fr(1)] + [Fr(-24 * sig(1, n)) for n in range(1, L)]
E4 = [Fr(1)] + [Fr(240 * sig(3, n)) for n in range(1, L)]
E6 = [Fr(1)] + [Fr(-504 * sig(5, n)) for n in range(1, L)]
ONE = [Fr(1)] + [Fr(0)] * (L - 1)


def pw(a, n):
    r = ONE
    for _ in range(n):
        r = mul(r, a)
    return r


P4 = [pw(E4, i) for i in range(30)]
P6 = [pw(E6, i) for i in range(20)]
P2 = [pw(E2, i) for i in range(3)]


def basis(k, depth):
    out = []
    for a in range(depth + 1):
        kk = k - 2 * a
        for c in range(kk // 6 + 1):
            rest = kk - 6 * c
            if rest >= 0 and rest % 4 == 0:
                out.append(mul(P2[a], mul(P4[rest // 4], P6[c])))
    return out


def rref(rows, ncols):
    """row reduce rows truncated to ncols; returns (pivot columns, reduced rows)"""
    M = [r[:ncols] for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        k = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        x = M[r][c]
        M[r] = [y / x for y in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [u - f * v for u, v in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    return piv, M[:r]


def member(piv, R, v):
    """is v in the row space?  returns (True/False, number of tests = len(v) - rank)"""
    w = list(v)
    for p, row in zip(piv, R):
        if w[p] != 0:
            f = w[p]
            w = [u - f * x for u, x in zip(w, row)]
    return all(x == 0 for x in w), len(v) - len(piv)


TARGETS = {
    "odd - even": qs.DIFF[3:],
    "odd + even": qs.SUM[3:],
    "odd": qs.ODD[3:],
    "even": qs.EVEN[4:],
}

# ---------------------------------------------------------------- part 1
print("== part 1: weight -12 for the full modular group (tau -> -1/tau in place of tau -> -1/(2tau))")
for tname in ("odd - even", "odd + even"):
    T = qs.DIFF if tname == "odd - even" else qs.SUM          # charges 0..6
    for s2 in range(7, 21):
        s = Fr(s2, 2)
        e = -24 * s
        # T q^-s = eta^e * Q with Q = (T as a power series) * prod(1-q^n)^(-e), Q in M_k, k = -12 - e/2
        k = int(-12 - e / 2)
        if k < 0 or k % 2:
            print("   %s, shift %-4s: weight of the numerator %s, no such form" % (tname, s, k))
            continue
        inv = qs.euler(1, -e, L)
        Q = [sum(T[i] * inv[n - i] for i in range(min(n, 6) + 1)) for n in range(7)]
        B = basis(k, 0)
        d = len(B)
        if d >= 7:
            print("   %s, shift %-4s: numbers taken as input %d, no test possible with charges up to 6" % (tname, s, d))
            continue
        piv, R = rref(B, 7)
        # predict: fit on the pivot columns, compare the rest
        w = [Fr(0)] * 7
        for p, row in zip(piv, R):
            w = [u + Q[p] * x for u, x in zip(w, row)]
        # w is the form agreeing with Q on the pivot columns; translate back to counts
        eu = qs.euler(1, e, L)
        back = [sum(w[i] * eu[n - i] for i in range(n + 1)) for n in range(7)]
        tests = [(n, back[n], T[n]) for n in range(7) if back[n] != T[n] or n not in piv]
        bad = [(n, a, b) for n, a, b in tests if a != b]
        txt = "; ".join("charge %d: wants %s, count %s" % x for x in bad[:3])
        print("   %s, shift %-4s: numbers taken as input %d (charges from 0) -> %s" % (tname, s, d, "FITS" if not bad else "fails (" + txt + ")"))

# ---------------------------------------------------------------- part 2
print()
print("== part 2: free weight, eta(tau)^e times a quasi-modular form of weight k")
cache = {}
fits = 0
cases = 0
tested = 0
ES = range(-240, 49)
for e in ES:
    inv = qs.euler(1, -e, 8)
    for tname, T in TARGETS.items():
        U = [sum(T[i] * inv[n - i] for i in range(n + 1)) for n in range(len(T))]
        for depth in (0, 1, 2):
            for k in range(0, 74, 2):
                for n0 in range(0, 7):
                    ncols = n0 + len(U)
                    key = (k, depth, ncols)
                    if key not in cache:
                        cache[key] = rref(basis(k, depth), ncols)
                    piv, R = cache[key]
                    cases += 1
                    if len(piv) >= ncols:
                        continue
                    tested += 1
                    ok, ntests = member(piv, R, [Fr(0)] * n0 + U)
                    if ok:
                        fits += 1
                        print("   exact fit: %s = eta^%d * (weight %d, depth %d, vanishing order %d), tests %d" % (tname, e, k, depth, n0, ntests))
print("   cases %d, of which with at least one test %d; exact fits %d" % (cases, tested, fits))
print("time %.0f s" % (time.time() - t0))
