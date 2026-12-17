#!/usr/bin/env python3
"""Exact recheck (fractions) of the near hits printed by form_scan.py at level 2.

For each near hit: build the J columns exactly, fix the coefficients on the first J charges
from n0 on, and compare the predicted value at the remaining charge(s) with the count.
"""
import sys
from fractions import Fraction as Fr
import qs
from form_scan import TARGETS

NT = 7


def e2(step):
    s = [Fr(0)] * NT
    s[0] = Fr(1)
    for n in range(step, NT, step):
        k = n // step
        s[n] = Fr(-24 * sum(d for d in range(1, k + 1) if k % d == 0))
    return s


E2a, E2b = e2(1), e2(2)
EPS = [2 * y - x for x, y in zip(E2a, E2b)]
MULT = {"M0": [qs.one(NT)], "M1": [EPS]}

hits = [
    ("M0", 5, 1, "even", -95, 84), ("M0", 5, 1, "even", -95, 85),
    ("M1", 5, 1, "odd+even", -74, -5), ("M1", 5, 1, "odd+even", -74, -4),
    ("M1", 5, 1, "odd", -76, -43), ("M1", 5, 1, "odd", -76, -42), ("M1", 5, 1, "odd", -76, -41),
    ("M1", 5, 1, "even", -72, 13), ("M1", 5, 1, "even", -72, 14), ("M1", 5, 1, "even", -72, 15),
]
exact = 0
for mname, J, n0, tname, a, b in hits:
    cols = []
    for j in range(J):
        base = qs.mul(qs.euler(1, a - 24 * j, NT), qs.euler(2, b + 24 * j, NT))
        for mu in MULT[mname]:
            cols.append(qs.shift(qs.mul(base, mu), n0 + j))
    m = len(cols)
    tg = TARGETS[tname]
    rows = list(range(n0, n0 + m))
    c = qs.solve([[cols[i][n] for i in range(m)] for n in rows], [tg[n] for n in rows])
    for n in range(n0 + m, NT):
        pred = sum(c[i] * cols[i][n] for i in range(m))
        rel = float((pred - tg[n]) / tg[n])
        print("%s J=%d n0=%d %-9s (a,b)=(%d,%d): charge %d predicted %.3f, count %s, relative difference %.2e%s"
              % (mname, J, n0, tname, a, b, n, float(pred), tg[n], rel, "  EXACT" if pred == tg[n] else ""))
        exact += pred == tg[n]
print("exact fits among the near hits: %d" % exact)
