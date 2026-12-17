#!/usr/bin/env python3
"""Orbits of rescaled arguments M tau under T: tau -> tau+1 and F: tau -> -1/(2 tau)  (audit item 6).

A "vacuum sum" in the style of Vafa and Witten is  sum_i c_i phi(M_i tau)  for one weight -12
function phi.  Two choices of phi are natural:
  G-type: phi = eta(tau)^-24, invariant (up to weight) under SL(2,Z);
  E-type: phi = 1/E = eta(tau)^-12 eta(2tau)^-12, invariant under Gamma_0(2) and the Fricke map.
The arguments M tau are then integer matrices up to scalars and up to left multiplication by
that group.  Both groups have one cusp, so every class has a unique upper triangular
representative (a tau + b)/d with a, d > 0, gcd(a,b,d) = 1, 0 <= b < d.

The script lists the orbits of T and F on these classes and the lengths of their T-cycles.
Bourget and Troost report for so(5): 6 massive vacua, T-cycles of lengths 1, 3, 2.
"""
from math import gcd
import sys


def egcd(a, b):
    if b == 0:
        return (a, 1, 0)
    g, x, y = egcd(b, a % b)
    return (g, y, x - (a // b) * y)


def mm(A, B):
    return [[A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
            [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]]]


def norm(M):
    g = gcd(gcd(abs(M[0][0]), abs(M[0][1])), gcd(abs(M[1][0]), abs(M[1][1])))
    M = [[x // g for x in r] for r in M]
    assert M[1][0] == 0
    a, b, d = M[0][0], M[0][1], M[1][1]
    if d < 0:
        a, b, d = -a, -b, -d
    assert a > 0 and d > 0, M
    return (a, b % d, d)


def reduce(M, kind):
    """upper triangular representative of M modulo scalars and the left group."""
    c, d = M[1][0], -M[0][0]
    g = gcd(abs(c), abs(d))
    c, d = c // g, d // g            # bottom row (c, d) kills the first column of M
    if kind == "G" or c % 2 == 0:
        # complete (c, d) to a matrix of SL(2,Z):  p d - q c = 1
        g, x, y = egcd(d, c)
        if g < 0:
            x, y = -x, -y
        p, q = x, -y
        assert p * d - q * c == 1
        gam = [[p, q], [c, d]]
        if kind == "E":
            assert c % 2 == 0
    else:
        # element of Gamma_0(2) F = [[2q, -p], [2s, -r]], r even, p s - q r = 1, bottom row 2 (c, d)
        s, r = c, -2 * d
        g, x, y = egcd(s, r)
        if g < 0:
            x, y = -x, -y
        p, q = x, -y
        assert p * s - q * r == 1 and r % 2 == 0
        gam = [[2 * q, -p], [2 * s, -r]]
    return norm(mm(gam, M))


T = [[1, 1], [0, 1]]
F = [[0, -1], [2, 0]]


def act(rep, g, kind):
    a, b, d = rep
    return reduce(mm([[a, b], [0, d]], g), kind)


def orbit(rep, kind):
    seen = {rep}
    todo = [rep]
    while todo:
        r = todo.pop()
        for g in (T, F):
            n = act(r, g, kind)
            if n not in seen:
                seen.add(n)
                todo.append(n)
    return seen


def tcycles(orb, kind):
    left = set(orb)
    out = []
    while left:
        r = min(left)
        cyc = [r]
        n = act(r, T, kind)
        while n != r:
            cyc.append(n)
            n = act(n, T, kind)
        left -= set(cyc)
        out.append(cyc)
    return out


if __name__ == "__main__":
    maxdet = 48
    for kind in ("E", "G"):
        print("== %s-type" % kind)
        done = set()
        rows = []
        for det in range(1, maxdet + 1):
            for a in range(1, det + 1):
                if det % a:
                    continue
                d = det // a
                for b in range(d):
                    if gcd(gcd(a, b), d) != 1:
                        continue
                    rep = (a, b, d)
                    if rep in done:
                        continue
                    orb = orbit(rep, kind)
                    done |= orb
                    cyc = tcycles(orb, kind)
                    lens = sorted(len(c) for c in cyc)
                    rows.append((len(orb), lens, sorted(orb)))
        rows.sort()
        for size, lens, orb in rows:
            if size <= 12:
                show = ", ".join("(%dt+%d)/%d" % r for r in orb)
                print("  size %2d  T-cycles %s : %s" % (size, lens, show))
        six = [r for r in rows if r[0] == 6]
        want = [r for r in rows if r[1] == [1, 2, 3]]
        print("  orbits of size 6: %d;  with T-cycles exactly 1, 2, 3: %d   (classes of determinant up to %d)"
              % (len(six), len(want), maxdet))
