#!/usr/bin/env python3
"""Same question as vacuum_orbits.py for products of two eta factors,

    phi = eta(A1 tau)^x eta(A2 tau)^y,   x + y = -24,

which is the shape of 1/E = eta(tau)^-12 eta(2 tau)^-12 (long and short roots).
Each A_i is a class of integer matrices modulo scalars and left SL(2,Z); T and F act on the right
on both.  Lists orbits of pairs; "unordered" is the case x = y = -12, "ordered" the case x != y.
"""
from math import gcd
from vacuum_orbits import act, T, F


def orbit(pair, ordered):
    key = (lambda p: p) if ordered else (lambda p: tuple(sorted(p)))
    start = key(pair)
    seen = {start}
    todo = [start]
    while todo:
        p = todo.pop()
        for g in (T, F):
            n = key((act(p[0], g, "G"), act(p[1], g, "G")))
            if n not in seen:
                seen.add(n)
                todo.append(n)
                if len(seen) > 40:
                    return None
    return seen


def tcyc(orb, ordered):
    key = (lambda p: p) if ordered else (lambda p: tuple(sorted(p)))
    left = set(orb)
    lens = []
    while left:
        r = min(left)
        n, k = key((act(r[0], T, "G"), act(r[1], T, "G"))), 1
        cyc = {r}
        while n != r:
            cyc.add(n)
            n = key((act(n[0], T, "G"), act(n[1], T, "G")))
            k += 1
        left -= cyc
        lens.append(k)
    return sorted(lens)


def reps(maxdet):
    out = []
    for det in range(1, maxdet + 1):
        for a in range(1, det + 1):
            if det % a == 0:
                d = det // a
                for b in range(d):
                    if gcd(gcd(a, b), d) == 1:
                        out.append((a, b, d))
    return out


if __name__ == "__main__":
    R = reps(12)
    fmt = lambda r: "(%dt+%d)/%d" % r
    for ordered in (False, True):
        print("== %s pairs, each factor of determinant up to 12" % ("ordered" if ordered else "unordered"))
        done = set()
        rows = []
        for r1 in R:
            for r2 in R:
                p = (r1, r2) if ordered else tuple(sorted((r1, r2)))
                if p in done:
                    continue
                orb = orbit(p, ordered)
                if orb is None:
                    continue
                done |= orb
                rows.append((len(orb), tcyc(orb, ordered), sorted(orb)))
        rows.sort()
        for size, lens, orb in rows:
            if size <= 6:
                print("  size %d  T-cycles %s : %s" % (size, lens, "; ".join(fmt(a) + " & " + fmt(b) for a, b in orb)))
        print("  orbits with T-cycles exactly 1, 2, 3: %d;  orbits of size 2: %d;  of size 6: %d"
              % (sum(1 for r in rows if r[1] == [1, 2, 3]), sum(1 for r in rows if r[0] == 2),
                 sum(1 for r in rows if r[0] == 6)))
