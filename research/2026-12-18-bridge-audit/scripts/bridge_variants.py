#!/usr/bin/env python3
"""The bridge at weight -12 in its four variants, shift by shift, against the weight 1 counts.

Law:  Z_u(F tau) = c (sqrt2 tau)^-12 sum_v K(u,v) Z_v(tau),  F: tau -> -1/(2 tau),  c = +-2^-11,
      K the plain kernel (-1)^(u.v) or the kernel twisted by the quadratic refinement.
Then  E * (Z_odd -+ Z_even)  goes to  +-itself under F  (su2_regression.py, part 3), where
E = eta(tau)^12 eta(2tau)^12 and the combination is Z_odd - Z_even for the plain kernel and
Z_odd + Z_even for the twisted one.  With x = (eta(tau)/eta(2tau))^12, F: x -> 64/x, and a pole
only at the cusp, such a function is a Laurent polynomial in x:

    invariant:       sum_k c_k (x^k + (64/x)^k),   k = 2p, 2p-2, ... >= 0,
    anti-invariant:  sum_k c_k (x^k - (64/x)^k),   k = 2p, 2p-2, ... >  0,       p = s - 3/2.

The c_k are fixed by the lowest charges; every further charge up to 6 is a test.
Exact arithmetic.  The plain kernel with c = +2^-11 is the bridge of the earlier notes
(bridge_d6.py); its rows reproduce 64 D(4) + 459, 232,518 and 159,608.
"""
from fractions import Fraction as Fr
import qs

N = 16
TARGET = {"odd - even": qs.DIFF, "odd + even": qs.SUM}
PEinv = qs.powr(qs.PE, -1)


def columns(s, sign):
    p = Fr(s) - Fr(3, 2)
    ks = []
    k = 2 * p
    while k > 0 or (k == 0 and sign == 1):
        ks.append(int(k))
        k -= 2
    cols = []
    for k in ks:
        # E^-1 x^k: charge of leading term p - k/2 ; E^-1 (64/x)^k: charge p + k/2
        a = qs.mul(PEinv, qs.powr(qs.P1, k))
        b = qs.mul(PEinv, qs.powr(qs.P1inv, k))
        lo, hi = int(p - Fr(k, 2)), int(p + Fr(k, 2))
        col = [Fr(0)] * N
        for i in range(N - lo):
            col[lo + i] += a[i]
        if k > 0:
            for i in range(N - hi):
                col[hi + i] += sign * 64 ** k * b[i]
        cols.append(col)
    return cols


def run(tname, sign, s):
    T = TARGET[tname]
    cols = columns(s, sign)
    m = len(cols)
    if m >= len(T):
        return m, None, None
    c = qs.solve([[cols[i][n] for i in range(m)] for n in range(m)], T[:m])
    if c is None:
        return m, "singular", None
    pred = [sum(c[i] * cols[i][n] for i in range(m)) for n in range(len(T))]
    return m, pred, T


if __name__ == "__main__":
    for tname, kern in (("odd - even", "plain kernel"), ("odd + even", "twisted kernel")):
        for sign, cname in ((1, "c = +2^-11 (invariant)"), (-1, "c = -2^-11 (anti-invariant)")):
            print("== %s, %s: tests on %s" % (kern, cname, tname))
            for s2 in range(9, 18):
                s = Fr(s2, 2)
                m, pred, T = run(tname, sign, s)
                if pred is None:
                    print("   shift %-4s free numbers %d: no test possible with charges up to 6" % (s, m))
                    continue
                tests = [(n, pred[n], T[n]) for n in range(m, len(T))]
                okall = all(a == b for _, a, b in tests)
                txt = "; ".join("charge %d: wants %s, count %s" % (n, a, b) for n, a, b in tests)
                print("   shift %-4s free numbers %d: %s  ->  %s" % (s, m, txt, "FITS" if okall else "fails"))
