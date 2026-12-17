"""Exploration: Fricke-symmetric family with free weight and both signs."""
import sys
from fractions import Fraction as Fr
from qs import *

targets = {"odd-even": DIFF, "odd+even": SUM, "odd": ODD, "even": EVEN}


def family(w, a, b, d):
    """basis series (index i=0..d) of  E^(w/12) psi_2^a psi_4^b t^i, aligned so that t^d term starts at q^0."""
    g = powr(PE, Fr(w, 12))
    if a:
        g = mul(g, VSER)
    if b:
        g = mul(g, powr(WSER, Fr(b, 2)))
    out = []
    tp = one()
    for i in range(d + 1):
        out.append(shift(mul(g, tp), d - i))
        tp = mul(tp, TSER)
    return out


def test(tname, w, a, b, d):
    T = targets[tname]
    k0 = next(i for i, x in enumerate(T) if x != 0)
    data = T[k0:]
    bas = family(w, a, b, d)
    A = [[bas[i][j] for i in range(d + 1)] for j in range(d + 1)]
    r = solve(A, data[:d + 1])
    if r is None:
        return None
    pred = [sum(r[i] * bas[i][j] for i in range(d + 1)) for j in range(len(data))]
    return r, pred, data


if __name__ == "__main__":
    for tname in targets:
        print("==", tname)
        best = []
        for w2 in range(-96, 97):
            w = Fr(w2, 2)
            for a in (0, 1):
                for b in range(4):
                    for d in range(3):
                        res = test(tname, w, a, b, d)
                        if res is None:
                            continue
                        r, pred, data = res
                        ntest = len(data) - (d + 1)
                        if ntest <= 0:
                            continue
                        err = max(abs(float(p - x)) / abs(float(x)) for p, x in zip(pred[d + 1:], data[d + 1:]))
                        best.append((err, float(w), a, b, d, ntest, [str(x) for x in pred[d + 1:]]))
        best.sort()
        for row in best[:12]:
            print(row)
