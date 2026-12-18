"""Phi = 0 part, reduced by Sp4 orbits on the first slot(s). Exact sums in Python ints."""
import sys, time
import numpy as np
from fractions import Fraction as F
from engine import combine1, combine2, combine3, module_types
from driver import Ctx
from su2 import nonsq

def fibre_rows(p, fixed_cols):
    """all vectors v in F_p^4 with v[i]=0 for i in fixed_cols"""
    free = [i for i in range(4) if i not in fixed_cols]
    out = []
    for idx in range(p ** len(free)):
        v = [0] * 4; x = idx
        for i in free: v[i] = x % p; x //= p
        out.append(v)
    return out

def reps_n(p, n):
    """list of (type, phi, absolute orbit-size factor) covering all Phi=0 data of length n.
    Each entry stands for |size| data; module multiplicity mult(q) is applied separately."""
    q = p; nu = nonsq(p); P3 = (q**4 - 1) // (q - 1)
    a = [1, 0, 0, 0]
    pairs = [([0, 0, 0, 0], P3), ([0, 1, 0, 0], P3 * (q*q - 1)),
             ([0, 0, 0, 1], P3 * q*q * (q - 1) // 2), ([0, 0, 0, nu], P3 * q*q * (q - 1) // 2)]
    out = []
    if n == 1:
        out.append(('k1', [a], P3))
    if n == 2:
        out.append(('k2', [a, [0, 1, 0, 0]], (q + 1) * (q*q + 1)))
        out.append(('k2', [a, [0, 0, 0, 1]], q*q * (q*q + 1)))
        for b, sz in pairs: out.append(('cyc2', [a, b], sz))
    if n == 3:
        out.append(('k3', [a, [0, 1, 0, 0], [0, 0, 1, 0]], P3))
        for nm in ('cyc3', 'm2'):
            for b, sz in pairs:
                for c in fibre_rows(p, [0]):
                    out.append((nm, [a, b, c], F(sz)))
        for c, sz, pc in (([0, 1, 0, 0], P3 * (q + 1), 1), ([0, 0, 0, 1], P3 * q*q, 3)):
            for b in fibre_rows(p, [0, pc]):
                out.append(('r1', [a, b, c], F(sz)))
        for a2, sz, pc in (([0, 1, 0, 0], P3 * q * (q*q - 1), 1), ([0, 0, 0, 1], P3 * q**3 * (q - 1) // 2, 3),
                           ([0, 0, 0, nu], P3 * q**3 * (q - 1) // 2, 3)):
            for c in fibre_rows(p, [0, pc]):
                out.append(('r2', [a, a2, c], F(sz)))
    return out

def slot_from(c, items):
    """items (type, phi, Fraction size); returns arrays with AM = 1 and the list of weights"""
    sl = c.slot([(nm, phi, 1) for nm, phi, _ in items])
    mults = {t[0]: t[4] for t in module_types(4)}
    wts = [F(s) * mults[nm](c.p) for nm, phi, s in items]
    return sl, wts

def per_item(fun, sl, wts, others, chains, k):
    """sum over items i of wts[i] * (weighted sum with slot restricted to item i)"""
    AL, AP, AG, AM = sl
    tot = F(0)
    for i in range(AL.shape[0]):
        r = fun(AL[i:i+1], AP[i:i+1], AG[i:i+1], AM[i:i+1], *others, chains, k, 4)
        tot += wts[i] * int(r)
    return tot / 8

def f0(p, k, tau):
    c = Ctx(p, 4, np.zeros((4, 4), dtype=np.int64))
    q = p; P3 = (q**4 - 1) // (q - 1)
    if len(tau) == 1:
        sl, w = slot_from(c, reps_n(p, tau[0]))
        AL, AP, AG, AM = sl
        tot = F(0)
        # combine1 over single items: weight only
        for i in range(AL.shape[0]):
            tot += w[i] * int(combine1(AL[i:i+1], AP[i:i+1], AG[i:i+1], AM[i:i+1], c.chains, k, 4))
        return tot / 8
    if tau == [2, 1]:
        sl, w = slot_from(c, reps_n(p, 2))
        B = c.slot(c.data(1))
        return per_item(combine2, sl, w, B, c.chains, k)
    if tau == [1, 2]:
        raise ValueError
    if tau == [1, 1, 1]:
        a = [1, 0, 0, 0]
        A = c.slot([('k1', [a], 1)])
        reps = [([1, 0, 0, 0], 1), ([0, 1, 0, 0], q*q + q), ([0, 0, 0, 1], q**3)]
        sl = c.slot([('k1', [b], 1) for b, _ in reps])
        C = c.slot(c.data(1))
        tot = 0
        for i, (b, s) in enumerate(reps):
            r = combine3(*A, sl[0][i:i+1], sl[1][i:i+1], sl[2][i:i+1], sl[3][i:i+1], *C, c.chains, k, 4)
            tot += s * int(r)
        return F(P3 * tot, 8)
    raise ValueError(tau)

if __name__ == '__main__':
    from su2 import f_full
    k = int(sys.argv[1]); tau = [int(x) for x in sys.argv[2].split(',')]
    for p in [int(x) for x in sys.argv[3:]]:
        t = time.time(); r = f0(p, k, tau); print('reduced', k, tau, p, r, round(time.time() - t, 1), flush=True)
        if p <= 5:
            t = time.time(); r2 = f_full(p, 4, k, tau, np.zeros((4, 4), dtype=np.int64)); print('full   ', k, tau, p, r2, round(time.time() - t, 1), flush=True)
