"""Calibration of the rank 4 slope machinery on SU(4) (abelian Joyce weights), zero flux, charges 1 and 2.

Known: the SU(4) Vafa-Witten series on K3 is 1/16, 0, 0, 0, 63/2 at charges 0..4 (formula used in
research/2026-12-18-model-reconciliation; it matches the empty Gieseker moduli at charges 1-3).  On local K3
the CY3 Euler form vanishes, so Joyce's generalized invariants do not depend on the (weak) stability
condition; the slope count must therefore also give 0 at charges 1 and 2.

Objects with slope stability at charge <= 2, rank 4, c1 = 0 (by hand, see README):
  * F = ker(O^4 -> Q), len Q = k  (local data from the charge 3 engine)
  * k = 2 only: F = V = E_Z (+) O^2 (the only locally free slope-semistable rank 4 bundle with c2 = 2
    that is not O^4; same argument as for SP2 without the form: h^0(V) >= 3 is not automatic here, so the
    non-self-dual candidates are listed in the README and shown not to occur).
Weight: abelian epsilon = sum over chains 0 < R_1 < ... < R_j < V of Phi-stable slope-0 saturated
subsheaves of (-1)^j / (j + 1).  Nilpotent Phi in sl4 = nilpotent gl4; count data / |SL4|.
"""
import sys, itertools
from fractions import Fraction as F
import numpy as np
from driver_nb import Ctx
from ez_stratum import subspaces_of, rank


def gl_order(m, q):
    r = 1
    for i in range(m): r *= (q**m - q**i)
    return r


def partitions(n, mx=None):
    mx = n if mx is None else mx
    if n == 0: yield []; return
    for k in range(min(n, mx), 0, -1):
        for rest in partitions(n - k, k): yield [k] + rest


def jordan(lam, p):
    n = sum(lam); M = np.zeros((n, n), dtype=np.int64); pos = 0
    for k in lam:
        for i in range(k - 1): M[pos + i, pos + i + 1] = 1
        pos += k
    return M


def centralizer(lam, q):
    conj = [sum(1 for x in lam if x > i) for i in range(max(lam))]
    mult = {}
    for x in lam: mult[x] = mult.get(x, 0) + 1
    e = sum(c * c for c in conj) - sum(m * m for m in mult.values())
    r = q**e
    for m in mult.values(): r *= gl_order(m, q)
    return r


def all_subspaces(p, n):
    basis = [list(r) for r in np.eye(n, dtype=np.int64)]
    return {d: subspaces_of(p, basis, d) for d in range(1, n)}


def abelian_weight(Phi, subs, p, ok=lambda W: True):
    """sum over chains of Phi-stable admissible proper subspaces of (-1)^j/(j+1)"""
    def stable(W):
        img = [list((Phi @ np.array(w)) % p) for w in W]
        return rank(W + img, p) == rank(W, p)
    S = {d: [W for W in subs[d] if ok(W) and stable(W)] for d in subs}
    n = max(subs) + 1
    def contains(A, B):  # B subset of A
        return rank(A + B, p) == rank(A, p)
    # dynamic programming over chains ordered by dimension
    nodes = [(d, i) for d in sorted(S) for i in range(len(S[d]))]
    cnt = {}   # number of chains of length j ending at node
    tot = F(1)
    for d in sorted(S):
        for i, W in enumerate(S[d]):
            c = {1: 1}
            for d0 in range(1, d):
                for i0, W0 in enumerate(S[d0]):
                    if contains(W, W0):
                        for j, v in cnt[(d0, i0)].items(): c[j + 1] = c.get(j + 1, 0) + v
            cnt[(d, i)] = c
            for j, v in c.items(): tot += F((-1)**j * v, j + 1)
    return tot


def trivial_dd(p, kmax=2):
    G = gl_order(4, p) // (p - 1)
    subs = all_subspaces(p, 4)
    rows = []
    for lam in partitions(4):
        Phi = jordan(lam, p)
        size = gl_order(4, p) // centralizer(lam, p)
        w = abelian_weight(Phi, subs, p)
        c = Ctx(p, 4, Phi)
        D = {n: sum(m for (_, _, m) in c.data(n)) for n in range(1, kmax + 1)}
        rows.append((lam, size, w, D))
    assert sum(r[1] for r in rows) == p**12
    out = {}
    for tau in ([], [1], [1, 1], [2]):
        tot = F(0)
        for lam, size, w, D in rows:
            pr = 1
            for n in tau: pr *= D[n]
            tot += size * w * pr
        out[tuple(tau)] = tot / G
    return out, rows


def ez_su4(p):
    """V = E_Z + O^2, abelian weights, Phi in End(V) nilpotent, count (q-1)/|Aut V| sum_Phi w"""
    from ez_stratum import Model
    Mo = Model(4, p)
    B = Mo.basis_A
    subs = all_subspaces(p, 4)
    s = [1, 0, 0, 0]
    def ok(W):   # subobject iff (some vector with e~ component) => s in W
        if all(w[1] % p == 0 for w in W): return True
        return rank(W + [s], p) == rank(W, p)
    tot = F(0)
    for coef in itertools.product(range(p), repeat=len(B)):
        if coef[0] != 0: continue          # alpha must be 0 for nilpotent
        Phi = sum(int(c) * b for c, b in zip(coef, B)) % p
        if np.any(np.linalg.matrix_power(Phi, 4) % p): continue
        tot += abelian_weight(Phi, subs, p, ok)
    return tot * (p - 1) / Mo.aut_order()


if __name__ == '__main__':
    for p in [int(x) for x in sys.argv[1:]]:
        out, rows = trivial_dd(p)
        for lam, size, w, D in rows: print('p', p, 'class', lam, 'size', size, 'w', w, 'D', D)
        for tau, v in out.items(): print('p', p, 'SU4 trivial-dd tau', list(tau), 'c', v, flush=True)
        print('p', p, 'SU4 E_Z+O^2 c', ez_su4(p), flush=True)
