"""Slope stability, trivial double dual part: F = ker(O^N -> Q) on K3, N = 2 (Sp(1) = SU(2)) or 4 (SP2).

Under slope stability every such F is semistable (every saturated subsheaf has slope <= 0), and every
Phi-stable isotropic subspace R of F_q^N gives a slope-0 isotropic subsheaf F cap (O x R), i.e. an
equality flag.  So the flag weight no longer depends on the local data phi:

    w(Phi) = 1 - 1/2 (#Phi-stable lines + #Phi-stable Lagrangians) + 3/8 #Phi-stable chains l < L

(N = 2: lines only), and the count for support type tau = (n_1, ..., n_m) is

    c_tau(q) = (1/|Sp_N(F_q)|) sum_{nilpotent classes} |class| w(Phi) prod_i D_{n_i}(Phi),

D_n(Phi) = number (with multiplicity) of Phi-compatible local quotients of length n, taken from the
charge 3 engine (research/2026-12-18-charge3/scripts, numba removed).  Same conventions as the rule:
nilpotent Phi only, no (1 - L) factor, every Behrend weight 1, q -> 1.

Usage: python3 slope_local.py N p [p ...]
"""
import sys
from fractions import Fraction as F
import numpy as np
from driver_nb import Ctx


def nonsq(p):
    for x in range(2, p):
        if pow(x, (p - 1) // 2, p) == p - 1:
            return x


def classes(N, p):
    if N == 2:
        nu = nonsq(p)
        G = p * (p * p - 1)
        return G, [('0', [[0, 0], [0, 0]], 1), ('e', [[0, 1], [0, 0]], (p * p - 1) // 2),
                   ('e_nu', [[0, nu], [0, 0]], (p * p - 1) // 2)]
    # same representatives as research/2026-12-18-charge3/scripts/sp2.py
    from engine_nb import Jmat
    J = np.array(Jmat(4)); nu = nonsq(p)
    e = np.eye(4, dtype=np.int64)
    def Phv(v, c):
        v = np.array(v); return (c * np.outer(v, v @ J)) % p
    G = p**4 * (p*p - 1) * (p**4 - 1)
    nL = (p + 1) * (p*p + 1)
    A = np.zeros((4, 4), dtype=np.int64); A[2, 3] = -1; A[1, 2] = 1; A[0, 1] = 1
    def A4(c):
        M = A.copy(); M[1, 2] = c; return M % p
    reps = [('0', np.zeros((4, 4), dtype=np.int64), 1),
            ('211a', Phv(e[0], 1), (p**4 - 1) // 2), ('211b', Phv(e[0], nu), (p**4 - 1) // 2),
            ('22s', (Phv(e[0], 1) + Phv(e[1], -1)) % p, nL * p * (p*p - 1) // 2),
            ('22a', (Phv(e[0], 1) + Phv(e[1], -nu)) % p, nL * p * (p - 1)**2 // 2),
            ('4a', A4(1), G // (2 * p * p)), ('4b', A4(nu), G // (2 * p * p))]
    for nm, M, _ in reps:
        assert ((M.T @ J + J @ M) % p == 0).all(), nm
        assert (np.linalg.matrix_power(M, 4) % p == 0).all(), nm
    assert sum(r[2] for r in reps) == p**8
    return G, reps


def punctual_quot(N, q, n):
    """coefficient of t^n in prod_{m>=1} prod_{i=1}^{N} (1 - q^(N m - i) t^m)^(-1)"""
    co = [1] + [0] * n
    for m in range(1, n + 1):
        for i in range(1, N + 1):
            a = q ** (N * m - i)
            for d in range(m, n + 1):
                co[d] += a * co[d - m]
    return co[n]


def slope_weight(c, N):
    nl = c.nl
    if N == 2:
        return F(1) - F(nl, 2), nl, 0, 0
    nL, nch = c.Gb.shape[0], c.chains.shape[0]
    return F(1) - F(nl + nL, 2) + F(3 * nch, 8), nl, nL, nch


def local_table(N, p, nmax=3):
    G, reps = classes(N, p)
    rows = []
    for nm, Phi, size in reps:
        c = Ctx(p, N, Phi)
        w, nl, nL, nch = slope_weight(c, N)
        D = {}
        for n in range(1, nmax + 1):
            if nm == '0':   # punctual Quot of O^N, prod_{m,i} (1 - q^(Nm-i) t^m)^(-1); checked against the engine at p = 3
                D[n] = punctual_quot(N, p, n)
            else:
                D[n] = sum(m for (_, _, m) in c.data(n))
        rows.append((nm, size, w, (nl, nL, nch), D))
    return G, rows


TAUS = {0: [[]], 1: [[1]], 2: [[1, 1], [2]], 3: [[1, 1, 1], [2, 1], [3]]}

if __name__ == '__main__':
    N = int(sys.argv[1]); nmax = int(sys.argv[2])
    for p in [int(x) for x in sys.argv[3:]]:
        G, rows = local_table(N, p, nmax)
        for nm, size, w, fl, D in rows:
            print('N', N, 'p', p, 'class', nm, 'size', size, 'flags(l,L,ch)', fl, 'w', w, 'D', D, flush=True)
        for k in range(0, nmax + 1):
            for tau in TAUS[k]:
                tot = F(0)
                for nm, size, w, fl, D in rows:
                    pr = 1
                    for n in tau: pr *= D[n]
                    tot += size * w * pr
                print('N', N, 'p', p, 'tau', tau, 'c_tau', tot / G, flush=True)
