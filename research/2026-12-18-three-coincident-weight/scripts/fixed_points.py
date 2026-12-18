#!/usr/bin/env python3
"""All torus-fixed framed symplectic sheaves with k defects at the origin, for SP(n), n = 1, 2,
k = 1, 2, 3 (and 4 for the T1 census), and the dimensions (T0, T1, T2, T3) of the monad complex
at each of them (complex and exact ranks from monad_complex.py of the defect-weight note).

A fixed point is an n-tuple... more precisely a 2n-tuple of partitions (one per basis vector e_c of
W = C^{2n}, the colour), of total size k.  K has one basis vector per box; B1 moves a box one step in
x, B2 one step in y; the box (0,0) of colour c is hit by i through the covector e_c^*; Omega = 0.
Colours 2a and 2a+1 pair under the symplectic form; every other pair of colours is isotropic.
"""
import sys
from itertools import product
from monadlib import sp_complex, sl_complex, M, Fr, mat
from collections import Counter

def partitions(m, maxpart=None):
    if maxpart is None: maxpart = m
    if m == 0: yield (); return
    for p in range(min(m, maxpart), 0, -1):
        for rest in partitions(m - p, p): yield (p,) + rest

def colored(k, r):
    """r-tuples of partitions with total size k"""
    def rec(c, left):
        if c == r:
            if left == 0: yield ()
            return
        for m in range(left + 1):
            for p in partitions(m):
                for rest in rec(c + 1, left - m): yield (p,) + rest
    yield from rec(0, k)

def data(cp, N):
    boxes = []
    for c, p in enumerate(cp):
        for row, length in enumerate(p):
            for col in range(length): boxes.append((c, col, row))
    idx = {b: j for j, b in enumerate(boxes)}
    k = len(boxes)
    B1, B2, i = mat(k, k), mat(k, k), mat(k, N)
    for (c, a, b), j in idx.items():
        if (c, a + 1, b) in idx: B1[idx[(c, a + 1, b)]][j] = Fr(1)
        if (c, a, b + 1) in idx: B2[idx[(c, a, b + 1)]][j] = Fr(1)
        if (a, b) == (0, 0): i[j][c] = Fr(1)
    return k, B1, B2, i

def kind(cp, n):
    """name of the configuration: sizes per colour, and for two coloured parts whether the pair is isotropic"""
    used = [c for c, p in enumerate(cp) if p]
    shape = '+'.join(str(cp[c]) for c in used)
    pairs = [(a, b) for a in used for b in used if a < b]
    iso = ['nonisotropic' if b == a + 1 and a % 2 == 0 else 'isotropic' for a, b in pairs]
    return shape, tuple(iso)

if __name__ == '__main__':
    kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    for n in (1, 2):
        for k in range(1, kmax + 1):
            dim = 2 * k * (n + 1)
            tally = Counter(); excess = Counter()
            for cp in colored(k, 2 * n):
                kk, B1, B2, i = data(cp, 2 * n)
                T = sp_complex(kk, n, B1, B2, i, mat(kk, kk))
                assert T[0] == 0 and T[1] - T[2] + T[3] == dim, (cp, T)
                tally[T] += 1
                excess[(kind(cp, n)[1], kind(cp, n)[0].count('+'), T)] += 1
            print(f"SP({n}), k = {k}: {sum(tally.values())} fixed points, dimension {dim}; (T0,T1,T2,T3) -> count: {dict(tally)}")
            if n == 2:
                for key, v in sorted(excess.items(), key=str): print(f"     pairs {key[0]}, {key[1]+1} colours, T = {key[2]}: {v}")
    # SL(N) calibration: usual ADHM complex, T2 = 0 at every fixed point
    for N in (2, 3, 4):
        for k in range(1, kmax + 1):
            cnt = 0; ok = True
            for cp in colored(k, N):
                kk, B1, B2, i = data(cp, N)
                T = sl_complex(kk, N, B1, B2, i, mat(N, kk))
                ok &= (T == (0, 2 * N * k, 0)); cnt += 1
            print(f"SL({N}), k = {k}: {cnt} fixed points, all smooth (T2 = 0): {ok}")
