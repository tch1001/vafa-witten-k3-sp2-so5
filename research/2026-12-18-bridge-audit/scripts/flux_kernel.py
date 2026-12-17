#!/usr/bin/env python3
"""Brute-force check of the flux bookkeeping of the bridge on K3 (audit items 3 and 4).

H^2(K3, Z_2) = Lambda / 2 Lambda,  Lambda = 3U + 2E8(-1),  2^22 classes.
q(v) = v^2/2 mod 2 is the quadratic refinement; b(u, v) = u.v mod 2.

Checks, over all 2^22 classes (no formula used):
  1. the class sizes: 1 zero, n_e even nonzero, n_o odd;
  2. the 3x3 duality matrix: for u in each class, sum over v in each class of (-1)^(u.v);
  3. the Gauss sum  sum_v (-1)^(q(v) + u.v) = 2^11 (-1)^q(u);
  4. the same for the kernel twisted by the refinement, K'(u,v) = (-1)^(q(u) + u.v + q(v)),
     which is the other involution compatible with a scalar T (it pairs SP2 with SO5 minus).
"""
import numpy as np

n = 22
# Gram matrix mod 2
G = np.zeros((n, n), dtype=np.int64)
for i in range(3):
    G[2 * i, 2 * i + 1] = G[2 * i + 1, 2 * i] = 1
E8_edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (4, 7)]
diag = np.zeros(n, dtype=np.int64)        # v_i^2 / 2 mod 2
for blk in range(2):
    o = 6 + 8 * blk
    for i in range(8):
        diag[o + i] = 1                   # roots have square -2: v_i^2/2 = 1 mod 2
    for a, b in E8_edges:
        G[o + a, o + b] = G[o + b, o + a] = 1

size = 1 << n
idx = np.arange(size, dtype=np.int64)
bits = [(idx >> i) & 1 for i in range(n)]

qv = np.zeros(size, dtype=np.int64)
for i in range(n):
    if diag[i]:
        qv ^= bits[i]
    for j in range(i + 1, n):
        if G[i, j]:
            qv ^= bits[i] & bits[j]

is_zero = idx == 0
even = (qv == 0) & ~is_zero
odd = qv == 1
ne, no = int(even.sum()), int(odd.sum())
print("class sizes: zero 1, even nonzero %d, odd %d" % (ne, no))
assert ne == 2**21 + 2**10 - 1 and no == 2**21 - 2**10


def wht(f):
    """sum_v (-1)^(u . v) f(v) with the plain dot product on bit vectors."""
    a = f.astype(np.int64).copy()
    h = 1
    while h < size:
        a = a.reshape(-1, 2, h)
        x = a[:, 0, :] + a[:, 1, :]
        y = a[:, 0, :] - a[:, 1, :]
        a = np.stack([x, y], axis=1).reshape(-1)
        h *= 2
    return a


# index map u -> G u mod 2, so that plain dot product with (G u) is b(u, v)
Gu = np.zeros(size, dtype=np.int64)
for i in range(n):
    row = np.zeros(size, dtype=np.int64)
    for j in range(n):
        if G[i, j]:
            row ^= bits[j]
    Gu |= row << i
assert len(np.unique(Gu)) == size, "Gram matrix not invertible mod 2"

names = ["zero", "even", "odd"]
cls = [is_zero, even, odd]
M = {}
for cname, c in zip(names, cls):
    W = wht(c)[Gu]            # W[u] = sum_{v in class} (-1)^(b(u,v))
    for uname, u in zip(names, cls):
        vals = np.unique(W[u])
        assert len(vals) == 1, (uname, cname, vals)
        M[(uname, cname)] = int(vals[0])
print("duality matrix  sum_{v in column class} (-1)^(u.v),  u in row class:")
for u in names:
    print("   %-5s" % u, [M[(u, c)] for c in names])
assert [M[("zero", c)] for c in names] == [1, ne, no]
assert [M[("even", c)] for c in names] == [1, 2**10 - 1, -2**10]
assert [M[("odd", c)] for c in names] == [1, -(2**10 + 1), 2**10]

sign = 1 - 2 * qv
Wq = wht(sign)[Gu]
assert np.array_equal(Wq, 2**11 * sign)
print("Gauss sum: sum_v (-1)^(q(v)+u.v) = 2^11 (-1)^q(u) for all 2^22 classes u: OK")

# twisted kernel K' = P K P, P = diag((-1)^q): rows of the 3x3 matrix
print("twisted kernel (-1)^(q(u)+u.v+q(v)), same layout:")
for u, su in zip(names, [1, 1, -1]):
    print("   %-5s" % u, [su * sc * M[(u, c)] for c, sc in zip(names, [1, 1, -1])])
print("both kernels square to 2^22 times the identity (checked on the 3x3 matrices):")
import fractions
for tw in (False, True):
    A = [[fractions.Fraction((su * sc if tw else 1) * M[(u, c)], 2**11) for c, sc in zip(names, [1, 1, -1])]
         for u, su in zip(names, [1, 1, -1])]
    # A acts on (f_0, f_e, f_o) with f_e, f_o per class; column sums already include the class sizes
    A2 = [[sum(A[i][k] * A[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    assert A2 == [[1, 0, 0], [0, 1, 0], [0, 0, 1]], A2
print("   OK")
print("eigen-combinations: plain kernel fixes f_o - f_e; twisted kernel fixes f_o + f_e")
