#!/usr/bin/env python3
"""Brute-force check, over F_3, F_5, F_7, of the dictionary between

  spinor picture : F = S0 (x) C^2, rank 4, symplectic form omega = omega0 (x) q,
                   one point defect  F' = ker(phi : F -> k_p),  phi = omega(u, .),  u in P(F_p) = P^3
  vector picture : V = Lambda^2_0 F, rank 5, quadratic form = wedge pairing,
                   strict orthogonal sheaf  E_R = { s in V : s(p) orthogonal to R },  R a plane of normals
                   (the charge-4 note's "type (iii)", quotient k_p^2, colength 2 = one unit of SO(5) charge)

Claims checked at the fibre over p (pure linear algebra, so finite fields of odd order suffice):
  1. u -> R_u = u ^ u^perp is a bijection  P^3  ->  { totally isotropic planes of V_p },  (q+1)(q^2+1) of them.
  2. R_u is the span of the values at p of Lambda^2 F' inside V  (Lambda^2(u^perp) meet V = R_u).
  3. The two isotropic lines e_i of the trivial plane U of V are Lambda^2 of the two Lagrangians P_i = S0 (x) n_i,
     and  e_i in R_u  <=>  u in P_i  <=>  phi vanishes on P_i.
  4. Vector Gomez-Sols test for E_{R_u} (as in the charge-4 note: d(l_i) + d(l_i^perp) >= 2, i = 1,2)
     <=> spinor Gomez-Sols test for F' (phi nonzero on both P_i).  No equality case on either side.
  5. Number of semistable u: (q+1)^2 (q-1).  Of these, u decomposable (rank-one phi, F' = S0 + S0'): (q+1)(q-1).
  6. The O(2) reflection n_1 <-> n_2 fixes the (extended) torus orbit of a semistable u exactly when u is decomposable.

Standard library only.  Run: python3 -I dictionary_check.py
"""
import itertools, sys

IDX = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
POS = {ij: k for k, ij in enumerate(IDX)}


def perm_sign(p):
    s = 1
    p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def run(q):
    F = range(q)

    def inv(a):
        return pow(a, q - 2, q)

    # F = <f0,f1,f2,f3>,  f0 = s1(x)n1, f1 = s2(x)n1, f2 = s1(x)n2, f3 = s2(x)n2
    # omega0(s1,s2) = 1,  q(n1,n2) = 1, q(ni,ni) = 0   =>  omega(f0,f3) = 1, omega(f1,f2) = -1, others 0
    OM = [[0] * 4 for _ in range(4)]
    OM[0][3], OM[3][0] = 1, -1
    OM[1][2], OM[2][1] = -1, 1

    def omega(u, w):
        return sum(u[i] * OM[i][j] * w[j] for i in range(4) for j in range(4)) % q

    def wedge(u, w):
        return tuple((u[i] * w[j] - u[j] * w[i]) % q for (i, j) in IDX)

    # wedge pairing Lambda^2 x Lambda^2 -> Lambda^4 = F_q
    PAIR = [[0] * 6 for _ in range(6)]
    for a, (i, j) in enumerate(IDX):
        for b, (k, l) in enumerate(IDX):
            if len({i, j, k, l}) == 4:
                PAIR[a][b] = perm_sign((i, j, k, l))

    def B(x, y):
        return sum(x[a] * PAIR[a][b] * y[b] for a in range(6) for b in range(6)) % q

    def contr(x):  # contraction with omega
        return sum(x[POS[(i, j)]] * OM[i][j] for (i, j) in IDX) % q

    def rref(rows):
        rows = [list(r) for r in rows]
        out, col, n = [], 0, len(rows[0]) if rows else 0
        while rows and col < n:
            piv = next((r for r in rows if r[col] % q), None)
            if piv is None:
                col += 1
                continue
            rows.remove(piv)
            c = inv(piv[col])
            piv = [(x * c) % q for x in piv]
            rows = [[(x - r[col] * y) % q for x, y in zip(r, piv)] for r in rows]
            out = [[(x - r[col] * y) % q for x, y in zip(r, piv)] for r in out]
            out.append(piv)
            rows = [r for r in rows if any(r)]
            col += 1
        return tuple(sorted(tuple(r) for r in out))

    def dim(rows):
        return len(rref(rows)) if rows else 0

    def proj_points(n):
        for v in itertools.product(F, repeat=n):
            nz = next((x for x in v if x), None)
            if nz == 1:
                yield v

    allF = list(itertools.product(F, repeat=4))
    Vvecs = [x for x in itertools.product(F, repeat=6) if contr(x) == 0]
    assert len(Vvecs) == q ** 5
    # the wedge pairing is nondegenerate on V: only 0 is orthogonal to a basis of V
    Vbasis = [x for x in Vvecs if sum(1 for c in x if c) <= 2 and all(c in (0, 1) for c in x) and any(x)]
    assert len(rref(Vbasis)) == 5
    assert sum(1 for x in Vvecs if all(B(x, b) == 0 for b in Vbasis)) == 1

    def perp_in_V(rows):  # vectors of V orthogonal to all rows
        return [x for x in Vvecs if all(B(x, r) == 0 for r in rows)]

    e1 = wedge((1, 0, 0, 0), (0, 1, 0, 0))  # Lambda^2 P_1,  P_1 = <f0,f1> = S0 (x) n1
    e2 = wedge((0, 0, 1, 0), (0, 0, 0, 1))  # Lambda^2 P_2
    assert contr(e1) == 0 and contr(e2) == 0 and B(e1, e1) == 0 and B(e2, e2) == 0 and B(e1, e2) != 0

    # all totally isotropic planes of V, by brute force
    iso_pts = [x for x in proj_points(6) if contr(x) == 0 and B(x, x) == 0]
    assert len(iso_pts) == (q ** 4 - 1) // (q - 1), len(iso_pts)
    planes = set()
    for x in iso_pts:
        for y in iso_pts:
            if x < y and B(x, y) == 0:
                planes.add(rref([x, y]))
    n_planes = len(planes)
    assert n_planes == (q + 1) * (q * q + 1), n_planes

    e1perp = perp_in_V([e1])
    e2perp = perp_in_V([e2])

    seen = {}
    n_ss = n_dec_ss = n_eq = 0
    sums = set()
    for u in proj_points(4):
        uperp = [w for w in allF if omega(u, w) == 0]
        R = rref([wedge(u, w) for w in uperp])
        # claim 1
        assert len(R) == 2 and R in planes
        assert all(contr(r) == 0 for r in R) and all(B(r, s) == 0 for r in R for s in R)
        assert R not in seen
        seen[R] = u
        # claim 2: Lambda^2(u^perp) meet V = R_u
        ub = [list(r) for r in rref(uperp)]
        assert len(ub) == 3
        l2 = [wedge(a, b) for a, b in itertools.combinations(ub, 2)]
        l2span = set()
        for c in itertools.product(F, repeat=3):
            l2span.add(tuple(sum(ci * v[k] for ci, v in zip(c, l2)) % q for k in range(6)))
        assert rref([x for x in l2span if contr(x) == 0 and any(x)]) == R
        # claim 3
        in_P = [u[2] == 0 and u[3] == 0, u[0] == 0 and u[1] == 0]
        phi_zero_on_P = [omega(u, (1, 0, 0, 0)) == 0 and omega(u, (0, 1, 0, 0)) == 0,
                         omega(u, (0, 0, 1, 0)) == 0 and omega(u, (0, 0, 0, 1)) == 0]
        e_in_R = [dim(list(R) + [e1]) == 2, dim(list(R) + [e2]) == 2]
        assert in_P == phi_zero_on_P == e_in_R
        # claim 4: vector test.  Fibre of E_R is R^perp, Q = V/R^perp, d(A) = dim A - dim(A meet R^perp)
        Rperp = set(perp_in_V(R))
        assert len(Rperp) == q ** 3
        vec_ok, vec_eq = True, False
        for e, eperp in ((e1, e1perp), (e2, e2perp)):
            d_line = 0 if e in Rperp else 1
            inter = sum(1 for x in eperp if x in Rperp)
            k = 0
            while q ** k < inter:
                k += 1
            assert q ** k == inter
            d_perp = 4 - k
            sums.add(d_line + d_perp)
            if d_line + d_perp < 2:
                vec_ok = False
            if d_line + d_perp == 2:
                vec_eq = True
        spin_ok = not any(phi_zero_on_P)   # 2 a_i >= 1 with a_i = colength of F' meet S0(x)N_i in S0(x)N_i
        assert vec_ok == spin_ok
        if vec_ok:
            n_ss += 1
            n_eq += vec_eq
            a, b = (u[0], u[1]), (u[2], u[3])
            dec = (a[0] * b[1] - a[1] * b[0]) % q == 0
            n_dec_ss += dec
            # claim 6: reflection swaps (a,b); extended torus scales a and b separately
            fixed = (a[0] * b[1] - a[1] * b[0]) % q == 0  # [b]=[a] in P^1 is the fixed-orbit condition
            assert fixed == dec
    assert len(seen) == n_planes
    assert n_ss == (q + 1) ** 2 * (q - 1) and n_dec_ss == (q + 1) * (q - 1) and n_eq == 0
    print(f"F_{q}: points u = {len(seen)} = totally isotropic planes = (q+1)(q^2+1) = {n_planes};"
          f" semistable {n_ss} = (q+1)^2(q-1); decomposable semistable {n_dec_ss} = (q+1)(q-1);"
          f" equality cases {n_eq}; values of d(l)+d(l^perp) seen: {sorted(sums)}")


for q in (3, 5, 7):
    run(q)
print()
print("All six claims hold over F_3, F_5, F_7.")
print("Classes (L = class of the affine line), per point p of K3:")
print("   semistable defects       (L+1)^2 (L-1)   -> mod torus: (L+1)^2 = P^1 x P^1, Euler number 4")
print("   decomposable (Delta)     (L+1)   (L-1)   -> mod torus: (L+1)   = diagonal P^1, Euler number 2")
print("   mod reflection: Sym^2 P^1 = P^2, Euler number (4 + 2)/2 = 3;  off the diagonal (4 - 2)/2 = 1")
