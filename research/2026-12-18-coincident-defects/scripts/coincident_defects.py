#!/usr/bin/env python3
"""Stringy count of two and three coincident point defects on a stable SP2 bundle, two ways.

Local model.  Near "stable SP(n) bundle with k point defects at one point" the Uhlenbeck space is, across the
bundle directions, the cone X_k = centred space of SP(n) instantons of charge k on C^2 with the point-like ones
included: ADHM data (B1, B2, J), K = C^k with a symmetric form, B_a self-adjoint and traceless, J in K (x) W,
W = C^2n symplectic, [B1, B2] + (J, J) = 0, modulo O(k).  dim X_k = 2k(n+1) - 2.
phi_k = stringy Euler number of X_k at its vertex.  SP(1) = SU(2), where phi_k = 2, 5, 10 (Hilbert scheme).

Formula used (by hand, see the note):  phi_k = E_k / w_k,  w_k = (a+b)(k(n+1) - 1) the weight of the volume
form under a contracting C*, E_k = stringy orbifold Euler number of [X_k minus vertex / C*].

Method A (torus localisation): E_k = sum over the one-dimensional torus orbits y of the local value f(y);
  f(y) = number of conjugacy classes of the stabiliser of y in O(k) x C*  (found here by brute force),
  times phi_m for each cluster of m >= 2 coincident point defects in y (recursion).
Method B (sector enumeration, k = 2 only): E_2 = sum over conjugacy classes (g, c) of O(2) x C* of the Euler
  number of the fixed locus modulo the centraliser, each from its geometry (projective spaces and quotients).
The script compares A and B sector by sector, for n = 1..4.
Method C (generating function, every k): the points-on-an-axis part of E_k in closed form (Burnside count of
  coloured configurations on a line), which turns the recursion into
      sum over m | k of  c_m ((n+1) m - k/m)  =  R_k / 2,        F = sum phi_k q^k = prod (1 - q^m)^(-c_m),
  R_k = sum of stabiliser orders over the one-dimensional torus orbits of honest instantons of charge k.

Standard library only, exact fractions.  Run:  python3 -I coincident_defects.py
Reads ../../2026-12-18-charge7/output/charge7_total.out.txt for part D.
"""
from fractions import Fraction as Fr
from collections import Counter
from itertools import combinations
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from stab import Pt, stabiliser, classes, label, check_data

NCHECK, FAILS = [0], []
def check(msg, ok):
    NCHECK[0] += 1
    if not ok: FAILS.append(msg)
    print(('ok   ' if ok else 'FAIL ') + msg)
def fmt(x):
    x = Fr(x)
    return str(x.numerator) if x.denominator == 1 else '%d/%d' % (x.numerator, x.denominator)
def row(v): return ', '.join(fmt(x) for x in v)

ORTH = lambda k: {(i, i) for i in range(k)}
HYP = {(0, 1), (1, 0)}
def diagB(axis, entries):
    B = [None, None]; B[axis] = {(i, i): (Fr(e), tag) for i, (e, tag) in enumerate(entries) if tag}
    return tuple(B)
def offB(axis, entries):
    B = [None, None]; B[axis] = {ij: (Fr(0), 'y') for ij in entries}
    return tuple(B)

def weight_vectors(n): return [(i, s) for i in range(n) for s in (+1, -1)]          # u_i and its partner u_i*
def n_long(n): return len(weight_vectors(n))                                         # 2n
def n_short(n):                                                                      # unordered {u, v}, v not u, u*
    return sum(1 for u, v in combinations(weight_vectors(n), 2) if u[0] != v[0])

def families(k, n, wj=1):
    """the one-dimensional torus orbits of X_k minus vertex, as (name, data, number, Euler weight, clusters).
    'clusters': sizes m >= 2 of coincident point defects, each contributing a factor phi_m."""
    F = []
    L1 = Pt(1, ORTH(1), J={(0, 0): (Fr(0), 'x')}, wJ=(wj,))
    S = Pt(2, HYP, J={(0, 0): (Fr(0), 'x'), (1, 1): (Fr(0), 'x2')}, wJ=(wj, wj))
    if k == 1:
        F.append(('long-root instanton', L1, n_long(n), 1, ()))
    if k == 2:
        for a in (0, 1):
            F.append(('two points on axis %d, trivial bundle' % (a + 1), Pt(2, ORTH(2), diagB(a, [(0, 'b'), (Fr(1, 2), 'b')])), 1, 1, ()))
        F.append(('long-root instanton + a point at the origin', L1.add_points(1), n_long(n), 1, ()))
        for a in (0, 1):
            F.append(('charge 2 long-root instanton, axis %d' % (a + 1),
                      Pt(2, HYP, offB(a, [(1, 0)]), {(0, 0): (Fr(0), 'x')}, (wj,)), n_long(n), 1, ()))
        F.append(('short-root instanton', S, n_short(n), 1, ()))
    if k == 3:
        for a in (0, 1):
            ax = 'axis %d' % (a + 1)
            F.append(('three points on %s, generic' % ax, Pt(3, ORTH(3), diagB(a, [(0, 'b1'), (0, 'b2'), (0, 'b3')])), 1, -1, ()))
            F.append(('three points on %s, {a, -a, 0}' % ax, Pt(3, ORTH(3), diagB(a, [(0, 'b'), (Fr(1, 2), 'b'), (0, None)])), 1, 1, ()))
            F.append(('three points on %s, {a, wa, w^2 a}' % ax, Pt(3, ORTH(3), diagB(a, [(0, 'b'), (Fr(1, 3), 'b'), (Fr(2, 3), 'b')])), 1, 1, ()))
            F.append(('a point and a double point on %s' % ax, Pt(2, ORTH(2), diagB(a, [(0, 'b1'), (0, 'b2')]), frozen=(1,)), 1, 1, (2,)))
        F.append(('long-root instanton + a double point at the origin', L1, n_long(n), 1, (2,)))
        for a in (0, 1):
            F.append(('charge 2 long-root instanton, axis %d, + a point at the origin' % (a + 1),
                      Pt(2, HYP, offB(a, [(1, 0)]), {(0, 0): (Fr(0), 'x')}, (wj,)).add_points(1), n_long(n), 1, ()))
            F.append(('charge 3 long-root instanton, axis %d' % (a + 1),
                      Pt(3, HYP | {(2, 2)}, offB(a, [(2, 0), (1, 2)]), {(0, 0): (Fr(0), 'x')}, (wj,)), n_long(n), 1, ()))
        F.append(('short-root instanton + a point at the origin', S.add_points(1), n_short(n), 1, ()))
    return F

CACHE = {}
def group(pt, wB, L, key):
    if key not in CACHE:
        G = stabiliser(pt, wB, L)
        CACHE[key] = (len(G), classes(G, L))
    return CACHE[key]

def E_orb(k, n, phi, wB=(1, 1), wj=1, L=12, show=False, sectors=None, effective=False):
    tot = Fr(0)
    for name, pt, num, ew, clusters in families(k, n, wj):
        if num == 0: continue
        if effective:                                    # n = 0: the O(1)'s act trivially, keep (permutation, c) only
            G = stabiliser(pt, wB, L)
            ncl = len({(sg, t) for sg, d, t in G})       # image is abelian in every case used
            order = ncl
        else:
            order, cls = group(pt, wB, L, (name, wB, wj, L))
            ncl = len(cls)
        val = Fr(ncl)
        for m in clusters: val *= phi[m]
        tot += num * ew * val
        if sectors is not None and not clusters:
            for c in cls: sectors[label(c[0], L)] += num * ew
        if show:
            print('     %-62s x %3d  Euler weight %2d  group order %3d, classes %2d%s  -> %s'
                  % (name, num, ew, order, ncl, ''.join(' x phi_%d' % m for m in clusters), fmt(num * ew * val)))
    return tot

def w_vol(k, n, wB=(1, 1)): return (wB[0] + wB[1]) * (k * (n + 1) - 1)

# =============================================================================================
print('0. the data: every representative solves the ADHM equations')
# =============================================================================================
allok = True
for k in (1, 2, 3):
    for name, pt, num, ew, cl in families(k, 2):
        allok &= check_data(pt)
check('all representatives: B self-adjoint, [B1, B2] = 0, columns of J pairwise isotropic', allok)
check('number of long-root slots 2n and of short-root pairs 2n(n-1), n = 1..5',
      all(n_long(n) == 2 * n and n_short(n) == 2 * n * (n - 1) for n in range(1, 6)))

# =============================================================================================
print('\n1. method A: torus localisation, stabilisers by brute force')
# =============================================================================================
PHI = {}
for n in (1, 2, 3, 4):
    phi = {0: Fr(1)}
    for k in (1, 2, 3):
        if n == 2: print('   n = 2 (SP2), k = %d:' % k)
        E = E_orb(k, n, phi, show=(n == 2))
        phi[k] = E / w_vol(k, n)
        if n == 2: print('     E_%d = %s,  w_%d = %d,  phi_%d = %s' % (k, fmt(E), k, w_vol(k, n), k, fmt(phi[k])))
    PHI[n] = phi
    print('   n = %d: phi_1, phi_2, phi_3 = %s' % (n, row([phi[1], phi[2], phi[3]])))
check('SU(2) = SP(1): 2, 5, 10, the Hilbert scheme values (coefficients of prod (1-q^m)^-2)', [PHI[1][k] for k in (1, 2, 3)] == [2, 5, 10])
check('SP2: phi_1 = 2, phi_2 = 29/5, phi_3 = 58/5', [PHI[2][k] for k in (1, 2, 3)] == [2, Fr(29, 5), Fr(58, 5)])
check('closed forms, n = 1..4: phi_2 = (2n^2 + 8n + 5)/(2n + 1), phi_3 = 2 phi_2',
      all(PHI[n][2] == Fr(2 * n * n + 8 * n + 5, 2 * n + 1) and PHI[n][3] == 2 * PHI[n][2] for n in PHI))
# n = 0: no bundle at all, X_k = centred symmetric product of C^2; known answer = number of partitions
phi0 = {0: Fr(1), 1: Fr(1)}
for k in (2, 3):
    phi0[k] = E_orb(k, 0, phi0, effective=True) / w_vol(k, 0)
check('same code with no bundle (n = 0, symmetric product of C^2): 2 and 3, the numbers of partitions', [phi0[2], phi0[3]] == [2, 3])
# another contracting C*: weights (1, 3) on the two axes
for n, L in ((1, 420), (2, 420), (1, 840)):
    ph = {0: Fr(1)}
    for k in (1, 2, 3):
        ph[k] = E_orb(k, n, ph, wB=(1, 3), wj=2, L=L) / w_vol(k, n, (1, 3))
    check('n = %d, with the C* of weights (1, 3) on the axes instead of (1, 1) (roots of unity of order %d): same phi' % (n, L),
          all(ph[k] == PHI[n][k] for k in (1, 2, 3)))

# =============================================================================================
print('\n2. method B, two defects: sector by sector from the geometry of the fixed loci')
# =============================================================================================
def e_P(N): return N + 1                                           # Euler number of P^N
def sectors_B(n):
    """Euler number of {fixed locus of (g, c)} / centraliser, for each class (g, c) of O(2) x C* that fixes
    a non-zero point.  K = C^2; B_a has components B++ , B-- (weights +-2 under SO(2)); J = (J+, J-) in W + W.
    label = (c, eigenvalues of g), as fractions of a full turn."""
    half, z = Fr(1, 2), Fr(0)
    S = {}
    # (1, 1): the whole space.  It is the hypertoric space C^(4n+4)///U(1), weights (2, 2, 1^2n), modulo a
    # reflection.  One-dim torus orbits of the hypertoric space: ordered pairs of distinct coordinates,
    # (2n+2)(2n+1); the reflection fixes the 2 with both in B and the 2n with J+ = J-.
    S[(z, (z, z))] = Fr((2 * n + 2) * (2 * n + 1) + 2 + 2 * n, 2)
    # (g, c) = (-1, -1): B -> -B, J -> J.  Fixed: B = 0, J = (J+, J-) both non-zero, omega(J+, J-) = 0, modulo
    # SO(2) x C* and the swap: {([J+], [J-]) in P^(2n-1) x P^(2n-1), omega = 0} / swap; swap fixes the diagonal.
    S[(half, (half, half))] = Fr(e_P(2 * n - 1) * e_P(2 * n - 2) + e_P(2 * n - 1), 2)
    # (-1, 1): J -> -J.  Fixed: J = 0, two points of C^2 with centre 0: (C^2 minus 0)/(+-1, C*) = P^1.
    S[(z, (half, half))] = Fr(e_P(1))
    # (quarter turn, -1): B fixed, J = 0 again; centraliser SO(2) x C*; quotient is again P^1.
    S[(half, (Fr(1, 4), Fr(3, 4)))] = Fr(e_P(1))
    # (third of a turn, c = its inverse on J+): fixed B-- in C^2 and J+ in W, both non-zero for a closed orbit,
    # modulo SO(2) x C*: P^1 x P^(2n-1).  Two such classes.
    for c in (Fr(1, 3), Fr(2, 3)):
        S[(c, (Fr(1, 3), Fr(2, 3)))] = Fr(e_P(1) * e_P(2 * n - 1))
    # (reflection, 1): fixed B diagonal (C^2), J = e_0 (x) w (C^2n); centraliser acts by w -> -w:
    # P^(2n+1) / (+-1 on the last 2n coordinates); fixed set P^1 + P^(2n-1).
    # (reflection, -1): the same with B off-diagonal and J = e_1 (x) w.
    for c in (z, half):
        S[(c, (z, half))] = Fr(e_P(2 * n + 1) + e_P(1) + e_P(2 * n - 1), 2)
    return S
okB, okS = True, True
for n in (1, 2, 3, 4):
    SB = sectors_B(n)
    SA = Counter()
    EA = E_orb(2, n, PHI[n], sectors=SA)
    EB = sum(SB.values())
    okB &= (EB == EA == 4 * n * n + 16 * n + 10)
    okS &= (dict(SA) == SB)
    if n == 2:
        print('   n = 2: sector (c; eigenvalues of g), method B (geometry), method A (classes of stabilisers)')
        for lab in sorted(SB):
            print('     c = %-4s g ~ (%s)  %6s %6s' % (fmt(lab[0]), row(lab[1]), fmt(SB[lab]), fmt(SA[lab])))
        print('     total %s and %s;  phi_2 = %s' % (fmt(EB), fmt(EA), fmt(EB / w_vol(2, n))))
check('two defects, n = 1..4: methods A and B agree in each of the 8 sectors', okS)
check('two defects, n = 1..4: both totals are 4n^2 + 16n + 10, so phi_2 = (2n^2 + 8n + 5)/(2n + 1): 5 for SU(2), 29/5 for SP2', okB)
# by hand, encoded: the same formula on SU(N) at charge 2 (U(2) ADHM data): axes N^2 + 3N, instanton + point
# 2N^2(N-1), charge 2 instantons 6N(N-1); volume weight 4N - 2.  Known answer N(N+3)/2 (Gieseker space).
check('by hand, SU(N) at charge 2, N = 2..8: (N^2 + 3N + 2N^2(N-1) + 6N(N-1)) / (4N - 2) = N(N+3)/2',
      all(Fr(N * N + 3 * N + 2 * N * N * (N - 1) + 6 * N * (N - 1), 4 * N - 2) == Fr(N * (N + 3), 2) for N in range(2, 9)))

def eta_series(a, N):
    sig = [Fr(0)] * N
    for d in range(1, N):
        ad = Fr(a(d))
        if ad:
            for k in range(d, N, d): sig[k] += d * ad
    p = [Fr(0)] * N; p[0] = Fr(1)
    for n in range(1, N):
        p[n] = sum(sig[k] * p[n - k] for k in range(1, n + 1)) / n
    return p
def smul(a, b, L):
    c = [Fr(0)] * (L + 1)
    for i, x in enumerate(a[:L + 1]):
        if x:
            for j in range(min(L + 1 - i, len(b))):
                if b[j]: c[i + j] += x * b[j]
    return c
def exponents(f, N):
    """c_m with f = prod (1 - q^m)^(-c_m), from the coefficients f[0..N-1]."""
    c = {}
    cur = [Fr(1)] + [Fr(0)] * (N - 1)
    for m in range(1, N):
        c[m] = f[m] - cur[m]
        cur = eta_series(lambda d: c.get(d, 0), N)
    return c

# =============================================================================================
print('\n3. method C: generating function')
# =============================================================================================
def sigma(k): return sum(d for d in range(1, k + 1) if k % d == 0)
def axis_formula(c, k):
    """one axis: [q^k] (F Dt - F + 1),  Dt = sum_m c_m q^m / (1 - q^m)^2,  F = prod (1 - q^m)^(-c_m).
    Derivation (by hand): sum over configurations y of k points on a line, centre 0, modulo scaling, of the
    orbifold count of y = sum over roots of unity g of the number of scaling orbits of g-fixed coloured
    configurations (Burnside) = sum over g of d/dL at L = 1 of the class of the g-fixed locus."""
    F = eta_series(lambda m: c.get(m, 0), k + 1)
    Dt = [Fr(0)] * (k + 1)
    for m in range(1, k + 1):
        for jj in range(1, k // m + 1): Dt[m * jj] += Fr(c.get(m, 0)) * jj
    return smul(F, Dt, k)[k] - F[k]
def brute_parts(k, n):
    """from the brute force of method A: the axis part of E_k, and R_k (orbits made of an instanton only)."""
    axis, R = Fr(0), Fr(0)
    for name, pt, num, ew, clusters in families(k, n):
        if num == 0: continue
        order, cls = group(pt, (1, 1), 12, (name, (1, 1), 1, 12))
        if name.startswith(('two points', 'three points', 'a point and')):
            v = Fr(len(cls))
            for m in clusters: v *= PHI[n][m]
            axis += num * ew * v
        elif 'point' not in name:
            assert order == len(cls)                                   # cyclic
            R += num * order
    return axis, R
okax, okR, okrec = True, True, True
for n in (1, 2, 3, 4):
    c = exponents([Fr(1)] + [PHI[n][k] for k in (1, 2, 3)], 4)
    Rk = {}
    for k in (1, 2, 3):
        ax, Rk[k] = brute_parts(k, n)
        okax &= (ax == 2 * axis_formula(c, k))
        okR &= (Rk[k] == 4 * n * sigma(k) + (4 * n * (n - 1) * sigma(k // 2) if k % 2 == 0 else 0))
        okrec &= (2 * axis_formula(c, k) + sum(Rk[j] * PHI[n][k - j] for j in range(1, k + 1)) == PHI[n][k] * w_vol(k, n))
        okrec &= (sum(c[m] * ((n + 1) * m - Fr(k, m)) for m in range(1, k + 1) if k % m == 0) == Rk[k] / 2)
    if n == 2: print('   SP2: axis part of E_2, E_3 = %s, %s;  R_1, R_2, R_3 = %s' % (fmt(brute_parts(2, 2)[0]), fmt(brute_parts(3, 2)[0]), row([Rk[1], Rk[2], Rk[3]])))
check('axis part, k = 2, 3, n = 1..4: the closed formula equals the stratified brute-force sum (10 and 20 + 4 phi_2)', okax)
check('instanton part, k = 1, 2, 3, n = 1..4: R_k = 4n sigma(k) + 4n(n-1) sigma(k/2)  (long roots, short roots)', okR)
check('so E_k = 2 x axis formula + sum_j R_j phi_(k-j), and  sum_(m|k) c_m ((n+1)m - k/m) = R_k/2,  k = 1, 2, 3, n = 1..4', okrec)
def solve_c(hv, R, M):
    """c_m from  sum_(m|k) c_m (hv m - k/m) = R(k)/2,  k = 1..M  (hv = dual Coxeter number)."""
    c = {}
    for k in range(1, M + 1):
        c[k] = (Fr(R(k), 2) - sum(c[m] * (hv * m - Fr(k, m)) for m in range(1, k) if k % m == 0)) / (hv * k - 1)
    return c
M = 16
check('SU(N), N = 2..6, every charge up to %d: R_k = 2N(N-1) sigma(k) (N(N-1)/2 root SU(2)s, each 4 sigma(k)) gives c_m = N, the known answer' % M,
      all(set(solve_c(N, lambda k: 2 * N * (N - 1) * sigma(k), M).values()) == {N} for N in range(2, 7)))
def R_sp(n): return lambda k: 4 * n * sigma(k) + (4 * n * (n - 1) * sigma(k // 2) if k % 2 == 0 else 0)
check('SP(n), n = 1..5, every charge up to %d: c_m = 2 for m odd and 2 + 2n(n-1)/(2n+1) for m even' % M,
      all(all(cm_ == 2 + (Fr(2 * n * (n - 1), 2 * n + 1) if m % 2 == 0 else 0) for m, cm_ in solve_c(n + 1, R_sp(n), M).items()) for n in range(1, 6)))
CSP2 = solve_c(3, R_sp(2), M)
FSP2 = eta_series(lambda m: CSP2[m], 9)
print('   SP2, every charge:  F = prod (1-q^m)^-2 (1-q^2m)^-4/5 = 1 + ' + ' + '.join('%s q^%d' % (fmt(FSP2[k]), k) for k in range(1, 7)) + ' + ...')
check('its first terms are the brute-force counts 2, 29/5, 58/5; four coincident defects would count 638/25 (SU(2): 20)',
      FSP2[1:4] == [PHI[2][k] for k in (1, 2, 3)] and FSP2[4] == Fr(638, 25))

# =============================================================================================
print('\n4. how many kinds of defect')
# =============================================================================================
Floc = [Fr(1), PHI[2][1], PHI[2][2], PHI[2][3]]
cm = exponents(Floc, 4)
print('   SP2, local series: 1 + 2q + (29/5) q^2 + (58/5) q^3 + ... = prod (1-q^m)^(-c_m), c_1, c_2, c_3 = ' + row([cm[1], cm[2], cm[3]]))
check('c_1 = 2, c_2 = 14/5, c_3 = 2: two kinds as for SU(2), plus 4/5 at length 2 from the short-root instantons',
      [cm[1], cm[2], cm[3]] == [2, Fr(14, 5), 2])
check('for every n = 1..4: c_1 = 2, c_2 = 2 + 2n(n-1)/(2n+1), c_3 = 2',
      all((lambda c: [c[1], c[2], c[3]] == [2, 2 + Fr(2 * n * (n - 1), 2 * n + 1), 2])(exponents([Fr(1)] + [PHI[n][k] for k in (1, 2, 3)], 4)) for n in PHI))
print('   local counts of 1, 2, 3 coincident defects under each reading:')
cands = (('2 kinds, prod (1-q^m)^-2 (SU(2))', lambda m: 2), ('9/4 kinds, prod (1-q^m)^-9/4', lambda m: Fr(9, 4)),
         ('Phi = (eta(tau)eta(2tau))^-36', lambda m: Fr(3, 2) + (Fr(3, 2) if m % 2 == 0 else 0)),
         ('3 kinds', lambda m: 3), ('4 kinds (the rule)', lambda m: 4))
for name, a in cands:
    s = eta_series(a, 4)
    print('     %-36s %8.3f %8.3f %8.3f' % (name, float(s[1]), float(s[2]), float(s[3])))
print('     %-36s %8.3f %8.3f %8.3f' % ('stringy count, SP2', float(Floc[1]), float(Floc[2]), float(Floc[3])))
def kinds_from(k, val):
    lo, hi = Fr(1), Fr(5)
    for _ in range(60):
        mid = (lo + hi) / 2
        if eta_series(lambda m: mid, k + 1)[k] < val: lo = mid
        else: hi = mid
    return float(lo)
ke = [kinds_from(k, Floc[k]) for k in (1, 2, 3)]
print('   number of kinds K with prod (1-q^m)^-K matching each count alone: %.3f, %.3f, %.3f' % tuple(ke))
check('each count alone sits between 2 and 9/4 kinds; none is near 3 or 4', all(2 - 1e-9 <= x < 2.25 for x in ke))
K_eff = 2 + Fr(4, 5) / 2
print('   growth of the closed form: prod (1-q^m)^-a (1-q^2m)^-b grows like a + b/2 kinds: K = %s = %.1f' % (fmt(K_eff), float(K_eff)))
print('   shift the bridge would need for a factor growing like K kinds: 2K = %s (9/4 kinds -> 9/2, 2 -> 4, 3 -> 6, 4 -> 8)' % fmt(2 * K_eff))
check('K = 12/5: above 9/4, below 3; 2K = 24/5 is not a half-integer, the smallest shift at or above it is 5', K_eff == Fr(12, 5) and Fr(9, 4) < K_eff < 3)

# =============================================================================================
print('\n5. on K3, and against the bridge at charges 4 to 6')
# =============================================================================================
STR = eta_series(lambda m: 24 * CSP2[m], 8)                               # prod (1-q^m)^-48 (1-q^2m)^-96/5
f24 = [Fr(1)]
for _ in range(24): f24 = smul(f24, Floc, 3)
check('24th power of the brute-force local series = closed form, through three defects', f24[:4] == STR[:4])
print('   stringy defect factor on K3 (24th power), lengths 1 to 3: ' + row(STR[1:4]) + '  = %.1f, %.1f' % (float(STR[2]), float(STR[3])))
print('   for comparison: 2 kinds 48, 1224, 21952;  Phi 36, 738, 11064;  rule 96, 4752, 161408')
check('48, 6216/5, 114368/5', STR[1:4] == [48, Fr(6216, 5), Fr(114368, 5)])
two = eta_series(lambda m: 48, 4); ph = eta_series(lambda m: 36 + (36 if m % 2 == 0 else 0), 4); ru = eta_series(lambda m: 96, 4)
check('comparison row as quoted', two[1:4] == [48, 1224, 21952] and ph[1:4] == [36, 738, 11064] and ru[1:4] == [96, 4752, 161408])
check('from two defects on, the stringy factor on K3 has fifths in it (6216/5, 114368/5, ...); the bridge values have only powers of 2 below the line',
      all(STR[k].denominator % 5 == 0 for k in (2, 3, 4, 5)))
own_shift = Fr(48 + 2 * Fr(96, 5), 24)
print('   as an eta quotient it is eta(tau)^-48 eta(2tau)^-96/5, leading power q^-%s: not a half-integer shift' % fmt(own_shift))
check('its own shift is 18/5, and 2K = 24/5: it cannot be a modular factor of the bridge at any shift', own_shift == Fr(18, 5) and own_shift != 2 * K_eff)
check('the stringy factor is not Phi and not of the form eta(tau)^-a eta(2tau)^-a (which needs c_1 : c_2 = 1 : 2; here 2 : 14/5)',
      STR[1] != ph[1] and cm[2] != 2 * cm[1])
# rows of the rule without defects, from the charge 7 output (as in three_defect.py)
src = os.path.join(HERE, '..', '..', '2026-12-18-charge7', 'output', 'charge7_total.out.txt')
cur, blocks = None, []
for line in open(src):
    s = line.rstrip('\n'); t = s.strip().split()
    if len(t) == 2 and t[0] == 'charge' and t[1].isdigit():
        cur = int(t[1]); blocks.append((cur, [])); continue
    if cur is None: continue
    if s.strip().startswith('total'):
        blocks[-1][1].append(('total', Fr(t[-1]))); cur = None; continue
    try: val = Fr(t[-1])
    except Exception: continue
    blocks[-1][1].append((s.strip(), val))
check('the charge 7 output has 8 tables (charges 4 to 7, odd then even)', [b[0] for b in blocks] == [4, 5, 6, 7, 4, 5, 6, 7])
def kind(lab):
    if lab.startswith('slope-stable symplectic'): return 'stable'
    if lab.startswith('orthogonal sum, 0 defects'): return 'pairs'
    if lab.startswith('X (x) W, 0 defects'): return 'XW'
    if lab.startswith('self-extensions of X, 0 defects'): return 'selfext'
    if 'bundles, 0 more defects' in lab: return 'L'
    return None
KINDS = ('stable', 'pairs', 'XW', 'selfext', 'L')
BL = {'odd': {3: dict.fromkeys(KINDS, Fr(0))}, 'even': {3: dict.fromkeys(KINDS, Fr(0))}}
BL['odd'][3]['XW'] = Fr(1, 4)
TOT = {'odd': {3: Fr(1, 4)}, 'even': {3: Fr(0)}}
for idx, (k, rws) in enumerate(blocks):
    cls = 'odd' if idx < 4 else 'even'
    d = dict.fromkeys(KINDS, Fr(0))
    for lab, v in rws:
        if lab == 'total': TOT[cls][k] = v
        elif kind(lab): d[kind(lab)] += v
    BL[cls][k] = d
check('charge 4 rows as before: odd 276 pairs; even 276 pairs, 6 from N (x) W, 24 self-extensions',
      BL['odd'][4] == {'stable': 0, 'pairs': 276, 'XW': 0, 'selfext': 0, 'L': 0} and
      BL['even'][4] == {'stable': 0, 'pairs': 276, 'XW': 6, 'selfext': 24, 'L': 0})
BRIDGE = {'odd': {3: Fr(1, 4), 4: Fr(1059, 8), 5: Fr(81483)}, 'even': {3: Fr(0), 4: Fr(1035, 8), 5: Fr(162915, 2)}}   # shift 9/2, three_defect.py part A
def total(cls, wts, fac, k):
    B = {j: sum(Fr(wts[kd]) * BL[cls][j][kd] for kd in KINDS) for j in range(3, k + 1)}
    return sum(B[j] * fac[k - j] for j in range(3, k + 1) if k - j < len(fac))
W1 = dict(stable=1, pairs=1, XW=1, selfext=1, L=1)
WH = dict(stable=1, pairs=Fr(1, 2), XW=1, selfext=1, L=1)
print('   totals = bundles without defects x defect factor (assumption: the same factor on every bundle row)')
print('   %-34s %-5s %12s %14s %16s' % ('', 'class', 'charge 4', 'charge 5', 'charge 6'))
out = {}
for nm, fac in (('stringy factor, every bundle 1', STR), ('stringy factor, pairs at 1/2', STR), ('Phi, every bundle 1', ph), ('2 kinds, every bundle 1', two)):
    w = WH if 'pairs at' in nm else W1
    for cls in ('odd', 'even'):
        v = [total(cls, w, fac, k) for k in (4, 5, 6)]
        out[(nm, cls)] = v
        print('   %-34s %-5s %12s %14s %16s' % (nm, cls, fmt(v[0]), fmt(v[1]), '%.1f' % float(v[2])))
for cls in ('odd', 'even'):
    print('   %-34s %-5s %12s %14s %16s' % ('the rule as counted (4 kinds)', cls, fmt(TOT[cls][4]), fmt(TOT[cls][5]), fmt(TOT[cls][6])))
for cls in ('odd', 'even'):
    print('   %-34s %-5s %12s %14s' % ('bridge at shift 9/2 wants', cls, fmt(BRIDGE[cls][4]), fmt(BRIDGE[cls][5])))
check('charge 4 under the stringy factor: odd 288 (or 150 with pairs at 1/2), even 306 (or 168); the bridge wants 1059/8 and 1035/8',
      out[('stringy factor, every bundle 1', 'odd')][0] == 288 and out[('stringy factor, pairs at 1/2', 'odd')][0] == 150 and
      out[('stringy factor, every bundle 1', 'even')][0] == 306 and out[('stringy factor, pairs at 1/2', 'even')][0] == 168)
d4 = out[('stringy factor, every bundle 1', 'odd')][0] - out[('stringy factor, every bundle 1', 'even')][0]
d5 = out[('stringy factor, every bundle 1', 'odd')][1] - out[('stringy factor, every bundle 1', 'even')][1]
print('   odd minus even under the stringy factor: %s at charge 4, %s at charge 5; the bridge at 9/2 wants 3 and 51/2' % (fmt(d4), fmt(d5)))
check('no fit at charge 4 or 5 in either class, with pairs at 1 or at 1/2',
      all(out[(nm, cls)][i] != BRIDGE[cls][4 + i] for nm in ('stringy factor, every bundle 1', 'stringy factor, pairs at 1/2') for cls in ('odd', 'even') for i in (0, 1)))
check('at charge 4 the stringy factor moves only the odd class (12 = 48 x 1/4 on the charge 3 object, against 9 with Phi and 24 with the rule)',
      STR[1] * Fr(1, 4) == 12 and out[('stringy factor, every bundle 1', 'even')][0] == out[('Phi, every bundle 1', 'even')][0])

print('\n%d checks, %d failed' % (NCHECK[0], len(FAILS)))
for f in FAILS: print('FAILED: ' + f)
sys.exit(1 if FAILS else 0)
