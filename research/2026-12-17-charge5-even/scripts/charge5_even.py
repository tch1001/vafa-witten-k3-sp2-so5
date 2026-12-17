#!/usr/bin/env python3
"""Scripted count of the even SO(5) flux class at charge 5 on K3 (17 Dec 2026).

Counting rule: the repo rule (work/k3-main.md, section 1) applied to twisted rank-4 symplectic
sheaves, as in research/2026-12-17-odd-flux-rule.  Standard library only, exact arithmetic.
Run:  python3 -I charge5_even.py

Sections
  A  which objects occur at charges 3, 4, 5 (Mukai-vector enumeration); no equality flags at charge 5
  B  the local model at the deepest point, counted by brute force over F_p as a groupoid
     (both forms of the symmetry group O_2):  charge 4 (reproduces 306) and charge 5
  C  the strata of the charge-5 moduli space as polynomials in L; Euler numbers; duality test
  D  weights: Euler obstruction of nodes and Milnor fibres by point count
  E  the number, and the comparison with the duality bridge
"""
import os
import sys
from fractions import Fraction as Fr
from itertools import product

NCHECK = [0]
FAILS = []


def check(label, cond):
    NCHECK[0] += 1
    if not cond:
        FAILS.append(label)
    print('   [%s] %s' % ('ok' if cond else 'FAIL', label))


def head(t):
    print()
    print('=' * 86)
    print(t)
    print('=' * 86)


# ------------------------------------------------------------------ polynomials in L (lists, low degree first)
def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def padd(*ps):
    n = max(len(p) for p in ps)
    return ptrim([sum((p[i] if i < len(p) else 0) for p in ps) for i in range(n)])


def pscale(a, c):
    return ptrim([c * x for x in a])


def psub(a, b):
    return padd(a, pscale(b, -1))


def pmul(*ps):
    r = [1]
    for b in ps:
        out = [0] * (len(r) + len(b) - 1)
        for i, x in enumerate(r):
            for j, y in enumerate(b):
                out[i + j] += x * y
        r = out
    return ptrim(r)


def pev(a, x):
    return sum(Fr(c) * Fr(x) ** i for i, c in enumerate(a))


def psq(a):                       # a(L^2)
    r = [0] * (2 * len(a) - 1)
    for i, c in enumerate(a):
        r[2 * i] = c
    return r


def pstr(a):
    a = ptrim(a)
    out = []
    for i in range(len(a) - 1, -1, -1):
        c = Fr(a[i])
        if c == 0:
            continue
        cs = str(c) if c.denominator == 1 else '(%s)' % c
        out.append(cs if i == 0 else ('%s L^%d' % (cs, i) if i > 1 else '%s L' % cs))
    return ' + '.join(out).replace('+ -', '- ') if out else '0'


def mirror(a, deg):
    a = list(a) + [0] * (deg + 1 - len(a))
    return ptrim(a[::-1])


# =========================================================================================
head('A. Which objects occur (Mukai vectors; even class, xi^2 = 4m)')
# =========================================================================================
# Twisted rank-4 symplectic sheaf F of charge k:  v_k = (4, 2 xi, 2m + 4 - k).
# Rank-2 pieces (Brauer class of order 2, so every subsheaf has even rank):  w_b = (2, xi, b),
# w_b^2 = 4m - 4b, and a stable twisted sheaf needs w^2 >= -2, i.e. b <= m.
# Pairing <(r,c,a),(r',c',a')> = c.c' - r a' - r' a.


def a_of(k, m):
    return 2 * m + 4 - k


def wsq(b, m):
    return 4 * m - 4 * b


def pair(b1, b2, m):
    return 4 * m - 2 * b1 - 2 * b2


for m in range(-3, 4):
    # splittings F = S+ (+) S-, both stable of rank 2
    spl = {k: sorted({tuple(sorted((b, a_of(k, m) - b), reverse=True)) for b in range(m - 6, m + 1)
                      if a_of(k, m) - b <= m}) for k in range(0, 6)}
    ok = (all(spl[k] == [] for k in range(0, 4)) and spl[4] == [(m, m)] and spl[5] == [(m, m - 1)])
    # Lagrangian subsheaf N = w_b with quotient of double dual w_b, colength l':  a_k = 2b - l'
    flags = {k: [b for b in range(m - 6, m + 1) if 2 * b == a_of(k, m)] for k in (3, 4, 5)}
    destab = {k: [(b, 2 * b - a_of(k, m)) for b in range(m - 6, m + 1) if 2 * b > a_of(k, m)] for k in (4, 5)}
    ok = ok and flags[5] == [] and flags[3] == [] and flags[4] == [m]
    ok = ok and destab[4] == [] and destab[5] == [(m, 1)]
    # Gieseker-stable but not slope-stable sheaves of class v_5: sub w_b, quotient w_(a-b), b < a/2
    sig = [b for b in range(m - 6, m + 1) if a_of(5, m) - b <= m and 2 * b < a_of(5, m)]
    ok = ok and sig == [m - 1]
    # double duals: a symplectic bundle of charge k' needs two slope-stable factors b1 + b2 = a_k', b_i <= m
    dd = [kk for kk in range(0, 5) if any(a_of(kk, m) - b <= m for b in range(m - 6, m + 1))]
    ok = ok and dd == [4]
    # numbers used later
    ok = ok and wsq(m, m) == 0 and wsq(m - 1, m) == 4 and pair(m, m - 1, m) == 2
    ok = ok and wsq(m, m) + wsq(m - 1, m) + 2 * pair(m, m - 1, m) == 8 * 5 - 32
    ok = ok and a_of(5, m) % 2 == 1
    if m == 0:
        print('   m = 0:  splittings by charge', {k: spl[k] for k in (3, 4, 5)})
        print('           equality flags      ', flags, '  destabilising Lagrangian (b, l\')', destab)
    assert ok, m
check('charges 0..3: no splitting; charge 4: (8,8) only; charge 5: (8,12) only   [m = -3..3]', True)
check('charge 5: 2b = a_5 has no solution (a_5 odd): no equality flag, nothing strictly semistable', True)
check('charge 5: the only destabilising Lagrangian subsheaf is a c_2 = 8 bundle, with colength 1', True)
check('charge 5: a point defect needs a double dual of charge 4; charges 0..3 carry no bundle', True)
check('v_5 primitive (last entry odd), v_5^2 = 8, v_8^2 = 0, v_12^2 = 4, <v_8, v_12> = 2', True)
# orthogonal (SO4 type) slope-stable bundles A (x) B:  v_A^2 + v_B^2 = 2k - 16, each >= -2
check('no slope-stable orthogonal bundle at charge 5 (2k - 16 = -6 < -4); first possible at charge 6',
      2 * 5 - 16 < -4 and 2 * 6 - 16 >= -4)
# tangent dimensions (hand formulas, arithmetic only)
ext1 = lambda hom_back: 2 + hom_back          # ext^1(Q, N) = <v_8, v_12> + hom(N, Q)
check('tangent space at S+ _|_ S-:  2 + 6 + (2+2)/2 = 10;  at an incident pair:  2 + 6 + (3+3)/2 = 11',
      2 + 6 + (ext1(0) + ext1(0)) // 2 == 10 and 2 + 6 + (ext1(1) + ext1(1)) // 2 == 11)
check('dimensions: symplectic moduli 6k-20 = 10 = v_5^2 + 2', 6 * 5 - 20 == 10 == 8 + 2)


# =========================================================================================
head('B. Local model at the deepest point, brute force over F_p (groupoid count, both forms)')
# =========================================================================================
# P: rank-2 quadratic space (Gram matrix G), symmetry group O(P).
# x = t1 (x) A1 + t2 (x) A2,  A_i self-adjoint traceless on P  (deformations of N (x) P; 2 + 2 dims)
# kappa(x) = c,  [A1, A2] = c z0,  z0 = G^-1 J   (the one obstruction; z0 spans so(P))
# charge 4:  Higgs field z in so(P), potential f = z kappa(x);  flags = isotropic lines of P kept by A1, A2
# charge 5:  one point defect: [y] in P(W (x) P) = P^3 (W = fibre of N at the point), size s in the line O(-2);
#            equation kappa(x) + s m(y) = 0,  m(y) = det(w1, w2) for y = w1 (x) e1 + w2 (x) e2;
#            unstable iff an isotropic line l of P is kept by A1, A2 and y lies in W (x) l.


def mat_mul(a, b, p):
    return ((a[0] * b[0] + a[1] * b[2]) % p, (a[0] * b[1] + a[1] * b[3]) % p,
            (a[2] * b[0] + a[3] * b[2]) % p, (a[2] * b[1] + a[3] * b[3]) % p)


def mat_T(a):
    return (a[0], a[2], a[1], a[3])


def nonsquare(p):
    sq = {(i * i) % p for i in range(p)}
    return next(d for d in range(2, p) if d not in sq)


class Model:
    def __init__(self, p, form):
        self.p = p
        self.form = form
        G = (0, 1, 1, 0) if form == 'hyp' else (1, 0, 0, (-nonsquare(p)) % p)
        self.G = G
        allm = list(product(range(p), repeat=4))
        self.group = [g for g in allm if mat_mul(mat_mul(mat_T(g), G, p), g, p) == G]
        self.SA = [a for a in allm if (a[0] + a[3]) % p == 0 and mat_mul(mat_T(a), G, p) == mat_mul(G, a, p)]
        detG = (G[0] * G[3] - G[1] * G[2]) % p
        inv = pow(detG, p - 2, p)
        Ginv = ((G[3] * inv) % p, (-G[1] * inv) % p, (-G[2] * inv) % p, (G[0] * inv) % p)
        self.z0 = mat_mul(Ginv, (0, 1, p - 1, 0), p)
        self.zi = next(i for i in range(4) if self.z0[i])
        self.zinv = pow(self.z0[self.zi], p - 2, p)
        # isotropic lines of P
        lines = [(1, t) for t in range(p)] + [(0, 1)]
        self.iso = [v for v in lines if (G[0] * v[0] * v[0] + (G[1] + G[2]) * v[0] * v[1] + G[3] * v[1] * v[1]) % p == 0]
        # pairs (A1, A2):  class = (c, mask of kept isotropic lines, type)
        self.Acls = {}
        self.Apairs = []
        for A1 in self.SA:
            for A2 in self.SA:
                c, mask, typ = self.classify_A(A1, A2)
                self.Acls[(c, mask, typ)] = self.Acls.get((c, mask, typ), 0) + 1
        # points [y] of P^3:  class = (m, mask of isotropic lines l with y in W (x) l)
        self.Ycls = {}
        self.Ypts = []
        for y in product(range(p), repeat=4):
            nz = next((i for i in range(4) if y[i]), None)
            if nz is None or y[nz] != 1:
                continue
            self.Ypts.append(y)
            key = self.classify_y(y)
            self.Ycls[key] = self.Ycls.get(key, 0) + 1

    def comm_c(self, A1, A2):
        p = self.p
        ab, ba = mat_mul(A1, A2, p), mat_mul(A2, A1, p)
        cm = tuple((u - v) % p for u, v in zip(ab, ba))
        c = (cm[self.zi] * self.zinv) % p
        assert cm == tuple((c * z) % p for z in self.z0)
        return c

    def keeps(self, A, v):
        p = self.p
        w = ((A[0] * v[0] + A[1] * v[1]) % p, (A[2] * v[0] + A[3] * v[1]) % p)
        return (w[0] * v[1] - w[1] * v[0]) % p == 0

    def classify_A(self, A1, A2):
        c = self.comm_c(A1, A2)
        mask = 0
        for i, v in enumerate(self.iso):
            if self.keeps(A1, v) and self.keeps(A2, v):
                mask |= 1 << i
        zero = not any(A1) and not any(A2)
        if zero:
            typ = 'zero'
        elif c != 0:
            typ = 'noncomm'
        elif mask:
            typ = 'nilp'
        else:
            typ = 'ss'
        return c, mask, typ

    def classify_y(self, y):
        p = self.p
        w1, w2 = y[0:2], y[2:4]
        m = (w1[0] * w2[1] - w1[1] * w2[0]) % p
        mask = 0
        for i, v in enumerate(self.iso):     # y = w (x) v  iff  v2 w1 = v1 w2
            if all((v[1] * w1[j] - v[0] * w2[j]) % p == 0 for j in range(2)):
                mask |= 1 << i
        return m, mask

    # ---- charge 4: masses of Crit(z kappa) and its equality flags
    def charge4(self):
        p, n = self.p, len(self.group)
        out = {}
        for (c, mask, typ), cnt in self.Acls.items():
            if c != 0:
                continue                      # d/dz f = kappa = 0
            nz = p if typ == 'zero' else 1    # z d kappa = 0: z = 0 unless x = 0
            nflag = bin(mask).count('1')
            F0, F1 = out.get(typ, (Fr(0), Fr(0)))
            out[typ] = (F0 + Fr(cnt * nz, n), F1 + Fr(cnt * nz * nflag, n))
        return out

    # ---- charge 5: masses of the stable locus of {kappa(x) + s m(y) = 0}
    def charge5(self):
        p, n = self.p, len(self.group)
        out = {}
        for (c, maskA, typ), cA in self.Acls.items():
            for (m, maskY), cY in self.Ycls.items():
                if maskA & maskY:
                    continue                  # unstable
                for s in range(p):
                    if (c + s * m) % p:
                        continue
                    if s == 0:
                        key = {'zero': 'defect on N(x)P, incident' if m == 0 else 'defect on N(x)P, open',
                               'nilp': 'defect on a non-split extension',
                               'ss': 'defect on a pair N1 _|_ N2'}[typ]
                    else:
                        key = 'bundles'
                    out[key] = out.get(key, Fr(0)) + Fr(cA * cY, n)
        return out

    # ---- charge 5: stabiliser orders, by explicit action (small p)
    def act(self, g, A1, A2, y, s):
        p = self.p
        det = (g[0] * g[3] - g[1] * g[2]) % p
        ginv = tuple((u * det) % p for u in (g[3], -g[1], -g[2], g[0]))    # det = +-1
        B1 = mat_mul(mat_mul(g, A1, p), ginv, p)
        B2 = mat_mul(mat_mul(g, A2, p), ginv, p)
        w1, w2 = y[0:2], y[2:4]
        yy = tuple((g[0] * w1[j] + g[1] * w2[j]) % p for j in range(2)) + \
            tuple((g[2] * w1[j] + g[3] * w2[j]) % p for j in range(2))
        lam = next(u for u in yy if u)
        li = pow(lam, p - 2, p)
        return B1, B2, tuple((u * li) % p for u in yy), (s * lam * lam) % p

    def stabilisers(self):
        p = self.p
        hist = {}
        for A1 in self.SA:
            for A2 in self.SA:
                c, maskA, typ = self.classify_A(A1, A2)
                for y in self.Ypts:
                    m, maskY = self.classify_y(y)
                    if maskA & maskY:
                        continue
                    for s in range(p):
                        if (c + s * m) % p:
                            continue
                        st = sum(1 for g in self.group if self.act(g, A1, A2, y, s) == (A1, A2, y, s))
                        if s == 0:
                            key = {'zero': 'defect on N(x)P, incident' if m == 0 else 'defect on N(x)P, open',
                                   'nilp': 'defect on a non-split extension',
                                   'ss': 'defect on a pair N1 _|_ N2'}[typ]
                        else:
                            key = 'bundles'
                        hist.setdefault(key, {})
                        hist[key][st] = hist[key].get(st, 0) + 1
        return hist


PRIMES = [3, 5, 7, 11, 13]
models = {(p, f): Model(p, f) for p in PRIMES for f in ('hyp', 'aniso')}
for p in PRIMES:
    assert len(models[(p, 'hyp')].group) == 2 * (p - 1) and len(models[(p, 'aniso')].group) == 2 * (p + 1)
    assert len(models[(p, 'hyp')].iso) == 2 and len(models[(p, 'aniso')].iso) == 0
    assert all(len(models[(p, f)].SA) == p * p and len(models[(p, f)].Ypts) == p**3 + p**2 + p + 1 for f in ('hyp', 'aniso'))
check('O(P) has 2(p-1) and 2(p+1) points; 2 and 0 isotropic lines; p^2 self-adjoint traceless maps  [p = 3..13]', True)

print()
print('B1. Charge 4 (method check): masses per point of M, both forms added')
ok4 = True
for p in PRIMES:
    tot = {}
    for f in ('hyp', 'aniso'):
        for typ, (F0, F1) in models[(p, f)].charge4().items():
            a, b = tot.get(typ, (Fr(0), Fr(0)))
            tot[typ] = (a + F0, b + F1)
    q = Fr(p)
    exp = {'ss': (q * q - 1, Fr(0)), 'nilp': (q + 1, q + 1), 'zero': (q * q / (q * q - 1), q / (q - 1))}
    ok4 = ok4 and tot == exp
    # diagonal contribution F0 - F1/2 of the non-split and split strata
    diag = sum(tot[t][0] - tot[t][1] / 2 for t in ('nilp', 'zero'))
    ok4 = ok4 and diag == (q + 1) / 2 + q / (2 * (q + 1))
    print('   p=%2d  pairs %s (no flag)   non-split %s, flags %s   split %s, flags %s   diagonal F0-F1/2 = %s'
          % (p, tot['ss'][0], tot['nilp'][0], tot['nilp'][1], tot['zero'][0], tot['zero'][1], diag))
check('pairs q^2-1 with no flag; non-split q+1 with one flag each; split q^2/(q^2-1) with flags q/(q-1)', ok4)
check('diagonal F0 - F1/2 = (q+1)/2 + q/(2(q+1)) at every prime;  value at q = 1:  1 + 1/4 = 5/4', ok4)
PER_POINT_4 = Fr(1) + Fr(1, 4)

print()
print('B2. Charge 5: masses of the stable locus by stratum, both forms added')
EXP5 = {'defect on N(x)P, incident': [1, 1],
        'defect on N(x)P, open': [0, 0, 1],
        'defect on a non-split extension': pmul([1, 1], [0, 0, 1, 1]),
        'defect on a pair N1 _|_ N2': pmul([-1, 0, 1], [1, 1, 1, 1]),
        'bundles': [0, 0, -2, 0, 1, 0, 1]}
CHART = padd(*EXP5.values())                 # L^6 + L^5 + 3 L^4 + 2 L^3
# The chart is contracted by x -> c x, s -> c^2 s onto its compact core, the fibre over the origin of the
# affine quotient: the defects on N (x) P (a plane P^2) and the defects on non-split extensions.
CORE = padd(EXP5['defect on N(x)P, incident'], EXP5['defect on N(x)P, open'], EXP5['defect on a non-split extension'])
SMOOTH_CHART = mirror(CORE, 6)               # what Poincare duality gives if the chart is rationally smooth
ok5 = True
tot_ok = True
smooth_ok = True
for p in PRIMES:
    tot = {}
    for f in ('hyp', 'aniso'):
        for k, v in models[(p, f)].charge5().items():
            tot[k] = tot.get(k, Fr(0)) + v
    ok5 = ok5 and all(tot[k] == pev(EXP5[k], p) for k in EXP5) and set(tot) == set(EXP5)
    T = sum(tot.values())
    tot_ok = tot_ok and T == pev(CHART, p)
    smooth_ok = smooth_ok and T == pev(SMOOTH_CHART, p)
    print('   p=%2d  total %s   ' % (p, T) + '  '.join('%s' % tot[k] for k in EXP5))
for k in EXP5:
    print('      %-34s %s   (value at L = 1: %s)' % (k, pstr(EXP5[k]), pev(EXP5[k], 1)))
print('      chart total  %s    compact core  %s' % (pstr(CHART), pstr(CORE)))
check('each stratum of the chart has the stated class at p = 3, 5, 7, 11, 13 (classes fitted at 3..7, then 11, 13)', ok5)
check('chart total = L^6 + L^5 + 3L^4 + 2L^3, Euler number 7 = Euler number of the core',
      tot_ok and CHART == [0, 0, 0, 2, 3, 1, 1] and pev(CHART, 1) == 7 == pev(CORE, 1))
check('chart total is NOT the dual of its core, L^6 + L^5 + 2L^4 + 2L^3 + L^2: the chart is not rationally smooth',
      not smooth_ok and SMOOTH_CHART == [0, 0, 1, 2, 2, 1, 1])
check('chart total - dual of core = (L+1) L^2 (L-1): the footprint of nodes of dimension 5 along the incident line',
      psub(CHART, SMOOTH_CHART) == pmul([1, 1], [0, 0, -1, 1]))
check('fibres agree with section C: P^2 = (L+1) + L^2;  P(T) x (P^3 - P^1);  (Sym^2 T - 0) x P^3', ok5)

print()
print('B3. Charge 5: stabiliser orders, explicit group action (p = 3, 5)')
stab_ok = True
for p in (3, 5):
    for f in ('hyp', 'aniso'):
        h = models[(p, f)].stabilisers()
        print('   p=%d %-5s ' % (p, f) + '; '.join('%s: %s' % (k, dict(sorted(v.items()))) for k, v in sorted(h.items())))
        for k, v in h.items():
            allowed = {'defect on N(x)P, incident': {4}, 'defect on N(x)P, open': {2},
                       'defect on a non-split extension': {2}, 'defect on a pair N1 _|_ N2': {2, 4},
                       'bundles': {2, 4}}[k]
            stab_ok = stab_ok and set(v) <= allowed
check('every stable point has a finite stabiliser of order 2 or 4 (4 = mu_2 x mu_2 at split sheaves)', stab_ok)
split_ok = True
for p in (3, 5):
    mb = sum(Fr(models[(p, f)].stabilisers().get('bundles', {}).get(4, 0), len(models[(p, f)].group)) for f in ('hyp', 'aniso'))
    md = sum(Fr(models[(p, f)].stabilisers().get('defect on a pair N1 _|_ N2', {}).get(4, 0), len(models[(p, f)].group)) for f in ('hyp', 'aniso'))
    split_ok = split_ok and mb == p * p * (p * p - 1) and md == (p * p - 1) * (p + 1)
check('split bundles S+ _|_ S- in the chart: L^2 (L^2 - 1), codimension 2;  split defect sheaves: (L^2 - 1)(L + 1)', split_ok)

print()
print('B4. Singular points of the chart {kappa(x) + s m(y) = 0} (hyperbolic coordinates)')


def rank_mod(M, p):
    M = [list(r) for r in M]
    r = 0
    for c in range(len(M[0]) if M else 0):
        k = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                fct = M[i][c]
                M[i] = [(a - fct * b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r


# coordinates: x = (a1, a2, b1, b2) with kappa = a1 b2 - a2 b1; chart y = (1, u1, u2, u3), m = u3 - u1 u2; g = kappa + s m
def grad_g(pt, p):
    a1, a2, b1, b2, s, u1, u2, u3 = pt
    return [b2 % p, (-b1) % p, (-a2) % p, a1 % p, (u3 - u1 * u2) % p, (-s * u2) % p, (-s * u1) % p, s % p]


def hess_g(pt, p):
    a1, a2, b1, b2, s, u1, u2, u3 = pt
    H = [[0] * 8 for _ in range(8)]
    H[0][3] = H[3][0] = 1
    H[1][2] = H[2][1] = p - 1
    H[4][5] = H[5][4] = (-u2) % p
    H[4][6] = H[6][4] = (-u1) % p
    H[4][7] = H[7][4] = 1
    H[5][6] = H[6][5] = (-s) % p
    return H


sing_ok = True
nsing = {}
for p in (3, 5):
    cnt = 0
    for pt in product(range(p), repeat=8):
        a1, a2, b1, b2, s, u1, u2, u3 = pt
        g = (a1 * b2 - a2 * b1 + s * (u3 - u1 * u2)) % p
        if g:
            continue
        if any(grad_g(pt, p)):
            continue
        cnt += 1
        sing_ok = sing_ok and (a1, a2, b1, b2, s) == (0, 0, 0, 0, 0) and (u3 - u1 * u2) % p == 0
        sing_ok = sing_ok and rank_mod(hess_g(pt, p), p) == 6
    nsing[p] = cnt
    sing_ok = sing_ok and cnt == p * p
check('singular points = {x = 0, s = 0, m(y) = 0} only (p^2 in the chart), Hessian rank 6 of 8 at each: '
      'a node of dimension 5 times a smooth factor', sing_ok)


# =========================================================================================
head('C. Strata of the moduli space as polynomials in L (virtual Poincare polynomials)')
# =========================================================================================
def hilb_K3(nmax):
    """Goettsche: sum_n [S^[n]] t^n = prod_m 1 / ((1 - L^(m-1) t^m)(1 - L^m t^m)^22 (1 - L^(m+1) t^m))."""
    ser = [[0] for _ in range(nmax + 1)]
    ser[0] = [1]

    def mulinv(ser, m, e):
        out = [list(x) for x in ser]
        for n in range(m, nmax + 1):
            out[n] = padd(out[n], [0] * e + out[n - m])
        return out
    for m in range(1, nmax + 1):
        ser = mulinv(ser, m, m - 1)
        for _ in range(22):
            ser = mulinv(ser, m, m)
        ser = mulinv(ser, m, m + 1)
    return [ptrim(x) for x in ser]


H = hilb_K3(5)
check('Euler numbers of K3^[n], n = 0..5: 1, 24, 324, 3200, 25650, 176256',
      [pev(h, 1) for h in H] == [1, 24, 324, 3200, 25650, 176256])
check('each [K3^[n]] is palindromic of degree 2n', all(mirror(H[n], 2 * n) == H[n] for n in range(6)))

K = H[1]                                   # K3 surface S, and the K3-type surface M = M_8
Lp = [0, 1]
P1, P2, P3 = [1, 1], [1, 1, 1], [1, 1, 1, 1]
K2 = pmul(K, K)
SYM2 = pscale(padd(K2, psq(K)), Fr(1, 2))  # Sym^2 M
ALT2 = pscale(psub(K2, psq(K)), Fr(1, 2))  # anti-invariant part of M x M
PAIRS = psub(SYM2, K)                      # unordered pairs of distinct points
M12 = H[3]                                 # M_12, of K3^[3] type
M12_NLF = pmul(P1, K2)                     # not locally free: kernel of N -> k_p, N in M_8: P^1 bundle over M x S
M12_LF = psub(M12, M12_NLF)
INC = pmul(P1, K2)                         # incident pairs (Q, N), N** = Q
MV = H[5]                                  # M_v, of K3^[5] type
check('e: pairs 276, Sym^2 300, M_12 locally free 2048, not locally free 1152, incidence 1152',
      [pev(x, 1) for x in (PAIRS, SYM2, M12_LF, M12_NLF, INC)] == [276, 300, 2048, 1152, 1152])

print()
print('C1. Charge 4 with the same bookkeeping')
A4 = pev(PAIRS, 1) + pev(K, 1) * PER_POINT_4
print('   pairs %s + %s points of M x (1/2 * 2 + 1/4) = %s' % (pev(PAIRS, 1), pev(K, 1), A4))
check('charge 4, even class: 276 + 24 + 6 = 306', A4 == 306 and pev(K, 1) * Fr(1, 2) * 2 == 24 and pev(K, 1) * Fr(1, 4) == 6)

print()
print('C2. Charge 5: the Gieseker space M_v and its slope-stable part U')
# Sigma = M_v - U: non-split extensions 0 -> N -> F -> Q -> 0, N in M_12, Q in M_8
SIG = {
    'N locally free: P(Ext^1(Q,N)) = P^1 over M_8 x M_12^lf': pmul(P1, K, M12_LF),
    'N** = N1 != Q: kernel of N1+Q -> k_p, unordered {N1,Q}, P^1 x P^1': pmul(K, padd(pmul(PAIRS, P2), pmul(ALT2, Lp))),
    'N** = Q, double dual a non-split extension: P(T_M) x S x P^1 x A^1': pmul(K2, P1, P1, Lp),
    'N** = Q, double dual Q (x) C^2: one sheaf for each (Q, p)': K2,
}
for k, v in SIG.items():
    print('   %-72s e = %s' % (k, pev(v, 1)))
SIGMA = padd(*SIG.values())
U = psub(MV, SIGMA)
check('e(Sigma) = 98304 + 26496 + 2304 + 576 = 127680,  e(U) = 176256 - 127680 = 48576',
      [pev(v, 1) for v in SIG.values()] == [98304, 26496, 2304, 576] and pev(SIGMA, 1) == 127680 and pev(U, 1) == 48576)
print('   [U] = %s' % pstr(U))

print()
print('C3. Charge 5: strata of the space of stable symplectic sheaves')
STRATA = [
    ('slope-stable bundles U', U, 2, 'bundle'),
    ('S+ _|_ S-, both locally free: M_8 x M_12^lf', pmul(K, M12_LF), 4, 'bundle'),
    ('defect on a pair N1 _|_ N2: P^3/(Z/2) over pairs x S', pmul(P3, PAIRS, K), None, 'defect'),
    ('defect on a non-split extension: P(T_M) x S x (P^3 - P^1)', pmul(K, P1, K, [0, 0, 1, 1]), 2, 'defect'),
    ('defect on N (x) C^2, open part: M x S x (P^2 - conic)', pmul(K2, [0, 0, 1]), 2, 'defect'),
    ('defect on N (x) C^2, incident part N _|_ N\' : M x S x P^1', INC, 4, 'defect'),
]
SUB_FIXED = pmul(P1, K, psub(K2, K))              # N1' _|_ N2 inside the third stratum
SUB_GEN = psub(STRATA[2][1], SUB_FIXED)
for name, cls, st, kind in STRATA:
    print('   %-62s e = %6s' % (name, pev(cls, 1)))
print('   %-62s e = %6s' % ('   of which split, one piece not locally free (mu_2 x mu_2)', pev(SUB_FIXED, 1)))
print('   %-62s e = %6s' % ('   of which generic one-point defects, class (L+1)^2 (L-1) x base', pev(SUB_GEN, 1)))
check('Euler numbers 48576, 49152, 26496 (= 26496 + 0), 2304, 576, 1152',
      [pev(s[1], 1) for s in STRATA] == [48576, 49152, 26496, 2304, 576, 1152]
      and pev(SUB_FIXED, 1) == 26496 and pev(SUB_GEN, 1) == 0)
check('the chart of section B has the same fibres: L+1, L^2, (L+1)(L^3+L^2), P^3 over pairs near the diagonal',
      EXP5['defect on N(x)P, incident'] == P1 and EXP5['defect on N(x)P, open'] == [0, 0, 1]
      and EXP5['defect on a non-split extension'] == pmul(P1, [0, 0, 1, 1]))
MSP = padd(*[s[1] for s in STRATA])
E_COARSE = pev(MSP, 1)
print('   [M_sp] = %s' % pstr(MSP))
check('number of objects (Euler number of the coarse space) = 128256', E_COARSE == 128256)
check('[M_sp] has degree 10, leading coefficient 1, all coefficients non-negative integers',
      len(MSP) == 11 and MSP[10] == 1 and all(Fr(c).denominator == 1 and c >= 0 for c in MSP))

print()
print('C4. Duality test')
DEF = psub(MSP, mirror(MSP, 10))
NODE_DEF = pmul(INC, [0, 0, -1, 1])               # [I] L^2 (L - 1)
print('   [M_sp] - mirror image        = %s' % pstr(DEF))
print('   [incidence] * L^2 (L - 1)    = %s' % pstr(NODE_DEF))
check('[M_v] passes Poincare duality (smooth, compact)', psub(MV, mirror(MV, 10)) == [0])
check('[M_sp] fails Poincare duality', DEF != [0])
check('the failure is exactly [incidence] L^2 (L-1): nodes of dimension 5 along the 1152 locus, nothing else',
      DEF == NODE_DEF)
# blow up the node locus: exceptional fibre a smooth quadric of dimension 4
QUAD4 = [1, 1, 2, 1, 1]
BLOW = padd(MSP, pmul(INC, psub(QUAD4, [1])))
check('after blowing up the node locus the class is palindromic (e = %s)' % pev(BLOW, 1), mirror(BLOW, 10) == BLOW)
# the test has teeth: plausible mistakes break it
variants = {
    'Sigma counted as the full incidence space (154752)': psub(MSP, psub(padd(pmul(P1, K, psub(M12, INC)), pmul(P2, INC)), SIGMA)),
    'defects on non-split extensions left out': psub(MSP, STRATA[3][1]),
    'open part of the defects on N (x) C^2 left out': psub(MSP, STRATA[4][1]),
    'incident part left out': psub(MSP, STRATA[5][1]),
    'generic one-point defects left out': psub(MSP, SUB_GEN),
    'ordered pairs instead of unordered': padd(MSP, STRATA[2][1]),
    'S+ _|_ S- counted with all of M_12': padd(MSP, pmul(K, M12_NLF)),
}
for name, cls in variants.items():
    d = psub(cls, mirror(cls, 10))
    good = d in ([0], NODE_DEF)
    print('   variant: %-55s e = %7s   duality pattern %s' % (name, pev(cls, 1), 'kept' if good else 'broken'))
blind = [n for n, c in variants.items() if psub(c, mirror(c, 10)) in ([0], NODE_DEF)]
check('six of seven plausible bookkeeping mistakes break the duality pattern', len(variants) == 7 and len(blind) == 1)
check('the test is blind to one stratum, the defects on non-split extensions: its class L^2 (L+1)^2 [M][S] is '
      'itself palindromic; that stratum rests on the chart count of section B',
      blind == ['defects on non-split extensions left out'] and mirror(STRATA[3][1], 10) == STRATA[3][1])


# =========================================================================================
head('D. Weights')
# =========================================================================================
# Euler obstruction of the cone {Q_n = 0} (n variables) = Euler number of its complex link {Q_n = 0, l = 1},
# l a generic (non-isotropic) linear form.  Counted over F_p with split forms; value at q = 1.
def count_link(n, p):
    # Q_n = x1 x2 + x3 x4 + ... (pairs), last variable squared with sign -1 if n odd;  l = x1 - x2
    tot = 0
    for x in product(range(p), repeat=n):
        if (x[0] - x[1]) % p != 1:
            continue
        v = 0
        for i in range(0, n - 1, 2):
            v += x[i] * x[i + 1]
        if n % 2:
            v -= x[n - 1] * x[n - 1]
        if v % p == 0:
            tot += 1
    return tot


LINK = {2: [2], 3: [-1, 1], 4: [0, 1, 1], 5: [0, -1, 0, 1], 6: [0, 0, 1, 0, 1]}
link_ok = all(count_link(n, p) == pev(LINK[n], p) for n in LINK for p in (3, 5, 7) if not (n == 6 and p == 7))
for n in LINK:
    print('   cone of %d variables (dimension %d): complex link %-14s Euler obstruction %s' % (n, n - 1, pstr(LINK[n]), pev(LINK[n], 1)))
check('complex links counted at p = 3, 5 (7): Euler obstruction 2, 0, 2, 0, 2 for n = 2..6', link_ok
      and [pev(LINK[n], 1) for n in (2, 3, 4, 5, 6)] == [2, 0, 2, 0, 2])
check('n = 2 is the normal crossing {xy = 0}: weight 2, the repo value at odd charge 4', pev(LINK[2], 1) == 2)


def count_milnor(n, p):          # {z Q_n(x) = 1}
    tot = 0
    for x in product(range(p), repeat=n):
        v = sum(x[i] * x[i + 1] for i in range(0, n, 2)) % p
        if v:
            tot += 1             # one z
    return tot


mil_ok = all(count_milnor(4, p) == p**4 - p**3 - p**2 + p for p in (3, 5, 7)) and \
    all(count_milnor(6, p) == (p - 1) * (p**5 - p**2) for p in (3, 5))
check('Milnor fibre {z kappa = 1} at charge 4: q^4 - q^3 - q^2 + q, Euler number 0 (weight +1, as in the 306 check)', mil_ok)
check('Milnor fibre {z Q_6 = 1}: (q-1)(q^5 - q^2), Euler number 0: weight +1 if the node is read as a critical locus', mil_ok)
W_NODE_RULE = pev(LINK[6], 1)    # intrinsic Behrend function of the node: (-1)^10 * Euler obstruction
W_NODE_CRIT = 1


# =========================================================================================
head('E. The number, and the duality bridge')
# =========================================================================================
e = [pev(s[1], 1) for s in STRATA]
N_RULE = sum(e[:5]) + W_NODE_RULE * e[5]
N_ONCE = sum(e)
N_BUNDLES = e[0] + e[1]
N_ORBI = e[0] + Fr(1, 2) * (e[1] + pev(SUB_FIXED, 1) + e[5]) + pev(SUB_GEN, 1) + e[3] + e[4]
print('   a_even(5), rule weights (node counted twice)      = %s' % N_RULE)
print('   a_even(5), node counted once (= number of objects) = %s' % N_ONCE)
print('   for comparison: bundles only %s;  mu_2 x mu_2 points at 1/2: %s;  slope-stable bundles only %s;  M_v %s'
      % (N_BUNDLES, N_ORBI, e[0], pev(MV, 1)))
check('a_even(5) = 48576 + 49152 + 26496 + 2304 + 576 + 2*1152 = 129408  (128256 with the node counted once)',
      N_RULE == 129408 and N_ONCE == 128256)
check('hand count of the shift-fit note: 124224 + three unweighted strata; now weights 1, 1, 2',
      e[0] + e[1] + e[2] == 124224 and N_RULE == 124224 + 2304 + 576 + 2 * 1152)

# bridge at shift 11/2, formula of the shift-fit note
X0, X2, X3, KAPPA, E4 = Fr(5, 32), Fr(15, 2), Fr(2400), Fr(1, 4), Fr(306)
B112 = 2 * X3 + 12 * E4 + 72 * X2 + 3536 * X0 - 2048 * KAPPA
check('bridge at shift 11/2 with X3 = 2400, even(4) = 306: 18105/2', B112 == Fr(18105, 2))
for N in (N_RULE, N_ONCE, N_BUNDLES, e[0]):
    need = (N - (B112 - 2 * X3)) / 2
    print('   shift 11/2: even(5) = %-7s needs X3 = %s (%.2f);  ratio to 18105/2: %.2f' % (N, need, float(need), float(N / B112)))
check('18105/2 is below even the Euler number 48576 of the slope-stable bundles alone', B112 < e[0])
check('shift 11/2 would need X3 = 250311/4 (rule) or 248007/4 (node once), about 62 thousand, not 2400',
      (N_RULE - (B112 - 2 * X3)) / 2 == Fr(250311, 4) and (N_ONCE - (B112 - 2 * X3)) / 2 == Fr(248007, 4))
check('integrality: at shift 11/2 an integer even(5) forces X3 = 1/4 mod 1/2, which 2400 is not',
      ((2 * X3 + 3536 * X0) % 1 != 0) and ((2 * Fr(119, 4) + 3536 * X0) % 1 == 0))

# every shift, with the exact solver of the shift-fit note (read only)
here = os.path.dirname(os.path.abspath(__file__))
sf = os.path.normpath(os.path.join(here, '..', '..', '2026-12-17-shift-fit', 'scripts'))
if os.path.exists(os.path.join(sf, 'bridge.py')):
    sys.path.insert(0, sf)
    from bridge import Model as BModel, Fit
    BASE = {'e0': 0, 'e1': 0, 'e2': 0, 'e3': 0, 'o0': 0, 'o1': 0, 'o2': 0, 'o3': Fr(1, 4),
            'X0': Fr(5, 32), 'X1': 0, 'X2': Fr(15, 2)}
    print()
    print('   what the bridge says about even(5) at each shift (zero-flux and charge-3 data as in the repo):')
    pred = {}
    for sh in ['9/2', '19/4', '5', '21/4', '11/2', '23/4', '6', '25/4']:
        mdl = BModel(Fr(sh))
        rows = []
        for desc, data in (('no charge-4 input', dict(BASE)), ('even(4)=306', {**BASE, 'e4': 306}),
                           ('X3=2400', {**BASE, 'X3': 2400}), ('X3=2400, even(4)=306', {**BASE, 'X3': 2400, 'e4': 306})):
            f = Fit(mdl, list(data))
            if not f.consistent(data):
                rows.append('%s: inconsistent already' % desc)
                continue
            v = f.value('e5', data)
            pred[(sh, desc)] = v
            rows.append('%s: %s' % (desc, 'free' if v is None else ('%s' % v if v.denominator == 1 else '%s (%.1f)' % (v, float(v)))))
        print('     s=%-5s %s' % (sh, ' | '.join(rows)))
    check('shift 9/2 predicts 162915/2, shift 11/2 predicts 18105/2 (solver agrees with the formula)',
          pred[('9/2', 'no charge-4 input')] == Fr(162915, 2) and pred[('11/2', 'X3=2400, even(4)=306')] == Fr(18105, 2))
    fixed = [v for v in pred.values() if v is not None]
    check('no shift below 6 predicts 129408 or 128256; the largest prediction is %s' % max(fixed),
          all(v not in (N_RULE, N_ONCE) for v in fixed) and max(fixed) < N_BUNDLES)
    check('from shift 6 up even(5) is free: the count is an input there and tests nothing',
          pred.get(('6', 'X3=2400, even(4)=306'), 0) is None and pred.get(('25/4', 'X3=2400, even(4)=306'), 0) is None)
    for N in (N_RULE, N_ONCE):
        data = {**BASE, 'X3': 2400, 'e4': 306, 'o4': 324, 'e5': N}
        f = Fit(BModel(Fr(6)), list(data))
        print('     s=6 with even(5)=%s (and odd(4)=324): %s, %d free, odd(5) = %s, X4 = %s'
              % (N, 'fits' if f.consistent(data) else 'inconsistent', f.free, f.value('o5', data), f.value('X4', data)))
else:
    print('   (bridge.py of the shift-fit note not found; per-shift table skipped)')

print()
print('=' * 86)
print('%d checks, %d failed' % (NCHECK[0], len(FAILS)))
for f in FAILS:
    print('   FAILED: ' + f)
print('a_even(5) = %s under the rule (node counted twice), %s with the node counted once' % (N_RULE, N_ONCE))
sys.exit(1 if FAILS else 0)
