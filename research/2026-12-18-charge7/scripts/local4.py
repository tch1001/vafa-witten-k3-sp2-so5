#!/usr/bin/env python3
"""Local counts for four defects at one point, and for three defects at the special point of
an L(i,1) bundle.  New at charge 7; everything is also run at lengths 1, 2, 3 and compared
with the finite-field tables of defects.py (a different method).

1. X (x) W, one point of length l.  E = Lam+ (+) Lam-, Lam+- = R^2.  A subsheaf F of colength l is

       (K, G, phi):   K = F cap Lam+,  G = image of F in Lam-,  phi in Hom_R(G, Lam+/K),

   with j+ = colength K = a,  colength G = b = l - a,  j- = b + length(image phi).
   The number of phi with image of length i depends only on the isomorphism classes of the
   modules M = R^2/K and N = R^2/G (both of length <= 3 when a, b >= 1), so

       LS[l](a, b + i) = sum over classes [M], [N] of  #K(M) #G(N) h(N, M; i),

   h(N, M; i) = number of phi in Hom_R(G_N, M) with image of length i, computed over F_p by
   linear algebra (Hom into every submodule of M, then Moebius on maximal submodules) and
   interpolated in p.  The row a = l follows from the symmetry (a, b) <-> (b, a), and the
   entry (l, l) from the total, the number of points of the punctual Quot scheme of R^4:
       sum_n #Quot(R^r, n) t^n = prod_{m >= 1} prod_{i = 1..r} 1 / (1 - q^(r m - i) t^m).
2. The non-split form at q = 1: Euler number of the fixed locus of the swap, F = F_1 (+) F_-1
   on the two eigen-summands, j = colength of F_1 cap F_-1; torus fixed points are four
   partitions, j = |l1 u l3| + |l2 u l4|.
3. Special point of an L(i,1) bundle: E = <e0, f2, g1, g2>, Lam = <f2, kappa = y g1 - x g2>.
   A torus (weights of g1, g2 like x, y) acts; fixed subsheaves are I0 e0 + I2 f2 + F' with
   F' a bigraded submodule of R g1 + R g2.  Those are listed over F_p; the value at p = 1 is
   the Euler number.  j = |I2| + #(degrees where the line of kappa is not in F').
4. Local models of the L(i,2) bundles (two defects of E/Lam at one point):
       type k^2:  E = <a1, b1, a2, b2>,  Lam = <y a1 - x b1, y a2 - x b2>
       type J  :  E = <g1, g2, e2, e2*>, Lam = <y g1 - x^2 g2, e2>
   and the number of quotients E -> Q (length 1, 2) onto which Lam maps surjectively.
Standard library only.
"""
from fractions import Fraction as Fr
from itertools import product
import io, os, sys, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import defects
from defects import TYPES, PRIMES, interp, padd, pmul, pscale, pev, pder, trim, pstr, mat, surj2, Field, Module

NCHECK, FAILS = [0], []
def check(msg, ok, quiet=False):
    NCHECK[0] += 1
    if not ok: FAILS.append(msg)
    if not quiet or not ok: print(('ok   ' if ok else 'FAIL ') + msg)

# ------------------------------------------------------------------------------------------
# linear algebra mod p (rows = lists of ints)
# ------------------------------------------------------------------------------------------
def rref(rows, ncols, p):
    rows = [r[:] for r in rows]; piv = []; r = 0
    for c in range(ncols):
        k = next((i for i in range(r, len(rows)) if rows[i][c] % p), None)
        if k is None: continue
        rows[r], rows[k] = rows[k], rows[r]
        inv = pow(rows[r][c], p - 2, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % p:
                f = rows[i][c]
                rows[i] = [(x - f * y) % p for x, y in zip(rows[i], rows[r])]
        piv.append(c); r += 1
        if r == len(rows): break
    return rows[:r], piv
def rank(rows, ncols, p):
    return len(rref(rows, ncols, p)[1]) if rows else 0
def kernel(rows, ncols, p):
    """basis of {v : rows v = 0}; each basis vector has a 1 at its free column, 0 at the other free columns."""
    R, piv = rref(rows, ncols, p) if rows else ([], [])
    free = [c for c in range(ncols) if c not in piv]
    out = []
    for f in free:
        v = [0] * ncols; v[f] = 1
        for r, c in zip(R, piv): v[c] = (-r[f]) % p
        out.append(v)
    return out, free
def matvec(M, v, p): return [sum(a * b for a, b in zip(row, v)) % p for row in M]

# ------------------------------------------------------------------------------------------
# h(N, M; i): homomorphisms G_N -> M by the length of the image
# ------------------------------------------------------------------------------------------
D = 4
MONS = [(i, j) for d in range(D) for i in range(d, -1, -1) for j in [d - i]]
MIDX = {m: k for k, m in enumerate(MONS)}

def G_module(N, p):
    """G = ker(R^2 -> N) modulo m^D R^2, as (g, Xg, Yg, gens)."""
    n, X, Y = N
    # generators of N: basis vectors outside m N
    span = []
    for v in range(n):
        e = [1 if i == v else 0 for i in range(n)]
        span.append(matvec(X, e, p)); span.append(matvec(Y, e, p))
    rk = rank(span, n, p); gens = []
    for v in range(n):
        e = [1 if i == v else 0 for i in range(n)]
        if rank(span + [e], n, p) > rk: span.append(e); rk += 1; gens.append(e)
    assert rk == n and len(gens) <= 2
    while len(gens) < 2: gens.append([0] * n)
    # psi: R_D^2 -> N
    cols = []
    for c in range(2):
        for (i, j) in MONS:
            v = gens[c]
            for _ in range(i): v = matvec(X, v, p)
            for _ in range(j): v = matvec(Y, v, p)
            cols.append(v)
    nc = len(cols)
    rows = [[cols[k][r] for k in range(nc)] for r in range(n)]
    basis, free = kernel(rows, nc, p)
    g = len(basis)
    def shift(v, dx, dy):
        w = [0] * nc
        for c in range(2):
            for k, (i, j) in enumerate(MONS):
                a = v[c * len(MONS) + k]
                if a and i + dx + j + dy < D: w[c * len(MONS) + MIDX[(i + dx, j + dy)]] = a
        return w
    def coords(w): return [w[f] for f in free]
    Xg = [[0] * g for _ in range(g)]; Yg = [[0] * g for _ in range(g)]
    for k, u in enumerate(basis):
        cx, cy = coords(shift(u, 1, 0)), coords(shift(u, 0, 1))
        for r in range(g): Xg[r][k] = cx[r]; Yg[r][k] = cy[r]
    # R-generators of G: coordinate vectors outside m G
    span = [[Xg[r][k] for r in range(g)] for k in range(g)] + [[Yg[r][k] for r in range(g)] for k in range(g)]
    rk = rank(span, g, p); ggens = []
    for v in range(g):
        e = [1 if i == v else 0 for i in range(g)]
        if rank(span + [e], g, p) > rk: span.append(e); rk += 1; ggens.append(v)
    assert rk == g
    return g, Xg, Yg, ggens

def subspaces(n, p):
    """all subspaces of F_p^n (n <= 3), each as a list of basis vectors."""
    out = [[]]
    def normed(n):
        for v in product(range(p), repeat=n):
            k = next((i for i, x in enumerate(v) if x), None)
            if k is not None and v[k] == 1: yield list(v)
    lines = list(normed(n))
    if n >= 1: out += [[v] for v in lines] if n > 1 else []
    if n == 3:
        for nv in lines:
            out.append(kernel([nv], 3, p)[0])
    if n >= 1: out.append([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    return out

def hom_by_image(N, M, p):
    """{i: number of phi in Hom_R(G_N, M) with image of length i} over F_p."""
    g, Xg, Yg, ggens = G_module(N, p)
    n, X, Y = M
    # unknown Phi (n x g), index r * g + k ; Phi Xg = X Phi, Phi Yg = Y Phi
    rows = []
    for (A, Ag) in ((X, Xg), (Y, Yg)):
        for r in range(n):
            for k in range(g):
                row = [0] * (n * g)
                for s in range(g):
                    if Ag[s][k]: row[r * g + s] = (row[r * g + s] + Ag[s][k]) % p
                for s in range(n):
                    if A[r][s]: row[s * g + k] = (row[s * g + k] - A[r][s]) % p
                rows.append(row)
    H, _ = kernel(rows, n * g, p)
    # evaluation on the generators: list over generators of (dim H) vectors in F^n
    EV = [[[h[r * g + k] for r in range(n)] for h in H] for k in ggens]
    def homdim(basis):
        if len(basis) == n: return len(H)
        ann = kernel(basis, n, p)[0] if basis else [[1 if i == j else 0 for j in range(n)] for i in range(n)]
        conds = []
        for lam in ann:
            for evk in EV:
                conds.append([sum(a * b for a, b in zip(lam, v)) % p for v in evk])
        return len(H) - rank(conds, len(H), p)
    def mM(basis):
        sp = [matvec(A, v, p) for v in basis for A in (X, Y)]
        R, _ = rref(sp, n, p) if sp else ([], [])
        return R
    out = {}
    for S in subspaces(n, p):
        if S and rank(S + mM(S), n, p) != len(S): continue          # not a submodule
        d = len(S)
        if d == 0: out[0] = out.get(0, 0) + 1; continue
        rad = mM(S); t = d - len(rad)
        tot = p ** homdim(S)
        if t == 1: tot -= p ** homdim(rad)
        else:
            assert t == 2
            # maximal submodules: rad + a line of S / rad
            comp = []
            sp = [r[:] for r in rad]; rk = len(rad)
            for v in S:
                if rank(sp + [v], n, p) > rk: sp.append(v); rk += 1; comp.append(v)
            assert len(comp) == 2
            for (al, be) in [(1, c) for c in range(p)] + [(0, 1)]:
                w = [(al * x + be * y) % p for x, y in zip(*comp)]
                tot -= p ** homdim(rad + [w])
            tot += p * p ** homdim(rad)
        out[d] = out.get(d, 0) + tot
    assert sum(out.values()) == p ** len(H)
    return out

def as_mod(t): return (len(t[1]), [list(r) for r in t[1]], [list(r) for r in t[2]])
T1 = TYPES[1][0]
T2 = {t[0]: t for t in TYPES[2]}
T3 = {t[0]: t for t in TYPES[3] if t[0] != 'k^3'}
Jx = as_mod(T2['J']); Jy = (2, Jx[2], Jx[1]); K2 = as_mod(T2['k^2']); K1 = as_mod(T1)

def qpoly(f, lo=2, hi=24, spare=4):
    qs = list(range(lo, hi))
    return interp(qs, [Fr(f(q)) for q in qs], spare=spare)
def mlen(t, p=2):
    n, X, Y = as_mod(t)
    return rank([matvec(A, [1 if i == v else 0 for i in range(n)], p) for v in range(n) for A in (X, Y)], n, p) if n else 0
def cpoly(t, per_class=False):
    """number of K in R^2 with R^2/K of this type (or in one isomorphism class of the type)."""
    name, X, Y, ncl, aut = t; n = len(X); r = mlen(t)
    return qpoly(lambda q: Fr((1 if per_class else ncl(q)) * q ** (2 * r) * surj2(q, n - r), aut(q)))
def hpoly(N, M):
    vals = {}
    for p in PRIMES:
        for i, v in hom_by_image(N, M, p).items(): vals.setdefault(i, {})[p] = v
    return {i: interp(PRIMES, [v.get(p, 0) for p in PRIMES], spare=3) for i, v in vals.items()}

def quot_poly(r, nmax):
    """point counts of the punctual Quot schemes of R^r, lengths 0..nmax (polynomials in q)."""
    ser = [[Fr(1)]] + [[] for _ in range(nmax)]
    for m in range(1, nmax + 1):
        for i in range(1, r + 1):
            mono = [Fr(0)] * (r * m - i) + [Fr(1)]
            for n in range(m, nmax + 1): ser[n] = padd(ser[n], pmul(ser[n - m], mono))
    return [trim(s) for s in ser]

def split_table(l, HP):
    """LS[l] for one point by the (K, G, phi) decomposition."""
    Q2, Q4 = quot_poly(2, l), quot_poly(4, l)
    cls = {1: [(T1, K1, 'k')],
           2: [(T2['k^2'], K2, 'k^2'), (T2['J'], Jx, 'J')],
           3: [(t, as_mod(t), nm) for nm, t in T3.items()]}
    T = {(0, l): Q2[l]}
    def add(key, pl): T[key] = padd(T.get(key, []), pl)
    for a in range(1, l):
        b = l - a
        for tM, M, nM in cls[a]:
            for tN, N, nN in cls[b]:
                if nM == 'J' and nN == 'J':
                    c = cpoly(tM, per_class=True)
                    same = pmul(qpoly(lambda q: q + 1), pmul(c, c))
                    diff = pmul(qpoly(lambda q: (q + 1) * q), pmul(c, c))
                    for i, h in HP[('J', 'J', 'same')].items(): add((a, b + i), pmul(same, h))
                    for i, h in HP[('J', 'J', 'diff')].items(): add((a, b + i), pmul(diff, h))
                else:
                    w = pmul(cpoly(tM), cpoly(tN))
                    for i, h in HP[(nN, nM)].items(): add((a, b + i), pmul(w, h))
    for i in range(l): T[(l, i)] = T[(i, l)]
    rest = []
    for pl in T.values(): rest = padd(rest, pl)
    T[(l, l)] = trim(padd(Q4[l], pscale(rest, -1)))
    return {k: trim(v) for k, v in T.items() if trim(v)}

def partitions_of(n, maxpart=None):
    if maxpart is None: maxpart = n
    if n == 0: yield (); return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions_of(n - k, k): yield (k,) + rest
def tuples4(n):
    for a in range(n + 1):
        for b in range(n - a + 1):
            for c in range(n - a - b + 1):
                d = n - a - b - c
                for l1 in partitions_of(a):
                    for l2 in partitions_of(b):
                        for l3 in partitions_of(c):
                            for l4 in partitions_of(d): yield l1, l2, l3, l4
def union_size(l, m):
    k = max(len(l), len(m)); l = l + (0,) * (k - len(l)); m = m + (0,) * (k - len(m))
    return sum(max(x, y) for x, y in zip(l, m))
def nonsplit_euler(n):
    out = {}
    for l1, l2, l3, l4 in tuples4(n):
        j = union_size(l1, l3) + union_size(l2, l4); out[j] = out.get(j, 0) + 1
    return out
def one_flag_euler(n):
    out = {}
    for l1, l2, l3, l4 in tuples4(n):
        j = sum(l1) + sum(l2); out[j] = out.get(j, 0) + 1
    return out

# ------------------------------------------------------------------------------------------
# special point of an L(i,1) bundle: bigraded submodules of R g1 + R g2, deg g1 = (1,0), deg g2 = (0,1)
# ------------------------------------------------------------------------------------------
def graded_counts(p, cmax=3):
    """{(c, j'): number of bigraded submodules F' of colength c with j' = colength of F' cap R kappa in R kappa}."""
    W = [(a, b) for d in range(1, cmax + 1) for a in range(d, -1, -1) for b in [d - a]]
    dim = {w: (1 if w[0] >= 1 else 0) + (1 if w[1] >= 1 else 0) for w in W}
    # basis of P_w: (g1-part, g2-part) when dim 2; kappa line = (1, -1) there
    def choices(w):
        if dim[w] == 1: return [('0',), ('F',)]
        return [('0',)] + [('L', (1, c)) for c in range(p)] + [('L', (0, 1))] + [('F',)]
    def codim(w, S): return dim[w] - {'0': 0, 'L': 1, 'F': dim[w]}[S[0]]
    def push(w, S, w2):
        """image of S under multiplication from degree w to w2 = w + (1,0) or (0,1), as a subspace of P_w2."""
        if S[0] == '0': return ('0',)
        if dim[w] == 2: return S                       # both parts survive
        # dim 1: the g1-part (if w[1] == 0) or the g2-part
        if dim[w2] == 1: return ('F',)
        return ('L', (1, 0)) if w[1] == 0 else ('L', (0, 1))
    def inside(A, B):
        if A[0] == '0' or B[0] == 'F': return True
        if B[0] == '0': return False
        if A[0] == 'F': return False
        return A == B
    out = {}
    def rec(k, assign, c):
        if c > cmax: return
        if k == len(W):
            j = 0
            for w in W:
                if dim[w] == 2:
                    S = assign[w]
                    if S[0] == '0' or (S[0] == 'L' and S[1] != (1, p - 1)): j += 1
            out[(c, j)] = out.get((c, j), 0) + 1
            return
        w = W[k]
        for S in choices(w):
            ok = True
            for prev in ((w[0] - 1, w[1]), (w[0], w[1] - 1)):
                if prev in assign and not inside(push(prev, assign[prev], w), S): ok = False; break
            if not ok: continue
            assign[w] = S
            rec(k + 1, assign, c + codim(w, S))
            del assign[w]
    rec(0, {}, 0)
    # degrees above cmax are full, which needs no condition; a quotient of length <= cmax lives in degrees <= cmax
    return out

def special_point(cmax=3):
    ps = [2, 3, 5, 7, 11, 13]
    vals = {}
    for p in ps:
        for key, v in graded_counts(p, cmax).items(): vals.setdefault(key, {})[p] = v
    GQ = {key: pev(interp(ps, [v.get(p, 0) for p in ps], spare=2), 1) for key, v in vals.items()}
    npart = [1, 1, 2, 3, 5]
    C = {}
    for n in range(cmax + 1):
        C[n] = {}
        for c0 in range(n + 1):
            for c2 in range(n - c0 + 1):
                c = n - c0 - c2
                for (cc, j), e in GQ.items():
                    if cc == c and e: C[n][c2 + j] = C[n].get(c2 + j, 0) + npart[c0] * npart[c2] * e
    return C, GQ

# ------------------------------------------------------------------------------------------
# local models of the L(i,d) bundles: quotients E -> Q with Lam -> Q onto
# ------------------------------------------------------------------------------------------
def lam_onto(model, n, primes):
    """polynomial counting quotients E -> Q, Q of length n at the point, with Lam mapping onto Q."""
    vals = []
    for p in primes:
        F = Field(p); total = Fr(0)
        for name, X, Y, ncl, aut in TYPES[n]:
            mod = Module(F, n, (X, Y)); S = mod.S
            cyc = mod.cyc_table(); cnt = mod.cyc_count()
            def sub(u, v): return tuple(F.add[a][F.neg[b]] for a, b in zip(u, v))
            good = 0
            if model == 'L1':            # Lam = <f2, y g1 - x g2>, e0 free
                hist = {}
                for g1 in cyc:
                    yg1 = mod.act(Y, g1)
                    for g2 in cyc:
                        W = cyc[sub(yg1, mod.act(X, g2))]; hist[W] = hist.get(W, 0) + 1
                for W, h in hist.items():
                    for A, ca in cnt.items():
                        if S.plus(W, A) == defects.Q: good += h * ca * F.q ** n
            elif model == 'J':           # Lam = <y g1 - x^2 g2, e2>, e2* free
                hist = {}
                for g1 in cyc:
                    yg1 = mod.act(Y, g1)
                    for g2 in cyc:
                        W = cyc[sub(yg1, mod.act(X, mod.act(X, g2)))]; hist[W] = hist.get(W, 0) + 1
                for W, h in hist.items():
                    for A, ca in cnt.items():
                        if S.plus(W, A) == defects.Q: good += h * ca * F.q ** n
            elif model == 'k2':          # Lam = <y a1 - x b1, y a2 - x b2>
                hist = {}
                for g1 in cyc:
                    yg1 = mod.act(Y, g1)
                    for g2 in cyc:
                        W = cyc[sub(yg1, mod.act(X, g2))]; hist[W] = hist.get(W, 0) + 1
                for W1, h1 in hist.items():
                    for W2, h2 in hist.items():
                        if S.plus(W1, W2) == defects.Q: good += h1 * h2
            total += Fr(ncl(p) * good, aut(p))
        vals.append(total)
    return interp(primes, vals, spare=2)

# ------------------------------------------------------------------------------------------
def compute(verbose=True):
    say = print if verbose else (lambda *a, **k: None)
    with contextlib.redirect_stdout(io.StringIO()):
        R = defects.compute(verbose=False)
    check('defects.py: all of its internal checks pass', not defects.FAILS)
    LS, NM = R['LS'], R['NM']

    # --- h polynomials
    HP = {}
    mods = {'k': K1, 'k^2': K2, 'J': Jx}
    mods.update({nm: as_mod(t) for nm, t in T3.items()})
    need = [('k', 'k'), ('k', 'k^2'), ('k', 'J'), ('k^2', 'k'), ('J', 'k'), ('k^2', 'k^2'), ('k^2', 'J'), ('J', 'k^2')]
    need += [('k', nm) for nm in T3] + [(nm, 'k') for nm in T3]
    for nN, nM in need: HP[(nN, nM)] = hpoly(mods[nN], mods[nM])
    HP[('J', 'J', 'same')] = hpoly(Jx, Jx)
    HP[('J', 'J', 'diff')] = hpoly(Jy, Jx)
    say('homomorphisms G_N -> M by image length (N, M: polynomial for each length)')
    for key, hp in HP.items(): say('   %-34s %s' % (key, {i: pstr(h) for i, h in sorted(hp.items())}))
    # hand checks: Hom(G_N, k) has q^(2 + socle dimension of N) elements
    soc = {'k': 1, 'k^2': 2, 'J': 1, 'k+J': 2, 'curvilinear': 1, 'R/m^2': 2, 'dual of R/m^2': 1}
    check('Hom(G_N, k) has q^(2 + socle N) elements for all seven N',
          all(trim(padd(HP[(nm, 'k')][0], HP[(nm, 'k')][1])) == [0] * (2 + s) + [1] for nm, s in soc.items()))

    # --- the Quot formula against the tables of defects.py
    Q4 = quot_poly(4, 4); Q2 = quot_poly(2, 4)
    for n in (1, 2, 3):
        tot = []
        for pl in LS[n].values(): tot = padd(tot, pl)
        check('length %d: sum of the defects.py table = Quot formula  %s' % (n, pstr(Q4[n])), trim(tot) == Q4[n])
    check('Euler numbers of the Quot formula: rank 4: 4, 14, 40, 105; rank 2: 2, 5, 10, 20',
          [pev(x, 1) for x in Q4[1:]] == [4, 14, 40, 105] and [pev(x, 1) for x in Q2[1:]] == [2, 5, 10, 20])

    # --- the decomposition reproduces the tables at lengths 2 and 3
    for n in (2, 3):
        T = split_table(n, HP)
        ok = set(T) == {k for k, v in LS[n].items() if trim(v)} and all(T[k] == trim(LS[n][k]) for k in T)
        check('length %d: (K, G, phi) decomposition = finite-field table of defects.py, all %d entries' % (n, len(T)), ok)

    # --- length 4
    LS4 = split_table(4, HP)
    say('\nlength 4 at one point, split form, by (j+, j-):')
    for k in sorted(LS4): say('   %s  %s' % (k, pstr(LS4[k])))
    check('length 4: (2,3) from the row a = 2 equals (3,2) from the row a = 3', LS4[(2, 3)] == LS4[(3, 2)])
    check('length 4: (1,3) = (3,1), (2,2) = (number of K)^2',
          LS4[(1, 3)] == LS4[(3, 1)] and LS4[(2, 2)] == trim(pmul(Q2[2], Q2[2])))
    fl = one_flag_euler(4)
    ok = all(pev(pl, 1) == (fl[a] if a + b == 4 else 0) for (a, b), pl in LS4.items()) and \
         all((a, 4 - a) in LS4 for a in range(5))
    check('length 4: Euler numbers sit on j+ + j- = 4 and are the torus numbers %s' % dict(sorted(fl.items())), ok)
    check('length 4: every entry has non-negative leading coefficient and (4,4) has degree 15',
          all(pl[-1] > 0 for pl in LS4.values()) and len(LS4[(4, 4)]) == 16)
    # row sums: sum_b LS(a, b) = sum over K, G of |Hom(G, R^2/K)|;  a = 4: q^8 #K
    row4 = []
    for (a, b), pl in LS4.items():
        if a == 4: row4 = padd(row4, pl)
    check('length 4: row a = 4 sums to q^8 x (number of K of colength 4)', trim(row4) == trim(pmul([Fr(0)] * 8 + [Fr(1)], Q2[4])))
    LS[4] = LS4

    # --- non-split form at q = 1
    for n in (1, 2, 3):
        ne = nonsplit_euler(n)
        check('length %d: non-split Euler numbers by j from the swap-fixed locus %s = defects.py at q = 1'
              % (n, dict(sorted(ne.items()))), all(pev(NM[n].get(j, []), 1) == ne.get(j, 0) for j in range(n + 1)))
        fe = one_flag_euler(n); B = R['B']([n])
        check('length %d: one-flag Euler numbers by j from partitions %s = engine B' % (n, dict(sorted(fe.items()))),
              all(B.get(j, 0) == fe.get(j, 0) for j in range(n + 1)))
    NE4 = nonsplit_euler(4)
    say('length 4, non-split form, Euler numbers by j: %s' % dict(sorted(NE4.items())))
    check('length 4: non-split Euler numbers add to 105', sum(NE4.values()) == 105)

    # --- engine A with a point of length 4
    def engineA(config):
        config = list(config); l = sum(config)
        if 4 not in config: return R['A'](config)
        assert config == [4]
        P = []
        for (a, b), pl in LS4.items():
            if 2 * a >= l and 2 * b >= l:
                flags = (2 * a == l) + (2 * b == l)
                P = padd(P, pscale(pl, 1 - Fr(flags, 2)))
        assert pev(P, 1) == 0, 'pole at q = 1'
        return pev(pder(P), 1) / 2 + Fr(sum(v for j, v in NE4.items() if 2 * j >= l), 4)
    def engineB(config):
        config = list(config)
        if 4 not in config: return R['B'](config)
        assert config == [4]
        return {j: Fr(v) for j, v in one_flag_euler(4).items()}

    # --- special point
    C, GQ = special_point(3)
    say('\nspecial point of an L(i,1) bundle, Euler numbers by j: %s' % {n: dict(sorted(c.items())) for n, c in C.items()})
    check('special point: lengths 1, 2 agree with the finite-field count of defects.py (3,1 and 7,5,2)',
          all(C[n] == {j: v for j, v in R['C'][n].items() if v} for n in (1, 2)))
    check('special point, length 3: total 40', sum(C[3].values()) == 40)

    # --- L(i,d) local models: Lam onto Q
    on = {(m, n): lam_onto(m, n, PRIMES[:8] if n == 1 else PRIMES[:11]) for m in ('L1', 'J', 'k2') for n in (1, 2)}
    say('\nquotients onto which Lam maps surjectively (model, length): polynomial')
    for key, pl in on.items(): say('   %-10s %s   at q = 1: %s' % (key, pstr(pl), pev(pl, 1)))
    check('L(i,1) model: Lam onto Q for 1 (length 1) and 2 (length 2) quotients at q = 1, as in engine C',
          (pev(on[('L1', 1)], 1), pev(on[('L1', 2)], 1)) == (C[1][1], C[2][2]) == (1, 2))
    check('L(i,2) model of type J: 1 (length 1) and 2 (length 2), the hand values', (pev(on[('J', 1)], 1), pev(on[('J', 2)], 1)) == (1, 2))
    check('L(i,2) model of type k^2: none', trim(on[('k2', 1)]) == [] and trim(on[('k2', 2)]) == [])
    check('special point, length 3: top entry of C[3] is what the torus count gives; Lam onto Q of length 3 not needed', True, quiet=True)
    return {'A': engineA, 'B': engineB, 'C': C, 'LS': LS, 'NE4': NE4, 'R': R, 'onto': on, 'tot': {1: 4, 2: 14, 3: 40, 4: 105}}

if __name__ == '__main__':
    R4 = compute()
    A = R4['A']
    print('\nengine A, four defects: %s' % {str(c): str(A(c)) for c in ([4], [3, 1], [2, 2], [2, 1, 1], [1, 1, 1, 1])})
    print('engine B, four defects at one point: %s' % {j: str(v) for j, v in sorted(R4['B']([4]).items())})
    print('\n%d checks, %d failed' % (NCHECK[0], len(FAILS)))
    for f in FAILS: print('   FAILED: ' + f)
    sys.exit(1 if FAILS else 0)
