#!/usr/bin/env python3
"""Configuration localisation (CL) of the Euler obstruction at a torus-fixed point p of the
four-defect (or fewer) sheaf space.

Eu(p) = chi(N^T' n {l = 1}, Eu)   (Brasselet-Le-Seade + localisation by T' = (a, b)),
N^T' = attracting cell of p in prod_c Hilb^{k_c}(C^2), centre of mass 0, GL2-orbit slope set to 0.
Eu at a configuration = product over its support points of the known weight of the local content.
chi is computed by counting F_p points weighted by Eu and interpolating at q = 1.
"""
import sys, random, itertools
from fractions import Fraction

NONISO = {frozenset({0,1}), frozenset({2,3})}

# ---------------- polynomials over F_p (lists, low degree first) ----------------
def trim(a):
    while a and a[-1] == 0: a.pop()
    return a
def pmul(a, b, p):
    if not a or not b: return []
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i+j] = (r[i+j] + x*y) % p
    return trim(r)
def pdivmod(a, b, p):
    a = a[:]; q = [0]*max(len(a)-len(b)+1, 1); inv = pow(b[-1], p-2, p)
    while len(a) >= len(b) and a:
        c = a[-1]*inv % p; d = len(a)-len(b); q[d] = c
        for i, y in enumerate(b): a[i+d] = (a[i+d] - c*y) % p
        trim(a)
    return trim(q), a
def pgcd(a, b, p):
    a, b = trim(a[:]), trim(b[:])
    while b: a, b = b, pdivmod(a, b, p)[1]
    if not a: return []
    inv = pow(a[-1], p-2, p); return [x*inv % p for x in a]
def pderiv(a, p): return trim([(i*a[i]) % p for i in range(1, len(a))])
def deg(a): return len(a)-1
def sqfree_dec(f, p):
    """Yun: f monic, char p > deg f; returns {m: S_m}"""
    out = {}; g = pgcd(f, pderiv(f, p), p); w = pdivmod(f, g, p)[0]; m = 1
    while deg(w) > 0:
        y = pgcd(w, g, p); z = pdivmod(w, y, p)[0]
        if deg(z) > 0: out[m] = z
        g = pdivmod(g, y, p)[0]; w = y; m += 1
    return out
def charpoly(M, p):
    n = len(M)
    if n == 1: return [(-M[0][0]) % p, 1]
    if n == 2:
        tr = M[0][0]+M[1][1]; det = M[0][0]*M[1][1]-M[0][1]*M[1][0]
        return [det % p, (-tr) % p, 1]
    if n == 3:
        tr = M[0][0]+M[1][1]+M[2][2]
        c2 = sum(M[i][i]*M[j][j]-M[i][j]*M[j][i] for i, j in ((0,1),(0,2),(1,2)))
        det = (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
               + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
        return [(-det) % p, c2 % p, (-tr) % p, 1]
    raise ValueError

# ---------------- charts: params dict -> (X, Y) multiplication matrices -------------
def mm(A, B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def lin(*terms):
    n = len(terms[0][1]); return [[sum(c*M[i][j] for c, M in terms) for j in range(n)] for i in range(n)]
I1 = [[1]]; I2 = [[1,0],[0,1]]; I3 = [[1,0,0],[0,1,0],[0,0,1]]
def chart(shape):
    """returns (list of (name, char)), function(vals) -> (X, Y)"""
    if shape == (1,):
        return [('x0',(1,0)),('y0',(0,1))], lambda v: ([[v['x0']]], [[v['y0']]])
    if shape == (2,):
        def f(v):
            X = [[0, -v['a0']], [1, -v['a1']]]; return X, lin((v['b1'], X), (v['b0'], I2))
        return [('a1',(1,0)),('a0',(2,0)),('b1',(-1,1)),('b0',(0,1))], f
    if shape == (1,1):
        def f(v):
            Y = [[0, -v['a0']], [1, -v['a1']]]; return lin((v['b1'], Y), (v['b0'], I2)), Y
        return [('a1',(0,1)),('a0',(0,2)),('b1',(1,-1)),('b0',(1,0))], f
    if shape == (3,):
        def f(v):
            X = [[0,0,-v['a0']],[1,0,-v['a1']],[0,1,-v['a2']]]
            return X, lin((v['b2'], mm(X, X)), (v['b1'], X), (v['b0'], I3))
        return [('a2',(1,0)),('a1',(2,0)),('a0',(3,0)),('b2',(-2,1)),('b1',(-1,1)),('b0',(0,1))], f
    if shape == (1,1,1):
        def f(v):
            Y = [[0,0,-v['a0']],[1,0,-v['a1']],[0,1,-v['a2']]]
            return lin((v['b2'], mm(Y, Y)), (v['b1'], Y), (v['b0'], I3)), Y
        return [('a2',(0,1)),('a1',(0,2)),('a0',(0,3)),('b2',(1,-2)),('b1',(1,-1)),('b0',(1,0))], f
    if shape == (2,1):
        def f(v):
            c2, c3, d2, d3, e2, e3 = (v[k] for k in ('c2','c3','d2','d3','e2','e3'))
            c1 = -c2*d3 + c3*d2 - c3*e3 + d3*d3; d1 = c3*e2 - d2*d3; e1 = -c2*e2 + d2*d2 - d2*e3 + d3*e2
            return [[0,c1,d1],[1,c2,d2],[0,c3,d3]], [[0,d1,e1],[0,d2,e2],[1,d3,e3]]
        return [('c2',(1,0)),('c3',(2,-1)),('d2',(0,1)),('d3',(1,0)),('e2',(-1,2)),('e3',(0,1))], f
    if shape == (4,):
        return [('a3',(1,0)),('a2',(2,0)),('a1',(3,0)),('a0',(4,0)),('b3',(-3,1)),('b2',(-2,1)),('b1',(-1,1)),('b0',(0,1))], None
    if shape == (1,1,1,1):
        return [('a3',(0,1)),('a2',(0,2)),('a1',(0,3)),('a0',(0,4)),('b3',(1,-3)),('b2',(1,-2)),('b1',(1,-1)),('b0',(1,0))], None
    if shape == (3,1):
        return [('a1',(2,0)),('a2',(1,0)),('a3',(3,-1)),('b1',(0,1)),('b2',(-1,1)),('b3',(1,0)),('g2',(-2,2)),('g3',(0,1))], None
    if shape == (2,2):
        return [('al0',(2,0)),('al1',(1,0)),('al2',(2,-1)),('be0',(0,2)),('be1',(-1,2)),('be2',(0,1))], None
    raise ValueError(shape)

def local_weight(content):
    """content: dict colour -> number of boxes at one support point (total < k of the point weighed)"""
    cols = [c for c, m in content.items() if m]
    tot = sum(content.values())
    if tot > 3: raise ValueError('needs a weight for %s' % content)
    if len(cols) == 1: return 1
    if len(cols) == 2: return 1 if frozenset(cols) in NONISO else 2
    return 3

class Point:
    def __init__(self, name, cp, w12, zero=(), extra_weights=None, ltypes=None):
        """cp: 4-tuple of partitions; w12: (t1, t2) weights of the cell cocharacter;
        zero: coordinates set to 0 (normal slice to the GL2 orbit); ltypes: chars allowed in l (None: all weight 1)"""
        self.name, self.cp, self.w12 = name, cp, w12
        self.cols = [(c, tuple(lam)) for c, lam in enumerate(cp) if lam]
        self.k = sum(sum(l) for _, l in self.cols)
        self.coords = []; self.funcs = {}
        for c, lam in self.cols:
            names, f = chart(lam); self.funcs[c] = f
            for nm, ch in names: self.coords.append(((c, nm), ch))
        self.zero = set(zero)
        wt = lambda ch: ch[0]*w12[0] + ch[1]*w12[1]
        live = [(v, ch) for v, ch in self.coords if v not in self.zero]
        assert all(wt(ch) > 0 for v, ch in live), [(v, ch, wt(ch)) for v, ch in live if wt(ch) <= 0]
        self.wt = {v: wt(ch) for v, ch in live}; self.ch = dict(live)
        self.extra = extra_weights or (lambda cont, mats, p: None)
        self.ltypes = ltypes
    def mats(self, vals):
        out = {}
        for c, lam in self.cols:
            v = {nm: vals.get((c, nm), 0) for nm, _ in chart(lam)[0]}
            out[c] = self.funcs[c](v)
        return out
    def traces(self, vals, p):
        m = self.mats(vals); tx = ty = 0
        for c in m:
            X, Y = m[c]; tx += sum(X[i][i] for i in range(len(X))); ty += sum(Y[i][i] for i in range(len(Y)))
        return tx % p, ty % p

    def setup(self, seed):
        rnd = random.Random(seed)
        live = list(self.wt)
        w1 = [v for v in live if self.wt[v] == 1 and (self.ltypes is None or self.ch[v] in self.ltypes)]
        # variables solved from the trace conditions: an x- and a y- translation coordinate
        xs = [v for v in live if self.ch[v] == (1,0) and v[1] in ('x0','a1','a2','c2','d3','b0')]
        ys = [v for v in live if self.ch[v] == (0,1) and v[1] in ('y0','a1','a2','b0','d2','e3')]
        self.vx, self.vy = xs[0], ys[0]
        lcand = [v for v in w1 if v not in (self.vx, self.vy)]
        vals_ = rnd.sample(range(1, 7), min(6, len(lcand))) + [rnd.randrange(1, 7) for _ in range(max(0, len(lcand)-6))]
        self.lcoef = dict(zip(lcand, vals_))
        self.vl = lcand[0]
        self.free = [v for v in live if v not in (self.vx, self.vy, self.vl)]
        return self

    def count(self, p, lams=None, chunk=(0, 1)):
        lams = lams or list(range(1, 9))
        lc = {v: c % p for v, c in self.lcoef.items()}
        inv_l = pow(lc[self.vl], p-2, p)
        tot = 0; npts = 0
        r0, nch = chunk
        for tup in itertools.product(*([[x for x in range(p) if x % nch == r0]] + [range(p)]*(len(self.free)-1))):
            vals = dict(zip(self.free, tup))
            # l = 1
            s = sum(lc[v]*vals.get(v, 0) for v in lc if v != self.vl)
            vals[self.vl] = (1 - s) * inv_l % p
            # x trace (affine in vx), then y trace (affine in vy)
            for vv, idx in ((self.vx, 0), (self.vy, 1)):
                vals[vv] = 0; t0 = self.traces(vals, p)[idx]
                vals[vv] = 1; t1 = self.traces(vals, p)[idx]
                a = (t1 - t0) % p; assert a
                vals[vv] = (-t0) * pow(a, p-2, p) % p
            assert self.traces(vals, p) == (0, 0)
            tot += self.eu(vals, p, lams); npts += 1
        return tot % p if False else tot, npts

    def eu(self, vals, p, lams):
        m = self.mats(vals)
        best = None
        for lam in lams:
            P = {}
            for c, (X, Y) in m.items():
                L = [[(X[i][j] + lam*Y[i][j]) % p for j in range(len(X))] for i in range(len(X))]
                P[c] = charpoly(L, p)
            tot = [1]
            for c in P: tot = pmul(tot, P[c], p)
            nd = deg(tot) - deg(pgcd(tot, pderiv(tot, p), p))
            if best is None or nd > best[0]: best = (nd, P, lam)
            if nd == self.k: break
        nd, P, lam = best
        dec = {c: sqfree_dec(P[c], p) for c in P}
        cs = list(P)
        w = 1; found = 0
        for combo in itertools.product(*[[0] + sorted(dec[c]) for c in cs]):
            if not any(combo): continue
            G = None
            for c, mc in zip(cs, combo):
                if mc: G = dec[c][mc] if G is None else pgcd(G, dec[c][mc], p)
            if G is None or deg(G) <= 0: continue
            for c, mc in zip(cs, combo):
                if not mc:
                    h = pgcd(G, P[c], p)
                    if deg(h) > 0: G = pdivmod(G, h, p)[0]
            n = deg(G)
            if n <= 0: continue
            cont = {c: mc for c, mc in zip(cs, combo)}
            found += n * sum(combo)
            if sum(combo) == self.k:
                ww = self.extra(cont, (m, lam), p)
                if ww is None: raise RuntimeError('punctual point on {l=1}: %s %s' % (self.name, vals))
            else: ww = local_weight(cont)
            w *= ww ** n
        assert found == self.k, (found, self.k)
        return w

def interp_at_1(xs, ys):
    """Lagrange interpolation, exact, value at 1; also returns the polynomial degree check"""
    tot = Fraction(0)
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        t = Fraction(yi)
        for j, xj in enumerate(xs):
            if j != i: t *= Fraction(1 - xj, xi - xj)
        tot += t
    return tot

def run(pt, primes, seed=1, verbose=True):
    pt.setup(seed)
    xs, ys = [], []
    for p in primes:
        v, n = pt.count(p); xs.append(p); ys.append(v)
        if verbose: print(f'  {pt.name} p={p}: points {n}, weighted {v}', flush=True)
    d = len(pt.free)
    val = interp_at_1(xs[:d+1], ys[:d+1])
    chk = interp_at_1(xs, ys) if len(xs) > d+1 else None
    return val, chk, d
