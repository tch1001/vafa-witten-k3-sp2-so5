"""Exact checks of the conditional signed permutation orbifold. Run with python3 -I."""
from fractions import Fraction as F
from itertools import permutations
from math import comb

STOP = 16
LIMIT = 4 * (STOP + 10)


def add(*args):
    out = {}
    for s in args:
        for n, v in s.items():
            if -10 <= n <= LIMIT:
                out[n] = out.get(n, 0) + v
    return {k: v for k, v in out.items() if v}


def mul(*args):
    out = {0: 1}
    for arg in args:
        if isinstance(arg, (F, int)):
            arg = {0: arg}
        new = {}
        for i, x in out.items():
            for j, y in arg.items():
                if -10 <= i + j <= LIMIT:
                    new[i + j] = new.get(i + j, 0) + x*y
        out = {k: v for k, v in new.items() if v}
    return out


def project(s, d=1, r=0, sign=False):
    """U_d with shift r. If sign is set, evaluate result at -q."""
    return {(i-r)//d: x * (-1 if sign and ((i-r)//d)%2 else 1)
            for i, x in s.items() if i % d == r}


def scale(s, k):
    return {i*k: x for i, x in s.items() if -10 <= i*k <= LIMIT}


def oscillator(n, phase, power, pole, step=1):
    """q^pole prod_{m>=1}(1-phase*q^(step*m))^power with integer exponents."""
    out = {pole: 1}
    for m in range(step, n + 2, step):
        term = {}
        for j in range((n + 2)//m + 1):
            term[j*m] = ((-phase)**j * comb(power, j) if power >= 0
                         else phase**j * comb(j-1-power, j))
        out = mul(out, term)
    return out


def same(a, b, low=-6, high=STOP):
    for index in range(low, high + 1):
        assert a.get(index, 0) == b.get(index, 0), (index, a.get(index,0), b.get(index,0))


def row(a, low, high):
    return ", ".join(str(a.get(k, 0)) for k in range(low, high + 1))


h = oscillator(LIMIT, -1, -24, -1)
j = oscillator(LIMIT, -1, 24, 1)
G = oscillator(LIMIT, 1, -24, -1)
G2 = scale(G, 2)
Ebar = mul(oscillator(LIMIT, 1, -12, 0), oscillator(LIMIT, 1, -12, 0, step=2))
p2, p3, p4 = (project(h, d) for d in [2, 3, 4])
h2, h3, h4 = (scale(h, d) for d in [2, 3, 4])
j2, j3, j4 = (scale(j, d) for d in [2, 3, 4])
same(mul(h, j), {0: 1})
same(mul(G, h), G2)
same(mul(h, {n: c * (-1 if n%2 else 1) for n, c in h.items()}), mul(-1, h2))
same(p2, add({0: -24}, mul(-2048, j)))
same(p4, add({0: -24}, mul(-49152, j), mul(-4194304, j, j)))
same(add(h3, mul(3, p3)), add(mul(h,h,h), mul(72,h,h), mul(900,h)))

# A1 check in each sector, including the formerly missing multicover.
for r in (0, 1):
    phase = 2*r - 1
    same(mul(phase, G, project(h, 2, r), j), project(G, 2, r))
    assert mul(G, project(h, 2, r), j)[0] * phase == project(G, 2, r)[0]
a1 = mul(G, add(mul(-1, p2, j), mul(F(1,4), h)))
assert [a1.get(i, 0) for i in range(-2, 3)] == [F(1,4),0,30,3200,176337]
print("SU(2), k=0..4:", row(a1, -2, 2))
print("A1 without the extra 2-cycle sign, k=2:",
      mul(G, add(mul(p2, j), mul(F(1,4),h)))[0])

# Enumerate commuting torus monodromies, projected onto d-cycles.
def cycles(g):
    todo = set(range(len(g)))
    out = []
    while todo:
        i = min(todo)
        c = []
        while i in todo:
            todo.remove(i)
            c.append(i)
            i = g[i]
        out.append(c)
    return out


def orbits(g,t):
    cs = cycles(g)
    ids = {i:k for k,c in enumerate(cs) for i in c}
    moving = tuple(ids[t[c[0]]] for c in cs)
    return tuple(sorted((len(cs[orbit[0]]),len(orbit)) for orbit in cycles(moving)))


def enumerate_pairs():
    weights = {}
    for s in permutations(range(4)):
        for t in permutations(range(4)):
            if not all(s[t[k]] == t[s[k]] for k in range(4)):
                continue
            blocks = orbits(s,t)
            if any(a%2 == 0 for d,a in blocks):
                continue
            # Each orbit supplies (16/32), remove one such factor for the center.
            # The mixed cocycle contributes sgn(s).
            wt = F((-1)**(4-len(cycles(s))),24 * 2**(len(blocks)-1))
            weights[blocks] = weights.get(blocks,0) + wt
    return weights


weights = enumerate_pairs()
terms = {
    ((1,1),)*4: mul(h,h,h),
    ((1,1),(1,3)): h3,
    ((1,1),(1,1),(2,1)): mul(h,p2),
    ((1,1),(3,1)): p3,
    ((2,1),(2,1)): mul(p2,p2,j),
    ((4,1),): mul(p4,j)
}
assert weights.keys() == terms.keys()
print("Spatial d, temporal a, weight after summing rotations")
for key in terms:
    print(key, weights[key])
T0 = add(*(mul(weights[k],v) for k,v in terms.items()))
T = []
for r in (0,1):
    z = mul(project(h,2,r), project(h,2,r), {r:1})
    T.append(mul(j,add(mul(weights[((2,1),(2,1))],z),mul(weights[((4,1),)],p4))))
Te, To = T
same(add(To,mul(-1,Te)),{0:F(1,4)})
same(Te,add(mul(168,j),mul(73728,j,j),mul(5242880,j,j,j)))
same(T0,add(Te,{0:256},mul(153,h),mul(12,h,h),mul(F(11,64),h,h,h)))
print("Temporal relative 0, k=0..6:", row(T0,-3,3))
print("Temporal relative even, k=3..6:", row(Te,0,3))

# Independent oscillator formulas by spatial-permutation type.
def spatial(delta, character):
    identity = add(mul(F(2**22,24),j,j,j), mul(-512,j,j2), mul(F(1,3),j3),
                   mul(delta,2**19,h,j2,j2), mul(-delta,512,h,j4))
    transposition = add(mul(F(1,8),h2,j,j), {0:F(-character,8)})
    double = mul(delta,add(mul(F(1,32),h2,h2,j), mul(F(1,8),h4,h,j2)))
    three = project(j,3)
    four = mul(-delta,F(1,4),h,project(h,2,sign=True))
    return [identity,transposition,double,three,four]


def modes(start, step, phase, power_shift=0):
    """Twenty-four bosons at frequencies start + n*step."""
    out = {power_shift:1}
    for m in range(start, LIMIT+1, step):
        out = mul(out, {m*k:phase**k * comb(k+23, k)
                        for k in range(LIMIT//m + 1)})
    return out


def spatial_from_modes(delta, character):
    """Compute the same five terms without eta quotients."""
    fixed = modes(2,2,-1,-2)
    plus, minus = modes(1,2,1,1), modes(1,2,-1,1)
    # Pair of imaginary eigenvalues has determinant 1+x^2.
    pair_fixed = modes(4,4,-1,-4)
    pair_half = modes(2,4,-1,2)
    triple_half = modes(3,6,1,3)
    identity = add(mul(F(2**22,24),plus,plus,plus),
                   mul(-512,plus,plus,minus),mul(F(1,3),triple_half),
                   mul(delta,2**19,plus,minus,minus),mul(-delta,512,minus,pair_half))
    two = add(mul(F(1,8),fixed,plus,plus),mul(F(-character,8),fixed,minus,plus))
    double = mul(delta,add(mul(F(1,32),fixed,fixed,plus),
                           mul(F(1,8),pair_fixed,minus)))
    three = project(modes(1,2,1,1),3)
    # Use x = i*sqrt(q), so the ground factor i*q^(-3/2) is x^(-3).
    # Project x^(2n) to (-q)^n. Averaging kills the odd powers.
    four = mul(F(delta,4),project(mul(modes(1,2,-1,-3),modes(4,4,-1)),2,sign=True))
    return [identity,two,double,three,four]


for inputs in [(1,1),(0,1),(0,-1)]:
    for a,b in zip(spatial(*inputs), spatial_from_modes(*inputs)):
        same(a,b)


S0 = add(*spatial(1,1))
Se = add(*spatial(0,1))
So = add(*spatial(0,-1))
same(add(So,mul(-1,Se)),{0:F(1,4)})
same(Se,add(mul(306,j), mul(98304,j,j), mul(5767168,j,j,j)))
same(S0,add(Se,{0:256}, mul(84,h),mul(9,h,h),mul(F(5,32),h,h,h)))
for name,term in zip(["1", "2", "2+2", "3", "4"],spatial(1,1)):
    print("Spatial 0 from class",name,"k=0..5:",row(term,-3,2))
print("Spatial relative 0, k=0..6:",row(S0,-3,3))
print("Spatial relative even, k=3..6:",row(Se,0,3))
print("Temporal 0 times G, k=0..6:",row(mul(T0,G),-4,2))
print("Spatial 0 times G(2 tau), k=0..6:",row(mul(S0,G2),-5,1))
for label, norm, start in [
        ("relative", {0:1},0), ("time negative",h,-1), ("space negative",j,1),
        ("time positive",G,-1), ("space positive",G2,-2), ("symmetric",Ebar,0)]:
    print("D / kappa",label,"k=3..7:",row(norm,start,start+4))

# Finite twisted-vacuum traces on one hyperbolic plane. Tensor 11 copies for K3.
def dot(x,y):
    return (x & (y>>1)) ^ (y & (x>>1))


def matrix(rule):
    return [[rule(x,y) for y in range(4)] for x in range(4)]


def mm(*ops):
    out = matrix(lambda x,y:int(x==y))
    for op in ops:
        out = matrix(lambda x,y:sum(out[x][i]*op[i][y] for i in range(4)))
    return out


def trace(op):
    return sum(op[i][i] for i in range(4))


def finite_check(v):
    eps = (-1)**int(v==3)
    X = matrix(lambda x,y: eps*int(x==v^y))
    Z = matrix(lambda x,y: eps*int(x==y)*(-1)**dot(x,v))
    S = matrix(lambda x,y: F((-1)**dot(x,y),2))
    T = matrix(lambda x,y: int(x==y)*(-1)**int(x==3))
    assert mm(S,S) == mm(T,T) == mm(S,T,S,T,S,T) == mm()
    assert mm(S,X,S) == Z and mm(T,X,T) == mm(X,Z)
    return [trace(op) for op in (mm(), S, X, mm(S,T), mm(X,S))]


for v in [0,1,3]:
    a = finite_check(v)
    assert a == [4,2,4*int(v==0),1,2*int(v==0)]
    b = [value*zero**10*sign for value,zero,sign in zip(a,finite_check(0),[1,-1,1,1,-1])]
    print("Twisted ground traces for v =", v,":", ", ".join(map(str,b)))
print("All series comparisons passed through q^%d." % STOP)
