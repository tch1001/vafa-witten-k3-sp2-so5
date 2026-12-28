"""Triple point flags, formal Laurent limits and independent low-charge assembly."""
from fractions import Fraction as F
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("Leave assertions enabled.")


class Taylor:
    """Polynomials in (t-1), truncated after second order."""
    def __init__(self, a=0, b=0, c=0):
        self.x = (F(a),F(b),F(c))

    def __add__(self, other):
        other = as_taylor(other)
        return Taylor(*(x+y for x,y in zip(self.x,other.x)))

    __radd__ = __add__

    def __neg__(self):
        return Taylor(*(-x for x in self.x))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = as_taylor(other)
        return Taylor(*(sum(self.x[i]*other.x[k-i] for i in range(k+1))
                        for k in range(3)))

    __rmul__ = __mul__

    def __pow__(self, n):
        out = Taylor(1)
        for _ in range(n):
            out = out*self
        return out

    def ratio(self, den):
        k = next(i for i,c in enumerate(den.x) if c)
        assert not any(self.x[:k])
        return self.x[k]/den.x[k]


def as_taylor(x):
    return x if isinstance(x,Taylor) else Taylor(x)


t = Taylor(1,1)
G = t*(t**2-1)
p = t+1


def weight(n, f, h, group):
    return (n-F(1,2)*f+F(3,8)*h).ratio(group)


def one_axis(strict, correction, group):
    return weight(strict-correction,strict,0,group)


def graph(meridian, origin, group):
    # C is sum over strict chambers, R sum over strict walls with factor deg-1.
    C,R = meridian
    return weight(C-R+origin,2*C-R,C,group)


def local(g):
    # Zero Higgs field. Cross terms of dimension two on each weight.
    a,b,c = t**(2*g+2), t**4, t**2
    xwall, pwall, diagonal = a*c*c, b*c*c, a*b*c
    xch = a*b*c*c
    pch = t**(2*g+6)*(t**2+(t**2-1)*t)
    ss = graph((2*p*(xch+pch),2*t*xwall+p*pwall+2*p*diagonal),t,2*(t-1)*G)
    ns = one_axis(p*pwall,t,2*(t+1)*G)
    # Nonzero nilpotent. There are t^2 - 1 choices including the choice of P-line.
    n = t**2-1
    xch, pch = t**(2*g+4), t**(2*g+6)
    pwall, diagonal = t**6, xch
    sn = graph((2*n*(xch+pch),n*(pwall+2*diagonal)),0,2*(t-1)*G)
    nn = one_axis(n*pwall,0,2*(t+1)*G)
    assert (ss,ns,sn,nn) == (F(15*g,4)+F(15,2),F(15,16),F(g,2)+F(1,4),F(1,8))
    return ss+ns,sn+nn


finite0 = one_axis(p*t**8,t,G)
finite1 = one_axis((t**2-1)*t**6,0,G)
assert (finite0,finite1) == (F(15,4), F(1,2))
print("Finite hull at a triple point, zero and nilpotent Higgs:",finite0, finite1)
for g in range(12):
    z,n = local(g)
    extra = z+n-(finite0+finite1)*(g+F(1,4))
    assert extra == F(31,4)
    assert z-finite0*(g+F(1,4)) == F(15,2)
    if g < 4:
        print("g =",g,"zero, nilpotent, total, excess:",z,n,z+n,extra)

# Count the P-dominant chamber equation independently.
for l in (3,5,7,11):
    assert sum((a*d-b*c)%l==0 for a,b,c,d in product(range(l),repeat=4)) == l*l+(l*l-1)*l
# Explicit buildings. For each arc of strict chambers on a meridian of length 4
# that stays off the X poles, and each connected union through an X pole,
# check the Euler formula. Weak flags are incident vertices.
for l in (3,5,7):
    edges = [(1, i, j) for i in range(l+1) for j in range(4)]
    def ends(i,j):
        def v(s):
            return ('x',s) if s in (0,4) else (i,s)
        return {v(j),v(j+1)}
    def verify(chambers,empty_support=False):
        vertices = set.union(*(ends(i,j) for _,i,j in chambers))
        assert 2*len(chambers)-len(vertices) == len(chambers)-1+l*int(empty_support)
    verify(edges,True)
    for i in range(l+1):
        for start in range(4):
            for stop in range(start+1,5):
                verify([(1,i,j) for j in range(start,stop)])
    for h in range(1,4):
        verify([(1,i,j) for i in range(l+1) for j in range(h)])
print("Flag incidence and bilinear equation checks passed.")


def w(g):
    return g+F(1,4)


def added(g, length, nil):
    # g=None means a finite hull. Exactly length points of arbitrary support.
    finite = g is None
    if length == 0:
        return 1 if finite else w(g)
    if length == 1:
        return 24*(1 if finite else w(g+1))
    def at_two(j):
        return F(13,4) if finite else F(13*j,4)+F(69,16)
    if length == 2:
        return 276*(1 if finite else w(g+2))+24*at_two(g)
    assert length == 3
    triple = (finite0,finite1) if finite else local(g)
    return (comb(24,3)*(1 if finite else w(g+3)) +
            24*23*at_two(None if finite else g+1)+24*(triple[0]+nil*triple[1]))


def charge(hulls, k, nil):
    return sum(mass*added(g,k-j,nil) for j,mass,g in hulls if k>=j)


# Same earlier geometric inputs as at length two, now including even charge seven.
odd = [(3,1,0),(4,276,None),(5,48552+49128,None),(5,276,2),
       (6,4842352+3262528,None)]
even = [(4,276,None),(4,24,1),(5,48576+49152,None),(6,4841728+3261952,None),
        (6,2048,3),(7,188496768+113049600,None)]
for nil in (0,1):
    o = [charge(odd,k,nil) for k in range(3,7)]
    e = [charge(even,k,nil) for k in range(3,8)]
    d = [x-y for x,y in zip(o,e)]
    r = []
    for i,x in enumerate(e[1:]):
        r.append((x-sum(r[i-j]*d[j] for j in range(1,i+1)))/d[0])
    print("Include nonzero nilpotent:",bool(nil))
    print("  odd 3..6:",*o)
    print("  even 3..7:",*e)
    print("  D 3..6:",*d)
    print("  ratio q..q^4:",*r)
    # u = q*prod(1+q^m)^24, compute the target after the direct count.
    u = [0,1,24,300,2624]
    def mul(a,b):
        return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(5)]
    u2 = mul(u,u)
    target = [4*(306*a+98304*b+5767168*c) for a,b,c in zip(u,u2,mul(u2,u))][1:]
    print("  difference in fourth coefficient:",r[-1]-target[-1])
    assert r[:3]==target[:3]
    if nil:
        assert r == target and d == [F(1,4),0,F(3,2),0]
        assert e[-1] == 532278432
    else:
        assert r[-1]-target[-1] == 28800
print("All checks passed.")
