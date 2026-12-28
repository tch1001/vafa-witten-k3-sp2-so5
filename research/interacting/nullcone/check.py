"""Enumerate weight supports and isotropic flags in the conditional two-torus chart."""
from itertools import product
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError('Enable assertions.')

# The two signed axes are the two orthogonal multiplicity spaces.
roots = [(2,0),(0,2),(1,1),(1,-1)]
rays = [w for w in product((-1,0,1), repeat=2) if any(w)]
chambers = [(a,b) for a in (-2,-1,1,2) for b in (-2,-1,1,2) if abs(a)!=abs(b)]


def dot(v,w):
    return v[0]*w[0]+v[1]*w[1]


def support_data():
    data = {}
    for twist in product((1,-1),repeat=2):
        def act(w):
            return tuple(i*j for i,j in zip(twist,w))
        data[twist] = []
        for signs in product((-1,0,1),repeat=4):
            supp = {(s*a,s*b) for s,(a,b) in zip(signs,roots) if s}
            if {act(w) for w in supp} != supp:
                continue
            ok = [z for z in chambers if all(dot(z,w)>0 for w in supp)]
            if not ok:
                continue
            first = sum(act(z)==z and all(dot(z,w)>=0 for w in supp) for z in rays)
            second = sum(act(z)==z for z in ok)
            # Nonzero vectors on a Frobenius orbit of d weights yield t^(dm)-1.
            orbits = []
            todo = set(supp)
            while todo:
                w = todo.pop()
                group = {w,act(w)}
                todo -= group
                i = next(i for i,r in enumerate(roots) if r==w or r==(-w[0],-w[1]))
                orbits.append((i,len(group)))
            data[twist].append((orbits,first,second,2-min(2,len(supp))))
    return data


def coefficients(twist,g,t,with_higgs=False):
    dims = [2*g,2,2,2]
    total = [0,0,0]
    for orb,i,j,h in data[twist]:
        count = t**h if with_higgs else 1
        for index,d in orb:
            count *= t**(d*dims[index])-1
        for k,m in enumerate((1,i,j)):
            total[k] += m*count
    return tuple(total)


def rational_rows(twist,g,t):
    a,b,c = t**(2*g),t**2,t**2
    A,R = a*b*c*c,a*c*c+b*c*c+2*a*b*c
    if twist == (1,1):
        return (8*A-2*R+1,16*A-2*R,8*A)
    if twist == (-1,-1):
        return (1,0,0)
    m = (a if twist[0] == 1 else b)*c*c
    return (2*m-1,2*m,0)


def residue(twist,g,with_higgs=False):
    """Expand each support to the pole order instead of fitting a rational function."""
    j = twist.count(1)
    p = [F(0)]*(j+1)
    for orb,n1,n2,h in data[twist]:
        # Coefficients in (t-1) with t=1+(t-1).
        term = [F(comb(h if with_higgs else 0,k)) for k in range(j+1)]
        for index,d in orb:
            m = d*[2*g,2,2,2][index]
            term = [sum(term[k-i]*comb(m,i) for i in range(1,k+1)) for k in range(j+1)]
        for k in range(j+1):
            p[k] += (1-F(n1,2)+F(3*n2,8))*term[k]
    assert not any(p[:-1])
    return p[-1]/(4*2**(2-j))


data = support_data()
for g in range(9):
    for twist in data:
        for t in (3,5,7,11):
            assert coefficients(twist,g,t) == rational_rows(twist,g,t)
    weights = [residue(twist,g) for twist in data]
    assert weights == [residue(twist,g,True) for twist in data]
    assert sum(weights) == F(13*g,4)+F(69,16)
    if g < 4:
        print("g =",g,"split, two mixed, nonsplit, total:", *weights,sum(weights))


def line(m):
    # (2t^m - 1 - t^m)/(2(t-1)) + 1/(2(t+1))
    return F(m,2)+F(1,4)


A = [F(1,4),276+24*F(5,4),48576+49152,4841728+3261952+2048*F(13,4)]
raw = json.loads((Path(__file__).resolve().parents[2] /
    '2026-12-18-stable-growth/output/stable_bundles.json').read_text())
assert [raw['S']['odd']['5'],raw['S']['even']['5'],raw['S']['even']['6']] == [48552,48576,4841728]
p = comb(24,2)
# direct assembly by the number and type of shifted points
o3 = line(0)
o4 = 276 + 24*line(2)
o5 = 48552+49128+276*line(4) + 276*24 + p*line(4) + 24*sum(residue(t,0) for t in data)
e4 = A[1]
e5 = A[2] + 276*24 + 24*24*line(4)
e6 = A[3] + A[2]*24 + p*(276+24*line(6)) + 24*(276*line(6)+24*sum(residue(t,1) for t in data))
assert [o3,o4,o5] == [F(1,4),306,F(211299,2)]
assert [e4,e5,e6] == [306,105648,10579396]
print('odd 3..5:',o3,o4,o5)
print('even 4..6:',e4,e5,e6)
d3,d4,d5 = o3,o4-e4,o5-e5
r1 = e4/d3
r2 = (e5-r1*d4)/d3
r3 = (e6-r1*d5-r2*d4)/d3
print('D 3..5:',d3,d4,d5)
print('e/D 1..3:',r1,r2,r3)
# Independent Euler product expansion of the spatial block.
u = [1,24,comb(24,2)+24]
target = [4*306,4*(306*u[1]+98304),4*(306*u[2]+2*u[1]*98304+5767168)]
assert [r1,r2,r3] == target
assert o5 - F(6,4) == 105648 and e6-6*e4 == 10577560
assert 276 + 24*line(4) == 330 and 330-6 == 324
print('Nonzero rank-two two-point check:', 276+24*line(4), 'after removing 6:',324)
print('All finite chart and series comparisons passed.')
