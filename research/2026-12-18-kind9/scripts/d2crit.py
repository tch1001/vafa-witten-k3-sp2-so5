"""Kind 9, stratum D2 (type r01 r22): colour 1 vertical double point at P, colour 3 = double point at P with
direction (1,s) [or vertical (0,1)] plus a single point at -4P (centre of mass).  Form: symbolic weight-1 form on colour 3.
Critical points of l restricted to the stratum, and the locus of forms that have one."""
import sympy as sp
from base import chart, ev, der
X,Y,s=sp.symbols('x y s')
Ls=sp.symbols('Lc2 Lc3 Ld2 Ld3 Le2 Le3'); names=['c2','c3','d2','d3','e2','e3']
def l1(o): return sp.factor(sp.together(sum(Lk*o[k] for Lk,k in zip(Ls,names))))
P=(X,Y); Pk=(-4*X,-4*Y)
for tag,w in (('slope s',(1,s)),('vertical',(0,1))):
    o,det=chart([ev(Pk),ev(P),der(P,w)]); f=l1(o)
    print('D2',tag,' det',det,'\n   l =',f)
    vs=[X,Y]+([s] if tag=='slope s' else [])
    N,D=sp.fraction(sp.together(f))
    grad=[sp.factor(sp.together(sp.diff(f,v))) for v in vs]
    print('   grad numerators:',[sp.factor(sp.fraction(g)[0]) for g in grad])
