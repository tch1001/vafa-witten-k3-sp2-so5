"""Kind 9 with a symbolic form L on colour 3 (6 coefficients). E^ij: unordered pairs (x, u=y1+y2, w=(y1-y2)^2)."""
import sympy as sp
import base
from base import chart, ev, der
X,y1,y2,bb,s,U,V=sp.symbols('x y1 y2 beta s u v')
Ls=sp.symbols('Lc2 Lc3 Ld2 Ld3 Le2 Le3'); names=['c2','c3','d2','d3','e2','e3']
def l1(o): return sp.together(sum(Lk*o[k] for Lk,k in zip(Ls,names)))
Pi=(X,y1); Pj=(X,y2); Pk=(-4*X,-2*(y1+y2))
o,det=chart([ev(Pi),ev(Pj),ev(Pk)]); L=sp.factor(sp.together(l1(o)-1))
N,D=sp.fraction(L); print('E^ij det',det,' denominator',sp.factor(D))
N=sp.expand(N.subs({y1:(U+V)/2,y2:(U-V)/2}))
print('numerator in x,u,v:',sp.collect(N,[X,U,V]))
print('odd in v?',sp.expand(N-N.subs(V,-V)))
N0=sp.factor(N.subs(X,0)); print('numerator at x=0:',N0)
b=(0,bb); a=(0,-sp.Rational(3,2)*bb)
o,det=chart([ev(a),ev(b),der(b,(1,s))]); print('E^ab det',det,' l1 =',sp.factor(l1(o)))
