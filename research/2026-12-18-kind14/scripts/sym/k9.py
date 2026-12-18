"""Kind 9 = ((),(1,1),(),(2,1)): colour 1 = vertical pair (b1 = 0 slice) centred at c = -sigma3/2, colour 3 in U_(2,1).
Form only on colour 3: l1 with the same coefficients as kind 14's colour 1. Two strata need explicit work."""
from base import *
X_,y1,y2,bb,s=sp.symbols('x y1 y2 beta s')
# E^{ij}: colour-1 points at P_i=(x,y1), P_j=(x,y2); colour-3 third point P_k=-2(P_i+P_j)
Pi=(X_,y1); Pj=(X_,y2); Pk=(-4*X_,-2*(y1+y2))
o,det=chart([ev(Pi),ev(Pj),ev(Pk)]); L=l1(o)
N,D=sp.fraction(sp.factor(sp.together(L-1))); N3=sum(t for t in sp.Add.make_args(sp.expand(N)) if sp.Poly(t,X_,y1,y2).total_degree()==3)
print('E^ij: det',det,' l1-1 =',sp.factor(N),'/',D); print('   cubic part',sp.factor(N3))
# E^ab: colour-3 double point at b=(0,beta) with tangent (1,s), single point a=(0,-3 beta/2)
b=(0,bb); a=(0,-sp.Rational(3,2)*bb)
o,det=chart([ev(a),ev(b),der(b,(1,s))]); L=sp.factor(l1(o)); print('E^ab: det',det,' l1 =',L)
