"""Same strata with a symbolic form: which features hold for every form?"""
import sympy as sp, base
from base import *
Ls=sp.symbols('Lc2 Lc3 Ld2 Ld3 Le2 Le3'); Dx,Dy=sp.symbols('Dx Dy')
base.LAM=dict(zip(['c2','c3','d2','d3','e2','e3'],Ls))
b0,b1,w0,w1,p0,p1,q0,q1=sp.symbols('b0 b1 w0 w1 p0 p1 q0 q1')
b=(b0,b1); w=(w0,w1)
uD=lambda P: Dx*P[0]+Dy*P[1]        # form on colour 2 = d
def num(F):
    N,D=sp.fraction(sp.factor(sp.together(F-1))); return sp.expand(N),sp.factor(D)
def beta(a):
    o,det=chart([ev(a),ev(b),der(b,w)]); return base.l1(o)
out={}
a=(-sp.Rational(3,2)*b0,-sp.Rational(3,2)*b1); L=beta(a)
out['dbea']=num(L+uD(b)); out['daeb']=num(L+uD(a))
a=(-4*b0,-4*b1); L=beta(a); out['deb']=num(L+uD(b))
for k,(N,D) in out.items():
    P=sp.Poly(N,w0,w1); A=P.coeff_monomial(w1); B=P.coeff_monomial(w0)
    # collinear direction is w ~ b: substitute w=(b0,b1) into N to get D up to sign
    Dc=sp.factor(sp.expand(N.subs({w0:b0,w1:b1},simultaneous=True)))
    print(k,' denominator',D); print('   N at the collinear direction w=b :',Dc)
# alpha: d=P1, e=P2, P3=-2(P1+P2)
P1=(p0,p1); P2=(q0,q1); P3=(-2*(p0+q0),-2*(p1+q1))
o,det=chart([ev(P1),ev(P2),ev(P3)])
N,Dn=num(base.l1(o)+uD(P1)); print('A_de denominator',Dn)
V=(p0,p1,q0,q1); C3=sum(t for t in sp.Add.make_args(N) if sp.Poly(t,*V).total_degree()==3)
s0,s1,t0,t1=sp.symbols('s0 s1 t0 t1')
print('A_de quadratic part:',sp.factor(sp.expand(N-C3)))
print('A_de cubic on Q:',sp.factor(sp.expand(C3.subs({p0:s0*t0,p1:s1*t0,q0:s0*t1,q1:s1*t1},simultaneous=True))))
import pickle; pickle.dump({'C3':C3,'Ls':Ls,'D':(Dx,Dy)},open('ade_general.pkl','wb'))
