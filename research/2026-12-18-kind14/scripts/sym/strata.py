from base import *
b0,b1,w0,w1,p0,p1,q0,q1=sp.symbols('b0 b1 w0 w1 p0 p1 q0 q1')
R={}
def report(name,F,extra=()):
    N,D=sp.fraction(sp.factor(sp.together(F-1)))
    print(name); print('   F-1 numerator :',sp.factor(N)); print('   denominator   :',sp.factor(D))
    R[name]=(N,D); return N,D
# beta strata: double point at b, direction w=(w0,w1), single point at a
b=(b0,b1); w=(w0,w1)
def beta(a):
    o,det=chart([ev(a),ev(b),der(b,w)]); return l1(o),det
# d=b, e=a : a=-3b/2, F = l1+4u_b
a=(-sp.Rational(3,2)*b0,-sp.Rational(3,2)*b1); L,det=beta(a); print('det',det)
report('dbea (d at double point b, e at a, a=-3b/2): F=l1+4u(b)', L+4*u(b))
report('daeb (d at a, e at double point b, a=-3b/2): F=l1+4u(a)', L+4*u(a))
a=(-4*b0,-4*b1); L,det=beta(a); print('det',det)
report('deb (d=e at double point b, a=-4b): F=l1+4u(b)', L+4*u(b))
# alpha: d=P1, e=P2, P3=-2(P1+P2)
P1=(p0,p1); P2=(q0,q1); P3=(-2*(p0+q0),-2*(p1+q1))
o,det=chart([ev(P1),ev(P2),ev(P3)]); print('det',det)
report('A_de (d=P1, e=P2, P3=-2(P1+P2)): F=l1+4u(P1)', l1(o)+4*u(P1))
