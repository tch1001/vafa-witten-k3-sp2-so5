"""Kind 9 = ((),(1,1),(),(2,1)) on the (1,1) slice (b1 = 0, traces = 0).  Colour 1 = vertical pair A+- = c +- (0,r),
c = -sigma3/2 (sigma3 = sum of colour-3 box positions).  Colour 3 = three boxes in the Haiman chart U_(2,1).
The weight-1 form l acts on colour 3's six chart coordinates c2,c3,d2,d3,e2,e3 with symbolic coefficients Lc2..Le3.
For every collision stratum (and the tangency sub-strata), this file gives a parametrisation and l restricted to it,
as a rational function f(params).  Used by crit9.py."""
import sympy as sp
from base import chart, ev, der
x,y,r,p,q,s,k=sp.symbols('x y r p q s k')
Ls=sp.symbols('Lc2 Lc3 Ld2 Ld3 Le2 Le3'); names=['c2','c3','d2','d3','e2','e3']
def l1(o): return sp.together(sum(Lk*o[k_] for Lk,k_ in zip(Ls,names)))
def add(P,Q,a=1): return (P[0]+a*Q[0],P[1]+a*Q[1])
def sc(a,P): return (a*P[0],a*P[1])
# curvilinear triple along g(t) = Q + t w + t^2 v : functionals f(Q), D_w f(Q), (1/2) D_w^2 f(Q) + D_v f(Q)
X_,Y_=sp.symbols('x y')   # base.py's polynomial variables
def sec(Q,w,v):
    def F(f):
        f=sp.sympify(f); fx,fy=sp.diff(f,X_),sp.diff(f,Y_)
        h=sp.Rational(1,2)*(w[0]**2*sp.diff(f,X_,2)+2*w[0]*w[1]*sp.diff(f,X_,Y_)+w[1]**2*sp.diff(f,Y_,2))+v[0]*fx+v[1]*fy
        return h.subs({X_:Q[0],Y_:Q[1]},simultaneous=True)
    return F
def fat(Q): return [ev(Q),der(Q,(1,0)),der(Q,(0,1))]
c=(x,y); Ap=add(c,(0,r)); Am=add(c,(0,-r))
S={}
# E^ij (r01 r11 r11): colour-3 boxes at A+, A-, and at -4c
S['Eij']=([ev(Ap),ev(Am),ev(sc(-4,c))],[x,y,r],[])
# E^ab (r11 r12): single at A+, double at A- with direction (1,s) or (0,1); trace forces c=(0,r/5)
cab=(0,r/5); Apb=add(cab,(0,r)); Amb=add(cab,(0,-r))
S['Eab']=([ev(Apb),ev(Amb),der(Amb,(1,s))],[r],[s])
S['Eab_v']=([ev(Apb),ev(Amb),der(Amb,(0,1))],[r],[])
# S1 (r10 r11 + two more colour-3 boxes): box at A+, free box Q2=(p,q), Q3 = -2c - A+ - Q2
Q2=(p,q); Q3=add(add(sc(-2,c),Ap,-1),Q2,-1)
S['S1']=([ev(Ap),ev(Q2),ev(Q3)],[x,y,r,p,q],[])
# S1 with Q2=Q3 a double point P=(-2c-A+)/2, direction (1,s) / (0,1)   (type r02 r10 r11)
P=sc(sp.Rational(1,2),add(sc(-2,c),Ap,-1))
S['S1d']=([ev(Ap),ev(P),der(P,(1,s))],[x,y,r],[s])
S['S1d_v']=([ev(Ap),ev(P),der(P,(0,1))],[x,y,r],[])
# D1 (r21 + two): colour 1 double at c (r=0), box at c, Q2 free, Q3 = -3c - Q2
Q3d=add(sc(-3,c),Q2,-1)
S['D1']=([ev(c),ev(Q2),ev(Q3d)],[x,y,p,q],[])
P=sc(sp.Rational(-3,2),c)
S['D1d']=([ev(c),ev(P),der(P,(1,s))],[x,y],[s])
S['D1d_v']=([ev(c),ev(P),der(P,(0,1))],[x,y],[])
# S2 (r01 r10 r12): double at A+ direction (1,s) / (0,1) [vertical = towards A-], single at -2c-2A+
Q3s=add(sc(-2,c),Ap,-2)
S['S2']=([ev(Ap),der(Ap,(1,s)),ev(Q3s)],[x,y,r],[s])
S['S2_v']=([ev(Ap),der(Ap,(0,1)),ev(Q3s)],[x,y,r],[])
# D2 (r01 r22): colour 1 double at c, colour-3 double at c direction (1,s) / vertical, single at -4c
S['D2']=([ev(sc(-4,c)),ev(c),der(c,(1,s))],[x,y],[s])
S['D2_v']=([ev(sc(-4,c)),ev(c),der(c,(0,1))],[x,y],[])
# S3 (r10 r13): colour-3 triple at A+, trace forces c=(0,-3r/5); curvilinear (direction (1,s), curvature k) / vertical / fat m^2
c3=(0,-3*r/5); Ap3=add(c3,(0,r))
S['S3']=([ev(Ap3),der(Ap3,(1,s)),sec(Ap3,(1,s),(0,k))],[r,k],[s])   # k has weight 1 like r
S['S3_v']=([ev(Ap3),der(Ap3,(0,1)),sec(Ap3,(0,1),(k,0))],[r,k],[])
S['S3_fat']=(fat(Ap3),[r],[])
# P (r23): everything at the origin, colour 3 curvilinear: direction (1,s), curvature k  /  vertical
O=(0,0)
S['P']=([ev(O),der(O,(1,s)),sec(O,(1,s),(0,k))],[k],[s])
S['P_v']=([ev(O),der(O,(0,1)),sec(O,(0,1),(k,0))],[k],[])
def restrict(name):
    funcs,w1,w0=S[name]
    try: o,det=chart(funcs)
    except Exception: return None,0,w1,w0      # the three functionals are dependent on 1,x,y: not in the chart U_(2,1)
    return sp.factor(l1(o)),sp.factor(det),w1,w0
if __name__=='__main__':
    for nm in S:
        f,det,w1,w0=restrict(nm); print(nm,' det',det,'\n   l =',f)
