from strata import *
N,D=R['A_de (d=P1, e=P2, P3=-2(P1+P2)): F=l1+4u(P1)']
V=(p0,p1,q0,q1)
C=sp.expand(sp.Poly(N,*V).as_expr()); C3=sum(t for t in C.as_ordered_terms() if sp.Poly(t,*V).total_degree()==3)
C2=sp.expand(C-C3); print('quadratic part:',sp.factor(C2)); print('cubic C3:',C3)
s0,s1,t0,t1=sp.symbols('s0 s1 t0 t1')
onQ=sp.factor(C3.subs({p0:s0*t0,p1:s1*t0,q0:s0*t1,q1:s1*t1},simultaneous=True)); print('C3 on Q (P1=t0 s, P2=t1 s):',onQ)
# singular points of the cubic surface S={C3=0}
grads=[sp.diff(C3,v) for v in V]
G=sp.groebner(grads,*V,order='grevlex'); print('singular locus ideal (grevlex basis size)',len(G.exprs))
print('is S smooth (ideal of gradients irrelevant)? dims:',[sp.Poly(g,*V).total_degree() for g in G.exprs][:10])
