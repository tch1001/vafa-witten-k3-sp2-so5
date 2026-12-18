from strata import *
import itertools
X,Y=b0,b1
def analyse(name,N,Dn):
    # N linear in w: N = w1*A + w0*B ; collinear: b1*w0 - b0*w1 = 0
    P=sp.Poly(sp.expand(N),w0,w1); A=P.coeff_monomial(w1); B=P.coeff_monomial(w0)
    Dc=sp.expand(b1*A+b0*B)
    print('==',name); print('  A =',sp.factor(A)); print('  B =',sp.factor(B)); print('  D = b1 A + b0 B =',sp.factor(Dc))
    G=sp.groebner([A,B],b0,b1,order='lex'); print('  groebner(A,B):',[sp.factor(g) for g in G.exprs])
    return A,B,Dc
for nm,(N,Dn) in R.items(): analyse(nm,N,Dn)
