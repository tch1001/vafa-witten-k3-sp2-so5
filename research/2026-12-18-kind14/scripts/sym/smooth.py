# Is the cubic surface S = {C3 = 0} in P^3 smooth? Check each affine chart: gradients + C3 have no common zero.
from strata import *
import ade
C3=ade.C3; V=(p0,p1,q0,q1)
eqs=[C3]+[sp.diff(C3,v) for v in V]
for v in V:
    G=sp.groebner([e.subs(v,1) for e in eqs],*[w for w in V if w!=v],order='grevlex')
    print('chart',v,'=1: groebner basis',G.exprs if len(G.exprs)<3 else len(G.exprs))
# bad primes: the gradient ideal over Z, saturated: find primes where singular points appear, via resultants is heavy;
# instead count singular F_p-points of S directly for small primes.
import itertools
def singcount(p):
    f=sp.lambdify(V,[e for e in eqs],'math'); n=0
    for v in itertools.product(range(p),repeat=4):
        if v==(0,0,0,0): continue
        # projective normalisation: first nonzero coordinate = 1
        fi=next(i for i in range(4) if v[i]); 
        if v[fi]!=1: continue
        if all(int(val)%p==0 for val in f(*v)): n+=1
    return n
print('singular F_p points:',{p:singcount(p) for p in (5,7,11,13,17,19,23,29)})
