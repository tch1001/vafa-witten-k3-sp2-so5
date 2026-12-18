import sys, time
from su2 import *
from fit import *
k=int(sys.argv[1]); tau=[int(x) for x in sys.argv[2].split(',')]; primes=[int(x) for x in sys.argv[3:]]
vals={}
for p in primes:
    t=time.time(); G,nil,ss=su2_classes(p); vals[p]=[f_full(p,2,k,tau,Phi) for Phi,_ in nil]; print(p,vals[p],round(time.time()-t,1),flush=True)
polys=[fit_poly([(p,vals[p][i]) for p in primes])[0] for i in range(3)]
print(polys)
R=(polys[0]+(q**2-1)/2*(polys[1]+polys[2]))/(q*(q**2-1))
print(sp.factor(R), sp.limit(R,q,1))
