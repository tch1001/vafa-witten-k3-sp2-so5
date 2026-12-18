from drv import *
from run4 import PTS
from fractions import Fraction
import sys
def lagr(xs,ys,x0):
    tot=Fraction(0)
    for i,(xi,yi) in enumerate(zip(xs,ys)):
        t=Fraction(yi)
        for j,xj in enumerate(xs):
            if j!=i: t*=Fraction(x0-xj,xi-xj)
        tot+=t
    return tot
primes=[int(x) for x in sys.argv[3].split(',')]
for name in sys.argv[1].split(','):
    for seed in [int(s) for s in sys.argv[2].split(',')]:
        pt=PTS[name]().setup(seed); d=len(pt.free); ys=[];us=[]
        for p in primes:
            s,n,u=count(pt,p); assert n==p**d; ys.append(s-p**d); us.append(u)
        # correction c(p)=N(p)-p^d; fit with k points for k=2..len, report value at 1 (+1)
        fits=[str(1+lagr(primes[:k],ys[:k],1)) for k in range(2,len(primes)+1)]
        print(name,'seed',seed,'free',d,'corr',ys,'Eu fits by #primes:',fits,'punct',us,flush=True)
