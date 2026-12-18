"""usage: fitcorr.py out/alt.TAG.json [skip,primes]  -> Eu fits 1+corr(1) with growing prime sets (no punctual correction)"""
import json,sys
from fractions import Fraction as F
d={int(k):v for k,v in json.load(open(sys.argv[1])).items()}
skip=[int(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 and sys.argv[2] else []
ps=[p for p in sorted(d) if p not in skip]
def lagr(xs,ys,x0):
    t=F(0)
    for i,(xi,yi) in enumerate(zip(xs,ys)):
        u=F(yi)
        for j,xj in enumerate(xs):
            if j!=i: u*=F(x0-xj,xi-xj)
        t+=u
    return t
c=[d[p]['corr'] for p in ps]; pun=[sum(d[p]['punct'].values()) for p in ps]
print('primes',ps,'corr',c,'punct',pun)
print('1+corr(1) fits',[str(1+lagr(ps[:j],c[:j],1)) for j in range(2,len(ps)+1)])
if any(pun): print('chi(punct) fits',[str(lagr(ps[:j],pun[:j],1)) for j in range(2,len(ps)+1)])
