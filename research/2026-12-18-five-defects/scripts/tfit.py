import json, sys
from fractions import Fraction as F
d=json.load(open(sys.argv[1])); P=sorted(int(p) for p in d)
skip=[int(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 else []
P=[p for p in P if p not in skip]
keys=set(k for p in P for k in d[str(p)])
def lag(xs,ys,x0):
    t=F(0)
    for i,(xi,yi) in enumerate(zip(xs,ys)):
        a=F(yi)
        for j,xj in enumerate(xs):
            if j!=i: a*=F(x0-xj,xi-xj)
        t+=a
    return t
for k in sorted(keys,key=lambda k:-d[str(P[-1])].get(k,0)):
    ys=[d[str(p)].get(k,0) for p in P]
    print(f'{k:34s}',ys,[str(lag(P[-j:],ys[-j:],1)) for j in range(2,len(P)+1)])
