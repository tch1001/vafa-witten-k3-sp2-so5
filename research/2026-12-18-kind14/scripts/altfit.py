import json,sys
from fractions import Fraction
d={int(k):v for k,v in json.load(open(sys.argv[1])).items()}
skip=[int(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 and sys.argv[2] else []
ps=[p for p in sorted(d) if p not in skip]
def lagr(xs,ys,x0):
    t=Fraction(0)
    for i,(xi,yi) in enumerate(zip(xs,ys)):
        u=Fraction(yi)
        for j,xj in enumerate(xs):
            if j!=i: u*=Fraction(x0-xj,xi-xj)
        t+=u
    return t
types=sorted(set(k for p in ps for k in d[p]['types']))
tot=Fraction(0)
for k in types:
    c=[d[p]['types'].get(k,0) for p in ps]; f=[lagr(ps[:j],c[:j],1) for j in range(1,len(ps)+1)]
    w=int(k.split()[-2]); print(f'{k:28s} w{w}',c,'fits',[str(x) for x in f])
c=[d[p]['corr'] for p in ps]
print('corr',c,'Eu fits',[str(1+lagr(ps[:j],c[:j],1)) for j in range(2,len(ps)+1)])
