import json, sys, itertools
from fractions import Fraction as F
def lag(xs,ys,x0):
    t=F(0)
    for i,(xi,yi) in enumerate(zip(xs,ys)):
        a=F(yi)
        for j,xj in enumerate(xs):
            if j!=i: a*=F(x0-xj,xi-xj)
        t+=a
    return t
def robust(P,ys,maxout=2):
    n=len(P)
    for D in range(0,n-1):
        best=None
        for S in itertools.combinations(range(n),D+1):
            xs=[P[i] for i in S]; vs=[ys[i] for i in S]
            agree=[i for i in range(n) if lag(xs,vs,P[i])==ys[i]]
            if len(agree)>=max(D+2,n-maxout):
                if best is None or len(agree)>len(best[0]): best=(agree,lag(xs,vs,1))
        if best: return D,best[1],[P[i] for i in range(n) if i not in best[0]]
    return None
if __name__=='__main__':
    d=json.load(open(sys.argv[1])); P=sorted(int(p) for p in d)
    keys=set(k for p in P for k in d[str(p)]); tot=F(0); ok=True
    for k in sorted(keys,key=lambda k:-d[str(P[-1])].get(k,0)):
        ys=[d[str(p)].get(k,0) for p in P]; r=robust(P,ys)
        w=int(k.split()[-2]); pu=int(k.split()[-1])
        print(f'{k:34s} deg/chi/outliers',r)
        if r is None: ok=False; continue
        if not pu: tot+=(w-1)*r[1]
        else: print('  punctual chi',r[1])
    print('primes',P,'sum (w-1)chi over non-punctual types',tot,'all fitted',ok)
