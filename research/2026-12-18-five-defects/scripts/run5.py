import sys, time, os
from fractions import Fraction
import drv, drv2
from kinds import K5
def lagr(xs,ys,x0):
    tot=Fraction(0)
    for i,(xi,yi) in enumerate(zip(xs,ys)):
        t=Fraction(yi)
        for j,xj in enumerate(xs):
            if j!=i: t*=Fraction(x0-xj,xi-xj)
        tot+=t
    return tot
name=sys.argv[1]; seed=int(sys.argv[2]); primes=[int(x) for x in sys.argv[3].split(',')]
mode=sys.argv[4] if len(sys.argv)>4 else 'auto'
n,model,f,ispec=K5[name]; pt=f()
if ispec is not None and mode!='f':
    drv2.setup2(pt,seed,*ispec); cnt=drv2.count; how='inner'
else:
    pt.setup(seed); cnt=drv.count; how='brute'
if os.environ.get('LSET'):
    for kv in os.environ['LSET'].split(','):
        k,v=kv.split('='); c,nm=k.split(':'); key=(int(c),nm); assert key in pt.lcoef, key; pt.lcoef[key]=int(v)
d=len(pt.free); cs=[]; us=[]; t=time.time(); SIG={}
import punct5
print(name,pt.name,'seed',seed,how,'free',d,'l',{f'{c}:{v}':a for (c,v),a in pt.lcoef.items()},'solved',pt.vx,pt.vy,pt.vl,flush=True)
for p in primes:
    assert all(a%p for a in pt.lcoef.values())
    s,npts,u=cnt(pt,p); assert npts==p**d
    PL=(drv2.PTL if how=='inner' else drv.PTL); cols=[c for c,_ in pt.cols]
    from collections import Counter
    sc=Counter(punct5.signature(punct5.parse(l),cols,p) for l in PL); assert sum(sc.values())==u
    for k in sc: SIG.setdefault(k,{})[p]=sc[k]
    cs.append(s+u-p**d); us.append(u)   # punctual points counted with placeholder weight 1
    print(f'  p={p} corr {cs[-1]} punct {u} ({time.time()-t:.0f}s)',flush=True)
fits=[str(1+lagr(primes[:k],cs[:k],1)) for k in range(2,len(primes)+1)]
pf=[str(lagr(primes[:k],us[:k],1)) for k in range(1,len(primes)+1)]
for k,v in SIG.items():
    ys=[v.get(p,0) for p in primes]; print('  punctual type',k,'counts',ys,'chi fits',[str(lagr(primes[:j],ys[:j],1)) for j in range(1,len(primes)+1)])
print(name,'RESULT Eu(placeholder punct=1) fits by #primes',fits,'| punctual chi fits',pf,'| model',model,flush=True)
