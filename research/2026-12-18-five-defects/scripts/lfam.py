"""Genericity probe: weigh a kind with linear forms drawn from different coordinate families.
A family is a set of colours whose weight-one coordinates may enter l (the solved trace variables never do)."""
import sys, random
from fractions import Fraction
import drv, drv2
from kinds import K5
from drv2 import lagr
def setup_family(pt, seed, cols, ispec):
    rnd=random.Random(seed); live=list(pt.wt)
    if ispec: vx,vy,vl,inner=ispec
    else:
        pt.setup(seed); vx,vy=pt.vx,pt.vy; inner=None
    w1=[v for v in live if pt.wt[v]==1 and v[0] in cols and v not in (vx,vy)]
    if ispec and vl not in w1: return None
    if not ispec: vl=w1[0] if w1 else None
    if vl is None: return None
    pt.vx,pt.vy=vx,vy; pt.lcoef={v:rnd.randrange(1,7) for v in w1}; pt.vl=vl; pt.inner=inner
    pt.free=[v for v in live if v not in (vx,vy,vl)]
    return pt
if __name__=='__main__':
    name=sys.argv[1]; primes=[int(x) for x in sys.argv[2].split(',')]
    n,model,f,ispec=K5[name]
    cols_all=sorted({c for c,_ in f().cols})
    fams=[tuple(cols_all)]+[tuple(c for c in cols_all if c!=x) for x in cols_all]+[(x,) for x in cols_all]
    for fam in fams:
        for seed in (11,12):
            pt=setup_family(f(),seed,fam,ispec)
            if pt is None: continue
            cnt=drv2.count if ispec else drv.count
            cs=[]; ok=True
            for p in primes:
                if any(a%p==0 for a in pt.lcoef.values()): ok=False; break
                s,npts,u=cnt(pt,p); cs.append(s+u-p**len(pt.free))
            if not ok: continue
            fits=[str(1+lagr(primes[:k],cs[:k],1)) for k in range(len(primes)-1,len(primes)+1)]
            print(name,'family',fam,'seed',seed,'l',{f'{c}:{v}':a for (c,v),a in pt.lcoef.items()},'Eu(placeholder) last fits',fits,flush=True)
