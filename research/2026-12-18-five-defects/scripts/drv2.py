import sys, subprocess, random, time, os
from fractions import Fraction
from concurrent.futures import ThreadPoolExecutor
from drv import SH, NAMES
EXE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'cl5i')
def setup2(pt, seed, vx, vy, vl, inner):
    """same form recipe as cl.Point.setup (random coefficients 1..6 on weight-one coordinates other than the two trace-solved ones), with chosen solved and inner variables"""
    rnd=random.Random(seed); live=list(pt.wt)
    w1=[v for v in live if pt.wt[v]==1 and (pt.ltypes is None or pt.ch[v] in pt.ltypes)]
    pt.vx,pt.vy=vx,vy
    lcand=[v for v in w1 if v not in (vx,vy)]
    vals_=rnd.sample(range(1,7),min(6,len(lcand)))+[rnd.randrange(1,7) for _ in range(max(0,len(lcand)-6))]
    pt.lcoef=dict(zip(lcand,vals_)); pt.vl=vl; pt.inner=inner
    assert vl in pt.lcoef and inner in live
    pt.free=[v for v in live if v not in (vx,vy,vl)]
    return pt
def spec(pt):
    cols=pt.cols; slot={c:i for i,(c,_) in enumerate(cols)}; live=list(pt.wt)
    lines=[str(len(cols))]+[f'{c} {SH[tuple(l)]}' for c,l in cols]+[str(len(live))]
    for (c,nm) in live: lines.append(f'{slot[c]} {NAMES[SH[dict(cols)[c]]].index(nm)}')
    lines.append(f'{live.index(pt.vx)} {live.index(pt.vy)} {live.index(pt.vl)} {live.index(pt.inner)}')
    lines.append(' '.join(str(pt.lcoef.get(v,0)) for v in live))
    return '\n'.join(lines)+'\n'
PTL=[]
def count(pt,p,nch=4):
    sp=spec(pt)
    def one(r):
        out=subprocess.run([EXE],input=f'{p} {nch} {r}\n'+sp,capture_output=True,text=True,env=dict(os.environ,PDUMP='1'))
        if out.returncode: raise RuntimeError(out.stderr)
        return [int(x) for x in out.stdout.split()]+[[l for l in out.stderr.splitlines() if l.startswith('PT')]]
    with ThreadPoolExecutor(nch) as ex: res=list(ex.map(one,range(nch)))
    PTL.clear(); [PTL.extend(r[3]) for r in res]
    return [sum(r[i] for r in res) for i in range(3)]
def lagr(xs,ys,x0):
    tot=Fraction(0)
    for i,(xi,yi) in enumerate(zip(xs,ys)):
        t=Fraction(yi)
        for j,xj in enumerate(xs):
            if j!=i: t*=Fraction(x0-xj,xi-xj)
        tot+=t
    return tot
def run(pt,primes,log=None):
    d=len(pt.free); cs=[];us=[]; t=time.time()
    for p in primes:
        s,n,u=count(pt,p); assert n==p**d,(n,p,d); cs.append(s+u*0-p**d+u); us.append(u)  # punctual points counted with weight 0 here; add back as weight-1 placeholder below
        if log: log(f'  p={p} corr {cs[-1]} punct {u} ({time.time()-t:.0f}s)')
    # cs: N(p) - p^d where punctual points carry weight 1 (placeholder); true Eu = fit + sum over punctual of (w_punct - 1)
    fits=[1+lagr(primes[:k],cs[:k],1) for k in range(2,len(primes)+1)]
    pf=[lagr(primes[:k],us[:k],1) for k in range(1,len(primes)+1)]
    return d,cs,fits,us,pf
