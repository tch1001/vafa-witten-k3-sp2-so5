import sys, subprocess, random, time, os
from fractions import Fraction
from concurrent.futures import ThreadPoolExecutor
from cl import Point, chart, interp_at_1
SH={(1,):0,(2,):1,(1,1):2,(3,):3,(1,1,1):4,(2,1):5,(4,):6,(1,1,1,1):7,(3,1):8,(2,2):9}
NAMES={0:['x0','y0'],1:['a1','a0','b1','b0'],2:['a1','a0','b1','b0'],3:['a2','a1','a0','b2','b1','b0'],4:['a2','a1','a0','b2','b1','b0'],5:['c2','c3','d2','d3','e2','e3'],
       6:['a3','a2','a1','a0','b3','b2','b1','b0'],7:['a3','a2','a1','a0','b3','b2','b1','b0'],8:['a1','a2','a3','b1','b2','b3','g2','g3'],9:['al0','al1','al2','be0','be1','be2']}
EXE=os.path.join(os.path.dirname(os.path.abspath(__file__)),os.environ.get('CLEXE','cl5f'))
def spec(pt):
    cols=pt.cols; slot={c:i for i,(c,_) in enumerate(cols)}
    live=list(pt.wt)
    lines=[str(len(cols))]+[f'{c} {SH[tuple(l)]}' for c,l in cols]
    lines.append(str(len(live)))
    for (c,nm) in live: lines.append(f'{slot[c]} {NAMES[SH[dict(cols)[c]]].index(nm)}')
    lines.append(f'{live.index(pt.vx)} {live.index(pt.vy)} {live.index(pt.vl)}')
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
def run(pt,primes,seed=1,log=print):
    pt.setup(seed); d=len(pt.free); xs=[];ys=[];zs=[]; t=time.time()
    for p in primes:
        s,n,u=count(pt,p); xs.append(p); ys.append(s); zs.append(u)
        log(f'  {pt.name} seed {seed} p={p}: pts {n} known-sum {s} punctual {u} ({time.time()-t:.0f}s)')
    k=d+1
    a=interp_at_1(xs[:k],ys[:k]); b=interp_at_1(xs[-k:],ys[-k:]) if len(xs)>k else None
    ua=interp_at_1(xs[:k],zs[:k]); ub=interp_at_1(xs[-k:],zs[-k:]) if len(xs)>k else None
    return d,a,b,ua,ub
