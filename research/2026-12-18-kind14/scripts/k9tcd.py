import sys, os, subprocess, json, collections
from concurrent.futures import ThreadPoolExecutor
import drv
from kinds import K5
from tcount_canon import canon
primes=[int(x) for x in sys.argv[1].split(',')]
n,model,f,ispec=K5['k9']; pt=f(); pt.setup(1); pt.lcoef.update({(3,'c2'):6,(3,'c3'):6,(3,'d2'):5,(3,'d3'):13,(3,'e2'):1,(3,'e3'):5})
print(pt.lcoef, pt.vx, pt.vy, pt.vl)
sp=drv.spec(pt); EXE='./cl5td'
res={}
try: res={int(k):v for k,v in json.load(open('out/k9.types.delta.json')).items()}
except Exception: pass
for p in primes:
    def one(r):
        pr=subprocess.run([EXE],input=f'{p} 4 {r}\n'+sp,capture_output=True,text=True,env=dict(os.environ,TDUMP='1'))
        if pr.returncode: raise RuntimeError(pr.stderr[-500:])
        c=collections.Counter(canon(l[2:].strip()) for l in pr.stderr.splitlines() if l.startswith('T '))
        return c,[int(x) for x in pr.stdout.split()]
    with ThreadPoolExecutor(4) as ex: rs=list(ex.map(one,range(4)))
    tot=collections.Counter()
    for c,_ in rs: tot.update(c)
    res[p]=dict(tot); s=[sum(r[1][i] for r in rs) for i in range(3)]
    print(p,'corr',s[0]+s[2]-p**len(pt.free),'raw',s,len(tot),flush=True)
    json.dump({str(k):v for k,v in res.items()},open('out/k9.types.delta.json','w'),indent=0)
