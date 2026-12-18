"""Kind 9 with another cocharacter: per-type counts. usage: k9alt.py primes w1 w2 zero(comma list c:name) seed tag"""
import sys, os, subprocess, json, collections
from concurrent.futures import ThreadPoolExecutor
import drv
from cl import Point
from tcount_canon import canon
primes=[int(x) for x in sys.argv[1].split(',')]; w12=(int(sys.argv[2]),int(sys.argv[3]))
zero=[(int(z.split(':')[0]),z.split(':')[1]) for z in sys.argv[4].split(',')]; seed=int(sys.argv[5]); tag=sys.argv[6]
pt=Point('k9alt',((),(1,1),(),(2,1)),w12,zero=zero); pt.setup(seed)
if os.environ.get('LSET'):
    for kv in os.environ['LSET'].split(','):
        k,v=kv.split('='); c,nm=k.split(':'); pt.lcoef[(int(c),nm)]=int(v)
print('wt',pt.wt,'\nl',pt.lcoef,'solved',pt.vx,pt.vy,pt.vl,'free',len(pt.free),flush=True)
sp=drv.spec(pt); EXE='./cl5td'; res={}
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
    print(p,'corr',s[0]+s[2]-p**len(pt.free),'punct',s[2],flush=True)
    json.dump({str(k):v for k,v in res.items()},open(f'out/k9alt.{tag}.json','w'),indent=0)
