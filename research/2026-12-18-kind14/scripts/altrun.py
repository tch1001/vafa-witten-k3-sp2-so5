"""Any kind, any cocharacter: total corr and per-type counts, punctual signatures. usage: altrun.py name shape(json) primes w1 w2 zero seed tag"""
import sys, os, subprocess, json, collections
from concurrent.futures import ThreadPoolExecutor
import drv, punct5
from cl import Point
from tcount_canon import canon
name=sys.argv[1]; cp=tuple(tuple(x) for x in json.loads(sys.argv[2])); primes=[int(x) for x in sys.argv[3].split(',')]
w12=(int(sys.argv[4]),int(sys.argv[5])); zero=[(int(z.split(':')[0]),z.split(':')[1]) for z in sys.argv[6].split(',') if z]
seed=int(sys.argv[7]); tag=sys.argv[8]
pt=Point(name,cp,w12,zero=zero); pt.setup(seed)
if os.environ.get('LSET'):
    for kv in os.environ['LSET'].split(','):
        k,v=kv.split('='); c,nm=k.split(':'); pt.lcoef[(int(c),nm)]=int(v)
print('wt',pt.wt,'\nl',pt.lcoef,'solved',pt.vx,pt.vy,pt.vl,'free',len(pt.free),flush=True)
sp=drv.spec(pt); res={}; cols=[c for c,_ in pt.cols]
for p in primes:
    def one(r):
        pr=subprocess.run(['./cl5td'],input=f'{p} 4 {r}\n'+sp,capture_output=True,text=True,env=dict(os.environ,TDUMP='1',PDUMP='1'))
        if pr.returncode: raise RuntimeError(pr.stderr[-500:])
        c=collections.Counter(canon(l[2:].strip()) for l in pr.stderr.splitlines() if l.startswith('T '))
        pc=collections.Counter(str(punct5.signature(punct5.parse(l),cols,p)) for l in pr.stderr.splitlines() if l.startswith('PT'))
        return c,pc,[int(x) for x in pr.stdout.split()]
    with ThreadPoolExecutor(4) as ex: rs=list(ex.map(one,range(4)))
    tot=collections.Counter(); ptot=collections.Counter()
    for c,pc,_ in rs: tot.update(c); ptot.update(pc)
    res[p]={'types':dict(tot),'punct':dict(ptot)}; s=[sum(r[2][i] for r in rs) for i in range(3)]
    res[p]['corr']=s[0]+s[2]-p**len(pt.free)
    print(p,'corr',res[p]['corr'],'punct',dict(ptot),flush=True)
    json.dump({str(k):v for k,v in res.items()},open(f'out/alt.{tag}.json','w'),indent=0)
