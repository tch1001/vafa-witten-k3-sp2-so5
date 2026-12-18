import sys, os, subprocess, json, collections
from concurrent.futures import ThreadPoolExecutor
import drv2
from kinds import K5
name=sys.argv[1]; seed=int(sys.argv[2]); primes=[int(x) for x in sys.argv[3].split(',')]
n,model,f,ispec=K5[name]; pt=f(); drv2.setup2(pt,seed,*ispec)
if os.environ.get('LSET'):
    for kv in os.environ['LSET'].split(','):
        k,v=kv.split('='); c,nm=k.split(':'); pt.lcoef[(int(c),nm)]=int(v)
sp=drv2.spec(pt); EXE=os.path.join(os.path.dirname(os.path.abspath(__file__)),os.environ.get('CLX','cl5t'))
res={}
def canon(line):
    pat,w,pu=line.rsplit(' ',2); slots=pat.split(','); prof={}
    for i,sl in enumerate(slots):
        for t in sl.split('.'):
            if not t: continue
            if t not in prof: prof[t]=[0]*len(slots)
            prof[t][i]+=1
    key=sorted(((('r' if t[0]=='r' else 'q%d'%(t.count('_')-1)),)+tuple(v) for t,v in prof.items()))
    return ' '.join(''.join(map(str,k)) for k in key)+' '+w+' '+pu
for p in primes:
    def one(r):
        pr=subprocess.Popen([EXE],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=dict(os.environ,TDUMP='1'))
        pr.stdin.write(f'{p} 4 {r}\n'+sp); pr.stdin.close()
        c=collections.Counter()
        for l in pr.stderr:
            if l.startswith('T '): c[canon(l[2:].strip())]+=1
        out=pr.stdout.read(); pr.wait(); return c,[int(x) for x in out.split()]
    with ThreadPoolExecutor(4) as ex: rs=list(ex.map(one,range(4)))
    tot=collections.Counter()
    for c,_ in rs: tot.update(c)
    res[p]=dict(tot); print(p,sum(r[1][0] for r in rs)-p**len(pt.free),len(tot),flush=True)
    json.dump({str(k):v for k,v in res.items()},open(f'out/{name}.types.{os.environ.get("TAG","x")}.json','w'))
