import sys, drv, drv2, time
from kinds import K5
name=sys.argv[1]; p=int(sys.argv[2])
n,m,f,i=K5[name]
a=f(); drv2.setup2(a,1,*i)
for kv in "1:e2=1,1:e3=3,1:d2=3,1:c2=1,1:d3=8,1:c3=6".split(','):
    k,v=kv.split('='); c,nm=k.split(':'); a.lcoef[(int(c),nm)]=int(v)
b=f(); b.setup(1); b.lcoef=dict(a.lcoef); b.vx,b.vy,b.vl=(3,'x0'),(3,'y0'),(1,'c3'); b.free=[v for v in b.wt if v not in (b.vx,b.vy,b.vl)]
assert b.vl in b.lcoef, (b.vl,b.lcoef)
print('brute solved',b.vx,b.vy,b.vl,'free',len(b.free),flush=True)
t=time.time(); r1=drv2.count(a,p); print('inner',r1,time.time()-t,flush=True)
t=time.time(); r2=drv.count(b,p); print('brute',r2,time.time()-t,flush=True)
