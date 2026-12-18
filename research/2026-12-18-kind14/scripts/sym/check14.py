"""Reproduce the brute-force kind-14 totals (out/k14.tc.txt) from the structural decomposition,
counting only the four small strata directly (A_de, dbea, daeb, deb) from their explicit equations."""
import sympy as sp, numpy as np, json, strata
from strata import R, p0,p1,q0,q1,b0,b1,w0,w1
TC={7:38704,11:352701,13:801874,17:3011626,19:5219650,23:13444474,29:42461228}
TY=json.load(open('../out/k14.types.split3.json'))
def f(expr,vars_): return sp.lambdify(vars_,expr,'numpy')
keys={'A_de':'A_de (d=P1, e=P2, P3=-2(P1+P2)): F=l1+4u(P1)','dbea':'dbea (d at double point b, e at a, a=-3b/2): F=l1+4u(b)',
      'daeb':'daeb (d at a, e at double point b, a=-3b/2): F=l1+4u(a)','deb':'deb (d=e at double point b, a=-4b): F=l1+4u(b)'}
typ={'A_de':'r100 r101 r110 4 0','dbea':'r101 r210 4 0','daeb':'r110 r201 4 0','deb':'r100 r211 4 0'}
def count_ade(p):
    N,D=R[keys['A_de']]; fn=f(N,(p0,p1,q0,q1)); fd=f(D,(p0,p1,q0,q1))
    g=np.indices((p,)*4).reshape(4,-1).astype(np.int64)
    n=np.mod(fn(*g),p); d=np.mod(fd(*g),p); return int(np.sum((n==0)&(d!=0)))
def count_beta(k,p):
    N,D=R[keys[k]]; fn=f(N,(b0,b1,w0,w1)); fd=f(D,(b0,b1,w0,w1)); tot=0
    g=np.indices((p,p)).reshape(2,-1).astype(np.int64)
    for W in [(1,s) for s in range(p)]+[(0,1)]:
        n=np.mod(fn(g[0],g[1],W[0],W[1]),p); d=np.mod(fd(g[0],g[1],W[0],W[1]),p)
        tot+=int(np.sum((n==0)&(d!=0)))
    return tot
def tycount(t,p):
    d=TY[str(p)]; return sum(v for k,v in d.items() if k==t) + (sum(v for k,v in d.items() if k.startswith('q2100') and t=='r100 r100 r111 3 0'))
for p in sorted(TC):
    c={'A_de':count_ade(p)}; c.update({k:count_beta(k,p) for k in ('dbea','daeb','deb')})
    Ad=p*p*(p-1)*(p*p-1); Bs=p*p*(p*p-1); Cd=p*(p*p-1); Cde=p-2; Dd=p
    corr=2*Ad+c['A_de']+4*Bs+c['dbea']+c['daeb']+c['deb']+2*Cd-3*Cde+2*2*Dd
    print(p,'direct',c,'enum',{k:TY[str(p)].get(typ[k]) for k in typ},'| total',corr,'brute force',TC[p],'OK' if corr==TC[p] else 'MISMATCH',flush=True)
