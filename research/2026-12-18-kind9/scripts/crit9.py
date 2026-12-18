"""Polar (critical) locus of the weight-1 form on each kind-9 stratum, by Singular.
For a stratum with parametrisation z and l|_S = N/D, the form l lies in the conormal space of S at a point z exactly when
grad_z (N/D) = 0 there (z a smooth parameter).  Since l has weight 1 and every stratum is C*-stable, such a point gives a
whole C*-orbit of them running into the fixed point, so l is then a limit of tangent hyperplanes at 0: degenerate.
Usage: python3 crit9.py [symbolic|Lc2,Lc3,Ld2,Ld3,Le2,Le3]  -> for each stratum: the ideal of forms (symbolic), or
whether the given form has a critical point (numeric)."""
import sys, subprocess, sympy as sp
from strata9 import S, restrict, Ls, x,y,r,p,q,s,k
kap=sp.Symbol('kap')
mode=sys.argv[1] if len(sys.argv)>1 else 'symbolic'
only=sys.argv[2].split(',') if len(sys.argv)>2 else list(S)
def sing(expr): return str(sp.expand(expr)).replace('**','^')
out={}
for nm in only:
    f,det,w1,w0=restrict(nm)
    if f is None: out[nm]='not in the chart'; print(nm,': not in the chart U_(2,1)'); continue
    pars=list(w1)+list(w0)
    if k in pars:                      # curvature has weight -1: use kap = 1/k (weight 1)
        f=sp.factor(f.subs(k,1/kap)); det=sp.factor(sp.sympify(det).subs(k,1/kap)); pars=[kap if v==k else v for v in pars]; w1=[kap if v==k else v for v in w1]
    N,D=sp.fraction(sp.together(f)); N=sp.expand(N); D=sp.expand(D)
    if mode!='symbolic':
        vals=[sp.Rational(t) for t in mode.split(',')]; sub=dict(zip(Ls,vals)); N=N.subs(sub); D=D.subs(sub)
    eqs=[sp.expand(D*sp.diff(N,v)-N*sp.diff(D,v)) for v in pars]
    dnum=sp.fraction(sp.together(sp.sympify(det)))[0]
    sat=[D,dnum]+[v for v in (r,x,kap) if v in pars]
    Lstr=','.join(map(str,Ls))
    vars_=','.join(map(str,pars))+(','+Lstr if mode=='symbolic' else '')
    prog=f"""LIB "elim.lib"; ring R=0,({vars_}),dp; option(redSB);
ideal I={','.join(sing(e) for e in eqs)};
ideal J=I;
"""+''.join(f"J=sat(J,{sing(h)});\n" for h in sat if sp.sympify(h).free_symbols)+f"""
J=sat(J,ideal({','.join(map(str,w1))}));
"""+(f"ideal E=eliminate(J,{'*'.join(map(str,pars))}); print(\"RESULT\"); print(E);" if mode=='symbolic' else 'J=std(J); print("RESULT"); print(J); print(dim(J));')+"\nquit;\n"
    res=subprocess.run(['Singular','-q'],input=prog,capture_output=True,text=True,timeout=3000)
    txt=res.stdout.split('RESULT',1)[-1].strip() if 'RESULT' in res.stdout else 'ERR '+res.stdout[-400:]+res.stderr[-400:]
    out[nm]=txt; print(nm,':',txt,flush=True)
