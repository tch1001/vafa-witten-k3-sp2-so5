"""Evaluate every stratum's polar locus (from ../out/crit_symbolic_*.txt) at given forms.
A form is degenerate for a stratum when every generator of that stratum's ideal vanishes at it."""
import re, glob, sympy as sp
Ls=sp.symbols('Lc2 Lc3 Ld2 Ld3 Le2 Le3')
loci={}
for fn in sorted(glob.glob('../out/crit_symbolic_*.txt')):
    txt=open(fn).read()
    for blk in re.split(r'\n(?=\w+ : )',txt.strip()):
        nm,rest=blk.split(' : ',1); loci[nm]=[sp.sympify(g.replace('^','**')) for g in rest.replace('\n','').split(',') if g.strip()]
forms={'count form G (gave 4)':(1,6,3,8,1,3),'Delta form (gave 3)':(6,6,5,13,1,5),
       '(1,2) form 2c2+5d3 (gave 3)':(2,0,0,5,0,0),'kind-14 (1,2) family a c2 + b d3':(sp.Symbol('a'),0,0,sp.Symbol('b'),0,0)}
for fname,v in forms.items():
    sub=dict(zip(Ls,v)); bad=[nm for nm,gs in loci.items() if all(sp.simplify(g.subs(sub))==0 for g in gs)]
    print(f'{fname}: degenerate on {bad if bad else "no stratum"}')
print('strata:',len(loci),' every locus a proper subset (some generator nonzero):',all(any(g!=0 for g in gs) for gs in loci.values()))
