"""Boundary-model audit and finite-field check of a symplectic-sheaf example.
No physical VW coefficients are computed. Python standard library only.
"""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import json

# Direct weighted invariant-flag computation in the provisional rank-one
# critical model. This disagrees with the earlier dimensional-reduction ansatz.
for L in [F(2), F(3), F(5,4), F(7,3)]:
    full=(L**3-2*(L**2-1))/(L*(L**2-1))
    flags=(L**2-2*(L-1))/(L*(L-1))
    assert full-flags/2 == (L**2-2*L-2)/(2*L*(L+1))

P=3
def rref(rows):
    a=[list(x) for x in rows if any(x)]
    if not a: return ()
    pivot=0
    for c in range(len(a[0])):
        j=next((j for j in range(pivot,len(a)) if a[j][c]%P),None)
        if j is None: continue
        a[pivot],a[j]=a[j],a[pivot]
        inv=pow(a[pivot][c],-1,P)
        a[pivot]=[(x*inv)%P for x in a[pivot]]
        for j in range(len(a)):
            if j==pivot:continue
            m=a[j][c]
            a[j]=[(x-m*y)%P for x,y in zip(a[j],a[pivot])]
        pivot+=1
        if pivot==len(a):break
    return tuple(tuple(x) for x in a[:pivot])

def pairing(x,y):
    return (x[0]*y[1]-x[1]*y[0]+x[2]*y[3]-x[3]*y[2])%P

lines=sorted({rref([v])[0] for v in product(range(P),repeat=4) if any(v)})
planes={rref([v,w]) for v,w in combinations(lines,2) if pairing(v,w)==0}
spaces=[(v,) for v in lines]+sorted(planes)
counts={}
for W in spaces:
    perp=rref([v for v in lines if all(pairing(w,v)==0 for w in W)])
    # H=span(e1,e2). The defect d(W) is rank of projection to V/H.
    d=len(rref([w[2:] for w in W]))
    dp=len(rref([w[2:] for w in perp]))
    assert d+dp>=2
    key=f'rank_{len(W)}_total_defect_{d+dp}'
    counts[key]=counts.get(key,0)+1
assert len(lines)==40 and len(planes)==40

out={
 'status':'Audit and algebraic boundary geometry; not VW coefficients.',
 'rank_one_provisional_model':{
  'old_ansatz_per_K3':'-6',
  'direct_weighted_flag_model_per_point':'-3/4',
  'direct_weighted_flag_model_per_K3':'-18',
  'physical_SU2_charge_one':'0',
  'conclusion':'Earlier -6 and -9/4 are withdrawn as evidence for physical coefficients; model compatibility unresolved.'},
 'symplectic_sheaf_example':{
  'E':'O^2 direct-sum I_p^2', 'rank':4,'c2':2,
  'condition':'Gomez-Sols symplectic semistability on a Picard-rank-one K3',
  'underlying_Gieseker_semistable':False,
  'finite_field':'F_3', 'isotropic_lines_checked':40,
  'isotropic_planes_checked':40, 'defect_counts':counts,
  'warning':'Finite-field enumeration checks the linear algebra; the report supplies the characteristic-zero proof.'}
}
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
