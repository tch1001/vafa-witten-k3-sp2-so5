"""Checks for a GLOBAL PRODUCT MODEL at charge two.
The conditional value 15/2 is NOT an established physical Sp(2) VW coefficient.
"""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import json
for L in map(F,[2,3,5,7]):
    whole=L**2/(L**2-1)
    flag=L/(L-1)
    assert whole-flag/2==L/(2*(L+1))
zero_weight=F(1,4)
su2_charge2=F(24)+F(24,4)
conditional=zero_weight*su2_charge2
assert conditional==F(15,2)
P=3
def rref(rows):
    a=[list(x) for x in rows if any(x)]
    if not a:return ()
    r=0
    for c in range(len(a[0])):
        j=next((j for j in range(r,len(a)) if a[j][c]%P),None)
        if j is None:continue
        a[r],a[j]=a[j],a[r]
        inv=pow(a[r][c],-1,P);a[r]=[(x*inv)%P for x in a[r]]
        for j in range(len(a)):
            if j!=r:
                m=a[j][c];a[j]=[(x-m*y)%P for x,y in zip(a[j],a[r])]
        r+=1
        if r==len(a):break
    return tuple(tuple(x) for x in a[:r])
def pair(x,y):return (x[0]*y[1]-x[1]*y[0]+x[2]*y[3]-x[3]*y[2])%P
lines=sorted({rref([v])[0] for v in product(range(P),repeat=4) if any(v)})
planes={rref([v,w]) for v,w in combinations(lines,2) if pair(v,w)==0}
eq_lines=[];eq_planes=[]
for space in [(v,) for v in lines]+sorted(planes):
    perp=rref([v for v in lines if all(pair(w,v)==0 for w in space)])
    d=len(rref([w[2:] for w in space]));dp=len(rref([w[2:] for w in perp]))
    assert d+dp>=2
    if d+dp==2:
        (eq_lines if len(space)==1 else eq_planes).append(space)
        if len(space)==1:
            v=space[0];assert not any(v[:2]) or not any(v[2:])
        else:
            # Equality planes are direct sums of a line in U and a line in W.
            assert len(rref([v[:2] for v in space]))==1
            assert len(rref([v[2:] for v in space]))==1
assert len(eq_lines)==8 and len(eq_planes)==16
result={'status':'Conditional product-prescription calculation, not a physical coefficient.',
 'geometric_scope':'Gomez-Sols semistable rank-four symplectic sheaves on a Picard-rank-one K3, c2=2; Higgs fields on this underlying-semistable stack.',
 'trivial_Sp1_regularized_weight':str(zero_weight),'SU2_reference_c2_2':str(su2_charge2),
 'conditional_product_c2_2':str(conditional),
 'conditions_not_proved':['Product prescription equals an intrinsic globally compatible Sp(2) stability measure','This compactification and numerical integration compute physical VW localization'],
 'finite_flag_check':{'field':'F3','lines':len(lines),'planes':len(planes),'equality_lines':len(eq_lines),'equality_planes':len(eq_planes),'all_equality_flags_respect_blocks':True},
 'limitations':'Script verifies rational arithmetic and finite linear algebra. The geometric classification proof is in the accompanying report.'}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
