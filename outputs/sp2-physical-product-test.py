"""Index and equivariant diagnostic; not a physical localization calculation."""
from fractions import Fraction as F
from pathlib import Path
import json
# Root lists in the coordinates of the two Sp(1) Cartans.
full=[(2,0),(-2,0),(0,2),(0,-2),(1,1),(1,-1),(-1,1),(-1,-1),(0,0),(0,0)]
prod=[(2,0),(-2,0),(0,2),(0,-2),(0,0),(0,0)]
assert len(full)==10 and len(prod)==6
# ch_2(Sym^2 E): one half the sum of squared weights.
assert sum(x*x for x,y in full)==12
assert sum(y*y for x,y in full)==12
assert sum(x*y for x,y in full)==0
index=[]
for k in range(2,8):
    full_chi=20-6*k
    product_chi=12-4*k
    mixed=2*(4-k)
    assert full_chi-product_chi==mixed
    index.append({'k':k,'full_surface_Euler':full_chi,'product_surface_Euler':product_chi,'difference':mixed})
# Hypothetical symmetric-cotangent completion of the omitted representation.
# This rational expression is a diagnostic, NOT a derived Sp(2) integrand.
def ratio(a,b,m):
    weights=[a+b,a-b,-a+b,-a-b]
    numerator=F(1);denominator=F(1)
    for w in weights:numerator*=w;denominator*=m+w
    return numerator/denominator
assert ratio(F(3),F(1),F(0))==1
assert ratio(F(1),F(1),F(1,2))==0
paths={}
for c in [F(0),F(1,2),F(2),F(3)]:
    expected=c**4/(1-c*c)**2
    for m in [F(1),F(1,10),F(1,100)]:assert ratio(c*m,F(0),m)==expected
    paths[str(c)]=str(expected)
result={'verdict':'Product and full surface deformation complexes fail the virtual-index comparison. The numerical value 15/2 is neither confirmed nor excluded.',
'index_comparison':index,
'omitted_root_weights':['a+b','a-b','-a+b','-a-b'],
'diagnostic_ratio':'(a^2-b^2)^2 / (((m+a)^2-b^2)*((m-a)^2-b^2))',
'diagnostic_limits_a_equals_c_m_b_equals_zero':paths,
'warning':'No physical integration contour, compactification comparison, or boundary residue was derived. The diagnostic ratio must not be treated as a correction to 15/2.'}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
