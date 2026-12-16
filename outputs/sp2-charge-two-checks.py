"""Arithmetic checks for the accompanying mathematical derivation.
These check dimensions and characters, not a VW obstruction theory or invariant.
"""
import json
from pathlib import Path

def fiber_dimensions(a,b,r):
    assert all(0 <= ri <= min(ai,bi) for ai,bi,ri in zip(a,b,r))
    return [a[0]-r[0], b[0]-r[0]+a[1]-r[1],
            b[1]-r[1]+a[2]-r[2], b[2]-r[2]]

def euler(v): return sum((-1)**i*x for i,x in enumerate(v))

cases = {}
for name,a,b,r,expected in [
 ('rank_one_boundary',[4,8,4],[1,2,3],[1,0,0],[3,8,6,3]),
 ('rank_two_boundary',[12,8,12],[6,2,4],[6,0,1],[6,8,13,3]),
 ('mixed_block',[4,0,4],[4,0,0],[4,0,0],[0,0,4,0])]:
    h=fiber_dimensions(a,b,r)
    assert h == expected
    assert euler(h)==euler(a)-euler(b)
    cases[name]={'A':a,'B':b,'map_ranks':r,'fiber_cohomology':h,'Euler':euler(h)}
assert [x+y+z for x,y,z in zip([3,0,3,0],cases['rank_one_boundary']['fiber_cohomology'],cases['mixed_block']['fiber_cohomology'])] == cases['rank_two_boundary']['fiber_cohomology']
# Polynomial multiplication in Z[a,b], represented by exponent pairs.
p={(0,0):1}
for sa,sb in [(1,1),(1,-1),(-1,1),(-1,-1)]:
    out={}
    for (i,j),c in p.items():
        out[i+1,j]=out.get((i+1,j),0)+sa*c
        out[i,j+1]=out.get((i,j+1),0)+sb*c
    p={k:v for k,v in out.items() if v}
assert p=={(4,0):1,(2,2):-2,(0,4):1}
result={'status':'Deformation-complex calculations only; no physical VW coefficient computed.',
        'inputs':'Ext tables and map ranks are justified in the HTML derivation, not proved by this script.',
        'cases':cases,'mixed_representation_euler':'(a^2-b^2)^2',
        'rank_one_fixed_determinant_dimensions':[3,8,3,0]}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
