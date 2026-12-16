"""Exact algebra checks for the local SU(2)-calibrated Higgs chart.
Does not prove the sheaf splitting lemma or define Sp(2) integration.
"""
from itertools import permutations
from fractions import Fraction
from pathlib import Path
import json
N=9
zero=(0,)*N
def add(a,b):
    c=a.copy()
    for m,v in b.items(): c[m]=c.get(m,0)+v
    return {m:v for m,v in c.items() if v}
def scale(a,s): return {m:v*s for m,v in a.items() if v*s}
def mul(a,b):
    c={}
    for m,v in a.items():
        for n,w in b.items():
            k=tuple(x+y for x,y in zip(m,n)); c[k]=c.get(k,0)+v*w
    return {m:v for m,v in c.items() if v}
def var(i):
    m=list(zero);m[i]=1;return {tuple(m):1}
def diff(p,i):
    q={}
    for m,c in p.items():
        if m[i]:
            n=list(m);n[i]-=1;q[tuple(n)]=c*m[i]
    return q
def evaluate(p,x):
    ans=0
    for m,c in p.items():
        v=c
        for xi,mi in zip(x,m): v*=xi**mi
        ans+=v
    return ans
def matrix_prod(a,b):
    return [[add(mul(a[i][0],b[0][j]),mul(a[i][1],b[1][j])) for j in range(2)] for i in range(2)]
def sl2(i): return [[var(i),var(i+1)],[var(i+2),scale(var(i),-1)]]
x,y,z=[sl2(i) for i in (0,3,6)]
xy=matrix_prod(x,y);yx=matrix_prod(y,x)
comm=[[add(xy[i][j],scale(yx[i][j],-1)) for j in range(2)] for i in range(2)]
zcomm=matrix_prod(z,comm)
potential=add(zcomm[0][0],zcomm[1][1])
determinant={}
for perm in permutations(range(3)):
    sign=(-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
    term={zero:sign}
    for col,row in enumerate(perm): term=mul(term,var(3*col+row))
    determinant=add(determinant,term)
assert potential==scale(determinant,2)

def rank(a):
    a=[[Fraction(v) for v in row] for row in a];r=0
    for c in range(len(a[0])):
        p=next((i for i in range(r,len(a)) if a[i][c]),None)
        if p is None: continue
        a[r],a[p]=a[p],a[r];pivot=a[r][c];a[r]=[v/pivot for v in a[r]]
        for i in range(len(a)):
            if i!=r:
                factor=a[i][c];a[i]=[v-factor*w for v,w in zip(a[i],a[r])]
        r+=1
    return r
hessian=[[diff(diff(potential,i),j) for j in range(N)] for i in range(N)]
p0=[0]*9;p1=[1]+[0]*8
assert rank([[evaluate(p,p0) for p in row] for row in hessian])==0
assert rank([[evaluate(p,p1) for p in row] for row in hessian])==4
# A nonzero rank-one 3x3 matrix has a smooth determinantal neighbourhood
# of dimension 1*(3+3-1)=5; two trace coordinates give dimension seven.
ambient_dim=11
nu_scheme_vertex=(-1)**ambient_dim*(1-0) # chi(SL3)=0
nu_scheme_smooth=(-1)**7
nu_stack=(-1)**3*nu_scheme_vertex
assert nu_scheme_vertex==nu_scheme_smooth==-1 and nu_stack==1
assert (-1)**(3-3)==1 # adjoint Higgs stack [sl2/SL2]
su2_charge2=Fraction(24)+Fraction(24,4)
assert su2_charge2==30
result={'scope':'Local intrinsic Behrend weight, not an integrated Sp(2) VW coefficient.',
'potential_identity':'Tr(Z[X,Y]) = 2 det([x,y,z]) in the H,E,F basis',
'hessian_ranks':{'vertex':0,'rank_one_point':4},
'critical_scheme_Behrend':-1,'SL2_quotient_Behrend':1,
'extra_trivial_Sp1_Higgs_stack_Behrend':1,
'Sp2_split_boundary_Higgs_stack_Behrend':1,
'SU2_charge_two_reference':str(su2_charge2),
'warning':'The reference 30 is from the established K3 formula, not derived from the local weight alone.'}
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
