"""Closed forms (fitted by hand from p=7,13,19,23; checked at the rest) for each collision type of kind 14 under the (1,2) cocharacter."""
from fractions import Fraction as F
import json
d={int(k):v for k,v in json.load(open('out/alt.k14w12.json')).items()}
P={
'q2100 r001 r110 2 0':lambda p:F(p**4-2*p**3+p,2),
'q2100 r010 r101 2 0':lambda p:F(p**4-2*p**3+p,2),
'q2100 r111 3 0':lambda p:F(p*(p-1),2),
'r001 r100 r100 r110 2 0':lambda p:F(3*p**4-6*p**3-6*p**2+9*p,2),
'r010 r100 r100 r101 2 0':lambda p:F(3*p**4-6*p**3-6*p**2+9*p,2),
'r001 r100 r210 2 0':lambda p:2*p*(p*p-p-1),
'r001 r110 r200 2 0':lambda p:2*p*(p*p-p-1),
'r010 r100 r201 2 0':lambda p:2*p*(p*p-p-1),
'r010 r101 r200 2 0':lambda p:2*p*(p*p-p-1),
'r001 r310 2 0':lambda p:p*(p-1),
'r010 r301 2 0':lambda p:p*(p-1),
'r001 r310 3 0':lambda p:p,'r010 r301 3 0':lambda p:p,
'r100 r100 r111 3 0':lambda p:F(3*p*(p-1),2),
'r100 r101 r110 4 0':lambda p:3*p*(p-1),
'r100 r211 4 0':lambda p:p,'r101 r210 4 0':lambda p:p,'r110 r201 4 0':lambda p:p,'r111 r200 3 0':lambda p:p}
for p in sorted(d):
    bad=[k for k in d[p]['types'] if k not in P or P[k](p)!=d[p]['types'][k]]
    miss=[k for k in P if k not in d[p]['types']]
    cc=sum((int(k.split()[-2])-1)*P[k](p) for k in P)
    print(p,'corr',d[p]['corr'],'closed form',cc,'types off',len(bad),'missing',len(miss))
print('Eu = 1 + sum (w-1) chi =',1+sum((int(k.split()[-2])-1)*P[k](1) for k in P))
