from itertools import product, combinations
from fractions import Fraction as F
from collections import defaultdict
from math import prod

def rank(M,p):
    M=[row.copy() for row in M]
    r=0
    for col in range(len(M)):
        pivot=next((i for i in range(r,len(M)) if M[i][col]%p),None)
        if pivot is None:
            continue
        M[r],M[pivot]=M[pivot],M[r]
        for i in range(r+1,len(M)):
            scale=M[i][col]*pow(M[r][col],-1,p)%p
            M[i]=[(x-scale*y)%p for x,y in zip(M[i],M[r])]
        r+=1
    return r

def parity(d,q):
    vals=[1,2-q]
    for m in range(2,d+1):
        vals.append((1-(q-1)*q**(m-1))*vals[-1]
                    + q**(m-1)*(q**(m-1)-1)*vals[-2])
    return vals[d]

def binom(s,n):
    return prod((s-i)/(i+1) for i in range(n))

s=F(-1,2)
for p in [2,3]:
    Q=F(1,p)
    def gl(n):
        return prod(p**n-p**i for i in range(n))
    def a(i):
        return F(p**(i*i),gl(i))
    def powA(b,s):
        if not b:
            return 1
        total=0
        for m in range(1,b+1):
            for cuts in combinations(range(1,b),m-1):
                c=(0,)+cuts+(b,)
                total+=binom(s,m)*prod(a(j-i) for i,j in zip(c,c[1:]))
        return total
    for b in range(1,4):
        vals=defaultdict(F)
        for m in range(1,b+1):
            for cuts in combinations(range(1,b),m-1):
                c=(0,)+cuts+(b,)
                cols=[sum(j>=v for v in cuts) for j in range(b)]
                pairs=[(i,j) for i in range(b) for j in range(b) if cols[i]<=cols[j]]
                par=F(p**len(pairs),prod(a(j-i) for i,j in zip(c,c[1:])))
                for cells in product(range(p),repeat=len(pairs)):
                    M=[[0]*b for i in range(b)]
                    for (i,j),v in zip(pairs,cells):
                        M[i][j]=v
                    vals[b-rank(M,p)]+=binom(s,m)/par
        for ell in range(b+1):
            direct=sum(m*prod(p**t-p**i for i in range(ell)) for t,m in vals.items())
            formula=powA(b-ell,s)*gl(ell)*Q**(ell*(ell+1)//2)*(-1)**ell*powA(ell,-s)
            assert direct==formula,(b,ell,direct,formula)
    for d in range(12):
        v=1+2*sum(prod(p**i*Q**d-1 for i in range(l)) for l in range(1,d+1))
        assert v==parity(d,p)*Q**(d*(d+1)//2)
print('All tests passed')
