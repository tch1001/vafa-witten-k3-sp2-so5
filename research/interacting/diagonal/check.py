"""Translate both six-dimensional traces into the bundle-series variables.
Run with Python 3.9+, no dependencies. All arithmetic is exact.
"""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Leave assertions enabled.")
N = 64
ONE = [1]+[0]*N


def add(*terms):
    return [sum(f*a[j] for f,a in terms) for j in range(N+1)]


def mul(*args):
    p = ONE
    for a in args:
        p = [sum(p[j]*a[k-j] for j in range(k+1)) for k in range(N+1)]
    return p


def shift(a, k):
    return ([0]*k + a)[:N+1]


def substitute(a, k):
    return [a[j//k] if j%k == 0 else 0 for j in range(N+1)]


def eta(power, step=1, size=N):
    # phi(q^step)^power by exponentiating its logarithmic derivative.
    sig = [0]*(size+1)
    for d in range(step,size+1,step):
        for k in range(d,size+1,d):
            sig[k] -= d*power
    p = [1]
    for k in range(1,size+1):
        x,r = divmod(sum(sig[j]*p[k-j] for j in range(1,k+1)),k)
        assert not r
        p.append(x)
    return p


def text(a, start, end):
    return ' '.join(str(x) for x in a[start:end+1])


def pieces(a, sign):
    return [c if (-1)**i == sign else 0 for i,c in enumerate(a)]


def partitions(n):
    return sum(1 for i in range(1,n+1) if n%i == 0)


d = [partitions(i) for i in range(N+1)]
d2 = substitute(d,2)
p2 = eta(48,2)
M = mul(eta(24),eta(24,2))
u = shift(mul(eta(24,2),eta(-24)),1)
v = substitute(u,2)
h2 = eta(-24,size=2*N+1)
p4 = eta(48,2,size=2*N+1)
Llong = [sum(h2[i]*p4[k-i] for i in range(k+1)) for k in range(2*N+2)]
Lfull = Llong[:N+1]
Lsign = [(-1)**i*x for i,x in enumerate(Lfull)]
assert mul(Lfull,Lsign) == mul(eta(24,2),eta(24,4))
# The sign-twined compact rank-four generating function.
prod = [1]+[0]*(4*N)
for k in range(1,len(prod),2):
    for _ in range(24):
        for j in range(4*N,k-1,-1):
            prod[j] += prod[j-k]
Lambda = [prod[4*k-15] if k >= 4 else 0 for k in range(N+1)]
C = mul(Lambda,p2)
assert Lambda == shift(add((24,ONE),(49152,u),(4194304,mul(u,u))),4)

# One-arrow O^2 correction from the rank-one Kac expansion.
A = [(-1)**j*comb(24,j) if j <= 24 else 0 for j in range(N+1)]
B = add((1,substitute(A,2)),(24,d),(24,d2))
U = add((1,A),(12,d),(-F(3,4),ONE),(-F(1,4),mul(eta(48),eta(-24,2))))
assert not any(U[:2]) and U[2:4] == [24,2048]
U2 = substitute(U,2)
K = add((24,d),(12,d2))
J = mul(eta(48,2),eta(-24,4))
assert add((1,B),(-1,U2),(-F(3,4),ONE),(-F(1,4),J)) == K
print("O^2 correction at charges 0..8:",text(U,0,8))
print("Diagonal K at lengths 1..12:",text(K,1,12))

raw = json.loads((Path(__file__).resolve().parents[2] /
    '2026-12-18-stable-growth/output/stable_bundles.json').read_text())
O = shift(add((2**19,mul(Lfull,Lfull)),(-512,mul(Lfull,Lsign))),6)
spatial = shift(mul(p2,add((306,ONE),(98304,u),(5767168,mul(u,u)))),4)
temporal = shift(mul(p2,add((168,ONE),(73728,u),(5242880,mul(u,u)))),4)
T = {}
D = {}
P96 = eta(-96)
# Recorded strict rule with unit node weight.
observed = {'even':[0,306,128256,19032160,1598375424],
            'odd':[F(1,4),348,129561,19087936,F(3198320073,2)]}
for sector,sgn,off in [('even',-1,4),('odd',1,3)]:
    a = pieces(Lfull,sgn)
    Q = shift(a,3)
    G = shift([i*c for i,c in enumerate(a)],3)
    # Lg with g=1,3,... in the even sector and 0,2,... in the odd sector.
    L = [Llong[2*i+off-3] for i in range(N+1)]
    T[sector] = times = [F(x,4) for x in shift(mul(L,L),off)]
    pairs = add((2,times),(-F(1,2),Q))
    # Direct unordered off-diagonal pairs, including unequal charges.
    direct = [0]*(N+1)
    for i in range((N-off)//2+1):
        for j in range(i,N-off-i+1):
            direct[off+i+j] += L[i]*L[j] if i<j else comb(L[i],2)
    assert direct == pairs
    fix = add((1,C),(-1,G),(1,Q),(-1,mul(B,Q)))
    orth = add((1,O),(-1,mul(U2,Q)))
    S = add((1,fix),(-1,orth))
    assert all(fix[int(k)] == n for k,n in raw['fix_engine'][sector].items())
    assert all(S[int(k)] == n for k,n in raw['S'][sector].items())
    # The right-hand side uses only stable bundles, distinct pairs and a diagonal.
    base = add((1,S),(1,pairs),(1,G),(F(1,4),Q))
    D[sector] = mul(K,Q)
    sphere = add((1,base),(1,D[sector]))
    delta = shift(M,3) if sector == 'odd' else [0]*(N+1)
    assert add((1,C),(1,times)) == add((1,temporal),(F(1,4),delta))
    assert sphere == add((1,spatial),(F(1,4),delta))
    print(sector,"bundle coefficients k=3..8")
    for label,row in [('stable',S),('pairs',pairs),('diagonal without K',add((1,G),(F(1,4),Q))),
                      ('K times Q',D[sector]),('sum',sphere)]:
        print(" ",label,text(row,3,8))
    dressed = mul(P96,sphere)
    diff = [observed[sector][k-3]-dressed[k] for k in range(3,8)]
    print(" ", "P96 times sum k=3..7",text(dressed,3,7))
    print(" ", "old rule minus it",text(diff,0,4))
    if sector == "even":
        assert diff[:4] == [0,0,576,24*1212]
    else:
        assert diff[:3] == [0,24,1212]
assert add((1,T['odd']),(-1,T['even'])) == shift([F(x,4) for x in M],3)
assert mul(J,Lsign) == M
print("Both identities hold through charge",N)
print("Reproduced the previous self-dual engine through 24 and symplectic data through 10.")

# Independent ordinary rank-two check, derived in rank-two.md.
gstable = 176904 - 2*comb(324,2) - 4*324
singular = -comb(24,4) + 24*23*2 + 24*2
assert gstable == 70956 and singular == -9474
assert gstable-singular == Lfull[5]-U[4] == 80430
print("Stable SU(2) bundles at charge 4:", gstable-singular)
