"""What if the pole order (hence the shift) in the bridge were different?
Same flux-refined law z(W tau) = M z(tau), same symmetric normaliser eta(tau)^12 eta(2tau)^12 = q^(3/2) P,
but top power h^p with p = 3/2 .. 4, i.e. shift s = p + 3/2.  Repo choice is p = 3 (s = 9/2).
z_0 = sum_{j>0} c_j (h^j + 2*4096^(j-1) h^-j) + c_0,   z_e = sum_{j>0} 2*4096^(j-1) c_j h^-j (+ eps),  z_o = z_e + delta.
"""
from fractions import Fraction as F
from math import comb
N = 12
def mul(a, b):
    out = [F(0)] * N
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if i + j >= N: break
                if y: out[i + j] += x * y
    return out
def binom(step, e, sign):
    out = [F(0)] * N; i = 0
    while i * step < N:
        c = comb(e, i) if e >= 0 else (-1) ** i * comb(i - e - 1, i)
        out[i * step] = F(c * sign ** i); i += 1
    return out
def prod(pairs):
    out = [F(1)] + [F(0)] * (N - 1)
    for p in pairs: out = mul(out, binom(*p))
    return out
R = range(1, N)
Pinv = prod([(m, -12, -1) for m in R] + [(2 * m, -12, -1) for m in R])
def Hpow(two_j):          # (prod (1+q^m))^(-12*two_j): q^j * h^j for j = two_j/2 (two_j may be negative)
    return prod([(m, -12 * two_j, +1) for m in R])
def shift(s, k): return ([F(0)] * k + s)[:N]

def solve(two_p, X, c0=F(0)):
    js = list(range(two_p, 0, -2))                     # 2j values: two_p, two_p-2, ... > 0
    basis0, basise = [], []
    for tj in js:
        a = shift(Hpow(tj), (two_p - tj) // 2)         # q^p h^j
        b = shift(Hpow(-tj), (two_p + tj) // 2)        # q^p h^-j
        k = 2 * F(4096) ** (F(tj, 2) - 1) if tj % 2 == 0 else 2 * F(64) ** (tj - 2)   # 2*4096^(j-1)
        basis0.append(mul([x + k * y for x, y in zip(a, b)], Pinv))
        basise.append(mul([k * y for y in b], Pinv))
    cs = []
    for n, tj in enumerate(js):                         # triangular: coefficient n fixes c_j
        cs.append(X[n] - sum(c * bz[n] for c, bz in zip(cs, basis0)))
    const = [F(0)] * N
    if two_p % 2 == 0:
        const = [c0 * x for x in shift(Pinv, two_p // 2)]
    A = [sum(c * bz[i] for c, bz in zip(cs, basis0)) + const[i] for i in range(N)]
    Ue = [sum(c * be[i] for c, be in zip(cs, basise)) for i in range(N)]
    return js, cs, A, Ue

X = [F(5, 32), F(0), F(15, 2), F(2400)]
print("inputs: SP2 charges 0..3 =", *X[:3], "and 2400 (direct count); repo SO5 flux counts: 0 below charge 3, (even 0, odd 1/4) at 3\n")
for two_p in [3, 4, 5, 6, 7, 8]:
    c0 = F(256) if two_p == 6 else F(0)
    js, cs, A, Ue = solve(two_p, X, c0)
    n_in = len(js)
    print(f"top power h^({two_p}/2), shift s = {F(two_p + 3, 2)}: uses SP2 charges 0..{n_in - 1}"
          + (f", constant c0 = {c0}" if two_p % 2 == 0 else ", no constant allowed (odd = even flux forced)"))
    print("   predicted SP2 series :", [str(x) for x in A[:6]])
    print("   one even flux class  :", [str(x) for x in Ue[:6]])
