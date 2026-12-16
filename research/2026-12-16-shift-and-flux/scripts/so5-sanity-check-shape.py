"""SO(5) side of the repo's bridge: closed form, shape checks, sensitivity.
Exact rational arithmetic plus a floating-point check of the duality law. Standard library only.
Conventions as in outputs/sp2-so5-first-test.py: z_v = eta(tau)^12 eta(2tau)^12 Z_v = q^-3 P * (series).
"""
from fractions import Fraction as F
from math import comb, pi
import cmath

N = 16

def mul(a, b):
    out = [F(0)] * N
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if i + j >= N: break
                if y: out[i + j] += x * y
    return out

def binom(step, exponent, sign):
    out = [F(0)] * N
    i = 0
    while i * step < N:
        c = comb(exponent, i) if exponent >= 0 else (-1) ** i * comb(i - exponent - 1, i)
        out[i * step] = F(c * sign ** i); i += 1
    return out

def prod(pairs):
    out = [F(1)] + [F(0)] * (N - 1)
    for step, e, s in pairs:
        out = mul(out, binom(step, e, s))
    return out

R = range(1, N)
P    = prod([(m, 12, -1) for m in R] + [(2 * m, 12, -1) for m in R])
Pinv = prod([(m, -12, -1) for m in R] + [(2 * m, -12, -1) for m in R])
H    = prod([(m, -24, +1) for m in R])     # h = q^-1 H
Hinv = prod([(m, 24, +1) for m in R])      # 1/h = q Hinv

def power(s, n):
    out = [F(1)] + [F(0)] * (N - 1)
    for _ in range(n): out = mul(out, s)
    return out

def shift(s, k): return ([F(0)] * k + s)[:N]

def sectors(X0, X1, X2, kappa=F(1, 4), eps=F(0)):
    """Bridge solution given Sp(2) charges 0..2, odd count kappa and even count eps at charge 3.
    Returns (X, U_even, U_odd) as charge series, plus Laurent coefficients c1,c2,c3,c0."""
    c3 = X0
    c2 = X1 + 60 * X0
    c1 = X2 + 36 * X1 + 366 * X0
    # constants: z_e = eps + ..., z_o = kappa + ...; anti-invariant combo has no constant term
    c0 = 1024 * kappa + 2049 * eps - eps * 1024 * 0  # constant of z_0
    c0 = 1025 * eps + 1024 * kappa                   # from z_0 - 1025 z_e - 1024 z_o anti-invariant
    cs = {1: c1, 2: c2, 3: c3}
    # q^3 * z_0, q^3 * z_e as power series
    z0 = [F(0)] * N; ze = [F(0)] * N
    for j, c in cs.items():
        hp = shift(power(H, j), 3 - j)                 # q^3 h^j
        hm = shift(power(Hinv, j), 3 + j)              # q^3 h^-j
        for i in range(N):
            z0[i] += c * hp[i] + 2 * F(4096) ** (j - 1) * c * hm[i]
            ze[i] += 2 * F(4096) ** (j - 1) * c * hm[i]
    z0[3] += c0; ze[3] += eps
    zo = ze[:]; zo[3] += kappa - eps
    return mul(z0, Pinv), mul(ze, Pinv), mul(zo, Pinv), (c1, c2, c3, c0)

X, Ue, Uo, cs = sectors(F(5, 32), F(0), F(15, 2))
print("Repo inputs (5/32, 0, 15/2), odd flux 1/4 at charge 3:")
print("  Laurent coefficients c1, c2, c3, c0 =", *cs)
print("  zero flux X  :", [str(x) for x in X[:10]])
print("  one even flux:", [str(x) for x in Ue[:10]])
print("  one odd flux :", [str(x) for x in Uo[:10]])
assert X[:8] == [F(5,32), 0, F(15,2), F(119,4), F(546939,32), -218448, F(29760093,2), F(2131254195,4)]
assert Ue[4:7] == [F(1035,8), F(162915,2), F(39760595,4)]
# odd - even = (1/4) q^3 / P exactly
assert [a - b for a, b in zip(Uo, Ue)] == [F(1,4) * x for x in shift(Pinv, 3)]
print("  odd - even = (1/4) q^3/P exactly; first terms:", [str(F(1,4) * x) for x in Pinv[:5]])
print("  32*X integral through charge", N - 1, ":", all((32 * x).denominator == 1 for x in X))
print("  8*U_even integral:", all((8 * x).denominator == 1 for x in Ue),
      "  negative X charges:", [k for k, x in enumerate(X) if x < 0],
      "  negative U_even:", [k for k, x in enumerate(Ue) if x < 0])
NE = 2 ** 21 + 2 ** 10 - 1; NO = 2 ** 21 - 2 ** 10
B = [x + NE * e + NO * o for x, e, o in zip(X, Ue, Uo)]
print("  SO(5) total B:", [str(x) for x in B[:7]])

# numerical check of the flux-refined law for the closed form
def eta(tau, terms=400):
    q = cmath.exp(2j * pi * tau); out = cmath.exp(2j * pi * tau / 24); qn = q
    for _ in range(terms):
        out *= 1 - qn; qn *= q
    return out
def hfun(tau): return (eta(tau) / eta(2 * tau)) ** 24
c1, c2, c3, c0 = [float(c) for c in cs]
def z(tau):
    h = hfun(tau)
    ze = 2 * c1 / h + 2 * 4096 * c2 / h ** 2 + 2 * 4096 ** 2 * c3 / h ** 3
    return [ze + c0 + c1 * h + c2 * h ** 2 + c3 * h ** 3, ze, ze + 0.25]
S = [[1 / 2048, NE / 2048, NO / 2048], [1 / 2048, 1023 / 2048, -1024 / 2048], [1 / 2048, -1025 / 2048, 1024 / 2048]]
err = 0
for tau in [0.3 + 0.8j, -0.2 + 1.1j, 0.1 + 0.6j]:
    lhs = z(-1 / (2 * tau)); zz = z(tau)
    rhs = [sum(S[i][k] * zz[k] for k in range(3)) for i in range(3)]
    err = max(err, max(abs(a - b) / max(1, abs(a), abs(b)) for a, b in zip(lhs, rhs)))
print("  closed form obeys z(-1/(2 tau)) = M z(tau): max relative error", err)
assert err < 1e-9

print("\nSensitivity of the charge-three target (X1 = 0):  X3 = 1024*kappa + 1025*eps - 872*X0 - 12*X2")
for kappa in [F(1, 4), F(1, 2), F(1), F(2)]:
    Xk, Uek, Uok, _ = sectors(F(5, 32), F(0), F(15, 2), kappa)
    print("  odd count per class at charge 3 =", kappa, "-> X3 =", Xk[3], "=", float(Xk[3]),
          "; one even class at charge 4 =", Uek[4], "; one odd class at charge 4 =", Uok[4])
need = (F(2400) + 872 * F(5, 32) + 12 * F(15, 2)) / 1024
print("  odd count needed for X3 = 2400:", need, "=", float(need))
need800 = (F(800) + 872 * F(5, 32) + 12 * F(15, 2)) / 1024
print("  odd count needed for X3 =  800:", need800, "=", float(need800))
print("\nCharge 4 on the SO(5) side from the bridge: U_even(4) = 732*X0 + 72*X1 + 2*X2 =", 732 * F(5, 32) + 2 * F(15, 2))
