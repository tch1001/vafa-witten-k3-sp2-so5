"""Four coincident defects on a stable SP2 bundle: bookkeeping and the M(q)^4 test.
Exact arithmetic only. Run: python3 count4.py"""
from fractions import Fraction as F

N = 9
def mul(a, b):
    c = [0]*N
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i+j < N: c[i+j] += x*y
    return c
def euler_prod(expo):          # prod_m (1-q^m)^(-expo(m))
    s = [1] + [0]*(N-1)
    for m in range(1, N):
        e = expo(m)
        # (1-q^m)^(-e) = sum_k binom(e+k-1,k) q^(mk)
        t = [0]*N; k = 0; c = F(1)
        while m*k < N:
            t[m*k] = c
            c = c*(e+k)/(k+1); k += 1
        s = mul(s, t)
    return s

known = [1, 4, 18, 64]   # 0, 1, 2, 3 defects (defect-weight, three-coincident, singularity-E notes)
checks = 0
# fit prod (1-q^m)^(-a_m) to 1,4,18,64: a1, a2, a3 are forced
a1 = 4
s1 = euler_prod(lambda m: a1 if m == 1 else 0)
a2 = F(known[2]-s1[2], 1)            # coefficient of q^2 is linear in a2 with slope 1
s2 = euler_prod(lambda m: {1: a1, 2: a2}.get(m, 0))
a3 = F(known[3]-s2[3], 1)
print("forced exponents a1, a2, a3 =", a1, a2, a3)
assert (a2, a3) == (8, 12); checks += 1
M4 = euler_prod(lambda m: 4*m)
print("M(q)^4 =", [int(x) for x in M4])
assert [int(x) for x in M4[:4]] == known; checks += 1
M = euler_prod(lambda m: m)
assert [int(x) for x in M[:8]] == [1, 1, 3, 6, 13, 24, 48, 86]; checks += 1
print("M(q)^4 predicts", int(M4[4]), "at four defects")
old = euler_prod(lambda m: 4) ; old = mul(old, euler_prod(lambda m: 4 if m % 2 == 0 else 0))
print("old guess prod(1-q^m)^-4(1-q^2m)^-4:", [int(x) for x in old[:5]])

# four-defect census (census4.py): classes and sizes
classes = {"smooth": 40, "K3a/K3b": 16, "K3c": 8, "K4a": 8, "K4b/K4c": 16, "K6a": 8, "K6b": 8, "K8": 1}
assert sum(classes.values()) == 105; checks += 1
assert sum(v for k, v in classes.items() if k != "smooth") == 65; checks += 1
w = {"smooth": 1, "K3a/K3b": 2, "K3c": 2}      # established
fixed = sum(classes[k]*w[k] for k in w)
print("established part: 40*1 + 16*2 + 8*2 =", fixed)
assert fixed == 88; checks += 1
print("count = 88 + 8 w(K4a) + 16 w(K4b) + 8 w(K6a) + 8 w(K6b) + w(K8)")
print("with w(K4a) = 3 (E-like):  112 + 16 w(K4b) + 8 (w(K6a)+w(K6b)) + w(K8)")
need = int(M4[4]) - 112
print("M(q)^4 needs 16 w(K4b) + 8 (w(K6a)+w(K6b)) + w(K8) =", need)
assert need == 103; checks += 1
# examples
for wb, w6, w8 in [(3, 4, 9), (2, 4, 7), (1, 4, 23), (3, 2, 7)]:
    print(f"  w(K4b)={wb}, w(K6a)=w(K6b)={w6}, w(K8)={w8}: count {112+16*wb+16*w6+w8}")
print("if every unweighed point weighs at least 1: count >=", 88+8+16+8+8+1, "(>= 145 with w(K4a) = 3)")
print(checks, "checks passed")
