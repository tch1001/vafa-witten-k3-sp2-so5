"""Two-cusp interpolation in t=64(eta(2 tau)/eta(tau))^24. Exact rationals."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable assertions to reproduce the checks.")


def conv(a, b, j):
    return sum(x*b[j-i] for i, x in enumerate(a) if 0 <= j-i < len(b))


def times(a, b, size):
    return [conv(a, b, j) for j in range(size)]


def divide(a, b):
    out = []
    for i, c in enumerate(a):
        out.append(F(c-conv(out, b, i), b[0]))
    assert times(out, b, len(a)) == a
    return out


def in_t(a, first):
    # q^first a(q) in t powers. V=t/q from the Euler product.
    n = len(a)
    v = [64]+[0]*(n-1)
    for m in range(1, n):
        for _ in range(24):
            for j in range(n-1, m-1, -1):
                v[j] += v[j-m]
    power = [1]+[0]*(n-1)
    for _ in range(abs(first)):
        power = divide(power,v) if first < 0 else times(power,v,n)
    A, ans = a[:], []
    for i in range(n):
        c = F(A[i], power[0])
        ans.append(c)
        A = [x-c*y for x,y in zip(A, [0]*i+power)]
        power = times(power,v,n)
    assert not any(A)
    return ans


d = [F(1,4), 42, 1305, 55776]  # k=3..6, per flux
e = [0, 306, 128256, 19032160, 1598375424]  # k=3..7
x = [F(5,32), 0, F(15,2), 2400]  # k=0..3
r = in_t(divide(e, d), 0)  # e[0]=0, so no D(7) is needed
assert [c*64**j for j,c in enumerate(r)] == [0,1224,278016,4385536,829538304]
assert r == in_t(divide(e, d+[123456]), 0)
y = in_t(divide(x, d), -3)  # e vanishes through k=3
L = [c/2048 for c in reversed(y)]
L[0] -= F(1, 2)
w = [a-b for a,b in zip(r, L+[0])]
print("t = 64u. Ascending powers in each row.")
for name, row in [('r',r),('L',L),('w = r - L',w)]:
    print(name, ' '.join(map(str,row)))


def constraints(w, sign):
    # P(t) = 1 + a t + sign*a t^2 + sign*t^3
    base = [1,0,0,sign]
    slope = [0,1,sign,0]
    return [(conv(base,w,j),conv(slope,w,j)) for j in (3,4)]


for sign in (1,-1):
    (c,b),(f,g) = constraints(w, sign)
    det = c*g-f*b
    assert det and g
    alpha = -f/g
    need_x3 = x[3]+(c+alpha*b)*512/sign
    print("sign",sign, "rows", *map(str,(c,b,f,g)), "determinant",det)
    print("necessary X3 with only the lower X fixed", need_x3)
    assert need_x3 not in (2400, F(119,4))
    w_test = w[:]
    w_test[0] -= (need_x3-x[3])/512
    assert all(a+alpha*b == 0 for a,b in constraints(w_test,sign))
    # Positive controls built from exact degree-three rational functions.
    P = [1,7,sign*7,sign]
    N = [0,2,3,5,7,11,13]
    rr = divide(N[:5],P)
    ll = divide(N[::-1][:4],P[::-1])[::-1]
    test = [a-b for a,b in zip(rr,ll+[0])]
    assert all(a+7*b == 0 for a,b in constraints(test,sign))

# Degree 4 suffices for these data as rational functions. Choose P palindromic.
assert w[2]
a = -(w[4]+w[0])/w[2]
P = [1,0,a,0,1]
assert conv(P,w,4) == 0
N = times(P,r,4) + times(P,L,8)[4:]
assert divide(N[:5],P) == r
assert divide(N[::-1][:4],P[::-1])[::-1] == L
print("formal degree four example P = 1 + (%s) t^2 + t^4" % a)
print("All checks passed.")
