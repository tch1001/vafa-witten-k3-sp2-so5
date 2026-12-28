"""Check cohomological traces degree by degree and local stack identities."""
from collections import Counter
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def multiply(a, b):
    out = Counter()
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] += x * y
    return out


def sub(a, *args):
    out = Counter(a)
    for b in args:
        out.subtract(b)
    return out


def add(a, b):
    out = Counter(a)
    out.update(b)
    return out


def graded_powers(letters, n, exterior=False):
    """Generators (weight, degree, eigenvalue), with eigenvalues +1 or -1."""
    p = [Counter({0: 1})] + [Counter() for _ in range(n)]
    for step, d, e in letters:
        degrees = range(step, n + 1)
        for j in reversed(degrees) if exterior else degrees:
            for i, c in p[j-step].items():
                p[j][i+d] += e*c
    return p


def hilbert(n, twined):
    return graded_powers([(m, d, (-1)**(m-1) if twined else 1)
                          for m in range(1, n+1)
                          for d in [-1, 1] + [0]*22], n)


def square(c, c_plain, sign):
    a = multiply(c, c)
    for i, x in c_plain.items():
        a[2*i] += sign*x
    assert all(x % 2 == 0 for x in a.values())
    return Counter({i: x//2 for i, x in a.items()})


def vec(c, n):
    assert all(-n <= j <= n or x == 0 for j, x in c.items())
    return [c[i] for i in range(-n, n+1)]


def total(c):
    return sum(c.values())


def og(twined):
    letters = [(1, -1, 1), (1, 1, 1)] + [(1, 0, 1)]*23 + [(1, 0, -1 if twined else 1)]
    sym = graded_powers(letters, 5)
    alt = graded_powers(letters, 4, exterior=True)
    plain_alt = graded_powers([(1, d, 1) for _, d, _ in letters], 2, exterior=True)
    a = sub(sym[5], sym[3])
    b = sub(square(alt[2], plain_alt[2], +1), alt[4], sym[2])
    res = add(a, b)
    y = hilbert(2, twined)[2]
    y0 = hilbert(2, False)[2]
    sym2, wedge2 = [square(y, y0, s) for s in (1, -1)]
    ih = sub(res, sym2, y)
    bps = sub(ih, wedge2) if twined else add(ih, wedge2)
    print("twined" if twined else "ordinary")
    for label, c in (("harmonic fifth", a), ("traceless (2,2)", b),
                     ("resolution", res), ("Y", y), ("Sym^2 Y", sym2),
                     ("IH", ih), ("wedge^2", wedge2), ("BPS", bps)):
        print(f"{label:17} {total(c):6d}", vec(c, 5))
    expected = hilbert(5, twined)[5]
    print("Hilbert 5", vec(expected,5))
    assert total(ih) == (87078 if twined else 123930)
    assert total(bps) == (49152 if twined else 176256)
    assert vec(bps, 5) == vec(expected, 5)
    if twined:
        assert total(add(ih, wedge2)) == 125004


og(False)
og(True)

# Variables track half the cohomological degree relative to the middle.
# The extra +1,-1 eigenlines here have degree zero.
h = graded_powers([(1, d, 1) for d in [-1, 1]+[0]*22], 5)
formula = add(sub(h[5], multiply(h[1],h[3])), h[1])
for _ in range(2):
    formula = add(formula, multiply(h[1], sub(h[2], h[1])))
assert vec(formula, 5) == vec(hilbert(5, True)[5], 5)

# Compact support with scalar inversion. These are samples of identities
# derived as rational functions in the note. No pole limit is taken here.
for i in range(2, 18):
    l = F(i)
    t = 1/(l+1)
    bgl2 = 1/(l*(l+1)*(l*l-1))
    permutation = 1/(l*l-1)
    assert bgl2 + (l+1)*t/l - (t*t+permutation)/2 == t
    assert l**4*bgl2 == ((l*t)**2+l**2*permutation)/2
    assert l**(-4)*t*t - l**(-2)*t*t == (l**(-4)-l**(-3))*t
print("local rational identities at L = 2,...,17: pass")

# Pair contributions including unequal charges. Rank-two Hilbert indices
# a,b satisfy a+b=2(k-3), both odd in even flux and both even in odd flux.
n = 33
trace = [total(c) for c in hilbert(n, True)]
plain = [total(c) for c in hilbert(n, False)]
positive = [1] + [0]*n
for j in range(1, n+1, 2):
    for _ in range(24):
        for i in reversed(range(j, n+1)):
            positive[i] += positive[i-j]
assert positive == trace
assert plain[1] == trace[1] == 24
assert plain[5] == 176256
assert trace[2:4] == [276, 2048]
assert trace[4] == 11202
print("Hilbert signed product through n = 33: pass")
print("rank-two traces n = 0..4:", trace[:5])


def pair(k, parity):
    index = 2*(k-3)
    return F(sum(trace[a]*trace[index-a] for a in range(1-parity, index+1, 2)), 4)


for parity in (0,1):
    compact = [F(0), F(trace[1]), F(trace[5])]
    pairs = [pair(k, parity) for k in (3,4,5)]
    full = [x+y for x,y in zip(compact, pairs)]
    # Divide by q h = 1 - 24 q + 276 q^2 + ...
    relative = [full[0], full[1]+24*full[0], full[2]+24*full[1]+300*full[0]]
    print(("even","odd")[parity],"pair:", *pairs,"total:", *full,"relative:", *relative)
    assert relative == [F(parity,4),168,77760]

# Check flux divisibilities on one hyperbolic plane, with xi=(1,m).
for m in range(-9,10):
    for k in range(3,6):
        s = m+4-k
        assert 8*m-8*s == 8*k-32
        assert (s%2 == 0) == (m%2 == k%2)
print("Mukai squares and divisibilities: pass")
