"""Low polar terms of the signed D Weyl model, including the D2 exchange control."""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial

if not __debug__:
    raise RuntimeError("Leave assertions enabled.")


def series(exponent, n):
    # [z^n] (1-z)^exponent
    a = F(1)
    for j in range(n):
        a *= F(j-exponent, j+1)
    return a


def sign_cycles(perm, signs):
    remaining = set(range(len(perm)))
    out = []
    while remaining:
        i, length, parity = min(remaining), 0, 1
        while i in remaining:
            remaining.remove(i)
            length += 1
            parity *= signs[i]
            i = perm[i]
        out.append((length, parity))
    return out


def enumerate_weyl(n, time):
    rank = n+1 if time else n
    group_order = factorial(rank)*2**(rank-int(time))
    a, b = 0, 0
    for p in permutations(range(rank)):
        for signs in product((-1,1), repeat=rank):
            if time and signs.count(-1)%2 == 0:
                continue
            cycles = sign_cycles(p,signs)
            if any(s == 1 for d,s in cycles):
                continue
            term = F(1, group_order*2**len(cycles))
            a += term
            trace = -sum(d == 1 for d,s in cycles) if time else (-1)**len(cycles)
            b += 24*trace*term
    return a,b


def temporal(n):
    return (series(-F(1,4),n+1)-series(F(1,4),n+1),
            -6*(series(-F(1,4),n)+series(F(1,4),n)))


def spatial(n):
    return series(-F(1,4),n), 24*series(F(1,4),n)


print("n   time X0 X1   space X0 X1   spatial X1 with p=12,24   surface model X1")
for n in range(1,8):
    a,b = temporal(n)
    c,d = spatial(n)
    bu = 24*series(F(3,4),n)
    if n <= 5:
        assert (a,b) == enumerate_weyl(n,True)
        assert (c,d) == enumerate_weyl(n,False)
    print(n, a,b,c,d,d+12*c,d+24*c,bu)
assert temporal(1) == (F(1,4),0)
assert spatial(1) == (F(1,4),-6)
assert temporal(2) == (F(11,64),-F(3,8))
assert spatial(2) == (F(5,32),-F(9,4))

# Single seed SU(2): remove / restore the ordinary G, including charge 2.
g = [1,24,324]
z = [F(1,4),0,30]
i = []
for j, c in enumerate(z):
    i.append(c - sum(i[k]*g[j-k] for k in range(j)))
assert i == [F(1,4),-6,93]
for step in (1,2):
    def rescale(s):
        return [s[j//step] if j%step == 0 else 0 for j in range(2*step+1)]
    ii,gg,zz = map(rescale, (i,g,z))
    assert [sum(ii[k]*gg[j-k] for k in range(j+1)) for j in range(len(zz))] == zz
    assert ii[:2] == list(spatial(1) if step == 1 else temporal(1))
print("D2 cover restores both SU(2) series through intrinsic charge two.")
print("All signed permutations checked through D6.")

# Spatial k=2. Direct centralizer sum for a single negative two-cycle.
def quarter(n):
    rank = n-1
    order = 2 * factorial(rank)*2**rank
    vac, level = [0,0], 0
    # Store vacuum real and imaginary parts separately, scaled by 2^rank.
    for p in permutations(range(rank)):
        for signs in product((-1,1), repeat=rank):
            cycles = sign_cycles(p,signs)
            if any(s == 1 for d,s in cycles):
                continue
            term = 2**(rank-len(cycles))
            for j in range(4):
                if (j + signs.count(-1))%2:
                    continue
                vac[j%2] += term*(1,-1,-1,1)[j]
                # The oscillator and vacuum characters are inverse.
                level += 24*term
    assert vac == [0,0]
    return F(level, order*2**rank)


for n in range(1,7):
    prev = series(-F(1,4),n-1)
    assert quarter(n) == 24*prev
    k2 = 300*spatial(n)[0] - 6*prev + quarter(n)
    assert k2 == 300*spatial(n)[0] + 18*prev
    if n in (1,2):
        assert k2 == (93 if n == 1 else F(411,8))
    print("n =",n,"spatial relative X2 =", k2)
print("All checks passed.")
