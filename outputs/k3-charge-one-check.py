"""Direct finite flag calculation for the numerical self-dual local model.
Python 3.9+. Uses no rank-series formula in the flag summation.
"""
from math import comb
from functools import lru_cache
from fractions import Fraction as F


def binomial(s, n):
    out = F(1)
    for i in range(n):
        out *= (s-i)/(i+1)
    return out


@lru_cache(None)
def compositions(n):
    if n == 0:
        return [()]
    return [(i,)+rest for i in range(1,n+1) for rest in compositions(n-i)]


def evaluated_numerator(n,L):
    # L is a sample in Q. Count ranks by adjoining columns, with no use of
    # the normalized nullity moments from the proof.
    h = [1,2-L]
    for d in range(2,2*n+1):
        x = L**(d-1)
        h.append((1-(L-1)*x)*h[-1]+x*(x-1)*h[-2])

    def sp(j):
        out = L**(j*j)
        for i in range(1,j+1):
            out *= L**(2*i)-1
        return out

    def gl(j):
        out = 1
        for i in range(j):
            out *= L**j-L**i
        return out

    total = F(0)
    for b in range(n+1):
        r = n-b
        for flag in compositions(b):
            dist = {0:1}
            size = 0
            levi = sp(r)
            for block in flag:
                levi *= gl(block)
                size += block
                # In a block upper triangular matrix, each next column
                # lives in an increasing coordinate space of this size.
                for _ in range(block):
                    new = {}
                    for rank, count in dist.items():
                        new[rank] = new.get(rank,0) + count*L**rank
                        new[rank+1] = new.get(rank+1,0) + count*(L**size-L**rank)
                    dist = new
            assert sum(dist.values()) == L**((b*b+sum(i*i for i in flag))//2)
            dim_levi = r*(2*r+1)+sum(i*i for i in flag)
            dim_radical = (n*(2*n+1)-dim_levi)//2
            flagvar = F(sp(n),levi*L**dim_radical)
            signed = 0
            for rank,count in dist.items():
                t = b-rank
                free = 2*r*rank + (b*(b+1)-t*(t+1))//2
                signed += count*L**free*h[2*r+t]
            total += binomial(F(-1,2),len(flag))*flagvar*signed
    # Numerator degree is at most dim Sp(2n).
    return total


def direct(n):
    deg = n*(2*n+1)
    # Samples L=2,... avoid all denominators. Reconstruct by differences.
    values = [evaluated_numerator(n,L) for L in range(2,deg+4)]
    # Build Newton basis in x=L-1, retaining coefficients through degree n.
    basis = [F(1)]+[F(0)]*n
    out = [F(0)]*(n+1)
    for i in range(deg+1):
        out = [v+values[0]*b for v,b in zip(out,basis)]
        values = [y-x for x,y in zip(values,values[1:])]
        basis = [((basis[j-1] if j else 0) - (i+1)*basis[j]) / (i+1)
                 for j in range(n+1)]
    assert values == [0] and not any(out[:n])
    lead = 1
    for j in range(1,n+1):
        lead *= 2*j
    return 24*out[n]/lead


if __name__ == "__main__":
    for n in range(1,7):
        ans = direct(n)
        series = 24*(-1)**n*binomial(F(3,4),n)
        assert ans == series
        print("Sp(%d)  direct %s   rank series %s" % (n, ans, series))
