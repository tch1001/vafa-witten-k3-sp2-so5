"""Check a necessary relation for the global Sp(2) and SO(5)+ series on K3.

Run with Python 3.9 or later. The inputs are modular hypotheses, not
instanton counts. See sp2-so5-first-test.html for the proof and conventions.
"""
from fractions import Fraction
from math import comb

N = 3
ONE = [1] + [0] * N
C = 2**12


def multiply(a, b):
    """Product in Q[q]/(q^4), with coefficients in ascending order."""
    return [sum(a[i] * b[k-i] for i in range(k+1)) for k in range(N+1)]


def factor(d, exponent, sign=-1):
    """Expand (1 + sign*q^d)^exponent through degree N."""
    out = ONE.copy()
    for i in range(1, N//d+1):
        coeff = (comb(exponent, i) if exponent >= 0
                 else (-1)**i * comb(i-exponent-1, i))
        out[i*d] = coeff * sign**i
    return out


def kernel():
    p, dlog = ONE.copy(), ONE.copy()
    for m in range(1, N+1):
        p = multiply(p, multiply(factor(m, 12), factor(2*m, 12)))
        for i in range(1, N//m+1):
            dlog[i*m] += 24*m*(-1)**(i-1)
    print("P =", p, " D =", dlog)
    return multiply(p, dlog)


def raw_basis(j):
    """q^3 h^j/P using h = q^-1 product (1-q^m)^24/(1-q^(2m))^24."""
    a = ONE.copy()
    for m in range(1, N+1):
        a = multiply(a, factor(m, 24*j-12))
        a = multiply(a, factor(2*m, -24*j-12))
    return ([0]*(N-j) + a)[:N+1]


def rank(rows):
    matrix = [list(map(Fraction, row)) for row in rows]
    r = 0
    for col in range(len(matrix[0])):
        pivot = next((i for i in range(r, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[r], matrix[pivot] = matrix[pivot], matrix[r]
        for i in range(r+1, len(matrix)):
            scale = matrix[i][col] / matrix[r][col]
            matrix[i] = [x-scale*y for x, y in zip(matrix[i], matrix[r])]
        r += 1
    return r


def main():
    weights = kernel()[::-1]
    print("Weights in charge order =", weights)
    assert weights == [872, -222, 12, 1]

    def functional(a):
        return sum(w*x for w, x in zip(weights, a))

    pairs = []
    for j in range(-N, N+1):
        a = raw_basis(j)
        b = [Fraction(C)**(j+1)*x for x in raw_basis(-j)]
        assert functional(a) == int(j == 0)
        assert functional(b) == C*functional(a)
        pairs.append((a, b))
    ranks = [rank([a[:n]+b[:n] for a, b in pairs]) for n in range(1, N+2)]
    print("Ranks through charges 0, 1, 2, 3 =", ranks)
    assert ranks == [2, 4, 6, 7]
    assert rank([a+b[:3] for a, b in pairs]) == 7
    print("All seven basis pairs satisfy L(B) = 4096 L(A).")
    print("The first seven entries a0,...,a3,b0,...,b2 determine b3 uniquely.")


if __name__ == "__main__":
    main()
