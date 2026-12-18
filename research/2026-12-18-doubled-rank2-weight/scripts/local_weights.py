#!/usr/bin/env python3
"""Local weights of the doubled rank-2 (O(2)) points, by finite-field counts.

Standard library only. Every motive below is a count over F_q, done by
brute-force enumeration for small odd primes q and checked against a closed
form; the weight is the closed form at q -> 1 (evaluated exactly at
q = 1 + 10^-40 with Fractions and rounded to 1/1024).

Models (derived by hand, see the note):
  * self-dual (SP2) charts at X(x)W (even) and S0(x)W + O_p[-1] (odd):
    V = U (x) W, U = F_q^2 with symplectic form, W = F_q^2 with a
    nondegenerate quadratic form Q, group O(Q) (times O(1) in the odd case),
    Higgs field phi in so(W) forced to 0 on the fibre; fibre over the
    polystable point = {mu(u) = 0, u Q^-1 u^T = 0}.
  * eps_sd = F0 - 1/2 F1 (Bu's coefficients 1, -1/2; no n = 2 term exists).
  * linear calibrations: SU(2) 2v0 on K3 (commuting nilpotent triples in
    sl2, Joyce-Song 1 + 1/4), SO(3) one point on a rigid twisted S0 (2).
  * Sp(4) charge 0 (O^4): Springer counts, eps_sd with 1, -1/2, 3/8.
"""
import sys
from fractions import Fraction as Fr
from itertools import product

PRIMES = [3, 5, 7]

def nonres(q):
    return next(d for d in range(2, q) if pow(d, (q - 1) // 2, q) == q - 1)

def mat_mul(A, B, q):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) % q
             for j in range(len(B[0]))] for i in range(len(A))]

def transpose(A):
    return [list(r) for r in zip(*A)]

def inv2(A, q):
    det = (A[0][0] * A[1][1] - A[0][1] * A[1][0]) % q
    di = pow(det, q - 2, q)
    return [[A[1][1] * di % q, -A[0][1] * di % q], [-A[1][0] * di % q, A[0][0] * di % q]]

def forms(q):
    d = nonres(q)
    return {"split": [[0, 1], [1, 0]], "nonsplit": [[1, 0], [0, (-d) % q]]}

def orth_group(Q, q):
    G = []
    for a, b, c, e in product(range(q), repeat=4):
        g = [[a, b], [c, e]]
        if mat_mul(mat_mul(transpose(g), Q, q), g, q) == [[x % q for x in r] for r in Q]:
            G.append(g)
    return G


def sd_fibre_count(Q, q, twist=1):
    """#{u in U(x)W : twist*mu(u) = 0, twist*(u Q^-1 u^T) = 0}; u a 2x2 matrix u[i][a]."""
    Qi = inv2(Q, q)
    A = [[0, 1], [q - 1, 0]]                  # Q J = A antisymmetric
    J = mat_mul(Qi, A, q)                     # generator of so(W, Q)
    om = [[0, 1], [q - 1, 0]]                 # symplectic form on U
    n = 0
    for e in product(range(q), repeat=4):
        u = [[e[0], e[1]], [e[2], e[3]]]
        Ju = mat_mul(u, transpose(J), q)      # (1 (x) J) u : (Ju)[j][b] = sum_c J[b][c] u[j][c]
        mu = sum(om[i][j] * Q[a][b] * u[i][a] * Ju[j][b]
                 for i in range(2) for j in range(2) for a in range(2) for b in range(2)) % q
        G = mat_mul(mat_mul(u, Qi, q), transpose(u), q)
        if (twist * mu) % q == 0 and all((twist * x) % q == 0 for r in G for x in r):
            n += 1
    return n

def flag_stabiliser(Q, q, line):
    G = orth_group(Q, q)
    def keeps(g):
        v = [sum(g[i][k] * line[k] for k in range(2)) % q for i in range(2)]
        return (v[0] * line[1] - v[1] * line[0]) % q == 0
    return sum(1 for g in G if keeps(g))

def limit(f):
    h = Fr(1, 10 ** 40)
    v = f(1 + h)
    return Fr(round(v * 1024), 1024), float(v - Fr(round(v * 1024), 1024))

out = []
def say(*a):
    s = " ".join(str(x) for x in a)
    out.append(s); print(s)

say("== O(2) torsors and parabolics (brute force) ==")
for q in PRIMES:
    F = forms(q)
    os_ = len(orth_group(F["split"], q)); on = len(orth_group(F["nonsplit"], q))
    P = flag_stabiliser(F["split"], q, [1, 0])
    say(f"q={q}: |O(split)|={os_} (2(q-1)={2*(q-1)}), |O(nonsplit)|={on} (2(q+1)={2*(q+1)}),"
        f" stabiliser of an isotropic line={P} (q-1={q-1}),"
        f" sum 1/|O| = {Fr(1,os_)+Fr(1,on)} = q/(q^2-1): {Fr(1,os_)+Fr(1,on)==Fr(q,q*q-1)}")

say("\n== self-dual chart: fibre counts ==")
for q in PRIMES:
    F = forms(q); d = nonres(q)
    ns = sd_fibre_count(F["split"], q); nn = sd_fibre_count(F["nonsplit"], q)
    ns_t = sd_fibre_count(F["split"], q, twist=d); nn_t = sd_fibre_count(F["nonsplit"], q, twist=d)
    # attracting locus for the split form: u with no f_- component, inside the fibre
    att = 0     # u with no f_- component (f_+ = (1,0), f_- = (0,1) for the split form), inside the fibre
    Qs = F["split"]; Qi = inv2(Qs, q); Jm2 = mat_mul(Qi, [[0, 1], [q - 1, 0]], q); om = [[0, 1], [q - 1, 0]]
    for e in product(range(q), repeat=2):
        u = [[e[0], 0], [e[1], 0]]
        Ju = mat_mul(u, transpose(Jm2), q)
        mu = sum(om[i][j]*Qs[a_][b_]*u[i][a_]*Ju[j][b_] for i in range(2) for j in range(2) for a_ in range(2) for b_ in range(2)) % q
        G = mat_mul(mat_mul(u, Qi, q), transpose(u), q)
        att += (mu == 0 and all(x == 0 for r in G for x in r))
    say(f"q={q}: split fibre {ns} (2q^2-1={2*q*q-1}), nonsplit fibre {nn} (1),"
        f" O(1)-twisted: {ns_t}, {nn_t}; attracting locus q^2={att}")
    assert ns == 2*q*q-1 and nn == 1 and ns_t == ns and nn_t == nn

def sd_even(q):  # per X; odd model identical (O(1) torsors sum to 1, twisted counts equal)
    F0 = Fr(2*q*q-1, 2*(q-1)) + Fr(1, 2*(q+1))
    F1 = Fr(q*q, q-1)
    return F0 - Fr(1, 2)*F1
def sd_odd(q):
    F0 = sum(Fr(2*q*q-1, 2*(q-1)*2) + Fr(1, 2*(q+1)*2) for _eps in (0, 1))
    F1 = sum(Fr(q*q, (q-1)*2) for _eps in (0, 1))
    return F0 - Fr(1, 2)*F1
def sd_twisted(q):  # orientation twisted by det of O(2): nonsplit torsor counts with -1
    F0 = Fr(2*q*q-1, 2*(q-1)) - Fr(1, 2*(q+1))
    return F0 - Fr(1, 2)*Fr(q*q, q-1)
def kappa(q):
    return Fr(1, 2*(q-1)) + Fr(1, 2*(q+1)) - Fr(1, 2)*Fr(1, q-1)
def kappa_tw(q):
    return Fr(1, 2*(q-1)) - Fr(1, 2*(q+1)) - Fr(1, 2)*Fr(1, q-1)
say("\n== self-dual weights at q -> 1 ==")
for name, f in [("b (even, X(x)W, per X)", sd_even), ("a (odd, S0(x)W + point, per point)", sd_odd),
                ("kappa (rigid S0(x)W)", kappa), ("a or b, det-twisted orientation", sd_twisted),
                ("kappa, det-twisted orientation", kappa_tw)]:
    say(f"{name}: {limit(f)[0]}   (residual {limit(f)[1]:.1e})")
say("split of b: origin", limit(lambda q: Fr(1,2*(q-1))+Fr(1,2*(q+1))-Fr(1,2)*Fr(1,q-1))[0],
    "+ half-split extensions", limit(lambda q: Fr(2*q*q-2, 2*(q-1)) - Fr(1,2)*Fr(q*q-1,q-1))[0])

say("\n== linear calibration 1: SU(2), class 2[I_p] on K3 (Joyce-Song/Toda: 1 + 1/4 per point, 30 in all) ==")
def sl2_nilpotents(q):
    return [(a, b, c) for a, b, c in product(range(q), repeat=3) if (a*a + b*c) % q == 0]  # [[a,b],[c,-a]]
def comm(x, y, q):
    a, b, c = x; e, f, g = y
    X = [[a, b], [c, -a]]; Y = [[e, f], [g, -e]]
    return mat_mul(X, Y, q) == mat_mul(Y, X, q)
for q in PRIMES:
    N = sl2_nilpotents(q)
    trip = sum(1 for x in N for y in N if comm(x, y, q) for z in N if comm(x, z, q) and comm(y, z, q))
    pair = sum(1 for x in N for y in N if comm(x, y, q))
    say(f"q={q}: nilpotent sl2 elements {len(N)} (q^2), commuting nilpotent pairs {pair} (1+(q+1)(q^2-1)={1+(q+1)*(q*q-1)}),"
        f" triples {trip} (1+(q+1)(q^3-1)={1+(q+1)*(q**3-1)})")
GL2 = lambda q: (q*q-1)*(q*q-q); B = lambda q: (q-1)**2*q
lin3 = lambda q: (q-1)*(Fr(1+(q+1)*(q**3-1), GL2(q)) - Fr(1, 2)*Fr(q**3, B(q)))
lin2 = lambda q: (q-1)*(Fr(1+(q+1)*(q*q-1), GL2(q)) - Fr(1, 2)*Fr(q*q, B(q)))
say("with the Higgs field (threefold chart):", limit(lin3)[0], " -> 24 x this =", 24*limit(lin3)[0])
say("surface chart only (no Higgs field):   ", limit(lin2)[0], " (fails: the Higgs field is needed)")

say("\n== linear calibration 2: SO(3), one point on the rigid twisted S0 (known: P^1 per point, 48 = 24 x 2) ==")
so3 = lambda q: (q-1)*(Fr(2*q*q-1, (q-1)**2) - Fr(1, 2)*2*Fr(q*q, (q-1)**2))
say("per point:", limit(so3)[0])

say("\n== Sp(4) charge 0, O^4 (rule: X_0 = 5/32) and one point on O^4 ==")
def GLo(k, q):
    r = 1
    for i in range(k): r *= q**k - q**i
    return r
def Spo(m, q):
    r = q**(m*m)
    for i in range(1, m+1): r *= q**(2*i) - 1
    return r
A_ = lambda k, q: Fr(q**(k*k-k), GLo(k, q)); S_ = lambda m, q: Fr(q**(2*m*m), Spo(m, q))
x0 = lambda q: S_(2, q) - Fr(1, 2)*(A_(1, q)*S_(1, q) + A_(2, q)) + Fr(3, 8)*A_(1, q)**2
say("X_0 per this method:", limit(x0)[0])
# brute-force check of Springer's count of the nilpotent cone of sp4 over F_3
q = 3
Jm = [[0,0,1,0],[0,0,0,1],[q-1,0,0,0],[0,q-1,0,0]]
def sp4_elements(q):
    # X = [[A, B],[C, -A^T]] with B, C symmetric
    for a in product(range(q), repeat=4):
        for b in product(range(q), repeat=3):
            for c in product(range(q), repeat=3):
                A = [[a[0],a[1]],[a[2],a[3]]]; Bm = [[b[0],b[1]],[b[1],b[2]]]; Cm = [[c[0],c[1]],[c[1],c[2]]]
                yield [[A[0][0],A[0][1],Bm[0][0],Bm[0][1]],[A[1][0],A[1][1],Bm[1][0],Bm[1][1]],
                       [Cm[0][0],Cm[0][1],-A[0][0]%q,-A[1][0]%q],[Cm[1][0],Cm[1][1],-A[0][1]%q,-A[1][1]%q]]
nil = 0
for X in sp4_elements(q):
    X2 = mat_mul(X, X, q); X4 = mat_mul(X2, X2, q)
    if all(v == 0 for r in X4 for v in r): nil += 1
say(f"nilpotent cone of sp4 over F_3: {nil} (Springer q^8 = {3**8})")
say("one point on O^4 (zero flux, charge 1): the Sp(4) moment map u (x) u kills every defect direction,")
say("so the fibre is the charge 0 fibre times BO(1): weight per point", limit(x0)[0],
    "-> charge 1 total 24 x 5/32 =", 24*limit(x0)[0], "(the rule has X_1 = 0)")

say("\n== assembly at charge 4 (other strata as in the rule: 276 each side) ==")
a = limit(sd_odd)[0]; b = limit(sd_even)[0]
say(f"even(4) = 276 + 24 b = {276+24*b}; odd(4) = 276 + 24 a = {276+24*a}; D(4) = 24(a-b) = {24*(a-b)}")
say(f"rule: a = 3, b = 5/4, D(4) = 42; duality: D(4) = 12 kappa = 3, i.e. a - b = 1/8")
opts = sorted({24*(x-y) for x in (limit(sd_odd)[0], limit(sd_twisted)[0]) for y in (limit(sd_even)[0], limit(sd_twisted)[0])})
say("D(4) over every choice of orientation twist on either side:", opts)

if len(sys.argv) > 1:
    open(sys.argv[1], "w").write("\n".join(out) + "\n")
