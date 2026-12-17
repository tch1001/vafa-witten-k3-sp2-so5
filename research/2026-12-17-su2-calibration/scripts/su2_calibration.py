#!/usr/bin/env python3
"""Calibration of the repo's counting rule on SU(2) = Sp(1) on a K3 surface, charges 2 and 4.

The rule (work/k3-main.md, section 1):  C = lim_{L -> 1} [ F_0 - 1/2 F_1 + 3/8 F_2 ], weighted by the intrinsic
Behrend function of the stack F_0 of pairs (sheaf, Higgs field).  For rank 2 there are no flags of length 2.

Known answer (Tanaka-Thomas, "Vafa-Witten invariants for projective surfaces II: semistable case", Theorem 1.7):
    sum_c VW_{2,c} q^c = 1/4 q^2 eta(q^2)^-24 + 1/2 q^2 [ eta(q^(1/2))^-24 + eta(-q^(1/2))^-24 ],
so the coefficient at charge k is e(K3^[2k-3]) + 1/4 e(K3^[k/2]):  1/4, 0, 30, 3200, 176337 at k = 0..4.

What this script does
  1. the known values from the eta product;
  2. the chart of the Higgs stack at I (x) C^2 (the "diagonal" points), counted over F_p by chart_count.c:
     from the definition for small p, by fibring for p up to 23; flags, strata, the limit q -> 1;
  3. the chart at I + I' (the "off-diagonal" points), counted from the definition;
  4. the Behrend weights: point counts of Milnor fibres, and the Macaulay2 results (normal cones, normal form);
  5. the assembly at charges 2 and 4, the comparison, and the same sum under the other reading of the weight
     (Behrend function of the sheaf chart without the Higgs field).
Run:  python3 -I su2_calibration.py      (needs gcc; reads the *.out.txt files written by the .m2 scripts)
"""
import os, subprocess, sys, itertools
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
NCHECK = [0, 0]
def check(msg, ok):
    NCHECK[0] += 1
    if not ok: NCHECK[1] += 1
    print('  [%s] %s' % ('ok' if ok else 'FAIL', msg))
    return ok

# ---- polynomials in q with rational coefficients, lowest degree first ------------------------------------
def P(*c): return [Fr(x) for x in c]
def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
def pscale(a, s): return [Fr(s) * x for x in a]
def psub(a, b): return padd(a, pscale(b, -1))
def pmul(a, b):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] += x * y
    return r
def ppow(a, n):
    r = P(1)
    for _ in range(n): r = pmul(r, a)
    return r
def pev(a, x): return sum(c * Fr(x) ** i for i, c in enumerate(a))
def pdiv_qm1(a):
    """a / (q - 1), exact"""
    assert pev(a, 1) == 0
    r = [Fr(0)] * (len(a) - 1); carry = Fr(0)
    for i in range(len(a) - 1, 0, -1):
        carry += a[i]; r[i - 1] = carry
    return r
def limit1(num, den):
    """lim_{q->1} num/den for polynomials; cancels common factors (q-1); None if there is a pole"""
    while pev(den, 1) == 0:
        if pev(num, 1) != 0: return None
        num, den = pdiv_qm1(num), pdiv_qm1(den)
    return pev(num, 1) / pev(den, 1)
Q = P(0, 1)
def qpow(n): return [Fr(0)] * n + [Fr(1)]
def interpolate(xs, ys):
    n = len(xs); res = [Fr(0)]
    for i in range(n):
        term = P(ys[i])
        for j in range(n):
            if j != i: term = pscale(pmul(term, P(-xs[j], 1)), Fr(1, xs[i] - xs[j]))
        res = padd(res, term)
    while len(res) > 1 and res[-1] == 0: res.pop()
    return res
def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0: a.pop()
    return a

PRIMES = [3, 5, 7, 11, 13, 17, 19, 23]

# ---------------------------------------------------------------------------------------------
print('1. The known values')
# ---------------------------------------------------------------------------------------------
N = 12
ser = [1] + [0] * N                         # prod (1 - q^n)^-24
for n in range(1, N + 1):
    for _ in range(24):
        for i in range(n, N + 1): ser[i] += ser[i - n]
EK3 = ser                                   # e(K3^[n])
check('e(K3^[n]), n = 0..5, from prod (1-q^n)^-24: 1, 24, 324, 3200, 25650, 176256', EK3[:6] == [1, 24, 324, 3200, 25650, 176256])
# Tanaka-Thomas Theorem 1.7 at r = 2, as a series in t = q^(1/2); eta(x)^-24 = x^-1 prod(1 - x^n)^-24
def tt_rank2(kmax):
    out = {}
    def add(e2, c):                         # exponent of q in half units
        out[e2] = out.get(e2, Fr(0)) + c
    for n in range(N + 1):
        add(4 + 4 * (n - 1), Fr(1, 4) * ser[n])                 # d = 1:  1/4 q^2 eta(q^2)^-24
        for sgn in (1, -1):                                     # d = 2:  1/2 q^2 eta(+-q^(1/2))^-24
            add(4 + (n - 1), Fr(1, 2) * ser[n] * sgn ** (n - 1))
    return [out.get(2 * k, Fr(0)) for k in range(kmax + 1)], all(v == 0 for e, v in out.items() if e % 2)
KNOWN, integral = tt_rank2(4)
check('Tanaka-Thomas rank 2 series has integral powers of q only', integral)
check('known values at charges 0..4: 1/4, 0, 30, 3200, 176337', KNOWN == [Fr(1, 4), 0, 30, 3200, 176337])
check('charge k: e(K3^[2k-3]) + 1/4 e(K3^[k/2]);  176337 = 176256 + 81', KNOWN[4] == EK3[5] + Fr(EK3[2], 4) and KNOWN[2] == EK3[1] + Fr(EK3[1], 4))

# ---------------------------------------------------------------------------------------------
print('\n2. The chart at I (x) C^2:  x in sl_2^(2n), mu = sum [x,x], Phi in sl_2, stabiliser SL_2')
# ---------------------------------------------------------------------------------------------
exe = os.path.join('/tmp', 'chart_count_%d' % os.getpid())
subprocess.check_call(['gcc', '-O2', '-o', exe, os.path.join(HERE, 'chart_count.c')])
def run(mode, p, n):
    v = [int(x) for x in subprocess.check_output([exe, mode, str(p), str(n)]).split()]
    keys = ['p', 'n', 'N0', 'A', 'B', 'A00', 'B00', 'A0n', 'B0n', 'A0s', 'B0s', 'A0t', 'B0t', 'Anil', 'Bnil', 'XNIL', 'MF']
    return dict(zip(keys, v))
SL2 = pmul(Q, psub(qpow(2), P(1)))                          # |SL_2(F_q)| = q (q^2 - 1)

def closed(n):
    d = 2 * n
    c = {}
    if n == 1: c['N0'] = psub(padd(qpow(4), qpow(3)), Q)                       # commuting pairs in sl_2
    else:      c['N0'] = psub(padd(qpow(9), qpow(8)), qpow(5))                 # [x1,x2] + [x3,x4] = 0
    c['A'] = padd(c['N0'], pmul(psub(qpow(3), P(1)), qpow(d)))                 # Phi != 0: x in Z(Phi)^d, a line
    borel = psub(padd(qpow(2 * d - 1), qpow(d)), qpow(d - 1))                  # split quadric of rank 2d in b^d
    c['B'] = pmul(padd(Q, P(1)), padd(borel, pmul(psub(qpow(2), P(1)), qpow(d))))
    one = P(1); qm, qp = psub(Q, one), padd(Q, one)
    c['A00'], c['B00'] = one, qp
    c['A0n'] = c['B0n'] = pmul(qm, qp)
    c['A0s'] = pscale(pmul(pmul(Q, qp), qm), Fr(1, 2)); c['B0s'] = pscale(c['A0s'], 2)
    c['A0t'] = pscale(pmul(pmul(Q, qm), qm), Fr(1, 2)); c['B0t'] = P(0)
    c['XNIL'] = pmul(psub(qpow(d), one), qp)
    c['Anil'] = c['Bnil'] = pmul(c['XNIL'], Q)
    c['MF'] = pmul(psub(qpow(3 * d), c['N0']), qpow(2))
    return c

DIAG = {}
for n in (1, 2):
    d = 2 * n
    print('  n = %d  (Ext^1(I,I) of dimension %d; charge %d)' % (n, d, 2 * n))
    cf = closed(n)
    brute_primes = [3, 5, 7] if n == 1 else [3, 5]
    data = {}
    okb = True
    for p in brute_primes:
        b = run('brute', p, n); f = run('fib', p, n)
        okb &= all(b[k] == f[k] for k in b if k != 'MF')
        data[('b', p)] = b
    check('n=%d: enumeration of every (x, Phi) from the definition agrees with the fibred count, p = %s' % (n, brute_primes), okb)
    for p in PRIMES: data[p] = run('fib', p, n)
    tot_keys = ['N0', 'A', 'B', 'A00', 'B00', 'A0n', 'B0n', 'A0s', 'B0s', 'A0t', 'B0t']
    check('n=%d: N0, A, B and the x = 0 strata equal the closed forms at p = 3..23' % n,
          all(data[p][k] == pev(cf[k], p) for p in PRIMES for k in tot_keys))
    sp = [p for p in PRIMES if data[p]['XNIL'] >= 0]
    check('n=%d: nullcone strata equal the closed forms at p = %s: (q^%d-1)(q+1) points x, q Higgs fields and one flag each' % (n, sp, d),
          all(data[p][k] == pev(cf[k], p) for p in sp for k in ('XNIL', 'Anil', 'Bnil')))
    mfp = [p for p in brute_primes if data[('b', p)]['MF'] >= 0]
    check('n=%d: #{f = 1} = (q^%d - N0) q^2 at p = %s' % (n, 3 * d, mfp), all(data[('b', p)]['MF'] == pev(cf['MF'], p) for p in mfp))
    if n == 1:
        ok = True
        for k in ('N0', 'A', 'B'):
            pol = interpolate(PRIMES[:7], [data[p][k] for p in PRIMES[:7]])
            ok &= trim(pol) == trim(cf[k]) and pev(pol, 23) == data[23][k]
        check('n=1: N0, A, B interpolated from seven primes are the closed forms; the eighth prime is reproduced', ok)
    # whole chart
    whole = limit1(psub(cf['A'], pscale(cf['B'], Fr(1, 2))), SL2)
    check('n=%d: whole chart, (A - B/2)/|SL_2| has no pole at q = 1 and tends to %s' % (n, Fr(1, 4) + n), whole == Fr(1, 4) + n)
    lims = {}
    for t in ('00', '0n', '0s', '0t', 'nil'):
        lims[t] = limit1(psub(cf['A' + t], pscale(cf['B' + t], Fr(1, 2))), SL2)
    print('        fibre over the polystable point, F_0 - 1/2 F_1 by stratum:')
    for t, name in (('00', 'x = 0, Phi = 0'), ('0n', 'x = 0, Phi nilpotent'), ('0s', 'x = 0, Phi split semisimple'),
                    ('0t', 'x = 0, Phi nonsplit semisimple'), ('nil', 'nonsplit self-extensions with their Higgs fields')):
        print('          %-48s %s' % (name, lims[t]))
    check('n=%d: strata limits are -1/4, 1/2, 0, 0, %d/2' % (n, d),
          [lims[t] for t in ('00', '0n', '0s', '0t', 'nil')] == [Fr(-1, 4), Fr(1, 2), 0, 0, Fr(d, 2)])
    check('n=%d: the fibre sums to the same number as the whole chart, %s' % (n, whole), sum(lims.values()) == whole)
    DIAG[n] = dict(lims=lims, total=whole, cf=cf)

# ---------------------------------------------------------------------------------------------
print('\n3. The chart at I + I\' (two different sheaves):  a, b in C^m, moment map a.b, Higgs field c, stabiliser G_m')
# ---------------------------------------------------------------------------------------------
def offdiag(p, m):
    """count Crit of c*(a.b) on F_p^(2m+1) from the definition, with flags and strata"""
    A = B = A0 = B0 = Aa = Ba = MF = 0
    rng = range(p)
    for a in itertools.product(rng, repeat=m):
        for b in itertools.product(rng, repeat=m):
            s = sum(x * y for x, y in zip(a, b)) % p
            az, bz = not any(a), not any(b)
            for c in rng:
                if (c * s) % p == 1: MF += 1
                if s or (c and not (az and bz)): continue        # d/dc: a.b = 0;  d/da: c b = 0;  d/db: c a = 0
                fl = int(az) + int(bz)                            # the sub I survives iff one extension class vanishes
                A += 1; B += fl
                if az and bz: A0 += 1; B0 += fl
                elif az or bz: Aa += 1; Ba += fl
    return A, B, A0, B0, Aa, Ba, MF
OFF = {}
for m in (0, 2):
    one = P(1); qm = psub(Q, one)
    cone = P(1) if m == 0 else padd(psub(qpow(3), Q), qpow(2))          # #{a.b = 0}
    cA = padd(cone, qm); cB = pscale(padd(qpow(m), qm), 2)
    cA0, cB0 = Q, pscale(Q, 2)
    cAa = cBa = pscale(psub(qpow(m), one), 2)
    cMF = psub(qpow(2 * m), cone)
    ps = [3, 5, 7, 11] if m == 2 else PRIMES
    ok = True
    for p in ps:
        ok &= offdiag(p, m) == tuple(pev(x, p) for x in (cA, cB, cA0, cB0, cAa, cBa, cMF))
    check('m=%d: counts from the definition equal the closed forms at p = %s' % (m, ps), ok)
    whole = limit1(psub(cA, pscale(cB, Fr(1, 2))), qm)
    split = limit1(psub(cA0, pscale(cB0, Fr(1, 2))), qm)
    ext = limit1(psub(cAa, pscale(cBa, Fr(1, 2))), qm)
    check('m=%d: split sheaf with any Higgs field gives 0 (two flags), the two families of nonsplit extensions give %d, whole chart %d'
          % (m, m, m), split == 0 and ext == m == whole)
    check('m=%d: Milnor fibre at the origin, #{c (a.b) = 1} = q^%d - #{a.b = 0}, vanishes at q = 1' % (m, 2 * m), pev(cMF, 1) == 0)
    OFF[m] = ext

# ---------------------------------------------------------------------------------------------
print('\n4. Behrend weights of the Higgs charts')
# ---------------------------------------------------------------------------------------------
for n in (1, 2):
    check('n=%d: origin of the diagonal chart: f is homogeneous, Milnor fibre {f = 1} has (q^%d - N0) q^2 points, Euler number 0, weight 1'
          % (n, 6 * n), pev(DIAG[n]['cf']['MF'], 1) == 0)
# (0, Phi), Phi != 0: Morse-Bott.  rank of the Hessian of x -> tr(Phi mu(x)) is 4n for every Phi != 0, and Crit is smooth of dim 3 + 2n
def hess_rank(p, phi, n):
    """rank over F_p of the bilinear form (x, y) -> tr(Phi (mu(x+y) - mu(x) - mu(y))) on sl_2^(2n)"""
    def comm(x, y): return ((x[1]*y[2] - y[1]*x[2]) % p, (2*(x[0]*y[1] - y[0]*x[1])) % p, (2*(x[2]*y[0] - y[2]*x[0])) % p)
    def tr(f, m): return (2*f[0]*m[0] + f[1]*m[2] + f[2]*m[1]) % p
    dim = 6 * n
    basis = []
    for i in range(dim):
        v = [[0, 0, 0] for _ in range(2 * n)]; v[i // 3][i % 3] = 1; basis.append(v)
    def mu(x):
        s = [0, 0, 0]
        for k in range(n):
            c = comm(x[2*k], x[2*k+1]); s = [(s[t] + c[t]) % p for t in range(3)]
        return s
    def addv(x, y): return [[(x[i][t] + y[i][t]) % p for t in range(3)] for i in range(2 * n)]
    M = [[(tr(phi, mu(addv(basis[i], basis[j]))) - tr(phi, mu(basis[i])) - tr(phi, mu(basis[j]))) % p for j in range(dim)] for i in range(dim)]
    r = 0; M = [row[:] for row in M]
    for col in range(dim):
        piv = next((i for i in range(r, dim) if M[i][col]), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]; inv = pow(M[r][col], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(dim):
            if i != r and M[i][col]: M[i] = [(a - M[i][col] * b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r
ok = True
for p in (3, 5, 7):
    for phi in itertools.product(range(p), repeat=3):
        if any(phi):
            ok &= hess_rank(p, phi, 1) == 4 and hess_rank(p, phi, 2) == 8
check('(0, Phi), Phi != 0: Hessian rank 4n for every Phi != 0 (p = 3, 5, 7) = codimension of the smooth critical locus; Morse-Bott, even rank, weight 1', ok)
# nonsplit point (e,0,..; c e): normal form  f = 2 u ph - 2 v pl - 2 pe * (a3 c4 - a4 c3)   (normal_form.m2)
def read(name):
    path = os.path.join(HERE, name)
    return open(path).read() if os.path.exists(path) else ''
nf = read('normal_form.out.txt')
check('normal_form.m2 (Macaulay2, exact): the normal form at a nonsplit point holds and the substitution has Jacobian (1+bt)^2',
      'normal form identity holds exactly' in nf and 'exit 0' in nf)
#   Phi = c e with c != 0: pe is a unit, f is a nondegenerate quadratic form in 8 of the 15 variables; Crit is smooth of dimension 7.
#   Phi = 0: f = Q_4 + psi * q_4 in 9 variables, weighted homogeneous, Milnor fibre {f = 1}:
def mf_reduced(p):
    cnt = 0
    r = range(p)
    q4 = {}
    for y in itertools.product(r, repeat=4): q4[y] = (y[0] * y[3] - y[1] * y[2]) % p
    nq = [0] * p                                   # number of (u, ph, v, pl) with 2 u ph - 2 v pl = s
    for w in itertools.product(r, repeat=4): nq[(2 * w[0] * w[1] - 2 * w[2] * w[3]) % p] += 1
    for psi in r:
        for y, v in q4.items(): cnt += nq[(1 + 2 * psi * v) % p]
    return cnt
M4 = psub(qpow(4), padd(psub(qpow(3), Q), qpow(2)))                     # #{psi q_4 = 1} = #{q_4 != 0}
cMFr = padd(pmul(M4, padd(psub(qpow(3), Q), qpow(2))), pmul(psub(qpow(5), M4), psub(qpow(3), Q)))
check('nonsplit point with Phi = 0: #{2 u ph - 2 v pl - 2 psi q_4 = 1} equals its closed form at p = 3, 5, 7 and vanishes at q = 1: weight 1',
      all(mf_reduced(p) == pev(cMFr, p) for p in (3, 5, 7)) and pev(cMFr, 1) == 0)
w = read('weights.out.txt')
check('weights.m2 (Macaulay2, normal cone): Behrend function -1 = (-1)^5 at the origin of Crit psi*(y1 y4 - y2 y3)',
      'Behrend function at the origin: -1 ;  (-1)^5' in w)
check('weights.m2 (Macaulay2, normal cone): Behrend function -1 = (-1)^9 at the origin of the charge 2 diagonal chart',
      'Behrend function at the origin: -1 ;  (-1)^9' in w and 'exit 0' in w)
print('        so every point over the strictly semistable locus has weight 1, as the stable points do.')

# ---------------------------------------------------------------------------------------------
print('\n5. Assembly')
# ---------------------------------------------------------------------------------------------
def C2(n): return n * (n - 1) // 2
# charge 2: class 2w, w = (1,0,0), M(w) = K3; no stable sheaves; Ext^1(I_x, I_y) = 0 for x != y; n = 1
c2 = 0 + C2(EK3[1]) * OFF[0] + EK3[1] * DIAG[1]['total']
print('        charge 2:  stable 0  +  %d pairs * %d  +  %d * %s  =  %s' % (C2(24), OFF[0], EK3[1], DIAG[1]['total'], c2))
check('charge 2: the rule gives 30, the known value', c2 == 30 == KNOWN[2])
# charge 4: class 2w, w = (1,0,-1), M(w) = K3^[2]; Ext^1(I_Z, I_Z') = C^2; n = 2
E_OG10, FIB_SIGMA, FIB_OMEGA = 176904, 2, 4       # O'Grady's resolution: fibres P^1 over Sym^2 minus diagonal, a 3-dim quadric over the diagonal
pairs = C2(EK3[2])
stable = E_OG10 - FIB_SIGMA * pairs - FIB_OMEGA * EK3[2]
check('stable sheaves of class 2w: 176904 - 2*52326 - 4*324 = 70956', stable == 70956 and pairs == 52326)
c4 = stable + pairs * OFF[2] + EK3[2] * DIAG[2]['total']
print('        charge 4:  stable %d  +  %d pairs * %d  +  %d * %s  =  %s' % (stable, pairs, OFF[2], EK3[2], DIAG[2]['total'], c4))
check('charge 4: the rule gives 70956 + 104652 + 729 = 176337, the known value', c4 == 176337 == KNOWN[4])
check('same sum without the 1/4 per diagonal point is e(K3^[5]) = 176256', stable + 2 * pairs + 2 * EK3[2] == EK3[5])

wc = read('weights_charge4_cone.out.txt')
check('weights_charge4.m2: normal cone of the charge 4 Higgs chart on C^15 has components of dimension 9, 6, 7 with '
      'multiplicity 1, 2, 1; Behrend function -4 + 2*3 - 3 = -1 at I (x) C^2',
      all(t in wc for t in ('support dim 9, multiplicity 1', 'support dim 6, multiplicity 2', 'support dim 7, multiplicity 1',
                            'Behrend function at the origin: -1', 'exit 0')))

print('\n   The other reading of the weight: Behrend function (Euler obstruction) of the sheaf chart, no Higgs direction')
# Eu at I (x) C^2: 2 at charge 2 (weights.m2), 4 at charge 4 (hand value, and weights_charge4.m2 when it has run);
# Eu at a nonsplit self-extension: 1 at charge 2 (smooth point), 2 at charge 4 (rank 4 quadric, by the normal form)
check('weights.m2: Euler obstruction 2 for the rank 4 quadric cone and for the commuting pairs in sl_2', 'rank 4 quadric cone: 2' in w and 'Eu = 2' in w)
w4 = read('weights_charge4_eu.out.txt')
eu4_machine = 'Euler obstruction at the vertex: 4' in w4
print('        Euler obstruction 4 at the vertex of mu^-1(0) in sl_2^4: hand value%s' % (', confirmed by weights_charge4.m2' if eu4_machine else ' (the Macaulay2 run of this number, weights_charge4.m2 eu, did not finish in 28 minutes)'))
def alt(n, eu0, eunil):
    l = DIAG[n]['lims']
    return eu0 * (l['00'] + l['0n'] + l['0s'] + l['0t']) + eunil * l['nil']
alt2 = EK3[1] * alt(1, 2, 1)
alt4 = stable + pairs * OFF[2] + EK3[2] * alt(2, 4, 2)
print('        charge 2: 24 * %s = %s   (known 30)' % (alt(1, 2, 1), alt2))
print('        charge 4: 70956 + 104652 + 324 * %s = %s   (known 176337)' % (alt(2, 4, 2), alt4))
check('sheaf-chart reading fails: 36 at charge 2 and 177228 at charge 4, off by 6 and 891, all from the diagonal stratum',
      alt2 == 36 and alt4 == 177228 and alt4 - c4 == 891 == EK3[2] * Fr(11, 4))

print('\n   Consequence for the SO(5) odd count at charge 5 (research/2026-12-17-charge5-odd)')
# its "rule" column used weight 2 at S (x) P (Euler obstruction of the rank 8 quadric x+ . x- = 0); the Higgs chart there is
# Crit z*(x+ . x-), the m = 4 case of section 3, with weight 1
cone8 = padd(psub(qpow(7), qpow(3)), qpow(4))
check('Milnor fibre of z*(x+ . x-) on C^9: q^8 - (q^7 + q^4 - q^3) vanishes at q = 1, weight 1 at S (x) P', pev(psub(qpow(8), cone8), 1) == 0)
b1 = w[w.find('(1b)'):w.find('(2)')] if '(1b)' in w else ''
check('weights.m2 (1b): normal cone of Crit z*(x+ . x-) on C^9 gives Behrend function -1 = (-1)^9 at S (x) P',
      'Behrend function at the origin: -1' in b1 and 'support dim 7, multiplicity 1, Eu at 0 = 2' in b1)
odd_rule, odd_one, even_rule, even_one = 132162, 129561, 129408, 128256
odd_fixed = odd_rule - 276 * Fr(1, 4)
check('odd charge 5 with that weight set to 1: 132162 - 69 = 132093; the weight-1 column 129561 does not change', odd_fixed == 132093)
print('        odd - even at charge 5: %s (rule columns, corrected), %s (weight 1); the bridge at shift 6 wants 6219 or 3147' % (odd_fixed - even_rule, odd_one - even_one))

print('\n%d checks, %d failed' % tuple(NCHECK))
os.remove(exe)
sys.exit(1 if NCHECK[1] else 0)
