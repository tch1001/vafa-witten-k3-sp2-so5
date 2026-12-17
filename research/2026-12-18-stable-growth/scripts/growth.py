#!/usr/bin/env python3
"""Growth of the slope-stable symplectic bundles, the growth bound rerun, and what is left of the bridge.

Uses the closed formula for the self-dual slope-stable bundles that stable_bundles.py checks
against the stratum-by-stratum engine (charges 4 to 24):

  Fix(x)  = Lser(x) prod(1 - x^2m)^48  -  x^off sum_i LF2[g_i] x^2i (g_i - 1 + B(x))
  Orth(x) = orthogonal bundles A (x) B over the flux lattice
  S(x)    = Fix(x) - Orth(x)                 slope-stable symplectic bundles, x = charge variable
  Pairs(x)= sums X (+) Y of two different stable rank 2 pieces (stable as symplectic bundles)

Parts: A asymptotics (power law, constants), B regression of the stable rows of the charge 4 to 7
tables, C the growth bound, D the bridge at other weights and with three kinds of defect.
Standard library only.  About one minute.
"""
from fractions import Fraction as Fr
from math import comb, exp, pi, log, factorial
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
K = 400                                   # charges up to K
NCHECK, FAILS = [0], []
def check(msg, ok):
    NCHECK[0] += 1
    if not ok: FAILS.append(msg)
    print(('ok   ' if ok else 'FAIL ') + msg)
T0 = time.time()

def eta_series(a, N):
    """prod_m (1 - q^m)^(-a(m)) up to q^(N-1), by the divisor-sum recurrence."""
    sig = [0] * N
    for d in range(1, N):
        ad = a(d)
        if ad:
            for k in range(d, N, d): sig[k] += d * ad
    p = [0] * N; p[0] = 1
    for n in range(1, N):
        p[n] = sum(sig[k] * p[n - k] for k in range(1, n + 1)) // n
    return p
def smul(a, b, L):
    c = [0] * (L + 1)
    for i, x in enumerate(a[:L + 1]):
        if x:
            for j in range(min(L + 1 - i, len(b))):
                if b[j]: c[i + j] += x * b[j]
    return c

N = 4 * K + 8
LEF = eta_series(lambda m: 24 if m % 2 else (-24 if m % 4 == 2 else 0), N)     # prod (1 + q^(2m-1))^24
LF2 = eta_series(lambda m: 24 - (48 if m % 2 == 0 else 0), N)                   # prod (1-q^m)^-24 (1-q^2m)^48
P96 = eta_series(lambda m: 96, K + 1)
INV48 = eta_series(lambda m: -48 if m % 2 == 0 else 0, K + 1)                   # prod (1 - x^2m)^48
def Bseries(L):
    b = [0] * (L + 1)
    for j in range(0, 25):
        if 2 * j <= L: b[2 * j] += (-1) ** j * comb(24, j)
    for k in range(1, L + 1):
        for r in range(0, L + 1):
            if k + 2 * k * r > L: break
            b[k + 2 * k * r] += 24
            if 2 * k + 2 * k * r <= L: b[2 * k + 2 * k * r] += 48
    return b
BS = Bseries(K)
OFF = {'odd': 3, 'even': 4}
def g_of(parity, i): return 2 * i if parity == 'odd' else 2 * i + 1

def fix_series(parity):
    off = OFF[parity]
    lser = [0] * (K + 1)
    for k in range(4, K + 1): lser[k] = LEF[4 * k - 15]
    first = smul(lser, INV48, K)
    r1 = [0] * (K + 1); r2 = [0] * (K + 1)
    i = 0
    while off + 2 * i <= K:
        g = g_of(parity, i)
        r1[off + 2 * i] = (g - 1) * LF2[g]; r2[off + 2 * i] = LF2[g]; i += 1
    second = smul(r2, BS, K)
    return [first[k] - r1[k] - second[k] for k in range(K + 1)]
def orth_series(parity, exact):
    """orthogonal bundles; flux pair counts 2^20 - 2^10 (both n even), 2^20 + 2^10 (both odd), 2^20 (mixed)
    (stable_bundles.py, brute force).  The pair {alpha, 0}: the member with zero flux is an SU(2) bundle;
    there are none of dimension 2 and 6 (stable_bundles.py), the larger ones are not known and are
    treated like the others (1 pair in 2^19; marked approximate beyond charge 10)."""
    ev = [LF2[n] if n % 2 == 0 else 0 for n in range(K + 1)]
    od = [LF2[n] if n % 2 == 1 else 0 for n in range(K + 1)]
    ee, oo, eo = smul(ev, ev, K), smul(od, od, K), smul(ev, od, K)
    out = [0] * (K + 1)
    for k in range(6, K + 1):
        m = k - 6
        v = (2 ** 19 - 2 ** 9) * ee[m] + (2 ** 19 + 2 ** 9) * oo[m] + 2 ** 20 * eo[m]
        # correction for the zero flux class: dimensions 2 and 6 do not exist
        for n0 in (1, 3):
            n1 = m - n0
            if n1 < 0: continue
            if parity == 'odd' and n1 % 2 == 0: v -= LF2[n0] * LF2[n1]
            if parity == 'even' and n1 % 2 == 1: v -= LF2[n0] * LF2[n1]
        out[k] = v
    return out
def pairs_series(parity):
    off = OFF[parity]
    out = [0] * (K + 1)
    for M in range(0, K + 1 - off):
        t = 0
        for i in range(0, M // 2 + 1):
            j = M - i
            ei, ej = LF2[g_of(parity, i)], LF2[g_of(parity, j)]
            t += ei * ej if i < j else comb(ei, 2)
        out[off + M] = t
    return out

FIX = {p: fix_series(p) for p in OFF}
ORTH = {p: orth_series(p, True) for p in OFF}
S = {p: [FIX[p][k] - ORTH[p][k] for k in range(K + 1)] for p in OFF}
PAIRS = {p: pairs_series(p) for p in OFF}

ref = json.load(open(os.path.join(HERE, '..', 'output', 'stable_bundles.json')))
check('closed formula = stratum engine (stable_bundles.py) for the symplectic bundles, charges 4 to 10, both classes',
      all(S[p][k] == ref['S'][p][str(k)] for p in OFF for k in range(4, 11)))
check('closed formula = stratum engine for the self-dual bundles at every charge the engine ran',
      all(FIX[p][int(k)] == v for p in OFF for k, v in ref['fix_engine'][p].items()))

# ------------------------------------------------------------------------------------------
print('\nA. growth')
# ------------------------------------------------------------------------------------------
print('   stable symplectic bundles s(k), odd class, and the power law (7/32) pi^24 k^23 / 23!')
law = lambda k, c=Fr(7, 32): float(c) * pi ** 24 * k ** 23 / factorial(23)
print('   %5s %34s %14s %14s %12s' % ('k', 's(k)', 's(k)/law', 's(k)/s(k-1)', 'exponent'))
for k in (5, 6, 7, 8, 9, 10, 12, 16, 24, 50, 100, 200, 400):
    s0, s1 = S['odd'][k], S['odd'][k - 1]
    ratio = s0 / s1 if s1 else float('nan')
    expo = log(ratio) / log(k / (k - 1)) if s1 else float('nan')
    print('   %5d %34d %14.6f %14.6f %12.3f' % (k, s0, s0 / law(k), ratio, expo))
check('s(k)/s(k-1) falls towards 1 (no exponential growth): 1.3 at charge 100, 1.06 at charge 400',
      1.2 < S['odd'][100] / S['odd'][99] < 1.3 and 1.05 < S['odd'][400] / S['odd'][399] < 1.07)
check('s(k) is within 1 per cent of (7/32) pi^24 k^23 / 23! from charge 10 on, in both classes',
      all(abs(S[p][k] / law(k) - 1) < 0.01 for p in OFF for k in range(10, K + 1)))
check('all s(k) > 0 for k = 5 .. %d, both classes' % K, all(S[p][k] > 0 for p in OFF for k in range(5, K + 1)))

def ev(series, t): return sum(float(c) * exp(-t * k) for k, c in enumerate(series) if c)
print('\n   generating functions at x = e^-t, times (t/pi)^24   (limits: 1/4, 1/32, 7/32, 1/8)')
print('   %6s %12s %12s %12s %12s' % ('t', 'self-dual', 'orthogonal', 'symplectic', 'pairs'))
okc = True
for t in (0.6, 0.45, 0.3, 0.2, 0.15):
    f = (t / pi) ** 24
    vals = [ev(FIX['odd'], t) * f, ev(ORTH['odd'], t) * f, ev(S['odd'], t) * f, ev(PAIRS['odd'], t) * f]
    print('   %6.2f %12.8f %12.8f %12.8f %12.8f' % (t, *vals))
    okc = okc and abs(vals[0] - 0.25) < 1e-5 and abs(vals[1] - 1 / 32) < 1e-5 and abs(vals[2] - 7 / 32) < 1e-5 and abs(vals[3] - 0.125) < 1e-4
check('constants 1/4 (self-dual), 1/32 (orthogonal), 7/32 (symplectic), 1/8 (pairs) to 5 digits', okc)
okc = all(abs(ev(S['even'], t) * (t / pi) ** 24 - 7 / 32) < 1e-5 and abs(ev(PAIRS['even'], t) * (t / pi) ** 24 - 0.125) < 1e-4 for t in (0.6, 0.3, 0.15))
check('same constants in the even class', okc)

# odd minus even among the stable symplectic bundles (exact only up to charge 10: beyond that the
# orthogonal count is approximate at the level of this difference)
dS = [S['odd'][k] - S['even'][k] for k in range(11)]
print('\n   odd minus even, stable symplectic, charges 4 to 10: ' + ', '.join(str(dS[k]) for k in range(4, 11)))
check('it alternates in sign from charge 5 to 10 and is below 3 parts in a million of s(10)',
      all(dS[k] * (-1) ** k > 0 for k in range(5, 11)) and abs(dS[10]) < 3e-6 * S['odd'][10])

# identity behind the pairs sector
NZ = 60
lf2 = LF2[:NZ]
p96z2 = [0] * NZ
for i, c in enumerate(P96):
    if 2 * i < NZ: p96z2[2 * i] = c
lhs = smul(smul(lf2, lf2, NZ - 1), p96z2, NZ - 1)
rhs = eta_series(lambda m: 48, NZ)
check('LF2(z)^2 prod(1 - z^2m)^-96 = prod(1 - z^m)^-48 up to z^59 (two rank 2 pieces with defects = two Hilbert schemes)',
      lhs == rhs)

# ------------------------------------------------------------------------------------------
print('\nB. the stable rows of the tables at charges 4 to 7')
# ------------------------------------------------------------------------------------------
rows = {}
src = os.path.join(HERE, '..', '..', '2026-12-18-charge7', 'output', 'charge7_total.out.txt')
cur, blocks = None, []
for line in open(src):
    s = line.rstrip('\n')
    if s.strip().startswith('charge ') and s.strip().split()[1].isdigit() and len(s.strip().split()) == 2:
        cur = int(s.strip().split()[1]); blocks.append((cur, [])); continue
    if cur is None: continue
    if s.strip().startswith('total'):
        blocks[-1][1].append(('total', Fr(s.split()[-1]))); cur = None; continue
    lab = s.strip()
    try: val = Fr(s.split()[-1])
    except Exception: continue
    blocks[-1][1].append((lab, val))
check('the charge 7 output has 8 tables (charges 4 to 7, odd then even)', [b[0] for b in blocks] == [4, 5, 6, 7, 4, 5, 6, 7])
TOT = {'odd': {3: Fr(1, 4)}, 'even': {3: Fr(0)}}
okS = okP = True
print('   %-5s %2s %18s %18s %18s %18s %10s' % ('class', 'k', 'total', 'stable + defects', 'pairs + defects', 'strictly semist.', 'share'))
for idx, (k, rws) in enumerate(blocks):
    p = 'odd' if idx < 4 else 'even'
    st = sum(v for l, v in rws if l.startswith('slope-stable symplectic') or l.startswith('stable bundle,'))
    pr = sum(v for l, v in rws if l.startswith('orthogonal sum'))
    tot = [v for l, v in rws if l == 'total'][0]
    TOT[p][k] = tot
    cs = sum(S[p][j] * P96[k - j] for j in range(4, k + 1))
    cp = sum(PAIRS[p][j] * P96[k - j] for j in range(3, k + 1))
    okS = okS and st == cs; okP = okP and pr == cp
    rest = tot - st - pr
    print('   %-5s %2d %18s %18d %18d %18s %9.2f%%' % (p, k, tot, st, pr, rest, 100 * float(rest / tot)))
check('rows "stable bundle + defects" = coefficients of S(x) prod(1-x^m)^-96, charges 4 to 7, both classes', okS)
check('rows "orthogonal sum + defects" = coefficients of Pairs(x) prod(1-x^m)^-96, charges 4 to 7, both classes', okP)
check('totals 348, 129,561, 19,087,936, 1,599,160,036.5 (odd) and 306, 128,256, 19,032,160, 1,598,375,424 (even)',
      [TOT['odd'][k] for k in (4, 5, 6, 7)] == [348, 129561, 19087936, Fr(3198320073, 2)]
      and [TOT['even'][k] for k in (4, 5, 6, 7)] == [306, 128256, 19032160, 1598375424])
D = {k: TOT['odd'][k] - TOT['even'][k] for k in (3, 4, 5, 6, 7)}
check('odd minus even: 1/4, 42, 1305, 55,776, 784,612.5', [D[k] for k in (3, 4, 5, 6, 7)] == [Fr(1, 4), 42, 1305, 55776, Fr(1569225, 2)])

# ------------------------------------------------------------------------------------------
print('\nC. the growth bound, rerun')
# ------------------------------------------------------------------------------------------
# rule:    Z_odd(iy) = x^(4-s) eta(iy)^-96 R(x),  x = e^(-2 pi y),  R = reduced series (count / defect factor)
#          eta(iy)^-96 ~ y^48 e^(8 pi / y);  stable families: R >= S + Pairs ~ (11/32) (2y)^-24
# bridge:  Z_odd(iy) = 2^-5 y^12 [Z_0 - 1025 Z_e + 1024 Z_o](i/2y) ~ (5/1024) y^12 e^(pi s / y)   (a_0(0) = 5/32)
print('   y -> 0.  rule, stable families:  Z_odd(iy) >= (11/32) 2^-24 y^24 e^(8 pi/y) (1 + o(1))')
print('            bridge, shift s:        Z_odd(iy)  = (5/1024)     y^12 e^(pi s/y) (1 + o(1))')
def log_eta(y):                                             # log eta(iy), y > 0
    q = exp(-2 * pi * y)
    return -2 * pi * y / 24 + sum(log(1 - q ** m) for m in range(1, 4000) if q ** m > 1e-18)
def log_rule_stable(y, s, parity='odd'):
    t = 2 * pi * y
    # S + Pairs = (11/32) (pi/t)^24 to 8 digits for 0.15 <= t <= 0.6 (part A); the sum to charge 400 is used
    # where it has converged, the limit form below that
    R = ev(S[parity], t) + ev(PAIRS[parity], t) if t >= 0.15 else (11 / 32) * (pi / t) ** 24
    return (s - 4) * t - 96 * log_eta(y) + log(R)
def log_bridge(y, s): return log(5 / 1024) + 12 * log(y) + pi * s / y
print('\n   log10 of (bridge value / stable families of the rule) at tau = iy')
print('   %7s' % 'y' + ''.join('%12s' % ('s = %g' % s) for s in (6, 7, 7.5, 8, 8.5, 9, 10)))
tab = {}
YS = (0.10, 0.07, 0.05, 0.035, 0.025, 0.0125, 0.00625)
SS = (6, 7, 7.5, 8, 8.5, 9, 10)
for y in YS:
    tab[y] = [(log_bridge(y, s) - log_rule_stable(y, s)) / log(10) for s in SS]
    print('   %7.5f' % y + ''.join('%12.2f' % v for v in tab[y]))
check('s < 8: the ratio falls without bound as y -> 0, so the stable families alone exceed the bridge value',
      all(tab[YS[j + 1]][i] < tab[YS[j]][i] for i in (0, 1, 2) for j in range(2, 6)) and all(tab[0.00625][i] < -40 for i in (0, 1, 2)))
c8 = [10 ** tab[y][3] * y ** 12 * exp(4 * 2 * pi * y) for y in YS]
exact8 = (5 / 1024) / ((11 / 32) * 2 ** -24)
print('   at s = 8 the ratio times y^12 x^-4: ' + ', '.join('%.6g' % v for v in c8) + ';  (5/1024) / ((11/32) 2^-24) = %.6g' % exact8)
check('s = 8: the bridge value is %.4g y^-12 times the stable families' % exact8, all(abs(v / exact8 - 1) < 1e-4 for v in c8))
check('s > 8: the bridge value exceeds them exponentially',
      all(tab[YS[j + 1]][i] > tab[YS[j]][i] > 5 for i in (4, 5, 6) for j in range(6)))
print('   so at shift 8 the reduced series of the rule would need coefficients growing like k^35, the stable families give k^23;')
print('   above 8 it would need exponential growth.  Only the strictly semistable families are left to supply it.')

# comparison with ALL semistable rank 4 sheaves of the class: the moduli space is a deformation of K3^[4k-15]
HILB = eta_series(lambda m: 24, N)
hs = [0] * (K + 1)
for k in range(4, K + 1): hs[k] = HILB[4 * k - 15]
okh = True
for y in (0.25, 0.2):
    num = ev(hs, 2 * pi * y); form = exp(-8 * pi * y) * 2.0 ** -26 * y ** 12 * exp(8 * pi / y)      # x^4 eta(iy/4)^-24 / 4
    okh = okh and abs(num / form - 1) < 1e-3
check('sum_k e(K3^[4k-15]) x^k = x^4 2^-26 y^12 e^(8 pi/y) to 3 digits at y = 0.25, 0.2: all rank 4 sheaves of the class', okh)
print('   the bridge at shift 8, (5/1024) y^12 e^(8 pi/y), is 5 x 2^16 = %d times that; above shift 8 exponentially more' % (5 * 2 ** 16))
print('   counted totals over e(K3^[4k-15]), charges 4 to 7:  odd ' + ', '.join('%.4f' % float(TOT['odd'][k] / HILB[4 * k - 15]) for k in (4, 5, 6, 7))
      + ';  even ' + ', '.join('%.4f' % float(TOT['even'][k] / HILB[4 * k - 15]) for k in (4, 5, 6, 7)))
check('the counted totals fall from 14.5 to 0.04 times e(K3^[4k-15]) between charges 4 and 7 (both classes: decreasing)',
      all(TOT[p][k + 1] / HILB[4 * k - 11] < TOT[p][k] / HILB[4 * k - 15] for p in OFF for k in (4, 5, 6))
      and float(TOT['odd'][7] / HILB[13]) < 0.04)

# ------------------------------------------------------------------------------------------
print('\nD. the bridge for odd minus even, at weight -w, shift s')
# ------------------------------------------------------------------------------------------
# f = (eta(tau) eta(2 tau))^w (Z_o - Z_e) = q^(w/8 - s) sum d(n) q^n (...) is invariant under tau -> -1/(2 tau)
# when Z_u(F tau) = 2^-11 (sqrt2 tau)^-w sum_v (-1)^(u.v) Z_v(tau).  With X = (eta(tau)/eta(2 tau))^12 -> 64/X:
# f = sum_k c_k X^k, c_-k = 64^k c_k, |k| <= 2p, k = 2p mod 2, p = s - w/8 (pole order: an input).
NQ = 16
def qmul(a, b):
    c = [Fr(0)] * NQ
    for i, x in enumerate(a):
        if x:
            for j in range(NQ - i):
                if b[j]: c[i + j] += x * b[j]
    return c
def qpow(a, n):
    r = [Fr(1)] + [Fr(0)] * (NQ - 1)
    for _ in range(n): r = qmul(r, a)
    return r
def qinv(a):
    r = [Fr(0)] * NQ; r[0] = 1 / Fr(a[0])
    for n in range(1, NQ): r[n] = -sum(a[k] * r[n - k] for k in range(1, n + 1)) * r[0]
    return r
E1 = [Fr(c) for c in eta_series(lambda m: -1 - (1 if m % 2 == 0 else 0), NQ)]          # prod (1-q^m)(1-q^2m)
X0 = [Fr(c) for c in eta_series(lambda m: -12 + (12 if m % 2 == 0 else 0), NQ)]        # q^(1/2) X = prod (1+q^m)^-12
X0i = qinv(X0)
def predict(w, s, d, verbose=False):
    """d: dict n -> D(n) for n = 0 .. (known).  Returns dict of predicted D(n) beyond the inputs used."""
    p2 = int(2 * s - Fr(w, 4))                                   # 2p
    assert p2 == 2 * s - Fr(w, 4) and p2 >= 0
    ks = list(range(p2, -1, -2))                                 # unknown c_k, k >= 0
    m = len(ks)
    Ew = qpow(E1, w)
    # basis functions in powers q^(-p + j): X^k starts at j = (2p - k)/2, X^-k at j = (2p + k)/2
    basis = []
    for k in ks:
        col = [Fr(0)] * NQ
        a = qpow(X0, k); j0 = (p2 - k) // 2
        for j in range(NQ - j0): col[j0 + j] += a[j]
        if k > 0:
            b = qpow(X0i, k); j1 = (p2 + k) // 2
            for j in range(max(0, NQ - j1)): col[j1 + j] += Fr(64) ** k * b[j]
        basis.append(col)
    dd = [Fr(d.get(n, 0)) for n in range(NQ)]
    known = max(d)
    if known < m - 1: return None
    # triangular solve from equations j = 0 .. m-1
    c = [Fr(0)] * m
    fj = lambda j, dvec: sum(dvec[n] * Ew[j - n] for n in range(j + 1))
    for i in range(m):
        j = (p2 - ks[i]) // 2
        c[i] = (fj(j, dd) - sum(c[l] * basis[l][j] for l in range(i))) / basis[i][j]
    out = {}
    for j in range(m, NQ):
        if j < m: continue
        val = sum(c[l] * basis[l][j] for l in range(m)) - sum(dd[n] * Ew[j - n] for n in range(j))
        if j > known: dd[j] = val
        out[j] = val
        if j >= known + 2: break
    return {'needs': m - 1, 'pred': out, 'c': dict(zip(ks, c))}
dfull = {0: 0, 1: 0, 2: 0, 3: D[3], 4: D[4], 5: D[5], 6: D[6], 7: D[7]}
def run(w, s, data, label=''):
    """use as inputs exactly the D(n) the form needs, report the first predictions against the data."""
    probe = predict(w, s, {n: data[n] for n in data})
    need = int(2 * s - Fr(w, 4)) // 2                           # index of the last input
    if need >= max(data): return None
    r = predict(w, s, {n: data[n] for n in data if n <= need})
    res = [(n, r['pred'][n], data[n]) for n in sorted(r['pred']) if n in data and n > need]
    return need, res
r = run(12, Fr(8), dfull)
check('weight -12, shift 8: inputs up to charge 6, predicts D(7) = 11,585,229/2 (charge 7 note)', r[0] == 6 and r[1][0][1] == Fr(11585229, 2))
r = run(12, Fr(6), dfull)
check('weight -12, shift 6: predicts D(5) = 3,147 and shift 13/2: D(6) = 232,518, shift 7: D(6) = 159,608 (earlier notes)',
      r[1][0][1] == 3147 and run(12, Fr(13, 2), dfull)[1][0][1] == 232518 and run(12, Fr(7), dfull)[1][0][1] == 159608)
print('\n   every weight and shift that predicts something from the five numbers D(3..7) = 1/4, 42, 1305, 55,776, 784,612.5')
print('   %6s %6s %10s   %s' % ('weight', 'shift', 'inputs to', 'predictions (wanted / counted)'))
anyfit = []
for w in (12, 24, 36, 48):
    for s2 in range(6, 25):
        s = Fr(s2, 2)
        if 2 * s - Fr(w, 4) < 0 or (2 * s - Fr(w, 4)).denominator != 1: continue
        r = run(w, s, dfull)
        if r is None or not r[1] or r[0] < 3: continue
        txt = '; '.join('D(%d): %s / %s' % (n, pr, da) for n, pr, da in r[1])
        fit = all(pr == da for n, pr, da in r[1])
        if fit: anyfit.append((w, s))
        print('   %6d %6s %10d   %s%s' % (-w, s, r[0], txt, '   FITS' if fit else ''))
check('no weight in {-12, -24, -36, -48} and no shift fits the counted odd minus even', not anyfit)

# three kinds of defect instead of four, crudely: multiply every count by prod(1 - x^m)^24
print('\n   crude test of "three kinds of defect": D\'(x) = D(x) prod(1 - x^m)^24, weight -12')
c24 = eta_series(lambda m: -24, 12)
dser = [Fr(0)] * 8
for n in range(3, 8): dser[n] = D[n]
d3 = {n: sum(dser[j] * c24[n - j] for j in range(n + 1)) for n in range(8)}
print('   D\' = ' + ', '.join('%s' % d3[n] for n in range(3, 8)))
anyfit3 = []
for s2 in range(9, 17):
    s = Fr(s2, 2)
    r = run(12, s, d3)
    if r is None or not r[1] or r[0] < 3: continue
    fit = all(pr == da for n, pr, da in r[1])
    if fit: anyfit3.append(s)
    print('   %6d %6s %10d   %s' % (-12, s, r[0], '; '.join('D\'(%d): %s / %s' % (n, pr, da) for n, pr, da in r[1])))
check('the crude three-defect series fits at no shift either (a real test needs a recount of the defect strata)', not anyfit3)

# constants: what the bridge needs of the reduced series under the two readings
print('\n   constants as y -> 0, odd class (a_0(0) = 5/32 from the rule):')
print('   bridge, weight -12:  Z_odd = (5/1024) y^12 e^(pi s/y)')
print('   four kinds of defect (rule):   Z_odd = C 2^-24 y^24 e^(8 pi/y),  C = 11/32 from the stable families')
print('   three kinds of defect:         Z_odd = C 2^-24 y^12 e^(6 pi/y),  the bridge at shift 6 would need C = 5 x 2^14 = %d' % (5 * 2 ** 14))
# ------------------------------------------------------------------------------------------
print('\nE. what the bundle counts suggest: shift 9/2 with the defect factor (eta(tau) eta(2 tau))^-36')
# ------------------------------------------------------------------------------------------
# If Z_v = Phi B_v with Phi = (eta(tau) eta(2 tau))^-36 = q^(-9/2) prod (1-q^m)^-36 (1-q^2m)^-36 (which is
# covariant under F with weight -36), the bridge becomes  B_u(F tau) = 2^-11 (sqrt2 tau)^24 sum_v (-1)^(u.v) B_v(tau):
# the bundle series B_v have weight +24, so their coefficients grow like k^23 (found in part A), the shift is 9/2,
# and  B_odd(e^-t) -> 2 a_0(0) (pi/t)^24.
L = 60
T = eta_series(lambda m: -24 - (24 if m % 2 == 0 else 0), L + 1)                 # prod (1-x^m)^24 (1-x^2m)^24
lfm = [(-1) ** g * LF2[g] for g in range(2 * L + 2)]                             # LF2(-z)
prod_z = smul(LF2[:2 * L + 2], lfm, 2 * L + 1)
check('identity: LF2(z) LF2(-z) = prod (1 - x^m)^24 (1 - x^2m)^24 with x = z^2, up to x^%d' % L,
      all(prod_z[2 * i] == T[i] and prod_z[2 * i + 1] == 0 for i in range(L + 1)))
pd = [PAIRS['odd'][k] - PAIRS['even'][k] for k in range(L + 4)]
check('pairs, odd minus even = (x^3 / 2) [ prod (1-x^m)^24 (1-x^2m)^24 - LF2(-x) ], charges 3 to %d' % (L + 3),
      all(2 * pd[k] == T[k - 3] - lfm[k - 3] for k in range(3, L + 4)))
# rank 2 bundles X with 2[X] in the class: odd class g even at charge 3 + g, even class g odd at charge 3 + g
xd = [0, 0, 0] + [lfm[g] for g in range(L + 1)]
check('(1/2) pairs + (1/4) (X (x) W), odd minus even = (x^3 / 4) prod (1-x^m)^24 (1-x^2m)^24 exactly',
      all(Fr(pd[k], 2) + Fr(xd[k], 4) == Fr(T[k - 3], 4) for k in range(3, L + 4)))
# the bridge at weight -12, shift 9/2 has one solution for odd minus even, D = (1/4) (eta eta)^-12
r = predict(12, Fr(9, 2), {0: 0, 1: 0, 2: 0, 3: Fr(1, 4)})
phi36 = eta_series(lambda m: 36 + (36 if m % 2 == 0 else 0), 12)
want = [sum(Fr(T[j], 4) * phi36[n - 3 - j] for j in range(n - 2)) for n in range(3, 6)]
check('bridge at shift 9/2: D = 1/4, 3, 51/2, ... = (x^3/4) prod (1-x^m)^24 (1-x^2m)^24 times the defect factor',
      want == [Fr(1, 4), r['pred'][4], r['pred'][5]] and r['pred'][4] == 3 and r['pred'][5] == Fr(51, 2))
print('   so with weights 1/2 for a pair and 1/4 for X (x) W, the rank 2 part of the bundle counts gives the')
print('   shift 9/2 function for odd minus even at every charge, if each stable bundle carries the factor (eta eta)^-36.')
# what is left over in the rule's own bundle-level rows (no defects)
rule_d = {3: Fr(1, 4)}
bl = {'odd': {}, 'even': {}}
for idx, (k, rws) in enumerate(blocks):
    pcl = 'odd' if idx < 4 else 'even'
    bl[pcl][k] = sum(v for l, v in rws if l.startswith('slope-stable symplectic') or ', 0 defects' in l)
for k in (4, 5, 6, 7): rule_d[k] = bl['odd'][k] - bl['even'][k]
lb = smul(lfm, BS, 8)
formula = {k: Fr(T[k - 3], 2) + Fr(3, 4) * lfm[k - 3] - lb[k - 3] - (ORTH['odd'][k] - ORTH['even'][k]) for k in range(3, 8)}
print('   rule, rows without defects, odd minus even, charges 3 to 7: ' + ', '.join(str(rule_d[k]) for k in range(3, 8)))
check('they equal (x^3/2) prod(1-x^m)^24(1-x^2m)^24 + x^3 LF2(-x) (3/4 - B(x)) - (orthogonal, odd minus even: -24 at charge 7) at charges 3 to 7',
      all(rule_d[k] == formula[k] for k in range(3, 8)))
left = {k: rule_d[k] - Fr(T[k - 3], 4) for k in range(3, 8)}
print('   minus the shift 9/2 form (1/4, -6, 57, -224, -483/2): ' + ', '.join(str(left[k]) for k in range(3, 8)))
print('   the remainder is (x^3/4) prod(...) from the pairs counted 1 and not 1/2, plus x^3 LF2(-x) (3/4 - B(x)) from')
print('   the stable bundles, the self-extensions and X (x) W: the terms that involve one rank 2 bundle twice.')
print('   constants: this reading wants B_odd -> 2 a_0(0) = 10/32 times (pi/t)^24;')
print('   the stable symplectic bundles give 7/32, the pairs 4/32 at weight 1 (2/32 at weight 1/2): 11/32 or 9/32.')
check('the constants are of the same order (9/32 or 11/32 against 10/32), where the rule with four kinds of defect is off by 2^18',
      abs(exact8 / 2 ** 18 - 10 / 11) < 1e-9)

# ------------------------------------------------------------------------------------------
print('\nF. the whole bridge at shift 9/2, divided by the defect factor, against the bundle counts')
# ------------------------------------------------------------------------------------------
# The bridge matrix on (Z_0, Z_even, Z_odd) is an involution with eigenvalues +1, +1, -1:
#   V+ = Z_0 + 2047 Z_even,   D = Z_odd - Z_even   (even under F),      V- = Z_0 - 1025 Z_even - 1024 Z_odd   (odd under F).
# At weight -12 and shift 9/2, (eta eta)^12 V is a polynomial in X of degree 6 with c_-k = +-64^k c_k, so V+ has 4 free
# numbers, V- has 3 and D has 4.  The inputs a_0(0), a_0(1), a_0(2) = 5/32, 0, 15/2 and the charge 3 count 1/4 of the
# odd class (0 in the even class, nothing below charge 3) fix everything.
def solve_eps(w, s, v, eps, nout):
    p2 = int(2 * s - Fr(w, 4))
    ks = [k for k in range(p2, -1, -2) if not (eps == -1 and k == 0)]
    Ew = qpow(E1, w)
    basis = []
    for k in ks:
        col = [Fr(0)] * NQ
        a = qpow(X0, k); j0 = (p2 - k) // 2
        for j in range(NQ - j0): col[j0 + j] += a[j]
        if k > 0:
            b = qpow(X0i, k); j1 = (p2 + k) // 2
            for j in range(max(0, NQ - j1)): col[j1 + j] += eps * Fr(64) ** k * b[j]
        basis.append(col)
    m = len(ks)
    vv = [Fr(v.get(n, 0)) for n in range(NQ)]
    c = [Fr(0)] * m
    for i in range(m):
        j = (p2 - ks[i]) // 2
        c[i] = (sum(vv[n] * Ew[j - n] for n in range(j + 1)) - sum(c[l] * basis[l][j] for l in range(i))) / basis[i][j]
    for j in range(m, nout):
        vv[j] = sum(c[l] * basis[l][j] for l in range(m)) - sum(vv[n] * Ew[j - n] for n in range(j))
    return m, vv
NO = 12
a0 = {0: Fr(5, 32), 1: Fr(0), 2: Fr(15, 2)}
mm, vvm = solve_eps(12, Fr(9, 2), a0, -1, NO)
a03 = vvm[3] + 256                                  # V-(3) = a_0(3) - 1024 * (1/4)
check('V- needs 3 numbers and gives the zero flux value at charge 3: a_0(3) = 119/4', mm == 3 and a03 == Fr(119, 4))
mp, vvp = solve_eps(12, Fr(9, 2), {0: a0[0], 1: a0[1], 2: a0[2], 3: a03}, +1, NO)
md, vvd = solve_eps(12, Fr(9, 2), {3: Fr(1, 4)}, +1, NO)
check('the D found here agrees with the solver of part D (3, 51/2 at charges 4, 5)', vvd[4] == r['pred'][4] and vvd[5] == r['pred'][5])
ZB = {'even': [(vvp[n] - vvm[n] - 1024 * vvd[n]) / 4096 for n in range(NO)]}
ZB['odd'] = [ZB['even'][n] + vvd[n] for n in range(NO)]
print('   bridge at shift 9/2, even class, charges 4 to 7: ' + ', '.join(str(ZB['even'][k]) for k in range(4, 8)))
print('   bridge at shift 9/2, odd class,  charges 3 to 7: ' + ', '.join(str(ZB['odd'][k]) for k in range(3, 8)))
print('   counted totals (weight 1), even: ' + ', '.join(str(TOT['even'][k]) for k in range(4, 8)))
print('   counted totals (weight 1), odd:  ' + ', '.join(str(TOT['odd'][k]) for k in range(3, 8)))
check('nothing below charge 3 (charge 4 in the even class), and the totals are far from the counts (1035/8 against 306 at charge 4)',
      all(ZB['even'][n] == 0 for n in range(4)) and all(ZB['odd'][n] == 0 for n in range(3)) and ZB['even'][4] == Fr(1035, 8))
c36 = eta_series(lambda m: -36 - (36 if m % 2 == 0 else 0), NO + 2)
BB = {p: [sum(ZB[p][j] * c36[n - j] for j in range(n + 1)) for n in range(NO)] for p in ZB}
print('   divided by the defect factor (eta eta)^-36: bundle level numbers the bridge would want, against')
print('   self-dual stable bundles + (1/2) pairs from this folder (closed formula; charge 11 is beyond the engine check)')
print('   %-6s %4s %22s %22s %14s %10s %10s' % ('class', 'k', 'bridge / defects', 'self-dual + pairs/2', 'difference', 'relative', 'B / law'))
okrel = True
for p in ('even', 'odd'):
    prev = None
    for k in range(4, NO):
        cmb = FIX[p][k] + Fr(PAIRS[p][k], 2)
        diff = BB[p][k] - cmb
        rel = float(diff) / float(BB[p][k])
        lawk = (10 / 32) * pi ** 24 * k ** 23 / factorial(23)
        print('   %-6s %4d %22s %22s %14s %10.2e %10.5f' % (p, k, BB[p][k], cmb, diff, rel, float(BB[p][k]) / lawk))
        if prev is not None and k <= 10: okrel = okrel and abs(rel) < abs(prev)
        prev = rel
        if k == 7: okrel = okrel and abs(rel) < 4e-3
        if k == 10: okrel = okrel and abs(rel) < 3e-5
check('the two agree to 5% at charge 5, 0.3% at charge 7 and 2 parts in 100,000 at charge 10, and are not equal', okrel)
check('the difference changes sign at charge 11, so it is not a count of further families with positive weights',
      all(BB[p][10] - FIX[p][10] - Fr(PAIRS[p][10], 2) > 0 > BB[p][11] - FIX[p][11] - Fr(PAIRS[p][11], 2) for p in ZB))
cF = [(ev(FIX[p], t) + ev(PAIRS[p], t) / 2) * (t / pi) ** 24 for p in ('odd', 'even') for t in (0.6, 0.3)]
check('leading constants: self-dual 8/32 + pairs at weight 1/2, 2/32 = 10/32 = 2 a_0(0), the constant the bridge wants',
      all(abs(c - 10 / 32) < 1e-6 for c in cF) and 2 * a0[0] == Fr(10, 32))
check('bundle level odd minus even from the bridge: 1/4, -6, 57, -224, -483/2 (part E)',
      [BB['odd'][k] - BB['even'][k] for k in range(3, 8)] == [Fr(1, 4), -6, 57, -224, Fr(-483, 2)])

print('\n%d checks, %d failed   (%.0f s)' % (NCHECK[0], len(FAILS), time.time() - T0))
for f in FAILS: print('   FAILED: ' + f)
sys.exit(1 if FAILS else 0)
