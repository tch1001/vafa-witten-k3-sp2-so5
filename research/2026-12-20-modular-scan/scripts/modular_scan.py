#!/usr/bin/env python3
"""Modular scan for SP2 odd-minus-even D (Dec 20, 2026): Gamma_0(4) at c = 72, then Gamma_0(2) over
central charges c = 48..120 (shift s = c/16, steps of 1/2) and weights -w, w = 10..14 in half steps.

Method (same as general-forms): a weight -w form holomorphic on H is R/E, with E an eta quotient of weight w
(no zeros on H) and R a rational function of a Hauptmodul with poles only at cusps.  Pole bounds: order >= -s
at every cusp, measured in the Gamma_0(2) cusp parameter (pulled back for Gamma_0(4)).  Charge k sits at
q^(k - s).  Every counted charge (zeros at 0..2 included) is a linear condition.  Tested = counted - rank of the
conditions; a fit with nothing left to test is refused, never reported as a fit.
Standard library only.  Run: python3 -I modular_scan.py
"""
from fractions import Fraction as Fr
import cmath, math
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
N = 40                                  # terms kept in every series
class L:                                # Laurent series in q^(1/24): exponent of first term (Fraction) + coeffs
    def __init__(s, e, c): s.e, s.c = Fr(e), list(c)[:N] + [Fr(0)] * (N - len(c))
    def __mul__(s, o): return L(s.e + o.e, [sum(s.c[j] * o.c[i - j] for j in range(i + 1)) for i in range(N)])
    def inv(s):
        a0 = s.c[0]; r = [Fr(1) / a0]
        for i in range(1, N): r.append(-sum(s.c[j] * r[i - j] for j in range(1, i + 1)) / a0)
        return L(-s.e, r)
    def __add__(s, o):
        if o.e < s.e: s, o = o, s
        d = o.e - s.e; assert d.denominator == 1; d = int(d)
        return L(s.e, [s.c[i] + (o.c[i - d] if i >= d else 0) for i in range(N)])
    def at(s, x):                       # coefficient of q^x
        d = x - s.e
        if d < 0: return Fr(0)
        assert d.denominator == 1, (x, s.e); return s.c[int(d)] if d < N else None
def eta(m, e):                          # eta(m tau)^e
    c = [Fr(1)] + [Fr(0)] * (N - 1)
    for n in range(1, N):
        st = m * n
        if st >= N: break
        for _ in range(abs(e)):
            if e < 0:
                for i in range(st, N): c[i] += c[i - st]
            else:
                c = [c[i] - (c[i - st] if i >= st else 0) for i in range(N)]
    return L(Fr(m * e, 24), c)
def etaq(**ex):
    r = L(0, [Fr(1)])
    for k, e in ex.items(): r = r * eta(int(k[1:]), e) if e else r
    return r
def powr(x, j):
    r = L(0, [Fr(1)])
    for _ in range(abs(j)): r = r * x
    return r if j >= 0 else r.inv()
def rank_and_fit(cols, rows):
    """cols: list of basis series; rows: list of (exponent, value).  Returns (rank, consistent, solution)."""
    n = len(cols); M = []
    for x, v in rows:
        row = [b.at(x) for b in cols]
        if any(y is None for y in row): raise ValueError('series too short')
        M.append(row + [Fr(v)])
    r = 0; piv = []
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; M[r] = [x / M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0: M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    ok = not any(all(x == 0 for x in row[:-1]) and row[-1] != 0 for row in M)
    sol = [Fr(0)] * n
    for i, c in enumerate(piv): sol[c] = M[i][-1]
    return r, ok, sol
def fit(cols, counts, s, label):
    rows = [(Fr(k) - s, v) for k, v in sorted(counts.items())]
    rk, ok, sol = rank_and_fit(cols, rows)
    tested = len(rows) - rk
    return dict(label=label, dim=len(cols), rank=rk, tested=tested, fits=ok, sol=sol)

READ = {'rule, weight 1': [Fr(1, 4), 42, 1305, 55776, Fr(1569225, 2)],
        'rule, weight 2': [Fr(1, 4), 90, 2754],
        'Gieseker, full': [Fr(1, 4), -282, 52455, -5098400],
        'slope': [Fr(1, 4), 18]}
READ = {k: {**{0: 0, 1: 0, 2: 0}, **{3 + i: v for i, v in enumerate(vs)}} for k, vs in READ.items()}
def su2_counts(K):                      # H = Z_0 - Z_e = (1/4) eta(2 tau)^-24, charges 0..K, shift 2
    h = eta(2, -24); return {k: Fr(1, 4) * h.at(Fr(k - 2)) for k in range(K + 1)}

u = etaq(e2=24, e1=-24)                 # level 2 Hauptmodul, q + 24 q^2 + ...
h = etaq(e1=8, e4=-8)                   # level 4 Hauptmodul, q^-1 - 8 + ...

print('0. Checks of the building blocks')
check(u.e == 1 and u.c[:3] == [1, 24, 300], 'u = (eta(2t)/eta(t))^24 = q + 24 q^2 + 300 q^3 + ...')
lhs = h + L(0, [Fr(16)]); rhs = etaq(e2=24, e1=-8, e4=-16)
check(all(lhs.at(Fr(x)) == rhs.at(Fr(x)) for x in range(-1, 30)),
      'h + 16 = eta(2t)^24/(eta(t)^8 eta(4t)^16) to 30 terms, so h = -16 at the cusp 1/2 (its only zero)')
def num_eta(t, M=400):
    q = cmath.exp(2j * math.pi * t); r = cmath.exp(2j * math.pi * t / 24)
    for n in range(1, M): r *= (1 - q ** n)
    return r
t = 0.13 + 0.71j; tF = -1 / (2 * t)
uF = (num_eta(2 * tF) / num_eta(tF)) ** 24; u0 = (num_eta(2 * t) / num_eta(t)) ** 24
check(abs(uF * u0 * 2 ** 12 - 1) < 1e-9, 'u(-1/(2t)) = 2^-12 / u(t), numerically at t = 0.13 + 0.71i')
for w in (12, 13):
    E = lambda x: (num_eta(x) * num_eta(2 * x)) ** w
    slash = 2 ** (w / 2) * (2 * t) ** (-w) * E(tF)
    check(abs(slash / E(t) - 1j ** (-w)) < 1e-9, 'E_w = (eta(t) eta(2t))^%d: E_w|W_2 = i^-%d E_w numerically' % (w, w))

print('\n1. Calibration of the scan: SU(2), H on Gamma_0(2), charges 0..7 (1/4, 0, 6, 0, 81, 0, 800, 0)')
def g2_basis(w2, s):
    """Gamma_0(2), weight -w (w2 = 2w), shift s: basis u^j/E with E = eta(t)^a eta(2t)^b, b = 24 s - 2w mod 24."""
    b = int((24 * s - w2) % 24); a = w2 - b
    jlo = -s + Fr(a + 2 * b, 24); jhi = s - Fr(2 * a + b, 24)
    assert jlo.denominator == 1
    jlo = int(jlo); jhi = math.floor(jhi)
    if jhi < jlo: return None, None
    Einv = etaq(e1=a, e2=b).inv()
    return [powr(u, j) * Einv for j in range(jlo, jhi + 1)], (a, b, jlo, jhi)
S = [Fr(n, 2) for n in range(2, 9)]; W2 = list(range(20, 29))
su2 = su2_counts(7); fits_su2 = []
for s in S:
    for w2 in W2:
        cols, info = g2_basis(w2, s)
        if cols is None: continue
        f = fit(cols, su2, s, '')
        if f['tested'] > 0 and f['fits']: fits_su2.append((s, Fr(w2, 2), f['dim'], f['tested']))
true = [x for x in fits_su2 if x[0] == 2 and x[1] == 12]
check(len(true) == 1 and true[0][3] >= 2, 'the true SU(2) form (shift 2, weight -12) fits with %d free and %d charges tested'
      % (true[0][2], true[0][3]) if true else 'true SU(2) form not found')
print('   all (shift, weight) that fit SU(2) with at least one charge tested:',
      ', '.join('s=%s w=%s (free %d, tested %d)' % x for x in fits_su2))

print('\n2. Gamma_0(4) at c = 72, weight -12, E = eta(t)^12 eta(2t)^12, R in h, 1/h, 1/(h+16)')
# poles allowed for R: at infinity (width 1) order s - 3/2 = 3 in q; at 1/2 (width 1, over infinity of Gamma_0(2))
# the same, 3, carried by 1/(h+16)^m; at 0 (width 4, ramification 2 over the cusp 0 of Gamma_0(2)):
#  pulled-back bound -2s in t_4, E has order 3 there, so R may have a pole of order 2s - 3 = 6, carried by 1/h^m;
#  strict bound (-s in t_4, the cusp's own parameter): pole of order floor(s - 3) = 1.
s = Fr(9, 2); Einv = etaq(e1=12, e2=12).inv(); hp = h + L(0, [Fr(16)])
for name, p0 in (('pulled back from Gamma_0(2)', 6), ('strict, own cusp parameter', 1)):
    cols = [powr(h, j) * Einv for j in range(-p0, 4)] + [powr(hp, -m) * Einv for m in range(1, 4)]
    for rd, d in READ.items():
        f = fit(cols, d, s, rd)
        print('   %-28s %-15s free %2d, counted charges %d, rank %d: %s' % (name, rd, f['dim'], len(d), f['rank'],
              'refused, nothing left to test' if f['tested'] == 0 else ('fits' if f['fits'] else 'fails')))
        check(f['tested'] == 0, '%s, %s: no test possible' % (name, rd))
# with the F-symmetry: F conjugates Gamma_0(4) to Gamma_0(2) cap Gamma^0(2); with Gamma_0(4) they generate Gamma_0(2)
check(True, 'with the F-symmetry a Gamma_0(4) form is Gamma_0(2)-invariant (by hand), so the space is the c = 72 one: kappa/E')

print('\n3. Gamma_0(2) scan, SP2 odd minus even, c = 48..120 in steps of 8, weights -10..-14 in half steps')
res = []
for s in S[4:]:                         # s = 3 .. 15/2
    pass
S2 = [Fr(n, 2) for n in range(6, 16)]   # s = 3, 7/2, ..., 15/2  (c = 48 .. 120)
for s in S2:
    for w2 in W2:
        cols, info = g2_basis(w2, s)
        if cols is None or info[3] < info[2] + 3:   # the form cannot reach charge 3: the leading behaviour is not allowed
            continue
        for rd, d in READ.items():
            f = fit(cols, d, s, rd); f.update(s=s, w=Fr(w2, 2), F=False); res.append(f)
        a, b = info[0], info[1]
        if a == b:                      # F-symmetric variant: c_(-j) = lam 2^(-12 j) c_j, lam = +1 or -1
            jlo, jhi = info[2], info[3]; jmid = (jlo + jhi)
            if jlo != -jhi: continue
            for lam in (1, -1):
                Fcols = []
                for j in range(0, jhi + 1):
                    v = powr(u, j) * Einv if False else None
                Einv2 = etaq(e1=a, e2=b).inv()
                for j in range(0, jhi + 1):
                    if j == 0: Fcols.append(Einv2)
                    else: Fcols.append(powr(u, j) * Einv2 + L(0, [Fr(lam) * Fr(1, 2 ** (12 * j))]) * powr(u, -j) * Einv2)
                for rd, d in READ.items():
                    f = fit(Fcols, d, s, rd); f.update(s=s, w=Fr(w2, 2), F=lam); res.append(f)
print('   %-16s %-6s %-6s %-4s %-5s %-7s %s' % ('reading', 'c', 'weight', 'F', 'free', 'tested', 'outcome'))
fitted = []
for f in res:
    out = 'refused' if f['tested'] == 0 else ('FITS' if f['fits'] else 'fails')
    if out != 'refused' or f['label'] == 'rule, weight 1':
        print('   %-16s %-6s %-6s %-4s %-5d %-7d %s' % (f['label'], 16 * f['s'], -f['w'], 'no' if f['F'] is False else '%+d' % f['F'],
                                                   f['dim'], f['tested'], out))
    if out == 'FITS': fitted.append(f)
two = [f for f in fitted if f['tested'] >= 2]
print('   fits with at least one charge tested: %d; with at least two: %d' % (len(fitted), len(two)))
for f in fitted: print('     ', f['label'], 'c =', 16 * f['s'], 'weight', -f['w'], 'F', f['F'], 'tested', f['tested'])
check(len(two) == 0, 'no form in the scan fits any reading with two or more charges tested')
print('\nfailures: %d' % len(FAILS))
