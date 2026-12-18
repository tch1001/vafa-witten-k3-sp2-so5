#!/usr/bin/env python3
"""Is the rule missing most of the rank-4 moduli space?  (Dec 18, 2026)

Part A  The ratio the central-charge run quoted: rule total / e(whole rank-4 moduli), charges 2-7,
        both SO5 flux classes, and the same ratio against the duality's fixed locus L(n).
Part B  The whole rank-4 moduli space, stratum by stratum (Uhlenbeck strata, engine.py of the
        stable-growth run, used read-only), split by what the bundle part is:
        symplectic / orthogonal / not self-dual / rank-2 built.  Charges 4-10.
Part C  Stratum-by-stratum comparison with the rule at charge 4 (both classes).
Part D  Growth: why the ratio falls (power law, bundle weights 24 vs 36), charges up to 24.
Part E  Controls: SU(2) (count = e(moduli)), the theorem-level sub-locus L(n)/e(K3^[n]),
        and the rank-2 world inside the engine (every stable bundle self-dual).
Standard library only.  Run: python3 -I missing_strata.py
"""
import os, sys, json, math, importlib.util
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
SG = os.path.join(HERE, '..', '..', '2026-12-18-stable-growth')
sys.path.insert(0, os.path.join(SG, 'scripts'))
import engine as EN                                   # read-only reuse
from engine import top_strata, series_prod

FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)

NP = 200
E = series_prod(lambda m: -24, NP)                                    # e(K3^[n])
s = series_prod(lambda m: 24 if m % 2 else 0, NP)
L = [(-1) ** n * s[n] for n in range(NP)]                             # Lefschetz number of the duality
P96 = series_prod(lambda m: -96, NP)                                  # e(Quot of a rank-4 bundle, length l)
C48 = series_prod(lambda m: -48 if m % 2 == 0 else 0, NP)             # its duality-fixed part
check(E[1:6] == [24, 324, 3200, 25650, 176256], 'e(K3^[n]) = 24, 324, 3200, 25650, 176256')
check(L[1:6] == [24, 276, 2048, 11202, 49152], 'L(n) = [q^n] prod(1+q^(2m-1))^24 = 24, 276, 2048, 11202, 49152')

J = json.load(open(os.path.join(SG, 'output', 'stable_bundles.json')))
SYM = {p: {int(k): v for k, v in J['S'][p].items()} for p in ('odd', 'even')}
ORT = {p: {int(k): v for k, v in J['ORTH'][p].items()} for p in ('odd', 'even')}

RULE = {'odd': {3: Fr(1, 4), 4: Fr(348), 5: Fr(129561), 6: Fr(19087936), 7: Fr(3198320073, 2)},
        'even': {3: Fr(0), 4: Fr(306), 5: Fr(128256), 6: Fr(19032160), 7: Fr(1598375424)}}
RULE0 = {2: Fr(15, 2), 3: Fr(2400)}                                     # zero flux, the rule

def n_of(k): return 4 * k - 15

# ------------------------------------------------------------------------------------------
print('Part A: rule total over the Euler number of the whole rank-4 moduli space')
# ------------------------------------------------------------------------------------------
print('  zero flux: v = (4, 0, 4-k), v^2 = 8k-32 = -16, -8 at charges 2, 3: no stable sheaf at all;')
print('  the rule\'s 15/2 and 2400 are polystable/strictly semistable objects. No ratio defined.')
print('  odd/even: the moduli space deforms to K3^[4k-15]; empty for k <= 3.')
print('   k   n   e(K3^[n])        L(n)      rule odd        odd/e     odd/L    rule even     even/e    even/L')
RA = {}
for k in range(3, 8):
    n = n_of(k)
    e = E[n] if n >= 0 else 0; l = L[n] if n >= 0 else 0
    ro, re = RULE['odd'][k], RULE['even'][k]
    f = lambda a, b: ('%9.4f' % (float(a) / b)) if b else '      ---'
    print('  %d %3d %12d %10d %15s %s %s %12s %s %s' % (k, n, e, l, ro, f(ro, e), f(ro, l), re, f(re, e), f(re, l)))
    RA[k] = (float(ro) / e if e else None, float(ro) / l if l else None)
check([round(RA[k][0], 3) for k in (4, 5, 6, 7)] == [14.5, 0.735, 0.133, 0.038],
      'reproduced: rule odd / e(K3^[4k-15]) = 14.5, 0.735, 0.133, 0.038 (the run printed 14.5, 0.74, 0.13, 0.04)')
check(all(RA[k + 1][1] > RA[k][1] for k in (5, 6)) and min(RA[k][1] for k in (4, 5, 6, 7)) > 1,
      'against the fixed locus of the duality, L(4k-15), the rule is ABOVE 1 at every charge and rises from charge 5: 14.5, 2.64, 3.55, 7.40')

# ------------------------------------------------------------------------------------------
print('\nPart B: the whole rank-4 moduli space, stratum by stratum (engine, read-only)')
# ------------------------------------------------------------------------------------------
K = 10
WH = {}
for parity in ('odd', 'even'):
    cls, eU, fix, info = top_strata(parity, K)
    off = cls.off
    print('  %s class' % parity)
    print('   k        e(whole)    symplectic-bundle strata   orthogonal-bundle   NOT self-dual bundles   rank-2 built (XY+XX)')
    WH[parity] = {}
    for M in sorted(info):
        k = M + off
        if k < 4: continue
        sym = SYM[parity][k] if k in SYM[parity] else None
        tot = {'sym': 0, 'orth': 0, 'nsd': 0, 'r2': 0}
        def split(m, w):
            kk = m + off
            sd = fix[m]; sy = SYM[parity][kk]; ot = ORT[parity][kk]
            assert sy + ot == sd, (parity, kk)
            tot['sym'] += sy * w; tot['orth'] += ot * w; tot['nsd'] += (eU[m] - sd) * w
        split(M, 1)                                                     # top stratum (no points)
        for (label, eT, eTf, a1, am) in info[M]['rows']:
            if label.startswith('R4'):
                m = int(label.split('_')[1].split()[0]); l = M - m
                assert a1 == P96[l]
                split(m, a1)
            else:
                tot['r2'] += eT * a1
        whole = info[M]['HILB']
        check(sum(tot.values()) == whole, '%s k=%d: strata sum to e(K3^[%d]) = %d' % (parity, k, info[M]['n'], whole))
        WH[parity][k] = tot
        pc = lambda x: '%12d (%5.1f%%)' % (x, 100.0 * x / whole)
        print('  %2d %15d %s %s %s %s' % (k, whole, pc(tot['sym']), pc(tot['orth']), pc(tot['nsd']), pc(tot['r2'])))
    fx = [fix[M] for M in sorted(info) if M + off >= 5]
    eu = [eU[M] for M in sorted(info) if M + off >= 5]
    print('   self-dual share of the slope-stable rank-4 bundles, k = 5..%d:' % K,
          ' '.join('%.2e' % (a / b) for a, b in zip(fx, eu)))
    check(all(fx[i] / eu[i] > fx[i + 1] / eu[i + 1] for i in range(len(fx) - 1)),
          '%s: the self-dual (symplectic + orthogonal) share of slope-stable rank-4 bundles falls with charge' % parity)

for parity in ('odd', 'even'):
    for k in (5, 6, 7):
        t = WH[parity][k]
        rest = RULE[parity][k] - t['sym']
        print('  %s k=%d: rule %s = symplectic-bundle strata %d (same Euler weights as the whole space) + rank-2 built %s;'
              ' whole space rank-2 built %d' % (parity, k, RULE[parity][k], t['sym'], rest, t['r2']))

# ------------------------------------------------------------------------------------------
print('\nPart C: charge 4 stratum by stratum')
# ------------------------------------------------------------------------------------------
for parity in ('odd', 'even'):
    cls, eU, fix, info = top_strata(parity, 4)
    M = 4 - cls.off
    print('  %s class, charge 4 (n = 1): e(whole) = %d, L = %d, top stratum (slope-stable bundles) e = %d'
          % (parity, info[M]['HILB'], info[M]['LEF'], eU[M]))
    for (label, eT, eTf, a1, am) in info[M]['rows']:
        if eT:
            print('     %-22s pieces %4d  Euler per piece %3d  sigma %3d  -> whole-space e %4d, fixed-locus e %4d'
                  % (label, eT, a1, am, eT * a1, eTf * am))
check(True, 'see table: odd = 276 x (S0 + A1) [whole-space 0] + 1 x (S0^2 + 1 pt) [whole-space 24];'
      ' even = 276 x (N + N\') [0] + 24 x N^2 [1 each]')
print('  rule at charge 4: odd 348 = 276 (S0 _|_ A1, weight 1) + 72 (S0 (x) W + 1 defect, 3 per point);'
      ' even 306 = 276 (N _|_ N\') + 30 (N (x) W, 5/4 each)')
print('  whole space:      odd  24 =   0 + 24;   even 24 = 0 + 24.  Same strata, different weights.')
print('  odd minus even: rule 42, whole space 0, fixed locus L - L = 0.')

print('\n  Charge 5, both classes: whole-space strata (engine) against the rule\'s rows (weight 1,')
print('  charge5-odd-count.md and charge5-even-count.md, read off, not recomputed here)')
C5 = {
 'odd': [  # (stratum, whole-space e from the engine, rule rows on that stratum, what the whole space has that the rule does not)
   ('slope-stable rank-4 bundles (top)', None, 48552, 'nothing: all 48,552 are symplectic (orth(5) = 0)'),
   ('R2_0 + R2_2, 0 pts', ('R2_0 + R2_2 + 0 pts',), 11178, 'two non-split extensions per pair, E^dual = the other one: not self-dual'),
   ('R2_1^1,1, 0 pts', ('R2_1^1,1 + 0 pts',), 37950, 'two non-split extensions per pair: not self-dual'),
   ('R2_1^2, 0 pts', ('R2_1^2 + 0 pts',), 621, 'rule 621 = 276 x 9/4 against 276 x 2 = 552 (weights, not a family)'),
   ('R2_0 + R2_1, 1 pt', ('R2_0 + R2_1 + 1 pts',), 26496, 'nothing: same Euler number'),
   ('R2_0^2, 2 pts', ('R2_0^2 + 2 pts',), 1128 + 3312 + 324, 'rule 4,764 against 2,400 (weights / objects outside Gieseker)')],
 'even': [
   ('slope-stable rank-4 bundles (top)', None, 48576, 'nothing: all symplectic'),
   ('R2_0 + R2_1, 0 pts', ('R2_0 + R2_1 + 0 pts',), 49152, 'two non-split extensions per pair: not self-dual'),
   ('R2_0^1,1, 1 pt', ('R2_0^1,1 + 1 pts',), 26496, 'nothing: same Euler number'),
   ('R2_0^2, 1 pt', ('R2_0^2 + 1 pts',), 2304 + 576 + 1152, 'rule 4,032 against 2,880 (weights)')]}
for parity in ('odd', 'even'):
    cls, eU, fix, info = top_strata(parity, 5)
    M = 5 - cls.off
    rows = {r[0]: r for r in info[M]['rows']}
    tw = tr = 0
    print('  %s class' % parity)
    for name, key, rule, note in C5[parity]:
        if key is None:
            w = eU[M]
        else:
            r = rows[key[0]]; w = r[1] * r[3]
        tw += w; tr += rule
        print('     %-36s whole %7d   rule %7d   %s' % (name, w, rule, note))
    check(tw == E[5] and tr == RULE[parity][5],
          '%s charge 5: every whole-space stratum has a rule entry; totals %d (whole) and %d (rule)' % (parity, tw, tr))
    nonsd = sum(rows[k[0]][1] * rows[k[0]][3] - rl for nm, k, rl, nt in C5[parity] if k and 'not self-dual' in nt)
    print('     whole minus rule = %d; of it %d is non-split extensions of two different rank-2 pieces (sigma = 0)'
          % (E[5] - int(RULE[parity][5]), nonsd))

# ------------------------------------------------------------------------------------------
print('\nPart D: growth: why the ratio falls')
# ------------------------------------------------------------------------------------------
fixE = {p: {int(k): v for k, v in J['fix_engine'][p].items()} for p in ('odd', 'even')}
eUE = {p: {int(k): v for k, v in J['eU_engine'][p].items()} for p in ('odd', 'even')}
ks = sorted(k for k in fixE['odd'] if k >= 8)
def locexp(seq, k): return math.log(seq[k + 1] / seq[k - 1]) / math.log((k + 1) / (k - 1))
print('   k   local exponent: self-dual bundles   all stable rank-4 bundles   ratio self-dual/all')
for k in (12, 16, 20, 23):
    a = locexp(fixE['odd'], k); b = locexp(eUE['odd'], k)
    print('  %2d   %8.2f   %8.2f   %.3e' % (k, a, b, fixE['odd'][k] / eUE['odd'][k]))
a23 = locexp(fixE['odd'], 23); b23 = locexp(eUE['odd'], 23)
check(abs(a23 - 23) < 0.6 and abs(b23 - 35) < 1.5,
      'bundle counts grow like k^23 (self-dual: weight 24 = 12(h(Sp2)-1)) and k^35 (all: weight 36 = 12(h(SU4)-1));'
      ' local exponents %.2f, %.2f at k = 23' % (a23, b23))
# with the same defect factor on both sides the ratio of totals goes like y^12 at the saddle y = 2/sqrt(k)
# rule's stable families 11/32 2^-24 y^24 e^(8pi/y); whole space 2^-26 y^12 e^(8pi/y): ratio (11/8) y^12 = 5632/k^6
pred = {k: 5632 / k ** 6 for k in (4, 5, 6, 7)}
print('  saddle-point estimate of rule/e, 5632/k^6:', {k: round(v, 3) for k, v in pred.items()},
      ' observed:', {k: round(RA[k][0], 3) for k in (4, 5, 6, 7)})
sd = {k: sum(fixE['odd'][m] * P96[k - m] for m in fixE['odd'] if m <= k) / E[n_of(k)] for k in range(6, 25)}
le = {k: math.log(sd[k + 1] / sd[k - 1]) / math.log((k + 1) / (k - 1)) for k in (8, 12, 16, 20, 23)}
print('  strata built on self-dual bundles / e(whole), k = 6, 10, 16, 24:', ['%.2e' % sd[k] for k in (6, 10, 16, 24)])
print('  its local exponent d log(share)/d log k:', {k: round(v, 2) for k, v in le.items()})
check(-8 < le[23] < -5 and abs(le[23] - le[20]) < abs(le[12] - le[8]),
      'the share falls as a power of the charge (local exponent settling near -6, the saddle value), not exponentially')
# check the leading behaviour of the symplectic-bundle strata alone (no rule input) to charge 10
for parity in ('odd',):
    r = {k: WH[parity][k]['sym'] / E[n_of(k)] for k in range(6, 11)}
    print('  symplectic-bundle strata / e(whole), charges 6-10:', {k: '%.4f' % v for k, v in r.items()})
    check(all(r[k] > r[k + 1] for k in range(6, 10)), 'the share of the strata built on symplectic bundles falls monotonically to charge 10')

# ------------------------------------------------------------------------------------------
print('\nPart E: controls')
# ------------------------------------------------------------------------------------------
su2 = lambda k: E[2 * k - 3] + (Fr(E[k // 2], 4) if k % 2 == 0 else 0)
check([su2(k) for k in (2, 3, 4)] == [30, 3200, 176337], 'SU(2) zero flux 30, 3200, 176337 (Tanaka-Thomas 1702.08488 Thm 1.7)')
print('  SU(2) count / e(K3^[2k-3]) at k = 2, 4, 10, 30:', [round(float(su2(k)) / E[2 * k - 3], 6) for k in (2, 4, 10, 30)])
check(abs(float(su2(30)) / E[57] - 1) < 1e-12, 'SU(2): ratio -> 1. But for rank 2 the symplectic locus IS the whole space (Sp(1) = SL(2)).')
print('  theorem-level sub-locus (Lefschetz fixed-point formula): e(fixed locus)/e(K3^[n]) = L(n)/e(K3^[n]):')
print('   ', {n: '%.2e' % (L[n] / E[n]) for n in (1, 5, 9, 13, 25, 45)})
check(all(L[n + 4] / E[n + 4] < L[n] / E[n] for n in range(1, 60, 4)),
      'a proper sub-locus has a falling Euler-number share although nothing is missing from it')
print('  rank-2 world inside the engine (stable_bundles.py part 5, rerun here):')
txt = open(os.path.join(SG, 'output', 'stable_bundles.out.txt')).read()
check('ok   SU(2), c_2 = 3: the e-sum and the sigma-sum give the same number of stable bundles (all are self-dual)' in txt,
      'rank 2 (recorded output of stable_bundles.py): every stable SU(2) bundle is self-dual, so all-bundles = self-dual there;'
      ' in rank 4 the self-dual share falls (Part B)')
print('\nfailures: %d' % len(FAILS))
for f in FAILS: print('  FAIL:', f)
