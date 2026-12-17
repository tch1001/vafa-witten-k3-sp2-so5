#!/usr/bin/env python3
"""Odd and even SO5 flux classes at charge 6 on K3: the repo's rule with every weight 1.

The count is organised by the machine list of Uhlenbeck strata (strata.py): every polystable
type (stable pieces with multiplicities + points with multiplicities) of the class appears
once, and each is assigned the families of symplectic sheaves that lie over it:

  one rank 4 piece + points          slope-stable symplectic bundle with defects (all stable)
  two different rank 2 pieces + pts  orthogonal sum X + Y with defects (all stable)
  one rank 2 piece twice + points    (a) X (x) W with defects                [defects.py, engine A]
                                     (b) non-split self-extension of X, a P(Ext^1(X,X)) of
                                         bundles with one Lagrangian         [engine B]
                                     (c) L(i,1): extension of X' by X, X' = X with one defect
                                         at a point p; 24 x 2 bundles for each X [engines B, C]

A sheaf F of colength l in the bundle is semistable iff 2 j >= l for every Lagrangian
(j = colength of F cap Lam in Lam; l = number of points of the stratum), stable iff strict;
a strictly semistable sheaf with one flag and automorphisms +-1 counts 1/2 (rule: F_0 - F_1/2).
L(i,d) with d >= 2 would need 2 (l - d) >= l, impossible for l <= 3.

The same code is run at charges 4 and 5 and must reproduce 306, 348, 128,256 and 129,561.
Standard library only.
"""
from fractions import Fraction as Fr
import io, os, sys, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from strata import World, strata, sums, HILB, LEF, config_euler
import defects

NCHECK, FAILS = [0], []
def check(msg, ok):
    NCHECK[0] += 1
    if not ok: FAILS.append(msg)
    print(('ok   ' if ok else 'FAIL ') + msg)

print('local counts (defects.py) ...')
with contextlib.redirect_stdout(io.StringIO()):
    R = defects.compute(verbose=False)
check('defects.py: all of its internal checks pass', not defects.FAILS)
A, B, C, TOT = R['A'], R['B'], R['C'], R['tot']
NO_ORTH = 2 ** 19 - 2 ** 9

def weight(j, l):
    return 1 if 2 * j > l else Fr(1, 2) if 2 * j == l else 0

def stable_symplectic(parity):
    """slope-stable symplectic bundles at charges 4, 5, 6 (as in charge6_mustable.py)."""
    off = 3 if parity == 'odd' else 4
    s = {}
    for k in (4, 5):
        w = World(parity, {})
        n = w.half((2, k - off)); se, ss, _ = sums(w, (2, k - off), skip_top=True)
        s[k] = HILB[n] - se
        assert s[k] == LEF[n] - ss            # all self-dual, none orthogonal, below charge 6
    w = World(parity, {5 - off: s[5]})
    n = w.half((2, 6 - off)); se, ss, _ = sums(w, (2, 6 - off), skip_top=True)
    s[6] = LEF[n] - ss - NO_ORTH
    return s

def count(parity, k, s, verbose=True):
    off = 3 if parity == 'odd' else 4
    w = World(parity, {m: s[m + off] for m in range(1, k - off) if s.get(m + off)})
    target = (2, k - off)
    rows = [('slope-stable symplectic bundles', '(top stratum)', Fr(s[k]))]
    for T in strata(w, target):
        if T['top']: continue
        lam = T['points']; l = sum(lam)
        assert l <= 3
        cfg = config_euler(24, lam) if lam else 1
        quot = 1
        for a in lam: quot *= TOT[a]
        pieces = T['pieces']
        nobj = sum(len(mu) for _, _, mu in pieces)
        if nobj == 1 and pieces[0][1][0] == 2:                       # one rank 4 piece
            rows.append(('stable bundle, charge %d, %d defects' % (k - l, l), T['label'], Fr(T['e'] * quot)))
        elif nobj == 2:                                              # two different rank 2 pieces
            rows.append(('orthogonal sum, %d defects' % l, T['label'], Fr(T['e'] * quot)))
        else:                                                        # one rank 2 piece, twice
            (name, x, mu), = pieces
            assert mu == (2,) and x[0] == 1
            nX = T['e'] // cfg
            ext1 = 2 * w.half(x)
            a = nX * cfg * A(list(lam))
            rows.append(('X (x) W, %d defects' % l, T['label'], a))
            if ext1:
                b = nX * ext1 * cfg * sum(weight(j, l) * e for j, e in B(list(lam)).items())
                rows.append(('self-extensions of X, %d defects' % l, T['label'], b))
            c = Fr(0)
            for part in set(lam):                                   # the point p of the L(i,1) bundle
                rest = list(lam); rest.remove(part)
                marked = cfg * lam.count(part)
                for jp, ep in C[part - 1].items():
                    for jr, er in B(rest).items():
                        c += nX * 2 * marked * ep * er * weight(jp + jr, l)
            if lam: rows.append(('L(i,1) bundles, %d more defects' % (l - 1), T['label'], c))
    total = sum(r[2] for r in rows)
    if verbose:
        for fam, lab, v in rows:
            if v: print('   %-36s %-26s %12s' % (fam, lab, v))
        print('   %-36s %-26s %12s' % ('total', '', total))
    return total, rows

res = {}; ROWS = {}
for parity in ('odd', 'even'):
    s = stable_symplectic(parity)
    print('\n%s flux class: slope-stable symplectic bundles at charges 4, 5, 6: %s' % (parity, [s[4], s[5], s[6]]))
    for k in (4, 5, 6):
        print(' charge %d' % k)
        res[(parity, k)], rows = count(parity, k, s)
    ROWS[parity] = rows                     # the charge 6 rows

print()
check('charge 4: even 306, odd 348 (earlier notes, weight 1)', (res[('even', 4)], res[('odd', 4)]) == (306, 348))
check('charge 5: even 128,256, odd 129,561 (earlier notes, weight 1)', (res[('even', 5)], res[('odd', 5)]) == (128256, 129561))
D = {k: res[('odd', k)] - res[('even', k)] for k in (4, 5, 6)}
print('\nodd(6) = %s, even(6) = %s, odd minus even = %s' % (res[('odd', 6)], res[('even', 6)], D[6]))
print('odd minus even at charges 4, 5, 6: %s, %s, %s' % (D[4], D[5], D[6]))

# --- the bridge (D-sector), weight 1 column
import bridge_d6
known = [0, 0, 0, Fr(1, 4), Fr(D[4]), Fr(D[5])]
p132 = bridge_d6.predict(Fr(13, 2), known)[0][6]
p7 = bridge_d6.predict(Fr(7), known)[0][6]
print('\nbridge, weight 1: shift 13/2 predicts %s, shift 7 predicts %s; count gives %s' % (p132, p7, D[6]))
check('bridge predictions at weight 1 are 232,518 (shift 13/2) and 159,608 (shift 7)', (p132, p7) == (232518, 159608))
check('the count equals neither', D[6] not in (p132, p7))
vals = [v for par in ('odd', 'even') for _, _, v in ROWS[par] if v]
check('no single family, dropped or counted twice, moves the difference onto either prediction',
      all(D[6] + sgn * v not in (p132, p7) for v in vals for sgn in (1, -1)))
by_defects = {}
for par, sgn in (('odd', 1), ('even', -1)):
    for fam, lab, v in ROWS[par]:
        pts = lab.split('pt^')[1] if 'pt^' in lab else ''
        l = sum(int(a) for a in pts.split(',')) if pts else 0
        by_defects[l] = by_defects.get(l, 0) + sgn * v
print('   odd minus even by number of points in the stratum: %s' % {l: str(v) for l, v in sorted(by_defects.items())})
for sh in (Fr(15, 2), Fr(8)):
    out = bridge_d6.predict(sh, known + [Fr(D[6])])[0]
    cf = [bridge_d6.predict(sh, [Fr(int(i == n)) for i in range(7)])[0][7] for n in (6, 5, 4, 3)]
    print('   shift %s: D(6) is an input; D(7) = %s D(6) + %s D(5) + %s D(4) + %s D(3) = %s' % ((sh,) + tuple(cf) + (out[7],)))
    assert cf[0] * D[6] + cf[1] * D[5] + cf[2] * D[4] + cf[3] * Fr(1, 4) == out[7]
check('shift 15/2 would need a quarter-integer at charge 7, shift 8 a half-integer',
      bridge_d6.predict(Fr(15, 2), known + [Fr(D[6])])[0][7].denominator == 4
      and bridge_d6.predict(Fr(8), known + [Fr(D[6])])[0][7].denominator == 2)

print('\n%d checks, %d failed' % (NCHECK[0], len(FAILS)))
for f in FAILS: print('   FAILED: ' + f)
sys.exit(1 if FAILS else 0)
