#!/usr/bin/env python3
"""Odd and even SO5 flux classes at charge 7 on K3: the repo's rule with every weight 1.

Same organisation as research/2026-12-18-charge6/scripts/charge6_total.py: the machine list of
Uhlenbeck strata (strata.py) is walked once, and each polystable type is assigned the families
of symplectic sheaves that lie over it:

  one rank 4 piece + points          slope-stable symplectic bundle with defects (all stable)
  two different rank 2 pieces + pts  orthogonal sum X + Y with defects (all stable)
  one rank 2 piece twice + points    (a) X (x) W with defects                    [engine A]
                                     (b) non-split self-extension of X           [engine B]
                                     (c) L(i,1): extension of X' by X, X' = X with one defect
                                         at p; 24 x 2 bundles for each X         [engines B, C]
                                     (d) L(i,2): X' = X with two defects.  New at four points.

A sheaf F of colength l_F in a bundle with Lagrangian Lam whose quotient has d defects is
semistable iff 2 j >= l (j = colength of F cap Lam in Lam, l = d + l_F = number of points of the
stratum), so L(i,d) needs d <= l/2: d = 2 first occurs at l = 4, i.e. only over S_0^2 + 4 points
in the odd class at charge 7, and there j = 2 = l_F (F maps onto E/Lam), weight 1/2.

L(i,2) (by hand, local numbers machine-checked in local4.py): the bundle is fixed by the
quotient Q = X/X' and a non-degenerate symmetric R-bilinear form on Q up to scale.
  two distinct points : forms diag(b1, b2) up to scale = C^*, Euler number 0, no contribution
  Q = k^2 at one point: P^2 minus a conic, Euler number 1; F exists only if F = E near p
  Q = J   at one point: 4 quotients x an affine line, Euler number 4; near p the sheaves F
                        with j maximal number 1, 1, 2 for colength 0, 1, 2 of F cap Lam at p
Away from p the subsheaf F cap Lam of Lam is arbitrary (Euler numbers 2, 5 for length 1, 2).

New inputs for the top stratum at charge 7:
  orthogonal slope-stable bundles = A (x) B, A rigid (odd SO(3) class beta), B in a K3 family
  (even non-zero class alpha + beta): 24 x #{beta}; counted over all 2^22 classes mod 2.

The same code is run at charges 4, 5, 6 and must reproduce 306/348, 128,256/129,561 and
19,032,160/19,087,936.  Standard library only.
"""
from fractions import Fraction as Fr
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from strata import World, strata, sums, HILB, LEF, config_euler
import local4

NCHECK, FAILS = [0], []
def check(msg, ok):
    NCHECK[0] += 1
    if not ok: FAILS.append(msg)
    print(('ok   ' if ok else 'FAIL ') + msg)

print('local counts (defects.py, local4.py) ...')
import io, contextlib
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    R = local4.compute(verbose=False)
check('local4.py: all of its internal checks pass (%d checks)' % local4.NCHECK[0], not local4.FAILS)
A, B, C, TOT = R['A'], R['B'], R['C'], R['tot']
Q2E = [1, 2, 5, 10, 20]                       # Euler numbers of punctual Quot schemes of R^2
ONTO_J = {0: 1, 1: local4.pev(R['onto'][('J', 1)], 1), 2: local4.pev(R['onto'][('J', 2)], 1)}
ONTO_K2 = {0: 1, 1: local4.pev(R['onto'][('k2', 1)], 1), 2: local4.pev(R['onto'][('k2', 2)], 1)}
NB_J, NB_K2 = Q2E[2] - 1, 1                    # L(i,2) bundles at one point, by type of Q

# ------------------------------------------------------------------------------------------
# orthogonal slope-stable bundles, by brute force over H^2(K3, Z/2) = U^3 + E8^2 mod 2
# ------------------------------------------------------------------------------------------
E8 = [[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, -1], [0, 0, -1, 2, -1, 0, 0, 0],
      [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0], [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 0, 0, 2]]
def det(M):
    M = [[Fr(x) for x in r] for r in M]; n = len(M); d = Fr(1)
    for c in range(n):
        k = next(i for i in range(c, n) if M[i][c] != 0)
        if k != c: M[c], M[k] = M[k], M[c]; d = -d
        d *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return d
check('E8 Gram matrix has determinant 1', det(E8) == 1)
U = [[0, 1], [1, 0]]
BLOCKS = [U, U, U, E8, E8]
def block_table(G, a):
    """T[(q, e)] = number of x mod 2 in the block with x^2/2 = q mod 2 and x.a = e mod 2."""
    n = len(G); T = {}
    for m in range(2 ** n):
        x = [(m >> i) & 1 for i in range(n)]
        sq = sum(G[i][j] * x[i] * x[j] for i in range(n) for j in range(n))
        q = (sq // 2) % 2
        e = sum(G[i][j] * x[i] * a[j] for i in range(n) for j in range(n)) % 2
        T[(q, e)] = T.get((q, e), 0) + 1
    return T
def lattice_counts(alpha_first):
    """N[(q(beta), alpha.beta)] over all 2^22 classes beta; alpha lives in the first U."""
    N = {(0, 0): 1}
    for k, G in enumerate(BLOCKS):
        T = block_table(G, alpha_first if k == 0 else [0] * len(G))
        N2 = {}
        for (q1, e1), c1 in N.items():
            for (q2, e2), c2 in T.items():
                key = ((q1 + q2) % 2, (e1 + e2) % 2); N2[key] = N2.get(key, 0) + c1 * c2
        N = N2
    return N
ORTH = {}
for parity, al, qa in (('odd', [1, 1], 1), ('even', [1, 0], 0)):
    N = lattice_counts(al)
    assert sum(N.values()) == 2 ** 22
    # q(alpha + beta) = q(alpha) + q(beta) + alpha.beta
    both_odd = sum(c for (q, e), c in N.items() if q == 1 and (qa + q + e) % 2 == 1)
    odd_even = sum(c for (q, e), c in N.items() if q == 1 and (qa + q + e) % 2 == 0)
    if qa == 1: odd_even -= 1                 # beta = alpha: alpha + beta = 0 carries no stable bundle of this charge
    ORTH[parity] = {6: both_odd // 2, 7: 24 * odd_even}
check('orthogonal bundles at charge 6 (rigid (x) rigid): 2^19 - 2^9 in both classes (earlier note), by brute force',
      ORTH['odd'][6] == ORTH['even'][6] == 2 ** 19 - 2 ** 9)
check('orthogonal bundles at charge 7 (rigid (x) K3 family): 24 (2^20 - 1) odd, 24 x 2^20 even',
      ORTH['odd'][7] == 24 * (2 ** 20 - 1) and ORTH['even'][7] == 24 * 2 ** 20)

def weight(j, l):
    return 1 if 2 * j > l else Fr(1, 2) if 2 * j == l else 0

def stable_symplectic(parity, verbose=True):
    """slope-stable symplectic bundles at charges 4..7 (Lefschetz number of the duality)."""
    off = 3 if parity == 'odd' else 4
    s = {}; info = {}
    for k in (4, 5):
        w = World(parity, {})
        n = w.half((2, k - off)); se, ss, _ = sums(w, (2, k - off), skip_top=True)
        s[k] = HILB[n] - se
        assert s[k] == LEF[n] - ss            # all self-dual, none orthogonal, below charge 6
    w = World(parity, {5 - off: s[5]})
    n = w.half((2, 6 - off)); se, ss, _ = sums(w, (2, 6 - off), skip_top=True)
    eU6 = HILB[n] - se
    s[6] = LEF[n] - ss - ORTH[parity][6]
    # charge 7: the charge 6 pieces enter the boundary; all slope-stable ones in the e-sum, and only
    # with sigma = 0 in the sigma-sum (checked), so their self-duality does not matter there
    w = World(parity, {5 - off: s[5], 6 - off: eU6})
    n = w.half((2, 7 - off)); se, ss, rows = sums(w, (2, 7 - off), skip_top=True)
    for lab, e, a1, am, _ in rows:
        if lab.startswith('R4_%d' % (6 - off)): assert am == 0, lab
    fix = LEF[n] - ss
    s[7] = fix - ORTH[parity][7]
    info = {'n': n, 'eU6': eU6, 'eU7': HILB[n] - se, 'fix7': fix, 'sigma_sum': ss, 'e_sum': se}
    if verbose:
        print('   n = %d, e(K3^[13]) = %d, L(13) = %d' % (n, HILB[n], LEF[n]))
        print('   boundary e-sum = %d, boundary sigma-sum = %d' % (se, ss))
        print('   slope-stable locally free sheaves at charge 7      = %d' % info['eU7'])
        print('   self-dual ones = L(13) - sigma-sum                 = %d' % fix)
        print('   orthogonal ones (rigid (x) K3 family)              = %d' % ORTH[parity][7])
        print('   slope-stable SYMPLECTIC bundles at charge 7        = %d' % s[7])
    return s, info

def count(parity, k, s, verbose=True):
    off = 3 if parity == 'odd' else 4
    w = World(parity, {m: s[m + off] for m in range(1, k - off) if s.get(m + off)})
    target = (2, k - off)
    rows = [('slope-stable symplectic bundles', '(top stratum)', Fr(s[k]))]
    nstrata = 0
    for T in strata(w, target):
        if T['top']: continue
        nstrata += 1
        lam = T['points']; l = sum(lam)
        assert l <= 4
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
            rows.append(('X (x) W, %d defects' % l, T['label'], nX * cfg * A(list(lam))))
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
            if l >= 4:                                              # L(i,2): both defects of E/Lam at one point p
                assert l == 4 and ext1 == 0
                d2 = Fr(0)
                for part in set(lam):
                    if part < 2: continue
                    rest = list(lam); rest.remove(part)
                    marked = cfg * lam.count(part)
                    at_p = NB_J * ONTO_J[part - 2] + NB_K2 * ONTO_K2[part - 2]
                    away = 1
                    for a in rest: away *= Q2E[a]
                    d2 += nX * marked * at_p * away * weight(2, 4)
                rows.append(('L(i,2) bundles, 2 more defects', T['label'], d2))
    total = sum(r[2] for r in rows)
    if verbose:
        for fam, lab, v in rows:
            print('   %-36s %-30s %14s' % (fam, lab, v))
        print('   %-36s %-30s %14s' % ('total (%d boundary strata)' % nstrata, '', total))
    return total, rows

res = {}; ROWS = {}; S = {}
for parity in ('odd', 'even'):
    print('\n%s flux class' % parity)
    s, info = stable_symplectic(parity)
    S[parity] = s
    print('   slope-stable symplectic bundles at charges 4, 5, 6, 7: %s' % [s[4], s[5], s[6], s[7]])
    for k in (4, 5, 6, 7):
        print(' charge %d' % k)
        res[(parity, k)], ROWS[(parity, k)] = count(parity, k, s)

print()
check('charge 4: even 306, odd 348 (earlier notes, weight 1)', (res[('even', 4)], res[('odd', 4)]) == (306, 348))
check('charge 5: even 128,256, odd 129,561 (earlier notes, weight 1)', (res[('even', 5)], res[('odd', 5)]) == (128256, 129561))
check('charge 6: even 19,032,160, odd 19,087,936 (charge 6 note, weight 1)',
      (res[('even', 6)], res[('odd', 6)]) == (19032160, 19087936))
check('slope-stable symplectic bundles at charge 6: odd 4,842,352, even 4,841,728 (charge 6 note)',
      (S['odd'][6], S['even'][6]) == (4842352, 4841728))
D = {k: res[('odd', k)] - res[('even', k)] for k in (4, 5, 6, 7)}
print('\nodd(7) = %s, even(7) = %s, odd minus even = %s' % (res[('odd', 7)], res[('even', 7)], D[7]))
print('odd minus even at charges 4, 5, 6, 7: %s, %s, %s, %s' % (D[4], D[5], D[6], D[7]))

# --- family list: every stratum of the machine list got at least one family, and none is negative
neg = [(par, k, fam, lab, v) for (par, k), rows in ROWS.items() for fam, lab, v in rows if v < 0]
zero = [(par, k, fam, lab) for (par, k), rows in ROWS.items() for fam, lab, v in rows if v == 0]
nrows = sum(len(r) for r in ROWS.values())
check('no row of the tables at charges 4 to 7 is negative (%d rows; %d are zero)' % (nrows, len(zero)), not neg)
for z in zero: print('   zero row: %s charge %d, %s, %s' % z)
for parity in ('odd', 'even'):
    off = 3 if parity == 'odd' else 4
    w = World(parity, {m: S[parity][m + off] for m in range(1, 7 - off) if S[parity].get(m + off)})
    labs = {T['label'] for T in strata(w, (2, 7 - off)) if not T['top']}
    used = {lab for _, lab, _ in ROWS[(parity, 7)]}
    check('%s class, charge 7: each of the %d boundary strata of the machine list carries a family' % (parity, len(labs)),
          labs <= used)

# --- the finer pieces of the growth bound: R4 strata alone
p96 = [1, 96, 4752, 161408]
for parity in ('odd', 'even'):
    s = S[parity]
    lb = s[5] * p96[2] + s[6] * p96[1] + s[7]
    got = sum(v for fam, lab, v in ROWS[(parity, 7)] if fam.startswith('stable bundle') or fam.startswith('slope-stable'))
    check('%s class, charge 7: stable bundles with defects give s5 p96(2) + s6 p96(1) + s7 = %d (rows add to the same), <= count'
          % (parity, lb), lb == got and lb <= res[(parity, 7)])

# --- the bridge (D-sector), weight 1 column
import bridge_d6, bridge7
known = [0, 0, 0, Fr(1, 4), Fr(D[4]), Fr(D[5]), Fr(D[6])]
print()
for sh in (Fr(15, 2), Fr(8)):
    p_old = bridge_d6.predict(sh, known)[0][7]
    p_new, cf = bridge7.predict_next(sh, known)
    check('shift %s: two independent derivations of the bridge give the same D(7) = %s' % (sh, p_new), p_old == p_new)
    print('   D(7) = ' + ' + '.join('%s D(%d)' % (c, n) for n, c in sorted(cf.items(), reverse=True) if c))
P8 = bridge7.predict_next(Fr(8), known)[0]
P152 = bridge7.predict_next(Fr(15, 2), known)[0]
check('shift 8 prediction is 11,585,229/2 = 5,792,614.5; its half comes only from -3990 x D(3), D(3) = 1/4',
      P8 == Fr(11585229, 2) and bridge7.predict_next(Fr(8), known)[1][3] == -3990)
print('   count: D(7) = %s (denominator %d);  shift 8 wants %s,  shift 15/2 wants %s' % (D[7], Fr(D[7]).denominator, P8, P152))
print('   fractional parts: odd(7) %s, even(7) %s' % (res[('odd', 7)] % 1, res[('even', 7)] % 1))
check('integrality alone does not exclude shift 8: the count is a half-integer too (11,178 x 1/4 from A_2 (x) W)',
      Fr(D[7]).denominator == 2 and P8.denominator == 2)
check('shift 15/2 wants a quarter-integer; the count is a half-integer', P152.denominator == 4)
print('   D(7) count - shift 8 prediction = %s   (ratio count / prediction = %.6f)' % (D[7] - P8, float(D[7] / P8)))
fit8 = (D[7] == P8)
print('   shift 8 %s' % ('FITS the count' if fit8 else 'does NOT fit the count'))
vals = [(par, fam, lab, v) for par in ('odd', 'even') for fam, lab, v in ROWS[(par, 7)] if v]
near = [(par, fam, lab, v, sgn) for par, fam, lab, v in vals for sgn in (1, -1) if D[7] + sgn * v == P8]
check('no single family, dropped or counted twice, moves the difference onto the shift 8 prediction', not near)
by_defects = {}
for par, sgn in (('odd', 1), ('even', -1)):
    for fam, lab, v in ROWS[(par, 7)]:
        pts = lab.split('pt^')[1] if 'pt^' in lab else ''
        l = sum(int(a) for a in pts.split(',')) if pts else 0
        by_defects[l] = by_defects.get(l, 0) + sgn * v
print('   odd minus even by number of points in the stratum: %s' % {l: str(v) for l, v in sorted(by_defects.items())})
# what the next shifts say
for sh in (Fr(17, 2), Fr(9)):
    try:
        nxt, cf = bridge7.predict_next(sh, known + [Fr(D[7])])
        print('   shift %s: D(7) is an input; D(8) = %s' % (sh, nxt))
    except Exception as ex:
        print('   shift %s: %s' % (sh, ex))

print('\n%d checks, %d failed' % (NCHECK[0], len(FAILS)))
for f in FAILS: print('   FAILED: ' + f)
sys.exit(1 if FAILS else 0)
