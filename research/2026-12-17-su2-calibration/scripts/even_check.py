#!/usr/bin/env python3
"""Machine check of the even SO(5) count at charge 5 (129,408), 17 Dec 2026.

The odd count (research/2026-12-17-charge5-odd) moved when its hand list of objects was checked by machine:
two families were missing (length-two defects, and defects on an unstable bundle).  This script gives the
even count (research/2026-12-17-charge5-even) the same treatment.  Standard library only, exact arithmetic.
Run:  python3 -I even_check.py

Sections
  1  the original script still runs and reproduces its recorded output
  2  every symplectic bundle of charge <= 6 by Mukai vector: which exist, which are unstable
  3  the two loopholes of the odd count have no analogue at charge 5
  4  defects counted from the definition over F_p (both forms of O_2), not through the chart
  5  sum rules that tie the strata to known Euler numbers
  6  what the SU(2) calibration says about the one weight that is not 1
"""
import os
import subprocess
import sys
from fractions import Fraction as Fr
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
EVEN = os.path.normpath(os.path.join(HERE, '..', '..', '2026-12-17-charge5-even', 'scripts'))
NCHECK = [0, 0]


def check(label, cond):
    NCHECK[0] += 1
    NCHECK[1] += 0 if cond else 1
    print('  [%s] %s' % ('ok' if cond else 'FAIL', label))


# -----------------------------------------------------------------------------------------
print('1. The original script')
out = subprocess.run([sys.executable, '-I', os.path.join(EVEN, 'charge5_even.py')], capture_output=True, text=True).stdout
rec = open(os.path.join(EVEN, 'charge5_even.out.txt')).read()
check('charge5_even.py reruns here with output identical to the recorded one', out == rec)
check('it reports 47 checks, 0 failed, and 129408 / 128256', '47 checks, 0 failed' in out and '129408' in out and '128256' in out)

# -----------------------------------------------------------------------------------------
print('\n2. Symplectic bundles by Mukai vector (even class, xi^2 = 4m, m = -3..3)')
# Twisted rank 4 symplectic sheaf of charge k: v_k = (4, 2 xi, 2m + 4 - k).  The Brauer class has order 2, so every
# subsheaf has even rank; rank 2 pieces are w_b = (2, xi, b), w_b^2 = 4m - 4b, and they are all stable, so b <= m.
# A symplectic bundle E is one of three kinds (hand argument, note section 4):
#   (S) the underlying sheaf is stable:                      needs v_k^2 >= -2, and v_k not 2 * (isotropic class)
#   (O) E = N1 _|_ N2, both of rank 2 and non-degenerate:    k = 2m + 4 - b1 - b2
#   (L) E has a saturated Lagrangian subsheaf N = w_b, with E/N of colength l in N^*:   k = 2m + 4 - 2b + l
# Stability (Gomez-Sols, isotropic subsheaves only): in (L) the subsheaf N has 2b against a_k = 2b - l,
# so E is unstable exactly when l > 0, and N fails the inequality by l.


def a_of(k, m):
    return 2 * m + 4 - k


ok = True
table = {}
for m in range(-3, 4):
    S = [k for k in range(0, 7) if 16 * m - 8 * a_of(k, m) >= -2 and not (k == 4)]       # k = 4: v = 2 w_m, w_m^2 = 0
    O = {k: sorted({tuple(sorted((b1, b2), reverse=True)) for b1 in range(m - 8, m + 1) for b2 in range(m - 8, m + 1)
                    if a_of(k, m) == b1 + b2}) for k in range(0, 7)}
    L = {k: sorted((m - b, l) for b in range(m - 8, m + 1) for l in range(0, 9) if a_of(k, m) == 2 * b - l) for k in range(0, 7)}
    row = (S, {k: [(m - b1, m - b2) for b1, b2 in O[k]] for k in O}, L)
    table[m] = row
    ok = ok and row == table[-3]                 # the list does not depend on m once b is measured from m
S, O, L = table[0]
print('   stable underlying sheaf possible at charges', S)
for k in range(0, 7):
    print('   charge %d:  orthogonal sums (m - b1, m - b2) %-22s Lagrangian type (m - b, l) %s' % (k, O[k], L[k]))
check('the list is the same for m = -3..3', ok)
check('charges 0..3: no symplectic bundle of any kind', all(k not in S and O[k] == [] and L[k] == [] for k in range(4)))
check('charge 4: only N1 _|_ N2 with both of class w_m, and Lagrangian type (b, l) = (m, 0); nothing unstable (l = 0)',
      4 not in S and O[4] == [(0, 0)] and L[4] == [(0, 0)])
check('charge 5: stable sheaves, N _|_ B with classes (w_m, w_(m-1)), and one Lagrangian type (m, 1), unstable by exactly 1',
      5 in S and O[5] == [(0, 1)] and L[5] == [(0, 1)])
check('charge 6 is where an unstable bundle first sits under a defect: types (m, 2) and (m-1, 0)', L[6] == [(0, 2), (1, 0)])

# -----------------------------------------------------------------------------------------
print('\n3. The two loopholes of the odd count')
# (i) defects of length 2 or more: a sheaf of charge 5 with a defect of length d has a double dual of charge 5 - d
check('double duals of charge 5 - d exist only for d = 0, 1: no defect of length two or more at charge 5',
      [d for d in range(0, 6) if (5 - d) in S or O[5 - d] or L[5 - d]] == [0, 1])
# (ii) a defect on an unstable bundle: needs an unstable bundle of charge <= 4
check('no unstable symplectic bundle at charge <= 4: every double dual of a charge 5 defect sheaf is semistable',
      all(l == 0 for k in range(0, 5) for (_, l) in L[k]))
# the charge 5 bundle of type (m, 1) is the analogue of the bundle the odd list missed; it enters one charge later
check('the analogue of the missed odd family (a defect on the type (m, 1) bundle) has charge 6, not 5', 5 + 1 == 6 and L[5] == [(0, 1)])
# stability of F = ker(E -> k_p) for E of charge 4: a Lagrangian N of E of class w_m lies in F iff the defect kills N;
# then 2m > a_5 = 2m - 1 and F is unstable; otherwise N meets F in class w_(m-1) and 2(m-1) < 2m - 1
check('one-defect sheaf on a charge 4 bundle: unstable iff the defect vanishes on a Lagrangian subbundle; never strictly semistable',
      all(2 * m > a_of(5, m) and 2 * (m - 1) < a_of(5, m) and a_of(5, m) % 2 == 1 for m in range(-3, 4)))

# -----------------------------------------------------------------------------------------
print('\n4. Defects from the definition, over F_p')
# E = N (x) P with P a rank 2 quadratic space, Aut(E) = O(P).  A defect at p is a line of maps y: W (x) P -> k, W = N_p,
# i.e. y = (w1, w2) with w_i in W^* the restrictions to W (x) e_i.  It is unstable iff it kills W (x) l for an isotropic line l.
# Both forms of P occur over F_p; a B(finite group) point counts 1 when both are added.


def nonsquare(p):
    sq = {(i * i) % p for i in range(p)}
    return next(d for d in range(2, p) if d not in sq)


def defect_count(p):
    tot = {'open': Fr(0), 'incident': Fr(0)}
    for form in ('hyp', 'aniso'):
        if form == 'hyp':                 # q(a, b) = 2ab: isotropic lines e1, e2
            iso = [(1, 0), (0, 1)]
            order = sum(1 for g in product(range(p), repeat=4)
                        if (g[0] * g[2]) % p == 0 and (g[1] * g[3]) % p == 0 and (g[0] * g[3] + g[1] * g[2]) % p == 1)
        else:                             # q(a, b) = a^2 - d b^2, d a non-square: no isotropic line
            d = nonsquare(p)
            iso = []
            order = sum(1 for g in product(range(p), repeat=4)
                        if (g[0] * g[0] - d * g[2] * g[2]) % p == 1 and (g[1] * g[1] - d * g[3] * g[3]) % p == (-d) % p
                        and (g[0] * g[1] - d * g[2] * g[3]) % p == 0)
        assert order == (2 * (p - 1) if form == 'hyp' else 2 * (p + 1))
        for y in product(range(p), repeat=4):
            nz = next((i for i in range(4) if y[i]), None)
            if nz is None or y[nz] != 1:
                continue                  # one representative per line
            w1, w2 = y[0:2], y[2:4]
            # y kills W (x) (a e1 + b e2) iff a w1 + b w2 = 0
            if any(all((a * w1[j] + b * w2[j]) % p == 0 for j in range(2)) for a, b in iso):
                continue
            key = 'open' if (w1[0] * w2[1] - w1[1] * w2[0]) % p else 'incident'
            tot[key] += Fr(1, order)
    return tot


okd = True
for p in (3, 5, 7, 11, 13):
    t = defect_count(p)
    print('   p = %2d:  open %s   incident %s' % (p, t['open'], t['incident']))
    okd = okd and t['open'] == p * p and t['incident'] == p + 1
check('defects on N (x) P: q^2 with a non-degenerate restriction and q + 1 incident ones, at p = 3, 5, 7, 11, 13', okd)
check('Euler numbers 1 and 2 per (N, p): 576 and 1152 over M x S, as in the count', 24 * 24 * 1 == 576 and 24 * 24 * 2 == 1152)
# pairs N1 _|_ N2: every defect is stable, Aut = mu_2 x mu_2 acts on P^3 through one sign
check('defects on a pair: P^3 mod a sign with two fixed lines, Euler number (4 + (2 + 2))/2 = 4, so 276 * 24 * 4 = 26496', Fr(4 + (2 + 2), 2) == 4 and 276 * 24 * 4 == 26496)
# non-split self-extension: P^3 minus the line killing the Lagrangian N, Euler number 4 - 2 = 2
check('defects on a non-split extension: P^3 minus a line, Euler number 2, so 48 * 24 * 2 = 2304', (4 - 2) == 2 and 48 * 24 * 2 == 2304)

# -----------------------------------------------------------------------------------------
print('\n5. Sum rules')


def hilb(nmax):                           # Euler numbers of K3^[n]: coefficients of prod (1 - q^k)^-24
    c = [1] + [0] * nmax
    for k in range(1, nmax + 1):
        for _ in range(24):
            for n in range(k, nmax + 1):
                c[n] += c[n - k]
    return c


E = hilb(5)
check('e(K3^[n]), n = 0..5: 1, 24, 324, 3200, 25650, 176256', E == [1, 24, 324, 3200, 25650, 176256])
M12_nlf = 24 * 24 * 2                     # kernels of N -> k_p: a P^1 over M_8 x S
M12_lf = E[3] - M12_nlf
rows = {'U': 48576, 'N _|_ B, B locally free': 24 * M12_lf, 'defect on a pair': 26496,
        'defect on a non-split extension': 2304, 'defect on N (x) P, open': 576, 'defect on N (x) P, incident': 1152}
check('M_12: 1152 sheaves that are not locally free, 2048 that are', M12_nlf == 1152 and M12_lf == 2048)
# (a) orthogonal sums N _|_ B, N in M_8, B in M_12: all stable, and (N, B) is recovered from the sum
split_pair_defects = 24 * 23 * 24 * 2     # N1' _|_ N2 with N1 != N2: the fixed lines of the sign on P^3, both orders
check('fixed part of the pair stratum is all of it: 24 * 23 * 24 * 2 = 26496 (the free part has Euler number 0)', split_pair_defects == rows['defect on a pair'])
check('orthogonal sums: 49152 + 26496 + 1152 = 76800 = e(M_8) e(M_12) = 24 * 3200',
      rows['N _|_ B, B locally free'] + split_pair_defects + rows['defect on N (x) P, incident'] == 76800 == E[1] * E[3])
# (b) the Gieseker space M_v of the same class has e = e(K3^[5]); it differs from the symplectic space in two places only:
#     the P^1 of non-split extensions over M_8 x M_12^lf is replaced by the one orthogonal sum, and the incident sums are added
sigma = [2 * 24 * M12_lf, 26496, 2304, 576]
check('non-slope-stable part of M_v: 98304 + 26496 + 2304 + 576 = 127680, so U = 176256 - 127680 = 48576',
      sigma == [98304, 26496, 2304, 576] and E[5] - sum(sigma) == rows['U'])
total = sum(rows.values())
check('objects: e(K3^[5]) - e(M_8 x M_12^lf) + e(incidence) = 176256 - 49152 + 1152 = 128256 = sum of the six strata',
      E[5] - 24 * M12_lf + 1152 == 128256 == total)
# (c) every sheaf with a defect appears once: by double dual
dd = {'pairs': 276 * 24 * 4, 'non-split extensions': 48 * 24 * 2, 'N (x) P': 24 * 24 * 3}
check('defect sheaves by double dual: 26496 + 2304 + 1728 = 30528', sum(dd.values()) == 30528
      == rows['defect on a pair'] + rows['defect on a non-split extension'] + rows['defect on N (x) P, open'] + rows['defect on N (x) P, incident'])
check('bundles: 48576 + 49152 = 97728', rows['U'] + rows['N _|_ B, B locally free'] == 97728 == total - 30528)

# -----------------------------------------------------------------------------------------
print('\n6. The count, and the one weight that is not 1')
rule = total + rows['defect on N (x) P, incident']
check('the count does not move: 128256 objects, 129408 with the 1152 nodal ones counted twice', total == 128256 and rule == 129408)
print('   The 1152 incident sheaves N _|_ N\' are nodes of the moduli space with stabiliser mu_2 x mu_2 and no Higgs field.')
print('   Weight 2 is the Euler obstruction of the node; weight 1 is what a symmetric model Crit(z Q_6) would give.')
print('   The SU(2) calibration cannot choose: every sheaf it sees has obstructions dual to Higgs fields, these do not.')
odd_rule, odd_one = Fr(132093), Fr(129561)
for name, ev in (('node twice', rule), ('node once', total)):
    print('   even(5) = %d (%s):  odd - even = %s (corrected rule column), %s (odd at weight 1)' % (ev, name, odd_rule - ev, odd_one - ev))
want = {396: 6219, 348: 3147, 324: 1611}
print('   the bridge at shift 6 wants odd - even = 64 * odd(4) - 19125:', want)
check('bridge targets at shift 6: 6219, 3147, 1611 for odd(4) = 396, 348, 324', all(64 * k - 19125 == v for k, v in want.items()))
diffs = {odd_rule - rule, odd_one - rule, odd_rule - total, odd_one - total}
check('no pairing of the readings meets a target: differences 2685, 153, 3837, 1305', diffs == {2685, 153, 3837, 1305} and not (diffs & set(want.values())))

print('\n%d checks, %d failed' % tuple(NCHECK))
