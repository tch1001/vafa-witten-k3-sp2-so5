#!/usr/bin/env python3
"""Bookkeeping for the hand count of the even SO(5) flux class at charge 5.

This script only does the arithmetic of the stratification described in
shift-fit.md section 5 and checks it for internal consistency.  It is not
an independent point count.  Run:  python3 -I even5_count.py
"""
from fractions import Fraction as Fr

# Euler numbers of Hilbert schemes of points on a K3 surface: prod (1-q^m)^-24
N = 8
ser = [1] + [0] * N
for m in range(1, N + 1):
    for _ in range(24):
        for n in range(m, N + 1):
            ser[n] += ser[n - m]
eK3 = ser
print('e(K3^[n]), n=0..8:', eK3)
assert eK3[:6] == [1, 24, 324, 3200, 25650, 176256]

# Mukai vectors.  v_k = (4, 2 xi, xi^2/2 + 4 - k), pairing <(r,c,a),(r',c',a')> = c.c' - r a' - r' a
def v2(k):
    return 8 * k - 32
print()
print('charge k, v^2 = 8k-32, expected dimension 8k-30 (rank 4 twisted sheaves), SP2 dimension 6k-20:')
for k in (3, 4, 5, 6):
    for cls, half in (('even', 0), ('odd', 1)):          # xi^2/2 mod 2
        third_parity = (half + 4 - k) % 2
        print('   k=%d %-4s class: v^2=%3d  v is %s' % (
            k, cls, v2(k), 'primitive' if third_parity else 'twice a class u with u^2=%s' % Fr(v2(k), 4)))
print('   k=5 even: primitive, v^2=8, so the moduli space of stable sheaves is smooth of')
print('   dimension 10 and of K3^[5] type, Euler number', eK3[5])
print('   k=5: SP2 dimension 6k-20 = %d = %d = 8k-30, so every deformation is symplectic' % (6 * 5 - 20, 8 * 5 - 30))
print('   k=4 even: v = 2 v_8 with v_8 isotropic, matching the charge 4 count (pairs of points of M_8)')

# rank two pieces: v_8^2 = 0 (surface M_8), v_12^2 = 4 (sixfold M_12), <v_8,v_12> = 2
v8v8, v12v12, v8v12 = 0, 4, 2
assert v8v8 + v12v12 + 2 * v8v12 == v2(5)
eM8, eM12 = eK3[1], eK3[3]
eM12_nonlf = 2 * eM8 * 24            # P^1 bundle over M_8 x S
eM12_lf = eM12 - eM12_nonlf
eI = eM12_nonlf                      # pairs (B, A) with A non locally free and A** = B
print()
print('M_8: e=%d.  M_12: e=%d, not locally free %d, locally free %d' % (eM8, eM12, eM12_nonlf, eM12_lf))

# sheaves in M_v that are not slope stable: extensions 0 -> A -> F -> B -> 0, A in M_12, B in M_8
# ext^1(B,A) = <v_8,v_12> + hom(A,B) = 2 off the incidence I, 3 on it
e_inc_space = 2 * (eM8 * eM12 - eI) + 3 * eI
S1_lf = 2 * eM8 * eM12_lf                    # one destabilising subsheaf, A locally free
S2 = 2 * (eM8 * eM12_nonlf - eI) // 2        # two destabilising subsheaves
S1_nonlf, Sinf = 2 * eI, eI // 2             # over the incidence: P^2 fibres, 3 = 2 + 2*(1/2)
assert S1_lf + 2 * S2 + S1_nonlf + 2 * Sinf == e_inc_space == 154752
eSigma = S1_lf + S2 + S1_nonlf + Sinf
eU = eK3[5] - eSigma
print('incidence space e=%d (checked two ways); non slope stable locus e=%d; slope stable part U: e=%d'
      % (e_inc_space, eSigma, eU))
assert (eSigma, eU) == (127680, 48576)

strata = [
    ('slope stable symplectic bundles and sheaves (U)', eU, 'trivial', 1, 'smooth, weight +1'),
    ('S+ perp S-, both locally free', eM8 * eM12_lf, 'mu_2', 1, 'smooth SP2 deformation space, weight +1'),
    ('generic one-point defects on N1 perp N2', 0, 'mu_2', 1, 'class (L+1)^2 (L-1), Euler number 0'),
    ('N2 perp N1\' with N1\' not locally free, N1 != N2', eM8 * eM12_nonlf - eI, 'mu_2', 1, 'argued smooth (T^1 of dimension 10), weight +1'),
    ('defects on non-split extensions', 2 * eI, '?', None, 'weight not pinned'),
    ('special defects over the incidence, open part', eI // 2, '?', None, 'weight not pinned'),
    ('special defects over the incidence, diagonal part', eI, '?', None, 'weight not pinned'),
]
print()
solid = 0; loose = []
for name, e, sym, w, status in strata:
    print('   %-52s e=%6d  %-8s %s' % (name, e, sym, status))
    if w is None:
        loose.append(e)
    else:
        solid += w * e
print()
print('pinned part: %d   unpinned Euler numbers: %s (total %d)' % (solid, loose, sum(loose)))
print('all unpinned weights +1: %d' % (solid + sum(loose)))
print('unpinned weights anywhere in [-2, +3]: between %d and %d' % (solid - 2 * sum(loose), solid + 3 * sum(loose)))
print('bundles only (U and S+ perp S- locally free): %d' % (eU + eM8 * eM12_lf))
print('orbifold variant (1/2 on every mu_2 stratum, unpinned at 1/2): %s' % (eU + Fr(eM8 * eM12_lf + eM8 * eM12_nonlf - eI + sum(loose), 2)))
print('gcd of the unpinned Euler numbers: 576 = 2^6 * 9, so the total is an integer unless a weight has denominator 128 or more')
print()
bridge = {'9/2': Fr(162915, 2), '19/4': Fr(359785, 8), '5 (with 306)': Fr(25824), '21/4 (with 306)': Fr(20760),
          '11/2': Fr(18105, 2), '23/4': Fr(128403, 8)}
print('bridge values for the even class at charge 5 (from shift_fit.py), against the pinned part %d:' % solid)
for k, v in bridge.items():
    print('   s=%-16s %12s = %10.2f   hand count / bridge = %5.1f' % (k, v, float(v), solid / float(v)))
