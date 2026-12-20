#!/usr/bin/env python3
"""How is a point with an O(2) stabiliser weighted, and does the U(1) inside it count?  (Dec 20, 2026)

Two conventions for a polystable point with reductive stabiliser G (no deformations):
  J   (Joyce-Song / Bu): eps = [pt/G with nilpotent Higgs field] - 1/2 (flag terms) + ...,
      taken at q -> 1.  The connected part of G counts.
  pi0 (component group only): weight 1/|pi0(G)|, no flag terms.  The U(1) / SL2 part drops out.
Each is computed for G = SL2 (SU(2) charge 0), G = Gm (two different sheaves I + I'), G = O(2),
calibrated on SU(2), then applied to SP2's ratio test D(4)/kappa.
Standard library only.  Run: python3 -I o2_weight.py
"""
from fractions import Fraction as Fr

FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)

def limit(f, eps=Fr(1, 10 ** 30)):
    v = f(1 + eps)
    return Fr(round(v * 10 ** 12), 10 ** 12)

# ------------------------------------------------------------------------------------------
print('1. Convention J, by finite-field classes (q = number of elements)')
# ------------------------------------------------------------------------------------------
def SL2(q):   # nilpotent cone of sl2 has q^2 points, |SL2| = q(q^2-1); flag: Borel, Levi Gm, nilpotent Higgs 0 -> 1/(q-1)
    return Fr(q * q, q * (q * q - 1)) - Fr(1, 2) * Fr(1, q - 1)
def GM(q):    # I + I': [pt/Gm] with Higgs 0, minus 1/2 for each of the two flags I in E, I' in E
    return Fr(1, q - 1) - Fr(1, 2) * (Fr(1, q - 1) + Fr(1, q - 1))
def O2(q):    # [BO(2)] = 1/(2(q-1)) + 1/(2(q+1)) = q/(q^2-1); one isotropic flag with Levi Gm -> 1/(q-1)
    return Fr(1, 2 * (q - 1)) + Fr(1, 2 * (q + 1)) - Fr(1, 2) * Fr(1, q - 1)
for q in (3, 5, 7):
    check(O2(q) == Fr(1, 2 * (q + 1)) and SL2(q) == Fr(1, 2 * (q + 1)) and GM(q) == 0,
          'q = %d: SL2 and O(2) give 1/(2(q+1)), Gm gives 0 exactly' % q)
J = {'SL2': limit(SL2), 'Gm': limit(GM), 'O2': limit(O2)}
print('   J at q -> 1:', {k: str(v) for k, v in J.items()})
PI0 = {'SL2': Fr(1), 'Gm': Fr(1), 'O2': Fr(1, 2)}
print('   pi0:        ', {k: str(v) for k, v in PI0.items()})

# ------------------------------------------------------------------------------------------
print('\n2. Calibration on SU(2) on K3 (known: Tanaka-Thomas 1/4, 0, 30, 3200, 176337)')
# ------------------------------------------------------------------------------------------
check(J['SL2'] == Fr(1, 4), 'J: charge 0, O + O with stabiliser SL2, weighs 1/4 = the known value')
check(PI0['SL2'] != Fr(1, 4), 'pi0: the same point weighs 1, not the known 1/4')
check(J['Gm'] == 0, 'J: I + I\' (two different sheaves, stabiliser Gm) weighs 0, as the known series needs '
                    '(su2_calibration.py: "whole chart 0"; 176337 = 176256 + 81 has no such term)')
check(PI0['Gm'] != 0, 'pi0: I + I\' would weigh 1 and add a term for every pair the known series does not have')
# charge 2: I_p (x) C^2, closed point (SL2) plus the P^1 of self-extensions (2 x 1/2): 1/4 + 1 per point
check(24 * (J['SL2'] + 1) == 30, 'J: charge 2, 24 x (1/4 + 1) = 30, the known value')
check(24 * (PI0['SL2'] + 1) != 30, 'pi0: 24 x (1 + 1) = 48, not 30')
print('   so in SU(2), where the answer is known, the connected part of the stabiliser counts (J);')
print('   dropping it (pi0) fails at charges 0 and 2 and for every pair I + I\'.')

# ------------------------------------------------------------------------------------------
print('\n3. SP2: the ratio D(4)/kappa under each convention, applied to every O(2) point alike')
# ------------------------------------------------------------------------------------------
# odd: 276 sums (cancel) + 24 x a with a integer; even: 276 sums + 24 x (closed O(2) point + P^1 of self-extensions = 1)
def ratio(w_o2):
    kappa = w_o2                                     # rigid S0 (x) W: an O(2) point
    lat = 6 if (24 * w_o2) % 12 else 12              # lattice of 24 Z + 24 w_o2 Z
    from math import gcd
    g = Fr(gcd(24 * w_o2.denominator, int(24 * w_o2 * w_o2.denominator)), w_o2.denominator)
    return kappa, g, g / kappa
for name, w in (('J', J['O2']), ('pi0', PI0['O2'])):
    kappa, g, r = ratio(w)
    check((Fr(12) / r).denominator != 1,
          '%-3s: O(2) point weighs %s, so kappa = %s, charge-4 lattice %sZ, D(4)/kappa in %sZ: the relation\'s 12 is not there'
          % (name, w, kappa, g, r))
# mixed: drop the U(1) for the rigid S0 (x) W only
check(Fr(6) / PI0['O2'] == 12, 'only a mixed rule (pi0 for S0 (x) W, J for the N (x) W points) gives ratio 12')
print('   but S0 (x) W and the closed point of N (x) W have the same stabiliser O(2) and the same flag;')
print('   no convention in the SU(2)-calibrated family weighs them differently.')

print('\nfailures: %d' % len(FAILS))
