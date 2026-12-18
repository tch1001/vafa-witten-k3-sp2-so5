"""Nonzero flux, charge 4, under slope stability: odd minus even.
Pieces (by hand, see slope-stability.md section 4):
  odd : 276 orthogonal sums S0 + A1 (no isotropic slope-0 subsheaf: same as the rule),
        X (x) W with one defect (A_slope per point, computed here over F_q),
        new hulls V = nonsplit extension 0 -> S0 -> V -> K -> 0, K = ker(S0 -> C_p),
        one per (p, line in S0_p), weight 1/2 each (unique Lagrangian S0, Higgs field 0).
  even: 306 as in the rule (no defects: slope flags = rule flags).
X (x) W under slope: Higgs field 0, both Lagrangians F cap (X (x) e+-) are slope-0 equality
flags for every F, so weight 1 - 1/2 - 1/2 = 0 on the split form; on the non-split form e+-
are not rational, weight 1, |Aut| = |O(2)^-| = 2(q+1).  Stack count per configuration
= #Quot(F_q) / (2(q+1)) -> e(punctual Quot of O^4)/4."""
from fractions import Fraction as Fr
from slope_local import punctual_quot

def quot_conf(conf, q):
    r = 1
    for n in conf:
        r *= punctual_quot(4, q, n)
    return r

def A_slope(conf):
    # rational function of q; evaluate the limit by interpolating at large q-values is not
    # needed: split part is 0 identically, non-split part is Quot(q)/(2(q+1)), so q -> 1 gives
    # Quot(1)/4, and Quot(1) = prod e(punctual Quot) (polynomial count).
    return Fr(quot_conf(conf, 1), 4)

def A_rule_check(q):
    # rule at one defect, as a control: split form keeps P^3 minus two lines, weight 1,
    # |Aut| 2(q-1); non-split keeps all of P^3, |Aut| 2(q+1).  -> 3 (gieseker.txt: rule A = 3)
    split = Fr(q**3 + q**2 + q + 1 - 2*(q + 1), 2*(q - 1))
    nonsplit = Fr(q**3 + q**2 + q + 1, 2*(q + 1))
    return split + nonsplit

checks = 0
for q in (3, 5, 7, 11):
    assert A_rule_check(q) == Fr((q + 1)**2, 2) + Fr(q*q + 1, 2); checks += 1
print('rule control, one defect: (q+1)^2/2 + (q^2+1)/2 -> ', Fr(4, 2) + Fr(2, 2), '(rule A = 3)')
for conf in ([], [1], [1, 1], [2], [1, 1, 1], [2, 1], [3]):
    print('X (x) W per configuration under slope', conf, A_slope(conf))
assert A_slope([]) == Fr(1, 4); checks += 1   # same as rule and Gieseker with no defects

odd = 276 + 24 * A_slope([1]) + 24 * 2 * Fr(1, 2)
even = 306
print('charge 4 under slope: odd', odd, '= 276 + 24 x', A_slope([1]), '+ 48 x 1/2;  even', even,
      '; odd - even =', odd - even)
print('compare: duality 3, rule 42, Gieseker -282')
print(checks, 'checks ok')
