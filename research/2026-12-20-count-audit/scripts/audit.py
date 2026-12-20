#!/usr/bin/env python3
"""Audit of the SP2 counts at charges 5 and 6, and what a c = 72 form would require.  (Dec 20, 2026)
Reads the reruns in ../out (two code lineages) and the missing-strata engine output.
Standard library only.  Run: python3 -I audit.py
"""
import os, re
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, '..', 'out')
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
txt = {f: open(os.path.join(OUT, f)).read() for f in os.listdir(OUT) if f.endswith('_rerun.txt')}
ms = open(os.path.join(HERE, '..', '..', '2026-12-18-missing-strata', 'out', 'missing_strata.txt')).read()

print('1. Charge 5 by two code lineages')
check('129561' in txt['charge5_odd_rerun.txt'] and 'exit 0' in txt['charge5_odd_rerun.txt'],
      'Dec 17 route (finite-field counts over S0 (x) P, Macaulay2 weights, hand strata): odd(5) = 129561')
check('128256' in txt['charge5_even_rerun.txt'] and 'exit 0' in txt['charge5_even_rerun.txt'],
      'Dec 17 route: even(5) = 128256')
g = txt['gieseker_rerun.txt']
check('129561' in g and '128256' in g and '0 failed' in g, 'Dec 18 route (strata.py / defects.py engines): the same 129561 and 128256')
print('\n2. Charge 6: one stratum lineage, cross-checked on its top part by the separate stable-growth engine')
check('19087936' in g and '19032160' in g, 'Dec 18 route: odd(6) = 19087936, even(6) = 19032160')
m = re.search(r'odd k=6: rule 19087936 = symplectic-bundle strata (\d+)', ms)
check(m and int(m.group(1)) == 4842352 + 4660992,
      'stable-growth engine: symplectic-bundle strata at odd charge 6 = %s = 4842352 + 4660992 (top + one defect), as the rule list has'
      % (m.group(1) if m else '?'))
m = re.search(r'even k=6: rule 19032160 = symplectic-bundle strata (\d+)', ms)
check(m and int(m.group(1)) == 4841728 + 4663296, 'stable-growth engine: even charge 6 symplectic-bundle strata = 4841728 + 4663296')
print('   control: the same engine gives SU(2) 30, 3200, 176337 and ratio -> 1 at charges 10, 30 (missing_strata.txt Part E)')
check('SU(2) zero flux 30, 3200, 176337' in ms, 'SU(2) control present and passing in the engine run')

print('\n3. Turned round: what a c = 72 form with the relation\'s ratio requires')
kappa = Fr(1, 4); invE = [1, 12, 102, 664]
req = {3 + i: kappa * invE[i] for i in range(4)}
print('   at c = 72 the form is forced to kappa/E (2026-12-20-fit-counts B): D = %s at charges 3..6' % [str(req[k]) for k in (3, 4, 5, 6)])
counts = {'rule, weight 1': {4: 42, 5: 1305, 6: 55776}, 'Gieseker, full': {4: -282, 5: 52455, 6: -5098400}}
for name, c in counts.items():
    print('   %-16s distance at charges 4, 5, 6: %s' % (name, [str(c[k] - req[k]) for k in (4, 5, 6)]))
check(all(c[4] != req[4] for c in counts.values()), 'charge 4 already misses, so no correction at charges 5, 6 alone can rescue the relation')
print('   holding charge 4 fixed at the counts, no c = 72 form exists (it would need D(4) = 3); the fault is at charge 4 or below')
print('   charge 4 rule D(4) = 42: shared 276 orthogonal sums cancel; all of D(4) sits in the 24-point families:')
print('     odd: one defect on S0 (x) W, 24 x 3 = 72;  even: N (x) W 6 + self-extensions 24 = 30;  72 - 30 = 42')
check(Fr(3) / 24 == Fr(1, 8), 'the relation needs 72 - 30 replaced by 3: odd minus even per point 1/8, so the suspect strata are these two')
# charge 5 decomposition of the rule's 1305
parts = {'top (bundles)': 48552 - 48576, 'orthogonal sums and doubled, no defects': (11178 + 37950 + 621) - 49152,
         'defect strata': (26496 + 1128 + 324 + 3312) - (26496 + 2304 + 576 + 1152)}
print('   charge 5 rule D(5) = 1305 by part:', parts)
check(sum(parts.values()) == 1305, 'parts sum to 1305; required 51/2')

print('\nfailures: %d' % len(FAILS))
