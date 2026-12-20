#!/usr/bin/env python3
"""The reading that gave D(4) = -6 (Gieseker test on the X (x) W families only, orthogonal sums kept as in
the rule), carried to charges 5 and 6, against the SO(6)-shaped prediction 81, -800.  (Dec 20, 2026)

Inputs: 2026-12-18-gieseker-charge4/out/gieseker.txt (rule strata; per-configuration weights of X (x) W:
rule A and Gieseker A_G).  Each X (x) W stratum is (number of configurations) x A(config); the reading
replaces A by A_G and keeps every other stratum.  Standard library only.  Run: python3 -I gieseker_strata.py
"""
from fractions import Fraction as Fr
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)

A  = {(): Fr(1, 4), (1,): Fr(3), (1, 1): Fr(12), (2,): Fr(27, 2), (1, 1, 1): Fr(64), (2, 1): Fr(62), (3,): Fr(50)}
AG = {(): Fr(1, 4), (1,): Fr(1), (1, 1): Fr(8), (2,): Fr(17, 2), (1, 1, 1): Fr(32), (2, 1): Fr(34), (3,): Fr(30)}
RULE = {('odd', 4): 348, ('odd', 5): 129561, ('odd', 6): 19087936,
        ('even', 4): 306, ('even', 5): 128256, ('even', 6): 19032160}
# X (x) W strata of the rule list (gieseker.txt, part 2a): (sector, charge, configuration, rule count)
XW = [('odd', 4, (1,), 72),
      ('odd', 5, (), 69), ('odd', 5, (2,), 324), ('odd', 5, (1, 1), 3312),
      ('odd', 6, (1,), 19872), ('odd', 6, (3,), 1200), ('odd', 6, (2, 1), 34224), ('odd', 6, (1, 1, 1), 129536),
      ('even', 4, (), 6),
      ('even', 5, (1,), 1728),
      ('even', 6, (), 512), ('even', 6, (2,), 7776), ('even', 6, (1, 1), 79488)]
H = dict(RULE)
for sec, k, cfg, cnt in XW:
    pieces = Fr(cnt) / A[cfg]
    check(pieces.denominator == 1, '%s %d %s: %s configurations x %s' % (sec, k, cfg, pieces, A[cfg]))
    H[(sec, k)] += pieces * (AG[cfg] - A[cfg])
D = {k: H[('odd', k)] - H[('even', k)] for k in (4, 5, 6)}
print('   reading: odd', [str(H[('odd', k)]) for k in (4, 5, 6)], ' even', [str(H[('even', k)]) for k in (4, 5, 6)])
print('   D(4..6) =', [str(D[k]) for k in (4, 5, 6)])
check(D[4] == -6, 'charge 4 reproduces the reading\'s -6 (model-reconciliation)')
check(D[5] != 81, 'charge 5: D = %s against the SO(6)-shaped prediction 81' % D[5])
check(D[6] != -800, 'charge 6: D = %s against the prediction -800' % D[6])

# control: the SO(6) form itself (prod (1-(-q)^n)^-24 x 1/4)
c = [Fr(1)] + [Fr(0)] * 4
for m in range(1, 5):
    for _ in range(24):
        for i in range(m, 5): c[i] += (-1) ** m * c[i - m]
check([Fr(1, 4) * x for x in c[:4]] == [Fr(1, 4), -6, 81, -800], 'control: the SO(6) form gives 1/4, -6, 81, -800')
print('\nfailures: %d' % len(FAILS))
