#!/usr/bin/env python3
"""What the bridge (plain kernel, c = +2^-11, weight -12) says about charge 7 at the first shifts
that the counts up to charge 6 cannot test.  Independent of bridge_d6.py in the charge 6 folder.
Exact arithmetic; uses columns() from bridge_variants.py.
"""
from fractions import Fraction as Fr
import qs
from bridge_variants import columns

T = qs.DIFF            # odd minus even, charges 0..6
for s2 in (15, 16, 17):
    s = Fr(s2, 2)
    cols = columns(s, 1)
    m = len(cols)
    if m > len(T):
        print("shift %-4s free numbers %d: charge 7 is not fixed either" % (s, m))
        continue
    c = qs.solve([[cols[i][n] for i in range(m)] for n in range(m)], T[:m])
    pred = [sum(c[i] * cols[i][n] for i in range(m)) for n in range(9)]
    back = all(pred[n] == T[n] for n in range(len(T)))
    print("shift %-4s free numbers %d, all used by charges 0..6 (reproduced: %s)" % (s, m, back))
    print("      odd minus even wanted at charge 7: %s = %.2f ; at charge 8: %s" % (pred[7], float(pred[7]), pred[8]))
