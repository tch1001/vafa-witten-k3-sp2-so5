#!/usr/bin/env python3
"""The audit's free-weight Fricke family (fricke_free_weight.py, read-only) run on the Gieseker
odd-minus-even series 1/4, -282, 52455, -5098400 (charges 3..6), and on slope (1/4, 18) for the
record.  Exact fits only count; reports the best relative miss with at least one test."""
import sys, os
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "2026-12-18-bridge-audit", "scripts"))
import fricke_free_weight as f
f.targets = {"gieseker odd-even": [Fr(0)] * 3 + [Fr(1, 4), Fr(-282), Fr(52455), Fr(-5098400)]}
best = []; exact = []
for w2 in range(-96, 97):
    w = Fr(w2, 2)
    for a in (0, 1):
        for b in range(4):
            for d in range(3):
                res = f.test("gieseker odd-even", w, a, b, d)
                if res is None: continue
                r, pred, data = res
                nt = len(data) - (d + 1)
                if nt <= 0: continue
                if all(p == x for p, x in zip(pred[d + 1:], data[d + 1:])):
                    exact.append((float(w), a, b, d, nt))
                err = max(abs(float(p - x)) / abs(float(x)) for p, x in zip(pred[d + 1:], data[d + 1:]))
                best.append((err, float(w), a, b, d, nt))
best.sort()
print("exact fits with at least one test:", exact if exact else "none")
print("best misses (rel. error, weight, psi2, psi4 power, degree, #tests):")
for row in best[:6]: print("  ", row)
