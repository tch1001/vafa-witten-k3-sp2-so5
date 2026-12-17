# 2026-12-17: script check of the even-class count 306 at charge 4

Follow-up to `research/2026-12-16-shift-and-flux/charge4-flux-count.md`, where 306 was derived by hand. No other repo files changed.

- `charge4-even-306-check.md`: the note. Under the repo's rule a_even(4) = 276 + 24 + 6 = 306 holds; each term is rebuilt independently by script and nothing is dropped or double counted. Shift 9/2 needs 1035/8, so it does not fit; shift 5 would need X3 = 9943; 306 and 2400 coexist only for s ≥ 11/2, where the bridge does not predict charge 4.
- `scripts/even306_check.py`: Riemann-Roch bookkeeping, brute-force groupoid counts over finite fields of two local models, Behrend weights, an SL2 calibration against 30, and the assembly (56 checks).
- `scripts/bridge_306.py`: what 306 means at shifts 9/2, 5, 11/2 and 6, using the Dec 16 bridge code read only (8 checks).
- `scripts/odd5838_check.py`: the odd-class count −5838 as far as a script reaches: the nine stratum numbers (including the reflection-fixed 8, 1, 3, now machine-checked) and the arithmetic. The weights and the fixed-point term are not reached (25 checks).
- `scripts/*.out.txt`: recorded outputs.

Run from anywhere with Python 3.9 or later, standard library only:

```sh
python3 -I research/2026-12-17-check-306/scripts/even306_check.py
python3 -I research/2026-12-17-check-306/scripts/bridge_306.py
python3 -I research/2026-12-17-check-306/scripts/odd5838_check.py
```

Caveats: the local model near the diagonal is the same hand-derived quadratic model the repo uses for κ = 1/4 at charge 3; the 276 depends on counting the residual μ2 of each reducible pair as [Bμ2] = 1 (an orbifold weight 1/2 would give 168 in total, still not 1035/8).
