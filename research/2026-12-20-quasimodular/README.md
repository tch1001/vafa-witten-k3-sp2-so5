# Quasi-modular fits: an E2 term rescues nothing that can be tested (Dec 20, 2026)

## Result

**No E2 term rescues any reading wherever a charge is left to test.** A weight -12 quasi-modular
form of depth p on Gamma_0(2) is a sum of E2^i g_i (i up to p), each g_i modular of weight -(12 + 2i)
with the same pole bounds as the modular scan. Fitted to the SP2 odd-minus-even counts (zeros at
charges 0 to 2 included):

| c | depth 1: free | depth 2: free | outcome |
|---|---|---|---|
| 48 | 7 | 10 | rule (8 counted): fails at depth 1 with 1 charge tested; everything else refused |
| 56 | 9 | 13 | all refused |
| 64 | 11 | 16 | all refused |
| 72 | 13 | 19 | all refused |

At c = 72 an E2 term makes the space bigger than any reading's list of counts (5 to 8 charges), so it
can absorb the charge 4 mismatch only by leaving nothing to test. It gives no charge 3 value: the only
testable case fails, and the zero-flux sector (where charge 3 lives) was not refitted.

Calibration: on SU(2) (shift 2, charges 0 to 7) depths 0, 1 and 2 all fit with 6, 5 and 4 charges
tested, and the fitted E2 coefficients are exactly 0. The method does not invent E2 terms.

Not done: an E2 version with the duality's F-symmetry (E2 does not transform as a modular form under
tau -> -1/(2 tau), so that space needs its own setup).

## What was done how

- By script (`out/quasimodular.txt`, 0 failures; it reuses modular-scan's building blocks and reruns
  their checks): E2's series, the SU(2) calibration, every fit.
- By hand: the depth-p structure sum E2^i g_i; using the modular scan's pole bounds for each g_i.
- Assumed: the recorded counts.
