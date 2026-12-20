# The point defects can't give duality's 3 at charge 4 (Dec 20, 2026)

## Result

Duality (the shift note's Z_odd - Z_even = kappa/E, kappa = 1/4) wants odd minus even = 3 at
charge 4. Within the rule's own list of objects, **no choice of weights on the point defects
reaches 3**: every choice gives a multiple of 6.

Why. At charge 4 the two classes share 276 orthogonal sums (S0 _|_ A1 against N _|_ N'), which
are smooth points with the same mu2 x mu2 stabiliser in both, so they cancel. What is left sits
at the 24 points of K3, and each piece there is (24) x (stack factor) x (integer Behrend weight),
with stack factors 1, 2, 1/2 and -1/4 (the last two from O(2)). So odd minus even is
24 x (a multiple of 1/4) = a multiple of 6. Reaching 3 needs 1/8 per point, a stack factor with
denominator 8. That comes from point instantons taken as separate objects (O(2) x O(1)
stabilisers), the step that gave 6 instead of 0 for SU(2) at charge 1
(`collab/notes/model-reconciliation.md`).

This fits every charge-4 value the repo has computed: 42, 90, 18, -6, -282, 0, 12, -12, 30,
-30, -18 are all multiples of 6.

So the point-defect weights are not the fix. With the missing-strata result (nothing is missing,
`2026-12-20-missing-strata/`), the rule's objects and weights are cleared as far as this test
reaches, and the conflict moves back to the duality side: either kappa is not 1/4 for the
physical theory, or D = kappa/E is wrong for SP2 on K3, or the physical theory counts objects
with eighth-weights at points (something like Bu's complexes, but without the step that breaks
SU(2)). Charge 3 (119/4 against 2400) is not decided by this.

## What would break it

If the 276 orthogonal sums got different weights in the two classes, with their 1/4 stack
factor made explicit, the lattice becomes 3Z and 3 is reachable (276/4 = 69 is odd). I see no
reason for that: both are smooth points of the same kind, and the rule, Gieseker and the local
model all count them alike.

## Checks (`out/denominators.txt`, 0 failures)

- [BO(2)] = q/(q^2 - 1) from the orders of the two O(2) forms over F_q, q = 3, 5, 7, 11; the
  closed point of X (x) W weighs 1/2 + 0 - 1/4 = 1/4.
- Calibration on SU(2) on K3, where the answers are known: the same lattice argument puts the
  charge 2 value in 6Z (30 is there; without the stack factor 1/4 the lattice 24Z misses it) and
  the charge 4 value in 81Z (176,337 = 81 x 2177; the stable part alone misses it). SO(3):
  276 + 48 = 324 lies in its lattice.

## What was done how

- By script: the lattice generator (6, or 3 if the sums are split), the divisibility of every
  computed charge-4 value, the O(2) group counts, the SU(2) and SO(3) calibrations.
- By hand: the list of charge-4 strata and their stabilisers (from `charge5_odd.py` mode O,
  `doubled-rank2-weight.md` and the missing-strata run); that the orthogonal sums are smooth in
  both classes and cancel; that a denominator 8 needs an O(2) x O(1)-type stabiliser.
- Assumed: Behrend weights are integers (true for the Behrend function); the strata list at
  charge 4 is complete (checked stratum by stratum in the missing-strata run); D(4) = 12 kappa
  from the shift note.
