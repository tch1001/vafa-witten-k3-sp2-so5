# The SO(6)-shaped fit fails at charge 5 (Dec 20, 2026)

## Result

**The SO(6) form does not survive.** The reading that gave D(4) = -6 (Gieseker's test on the
X (x) W families only, orthogonal sums kept as in the rule) gives D = -6, 1,233, -8,800 at charges
4, 5, 6. The SO(6)-shaped quotient predicted 81 and -800. So the one natural fit from
`2026-12-20-fit-counts` is out, and nothing is implied for charge 3 or for c = 72 by it.

How the reading is built: each X (x) W stratum of the rule list is (number of configurations) x
(per-configuration weight); the rule's weights 1/4, 3, 12, 27/2, 64, 62, 50 are replaced by
Gieseker's 1/4, 1, 8, 17/2, 32, 34, 30 (both from `2026-12-18-gieseker-charge4`), and every other
stratum is kept. Odd 300, 128,337, 18,993,984; even 306, 127,104, 19,002,784.

Note: this reading is a hybrid. The full Gieseker count also drops the odd orthogonal sums
(Gieseker-unstable, charge 4 gives -282), and that too fails the relation (52,455 and -5,098,400).

## Checks

- Every X (x) W stratum divides into a whole number of configurations at the rule's weight (script).
- Charge 4 reproduces the reading's -6.
- Control: the SO(6) form itself gives 1/4, -6, 81, -800 (as in `2026-12-20-so6`, where the SU(4)
  calibration 1/16, 0, 0, 0, 63/2 passes); SU(2)/SO(3) calibrations as in the earlier Dec 20 runs.

## What was done how

- By script (`out/gieseker_strata.txt`, 0 failures): the reweighting at charges 4 to 6, the control.
- By hand: which strata are X (x) W families; that the L(i,1) bundles and self-extensions are
  unchanged by the Gieseker test (as the Dec 18 Gieseker note assumed).
- Assumed: the Dec 18 strata counts and per-configuration weights.
