# Fitting the SP2 counts without the shared-function claim (Dec 20, 2026)

## Result

**No consistent modular form fits the SP2 counts at c = 72. The one natural fit is SO(6)'s form,
at SO(6)'s shift.** This is a fit, not a derivation.

A. Eta quotients of weight -12 at levels 1, 2, 4 (kappa x eta(t)^a eta(2t)^b eta(4t)^c), fitted to
each reading. Controls: SU(2) gives 1/4, 0, 6 from kappa eta(2tau)^-24, and SO(6) gives 1/4, -6, 81,
-800, both as known.

- Rule (weight 1): a = -168, b = 9144, c = -9000; predicts D(6) = -175,840 against the count 55,776.
- Rule (weight 2): a = -360, b = 54,324, c = -53,988 (no D(6) count to test).
- Full Gieseker: a = 1128, b = 424,680; predicts D(6) = 60,434,480 against -5,098,400.
- Gieseker on the rule's strata: D(4) = -6 gives a = 24, the SO(6) value. Its quotient
  kappa eta(t)^24 eta(4t)^24 / eta(2t)^72 predicts D(5) = 81, D(6) = -800. That reading has no count at
  charge 5, so this is untested. The quotient's leading power puts the shift at s = 4, c = 60 (SU(4)'s
  own), not 72.

B. Two distinct functions exchanged by tau -> -1/(2 tau) (SP2 side D_C = P(u)/E, u the level-2
Hauptmodul). Degree 1 misses D(5) for every reading (rule 2859/2 against 1,305; Gieseker -20,469/2
against 52,455). Degree 2 misses D(6) (rule 19,606 against 55,776; Gieseker 3,564,886 against
-5,098,400). Any u-term gives the SO5-side partner a pole: its flux difference would start below
charge 3, or its shift would exceed 9/2, so c > 72. With c = 72 on both sides, two functions reduce to
one and to kappa/E.

So the only shape the counts can take is SO(6)'s, which needs shift 4 (c = 60), against the c = 72
the Dec 18 central-charge run found to be the only value, and against Wu's 72. Charge 3 under that
form isn't fixed by it (the zero-flux side would need the same treatment); no value is claimed.

## What was done how

- By script (`out/fit_counts.txt`, 0 failures): the eta-quotient fits and predictions, the two-function
  fits, both controls, the SO(6)-type shift.
- By hand: that a u-term moves a pole to the partner side, so it lowers the partner's first charge
  or raises its shift.
- Assumed: the readings' counts as recorded; c = 72 from the Dec 18 run.
