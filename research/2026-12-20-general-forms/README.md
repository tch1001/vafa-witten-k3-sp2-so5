# The general c = 72 space of modular forms fits no reading (Dec 20, 2026)

## Result

**No form in the space fits any reading.** Every weight -12 form on Gamma_0(2) holomorphic on the upper
half plane is (Laurent polynomial in u)/E, with E = eta(tau)^12 eta(2tau)^12 and u the level-2
Hauptmodul. With c = 72 (shift 9/2) the pole bounds allow u^j/E for j = -3 to 3: 7 dimensions.

- **Odd minus even, at c = 72 with the duality's F-symmetry.** The counts vanish below charge 3, which
  kills j < 0, and the symmetry (u -> 2^-12/u) then kills j > 0. One coefficient is left, kappa, fixed at
  charge 3; the form predicts D(4) = 3. Tested against every counted charge: rule 42 (and 1,305, 55,776,
  784,612.5 at 5 to 7), rule with weight 2 at rank-one defects 90, full Gieseker -282, slope 18. All fail
  at charge 4. Free 1, tested 1 to 4 per reading.
- **Without the F-symmetry** (two functions; this breaks c = 72 on the SO5 side): 4 coefficients
  (j = 0 to 3). Only the rule has a fifth counted charge: fitted to charges 3 to 6 it predicts
  D(7) = 12,689,949/4 against the count 1,569,225/2. Fails. The other readings have too few charges
  to test.
- **Zero flux** (the Dec 16 exact linear problem at c = 72: X_0, X_1, X_2 free, X_3 predicted from them
  and kappa): rule 119/4 against its count 2,400; Gieseker 479/4 against 0; slope -3049/4 against
  5,561. All fail.

Calibration: SU(2), H = Z_0 - Z_e on Gamma_0(2) with u^j/eta(2tau)^24 at the SU(2) shift 2: the space
is one-dimensional, and fitted at charge 0 (1/4) it predicts 0, 6, 0, 81 at charges 1 to 4, all known.

So no form in the c = 72 space fits any reading, and the charge 3 value such a form would give is 119/4
only for the rule's own lower inputs, which the same form contradicts at charge 4. Gamma_0(4) was not
done.

## What was done how

- By script (`out/general_forms.txt`, 0 failures): the basis, the fits and predictions, the SU(2)
  calibration, the zero-flux predictions.
- By hand: that every weight -12 form on Gamma_0(2) holomorphic on H is a Laurent polynomial in u over E;
  the pole bounds from c = 72; that the SU(2) space at shift 2 is one-dimensional (valence formula,
  shift-derivation.md).
- Assumed: the recorded counts, including the rule's charge 7 (784,612.5).
