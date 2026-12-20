# No normalisation of kappa fixes the duality relation (Dec 20, 2026)

Lead taken: (a), deriving kappa from the normalisation (centre and flux-sum factors), because it
can be settled exactly, and if it fails it says precisely what (b), a correction, would have to be.

## Result

**No normalisation can fix it.** The relation D = kappa/E is homogeneous: D(4) = 12 kappa. Any
centre factor (rigidifying the mu2 centre of Sp(4), since SO5 sees PSp4), flux-sum factor
(2^-11), overall power of 2 or sign multiplies every object of a flux class alike, so it scales
kappa and D(4) together. What is tested is the ratio D(4)/kappa. The counts put it in 24Z
(D(4) a multiple of 6, kappa = 1/4); the eta quotient needs 12. So the value of kappa never
mattered; the clash is in the ratio.

**Calibration.** In SU(2)/SO(3) the same ratio is 24 in the relation (1, 24, 324, ... for the
class difference; 1/4 then 6 on the zero-flux side, the known 30 = 24 + 6) and 24Z in the counts
(24 points, integer weights, kappa = 1). The ratio fits there, which is why SU(2) works.

**What a correction would have to be.** It must be non-uniform: the rigid object S0 (x) W must
weigh twice as much, relative to the charge-4 points, as the counts give. Concretely, kappa = 1/2
with the points' quarter weights kept, which is [BO(2)] doubled: the O(2) stabiliser of S0 (x) W
counted as its component group mu2 = O(2)/SO(2), as if its U(1) part did not count. Then the
relation predicts D = 1/2, 6, 51, 332 at charges 3 to 6; 6 is in the charge-4 lattice and 51 in
the charge-5 lattice (3Z), so nothing forbids it at the level of denominators.

## Charges 3, 4, 5 under kappa = 1/2

- Charge 3 (zero flux): 1143/4 with the rule's X_0..X_2, 1503/4 with X_1 = X_2 = 0. Not 119/4,
  not 2400.
- Charge 4: odd minus even = 6. None of the counts gives 6 (they give 42, 90, 18, -6, -282, 0,
  12, -12, 30, -30, -18), so the charge-4 weights would still have to change.
- Charge 5: odd minus even = 51. The rule gives 1,305 (weight 1) or 2,754.

So kappa = 1/2 is the only kind of correction the lattices allow, but it needs a reason (why
the U(1) inside O(2) should drop out for the rigid object and not for the points) and it still
leaves the charge-4 and charge-5 counts to change. That is lead (b), and it is not derived here.

## What was done how

- By script (`out/kappa_norm.txt`, 0 failures): the SU(2) ratio check, the 1/E coefficients, the
  invariance of the ratio under each uniform factor, the charge-5 lattice, the predictions.
- By hand: that centre and flux-sum factors act uniformly on a flux class (A1 of the shift note is
  per flux vector u, and every object of a class contains the centre in its stabiliser).
- Assumed: kappa = 1/4 and the charge-4 lattice 6Z (2026-12-20-defect-denominators); the
  charge-5 strata list (2026-12-17-charge5-odd/even); the rule's X_0..X_2.
