# The two charge-4 families are right as recorded (Dec 20, 2026)

## Result

**The odd one-defect family on S0 (x) W (72) and the even N (x) W family with its self-extensions (30)
are right as recorded.** Recomputed as virtual counts, each piece is (stack factor) x (Behrend weight),
with every sign and Behrend weight up to |nu| = 2 allowed, with and without the det(O(2)) orientation
twist. That gives 77 possible per-point differences, all multiples of 1/4, so none is the 1/8 the
relation needs.

Calibration: on the SU(2) charge-2 points, one Behrend sign for the whole chart (nu = 1 on the fibre,
as `doubled-rank2-weight.md` derived) reproduces the known 30 only with nu = +1. SO(6)'s doubled object
with nu = +1 gives its required D(4) = -6. Under that calibrated convention the SP2 families give 3 and
5/4 per point, i.e. 72 and 30.

## What was done how

- By script (`out/virtual_families.txt`, 0 failures): the enumeration of signs, Behrend weights and
  twists; the SU(2) and SO(6) calibrations.
- By hand: the list of pieces of each family and their stack factors (from the Dec 18 and Dec 20
  notes).
- Assumed: that the Behrend weight is constant on each piece (it is an integer-valued constructible
  function; the enumeration allows each piece its own value).
