# The bridge's S-duality law for the SO5 flux sectors holds, and it keeps the ratio 12 (Dec 20, 2026)

## Result

**The law the bridge assumes (A1) is forced, and fixing it doesn't help.** A1 says
f_u(F tau) = 2^-11 sum_v (-1)^(u.v) f_v(tau) over H^2(K3, Z/2), with the flux sectors 0, even and
odd. Built exactly from K3's mod-2 form (11 hyperbolic planes), its sector matrix is
(1, n_e, n_o), (1, 2^10 - 1, -2^10), (1, -(2^10 + 1), 2^10), as the shift note has it. It squares
to 2^22 (F is an involution, as it must be), and D = f_odd - f_even is an F-eigenfunction. With T
acting by one common phase (every SO5 sector has integer charge on K3), D x E is invariant under
the whole group with one cusp, so it is constant at shift 9/2 and D(4) = 12 kappa. The ratio 12
stands.

**Calibration.** The same kernel with the known SU(2)/SO(3) functions satisfies the S law in all
three sectors to 6.5e-15. Adding a discrete-theta phase (-1)^(v^2/2) on either side breaks the
known SU(2) law (errors 1.2 to 2.0).

**The alternatives.** Of the kernels with such a phase, two are impossible for SO5 too: F would no
longer square to 1. The third, the phase on both sides, is an involution; it is A1 with the odd
sector's sign flipped. Then the relation reads Z_odd + Z_even = kappa/E, so odd plus even at
charge 4 should be 3. That fails the same way: odd plus even is 552 plus quarter weights at 24
points, a multiple of 6 (the rule gives 654).

## Where this leaves the clash

Every link now checked on Dec 20 holds as assumed, yet the counts and the relation disagree:

| link | status |
|---|---|
| object list | complete (missing-strata) |
| point-defect weights | any choice gives a multiple of 6 (defect-denominators) |
| normalisation of kappa | can't change the ratio (kappa-normalisation) |
| O(2) weight | 1/4, calibrated on SU(2) (o2-weight) |
| S-duality law A1 | forced and an involution, calibrated on SU(2) (this note) |
| central charge | only 72 (Dec 18) |

So, on these counts, D = kappa/E fails for SP2 on K3 at charge 4 by denominators alone (the
counts give multiples of 6, the relation needs 3). The remaining logical options are: the
physical SP2 Vafa-Witten partition function is not a count of self-dual sheaves (or of Bu's
complexes) at all on K3, so the counts and the duality describe different things; or the
"shared family" identification of the SP2 and SO5 sides (one set of functions Z_v for both B2 and
C2) needs a correction that is not a sector phase. Charge 3 (119/4 against 2400) is not decided:
119/4 rests on the relation, 2400 on the counts, and they are now shown incompatible at charge 4.

## What was done how

- By script (`out/flux_law.txt`, 0 failures): the sector matrix from the F_2 quadratic form, the
  involution check for each kernel, the eigenfunction test, the SU(2) numeric checks.
- By hand: that K3's mod-2 form has Arf invariant 0 (even unimodular lattice of signature
  (3, 19)); that T acts by one phase on every SO5 sector (A2 of the shift note); that an
  eigenfunction with no poles at shift 9/2 makes D x E constant.
- Assumed: the shared-family form of A1 (one function per sector for both sides).
