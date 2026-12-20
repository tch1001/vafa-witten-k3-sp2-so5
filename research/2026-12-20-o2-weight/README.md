# The O(2) weight is 1/4, and the duality relation fails for SP2 on K3 on these counts (Dec 20, 2026)

## Result

**Derived weight: an O(2) point weighs 1/4, and the U(1) inside O(2) counts.** Computed from
finite-field classes in the Joyce-Song / Bu convention: [BO(2)] = q/(q^2 - 1) minus half the
isotropic flag 1/(q - 1) is exactly 1/(2(q + 1)) at q = 3, 5, 7, so 1/4 at q -> 1. The alternative,
counting only the component group (weight 1/2, the U(1) dropped), is the convention the last
step's fix needed.

**Calibration on SU(2), where the answer is known, picks the first.** The same convention gives
SL2 (charge 0, O + O) 1/4, the known value; charge 2, 24 x (1/4 + 1) = 30, known; and two
different sheaves I + I' (stabiliser Gm) 0, as the known series needs. Dropping the connected part
gives 1, 48 and 1: all wrong.

**So the relation fails for SP2 on K3 on these counts.** Under the calibrated convention
kappa = 1/4 and the charge-4 lattice is 6Z: D(4)/kappa lies in 24Z, never the 12 the eta quotient
needs. Under the dropped-U(1) convention, applied to every O(2) point alike, kappa = 1/2 but the
even sector's O(2) points double too, the lattice becomes 12Z, and the ratio is again 24Z. Only a
mixed rule (drop the U(1) for the rigid S0 (x) W, keep it for the N (x) W points) gives 12, and
those two points have the same stabiliser and the same flag, so no convention separates them.
Charge 3 is therefore not counted under a new weight; 1143/4 has no derivation behind it.

## Strongest remaining lead

Every piece on the counting side is now checked: the object list (missing strata), the
point-defect weights (denominators), the normalisation of kappa, and the O(2) weight. What is
left is the bridge's assumption A1 (`shift-derivation.md`): that SP2 and SO5 share one family of
functions with Vafa and Witten's Gauss-sum form of S-duality, Z_u(F tau) =
2^-11 (sqrt2 tau)^-12 sum_v (-1)^(u.v) Z_v(tau). D = kappa/E follows from A1 plus c = 72. In
SU(2) A1 is checked against known values; for SP2/SO5 it is assumed. The next test is A1
itself: whether the SO5 flux sectors transform with that matrix (in particular the -1 entries and
the 2^10 +- 1 split), for instance by checking it on a case with a non-simply-laced group where
answers are known, if one exists.

## What was done how

- By script (`out/o2_weight.txt`, 0 failures): the finite-field classes for SL2, Gm and O(2), their
  q -> 1 limits, the SU(2) checks, the ratio under each convention.
- By hand: the flag terms for each group (one Borel for SL2, two flags for I + I', one isotropic
  flag for O(2)); that the rigid S0 (x) W and the closed point of N (x) W have the same stabiliser
  and flag.
- Assumed: the Joyce-Song / Bu form of the weights (calibrated by SU(2) here and in
  `2026-12-17-su2-calibration`); the charge-4 strata (`2026-12-20-defect-denominators`).
