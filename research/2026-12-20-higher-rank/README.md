# The bridge method passes SU(2) to SU(5); SP2 is the one case that asks the points for half a weight (Dec 20, 2026)

## Result

**The method passes every higher-rank SU(N) check available.** The Joyce-Song weight of the charge-0
object O^N (stabiliser SL_N), computed from finite-field classes over every flag type, gives 1/4,
1/9, 1/16, 1/25 for N = 2 to 5: Vafa-Witten's 1/N^2. For N = 2, 3 the class is exact
(1/(2(q+1)), 1/(3(q^2+q+1))). In Vafa-Witten's SU(N) series the first correction is 24 x 1/N^2: the
objects at the 24 points (I_p (x) C^N) have the same stabiliser SL_N as O^N, so they weigh the same,
and the relation's ratio is 24. With nonzero 't Hooft flux (PSU(N)) every object is stable, the
weights are 1 and the counts are Hilbert-scheme Euler numbers, as in SO(3). So no step of the
pipeline breaks in higher rank SU(N).

**What is special about SP2.** In every SU(N) case the leading object and the point objects share a
stabiliser, so the first correction is 24 x (leading weight). In SP2 the relation D = kappa/E asks
for D(4) = 3 = 24 x kappa/2: each point should weigh half of kappa, which needs a stabiliser twice as
large as kappa's O(2), namely O(2) x O(1). That is the point instanton taken as a separate summand,
the object that gives 6 instead of 0 for SU(2) at charge 1 (`model-reconciliation.md`). SP2 is also
the only case on the list whose nonzero-flux sectors contain polystable objects with continuous
stabilisers (O(2)); in SU(N) and SO(3) nonzero flux makes everything stable.

PSU(3) flux sectors and SU(4) quotients were not run through the S-law numerically; the repo has the
SU(4) zero-flux series only (1/16, 0, 0, 0, 63/2 in `model-reconciliation`).

## What was done how

- By script (`out/higher_rank.txt`, 0 failures): epsilon(O^N) for N = 2 to 5 from finite-field
  classes, exact classes for N = 2, 3; the ratio 24 in SU(N); the 1/8 SP2 would need.
- By hand: the Joyce-Song sum over ordered compositions with coefficient (-1)^(k-1)/k and nilpotent
  Higgs fields in each Levi; that I_p (x) C^N has stabiliser SL_N; that nonzero PSU(N) flux makes the
  Mukai vector primitive.
- Assumed: Vafa-Witten's SU(N) formula on K3 (1/N^2 G(N tau) + (1/N) sum_j G((tau+j)/N)).
