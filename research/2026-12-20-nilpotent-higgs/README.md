# Nilpotent Higgs fields add nothing to the SP2 charge-4 families (Dec 20, 2026)

## Result

**The fixed loci with a nonzero nilpotent Higgs field add 0 at charge 4, so they can't supply the
1/8 per point.** On K3 the Higgs field of a polystable object lies in the Lie algebra of its stabiliser.
In SU(2) that is sl2, whose nilpotent cone has q^2 points; its nonzero part gives the 1/2 in the closed
point -1/4 + 1/2 of I (x) C^2, which is what makes 30 at charge 2 and 81 = 176,337 - 176,256 at charge 4
(without it: 18 and -81, both wrong). In SP2 at charge 4 every stabiliser is finite (the odd one-defect
family on S0 (x) W, the orthogonal sums) or O(2) (N (x) W, the rigid S0 (x) W), and so(2), split or not,
has 0 as its only nilpotent element (brute force over F_3, F_5, F_7). So 72 and 30 stand, D(4) = 42,
and kappa stays 1/4, so charge 3 is unchanged (119/4 with the rule's inputs, still not decided).

## What was done how

- By script (`out/nilpotent_higgs.txt`, 0 failures): nilpotent counts for sl2 and both forms of so(2);
  the SU(2) calibration at charges 2 and 4.
- By hand: the stabiliser of each charge-4 piece (torus-fixed points of the defect P^3 lie on the two
  excluded lines, so the defect family has finite stabilisers); that on K3 the Higgs field of a
  polystable object lies in Lie of its stabiliser.
- Assumed: the SU(2) chart splitting -1/4 (phi = 0) + 1/2 (phi nilpotent) from 2026-12-17-su2-calibration.
