# The duality side: kappa = 1/4 and D = kappa/E can't both hold for any count (Dec 20, 2026)

## Result

The bridge, pinned at shift 9/2 (c = 72), says the flux difference is a single eta quotient:
D = Z_odd - Z_even = kappa / (eta(tau)^12 eta(2 tau)^12), so D = 1/4, 3, 51/2, 166 at charges
3 to 6 with kappa = 1/4. Its charge-4 value 12 kappa is fixed by kappa; it is not a separate
assumption.

1. **kappa = 1/4 and D = kappa/E are incompatible with every count built from these objects.**
   Every reading counts kappa = 1/4 (the rigid S0 (x) W, stabiliser O(2)), and every count of
   D(4) is a multiple of 6 (`2026-12-20-defect-denominators`). So D x E = 1/4 + (D(4) - 3) q + ...
   is never constant, which needs a shift above 9/2, so c above 72, which the central-charge run
   excluded. The relation fits the counting lattice only if kappa is a multiple of 1/2.
2. **Refitting kappa doesn't rescue any reading.** Taking kappa' = D(4)/12 from each reading's own
   charge-4 count, the predicted D(5) misses that reading's own charge-5 count: rule 357 against
   1,305; rule with weight 2 at rank-one defects 765 against 2,754; full Gieseker -2,397 against
   52,455. The local model's D(4) = 0 would need kappa = 0, but it counts kappa = 1/4 itself.
3. **Calibration holds in SU(2)/SO(3).** The analogous relation holds exactly there with the
   counted kappa = 1 (the rigid twisted sheaf): the class difference sum (-1)^n e(K3^[n]) times
   prod (1 - (-q)^m)^24 is exactly 1. Its next coefficient is 24 kappa = 24, inside the counting
   lattice 24Z. So the relation and the counting lattice agree in SU(2) and disagree in SP2, where
   the eta quotient's 12 meets quarter weights at 24 points.

So on the duality side the weak link is the identification behind D = kappa/E: either kappa is
not 1/4 for the physical theory (it would have to be a multiple of 1/2), or the physical SP2
partition function is not any of these sheaf counts, or one of the steps pinning c = 72 is wrong
after all.

## Charge 3 under each reading

X_3 = 1024 kappa + 1025 eps - 872 X_0 + 222 X_1 - 12 X_2 (shift note), eps = 0:

| kappa | D(4) = 12 kappa | X_3, rule X_0..X_2 | X_3, X_1 = X_2 = 0 |
|---|---|---|---|
| 1/4 (counted) | 3 (not reachable) | 119/4 | 479/4 |
| 1/2 | 6 | 1143/4 | 1503/4 |
| -1/2 | -6 | -2953/4 | -2593/4 |
| 1 | 12 | 3191/4 | 3551/4 |
| 3/2 | 18 | 5239/4 | 5599/4 |

2400 at shift 9/2 needs kappa = 10505/4096, so D(4) = 31515/1024, which is not a multiple of 6
either. So 2400 is out at shift 9/2 on both counts, and needs s >= 5 (c >= 84), which the
central-charge run excluded. None of the readings makes 119/4 and the counts agree; the clash at
charge 3 is not settled, but it now sits in the identification of the physical theory with the
counts, not in the counts' weights or the shift.

## What was done how

- By script (`out/duality_side.txt`, 0 failures): the SU(2) identity and lattice check, the 1/E
  coefficients, the non-constancy of D x E for every multiple of 6, the refit table, the X_3
  table, the kappa needed for 2400.
- By hand: that every reading counts kappa = 1/4 (from the rule, Gieseker and local-model notes);
  that a non-constant D x E forces s > 9/2 (valence formula, shift-derivation.md).
- Assumed: the shift note's X_3 formula and its rule inputs X_0..X_2; the charge-5 and charge-6
  counts as recorded in the repo; c = 72 from the central-charge run.
