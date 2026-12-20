# Is the counting rule missing most of the rank-4 moduli space? No. (Dec 20, 2026)

Write-up of the run stopped on Dec 18 (commit d02c447, `research/2026-12-18-missing-strata/`,
script and output only). Its script is not changed; this folder holds the note, a rerun of
the script and the calibration reruns that were not done then.

## Result

The ratio "rule total / Euler number of the whole rank-4 moduli space" falls with charge
(odd class 14.5, 0.735, 0.133, 0.038 at charges 4-7). This looked like the rule leaving out
most of the space. It doesn't.

1. Stratum by stratum, every stratum of the whole space has an entry in the rule at charges 4
   and 5, in both flux classes. Nothing is missing to add.
2. The gap is non-self-dual sheaves. At charge 5 the whole space minus the rule is 46,695 (odd)
   and 48,000 (even); the non-split extensions of two different rank-2 pieces alone account for
   49,128 and 49,152. Such an extension E has E^dual equal to the other extension, so it is not
   an SP2 object and the rule is right to leave it out. The remaining few thousand differ by
   weights on the defect strata (621 against 552, 4,764 against 2,400, 4,032 against 2,880),
   not by missing families.
3. The falling ratio is a power law, not a sign of a missing piece: self-dual bundle counts grow
   like k^23 and all stable rank-4 bundles like k^35 (weights 24 = 12(h(Sp2)-1) and
   36 = 12(h(SU4)-1)); the share of strata built on self-dual bundles has local exponent near -6.
   A proper sub-locus with nothing missing (the duality's fixed locus, by the Lefschetz formula)
   shows the same kind of fall.
4. Against the duality's fixed locus L(4k-15) the rule is above 1 at every charge
   (14.5, 2.64, 3.55, 7.40), so the rule overcounts there; it does not undercount.
5. At charge 4 the rule and the whole space have the same strata with different weights:
   odd 348 = 276 x 1 + 72 (3 per point) against 0 + 24; even 306 = 276 x 1 + 30 (5/4 each)
   against 0 + 24. Odd minus even: rule 42, whole space 0, duality wants 3.

So the open suspect is the weights the rule puts on the point-defect strata, not the list of
strata.

## Checks (Dec 20 reruns, all in `out/`)

- `missing_strata_rerun.txt`: the Dec 18 script rerun; output identical to
  `2026-12-18-missing-strata/out/missing_strata.txt` byte for byte, 0 failures.
- `calibrations/su2_calibration.txt`: SU(2) on K3, 1/4, 0, 30, 3200, 176337; 42 checks, 0 failed.
- `calibrations/su2_regression.txt`: SU2/SO3 duality and Tanaka-Thomas values; 0 failures.
- `calibrations/so3_calibration.txt`: SO(3) odd flux, 276 + 48 = 324; exit 0.
- The Dec 18 run's own `calibrations/su2_regression.txt` held only "exit 1" (the run was stopped
  while starting it); the rerun above replaces it.

## What was done how

- By script: every number above (rule totals, e(K3^[n]), L(n), stratum Euler numbers from
  `2026-12-18-stable-growth/scripts/engine.py` used read-only, growth exponents, controls).
- By hand: that a non-split extension of two different rank-2 pieces has the other extension
  as its dual, so is not self-dual; the weight formula 12(h-1) behind the exponents 24 and 36;
  reading the charge 5 rule rows off `charge5-odd-count.md` and `charge5-even-count.md`.
- Assumed: the stable-growth engine's Uhlenbeck stratification and its Euler numbers; that the
  odd and even rank-4 moduli spaces deform to K3^[4k-15]; the rule's own inputs.
