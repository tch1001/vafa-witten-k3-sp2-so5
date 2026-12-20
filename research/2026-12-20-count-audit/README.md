# Audit of the counts at charges 5 and 6, and where a c = 72 form would need them (Dec 20, 2026)

## Result

**The counts hold up, and errors at charges 5 and 6 couldn't rescue the relation anyway: the fault
is at charge 4 or below.**

1. **Charge 5, two code lineages agree.** The Dec 17 route (finite-field counts over S0 (x) P,
   Macaulay2 weights, hand strata; `charge5_odd.py`, `charge5_even.py`) and the Dec 18 route
   (`strata.py` / `defects.py` engines, rerun through `gieseker.py`) both give odd 129,561 and even
   128,256. All three reruns pass with 0 failures.
2. **Charge 6, one stratum lineage, its top part cross-checked.** The Dec 18 route gives 19,087,936
   and 19,032,160. The separate stable-growth engine (used in the missing-strata run) gives the
   symplectic-bundle strata 9,503,344 (odd) and 9,505,024 (even), exactly the rule list's top stratum
   plus one-defect stratum. That engine reproduces SU(2) (30, 3200, 176337, ratio to e(K3^[2k-3])
   tending to 1 at charges 10 and 30) as the control. The lower strata at charge 6 have no second
   route.
3. **Turned round.** At c = 72 the form is forced to kappa/E (`2026-12-20-fit-counts`, part B), so it
   needs D = 1/4, 3, 51/2, 166 at charges 3 to 6. Holding charge 4 at any count, no c = 72 form
   exists, because it would need D(4) = 3. The rule misses by 39, 2559/2 and 55,610 at charges 4, 5, 6;
   full Gieseker by -285, 104,859/2 and -5,098,566.
4. **The suspect strata.** At charge 4 the 276 shared orthogonal sums cancel, and all of the rule's
   D(4) = 42 sits in two 24-point families: the odd one-defect family on S0 (x) W (24 x 3 = 72) and the
   even N (x) W family with its self-extensions (6 + 24 = 30). The relation needs their difference to
   be 3, i.e. 1/8 per point, which no integer weighting gives (`2026-12-20-defect-denominators`).
   At charge 5 the rule's 1,305 splits into -24 (bundles), 597 (orthogonal sums and doubled objects
   without defects) and 732 (defect strata), against 51/2 required.

## What was done how

- By script (`out/audit.txt`, 0 failures; reruns in `out/*_rerun.txt`): both charge-5 lineages, the
  charge-6 totals and the engine cross-check, the required values, the distances, the decomposition.
- By hand: which strata the two engines share; that the fault can't be at charge 5 or 6 alone.
- Assumed: the stable-growth engine's stratum Euler numbers (it passes SU(2)).
