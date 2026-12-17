# Charge 5, odd flux class (17 Dec 2026)

- `charge5-odd-count.md`: scripted count of the odd SO5 flux class at charge 5 with the corrected odd rule. 132,162 with the repo's weights, 129,561 at weight 1; charge 4 reproduced (396, 348, 324). Shift 6 of the bridge does not fit under any reading.
- `scripts/charge5_odd.py`: the count and the bridge comparison (`python3 -I scripts/charge5_odd.py`; needs gcc). Output in `scripts/charge5_odd.out.txt`.
- `scripts/quot_count.c`: finite-field point counts of the defect strata.
- `scripts/model.m2`, `cone_full.m2`, `tangent_cones.m2`, `eu_checks.m2`, `eulib.m2`, `conelib.m2`: Macaulay2 checks of the local model and of the weights, with their outputs (`*.out.txt`). `eu_slices.m2` is the direct computation of the weight at the deepest point; it did not finish in the time available and the hand value 4 is used.
