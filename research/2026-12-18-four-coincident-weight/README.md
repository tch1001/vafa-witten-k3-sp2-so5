# 2026-12-18: four defects at one point

Answer (partial): the 24 points of excess 3 are Gr(2,5) cones, weight 2; the other 41 singular points are not weighed, so the count is 88 + 8 w(K4a) + 16 w(K4b) + 8 w(K6a) + 8 w(K6b) + w(K8). K4a looks like E x C^6 (weight 3 if so); K6a and K6b have the numbers of two Gr(2,5) cones but are not their product. The fit M(q)^4 = prod (1-q^m)^(-4m) to 1, 4, 18, 64 predicts 215, not yet tested. Totals up to charge 8 unchanged.

- `four-coincident-weight.md`: the note.
- `scripts/model.m2`, `scripts/monadlib.py`, `scripts/fixed_points.py`, `scripts/slicegen.py`: the monad model (from the three-coincident-weight note, with k = 4 added).
- `scripts/census4.py`: the 105 fixed points and their kinds.
- `scripts/slice4.py`, `scripts/slice4md.py`, `scripts/slicenc.py`: write the slices (`slices4.m2`, `slices4md.m2`, `slicesnc.m2`).
- `scripts/glib.m2`: linear elimination without Groebner bases.
- `scripts/stage1.m2`, `scripts/betest.m2`: germs, Betti numbers, Buchsbaum-Eisenbud test.
- `scripts/localgerm.m2`, `scripts/tcbe.m2`, `scripts/tc2.m2`: germs with no contracting slice, tangent cones, BE on the tangent cone.
- `scripts/tcE.m2`: K4a against E. `scripts/split6c.m2`: the K6 splitting search.
- `scripts/count4.py`: M(q)^4 and the bookkeeping.
- `scripts/run_all.sh`: runs the scripts in order into `output/`.

Macaulay2 1.22 over ZZ/32003; Python 3 with exact fractions. The K8 resolution and the K4b tangent cone did not finish on a 15 GB machine.
