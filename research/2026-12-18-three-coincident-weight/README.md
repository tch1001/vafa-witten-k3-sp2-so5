# 2026-12-18: three defects at one point under the rule's Behrend weight

Answer: 56 + 4ν_E, with ν_E the weight of one new singularity (4 fixed points of kind E) that is not computed here; the guess 56 needs ν_E = 0, weight 1 gives 40. Two coincident defects: 18 again, by a second method. Corrected charge 7 totals: odd 1,603,821,028.5, even 1,603,038,720, odd minus even 782,308.5; charges 4 to 6 unchanged; no shift up to 8 fits.

- `three-coincident-weight.md`: the note.
- `scripts/fixed_points.py` (+ `monadlib.py`): fixed points and their complexes, SU(N) calibration. Run `python3 fixed_points.py 3` and `python3 fixed_points.py 4`.
- `scripts/slicegen.py`: contracting slices, writes `slices_all.m2`.
- `scripts/model.m2`, `scripts/germs.m2`: germs at the two- and three-defect points, Gr(2,5) test. Run `M2 --script germs.m2` inside `scripts/`.
- `scripts/e0.m2`, `scripts/e1.m2`: the E singularity reduced.
- `scripts/corrected_totals.py`: corrected totals and the bridge comparison (reads `../2026-12-18-charge7/output/charge7_total.out.txt`).
- `output/`: what the scripts printed.
