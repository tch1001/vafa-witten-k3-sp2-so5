# The three-defect reading, tested (18 Dec 2026)

Note: `three-defect-reading.md`. The reading of the stable-growth note, every sector = bundles times the defect factor (eta(tau) eta(2 tau))^-36 with the bridge at shift 9/2, is tested exactly at charges 4 and 5 in both SO(5) flux classes. It fails: the factor counts 3/2, 39/8, 131/16 at a point, so it is not the rule with one kind of defect dropped; at charge 4 the reading gives 147 or 285 (odd) and 138 to 306 (even) where the bridge wants 1059/8 and 1035/8; no weighting by kind of family fits charges 4 and 5 together; and in the zero flux sector it has no count of its own for SP2 at charge 3. The SU(2) calibration (30 and 176,337) is untouched and cannot tell 72 eta factors from 96.

Standard library Python only. Run from `scripts/` with `python3 -I three_defect.py` (a few seconds). Recorded output in `output/three_defect.out.txt`.

- `scripts/three_defect.py`: 40 checks. Parts: A the bridge at shift 9/2 as eta quotients and as linear forms in its four inputs; B what the factor counts at a point; C the same template on SU(2); D charges 4 and 5 recounted; E the zero flux sector; F where the inexactness sits; G requirements on a single defect factor. Reads `../../2026-12-18-charge7/output/charge7_total.out.txt`.

The rows it reads come from the charge 7 note; the stable bundle counts in them rest on the Lefschetz model, a conjecture. The bridge solver is the one of `research/2026-12-18-stable-growth/scripts/growth.py`.
