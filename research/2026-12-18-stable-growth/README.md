# Growth of the stable symplectic bundles (18 Dec 2026)

Note: `stable-growth.md`. Slope-stable symplectic bundles at charges 8 to 10, by script: 4,211,861,856, 63,887,282,328, 722,655,177,456 in the odd SO(5) flux class and 4,211,793,312, 63,887,716,736, 722,653,028,928 in the even class; the same code reproduces charges 4 to 7. They grow like (7/32) pi^24 k^23 / 23!, with no exponential growth. So the growth bound stays at shift 8, and at shift 8 or above the bridge wants far more than the rule's stable families give: no shift fits the rule unless the strictly semistable families take over at large charge. The counts point at the rule's four kinds of point defect as the clashing input, and at shift 9/2 with the defect factor (eta(tau) eta(2 tau))^-36 as the reading to test next (conjecture).

Standard library Python only. Run each script from `scripts/` with `python3 -I <name>`. Recorded outputs are in `output/`.

- `scripts/engine.py`: the stratum engine. All point strata are summed at once, with 24 point vertices sharing one variable.
- `scripts/stable_bundles.py`: run as `python3 -I stable_bundles.py 24`, about a minute. Engine against the charge 7 code at charges 4 to 7, closed forms for the Lefschetz sums, the closed formula for the self-dual bundles against the engine up to charge 24, the orthogonal bundles, the table of symplectic bundles, the regression and the sensitivity check. 19 checks. Writes `output/stable_bundles.json`.
- `scripts/growth.py`: run after `stable_bundles.py`, a few seconds. Growth law and constants, the stable rows of the charge 4 to 7 tables, the growth bound, the scan over weights and shifts, the shift 9/2 identities, and the whole bridge at shift 9/2 against the bundle counts. 36 checks. Reads `../../2026-12-18-charge7/output/charge7_total.out.txt`.
- `scripts/kac.py`, `scripts/strata.py`: unchanged from `research/2026-12-18-charge7/scripts/`, used for the regression.

The Lefschetz model is a conjecture, as in the earlier notes. Charges 8 and up use one further modelling step, described in section 1 of the note.
