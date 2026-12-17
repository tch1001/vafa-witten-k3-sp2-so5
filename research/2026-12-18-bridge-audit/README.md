# Audit of the SP2 to SO5 bridge (18 Dec 2026)

Note: `bridge-audit.md`. The bridge's bookkeeping (flux sums, Gauss sum, normalisation, sign, integer charge) checks out and SU2 / SO3 still passes. No corrected bridge fits the weight 1 counts at charges 4 to 6. New: the rule's own point defects grow too fast for any shift below 8, if no stratum counts negatively. No modular or quasi-modular form of level 1, 2 or 4 in the scanned families fits the counts exactly.

Python 3 standard library, plus numpy for `flux_kernel.py`, `form_scan.py` and `vacuum_scan.py`. Run each script from `scripts/` with `python3 <name>`. Recorded outputs are in `output/`, one file per script.

- `scripts/qs.py`: exact q-series library and the counts.
- `scripts/flux_kernel.py`: flux sums and Gauss sum by brute force over all 2^22 classes.
- `scripts/su2_regression.py`: SU2 / SO3 check, and which combination each sign and kernel fixes.
- `scripts/bridge_variants.py`: the four sign and kernel variants against the counts, shifts 9/2 to 17/2.
- `scripts/next_charge.py`: charge 7 and 8 predictions at shifts 15/2 and 8.
- `scripts/growth_bound.py`: ingredients of the growth bound.
- `scripts/fricke_free_weight.py`: the bridge with the weight left free.
- `scripts/level1_scan.py`: the simply laced transformation, and the level 1 scan.
- `scripts/form_scan.py`, `scripts/form_scan_exact.py`: level 2 and level 4 scans (about 4 minutes), and the exact recheck of the near misses.
- `scripts/vacuum_orbits.py`, `scripts/vacuum_pair_orbits.py`, `scripts/vacuum_scan.py`: sums over vacua of rescaled eta products.
