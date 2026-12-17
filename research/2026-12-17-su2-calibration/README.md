# SU(2) calibration of the counting rule (17 Dec 2026)

Note: `su2-calibration.md`. The repo's rule gives 176,337 for SU(2) at charge 4 on K3 and 30 at charge 2, the known values. The even SO(5) count at charge 5 passes a machine check and does not move.

- `scripts/su2_calibration.py`: the calibration, 42 checks. Run `python3 -I su2_calibration.py` (needs gcc; reads the `.out.txt` files of the Macaulay2 scripts).
- `scripts/chart_count.c`: finite-field counts of the diagonal chart.
- `scripts/normal_form.m2`, `scripts/weights.m2`, `scripts/weights_charge4.m2`: weights (Macaulay2 1.22; `conelib.m2`, `eulib.m2` are copies from the odd count).
- `scripts/even_check.py`: machine check of the even count, 26 checks. Reads `../2026-12-17-charge5-even/scripts/`.
- `scripts/*.out.txt`: recorded outputs.
