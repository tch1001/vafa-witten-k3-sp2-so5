# A shift of 8 or more, taken seriously (18 Dec 2026)

Note: `central-charge-156.md` (copy at `collab/notes/central-charge-156.md` in the shared folder).

In short: c = 72 is the only central charge the six-dimensional reading allows for C2; a shift of exactly 8 is excluded by the T-phase (the next allowed, 17/2, needs c >= 168); 8 is twice the SU(4) shift, which is why the rank-4 sheaf counts land there. Wu's 14 values match 72 and none of three readings that give 156. At shift >= 15/2 the bridge predicts nothing below charge 7; the rule fails at charge 7 for 15/2 and 8, and at shift 8 the bridge would need 327,680 times the Euler number of the whole rank-4 moduli space. So none of the rule, Gieseker or slope fits at any shift >= 8, and the shared family remains the assumption that has to give.

Standard library Python only. Run `python3 -I scripts/central_charge_156.py` from anywhere (under a second). It loads `qs.py` and `bridge_variants.py` from `../2026-12-18-bridge-audit/scripts/`, unchanged.

- `scripts/central_charge_156.py`: Parts A-E (central charges, Wu, bridge tables and tests, the zero at (1+i)/2, size against the Euler number). Output `out/central_charge_156.txt`, 0 failures.
- `out/calibrations/`: reruns of `su2_regression.py`, `su2_calibration.py`, `central_charges.py`, `shift_bound.py`, all passing.
