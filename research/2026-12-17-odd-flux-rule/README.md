# 2026-12-17: how point defects in odd SO5 flux should be counted

Research note from today's agents. New files only; nothing else in the repo was changed. No Lean.

- `odd-flux-rule.md`: half-charge point defects in odd SO5 flux are an artifact of compactifying in the five-dimensional representation and should count zero. Counting in the four-dimensional (spinor) representation with twisted symplectic sheaves, as the known SO(3) answer on K3 requires, every defect carries a whole unit of charge. The odd-class number at charge 4 becomes 396 with the repo's weights (324 if only limits of bundles are kept), so odd minus even is 90 (or 18): neither 3 (shift 9/2) nor 16 (shift 5). The even-class number 306 is unchanged.
- `scripts/so3_calibration.py`: the strict vector rule applied to SO(3) with odd flux would put 72 at charge 7/4, where the known answer has nothing.
- `scripts/dictionary_check.py`: finite-field check of the dictionary between whole-charge defects of the rank-4 sheaf and rank-5 sheaves with a totally isotropic plane of normals.
- `scripts/count_assembly.py`: strata, weights and totals at charge 4.
- `scripts/bridge_oddflux.py`: the duality bridge with the new numbers. It reads `../2026-12-16-shift-and-flux/scripts/shift/shift_scan.py`.

Each script is standard library only. Run it as `python3 -I scripts/<name>.py` from this folder; the recorded output is the matching `.out.txt`.

Caveats: the geometry is derived by hand. The weight 2 at the 48 special points and the inclusion of the 24 sheaves that are not limits of bundles are the soft spots; the note lists what is checked, derived, assumed and not done.
