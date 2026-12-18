# Slope stability for SP2 on K3 (Dec 18, 2026)

Main note: `slope-stability.md` (copy at collab/notes/slope-stability.md).

Result: slope stability does not fit the bridge. SP2 zero flux charges 1, 2, 3 = 0, 147/2, 5561; odd minus even at charge 4 = 18 (duality 3, rule 42, Gieseker −282). Charges 5, 6 not counted.

Scripts (standard library plus a C compiler; no numba, no sympy):
- `scripts/engine_nb.py`, `scripts/driver_nb.py`: numba-free copies of the charge-3 engine and driver.
- `scripts/slope_local.py N nmax p...`: F_q stack counts with the slope weight (N = 2 or 4).
- `scripts/dcount.c`, `scripts/dcount.py`: Φ-invariant subsheaf counts D_n(Φ). Compile with `gcc -O2 -o ~/bin/dcount scripts/dcount.c` (the shared folder is mounted noexec) and set DCOUNT to the binary.
- `scripts/dcache.py`: caches D_n values to `out/dvalues.json`.
- `scripts/dfit.py`: exact polynomials, c_τ, q → 1 limits, X₂ and X₃ (output `out/dfit.txt`).
- `scripts/ez_stratum.py N p [--all-forms]`: new-hull strata E_Z ⊕ O^(N−2), with and without one defect.
- `scripts/su4_check.py`: SU(4) abelian slope check.
- `scripts/charge4_slope.py`: charge 4 in nonzero flux (output `out/charge4_slope.txt`).
