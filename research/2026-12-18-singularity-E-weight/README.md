# 2026-12-18: the weight of the E singularity

Answer: ν_E = 3 (Euler obstruction of the 13-dimensional germ, by Brasselet–Lê–Seade with a checked generic form and torus localisation), so three defects at one point on a stable SP2 bundle count 20 + 32 + 12 = 64 and the guessed factor (56) fails. Totals up to charge 7 and the growth bound (shift 8 or more) do not change.

- `singularity-E-weight.md`: the note.
- `scripts/x1lib.m2`: the germ X1. `scripts/model.m2`: the monad equations (copied from the three-coincident-weight note).
- `scripts/rr_x1.m2`, `scripts/rr_slice.m2`: recheck of the reduction.
- `scripts/coordpts.m2`, `scripts/pair.m2`, `scripts/fcheck.m2`, `scripts/grcheck.m2`, `scripts/p2germ.m2`, `scripts/grlocal.m2`: types of the fixed points.
- `scripts/conorm.m2`, `scripts/genchk.m2`, `scripts/dualgr.m2`, `scripts/diagchk.m2`: genericity of l = a1 + b5.
- `scripts/calibY.m2`, `scripts/grEu.m2`: calibrations.
- `scripts/localise.py`: the bookkeeping, the three-defect count and the guess.
- `scripts/run_all.sh`: runs everything into `output/` (`sh scripts/run_all.sh`).
