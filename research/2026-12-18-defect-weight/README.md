# 2026-12-18: the weight of one point defect

Question: what weight does the rule's own sheaf model give a single point defect on a stable SP2 bundle?

Answer: weight 1 for each of the P^3 of positions, so 4 per point (96 on K3). The rule's four kinds are confirmed at first order; the values 2 (stringy) and 3/2 are not weights inside the model. Same method: SU(2) gives 2, SU(N) gives N.

Extra: with the rule's Behrend weight, two defects at one point count 18, not 14 (four of the fixed sheaves sit at a cone over Gr(2,5) of weight 2).

- `defect-weight.md`: the note.
- `scripts/`: `one_defect_t1.m2`, `monad_complex.py`, `two_defects.m2`, `euler_obstruction.py`, `conelib.m2`.
- `output/`: what the scripts printed.

Run: `M2 --script scripts/one_defect_t1.m2`, `python3 scripts/monad_complex.py`, `M2 --script scripts/two_defects.m2` (from inside `scripts/`), `python3 scripts/euler_obstruction.py`.
