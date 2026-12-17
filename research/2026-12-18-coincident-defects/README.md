# Coincident point defects on a stable SP2 bundle, stringy count (18 Dec 2026)

Note: `coincident-defects.md`. The stringy (orbifold-style) count of 1, 2, 3 coincident point defects on a stable SP2 bundle is 2, 29/5, 58/5; the same code gives 2, 5, 10 for SU(2), the Hilbert scheme values. The method gives a closed form for every number of defects, prod (1-q^m)^-2 (1-q^2m)^-4/5: two kinds of defect as for SU(2) plus 4/5 of a kind at even lengths from short-root instantons, growth 12/5 kinds. That is not 9/4 (shift 9/2), 2, 3 or the rule's 4; it has fifths on K3 (48, 6216/5, 114368/5) and is not a modular factor of the bridge at any shift. Charges 4 and 5 do not fit the bridge at shift 9/2. SP2 at charge 3 (119/4 against 2400) stays open.

Standard library Python only. Run from `scripts/` with `python3 -I coincident_defects.py` (about 5 seconds). Recorded output in `output/coincident_defects.out.txt`.

- `scripts/stab.py`: stabiliser groups of monomial ADHM data in O(k) x C* by brute force, conjugacy classes, class labels.
- `scripts/coincident_defects.py`: 33 checks. Parts: 0 the representatives solve the ADHM equations; 1 method A, torus localisation with brute-force stabilisers (k = 1, 2, 3, n = 1..4, and n = 0); 2 method B, sector enumeration for two defects, compared with A sector by sector; 3 method C, generating function and the closed form at every charge (SU(N) calibration); 4 kinds of defect and growth; 5 K3 and the bridge at charges 4 to 6. Reads `../../2026-12-18-charge7/output/charge7_total.out.txt`.

By hand, not by script: the formula phi = E/w, the list of torus-fixed orbits, the rules for the local value, the Euler numbers of the fixed loci in method B, the derivation of the axis formula in method C. See section 8 of the note.
