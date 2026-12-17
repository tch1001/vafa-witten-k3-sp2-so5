# Odd minus even at charge 7 (18 Dec 2026)

Note: `charge7-count.md`. With every weight 1 the odd SO(5) flux class at charge 7 counts 1,599,160,036.5 and the even class 1,598,375,424, so odd minus even is 784,612.5. The bridge at shift 8 wants 5,792,614.5 (11,585,229/2), so shift 8 does not fit. The half is not grounds for exclusion: it comes from the quarter at charge 3, and the count is a half-integer too. The rule weight column is not computed.

Standard library Python only. Run each script from `scripts/` with `python3 -I <name>`. Recorded outputs are in `output/`, one file per script.

- `scripts/bridge7.py`: the bridge's odd minus even relation, derived again from the statement with a general Laurent polynomial in x. 9 checks.
- `scripts/bridge_d6.py`: the charge 6 solver, unchanged, used as the second derivation.
- `scripts/kac.py`, `scripts/strata.py`, `scripts/defects.py`: unchanged from `research/2026-12-18-charge6/scripts/`.
- `scripts/local4.py`: local counts new at charge 7 (four defects at one point, the special point of an L bundle with three more defects, the two local models of the L(2) bundles), cross-checked against `defects.py` at lengths 1 to 3. 26 checks, about a minute.
- `scripts/charge7_total.py`: slope-stable symplectic bundles at charges 4 to 7, the assembly at charges 4 to 7, the regression against the earlier counts, the sign check on every row, and the comparison with the bridge. 19 checks, about a minute. Reads the other scripts.
