# Odd minus even at charge 6 (18 Dec 2026)

Note: `charge6-count.md`. With every weight 1 the odd SO(5) flux class at charge 6 counts 19,087,936 and the even class 19,032,160, so odd minus even is 55,776. The bridge wants 232,518 at shift 13/2 and 159,608 at shift 7, so neither fits. The rule weight column at charge 6 is not computed.

Standard library Python only. Run each script from `scripts/` with `python3 -I <name>`. Recorded outputs are in `output/`, one file per script.

- `scripts/bridge_d6.py`: the bridge's odd minus even relation at each shift, re-derived without the earlier solver. 13 checks.
- `scripts/kac.py`: Kac polynomials by Hua's formula. 8 checks.
- `scripts/strata.py`: machine list of the Uhlenbeck strata, checked against the Euler numbers and signatures of the Hilbert schemes. 13 checks.
- `scripts/charge6_mustable.py`: slope-stable symplectic bundles at charges 4 to 6 in both classes. 7 checks. Reads `strata.py` and `kac.py`.
- `scripts/defects.py`: local counts of sheaves with defects of total length up to 3, from the definition over finite fields. 82 checks, about half a minute.
- `scripts/charge6_total.py`: the assembly at charges 4, 5, 6, the regression against the earlier counts, and the comparison with the bridge. 7 checks, about half a minute. Reads the other scripts.
