# 2026-12-18: what the SP2 rule overcounts at charge 4

See `charge4-overcount.md`. Copy at `collab/notes/charge4-overcount.md`.

- `scripts/overcount.py OUTPUT`: regroups the rule's stratum rows into O(2) strata and the rest, and compares odd minus even with duality (κ/E) at charges 3 to 6. Standard library only.
- `output/charge6_total_rerun.txt`: a fresh run of `research/2026-12-18-charge6/scripts/charge6_total.py`, used as input.
- `output/overcount.txt`: the output of `python3 -I scripts/overcount.py output/charge6_total_rerun.txt`.
