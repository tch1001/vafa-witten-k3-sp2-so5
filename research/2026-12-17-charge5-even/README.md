# 2026-12-17: scripted count of the even class at charge 5

Follow-up to `research/2026-12-17-shift-fit/`, where the even class at charge 5 was counted by hand (about 124,000) against a bridge value of 18105/2 at shift 11/2. No other repo files changed.

- `charge5-even-count.md`: the note. Under the repo's rule a_even(5) = 129,408: 128,256 objects in six strata, with the 1152 nodal points counted twice (128,256 if they are counted once). The hand count is confirmed and its three open weights are 1, 1, 2. The count is 14 times the bridge value at shift 11/2 and 1.6 times the one at shift 9/2; changing 2400 alone would need X3 of about 62,000; no shift below 6 fits. At shift 6 everything fits as input and the bridge predicts a_odd(5) = 131,019 and X4 = 32867079/8.
- `scripts/charge5_even.py`: Mukai-vector enumeration, brute-force groupoid counts over finite fields of the local model at charge 4 (reproduces 306) and charge 5, the strata as polynomials in L with a Poincaré duality test, node weights, and the bridge comparison (47 checks). It imports `../../2026-12-17-shift-fit/scripts/bridge.py` read only.
- `scripts/charge5_even.out.txt`: recorded output.

Run from anywhere with Python 3.9 or later, standard library only (about 20 seconds):

```sh
python3 -I research/2026-12-17-charge5-even/scripts/charge5_even.py
```

Caveats: the list of strata and the local model are derived by hand and rest on the standard results for twisted sheaves on K3; the script checks their fibres, symmetry groups, Euler numbers and an exact duality identity, which is blind to one stratum (2304) whose class is palindromic. The weight 2 at the 1152 points is the literal reading of the rule (Euler obstruction of a node of dimension 5); a critical-locus reading gives 1.
