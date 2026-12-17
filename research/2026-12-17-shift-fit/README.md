# 2026-12-17: fitting the shift to all counts at once

Research note from today's agents. New files only; nothing else in the repo was changed. No Lean.

- `shift-fit.md`: the duality bridge of the 16 Dec notes fitted to every count in hand (zero-flux SP2 counts at charges 0 to 3, even class 306 and odd class 396, 348 or 324 at charge 4, and the strict-rule odd counts). No shift below 11/2 fits and no single changed input rescues one; 11/2 and 23/4 fit only because nothing is left to test; the bridge value 18105/2 for the even class at charge 5 is confirmed as arithmetic but is fourteen times below a hand count of that class (about 124,000, an integer).
- `scripts/bridge.py`: the bridge as an exact rational solver, in two independent forms.
- `scripts/shift_fit.py`: the fit, the exact relations at each shift, the leave-one-out test, the predictions.
- `scripts/even5_count.py`: bookkeeping of the hand count of the even class at charge 5.

Each script is standard library only. Run it as `python3 -I scripts/<name>.py` from this folder; the recorded output is the matching `.out.txt`.

Caveats: the charge 5 count is derived by hand and only its arithmetic is scripted. The weights on three boundary strata (4032 objects out of about 128,000) are not pinned. The note lists what is checked, derived, assumed and not done.
