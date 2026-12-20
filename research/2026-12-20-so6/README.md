# SO(6) = SU(4)/Z2 on K3: the same kind of counts satisfy their relation, with ratio 24 (Dec 20, 2026)

## Result

**In SO(6) the counts and the relation agree, with polystable flux objects weighted 1/4.**

- Calibration: rank-4 counts with the multiple-cover weights count(v) = sum_{m | v} (1/m^2)
  e(K3^[(v/m)^2/2 + 1]) reproduce the known SU(4) zero-flux series 1/16, 0, 0, 0, 63/2 exactly
  (63/2 = 24 + 24/4 + 24/16 at charge 4).
- SO(6) flux sectors (c1 = 2L, L mod 2 nonzero, odd or even by L^2/2 mod 2) have n = 4k - 15, as
  in SP2, plus a doubled polystable object weighted 1/4 at every other charge. The flux difference
  is D = 1/4, -6, 81, -800, 12825/2, -44064 at charges 3 to 8, and D x prod (1 - (-q)^n)^24 = 1/4
  exactly: a single eta quotient times kappa = 1/4. The first correction is -24 kappa: the 24 points
  carry kappa's weight, ratio 24.

**What SP2 has that SO(6) does not: the lacing-2 duality.** SO(6) is simply laced (S: tau -> -1/tau)
and its eta quotient has ratio 24, which the 1/4-weighted counts meet. SP2's bridge uses
F: tau -> -1/(2 tau) and the eta quotient eta(tau)^12 eta(2tau)^12, with ratio 12: half. Both theories
have the same Hilbert-scheme dimension n = 4k - 15 and polystable flux objects weighted 1/4. The SO(6)
pattern carried to SP2 gives D(4) = -24 kappa = -6, a multiple of 6 like every SP2 count, and
exactly SP2's Gieseker reading on the rule's strata (model-reconciliation). At charge 5 the SO(6)
pattern gives 81 (SP2's relation wants 51/2).

So the weighting of polystable flux objects is not the fault: the same 1/4 weighting works in SO(6).
The fault sits where SP2 differs: the lacing-2 form of the duality, which asks for half of what
the 1/4-weighted points give.

Not done: the SO(6) S-duality law was not run numerically on all sectors (only the flux difference's
eta-quotient form was checked).

## What was done how

- By script (`out/so6.txt`, 0 failures): the SU(4) calibration, the SO(6) sector counts, the
  eta-quotient identity, the ratio.
- By hand: the Mukai vectors of the SO(6) sectors, when v/2 is integral (c2 even), the class of L.
- Assumed: the multiple-cover form of the weights (it reproduces the SU(4) series here).
