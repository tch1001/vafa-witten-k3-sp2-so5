# No regrading of charge fixes the relation (Dec 20, 2026)

## Result

**No rescaling or offset of the charge makes the duality relation match the counts.**

Gradings. Duality side: q^(n - s), n the instanton number in the bridge's normalisation,
k = -p1(SO5 vector)/2, an integer on K3 (A2 of the shift note). Counting side: k = c2 of the rank-4
symplectic sheaf, which equals -p1/2 of the SO5 vector; the factor 2 between the fundamental and the
vector (the Dynkin index) is already inside this identification, so the two sides use the same k.

Test. Regrade k = 3 + lam (n - 3) + delta with lam in {1/2, 1, 2}, delta in {-1, -1/2, 0, 1/2, 1},
and compare with every reading's counts at charges 3 to 5 (kappa = 1/4 at charge 3).

- No regrading matches any reading counted at all three charges (rule 42 / 1,305; rule with
  weight 2, 90 / 2,754; full Gieseker -282 / 52,455).
- Halving the step (k = (n + 3)/2) puts 3 at charge 7/2, where no object exists.
- Doubling it (k = 2n - 3) wants D(4) = 0 and D(5) = 3. Only the local model gives 0 at charge 4,
  and it has no charge-5 count and fails SU(2) at charge 1. The rule and Gieseker give 42 and -282.

Control. SU(2): H = (1/4) eta(2 tau)^-24 gives 1/4, 6, 81 at charges 0, 2, 4, exactly the strictly
semistable parts of the known 1/4, 30, 176337, with no regrading; every regrading tried breaks it.

So the factor 2 the relation asks for at charge 4 is not a grading mismatch.

## What was done how

- By script (`out/grading.txt`, 0 failures): the SU(2) control, the regrading table against each
  reading.
- By hand: that c2 of the rank-4 sheaf equals -p1/2 of the SO5 vector (Dynkin index 2 already
  used); that the counts sit at integer charges only.
- Assumed: the readings' counts as recorded in the repo.
