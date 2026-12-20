# An independent SP2 number on K3: neither route can be trusted (Dec 20, 2026)

## Result

**Neither route gives an independent number that can be trusted, so none is given.**

- **(a) Lowest charges, described outright.** The instanton moduli on K3 have real dimension
  4 h k - 4 dim G, which for SP2 is 12k - 40: -40, -28, -16, -4 at charges 0 to 3, and 8 at charge 4
  (script). So below charge 4 there are no honest moduli to describe. Every object at charges 0 to 3
  is strictly semistable or reducible, and the values there (rule: 5/32, 0, 15/2, 2400) are fixed
  entirely by how such objects are weighted. Weighting them is what the rule does, calibrated on
  SU(2). Any other route at those charges would have to choose the weights again, so it can't be
  independent of the rule. Calibration: SU(2) has its gap at charge 2 (dimensions -12, -4, 4), where
  the first honest moduli space is a K3, matching its recorded 1/4, 0 below the gap.
- **(b) The Kummer limit (T^4/Z2).** This needs the contribution of each of the 16 fixed points for
  Sp(2) instantons with every Z2 holonomy. Those local counts are not in hand, and the only case where
  they could be calibrated is SU(2), whose local data differ. A number from this route would rest on
  unverified local inputs, so it isn't done.

One thing does come out of (a): **charge 4 is the first charge where SP2 instantons can exist at all**
(dimension 8), and it is exactly where the counts and the duality clash. Below it the duality
relation and the rule both only constrain the weights of strictly semistable objects. This was noted
as a heuristic on Dec 16 (shift-literature) and is confirmed here as a dimension count, not a
computation of any partition function value.

## What was done how

- By script (`out/gap.txt`, 0 failures): the dimensions for SU(2), SU(4) and SP2 at charges 0 to 4, and
  the SU(2) check at charge 2.
- By hand: the dimension formula 4 h k - 4 dim G on K3 (b1 = 0, b2+ = 3); that below the gap every
  object is strictly semistable; the judgement on the Kummer route.
- Assumed: the recorded counts.
