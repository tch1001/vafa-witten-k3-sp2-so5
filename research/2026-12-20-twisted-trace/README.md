# The sigma-twisted trace (fixed-point count) fails its SU(2) calibration (Dec 20, 2026)

## Result

**The plain fixed-point (Lefschetz) count fails the SU(2) calibration, so it is not used for SP2.**
Method: the count at Mukai vector v is the Lefschetz number of sigma (E -> E^dual) on the Gieseker
moduli space M_v, i.e. the Euler number of its fixed locus; M_v is empty when v^2 < -2.

- SO(3), odd flux (every twisted rank-2 sheaf stable): it gives 1, 324, 25650, 1073720, the known
  values. Passes.
- SU(2), zero flux: it gives 0, 0, 24, 3200, 176256 at charges 0 to 4 against the known 1/4, 0, 30,
  3200, 176337. It misses 1/4, 6 and 81, which is exactly 1/4 e(K3^[k/2]) at even k: the
  polystable objects with continuous stabilisers. Fails.

So the twisted trace is right only where every object is stable, and has no rule for polystable
objects. Patching it with a rule for them brings back the Joyce-Song / Bu stack weights already
used (and calibrated) in the counts, which is where the Dec 20 work started.

**What it would say for SP2 (not trusted).** At charge 3 both flux classes have v^2 < -2, so the
Gieseker moduli are empty and D(3) = 0: the rigid S0 (x) W behind kappa is polystable, exactly the
kind of object SU(2) shows the method drops. So D(4)/D(3) is undefined and can't be compared with
12. Odd and even at charges 4 and 5 deform to the same K3^[n], so any difference would have to come
from how sigma acts on the two spaces, which is not derived here.

## Where the clash stands after Dec 20

Checked and holding: the object list, the point-defect weights, kappa's normalisation, the O(2)
weight, the S-duality law (already in its lacing-2 form), the central charge. The counts and the
relation D = kappa/E are incompatible at charge 4 (multiples of 6 against 3). The twisted-trace
reading of the SP2 side does not escape this, because the trouble sits in polystable objects,
which every calibrated method weighs with the same stack weights. Charge 3 (119/4 against 2400)
is still open; no step today produced a third number with a derivation behind it.

## What was done how

- By script (`out/twisted_trace.txt`): the SO(3) and SU(2) calibrations of the fixed-point count,
  the SP2 emptiness at charge 3.
- By hand: that sigma is inner for rank 2 with trivial determinant (so the trace is chi(M_v)); that
  both SP2 flux classes deform to K3^[4k-15].
- Assumed: M_v deforms to K3^[n] for primitive v (standard for K3); the known SU(2) and SO(3) values.
