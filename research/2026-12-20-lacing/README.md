# The bridge already uses the lacing-2 form of S-duality (Dec 20, 2026)

## Result

**The bridge already uses tau -> -1/(2 tau).** `shift-derivation.md` defines F: tau -> -1/(2 tau)
(the repo's W) and states A1 with it, with the weight factor (sqrt2 tau)^-12; `shift-pinned.md`
derives that map from the A3 (2,0) theory with the sigma twist, where S on the torus becomes
tau_4d -> -1/(2 tau_4d). The script confirms it numerically: the bridge's E = eta(tau)^12 eta(2tau)^12
obeys E(-1/(2tau)) = (sqrt2 tau)^12 E(tau) to 4e-15 and is not covariant under tau -> -1/tau, so the
relation D = kappa/E could not have been stated with the SU(2) map. Calibration: SU(2)'s eta^-24 is
covariant under tau -> -1/tau to 8e-15. So redoing the relation with -1/(2 tau) changes nothing; the
ratio 12 and the multiple-of-6 clash at charge 4 stand.

## Strongest lead left

The SP2 side of the bridge is, by its own six-dimensional derivation, a sigma-twisted trace of the
A3 (SU(4)) theory on K3: Z = Tr(sigma q^(L0 - c/24)). Its natural count is therefore a Lefschetz
(sigma-fixed-point) count on rank-4 moduli, not a count of self-dual sheaves with their own stack
weights. The two differ exactly at fixed points with continuous stabilisers, which is where kappa
and the charge-4 points live. The missing-strata run already used the fixed locus L(n) as a
control and found the rule above it at every charge. The test: compute odd minus even at charges
3 to 5 as sigma-twisted traces (Lefschetz numbers of the duality on the SU(4) moduli), check the
ratio D(4)/D(3) against 12, and calibrate the same construction on SU(2) -> SO(3).

## What was done how

- By script (`out/lacing.txt`, 0 failures): covariance of E under F and not under S; SU(2)'s G under S.
- By hand: reading the definition of F and the six-dimensional derivation in the shift notes.
- Assumed: nothing new.
