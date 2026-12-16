# SO5 side sanity check (16 Dec 2026)

Thread: "SO5 side sanity check". Repo copy read at commit cc5f6ac. Nothing in the repo was changed, committed or pushed.

## Result in two sentences

The duality machinery itself is sound: run on SU(2) to SO(3) on K3 it reproduces the known answers exactly.
What is off on the SO5 side is the normalization borrowed from Wu (shift 9/2, pole order 3 at both cusps), which is the only thing that turns SP2 charge 3 into a prediction at all, and which Wu's paper itself presents as one possible choice, not a derived one.

## Check 1. Same bridge on SU(2) to SO(3): passes

Script: `so5-sanity-check-su2-dry-run.py` (exact rationals, standard library).

Known K3 series (Vafa and Witten), with G(q) = eta^-24:

- zero flux, unhalved: 1/4, 0, 30, 3200, 176337, 5930496, ... at charges 0, 1, 2, ...
- one even nonzero flux: 24, 3200, 176256, 5930496, ... starting at charge 2
- one odd flux: 1, 324, 25650, 1073720, ... at charges 3/2, 5/2, ...

The dry run used exactly the repo's ingredients: SU(2) = zero-flux series halved, SO(3) = sum over all 2^22 fluxes with N_even = 2^21 + 2^10 - 1 and N_odd = 2^21 - 2^10, a shared zero-flux series, a weight-zero function with a bounded pole, and the duality map.
Inputs: SU(2) charges 0 and 1 (1/4 and 0 unhalved), SO(3) charge 0 (the shared 1/4) and charge 1/2 (nothing there).
Output: Laurent coefficients 1/8, 0, 12, 1024, and then every later coefficient of both series. They equal the known SU(2) and SO(3) series exactly through the first 32 half-charges (asserted in the script). In particular unhalved SU(2) charges 2 and 3 come out as 30 and 3200.

So the flux counts, the "halve the zero-flux series" convention, the shared zero-flux series and the modular transformation all behave correctly in the one case where the answer is known.

What this does **not** test: the normalization. In SU(2) the shift is 2 and the normalized function has a pole of order 1 (equal to the rank). Both are fixed by known mathematics. The SP2 bridge instead uses shift 9/2 and pole order 3.

## Check 2. Shape of the predicted SO5 series

Script: `so5-sanity-check-shape.py`.

Under the repo's assumptions the whole flux-refined answer has a closed form. With h = Delta(tau)/Delta(2 tau) and E = eta(tau)^12 eta(2 tau)^12:

- E * Z_zero = (5/32) h^3 + (75/8) h^2 + (1035/16) h + 256 + 2 (1035/16)/h + 2 * 4096 (75/8)/h^2 + 2 * 4096^2 (5/32)/h^3
- E * Z_even = the negative powers of h only
- E * Z_odd = E * Z_even + 1/4

Checked numerically that this triple obeys the flux-refined duality law to 1e-14, and exactly that it reproduces the earlier note's series.

What looks fine:

- Weight -12 on the level-2 group, as it should be for K3.
- Denominators are bounded: 32 times the zero-flux series and 8 times each nonzero-flux series are integral through charge 15. That is the same kind of bounded denominator as in SU(2) (where it is 4 and 1).
- All nonzero-flux coefficients are positive. The zero-flux series has exactly one negative coefficient, at charge 5 (-218448). Signed counts can be negative, so this alone proves nothing.

What looks odd:

- The leading power is q^(-9/2), so the SO5 and SP2 partition functions change sign under tau -> tau + 1. In SU(2) the shift is the integer 2.
- Pole order 3 at each cusp for a rank 2 group. In SU(2) the pole order equals the rank.
- The bridge forces every nonzero-flux SO5 count below charge 3 to vanish, forces the even-flux classes to start at charge 4 with 1035/8, and forces odd minus even to be exactly (1/4) q^3 / (prod (1-q^m)^12 (1-q^2m)^12) = 1/4, 3, 51/2, 166, ... These are sharp, checkable statements. The cheapest independent test on the SO5 side is the charge 4 difference: one odd class minus one even class should be exactly 3.
- The SO5 side feeds the charge 3 target through one number only. With kappa the count for one odd class at charge 3 and eps for one even class:

  X_3 = 1024 kappa + 1025 eps - 872 X_0 + 222 X_1 - 12 X_2 = 1024 kappa + 1025 eps - 226.25

  The repo's kappa = 1/4, eps = 0 gives 119/4. Each unit of kappa moves the target by 1024.
  kappa = 1 (the SO(3) analogue, an isolated bundle counted once) would give 797.75.
  Hitting 2400 needs 1024 kappa + 1025 eps = 2626.25, for example kappa = 10505/4096 with eps = 0. No pair with denominators up to 8 does it. So a mis-weighted SO5 bundle at charge 3 cannot by itself close the gap.
- The repo's own tentative strict SO5 zero-flux count at charge 1 is -717/8, while the bridge forces it to equal the SP2 value 0. So the strict vector-representation count already disagrees with the shared zero-flux assumption as the bridge uses it.

## Check 3. The most suspicious assumption: Wu's normalization

Reasons:

1. It is the only bridge ingredient with no known-case support. Check 1 shows the flux counts, the halving convention, the shared zero-flux series and the modular map all work for SU(2). The shift and the pole order are the part that could not be tested there.
2. Wu's paper (arXiv:0802.2047, section 4) says the constants for non-simply-laced groups cannot be fixed uniquely because no mathematical examples exist, and offers the symmetric values as a possible solution. For rank 2 that solution gives c = 72 and shift (1 + 1/2) * 72/24 = 9/2. Wu also notes the resulting blow-up formula has fractional eta powers. (I read this through a fetched summary of the PDF, not verbatim, so the equation numbers 4.11 and 4.13 should be confirmed against the paper.)
3. The pole order is exactly what decides whether SP2 charge 3 is a prediction or an input. Script `so5-sanity-check-alt-poles.py` keeps everything else fixed and changes only the top power of h:

   | top power of h | shift | SP2 charges used as input | what happens |
   |---|---|---|---|
   | 3/2 | 3 | 0, 1 | predicts charge 2 = 6015/128, not 15/2 |
   | 2 | 7/2 | 0, 1 | predicts charge 2 = 555/16, not 15/2 |
   | 5/2 | 4 | 0, 1, 2 | predicts charge 3 = -40945/64 |
   | 3 (repo) | 9/2 | 0, 1, 2 | predicts charge 3 = 119/4 |
   | 7/2 | 5 | 0, 1, 2, 3 | 2400 is allowed as an input; charge 4 predicted 208155/32 |
   | 4 | 11/2 | 0, 1, 2, 3 | 2400 is allowed as an input |

   So no smaller pole order rescues the direct counts either, and with a pole order above 3 there is no contradiction at charge 3 at all. The clash between 119/4 and 2400 is only as strong as the shift of 9/2.

Second most suspicious: the shared zero-flux series as realized by the strict SO5 sheaf count (-717/8 against 0 at charge 1). In gauge-theory terms the assumption is true by definition (zero-flux SO5 bundles are the ones that lift to SP2), so this points at the SO5 compactification, not at the duality.

Least suspicious: the flux counts. Same lattice, same Gauss sums as SU(2), and they pass Check 1.

## What this does not settle

- Whether 2400 and the low SP2 charges (5/32, 0, 15/2) are right. This check only looked at the SO5 side and the bridge.
- What the correct shift for SP2 is. Fixing it needs an independent argument (for example the mass-deformation vacuum count or a blow-up formula), not more arithmetic on this bridge.
