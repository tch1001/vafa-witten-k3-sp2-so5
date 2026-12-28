# Does the six-dimensional outer twist give 12 or 24?

**The twist alone has not selected either number.** The temporal and spatial calculations in a specific free model both give a constant relative flux difference $1/4$. The first correction of 12 comes from a symmetric four-dimensional gravitational normalization. Restoring an ordinary free tensor gives 24 in one torus orientation and 0 in the other. The geometric prescription previously audited here actually gives 168. Changing a common normalization cannot reconcile that prescription with either of the new relative vectors.

**Follow-up.** The [local chart study](../interacting/README.md) tests a different rule for singular objects and obtains four matching nonzero-flux ratios under its assumptions.

## What is being compared

For one odd and one nonzero even flux class on K3 write $D=Z_o-Z_e$. Factor out the leading monomial to write $D=q^{3-s}(D_3+D_4q+\cdots)$. The question concerns $D_4/D_3$. Throughout, $q=e^{2\pi i\tau}$ in instanton units.

| Calculation or convention | First ratio | Meaning |
| --- | ---: | --- |
| Free relative Cartan oscillator determinant | 24 | A product common to fluxes, before projection |
| Signed relative permutation model, both orientations | 0 | The difference is exactly $1/4$ under the stated trace rules |
| Same model with [Wu's symmetric choice](https://arxiv.org/pdf/0802.2047#page=8) | 12 | $D_4=3$ in both orientations |
| Same model with an ordinary additional tensor | 24 and 0 | $D_4=6$ in time and 0 in space, with different shifts |
| [Geometric rule with unit node weight](../2026-12-20-count-audit/README.md) | 168 | $D_3=1/4$, $D_4=348-306=42$ |

The earlier multiple-of-six argument gives a **spacing** of 24 in the ratios when $D_3=1/4$. A single family of 24 point defects and the complete difference of flux counts are different inputs.

## How far the derivation goes

1. **The torus geometry and flux groups.** Start with $A_3=D_3$ and its order-two diagram action. Exchanging the two torus cycles sends the trace with a time insertion to one with a spatial twist. Their geometric moduli in instanton units are $\tau$ and $2\tau$, giving $W\tau=-1/(2\tau)$. The invariant and coinvariant groups of the $\mathbb Z_4$ defect lattice pair into a mod-two Fourier transform. The odd-minus-even row is preserved across the exchange. The two spectra need not be equal. See [the finite calculation](flux/README.md) and [the compactification conventions](gravity/README.md).
2. **The anomaly and the free model.** The [K3 anomaly calculation](oscillators/README.md) gives $c_L=72$ under the usual R-current identification. In a [signed permutation model](microscopic/README.md), the only flux-parity dependence of the temporal trace comes from two length-two strings. Writing $h=(\eta(\tau)/\eta(2\tau))^{24}$, the identity $h(\tau/2)h((\tau+1)/2)=-h(\tau)$ cancels all their oscillator dependence in the difference. A direct spatial computation gives the same cancellation from one transposition class. The vacuum lift and the treatment of noncompact zero modes are explicit assumptions. The [two-copy exchange control](rank/README.md) and the inner $A_1$ control recover the usual $SU(2)$ coefficient 30.
3. **The four-dimensional choice.** For paired zero-free weight $-12$ scalars with the stated multipliers and growth, eta inversion exchanges the exponents $p$ and $24-p$ in $\eta(\tau)^{-p}\eta(2\tau)^{p-24}$. Equal extra shifts force $p=12$. A [nonspin phase test](gravity/README.md) gives another sufficient condition. The K3 anomaly alone leaves this choice open. Even with the symmetric factor, an interacting relative difference $\kappa(1+cq+\cdots)$ would give $12+c$.

## Tests that eliminate the gravitational normalization

**A concrete mismatch at charge five.** The [two explicit vectors](global/README.md) can be tested with $R=Z_e/(Z_o-Z_e)$. Any scalar multiplying every flux sector cancels, even an arbitrary series. The coefficients are per class.

| Source | $[q]R$ | $[q^2]R$ |
| --- | ---: | ---: |
| Temporal model | 672 | 311040 |
| Spatial model | 1224 | 422592 |
| Geometric rule | 1224 | 307392 |

Matching the spatial result with $D_4=42$ would require $e_5=157056$, whereas the geometric calculation gives $128256$. The difference is **28800**. Varying a shared scalar cannot remove it. The spatial model also gives the relative zero-flux coefficients $5/32,-9/4,411/8,-938$. Each would have to be converted consistently before comparison to four-dimensional coefficients.

**Two tests independent of the permutation model** use the [recorded counts through charge seven](../2026-12-18-charge7/charge7-count.md), which remain conditional geometric inputs.

* With the plain Fourier exchange, the stated gaps in both charts, invariant ratios and no interior poles in the ratios, $R$ must be cubic or lower in $u=1/h$. The data give $[u^4]R=829538304$. This [two-cusp test](flux/README.md) uses neither the odd count at charge seven nor the zero-flux counts. A separate weight $-12$ test with arbitrary constant exchange matrices and scalar translation phases requires the sum of the two shifts to be at least 10, excluding the proposed sum 9.
* Allow interior poles of the ratios but now assume the two charts agree up to arbitrary common factors. The [pole calculation](poles/README.md) uses the candidate zero-flux coefficients as well. The data require at least four poles counted with multiplicity in the common denominator. A closed, holomorphic weight-zero six-dimensional trace with $c_L=72$ and nonnegative left conformal weights allows at most three. This test does not apply to two different projective spectra.

## What is still missing

There is no physical determination here of the zero-flux charge-three coefficient. The former $119/4$ follows conditionally even without identifying the two zero-flux functions, given the [specified lower coefficients, dual gaps and symmetric normalization](flux/README.md). The provisional $2400$ belongs to the sheaf rule. The new free model has different lower coefficients. None of these supplies an interacting localization calculation.

The most useful independent target is the regulated **per-flux** trace through relative order two. In the spatial convention with $e_4=306$ and $D_3=1/4$ it tests $e_5-1224D_4$, which is $105648$ in the signed model and $76848$ in the audited rule. This distinguishes the two even if the gravitational term remains unknown. Separately, fixing the four-dimensional gravitational multiplier is necessary to extract the raw first ratio.

## Reproduce

Run the following from the repository root with Python 3.9 or newer. The runner uses the standard library and compares each output to its checked-in record. These checks verify the formulas and finite computations, leaving the physical assumptions for review.

~~~sh
python3 -I research/outer-twist/check_all.py
~~~
