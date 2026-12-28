# Testing the outer twist on singular configurations

**The new local model reproduces all four tested coefficients of a normalization-independent ratio in the spatially twisted sector.** The calculation uses the earlier candidate bundle counts. It changes how point defects and their stabilizers are counted. The match is conditional and is confined to nonzero flux.

For one nonzero even and one odd flux class on K3 write $e=Z_e$, $o=Z_o$, $D=o-e$ and $R=e/D$. A common factor cancels in $R$. With $q$ in instanton units, the [six-dimensional spatial prediction](../outer-twist/global/README.md) is
$$
 R=1224q+422592q^2+42310240q^3+2126578176q^4+O(q^5).
$$

| Prescription | $[q]R$ | $[q^2]R$ | $[q^3]R$ | $[q^4]R$ |
| --- | ---: | ---: | ---: | ---: |
| Earlier sheaf rule, unit node weight | 1224 | 307392 | 18097504 | 1475455488 |
| [Determinant condition on the sheaf](strata/README.md) | 1224 | 422592 | 42483040 | — |
| [Shifted point objects](nullcone/README.md), Higgs set to zero | 1224 | 422592 | 42310240 | 2126606976 |
| [Shifted point objects with nilpotent Higgs fields](triple/README.md) | 1224 | 422592 | 42310240 | 2126578176 |

The dash denotes an uncomputed coefficient. The last two rows were obtained by assembling local weights and then dividing the series. They use no fitted gravitational factor. The tests share geometric inputs and do not constitute four independent physical measurements.

## How the discrepancy was isolated

1. **A target for the repeated summands.** An [algebraic decomposition](diagonal/README.md) rewrites the spatial vector in terms of stable symplectic bundles, distinct pairs and objects built from two identical rank-two bundles. Within the specified Lefschetz and Kac model the remaining series on a double is exactly $K(q)=\sum_{j\ge1}(24d(j)+12d(j/2))q^j$, with $d$ the positive-divisor count, zero on nonintegers. This gives $24,60,48,96$ at lengths one through four. The algebra has been checked through charge 64. The [separate rank-two audit](diagonal/rank-two.md) gives 80430 for the ordinary stable-bundle Euler number at charge four.
2. **A first attempt that fails.** A [first-order smoothing condition](strata/README.md) removes the open complement of a conic in a one-defect fibre. It explains the earlier discrepancy of 28800 in $e_5-1224D_4$. Its direct extension leaves an excess of 43200 in $e_6-1224D_5-422592D_4$.
3. **A different compactification.** Count shifted point objects with quadratic multiplicity spaces, using the indicated flag weights on the joint nullcone. The [one- and two-point calculations](nullcone/README.md) involve orthogonal groups of rank at most one per vertex. The [triple-point computation](triple/README.md) requires $O(3)$ and nonzero nilpotent Higgs fields. The resulting excess on a doubled bundle, after removing the common point factor, is $24q+60q^2+48q^3$ through length three. This is the same initial series as the divisor-sum target.

In this convention the raw local coefficients are $D_3,D_4,D_5,D_6=1/4,0,3/2,0$. Compared to the spatial **relative** vector the common factor is $1+6q^2+O(q^4)$. This factor is observed only through this order. No calculation here determines the four-dimensional gravitational completion.

## Checks on the other torus orientation

* The [continuum calculation](continuum/README.md) allows unknown interacting rank-three and rank-four bound-state characters. Under the stated cluster prescription, holomorphy and two-sector exchange, the low temporal poles determine the positive spatial even coefficients. With Wu's scalar and an honest order-two lift the temporal first ratio is congruent to 12 modulo 8 before imposing modularity.
* The [cohomology calculation](geometry/README.md) obtains the temporal compact charge-five trace 49152 in both parities for a specified contravariant lift. On the nonprimitive O'Grady space the sign on the Lie bracket matters. It also corrects an earlier claim of emptiness at odd charge three. The stable bound on the Mukai square does not exclude the polystable double.

## What remains open

The mixed quadratic chart, the passage from flags over each graded fibre to a global invariant, the rank-four bundle counts at nonprimitive classes, the lift on BPS cohomology and the continuum regulator all require independent justification. The previous self-dual model gives $-18$ at zero-flux $Sp(1)$ charge one, versus $-6$ in the relative $SU(2)$ convention and 0 in the ordinary raw count. That [failure](../2026-12-18-defect-strata/defect-strata-self-dual-model.md) prevents a universal identification. There is still no verified zero-flux $Sp(2)$ charge-three value, and ratios alone cannot decide 12 versus 24.

The next discriminating calculation is the length-four $O(4)$ point chart. The target for the fourth **local** excess is 96. Obtaining it directly would test the fifth coefficient of $R$. It would still leave a separate question about nonabelian bundle stabilizers at zero flux.

## Reproduce

From the repository root, run `python3 -I research/interacting/check_all.py`. This uses Python 3.9+ and the standard library, runs the previous six outer-twist checks and all six new calculations, and compares their output to the checked-in records. The tests concern the arithmetic and finite models, not the identification with a physical path integral.
