# A local calculation matches three spatial flux ratios

**Conditional result.** Replace torsion-free quotients by a specified local model of self-dual complexes over the Uhlenbeck strata. Keeping the stable-bundle and distinct-pair inputs from the earlier count, we obtain
$$
 \frac{e}{o-e}=1224q+422592q^2+42310240q^3+O(q^4).
$$
All three coefficients agree with the [spatial six-dimensional model](../../outer-twist/global/README.md). The calculation below uses no fitted defect weights. At two coincident defects the additional contribution amounts to a common factor $1+6q^2$ to this order, which cancels in the test. The [one-defect determinant cut](../strata/README.md) on sheaves reaches the second coefficient but fails at the third.

This result concerns **nonzero** flux. An earlier implementation of the self-dual complex proposal [failed the ordinary zero-flux $SU(2)$ calibration](../../2026-12-18-defect-strata/defect-strata-self-dual-model.md). The torus calculation here does not repair that problem. No theorem used here identifies the local prescription with the interacting Vafa–Witten theory.

## 1. The model being tested

Take the graded objects to be slope-stable bundles and shifted point objects $P_p=k_p[-1]$. A nonzero-flux hull has one of the following types in the [previous geometric model](../../2026-12-18-stable-growth/stable-growth.md).

* A stable symplectic rank-four bundle or a sum of two distinct stable rank-two symplectic bundles has finite symplectic stabilizer.
* A double $X\otimes W$ has $\dim\operatorname{Ext}^1(X,X)=2g$, $W$ a quadratic plane and stabilizer $O(2)$. A point with multiplicity $d$ also has quadratic multiplicity space, with group $O(d)$.

Use a quadratic Hamiltonian chart on the self-dual extension space, with the cotangent Higgs potential $\langle\phi,\mu\rangle$. Keep the fibre over the polystable graded point. For the torus identity components in these cases that fibre is the nullcone, consisting of extensions whose orbit closure contains the origin. The moment map vanishes there. Use isotropic flags of the multiplicity spaces compatible with the extensions, with weights $1,-1/2,3/8$ for zero, one and two steps as in the [self-dual epsilon prescription](https://arxiv.org/html/2503.20667v1#S4.SS1). Count each orthogonal group using both rational forms, then take the limit of the groupoid count at $t=1$. For $O(1)$ the two forms of order two sum to weight one.

These are **assumptions about the local model and integration**. They include using an equivariant quadratic chart for the mixed shifted objects, identifying filtered objects with the indicated flags, using the split and nonsplit polynomial evaluation for the stack weight, and multiplying the local answers by Euler numbers of the graded bases. The numerical test does not prove these geometric hypotheses. The one-point predecessor is the [doubled-bundle chart](../../2026-12-18-doubled-rank2-weight/doubled-rank2-weight.md).

Within the chart the critical weight has a direct check. On each opposite pair of weights write the potential as $\alpha(\phi)\langle x_\alpha,y_\alpha\rangle$. At a point in the nullcone choose the names so all $y_\alpha$ vanish there. For $\phi=0$ the circle rotating the $y$ variables and rotating $\phi$ oppositely fixes the base point and preserves a small ball and the Milnor fibre. Its fixed locus on a nonzero fibre is empty. The Euler number of the Milnor fibre is zero, and the ambient stack dimension is even, giving weight $+1$. Nonzero toral Higgs fields do not belong to the nullcone of the full pair. Even if all commuting toral Higgs fields are retained, nonresonant opposite pairs split off as even quadratic blocks and the resonant part has the same circle argument. The optional extra Higgs count is checked below.

## 2. Finite stabilizers and a single torus

A finite group has only the origin in its nullcone. For one $O(2)$ let $m$ be the sum of the dimensions of a choice of positive weight spaces. In the split case the two attracting spaces meet at zero and there are two possible isotropic lines. In the nonsplit case only zero is rational in the nullcone and there is no rational isotropic line. The weight is
$$
 w(m)=\lim_{t\to1}\left(\frac{2t^m-1-\frac12(2t^m)}{2(t-1)}+\frac1{2(t+1)}\right)
 =\frac m2+\frac14.
$$
A doubled $X$ gives $2g$ positive directions. One shifted point adds two, from the fibre of $X$, and two distinct points add four. A double point on a finite-stabilizer hull has two positive directions from its motions and four from the rank-four fibre. Thus it weighs $w(6)=13/4$. No torus is introduced by distinct simple points on a finite-stabilizer hull.

## 3. Two tori at a coincident pair

Use axes $e_1,e_2$ for the two multiplicity planes of $X$ and $P_p$. The four opposite pairs and their multiplicities on each side are

| Weight up to sign | Dimension | Source |
| --- | ---: | --- |
| $2e_1$ | $2g$ | deformation of $X$ tensored with traceless symmetric endomorphisms |
| $2e_2$ | 2 | motion of the point with the same multiplicity representation |
| $e_1+e_2$ | 2 | one copy of the rank-two fibre |
| $e_1-e_2$ | 2 | the other positive cross weight |

Weight-zero directions must vanish in the fibre. A support lies in the nullcone exactly when there is a cocharacter pairing strictly positively with all occupied weights. For a one-step flag allow nonnegative pairing with one of the eight rays $\pm e_1,\pm e_2,\pm e_1\pm e_2$. For a two-step flag take one of the eight open chambers determined by ordering and signing the axes. The flags still exist at $g=0$, when the first row has zero dimension.

Set $a=t^{2g}$, $b=c=t^2$, $A=abc^2$ and $R=ac^2+bc^2+2abc$. The following counts are before division by group order. Signs indicate split or nonsplit forms.

| Forms | No flag | One step | Two steps |
| --- | ---: | ---: | ---: |
| $++$ | $8A-2R+1$ | $16A-2R$ | $8A$ |
| $+-$ | $2ac^2-1$ | $2ac^2$ | 0 |
| $-+$ | $2bc^2-1$ | $2bc^2$ | 0 |
| $--$ | 1 | 0 | 0 |

For the first column in the split case, count the eight chambers and subtract the eight intervening wall spaces. The directions attracting a nonempty unstable support form an interval, so the difference counts that support once. The empty support needs the extra 1. For each wall flag take the union of the two adjacent chamber spaces, subtracting their intersection once. This yields the second column. In the mixed case reflection flips the nonsplit axis. The support must be invariant under reflection and admit a strict attracting direction, which can be averaged to lie on the split axis. The exchanged cross weights contribute $c^2$. With both axes nonsplit only the origin survives.

The split numerator with flag weights is $3A-R+1$. Its constant and linear terms at $t=1$ vanish. The quadratic coefficient is the sum of pairwise products of $2g,2,2,2$, namely $12g+12$. The two mixed numerators are $ac^2-1$ and $bc^2-1$. Dividing by the corresponding orders $4(t-1)^2$, $4(t^2-1)$ and $4(t+1)^2$, the total is
$$
 (3g+3)+(g/4+5/4)+1/16=\boxed{13g/4+69/16}.
$$
Allowing nonzero toral Higgs fields over the extension nullcone leaves this limit unchanged. In the split chart only supports on a single ray or the empty support allow them. Their flag sums vanish separately. In a mixed chart a nonempty such support already contributes a factor $t-1$, so an additional factor $t-1$ for a nonzero Higgs field kills the residue. The empty mixed support cancels, and the double nonsplit sector has no pole. The [enumeration](check.py) tests both choices support by support.

## 4. Assembling the counts

| Hull | No point | One | Two distinct | Two coincident |
| --- | ---: | ---: | ---: | ---: |
| Finite stabilizer | 1 | 1 | 1 | $13/4$ |
| Doubled $X$ | $g+1/4$ | $g+5/4$ | $g+9/4$ | $13g/4+69/16$ |

Let $A_v$ be the series of stable hulls, distinct pairs and doubles weighted $g+1/4$, and $Q_v$ the unweighted doubles. Use [the earlier bundle numbers](../diagonal/README.md). The contributions of zero, one and two point defects, ordered by **added length** rather than total charge, are
$$
 A_v+q(24A_v+24Q_v)+q^2(354A_v+636Q_v).
$$
Indeed $354=\binom{24}{2}+24\cdot13/4$ and $636=2\binom{24}{2}+24\cdot7/2$. In the [spatial formula](../diagonal/README.md) the corresponding coefficients are $A_v$, $24A_v+24Q_v$, $348A_v+636Q_v$. The excess at two points is precisely $6A_v$. This is the source of a common factor through this order. A single rank-two stable hull with a double point gives $w(4)=9/4$, hence $276+24(9/4)=330$ at added length two, also 6 above the ordinary relative rank-two point factor of 324. The calculation has not determined the higher coefficients of a scalar factor.

Here are the total coefficients obtained before any conversion. A dash indicates that a length-three calculation would be required.

| Flux | Charge 3 | Charge 4 | Charge 5 | Charge 6 |
| --- | ---: | ---: | ---: | ---: |
| Odd | $1/4$ | 306 | $211299/2$ | — |
| Nonzero even | 0 | 306 | 105648 | 10579396 |
| Spatial odd | $1/4$ | 306 | 105648 | — |
| Spatial even | 0 | 306 | 105648 | 10577560 |

The local model gives $D_3=1/4$, $D_4=0$, $D_5=3/2$. Thus $e_6-1224D_5-422592D_4=10577560$. This verifies the third ratio coefficient even though the raw coefficients differ. No charge-six odd input is used.

**Limits.** This model changes the compactification and the integration weights. The first ratio zero applies before gravitational conversion. Matching the ratio of sectors cannot decide the scalar or prove an interacting answer of 12. The earlier untwisted $Sp(1)$ calculation gave $-18$ at charge one, while the relative $SU(2)$ series gives $-6$ and the raw invariant gives 0. It involves a nonabelian stabilizer. Extending the torus argument to that case is a separate problem.

Run `python3 -I research/interacting/nullcone/check.py` from the root. The [output](checks.txt) covers all weight supports, the two torsors on each axis, the low-order assembly and the comparison with the independently expanded spatial vector.
