# A two-copy control and low coefficients in the signed Weyl model

The smallest exchange twist has an exact covering description. It checks which torus argument occurs in a gravitational factor. We then compute the first few terms of a conditional model for the $D_{n+1}$ series, where $D_3=A_3$. No $Sp(2)$ coefficient is needed for the two-copy check.

## 1. What the rank-one check fixes

Start with $D_2=A_1\oplus A_1$ and exchange its two independent factors. On an identical pair of sectors, the graded swap in the temporal supertrace gives the single-copy supertrace at $2\tau$. Only equal states contribute, with the Koszul sign of the swap restoring the single-copy fermion sign. A spatial swap joins the two circles into one of twice the length. At geometric modulus $2\tau$ the single-copy answer has argument $\tau$. This is the [ordinary two-sheet covering calculation, §3.8](https://arxiv.org/pdf/1911.05172#page=21). We work at fixed background and use the seed trace on the cover, with its usual regulator and no additional phase.

Let $G(\tau)=\eta(\tau)^{-24}$. In the zero-flux sector the [ordinary K3 result](https://arxiv.org/pdf/hep-th/9802168#page=12) and its relative normalization are
$$
 Z(\tau)=\tfrac14G(2\tau)+\tfrac12\{G(\tau/2)+G((\tau+1)/2)\}
 =q^{-2}(1/4+30q^2+\cdots),
$$
$$
 I(\tau)=Z(\tau)/G(\tau)=q^{-1}(1/4-6q+93q^2+\cdots).
$$
Consequently the relative answers are $I(2\tau)$ in time and $I(\tau)$ in space. To compare to the same raw seed evaluated on the cover one restores $G(2\tau)$ in time and $G(\tau)$ in space. On the spatial side the check at charge two is $93+24(-6)+324/4=30$. On the temporal side the same coefficient occurs at twice the power. The first ratios of the **two scalars** are 0 and 24. The $A_1$ inner action in the [other calibration](../microscopic/README.md) instead uses $G(\tau)$ in time.

This is a calibration of the covering operation. It does not say how to continue a choice of scalar from a product theory to an irreducible one. In the $A_3$ diagram there is both a fixed node and a pair of exchanged nodes. Choosing the geometric mean of the two seed scalars gives Wu's symmetric answer. There is no tensor product decomposition of the three connected nodes that requires this averaging.

## 2. A signed Weyl sum for general rank

Here is a separate model calculation. Assume a free Cartan orbifold with the ordinary signed-permutation action of $W(D_{n+1})$, the [same bulk zero-mode prescription](../microscopic/README.md), and no extra commuting-pair phases beyond the vacuum choices below. The outer coset consists of signed permutations with product of signs $-1$. A cycle is called negative when the product of its own signs is $-1$. We consider zero flux, assume the indicated unique vacuum at vanishing fixed momentum, and normalize the trace by the order of the Weyl group. These assumptions require physical justification for the interacting theory.

A temporal transformation on an invariant subspace contributes only if it has no fixed vector there. Every cycle on that subspace must then be negative. Each negative cycle gives $\det(1-t)=2$ and hence the factor $1/2$ after the fermion and boson zero modes. In the full signed permutation group $B_m$ on $m$ axes, precisely half the sign choices on any cycle are negative. The average weight per cycle is therefore $1/4$. Marking each cycle by $w$ gives the generating function
$$
 \exp\left(\frac{w}{4}\sum_{d\ge1}\frac{z^d}{d}\right)=(1-z)^{-w/4}.
$$
Write $A=(1-z)^{-1/4}$ and $B=(1-z)^{1/4}$.

### Temporal insertion

In this chart the identity spatial holonomy has vacuum exponent $-(n+1)$. Each positive signed cycle of length $d$ raises the vacuum energy by $d-1/d$ and each negative one by $d+1/(2d)$, from summing $6a(1-a)$ over eigenangles $a$. Thus a different spatial holonomy costs at least $3/2$ and cannot affect the first two terms. With the trivial action on the zero-momentum vacuum, the outer temporal coset keeps an odd number of negative cycles. Its average is twice the unrestricted average on that subset. Only a negative singleton contributes to the level-one oscillator trace, with value $-24$. Marking such a singleton and requiring the remaining number of cycles to be even gives
$$
 X^{\rm time}_{n,0}=[z^{n+1}](A-B),\qquad
 X^{\rm time}_{n,1}=-6[z^n](A+B).
$$

### Spatial twist

Here the geometric argument doubles, and so do the energy costs. The minimal outer holonomy flips one axis, giving vacuum exponent $-2(n+1)+3=-(2n-1)$. Its centralizer in $W(D_{n+1})$ is $B_n$. The sign on the flipped axis equals the product of signs on the fixed plane. Take the invariant vacuum. The $q$ excitation on the flipped axis gives 24 times that sign. Since all cycles on the plane must be negative, that sign is $(-1)^{\#\mathrm{cycles}}$. Hence
$$
 X^{\rm space}_{n,0}=[z^n]A,\qquad
 X^{\rm space}_{n,1}=24[z^n]B .
$$

The order-two coefficient admits a further check with an explicit lift. In the same sector a pair of half-mode oscillators contributes $\binom{25}{2}=300$ and the first integer oscillator on the fixed plane contributes $-6zA$ after summing negative singletons. The only other spatial type within two units of the minimum has a single negative two-cycle $r$ and all remaining axes fixed. Its cost relative to the minimum is $2(2+1/4)-3=3/2$. A positive transposition in addition to a flip costs 3, and a negative cycle of length at least three costs more than two above the minimum.

For the two-cycle, the centralizer elements are $(r^j,t)$ on the two-plane and its complement, where $t\in B_{n-1}$ and $(-1)^j$ equals the product of its signs. There are two allowed $j$ modulo four for each $t$. Give the oscillator of lowest positive frequency the eigenvalue $i^j$ and choose the vacuum character $i^{-j}$ with trivial action on the complementary factor before restriction. This is an **extra lift assumption**. The two vacuum terms cancel. At the next half unit in $q$, the product of the two eigenvalues is one and the 24 oscillators give $24z A$. Combining the sectors yields
$$
 X^{\rm space}_{n,2}=[z^n](300+18z)A.
$$

| $n$ | Time $(X_0,X_1)$ | Space $(X_0,X_1,X_2)$ |
| ---: | --- | --- |
| 1 | $(1/4,0)$ | $(1/4,-6,93)$ |
| 2 | $(11/64,-3/8)$ | $(5/32,-9/4,411/8)$ |
| 3 | $(17/128,-3/8)$ | $(15/128,-21/16,1215/32)$ |

The first row agrees with the exchange control. The second agrees with the independent [four-sheet computation](../global/README.md). All entries are **relative**. For instance $-9/4$ becomes $-3/8$ after the symmetric conversion, or $3/2$ after restoring $G(\tau)$. It coincides before conversion with the [numerical self-dual complex proposal](../../../work/bu-charge-investigation.md) at rank two. The latter sequence $24[z^n](1-z)^{3/4}$ gives $-18$ and $-15/16$ at ranks one and three. The agreement at rank two does not extend to the two neighboring ranks.

Run `python3 -I research/outer-twist/rank/check.py` from the project root. The [recorded output](checks.txt) compares the formulas to direct enumeration of signed permutations and the two-cycle centralizer and includes the seed calculation.
