# What the continuum can fix in the temporal K3 trace

**Conditional result.** Allow arbitrary interacting bound states in ranks three and four. If the continuum consists of freely separating clusters with the prescription below, its entire odd-minus-even contribution is $1/4$. The remaining temporal difference has even integral coefficients for an honest order-two insertion. This gives a first ratio **congruent to 12 modulo 8** with Wu's scalar, without using modularity. It does not force exactly 12.

The same prescription determines all three temporal zero-flux pole coefficients. With holomorphic Fourier exchange and gaps this fixes the positive powers in both **spatial** nonzero-flux series, including the charge-five discrepancy of 28800, without assigning an oscillator character to any rank-three or rank-four bound state.

## Which index and which assumptions?

Use the [relative conventions](../../outer-twist/global/README.md). Temporal and spatial traces are $T_v,S_v$, and charge $k$ occurs at $q^{k-3}$ for total rank four. The flux is zero, nonzero even or odd, one class at a time. A *cluster* is a normalizable internal state of a group of branes, with its center free. The bulk trace includes continuum contributions from relative motions of several clusters. A count of normalizable states alone would drop them.

1. **Ordinary spectrum.** For rank $r$, first Chern class $c$ and $k=c_2-(r-1)c^2/(2r)$, the Mukai vector $w=(r,c,r+c^2/2-c_2)$ has square $c^2-2rw_4=2r(k-r)$. Write $G=\eta(\tau)^{-24}$ and $g_j=[q^j]G$, zero for $j<-1$. Use $g_{r(k-r)}$ for the ordinary single-cluster index including the center oscillators, graded at $q^{k-r}$. Remove the center by division by $G$ at fixed diagonal momentum. Assume the *states* are absent below the level bound $r(k-r)\ge-1$, including at threshold. This last statement is stronger than a vanishing index.
2. **Asymptotic prescription.** At each grade, suppose the entire bulk correction is obtained by free relative motion of separated clusters, averaged over permutations of equal ranks, with the cluster centers contributing free tensor oscillators. Include no other noncompact ends, scattering corrections or phases coupling separate clusters. A fixed relative direction gives zero by unsaturated fermions. On the other directions use the reflected heat kernel with the positive zero-mode lift. For ordinary and twined traces use the same physical Hilbert space of bound states.
3. **Lift.** Reflection acts by negation on centers, with the fixed-total-momentum shift below. On the relative $A_1$ sector take its inner action to be trivial, allowing an overall sign per fixed flux that squares away in a pair. At zero flux use the positive sign. On higher relative bound sectors assume an involution preserving the grading and fermion parity. Its eigenvalues remain unknown.

[Vafa, pp. 4–7](https://arxiv.org/pdf/hep-th/9512078#page=5) gives the heterotic level and discusses the threshold problem. [Thomas, Theorem 1](https://arxiv.org/pdf/2403.12741#page=1) at the numerical specialization gives $\sum_{d\mid w}g_{w^2/(2d^2)}/d^2$ for the ordinary sheaf invariant (using the opposite square convention to Thomas). Equating the $d=1$ summand with the physical single-cluster index is an input. There is a useful ordinary check. On $d$ equal clusters only a single $d$-cycle leaves no invariant relative direction. Its permutation weight is $1/d$ and its relative determinant is $\prod_{j=1}^{d-1}(1-e^{2\pi i j/d})=d$. The cycle evaluates the internally graded trace at $q^d$, including one center oscillator factor $G(q^d)$. Before dividing out the common $G(q)$ this reproduces exactly the $1/d^2$ term for charge $w/d$.

[Lee and Yi, §§3–4](https://arxiv.org/pdf/1702.01749#page=9) obtain the determinant in supersymmetric quantum mechanics and discuss partial bound states. Their [equations (4.7)–(4.11)](https://arxiv.org/pdf/1702.01749#page=17) support the parity insertion on the Cartan sector. Their [§4.3](https://arxiv.org/pdf/1702.01749#page=21) gives a particularly useful check. In pure $O(2)$ quantum mechanics with eight supercharges the disconnected-sector trace is $1/2$ at unit fugacities. Averaging gives $1/4$ and the normalizable index vanishes. None of these results establishes the free asymptotic prescription for interacting M5 branes on K3.

## Two rank-two clusters give the full continuum difference

For a temporal cycle of $a$ equal-rank clusters let $P_a$ denote its permutation matrix. The insertion acts by $-P_a$ on the center labels. An even cycle has an invariant relative direction. An odd cycle contributes $1/\det(1+P_a)=1/2$ from the five real bosons and four complex fermions, and $h(q^a)$ from the left oscillators, where
$$
h(q)=G(q^2)/G(q)=q^{-1}\prod_{j\ge1}(1+q^j)^{-24}.
$$
Divide by $h/2$ once for the common center. With total momentum $2L$ the rank-$r$ momentum transforms as $p\mapsto -p+rL$. On an odd cycle this forces $p=rL/2$, so nonzero $L\bmod 2$ allows only ranks two and four. The relative lattice energy vanishes at these fixed momenta.

Let $J_e,J_o$ be the rank-two relative single-cluster indices. The ordinary [K3 rank-two formulas](https://arxiv.org/pdf/hep-th/9802168#page=12) give
$$
J_{e,o}=\frac{G(\sqrt q)\ \pm\ G(-\sqrt q)}{2G(q)}.
$$
At zero flux the extra $G(q^2)/4$ is the two-singleton continuum. Thus $J_0=J_e$. Write $B_{r,v}$ for a relative bound-state trace with the insertion. For $v=e,o$ the pair contributes
$$
T_v=B_{4,v}+C_v,\qquad C_v=\frac{h}{4}J_v^2 .
$$
The $1/4$ contains the $1/2!$ average and one relative determinant. The swap vanishes. As $G(\sqrt q)G(-\sqrt q)=-G(q)^3/G(q^2)$ by separating the even and odd factors,
$$
C_o-C_e=\tfrac14,\qquad C_e=144q+28032q^2+O(q^3).
$$

Both untwined rank-four **single-cluster** series coincide since $k$ is integral in both classes and $w^2=8(k-4)$. Their common first relative term is $24q$. In each finite graded supervector space inserting an involution changes the index by twice an integer. Thus
$$
T_o-T_e=\tfrac14+B_{4,o}-B_{4,e}\ \in\ \tfrac14+2q\mathbb Z[[q]].
$$
In particular, multiplying by a common scalar with first ratio $p$ gives the first ratio $p+8m$ for some integer $m$. This excludes 24 and 168 at $p=12$. A projective lift or a continuum outside the prescription can invalidate this test. If the first grade really has 24 states with no cancelling pairs, then $[q]T_e\in[120,168]$ and $[q]\big(T_e/(T_o-T_e)\big)$ lies in $[480,672]$. The bounds concern the temporal chart only.

## The zero-flux poles determine the other chart

At zero flux the rank-$r>1$ relative bound series starts at $q$ or later. Put $b=[q]B_{3,0}$. Through charge three the full list is

| Partition | Contribution | Coefficients at charges 0 through 3 |
|---|---|---|
| $1+1+1+1$ | $h^3/192+h(q^3)/6$ | $11/64,-3/8,213/16,-315$ |
| $2+1+1$ | $h^2J_0/8$ | $0,0,3,184$ |
| $3+1$ | $hB_{3,0}/2$ | $0,0,0,b/2$ |
| $2+2$ and $4$ | $hJ_0^2/4+B_{4,0}$ | all zero |

Four singletons admit the identity and eight three-cycles, giving $1/(24\cdot 8)$ and $8/(24\cdot 2)$. In $2+1+1$ only the identity on the singletons survives, giving $1/(2!\cdot4)$. Here $J_0=24q+2624q^2+\cdots$. Thus
$$
T_0=\tfrac{11}{64}q^{-3}-\tfrac38q^{-2}+\tfrac{261}{16}q^{-1}-131+b/2+O(q).
$$

Now impose [plain Fourier exchange](../../outer-twist/flux/README.md) at weight zero, integral powers, holomorphy in the upper half-plane, meromorphic cusps, and no negative powers in either nonzero-flux series in either chart. The difference is then constant $1/4$ by compactness. Set $W\tau=-1/(2\tau)$, $u=1/h$ and $a=[q^0]S_e$. The even row gives
$$
T_0-T_e=256+2048 S_e(W\tau).
$$
This is a polynomial in $h$ of degree at most three, regular at $h=0$. Matching the temporal poles gives
$$
T_0-T_e=\tfrac{11}{64}h^3+12h^2+153h+268+b/2.
$$
Using $h(W\tau)=4096u$ yields
$$
a=(b+24)/4096,\qquad S_e=a+306u+98304u^2+5767168u^3.
$$

If the spatial even term vanishes at charge three, then $b=-24$ and $[q^0]T_0=-143$. The same follows from $|b|\le24$ and $a\in\frac1{64}\mathbb Z$, since then $0\le a\le3/256$. This denominator is an optional hypothesis. In either case $S_e=306q+105648q^2+\cdots$. The ratio $S_e/(S_o-S_e)$ has second coefficient $422592$ even if $a$ is unknown. The [geometric proposal](../../outer-twist/global/README.md) gives $307392$, a difference of $4\cdot28800$. Changing the rank-four bound-state characters alone cannot close this gap under the stated assumptions.

Run `python3 -I research/interacting/continuum/check.py` from the repository root. The script checks the coefficient algebra. Identifying the physical regulator remains open.
