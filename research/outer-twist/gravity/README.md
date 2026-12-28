# Which gravitational factor belongs to the two charts?

**Conditional conclusion.** A common four-dimensional shift at rank two forces the symmetric factor $1/E$ within the paired, zero-free weight $-12$ ansatz. Equality of the two gravitational $T$ phases on K3 alone is weaker. A comparison on nonspin surfaces can recover the exact common shift if the two scalar pole orders lie between 1 and 2. The comparison requires a choice of gravitational normalization that the local six-dimensional calculation leaves open.

## 1. Keep the two reductions separate

Take long roots of squared length two, $q=e^{2\pi i\tau}$ in instanton units, and $F\tau=-1/(2\tau)$. A time insertion has geometric modulus $\tau$. In the spatially twisted chart the same instanton variable corresponds to geometric modulus $2\tau$, since a half KK unit is one instanton. The two orders of reduction give the following **Lie algebras** for $n\ge2$. The subscripts on $C_n$ refer to the five-dimensional discrete theta choice where applicable. The table does not select global forms or four-dimensional discrete theta angles.

| Six-dimensional parent | Cartan signs $(+,-)$ | Time insertion | Space twist |
|---|---:|---|---|
| $A_{2n-1}$ | $(n,n-1)$ | $C_n$ | $B_n$ |
| $D_{n+1}$ | $(n,1)$ | $B_n$ | $(C_n)_0$ |

At $n=2$, $D_3=A_3$. For higher rank, two realizations of a given four-dimensional algebra can involve different parents. The $A_{2n}$ route to $(C_n)_\pi$ has a different momentum convention and is excluded here. See [Duan, Lee, Nahmgoong and Wang, §2.1 and Table 2](https://arxiv.org/pdf/2103.06044#page=10).

Write $\phi(q)=\prod_{j\ge1}(1-q^j)$. The table pairs each neutral local product with the corresponding **free relative K3** oscillator factor.

| Chart | Neutral product $f$ | Relative oscillator factor | Oscillator pole |
|---|---|---|---:|
| $C_n$ | $\phi(q)^{-1}\phi(q^2)^{1-n}$ | $q^{-(2n-1)} f^{24}$ | $2n-1$ |
| $B_n$ | $\phi(q)^{1-n}\phi(q^2)^{-1}$ | $q^{-(n+1)} f^{24}$ | $n+1$ |

Indeed each positive tensor contributes $\eta(\tau)^{-24}$ and each negative one contributes $\eta(\tau)^{24}/\eta(2\tau)^{24}$ in the temporal trace. A spatial twist exchanges the exponents of the two eta functions in instanton units. The products agree with the neutral parts of the [equivariant index (2.15)](https://arxiv.org/pdf/2103.06044#page=14) at $m=\epsilon_+$ and the [blowup factor (3.14)–(3.15)](https://arxiv.org/pdf/2103.06044#page=21). See also the [oscillator calculation](../oscillators/README.md).

## 2. Freedom after the normalized index is fixed

Write $Z_{g,v}=N_g I_{g,v}$, where $Z$ includes the gravitational shift, $I$ is a proposed weight-zero flux index, and $N$ is flux independent. Assume the two normalized K3 zero-flux indices have effective poles exactly as in the table, with nonzero leading coefficients. This is an assumption on the interacting theory. The following argument also works at rank two if the two normalized pole orders are equal to one another but unknown, except that it then gives only the extra shift.

Suppose the two scalars are holomorphic and nowhere zero in the upper half-plane, are meromorphic at the cusps up to leading powers, have constant unitary $T$ multipliers, and are exchanged under $F$ with weight $-12$. Absorb reciprocal constant factors of exchange in their normalizations. Put $E=\eta(\tau)^{12}\eta(2\tau)^{12}$. A representative pair is
$$
 N_C=N_b,\qquad N_B=N_{24-b},\qquad
 N_b=2^{(12-b)/4}\eta(\tau)^{b-24}\eta(2\tau)^{-b}
$$
for real $b$, taking holomorphic logarithms continued from the positive imaginary axis. In the [flux note](../flux/README.md) the temporal chart $A$ from $A_3$ is our $C$ and its eta exponent is $p=24-b$. Eta inversion gives $N_b(F\tau)=(\sqrt2\tau)^{-12}N_{24-b}(\tau)$. The leading powers are $q^{-p_C}$ and $q^{-p_B}$ with
$$
 p_C=1+b/24,\qquad p_B=2-b/24.
$$

**Uniqueness at fixed pole order.** The weight-zero product $N_C N_B E^2$ is zero-free, has a unitary character under $T,F$ and has only one possible cusp divisor on $\Gamma_0(2)^+$. It is constant. Indeed either its absolute value or that of its inverse is bounded at the unique cusp, and the maximum principle on the compactified quotient applies. Hence $p_C+p_B=3$. To see the cusp statement directly, $T$ and $FTF$ generate $\Gamma_0(2)$ projectively and $F$ interchanges its cusps $\infty,0$. Now match $p_C$ by the displayed choice of $b$. The absolute value of $N_C/N_b$ descends for $\Gamma_0(2)$, with finite nonzero limits at both cusps. The same argument gives constancy, and exchange fixes the other scalar. This reasoning requires control at **both** cusps and excludes extra interior divisors.

The resulting shifted series $Z_{g,0}=q^{-s_g}(a_g(0)+O(q))$ have
$$
 s_C=2n+b/24,\qquad s_B=n+3-b/24.
$$
[Wu, (4.8)–(4.14)](https://arxiv.org/pdf/0802.2047#page=8) proposes $b=24(n-1)/n$. Equivalently, ignoring constant factors, each scalar is the $1/n$ power of its free relative oscillator factor. This distributes the added weight proportionally to the numbers of long and short simple roots. The local neutral product fixes those numbers but supplies no operation taking this root. For $n>2$ equality of $s_C$ and $s_B$ is not a requirement on distinct algebras.

At $n=2$, $s_C-s_B=(b-12)/12$. Exact equality gives $b=12$ and $s_C=s_B=9/2$. Equality of $T$ phases gives only $s_C-s_B\in\mathbb Z$. Three choices have $0\le b\le24$.

| $b$ | $(s_C,s_B)$ | Common zero-flux $T$ phase | First ratios of $(N_C,N_B)$ |
|---:|---:|---:|---:|
| 0 | $(4,5)$ | $+1$ | $(24,0)$ |
| 12 | $(9/2,9/2)$ | $-1$ | $(12,12)$ |
| 24 | $(5,4)$ | $+1$ | $(0,24)$ |

Here $0\le b\le24$ means that both eta functions occur with nonnegative powers in the denominator. Neither unitarity nor the local anomaly by itself imposes this bound. The ratios in the table apply to an odd-minus-even difference only when its corresponding normalized difference is a nonzero constant through first order. All these choices leave the **normalized** $T$ laws unchanged. Their two scalar $T$ phases multiply to one, so the paired group relation cannot distinguish them.

## 3. A conditional nonspin test

Let $d(X)=s_C(X)-s_B(X)$ at rank two. Impose two further hypotheses.

1. Each chart uses its own fixed prescription for local gravitational terms across the test manifolds, with $d(X)=A\chi(X)+B\operatorname{sign}(X)$ for constants $A,B$. This is the locality ansatz of [Vafa and Witten, (3.4)–(3.7)](https://arxiv.org/pdf/hep-th/9408074#page=40). It allows a signature term.
2. The two charts of the isomorphic algebra carry the same **shifted four-dimensional** $T$ multiplier on the liftable gauge sector on each test manifold. Compare a genuine zero obstruction to a genuine zero obstruction, using matching instanton units and quadratic refinements, before summing sectors. This compares only the phases of the two anomaly lines. The coefficients may differ. If a partition function vanishes it cannot itself test the multiplier.

For $v=0$ the instanton number is integral even when $TX$ is nonspin, so hypothesis 2 gives $d(X)\in\mathbb Z$. To track possible labeling issues, let $x$ lift the mod-two gauge flux. With the above lengths the nontrivial coweight representatives are $e_1$ in $B_n$ and $(1,\ldots,1)/\sqrt2$ in $C_n$. Thus at rank two the flux part of $T$ is $(-1)^{x^2}$ in both charts by [Wu, (B.4)–(B.5)](https://arxiv.org/pdf/0802.2047#page=12). The Wu identity gives $x^2=x\cdot w_2(TX)\pmod2$. An affine relabeling by $w_2(TX)$ on one side therefore contributes $(-1)^{\int w_2(TX)^2}=(-1)^{\operatorname{sign}(X)}$ to the comparison. We allow this particular sign below. Arbitrary additional background phases, changes of discrete theta theory, or a map to a different flux combination need separate analysis.

**Parity lemma.** On $P=\mathbb{CP}^2$ and $\widetilde P=\operatorname{Bl}_{pt} P$, the pairs $(\chi,\operatorname{sign})$ are $(3,1)$ and $(4,0)$. Linearity gives
$$
 d(K3)=18d(\widetilde P)-16d(P).
$$
The right side is an even integer even if $d(P)$ is half-integral from the affine relabeling. Thus $|d(K3)|\le1$ forces zero. This uses neither an extrapolation of the K3 central charge to the blowup nor a coefficient count on a surface with $b_2^+=1$.

An alternative with $b_2^+>1$ uses a smooth quintic $Y\subset\mathbb{CP}^3$ and its blowup. With $H$ the hyperplane class, $c(TY)=(1+H)^4/(1+5H)=1-H+11H^2$, $\int_Y H^2=5$. Hence $(\chi,\operatorname{sign})=(55,-35)$ and $(56,-36)$ respectively, with $b_2^+=9$. Now
$$
 5d(K3)=10d(\widetilde Y)-8d(Y).
$$
The right side is even with the same allowance for the affine sign. Equality of the $T$ multipliers on K3 gives $d(K3)\in\mathbb Z$, so $d(K3)$ is even again.

**Range of the test.** Without the sign restriction on eta exponents, the complex-surface test still allows $d(K3)=\pm2$. For instance $d(X)=(\chi+\operatorname{sign})/4$ is integral on smooth projective surfaces and gives 2 on K3. If a comparison also holds on the oriented $S^4$, then $d(K3)=36d(S^4)-16d(P)\in4\mathbb Z$. Even the weaker condition $p_C,p_B\ge0$ now suffices since $|d(K3)|\le3$. Conversely, spin tests alone allow $d(X)=\operatorname{sign}(X)/16$ for smooth closed spin $X$, giving an integral phase difference but $d(K3)=-1$. If the shift is assumed proportional to $\chi$ alone, equality on one blowup and its base forces $d(K3)$ divisible by 24 in the absence of the affine sign.

## 4. What a blowup can test

The normalized theta denominator of [Wu, (4.5), (4.12)](https://arxiv.org/pdf/0802.2047#page=7) agrees in its neutral frequencies with the local products above. The full unshifted multiplier in Wu's symmetric, Euler-only prescription has an extra denominator. At rank two and zero exceptional flux it is
$$
 \theta_{\sqrt2\mathbb Z^2}(\tau)
 [\phi(q)\phi(q^2)]^{-3/2}
 =1+\frac{11}{2}q+O(q^2).
$$
Both coroot lattices are isometric to $\sqrt2\mathbb Z^2$, giving four norm-two vectors. The extra $1/2$ prevents interpreting this particular unit-normalized multiplier as a literal integral graded dimension of a separately tensoring Hilbert space. Rational stack weights or a gravitational normalization are still possible. In the same Euler-only extension the endpoint choices add either $\phi(q)^{-1}$ or $\phi(q^2)^{-1}$ to the normalized multiplier and give first coefficients 6 or 5. These endpoints refer to the scalar family here. Wu's footnote 2 illustrates a different asymmetric replacement of the **whole** denominator.

The anomaly polynomial also distinguishes K3 from its blowup. For the parent, the standard twist gives $c_L=r\chi+d_G h^\vee(2\chi+3\operatorname{sign})$ by [Alday, Benini and Tachikawa, (2.13)](https://arxiv.org/pdf/0909.4776#page=5). A blowup changes this by $r-d_Gh^\vee$, equal to $-57$ for $A_3$. The Cartan eta denominator instead adds three units of effective central charge in the temporal chart. They need not agree. A comparison of the two shifted $T$ multipliers needs a global prescription for the regulated index and the four-dimensional counterterms. Neither the equality of Lie algebras nor the equivariant blowup product provides that prescription. The parity lemma identifies one sufficient additional input for the symmetric shift, conditional on the scalar and pole hypotheses above.
