# A cohomological calculation of the temporal trace through charge five

For nonzero flux, an explicit lift of duality to K3 BPS cohomology gives compact rank-four traces **0, 24, 49,152** at charges 3, 4, 5 in both parities. The nonprimitive charge-five calculation is sensitive to how duality acts on a Lie bracket. Intersection cohomology alone gives $87078$. Preserving brackets gives $125004$. **Reversing brackets gives $49152$**, matching the primitive trace in every cohomological degree.

Combining this lift with [the independent prescription for separating clusters](../continuum/README.md) gives the relative temporal even coefficients **168 and 77760**. This computes a candidate interacting trace on specified state spaces. Identifying those spaces, the lift and the continuum prescription with the six-dimensional index is additional physics. No modular transformation law or free permutation formula is used to obtain the compact traces.

## 1. Moduli spaces and the meaning of duality

Use ordinary projective K3 surfaces $S$ with $\operatorname{Pic}(S)=\mathbb Z\xi$, $\xi$ ample and primitive. One may take $\xi^2=4$ for even flux and $2$ for odd. These are algebraic representatives. Extending the result to a fixed K3 with arbitrary Brauer twists requires deformation invariance of the twined prescription. Use a generic polarization. Set
$$
  v=(4,2\xi,4-k+\xi^2/2),\qquad v^2=8(k-4),\qquad
  g=e^\xi D_S,\qquad D_S(r,c,s)=(r,-c,s).
$$
The isometry $g$ fixes $v$ and on bundles describes $E\mapsto E^\vee\otimes\mathcal O_S(\xi)$. The divisibility of $v$ is two precisely when $k\equiv\xi^2/2\pmod 2$. Write $w=v/2$ in these cases.

| Charge | Nonzero even | Odd |
| --- | --- | --- |
| 3 | Primitive, empty | $w^2=-2$, one polystable point |
| 4 | $w^2=0$, $\operatorname{Sym}^2 M_w$ | Primitive isotropic, K3 |
| 5 | Primitive, $K3^{[5]}$ type | $w^2=2$, singular O'Grady moduli space |

See [Kaledin, Lehn and Sorger, introduction](https://arxiv.org/pdf/math/0504202#page=2). This corrects two statements in the [earlier fixed-point test](../../2026-12-20-twisted-trace/README.md). The bound $v^2\ge-2$ holds for a stable sheaf by Riemann–Roch and simplicity. It allows $F\oplus F$ with $v(F)^2=-2$ as a semistable object of square $-8$. The nonprimitive spaces in the table have different geometry from the primitive ones.

Dualization on bundles need not give an automorphism of the compact Gieseker space. If $E$ is torsion-free with defect of length $d$, its sheaf dual is the dual of its hull, which loses $d$ units of charge. The derived dual preserves the required vector after tensoring but can leave the sheaf category. The primitive operator used below is a **cohomological correspondence**. The argument does not justify the separate boundary subtractions in the [stable-growth model](../../2026-12-18-stable-growth/stable-growth.md).

## 2. The primitive calculation

For a smooth primitive moduli space $M$ of dimension $2n>2$, take Markman's monodromy operator
$$
  P(g)=D_M\gamma(g),\qquad D_M|_{H^{2i}}=(-1)^i .
$$
Here $g$ reverses orientation on a positive four-plane. See [Markman, (14)](https://arxiv.org/pdf/math/0305042#page=8) and [Example 2.6](https://arxiv.org/pdf/math/0305042#page=18). On $H^2$ this is $-g|_{v^\perp}$. For either rank $r=2,4$, with $c_1=r\xi/2$, the rational isometry
$$
  C=\operatorname{diag}(1/r,1,r)\,e^{-\xi/2}
$$
sends the vector to $(1,0,1-n)$ and conjugates $g$ to $D_S$. The graded operator $\gamma(C)$ transports the calculation to $S^{[n]}$ by [Oberdieck, Theorem 2.4](https://arxiv.org/pdf/2201.03833#page=5). One can use Markman's topological universal class when a fine universal family is unavailable. Equivalently, first identify the primitive vector integrally with the Hilbert vector, then conjugate in the complex stabilizer using [Markman, Lemma 4.11](https://arxiv.org/pdf/math/0305042#page=38).

On a Nakajima creation operator $q_m(\alpha)$ with $\alpha\in H^{2j}(S)$, the surface action $\gamma(D_S)$ contributes $(-1)^j$ by [Oberdieck, §1.3, Property 3](https://arxiv.org/pdf/2102.11622#page=10). The degree sign contributes $(-1)^{m-1+j}$. Thus each creation has sign $(-1)^{m-1}$ independently of the label. All cohomology is even, giving
$$
 L(n)=[x^n]\prod_{m\ge1}\big(1-(-1)^{m-1}x^m\big)^{-24}
 =[x^n]\prod_{m\ \mathrm{odd}}(1+x^m)^{24}.
$$
The second equality uses $\prod_m(1+x^{2m})^{-1}=\prod_{m\ \mathrm{odd}}(1-x^{2m})$. At $n=1$ the action $-g$ on $v^\perp/\mathbb Zv$ is the identity, and we fix the unit and point. A spherical point has trace $+1$. Hence $L(0),\ldots,L(5)$ are $1,24,276,2048,11202,49152$. In particular, the even charge-five value is a trace on cohomology of dimension $176256$.

## 3. Even charge four and the diagonal contribution

Here $M_w$ is a K3 surface of rank-two bundles. Rank one Picard group and primitive first Chern class force slope stability in rank two, and a defect would lower the hull square by at least four. Duality fixes each bundle by its determinant pairing. The coarse space $\operatorname{Sym}^2 M_w$ has Euler number $300$. The primitive generator of the BPS Lie algebra at $2w$ is supported on the small diagonal, with cohomology $H^*(M_w)$ up to even shift [Davison, Hennecart and Schlegel Mejia, Theorem 6.6](https://arxiv.org/pdf/2303.12592#page=29). The bracket of two generators on this isotropic ray vanishes.

Here is a direct sign check using the trace on stacks. Write $z$ for the class of an affine line in compact-support weight polynomials. On $B\mathbb G_m$, inversion gives $T=z^{-1}\sum_{j\ge0}(-z^{-1})^j=1/(z+1)$ by Poincaré duality. Over $2F$ the two strata give
$$
 \underbrace{\frac{1}{z(z+1)(z^2-1)}}_{BGL_2}
 +\underbrace{(1+z)T/z}_{\text{nonsplit extensions}}
 =T+\frac12\left(T^2+\frac1{z^2-1}\right).
$$
Indeed inverse transpose takes $c_i$ to $(-1)^i c_i$. Nonzero self-extensions up to scaling form $\mathbb P\operatorname{Ext}^1(F,F)=\mathbb P^1$. Dualizing and using $F\cong F^\vee(\xi)$ induces a projective linear map, hence acts trivially on its cohomology. The stabilizer is $\mathbb G_m\times\mathbb G_a$. Duality inverts the scalar and any automorphism of the additive factor acts trivially on its compact-support orientation. These computations also apply to the corresponding gerbes by rational cohomology, using the scalar band and the complex orientation.

The parenthesis is the trace on the symmetric square of the single stabilizer, including the exchange term. The remaining $+T$ gives the positive lift on the diagonal. Over distinct points there are no extensions by Riemann–Roch. Globally one gets the symmetric square of $H^*(M_w)$ with its scalar factors plus a copy of the diagonal with one scalar. This can also be seen by descending the ordered distinct-pair calculation by the transposition. In the spherical case at odd charge three only the split stratum remains. With virtual factor $z^{-v^2/2}$ the identity is
$$
 z^4\operatorname{Tr}_c(BGL_2)=\tfrac12\left((zT)^2+z^2/(z^2-1)\right).
$$
There is no rank-four BPS generator there.

For a **regulated** trace discard the entire exchange term before taking $z\to1$ and divide out one scalar $T$. For single-particle trace $a$, the retained symmetric product gives $a^2 T/2\to a^2/4$. This gives $1/4$ at odd charge three and $24+24^2/4=168$ at even charge four. Equivalently use a centered scalar oscillator with weight $e^{-\epsilon(j+1/2)}$ and sign $(-1)^j$, after separating the finite internal trace. Its character is $1/(2\cosh(\epsilon/2))$. The exchange term has character $1/(2\sinh\epsilon)$ and no constant term after division by the centered scalar. This prescription matches the vanishing swap in the continuum calculation. A finite part of an uncentered weight polynomial need not give this answer. The ordinary K3 rational multicover would instead give $24+24/4=30$ for the isotropic vector, by [Thomas, Theorem 1](https://arxiv.org/pdf/2403.12741#page=1).

## 4. Odd charge five by the O'Grady resolution

Write $X=M_{2w}$, $Y=M_w$ of $K3^{[2]}$ type and $Z\to X$ for the symplectic resolution. For $\xi^2=4m+2$, $w=(2,\xi,m)$ and $-g|_{w^\perp}$ is the reflection in $(2,\xi,m+1)$ of square $-2$. It has one negative eigenline.

**Transport.** Use the paths of polarized moduli spaces and additive Fourier–Mukai isomorphisms in [Onorati, Perego and Rapagnetta, §§2.2–2.4](https://arxiv.org/pdf/2309.10397#page=22). Their [Propositions 2.40 and 4.4](https://arxiv.org/pdf/2309.10397#page=41) realize every Mukai stabilizer element, including $g$, with the orientation sign on $H^2$. The action on $H^2(Y)$ is the same by their [Theorem 4.14](https://arxiv.org/pdf/2309.10397#page=48). Consider actual words in these transports to track higher degrees. Each preserves the singular strata and lifts to the blowup of the reduced singular locus, since the families are locally trivial. On the singular locus $\operatorname{Sym}^2 Y$ the transport is induced from $Y$ because direct sum commutes with families and with each additive transform. The exceptional class is fixed.

The canonical semismall decomposition of [de Cataldo, Rapagnetta and Saccà, Lemma 4.1.3](https://arxiv.org/pdf/1905.03217#page=23) gives, with Tate twists suppressed,
$$
 H^i(Z)=IH^i(X)\oplus H^{i-2}(\operatorname{Sym}^2 Y)\oplus H^{i-6}(Y).
$$
The splitting by supports is preserved by the transports. Each exceptional top-fibre system has a single generator given by the fundamental class, preserved in complex families. Since $Y$ has only even cohomology, the middle summand is the ordinary symmetric square of $H^*(Y)$ with the indicated shift.

**Fixing a possible sign on $Z$.** Put $V=H^2(Y,\mathbb C)$, $U=H^2(Z,\mathbb C)=V\oplus\mathbf1$ and $W=U\oplus\mathbf1^{\oplus2}$, adjoining the two grading lines. By the [Green–Kim–Laza–Robles decomposition, Corollary 3.29](https://arxiv.org/pdf/1906.03432#page=24), $H^*(Z)$ consists of the harmonic fifth symmetric power of $W$ and the traceless Schur representation of shape $(2,2)$. Transport acts by the natural orthogonal action on the first because it preserves the unit and cup product. On the second it could a priori differ by a character. Indeed transport conjugates the LLV Lie algebra via its action on $U$ and the identity on the grading lines, since cup product and the unique Lefschetz lowering operators are transported. Schur's lemma leaves a scalar on each irreducible summand.

We can determine this scalar at the reflection. In degree six the first summand gives $\operatorname{Sym}^3 U$. The second gives $\operatorname{Sym}^2_0 U$ up to that character, as seen in grading $-2$ (weight $i-5$ on $H^{2i}$) of $\operatorname{Sym}^2(\wedge^2 W)-\wedge^4 W-\operatorname{Sym}^2 W$. The semismall splitting requires **two** copies of $\operatorname{Sym}^2_0 V$ from
$$
 H^4(\operatorname{Sym}^2Y)=H^4(Y)\oplus\operatorname{Sym}^2 H^2(Y)
 =2\operatorname{Sym}^2 V.
$$
Here the cup product $\operatorname{Sym}^2 H^2(Y)\to H^4(Y)$ is an isomorphism for $K3^{[2]}$ type. Injectivity follows from the Fujiki relation and both dimensions are $276$. The image on $V$ is $O^+(V_{\mathbb Z})$ by the cited propositions and $w^2=2$, hence Zariski dense in $O(V)$. Restricting $\operatorname{Sym}^3(V\oplus\mathbf1)$ supplies only one copy of $\operatorname{Sym}^2_0 V$. Restricting $\operatorname{Sym}^2_0(V\oplus\mathbf1)$ supplies the other. Thus this last copy, even after the scalar twist, must be isomorphic to the untwisted representation. Indeed $\operatorname{Sym}^2_0 V$ is irreducible by density and all remaining constituents of $\operatorname{Sym}^2_0 U$ have smaller dimension. The trace on the untwisted copy at our reflection is $(21^2+23)/2-1=231$, which is nonzero. Hence the scalar at this element must be $+1$. This proves the claimed action without assuming that arbitrary monodromy on a smooth O'Grady tenfold is determined by degree two.

**The bracket.** Use the BPS Lie algebra description in [Davison, Hennecart and Schlegel Mejia, §§1.2 and 1.4](https://arxiv.org/pdf/2303.12592#page=5), specialized to positive-square K3 classes as in [Davison et al., (1.2)](https://arxiv.org/pdf/2607.01355#page=3). In charge $2w$, after centering degrees, this gives
$$
 \mathrm{BPS}_{2w}=IH^*(X)\oplus\wedge^2 H^*(Y).
$$
Take transport on the intersection-cohomology generators. Extend contravariant transforms by $P[a,b]=[Pb,Pa]$, as suggested by interchanging subobject and quotient. The orientation-reversing $g$ has an odd number of contravariant factors. The bracket summand thus carries **minus** the ordinary exterior-square action. This defines a lift on the free Lie algebra. Identifying this prescription with a functorial physical action on vanishing cycles would require an equivariance argument.

There is a local sign check. Over two distinct stable factors of class $w$, keep the labels in order at the target. Contravariance exchanges the two families of nonsplit extensions, each with projectivized $\operatorname{Ext}^1$ equal to $\mathbb P^1$. Their combined trace vanishes. The split stabilizer contributes $T^2$. Removing the product of the two virtual singles leaves
$$
 z^{-4}T^2-z^{-2}T^2=z^{-4}T-z^{-3}T.
$$
The two terms have the shifts of the intersection complex (transverse $A_1$ singularity, rationally smooth) and the bracket on the codimension-two stratum. The relative sign agrees with reversal.

| Space | Dimension | Transport trace |
| --- | ---: | ---: |
| $H^*(Z)$ | 176904 | 125604 |
| $\operatorname{Sym}^2 H^*(Y)$ | 52650 | 38250 |
| $H^*(Y)$ | 324 | 276 |
| $IH^*(X)$ | 123930 | 87078 |
| $\wedge^2 H^*(Y)$ before bracket reversal | 52326 | 37926 |
| $\mathrm{BPS}_{2w}$ with reversal | 176256 | **49152** |

**Graded identity.** Give degree $2i$ on a complex $2n$-fold weight $t^{i-n}$. Let $A$ be the list $t^{-1},1^{\times22},t$ and let $h_j$ denote the complete symmetric polynomial on $A$. For the reflection, $W$ has the list $A,+1,-1$, while $Y$ has character $y=h_2-h_1$ by the two Nakajima partitions. The harmonic fifth has character $h_5$ after the trace subtraction. The traceless $(2,2)$ character is $h_2^2+h_2-h_1 h_3-h_1^2$ by the two-row Schur formula and subtraction of $\operatorname{Sym}^2 W$. Thus
$$
 \operatorname{Tr}_t\mathrm{BPS}_{2w}
 =\operatorname{Tr}_t H^*(Z)-y^2-y
 =h_5-h_1 h_3+2h_1h_2-2h_1^2+h_1.
$$
The right side is exactly the seven partitions of five with a sign $(-1)^{m-1}$ for each part $m$. Its coefficients through the middle are $1,21,212,1393,6639,32620$, followed by the reversed first five. This verifies the primitive character in all degrees for this lift.

## 5. From compact traces to the relative vector

For separating rank-two clusters let $a,b$ be their Hilbert indices $1+w_i^2/2$. Conservation of charge gives $a+b=2(k-3)$. Each index is odd for even flux and even for odd flux. Include **all** ordered splittings with weight $1/4$, even when the two reduced Hilbert polynomials differ. This is an assumption about separated clusters. A single Gieseker stack cannot produce these unequal-polynomial terms.

| Contribution in charge order $3,4,5$ | Even | Odd |
| --- | --- | --- |
| Compact rank four | $0,24,49152$ | $0,24,49152$ |
| $\tfrac14\sum_{a,b} L(a)L(b)$ | $0,144,24576$ | $1/4,138,24645$ |
| Sum | $0,168,73728$ | $1/4,162,73797$ |
| Divide by the reflected center $qh=1-24q+276q^2+\cdots$ | $0,168,77760$ | $1/4,168,77760$ |

This yields $[q]R=672$ and $[q^2]R=311040$ for $R=T_e/(T_o-T_e)$. Neither scalar normalization nor any hypothesis on the spatial spectrum entered the ratio. The calculation does not extend the imprimitive character identity past charge five.

Run `python3 -I research/interacting/geometry/check.py` from the repository root. The [recorded output](check.txt) checks the characters degree by degree, samples the rational identities and assembles the two vectors. The transport, representation arguments and physical hypotheses are outside the script.
