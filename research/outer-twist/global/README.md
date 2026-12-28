# A pair of relative K3 traces and a normalization-free test

## Scope

This is a **conditional construction**. We evaluate an explicit free permutation model of the relative $A_3$ theory. We assume that both cycles use the same regulated Ramond prescription, and take the ordinary Fourier pairing between flux bases. These assumptions are substantial. In particular a free trace omits a possible contribution from interacting strings or the boundary of the noncompact branch. The algebra below does not equate this model with the interacting $(2,0)$ theory or the Vafa–Witten invariant.

Write $q=e^{2\pi i\tau}$ and $W\tau=-1/(2\tau)$. In the temporal chart the diagram automorphism is inserted in the trace. In the spatial chart it is the boundary condition around the string. Geometric torus moduli are $\tau$ and $2\tau$ respectively, so exchanging cycles gives $W$. We use the reduced **weight-zero** convention in both charts. The labels $0,e,o$ denote zero flux and one individual nonzero even or odd flux, with parity $Q(v)=L^2/2\bmod 2$ for an integral lift $L$ of $v\in H^2(K3,\mathbb Z_2)$. Global gauge-group volume factors are omitted.

## 1. Temporal trace with a specified lift

Set
$$
 h=\frac{\eta(\tau)^{24}}{\eta(2\tau)^{24}}
   =q^{-1}\prod_{m\ge1}(1+q^m)^{-24},
 \qquad P_d=\frac1d\sum_{b=0}^{d-1}h((\tau+b)/d),
 \qquad P_2^-=\frac{h(\tau/2)-h((\tau+1)/2)}2.
$$

The [microscopic calculation](../microscopic/README.md) gives the following model rules for the trace. They make the result reproducible without fitting any $Sp(2)$ coefficient.

* Use four copies with the negative lift of the outer action, average over commuting permutations, and divide out the diagonal copy. A connected orbit has $a$ spatial cycles of length $d$ sewn in time and return translation $b\bmod d$. Its automorphism factor is $1/(ad)$. Retain odd $a$ only. An even $a$ leaves invariant right fermion zero modes in this prescription.
* On each surviving orbit take the left determinant $h((a\tau+b)/d)$ and the right and noncompact zero-mode factor $1/2$. Remove the common copy by $2/h$. Use the sign $(-1)^{d-1}$ on a joined cycle. One way to implement the sign is the mixed cocycle $c((g,i),(s,j))=\operatorname{sgn}(g)^j$ on $S_4\times\mathbb Z_2$. The choice extends the two-sheet calibration by a rank-compatible character. The existence of a cocycle alone does not select a physical lift.
* For $v\ne0$, the fixed momentum condition requires even $d$. For $d=2$ the return translation has relative sign $(-1)^{bQ(v)}$, up to an overall $(-1)^{Q(v)}$ on the cycle which squares to one in the $2+2$ term. The $d=4$ phase is one. Identical connected orbits have the usual factorial divisor.

The single four-cycle gives $-P_4/h$. The pair of two-cycles gives $(P_2^{\pm})^2/(4h)$, with $P_2^+=P_2$. At zero flux one may also have four singletons, one pair and two singletons, a triple and a singleton, or three singletons sewn in time and one separate singleton. Their coefficients follow by multiplying the factors above. Thus the temporal vector is
$$
 f_e=\frac{-P_4+P_2^2/4}{h},\qquad
 f_o=\frac{-P_4+(P_2^-)^2/4}{h},\qquad
 f_0=f_e+\frac{h^3}{192}-\frac{h P_2}8+\frac{P_3}2+\frac{h(3\tau)}6 .
$$

The entire parity dependence is in one term. Write $x=q^{1/2}$. In the product of the determinants at $x$ and $-x$, the even factors give $\prod_m(1+q^m)^2$ and the odd factors give $\prod_{m\text{ odd}}(1-q^m)=\prod_m(1+q^m)^{-1}$ inside the power $-24$. The two vacuum factors have opposite signs. Hence
$$
 h(\tau/2)h((\tau+1)/2)=-h(\tau),\qquad
 \boxed{f_o-f_e=1/4}.
$$
This identity uses neither four-dimensional modular fitting nor a symmetric eta normalization.

## 2. Exact reduction and exchange of torus cycles

The following identities are exact.
$$
 P_2=-24-2048/h,\quad P_4=-24+2048P_2/h,\quad
 h(3\tau)+3P_3=h^3+72h^2+900h.
$$

To prove them, $h=\Delta(\tau)/\Delta(2\tau)$ is modular for $\Gamma_0(2)$, regular and nonzero in the upper half-plane, with a simple pole at infinity and a simple zero at the other cusp by $h(W\tau)=4096/h(\tau)$. The operator $U_2$ preserves this level. $P_2=U_2 h$ has constant $-24$ at infinity. At the other cusp its two summands before averaging are $4096/h(2\tau)$ and $h(\tau-1/2)$, using $z\mapsto z/(2z+1)$ for the second. Thus the only principal part is $-q^{-1}/2$ there. Subtracting the indicated expression leaves a holomorphic function on the compact modular curve, zero at infinity. The product identity gives $U_2(1/h)=-P_2/h$ and hence $P_4$. At 3 the weight-zero Hecke sum $3T_3 h=h(3\tau)+3P_3$ commutes with the Fricke involution since 3 is prime to the level. It is regular at zero. Matching the principal part $q^{-3}$ and constant $-96$ at infinity proves the third identity by the same argument.

The result and its spatial transform $g(\tau)=M f(W\tau)$ are
$$
 M=\frac1{2048}
 \begin{pmatrix}1&2098175&2096128\\1&1023&-1024\\1&-1025&1024\end{pmatrix},
 \qquad M^2=1,
$$

| Block | Temporal $f$ | Spatial $g$ |
| --- | --- | --- |
| $e$ | $168/h+73728/h^2+5242880/h^3$ | $306/h+98304/h^2+5767168/h^3$ |
| $o-e$ | $1/4$ | $1/4$ |
| $0-e$ | $11h^3/64+12h^2+153h+256$ | $5h^3/32+9h^2+84h+256$ |
| $q^3$ times the zero sector through charge 3 | $11/64-3q/8+261q^2/16-143q^3$ | $5/32-9q/4+411q^2/8-938q^3$ |

For the matrix, sum the kernel $(-1)^{(u,v)}/2^{11}$ over the three input orbits. The Gauss sum of $(-1)^{Q(v)+(u,v)}$ is $2^{11}(-1)^{Q(u)}$ on the split K3 quadratic space. In particular the difference of the last two rows, in the order odd minus even, preserves the difference. This step **relates two vectors**. Identifying them would add a constraint which these formulas violate.

## 3. A comparison which survives any common scalar

For each chart use
$$
 R=\frac{Z_e}{Z_o-Z_e}.
$$
It cancels any nonzero common meromorphic scalar, including a vacuum shift or an arbitrary series of gravitational corrections. For $Z_e=q^{3-s}(e_4q+e_5q^2+\cdots)$ and $Z_o-Z_e=q^{3-s}(\kappa+D_4q+\cdots)$,
$$
 [q]R=e_4/\kappa,\qquad [q^2]R=(e_5-e_4D_4/\kappa)/\kappa.
$$

| Input | $[q]R$ | $[q^2]R$ |
| --- | ---: | ---: |
| Temporal | 672 | 311040 |
| Spatial | 1224 | 422592 |
| [Audited rule, node weight one](../../2026-12-20-count-audit/README.md) | 1224 | 307392 |
| [Earlier double weight at the node](../../2026-12-17-charge5-even/scripts/charge5_even.out.txt) | 1224 | 312000 |

Both geometric rows use $\kappa=1/4$, $e_4=306$, $D_4=348-306=42$. Their $e_5$ values are $128256$ and $129408$. The number 24 in the charge-four denominator argument is the **step** in the allowed ratios $D_4/\kappa$ when $D_4\in6\mathbb Z$. The audited ratio itself is $168$.

Even the better matching spatial vector cannot be turned into the audited series by changing a common scalar. Fitting its $D_4=42$ would require $e_5=105648+168\cdot306=157056$, an excess of $28800$ over the audited count. This test assumes the same instanton grading and flux basis. It leaves open a correction that depends on flux or mixes sectors.

## 4. Where the 12 would enter

Allow a weight $-12$ factor proportional to $\eta(\tau)^{-p}\eta(2\tau)^{p-24}$ on one chart. Eta inversion exchanges $p$ and $24-p$ up to constants. With leading constants scaled out, the first two difference coefficients become $1/4,p/4$ and the zero-sector shift becomes $4+(24-p)/24$. In particular

| $p$ | Shift | $D_4/D_3$ | Spatial zero-sector charge 3 |
| ---: | ---: | ---: | ---: |
| 0 | 5 | 0 | $-992$ |
| 12 | $9/2$ | 12 | $-1789/4$ |
| 24 | 4 | 24 | $66$ |

The last column uses the spatial vector with the stated exponent on that chart. Its partner uses $24-p$. The symmetric choice gives $1029/8$ for the temporal zero-sector charge 3. All are **model values**. The earlier $119/4$ used different low-charge input. The [two-cusp calculation](../flux/README.md) recovers that conditional implication even without a shared zero sector. It cannot be inferred from constancy of the relative difference alone.

Within this family, requiring the same shift on both charts selects 12. More generally if the ratio of a proposed scalar to the symmetric one is a modular function of trivial character, regular on the upper half-plane and bounded at both cusps, that ratio is constant by compactness. The required cusp growth and multiplier must be justified physically. See the [anomaly, oscillator and conversion calculation](../oscillators/README.md) and [Wu, §4](https://arxiv.org/pdf/0802.2047#page=8).

Run `python3 -I research/outer-twist/global/check.py` from the project root. The [output](checks.txt) verifies both projections separately, the exact identities through $q^{20}$, the involution, the scalar examples and the comparison. The argument above establishes the identities to all orders under the model assumptions.
