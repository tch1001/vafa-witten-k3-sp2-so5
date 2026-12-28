# Where the spatial model differs from the sheaf rule

**An exact identity of generating functions, conditional on the bundle model.** At nonzero flux the relative spatial trace of [the six-dimensional free model](../../outer-twist/global/README.md) can be expressed using the slope-stable symplectic bundles, unordered distinct rank-two pairs and doubled rank-two objects of the [earlier geometric calculation](../../2026-12-18-stable-growth/stable-growth.md). The extra series supported on a doubled object is independent of the flux and of the dimension of its family. It is

$$
 K(q)=24\sum_{m\ge1}\frac{q^m}{1-q^m}+12\sum_{m\ge1}\frac{q^{2m}}{1-q^{2m}}
 =24q+60q^2+48q^3+96q^4+48q^5+120q^6+\cdots .
$$

The identity supplies a precise target for localization at a repeated summand. It does **not** establish that the local integration over the interacting fields gives these weights. In particular it uses the homogeneous bulk prescription and lift in the [twisted trace](../../outer-twist/microscopic/README.md), the earlier rank-four Lefschetz model and a rank-two zero-flux correction specified below. The derivation does not fit a coefficient of $K$.

## 1. Statement

Set $\phi_j=\prod_{m\ge1}(1-q^{jm})$, $M=\phi_1^{24}\phi_2^{24}$, $E^2=q^3M$, $u=q\phi_2^{24}/\phi_1^{24}$. For an individual nonzero flux $v$, let $g$ run through the nonnegative even integers if $v$ is odd, and the positive odd integers if $v$ is even. Here $2g$ is the complex dimension of the rank-two moduli space. Write
$$
 L(q)=\frac{\phi_2^{48}}{\phi_1^{24}}=\sum_{g\ge0} l_g q^g,
 \qquad Q_v=\sum_{g\text{ allowed}}l_g q^{g+3}.
$$
The number $l_g$ is the model's Euler number for a stable locally free twisted rank-two piece. $Q_v$ records a single piece used twice. Put $S_v$ equal to the series of slope-stable rank-four symplectic bundles in the same model and $P_v$ equal to the series of unordered distinct rank-two pairs. The charge of a pair is $3+(g+h)/2$. The spatial relative component $I^S_v$ obeys

$$
 \boxed{E^2 I^S_v=S_v+P_v+\sum_{g\text{ allowed}}l_g q^{g+3}
 \left(g+\tfrac14+K(q)\right).}
$$

The $g$ term has the same value as the previous half-weighted $\mathbb P^{2g-1}$ of self-extensions. The $1/4$ is the doubled object itself. The comparison normalizes the leading oscillator pole using $E^2$, the inverse of the [relative Cartan oscillator factor](../../outer-twist/oscillators/README.md). Under Wu's symmetric conversion the raw series would instead multiply the right hand side by $E^{-3}$. The identity is independent of this last conversion.

| Sector and charge | Stable $S$ | Distinct pairs $P$ | Doubled and self-extensions | $KQ$ | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| odd 3 | 0 | 0 | 1/4 | 0 | 1/4 |
| odd 4 | 0 | 276 | 0 | 24 | 300 |
| even 4 | 0 | 276 | 30 | 0 | 306 |
| odd 5 | 48552 | 49128 | 621 | 60 | 98361 |
| even 5 | 48576 | 49152 | 0 | 576 | 98304 |
| even 6 | 4841728 | 3261952 | 6656 | 1440 | 8111776 |

## 2. Temporal projection and the pair identity

Let $h=1/u$ and $z^2=q$. In this section an argument of $h$ denotes its nome. Euler products give
$$
 -h(-x)=x^{-1}\prod_{j\text{ odd}}(1+x^j)^{24},\qquad
 \phi_2^{24} h(z)=z^{-1}L(-z).
$$
Write $\Lambda(q)=\sum_k q^k[x^{4k-15}]\prod_{j\text{ odd}}(1+x^j)^{24}$ and $C=\phi_2^{48}\Lambda$. The first identity identifies the single four-cycle $-P_4(h)$ with $q^{-4}\Lambda$. The second identifies the two-cycle projections with the two subsequences of $L$. Since $E^2/h=q^4\phi_2^{48}$, the [temporal trace](../../outer-twist/global/README.md) is
$$
 E^2 I^T_v=C+T_v,\qquad T_v=\tfrac14 q^3\left(\sum_{g\text{ allowed}}l_g z^g\right)^2,
 \qquad P_v=2T_v-Q_v/2.
$$
The last equality subtracts identical objects before dividing ordered pairs by two. In particular $T_o-T_e=q^3M/4$ by $L(z)L(-z)=M$. The torus exchange in the same calculation gives
$$
 \Delta=E^2(I^S_v-I^T_v)=q^4\phi_2^{48}(138+24576u+524288u^2)
$$
for **both** nonzero flux orbits. This is where using two different torus sectors matters.

## 3. Geometric input and the special zero-flux term

Write $D(q)=\sum_{m\ge1}q^m/(1-q^m)$ in this note only. The earlier [Kac sum](../../2026-12-18-stable-growth/scripts/engine.py) for all stable self-dual bundles, before subtracting the orthogonal ones, is
$$
 F_v=C-\sum_{g\text{ allowed}} l_g q^{g+3}(g-1+B),\qquad
 B=(1-q^2)^{24}+24D(q)+24D(q^2).
$$
Here the last two terms equal $\sum_{m\ge1}(24q^m+48q^{2m})/(1-q^{2m})$. This is a formula in the earlier model for the dualization trace of each stratum. Its interpretation on singular moduli spaces is an assumption.

For the orthogonal count, initially assign $L$ also to zero-flux rank-two bundles. The [K3 flux-pair counts](../../2026-12-18-stable-growth/scripts/stable_bundles.py) give
$$
 O=q^6\big(2^{19} L(q)^2-512 L(q)L(-q)\big).
$$
Indeed the two equal-parity products have coefficients $2^{19}\mp512$ and the mixed product has coefficient $2^{20}$. There is one unordered flux pair $\{0,v\}$. Its zero-flux member can split into two trivial line bundles. If $s_k$ denotes the stable zero-flux rank-two bundle coefficient, set $l_j=0$ for $j<0$ and
$$
 U(y)=\sum_{k\ge0}(l_{2k-3}-s_k)y^k .
$$
Replacing that one member gives $O_v=O-U(q^2)Q_v$ and $S_v=F_v-O_v$. This avoids extrapolating the nonzero-flux rank-two answer to zero flux.

### Derivation of the correction in the Kac model

Use the [one-arrow calculation](../../2026-12-18-stable-growth/scripts/stable_bundles.py) for the trivial double hull $\mathcal O^2$ with point defects. Write $H(y)=\prod_m(1-y^m)^{-24}$, $r_j=\prod_{m\ge1}\prod_{a=1}^j(1-t^a y^m)^{-24}$ and $r_c=(1-t^2 y)^{24}r_2$. The Kac expression is
$$
 t^{-1}r_c+\frac{t^{-1}r_2}{t^2-1}
 -\frac{r_1^2}{2(t-1)}-\frac{r_1(t^2,y^2)}{2(t+1)}.
$$
The ordinary stable-bundle defect series is $H(y)^2$. Divide by it and take $t\to1$. The singularities of the middle terms cancel. Their finite part after division is $-3/4+12D(y)$ since $\partial_t\log(r_2/r_1^2)|_{t=1}=24D(y)$. The last term is the two-fold Adams correction. This gives
$$
 U(y)=(1-y)^{24}+12D(y)-\tfrac34
 -\tfrac14\frac{\phi(y)^{48}}{\phi(y^2)^{24}}
 =24y^2+2048y^3-31854y^4+\cdots .
$$
Here $\phi(y)=\prod_{m\ge1}(1-y^m)$. This step assumes the compact rank-two single-particle term is the Hilbert-scheme contribution, with the separate rational multicover removed as in the [rank-one calibration](../../2026-12-17-su2-calibration/su2-calibration.md). It assumes there are no other slope-zero line classes. Only the two known vanishings $s_2=s_3=0$ affect the comparison through charge 10. Higher terms require the extension of the model just described.

## 4. Cancellation giving the divisor sum

Put $J=\phi_2^{48}/\phi_4^{24}$. The key identity is
$$
 \Delta-T_v+O=-JQ_v/4.
$$
For even flux use $T_e=q^4\phi_2^{48}(144+24576u+1048576u^2)$ and $Q_e=q^4\phi_4^{24}(24+2048u(q^2))$ from the two-cycle projection. The $u^2$ term cancels $2^{19} q^6 L^2$ and the remaining terms are $-6q^4\phi_2^{48}-512q^6\phi_2^{24}\phi_4^{24}$. For odd flux use $Q_o-Q_e=q^3L(-q)$ and $JL(-q)=M$.

Subtract $S_v$, $P_v$ and the $g+1/4$ terms from $C+T_v+\Delta$. The result is
$$
 Q_v\left(B-\tfrac34-U(q^2)-\tfrac14 J\right)
 =Q_v\big(24D(q)+12D(q^2)\big).
$$
This proves the identity within the stated models. In particular the complicated zero-flux correction cancels the product term from the projection. At lengths one and two the additional weights per doubled object are 24 and 60. A derivation of these weights from the interacting localization complex remains open.

## 5. Testing the old rule with its point factor left intact

For this diagnostic only, multiply both sides of the boxed identity by the old rule's factor $\phi_1^{-96}=1+96q+4752q^2+\cdots$ for ordinary defects. This is a common scalar, so the ratio $Z_e/(Z_o-Z_e)$ is unchanged. This operation is **not** the physical gravitational conversion. With this convention the old rule and the target differ only on the repeated-summand part through the charges where the old rows have been tabulated.

| Difference, old minus target | Charge 3 | Charge 4 | Charge 5 | Charge 6 | Charge 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Odd | 0 | 24 | 1212 | 67776 | 1964412 |
| Even | 0 | 0 | 576 | 29088 | 1516800 |

The even discrepancy of 576 equals $24\cdot24$ and $29088=24\cdot1212$. Thus the first two discrepancies propagate from one repeated species in odd flux to 24 in even flux. The adjustment of the ratio at charge five is exactly $1224\cdot24-576=28800$. The diagnostic fixes the required net changes for this convention, without specifying how to divide them among singular strata.

Run `python3 -I research/interacting/diagonal/check.py` from the repository root. The [output](checks.txt) checks the two formulas through charge 64, the previous self-dual count through 24, and the previous symplectic count through 10. The identities in sections 2–4 are algebraic. The interpretation of the inputs as geometric or physical invariants is a separate question.
