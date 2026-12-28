# K3 tensor oscillators and the normalization of the folded index

Let $q=e^{2\pi i\tau}$ be the instanton variable,
$E=\eta(\tau)^{12}\eta(2\tau)^{12}$, and $F\tau=-1/(2\tau)$.
We distinguish the reduced free oscillator determinant $O$, a putative normalized six-dimensional flux index $I_v$, and the four-dimensional series $Z_v$. Write $D=Z_{\rm odd}-Z_{\rm even}$ for one representative of each nonzero flux orbit. The first ratio means the coefficient of $q$ divided by the constant term after stripping the leading power.

**Result.** The diagram-twined relative $A_3$ oscillator determinant is $E^{-2}$, with first ratio $+24$. It is independent of the flux. A constant difference of normalized indices gives $+12$ for $D$ **if** the conversion to the four-dimensional series is Wu's symmetric $Z_v=E^{-1}I_v$. Removing the free center tensor does not produce this conversion.

## 1. Anomaly and field content

In the convention where the right movers are supersymmetric, the six-dimensional anomaly polynomial is
$$
 I_8=r I_8(1)+\frac{d h^\vee}{24}p_2(N),\qquad
 I_8(1)=\frac1{48}\left[p_2(N)-p_2(T)+\tfrac14(p_1(T)-p_1(N))^2\right].
$$
For the K3 orientation $(b_2^+,b_2^-)=(3,19)$, $\chi=24$ and $P=\int p_1=-48$. The twisted normal root has integrated square $P+2\chi=0$. Hence the nonlinear term vanishes. With the other root equal to $2c_1(R)$, integration gives
$$
 I_4=r\left[2c_1(R)^2+\tfrac12p_1(T\Sigma)\right].
$$
Thus $c_L-c_R=12r$, and with the standard superconformal R-current, $c_R=12r$. The relative theory has $(c_L,c_R)=(72,36)$. Including the diagonal tensor gives $(96,48)$. A flat outer holonomy on the torus leaves this local polynomial unchanged. Discrete phases and twisted ground multiplicities are additional data. See [Alday, Benini and Tachikawa, (2.1)–(2.14)](https://arxiv.org/pdf/0909.4776#page=2).

Per free tensor the self-dual field gives 19 left and 3 right compact bosons. Five nonchiral scalars and eight right real fermions complete the spectrum. Right nonzero modes cancel in a supersymmetric supertrace with matching holonomies. Periodic invariant right fermions have zero modes. The unmodified fermionic supertrace then vanishes, and noncompact bosonic volume also needs regulation. For a single untwisted M5, [Minahan, Nemeschansky, Vafa and Warner, §3.1](https://arxiv.org/pdf/hep-th/9802168#page=11) use a fourth helicity insertion, remove the transverse volume and momentum integral, and retain a lattice theta factor multiplying $\eta^{-24}$.

For a time reflection on one tensor, the magnitude from eight Ramond zero modes is $2^4$ since a lift of reflection is the chirality operator up to sign. The heat-kernel trace of inversion on five noncompact coordinates gives $1/|\det(2I_5)|=2^{-5}$ by changing variables from $x$ to $2x$. Their product is $1/2$ in magnitude, before compact momenta and any projection. This calculation leaves the lift sign open. The diagram representative fixes two tensor directions, so an ordinary unregulated supertrace of three free tensors cannot supply a nonzero flux index.

## 2. Twining, spatial twist and center removal

On $\sum_i x_i=0$, take $\sigma x_i=-x_{5-i}$. It exchanges simple roots 1 and 3. Two Cartan eigenvalues are positive and one is negative. For a single left tensor the two possible time insertions give
$$
 G=\eta(\tau)^{-24},\qquad
 H=q^{-1}\prod_{n\ge1}(1+q^n)^{-24}
   =\eta(\tau)^{24}/\eta(2\tau)^{24}.
$$
Consequently
$$
 O_{1,\sigma}(\tau)=G^2H=E^{-2}
 =q^{-3}(1+24q+348q^2+3776q^3+\cdots).
$$
On four copies the integral negative-reversal lift has two eigenvalues of each sign. Its oscillator determinant is $G^2H^2=\eta(2\tau)^{-48}$, and its center is odd, so division by $H$ gives the expression above. An independently adjoined even spectator multiplies the relative answer by $G$ and is removed by dividing by $G$. Flipping only the center of negative reversal adds $\mathbf 1\mathbf 1^t/2$ to its four-by-four matrix and fails to preserve $\mathbb Z^4$. Even for the integral lift, the diagonal and root sublattices together have index four in $\mathbb Z^4$. Compact zero modes must be split by coset. Oscillator division alone cannot do that. A Weyl-related choice of representative also requires relabelling the corresponding Weyl holonomies in any projected theory.

For the spatial twist let $Q=e^{2\pi i t}$ use the geometric modulus. With $B_2(a)=a^2-a+1/6$, a real boson with positive frequencies $n+a$, $n\ge0$, has regularized energy $-B_2(a)/4$. The change from $a=1$ to $1/2$ is $1/16$. Thus the odd left block contributes $h_L=24/16=3/2$. On the right, eight bosons gain $8/16$, while eight Ramond fermions become antiperiodic and lose $8/16$. Their total cylinder energy stays zero. For the oscillator part,
$$
 O_{\sigma,1}(t)=Q^{-3/2}
 \prod_{n\ge1}(1-Q^n)^{-48}(1-Q^{n-1/2})^{-24}.
$$
In instanton units $t=2\tau$, so $Q=q^2$ and $O_{\sigma,1}(2\tau)=E^{-2}$. The equality concerns two reduced oscillator products. It proves no equality of full partition vectors. In particular $3/2$ is the free twisted left weight. Extra sectors, momentum constraints, or cancellations can change the first surviving exponent of an interacting index.

Integral powers of the time-twined free determinant follow from its frequencies. A separate proof is needed in a relative Ramond index. For $\bar h=c_R/24=3/2$, integer $h-\bar h$ would give **half-integral** $h-c_L/24=h-3$. The free left vacuum has spin $-3/2$. The relevant condition is on cylinder momentum including the anomaly and any flux multiplier.

## 3. A local check and a simply laced control

[Duan, Lee, Nahmgoong and Wang, §2.1, (2.8), (2.11)–(2.15)](https://arxiv.org/pdf/2103.06044#page=9) use the instanton fugacity, with the effective twisted radius twice the geometric radius for $A_3^{(2)}$. The time-twined chart has unrescaled modulus. Interchanging the torus cycles and dividing the new geometric modulus by two gives $F$. In the spatial chart a half KK unit contributes one instanton. For $B_2$ and $(C_2)_0$, their neutral single-particle series, with its common equivariant multiplier set to one at $m=\epsilon_+$, is
$$
 \frac q{1-q}+\frac{q^2}{1-q^2}.
$$
Its plethystic exponential
$f=\prod_{n\ge1}[(1-q^n)(1-q^{2n})]^{-1}$
also appears in their [blowup factor (3.14)–(3.15)](https://arxiv.org/pdf/2103.06044#page=21). The identity $q^{-3}f^{24}=O_{1,\sigma}$ checks frequencies only. Their calculation is on $\mathbb R^4\times T^2$ with equivariant parameters. It supplies neither the compact K3 gluing nor the gravitational normalization. The local neutral factor is only part of their full index.

An oscillator identification fails already without folding. The [known SU(2) zero-flux expression](https://arxiv.org/pdf/hep-th/9802168#page=12) gives
$$
 Z_0=\tfrac14G(2\tau)+\tfrac12\{G(\tau/2)+G((\tau+1)/2)\},\quad
 q\eta^{24}Z_0=\tfrac14-6q+93q^2+2112q^3+\cdots.
$$
Its normalized first ratio is $-24$, whereas $qG=1+24q+\cdots$. The pole agrees while the first ratio changes sign.

## 4. What would determine the flux ratio

[Wu, (4.7)–(4.14)](https://arxiv.org/pdf/0802.2047#page=8) proposes a symmetric normalization and explicitly leaves room for alternatives. To isolate the extra choice, the following family of zero-free weight $-12$ factors is exchanged in pairs under $F$.
$$
 N_b=2^{(12-b)/4}\eta(\tau)^{b-24}\eta(2\tau)^{-b},\qquad
 N_b(F\tau)=(\sqrt2\tau)^{-12}N_{24-b}(\tau).
$$
This follows from the eta inversion formula. Their leading power is $q^{-1-b/24}$, with first ratio $24-b$. Thus a constant normalized difference gives ratios $24,0$ on the two charts for $b=0,24$, and $12,12$ for $b=12$. These examples permit different chart shifts. The nonsymmetric pair does not obey a common shift and common scalar for both charts.

If $I_{\rm odd}-I_{\rm even}=\kappa(1+u q+\cdots)$ and $Z_v=E^{-1}I_v$, then $D(4)/D(3)=12+u$ in the shift-$9/2$ convention. At $\kappa=1/4$ this gives $D(4)=3$ precisely for $u=0$. The missing physical result is a flux-resolved, regulated comparison between the interacting outer-twisted K3 index and the chosen microscopic projection, together with the four-dimensional conversion at least through relative order $q$. The anomaly proves neither statement. [Gukov, Hsin and Pei, §7](https://arxiv.org/pdf/2511.13696#page=153) distinguish the KK and instanton fugacities and [expect nontrivial mixing in non-Abelian theories](https://arxiv.org/pdf/2511.13696#page=158). Their proposal cautions against automatic factorization and leaves the folded K3 case open.

Run `python3 -I research/outer-twist/oscillators/check.py` from the repository root. It checks the anomaly arithmetic, both oscillator products, center removal, local product, eta scaling constants and the SU(2) control.
