# Even zeros of the flux difference have a cost

The earlier [ratio test](../flux/README.md) leaves a loophole. A zero of the difference of two holomorphic traces can give a pole in their ratio. Here we allow these poles. We make a different, stronger assumption for this test only. The two reductions give the **same two flux ratios as functions of the instanton variable**. Each of the two full vectors may still be multiplied by its own arbitrary common scalar.

**Conditional obstruction.** The recorded counts require at least four interior poles counted as a common divisor of the two ratios, with multiplicity. A holomorphic weight-zero relative $A_3$ trace with the standard central charge and nonnegative conformal weights allows at most three. This incompatibility requires no eta ansatz and no assumed conformal weight of the twisted vacuum beyond nonnegativity.

## 1. Assumptions about the six-dimensional trace

* The geometric moduli are $\tau$ and $2\tau$ in the temporal and spatial charts. In instanton units the exchange is $W\tau=-1/(2\tau)$. Take the plain [finite Fourier matrix](../flux/README.md) $M$, up to constant overall phases. The components of each weight-zero trace are holomorphic on the upper half-plane with series of finite principal part at their own cusp, allowing a common leading power. Physical translation by one on each chart acts by a common constant phase. In particular, the traces form a closed system under these transformations.
* The reduced traces have lowest exponents bounded below by $-c_L/24=-3$ and $-2c_L/24=-6$. This follows if the [K3 anomaly calculation](../oscillators/README.md) gives the superconformal $c_L=72$ and these traces are ordinary sums with $L_0\ge0$ and no additional negative powers from a regulator. We impose this bound on the **six-dimensional traces**, before any gravitational conversion. A trace with continuum or contact terms may fail the assumptions.
* For each chart write $D=o-e$, $R=e/D$ and $Y=(X-e)/D$ using zero flux $X$ and per-class values $e,o$. The projective identification is $R_A=R_B=R$, $Y_A=Y_B=Y$. We ask if these functions can reproduce the low-order ratios of the geometric model. This identification is stronger than exchanging the torus cycles. In particular the [signed permutation example](../global/README.md) does **not** satisfy it. The result here does not exclude every pair of distinct twisted vectors.

The matrix gives
$$
 R(W\tau)=Y(\tau)/2048-1/2,\qquad
 Y(W\tau)=2048R(\tau)+1024.
$$
Set $t=64(\eta(2\tau)/\eta(\tau))^{24}$. The two ratios are invariant under $T$ and $WTW$, hence are rational functions on $X_0(2)$ in the coordinate $t$. Its cusps are $t=0,\infty$ and $W$ acts by $t\mapsto1/t$.

## 2. Upper bound on the poles

The proposed $Y$ starts at a nonzero multiple of $q^{-3}$ in both charts. Since $D=(X-e)/Y$, the two differences have orders at least $0$ and $-3$ respectively in their own local $q$ variables. The difference row of $M$ maps to itself, so these are the orders at the two cusps for $D_A$ on $\Gamma_0(2)$, with $W$ as a width-normalized scaling matrix at zero.

The logarithmic differential $dD_A/D_A$ descends to the modular curve since the multipliers of $D_A$ are constant. The sum of its residues is zero. Both cusp orders together are at least $-3$ and there are no interior poles of $D_A$. Thus its interior zeros have total order at most 3, counting orders upstairs at elliptic points divided by the stabilizer order. A pole of order $j$ in $t$ at the order-two point costs at least $2j$ zeros upstairs, so this convention makes the same bound valid there.

Let $P(t)$ have, at each point away from $0,\infty$, the **larger** of the pole orders of $R$ and $Y$, with no other roots, and $P(0)=1$. Both numerators are holomorphic in the interior and have the same denominator $D_A$. It follows that $m=\deg P\le3$. Also the two ratio identities exchange their poles with multiplicities under inversion, so $P(t)=\pm t^mP(1/t)$. For $m<3$ multiply $P$ by $(1-t)^{3-m}$, preserving reciprocity up to a sign. Hence it is enough to test
$$
 P(t)=1+a t+\epsilon a t^2+\epsilon t^3,\qquad \epsilon=\pm1 .
$$
This treatment allows zeros at either fixed point of the Fricke involution.

## 3. Lower bound from the recorded coefficients

Use the [candidate zero-flux data](../../../README.md) $X_{0,1,2,3}=(5/32,0,15/2,2400)$ and the [unit node-weight data](../../2026-12-18-charge7/charge7-count.md)
$$
 e_{3,\ldots,7}=(0,306,128256,19032160,1598375424),\qquad
 D_{3,\ldots,6}=(1/4,42,1305,55776).
$$
Lower nonzero-flux charges vanish. No odd charge-seven count enters. Divide the series and use $t=64q(1+24q+300q^2+2624q^3+\cdots)$. The expansion at zero and the polynomial part at infinity are
$$
 \begin{aligned}
 R(t)&=r(t)+O(t^5),&
 r(t)&=\tfrac{153}8t+\tfrac{543}8t^2+\tfrac{17131}{1024}t^3+\tfrac{50631}{1024}t^4,\\
 R(t)&=L(t)+O(t^{-1}),&
 L(t)&=-\tfrac{1621}2+\tfrac{4965}{16}t-120t^2+80t^3 .
 \end{aligned}
$$
Here $L$ uses $Y(1/t)/2048-1/2$. Since $P R$ is polynomial, $P(R-L)$ is a polynomial of degree at most 2. Thus the coefficients at $t^3,t^4$ of $P(r-L)$ must vanish. Multiplying these two equations by 1024 gives the following systems.

| $\epsilon$ | Equations for $a$ | Determinant of the two rows in $(1,a)$ |
| ---: | --- | ---: |
| $+1$ | $765163-105792a=0$, $-247545+127595a=0$ | $71442692345$ |
| $-1$ | $-894741+490560a=0$, $348807-257173a=0$ | $58992465273$ |

Neither system has a solution. Four poles really do suffice for these two truncated expansions as a rational interpolation problem. For example $P=1-(880583/192384)t^2+t^4$ makes the single overlap coefficient at $t^4$ agree. This is a statement about rational functions only. There is no construction of a physical trace with those poles.

The contradiction is conditional on the stated counts, the projective identification and the holomorphic trace hypotheses. It survives any scalar applied to each entire flux vector. It could be evaded by different projective spectra on the two reductions, a different counting rule, a different action on flux, or a nonholomorphic or differently regulated trace.

Run `python3 -I research/outer-twist/poles/check.py` from the project root. The [exact check](check.py) also tests synthetic rational functions of both signs and constructs the degree-four example. The two values obtained by floating $X_3$ in the [output](checks.txt) are algebraic requirements of this test alone. They do not give physical coefficients.
