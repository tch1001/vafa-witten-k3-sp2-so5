# Two torus sectors and the K3 flux difference

The torus transformation exchanges a trace with the outer automorphism inserted and a trace in a spatially twisted sector. They have different flux labels. Their **free lattice sums agree after rescaling** by an explicit change of variables. Equality of the full interacting indices needs additional input.

Three consequences survive this distinction. “Weight-one counts” below means the geometric prescription with Behrend weights set to 1. The modular weight is a separate assumption.

* With Wu's symmetric normalization, holomorphy, the plain Fourier exchange and the same lower bound of charge 3 on nonzero flux in both sectors, the ratio is 12. The conditional prediction of $119/4$ also survives if both even classes vanish at charge 3. Neither calculation requires equality of the zero-flux series.
* The ratio of the even series to the odd-minus-even difference eliminates any scalar factor common to all flux classes. With the plain exchange, the two gaps and pole-free ratios on the upper half plane, it must be a cubic or lower in the modular coordinate. The recorded even series fails at charge 7, independently of the odd count at that charge.
* A separate test permits arbitrary real shifts, arbitrary constant exchange matrices and an independent partner starting at charge zero. Taking the [weight-one counts through charge 7](../../2026-12-18-charge7/charge7-count.md) as inputs, a holomorphic weight $-12$ pair with scalar translation phases in each sector requires **$s_A+s_B\ge 10$**. This excludes every split of Wu's sum 9 under these assumptions. The finite lattice alone supplies no upper bound on the shifts.

## 1. The finite group distinguishes the two sectors

Let $L=H^2(K3,\mathbb Z)$ with signature $(3,19)$, $V=L/2L$, $N=|V|=2^{22}$, $Q_2(v)=v^2/2\bmod 2$, and $v\cdot w$ the mod-2 intersection pairing. The $A_3$ defect group is $P/Q=\mathbb Z/4$, with $P,Q$ the weight and root lattices. A fundamental weight representing a generator has squared norm $3/4$. The outer automorphism $\sigma$ acts by negation. Denote the resulting local system by $C_\rho$. Order the cycles as space and time and denote their two monodromies by signs. The nontrivial backgrounds are

$$A=(+,-),\qquad B=(-,+),\qquad C=(-,-).$$

The sign here refers to monodromy on $\mathbb Z/4$. The two order-two groups associated to a twisted torus and their pairing are described in [Bhardwaj, Hübner and Schäfer-Nameki, (3.14)–(3.21)](https://arxiv.org/pdf/2102.01693#page=12). For the exchange of reductions see [Tachikawa, §4 and Fig. 4](https://arxiv.org/pdf/1110.0531#page=14).

For monodromies $(a,b)$ a crossed homomorphism has values $(x,y)$ on the generators with $(1-b)x=(1-a)y$, modulo $((a-1)t,(b-1)t)$. For $v,w\in\mathbb Z/2$ one can take representatives

| Background | $(x,y)$ mod 4 | Meaning of the two labels |
|---|---|---|
| $A$ | $(2v,w)$ | invariant, coinvariant |
| $B$ | $(w,2v)$ | coinvariant, invariant |
| $C$ | $(w,w+2v)$ | coinvariant, difference |

For $A$ the first group is $2\mathbb Z/4$ and the second is $(\mathbb Z/4)/2(\mathbb Z/4)$. The cup product on the torus is $3(xay'-ybx')/4$ mod 1, by evaluating on the alternating bar cycle. In all three bases it gives $(vw'-wv')/2$. In particular the mixed pairing uses $2$ against $1$. Pairing $2$ with $2$ would incorrectly give zero.

Since K3 has torsion-free cohomology and vanishing odd cohomology, the sole contribution to degree three is

$$H^3(K3\times T^2,C_\rho)=L\otimes H^1(T^2,C_\rho)=V\oplus V.$$

Neither $H^0$ nor $H^2$ of the torus contributes another finite label. The two summands are complementary maximal isotropic subgroups, with commutator $(-1)^{v\cdot w'-w\cdot v'}$. In the Schrödinger representation one acts by translation and the other by multiplication by characters. Exchanging polarizations in these bases gives

$$H_{vw}=N^{-1/2}(-1)^{v\cdot w},\qquad H^2=1.$$

See [Witten, (4.9)](https://arxiv.org/pdf/0905.2720#page=13) and [Tachikawa, (2.7)–(2.12)](https://arxiv.org/pdf/1309.0697#page=5) for the partition-vector construction. Applying that construction with the indicated local coefficients gives the finite part of a candidate exchange. The choice of lifts, normalization of states and any common gravitational multiplier are additional data.

On cocycles $S$ sends $(x,y)$ to $(y,-ax)$ and $T$ sends it to $(x,x+ay)$. In the table's abstract $(v,w)$ labels both maps preserve the labels as they permute the backgrounds. $S$ swaps $A,B$ and fixes $C$. $T$ fixes $A$ and swaps $B,C$. Choosing the flux basis using the spatial cycle in each frame exchanges the roles of $v,w$ under $S$. The torus translations that preserve $A,B$ respectively are $T,T^2$. In particular the extra background $C$ is the translate of $B$ at the same width-two cusp.

## 2. A direct calculation of the zero modes

Use $A_3=D_3$ with roots $\pm e_i\pm e_j$ for orthonormal $e_i$. The root lattice is the even-sum sublattice of $\mathbb Z^3$, the weight lattice is $\mathbb Z^3\cup(\mathbb Z+1/2)^3$, and the diagram involution negates the third coordinate. If $\pi=(1+\sigma)/2$, the two-dimensional lattices are

$$Q^\sigma=D_2,\qquad P^\sigma=\pi Q=\mathbb Z^2,\qquad
\pi P=(Q^\sigma)^*=\mathbb Z^2\cup(\mathbb Z+1/2)^2.$$

Thus an invariant weight coset in $A$ has fixed momenta $(r,s)\in L^2$ with $r+s\equiv v\pmod{2L}$. The projected coset in $B$ has $(a,b)\in(L+w/2)^2$. In each expression use any integral lift of a mod-2 label. We take the lift of the reflection with no extra sign on fixed momenta. This is consistent on the intermediate even lattice $L^3$ since a product of bimultiplicative sign cocycles on the three copies is invariant under negating the last one.

Choose a positive three-plane and use the convergent Siegel–Narain summand
$G_z(r)=\exp(\pi i z r_+^2+\pi i\bar z r_-^2)$ with $r_-^2\le0$. Define

$$A_v(z)=\sum_{r+s\equiv v}G_z(r)G_z(s),\qquad
B_w(z)=\sum_{a,b\in L+w/2}G_z(a)G_z(b).$$

The bijection $(a,b)\mapsto (a+b,a-b)$ doubles both the positive and the negative quadratic forms. Its inverse is $((r+s)/2,(r-s)/2)$. Consequently

$$\boxed{B_v(2\tau)=A_v(\tau)}.$$

To keep track of all modular phases, set
$\theta_{x,y}(z)=\sum_{a\in L+x/2,\ b\in L+y/2}G_{2z}(a)G_{2z}(b)$.
Changing variables in $A$ and splitting $B$ into parity classes gives

$$A_v=\theta_{v,v},\qquad B_w=\sum_{x\in V}\theta_{x,x+w},\qquad
C_w=B_w|T=(-1)^{Q_2(w)}\sum_x(-1)^{x\cdot w}\theta_{x,x+w}.$$

Here the slash by $S$ removes $J(z)=(-iz)^3(i\bar z)^{19}$, and the slash by $T$ is translation. Poisson summation on $L(2)\oplus L(2)$, whose discriminant has size $N^2$, gives

$$\theta_{x,y}|S=N^{-1}\sum_{u,v}(-1)^{x\cdot u+y\cdot v}\theta_{u,v},\qquad
\theta_{x,y}|T=(-1)^{Q_2(x)+Q_2(y)}\theta_{x,y}.$$

For the related finite Fourier transform of root-lattice theta series see [Wu, (4.7)](https://arxiv.org/pdf/0802.2038#page=9). Summing over $x$ gives

$$A_v|S=N^{-1}\sum_w(-1)^{v\cdot w}B_w,\qquad
B_w|S=\sum_v(-1)^{v\cdot w}A_v,\qquad C_w|S=C_w.$$

The last identity uses $w\cdot w=0$ mod 2. $T$ fixes $A$ and exchanges $B,C$. Rescaling $B,C$ by $N^{-1/2}$ makes both $S$ exchanges equal to $H$. Alternatively, in the unscaled notation use $z_A=\tau$, $z_B=2\tau$ for the four-dimensional coupling. Since $J(2\tau)=N J(\tau)$, the transformation $F\tau=-1/(2\tau)$ gives

$$A(F\tau)=J(\sqrt 2\,\tau)\,H A(\tau).$$

This establishes the lattice identity and the translation phases for a concrete lift. These sums are metric-dependent and real analytic. Their weights $(3,19)$ cannot be used as the weight of a holomorphic Vafa–Witten series. The calculation gives no interacting ground-state multiplicities, gravitational factor or absolute choice of discrete theta angle. Single-cycle $T$ on $B$ can have nontrivial signs even though $T^2$ has none. Conflating the two translations would introduce spurious phases.

## 3. Two cusps with a gap in each sector

For the rest of this note $Z^A,Z^B$ denote **hypothetical holomorphic partition vectors** in the physical coupling. Use $q=e^{2\pi i\tau}$ and $Z^i_v=q^{-s_i}\sum_{k\ge0}a^i_v(k)q^k$ with integer charges. Assume a constant Fourier exchange after removing weight $-12$, no interior poles, and that values depend only on zero, even nonzero or odd flux. A fixed-metric theta sum need not have this last property.

The K3 Gauss sum is $2^{11}$. For the three orbit values the normalized Fourier matrix and its difference row are

$$H=2^{-11}\begin{pmatrix}1&2098175&2096128\\1&1023&-1024\\1&-1025&1024\end{pmatrix},
\qquad (0,-1,1) H=(0,-1,1).$$

Here the label $o$ denotes odd flux and $e$ denotes even nonzero flux. This row maps an odd-minus-even difference **to the partner difference**. For two separately rephased bases the maps can be $P_A H P_B^{-1}$ and $P_B H P_A^{-1}$. Their product is the identity even if neither squares to the identity. For a discrete-theta sign $P_i=\operatorname{diag}(1,1,-1)$ the corresponding row measures the sum up to sign in that basis. The plain row below uses the unphased convention.

Assume first $s_A+s_B=9$. Introduce

$$E_p(\tau)=\eta(\tau)^p\eta(2\tau)^{24-p},\qquad
p=24(5-s_A),\qquad
f_A=E_p Z^A,\qquad f_B=E_{24-p} Z^B.$$

Both hatted vectors start no earlier than $q^{-3}$ and are $T$-invariant. Use $f_A(F\tau)=H f_B(\tau)$ and its inverse in the normalization of [Wu, (4.7)–(4.13)](https://arxiv.org/pdf/0802.2047#page=7). A nonzero scalar multiplying one exchange and its reciprocal multiplying the other can be absorbed by rescaling the second vector. The symmetric choice is $p=12$. A consistent product of holomorphic eta functions suffices for real $p$, using the logarithm determined at infinity.

Each component is invariant under $T$ and $U=FTF=\left(\begin{smallmatrix}1&0\\-2&1\end{smallmatrix}\right)$, which generate $\Gamma_0(2)$ up to sign. For example $U$ and $T^2$ generate $\Gamma(2)$ modulo sign, and $T$ supplies the other coset. Let $D_i=Z^i_o-Z^i_e$. If $D_A,D_B$ have no terms at charges below 3, $E_pD_A$ is bounded at infinity. Its value at the other cusp is controlled by $E_{24-p}D_B$ at infinity, so it is bounded there too. A holomorphic function on the compact curve is constant. In the stated normalization

$$D_A=\kappa/E_p,\qquad D_B=\kappa/E_{24-p},\qquad
\frac{D_A(4)}{D_A(3)}=p,\qquad
\frac{D_A(5)}{D_A(3)}=24+\binom{p+1}{2}.$$

Here $D_i(k)$ denotes the charge coefficient, and the ratios require $\kappa\ne0$. These are consequences of the two gaps even if the rest of the functions differ. With $\kappa=1/4$ the simplest cases are

| $p$ | $(s_A,s_B)$ | $D_A(4)$ | $D_A(5)$ | $D_B(4)$ | $D_B(5)$ |
|---|---|---:|---:|---:|---:|
| 0 | $(5,4)$ | 0 | 6 | 6 | 81 |
| 12 | $(9/2,9/2)$ | 3 | $51/2$ | 3 | $51/2$ |
| 24 | $(4,5)$ | 6 | 81 | 0 | 6 |

A ratio of $+24$ on one side requires zero on the other. A ratio of $-24$ is different again. It gives $p=-24$, shifts $(6,3)$ and $D_A(5)=75$. The integer-power blow-up alternative in [Wu, footnote 2](https://arxiv.org/pdf/0802.2047#page=8) corresponds to $p=48,-24$ under the [earlier reading](../../2026-12-16-shift-and-flux/wu-shift-reading.md). The weight-one values $D_A(4)=42$, $D_A(5)=1305$ would require $p=168$ and then predict $3555$ at charge 5. With the dual gap, that contradiction already uses only charges 3–5.

### The zero-flux prediction without a shared series

Assume in addition that each individual nonzero flux has the gap in each sector. Write $X_j=a^A_0(j)$, $e_i=a^i_e(3)$ and $o_i=a^i_o(3)$. The modular coordinate

$$u=(\eta(2\tau)/\eta(\tau))^{24}=q+24q^2+300q^3+2624q^4+\cdots,\qquad u(F\tau)=2^{-12}/u(\tau)$$

has a simple zero at infinity and a simple pole at 0. It is a Hauptmodul, as in [van Ekeren, Möller and Scheithauer, §4](https://arxiv.org/pdf/1704.00478#page=15). Each component is a finite Laurent polynomial in $u$. Since inversion preserves the coefficient of $u^0$, the constant vectors satisfy $C_B=H C_A$ with $C_A=(L_A,e_A,o_A)$ and $L_A=[u^0]f_{A,0}$. Thus

$$L_A=2048e_B-1023e_A+1024o_A.$$

This is a constant term in $u$, which differs from that in $q$ when poles occur. Changing variables in the residue gives
$L_A=[q^0]f_{A,0}(q)q u'(q)/u(q)$, with $qu'/u=1+24q+24q^2+96q^3+\cdots$. Hence

$$L_A=X_3+(24-p)X_2+
\left[\binom p2-24p\right]X_1+
\left[-\binom p3+24\binom p2-p-480\right]X_0.$$

For $p=12$, $e_A=e_B=0$, $o_A=1/4$ and $(X_0,X_1,X_2)=(5/32,0,15/2)$, this yields $X_3=119/4$. Even an overall rescaling of the partner has no effect when $e_B=0$. The calculation requires the dual gap and vanishing even term, but no partner zero-flux coefficients. The incompatible nonzero-flux ratios prevent interpreting this conditional prediction as a determination of the physical count.

### A test independent of any common scalar factor

There is a separate way to use the two cusps. As in the [relative trace comparison](../global/README.md), form ratios within each vector. Write
$$R_i=\frac{Z^i_e}{D_i},\qquad Y_i=\frac{Z^i_0-Z^i_e}{D_i}.$$
Here we require the **plain Fourier exchange up to a common scalar**, translation invariance of the ratios, and no poles of the ratios in the upper half plane. We require $D_i$ to start at charge 3 with nonzero leading coefficient, the even term to start at charge 4 or later, and the zero sector to start at charge 0 or later in each chart. Under the preceding symmetric assumptions the hatted $D_i$ are constant and nonzero, which suffices for the no-pole condition. The argument also holds with arbitrary common meromorphic factors in each chart, since these cancel. Holomorphy of the vector alone would **not** exclude a pole from a zero of $D_i$.

The even row and the difference row give
$$R_A(F\tau)=Y_B(\tau)/2048-1/2,\qquad
Y_A(F\tau)=2048\big(R_B(\tau)+1/2\big).$$
Both ratios are $\Gamma_0(2)$-invariant by the same $T,FTF$ argument. $R_A$ vanishes at infinity and has pole order at most 3 at zero, as measured in the Fricke coordinate. So it is a polynomial in $u$ of degree at most 3 without constant term. The [weight-one data](../../2026-12-18-charge7/charge7-count.md) instead give

$$\begin{aligned}
R_A&=1224q+307392q^2+18097504q^3+1475455488q^4+O(q^5)\\
&=1224u+278016u^2+4385536u^3+829538304u^4+O(u^5).
\end{aligned}$$

The nonzero fourth coefficient requires either failure of an assumption or a correction to the data. Because the numerator starts one order later than the denominator, only $D_A(3),\ldots,D_A(6)$ and the even terms through charge 7 are used. The odd count at charge 7 drops out. The cubic would require $a^A_e(7)=1390990848$ in place of $1598375424$. This test uses neither a candidate oscillator product nor a chosen weight or shift.

There is also a check through charge 6. As $R_B(\infty)=0$, $Y_A$ is regular at $u=\infty$ and has constant Laurent coefficient $[u^0]Y_A=1024$. At the other end $u=0$, $Y_A$ has pole order at most 3. Using the same lower $X_0,X_1,X_2$ as above and the **recorded** differences $(1/4,42,1305,55776)$ gives

$$[u^0]Y_A=[q^3]\frac{qu'}u
\frac{5/32+(15/2)q^2+X_3q^3}{1/4+42q+1305q^2+55776q^3}
=4X_3-1668480.$$

This isolated necessary condition would require $X_3=417376$, which disagrees with the proposed $2400$. It is **not a new physical prediction**. The cubic test already rules out the joint assumptions for every $X_3$. The earlier $119/4$ used the modularly required difference $\kappa/E_{12}$ in the symmetric normalization. The present calculation substitutes the incompatible geometric differences instead. No common scalar reconciles them under the stated ratio assumptions.

## 4. A coefficient obstruction with unrestricted partner data

This independent extension uses more of the [recorded weight-one inputs](../../2026-12-18-charge7/charge7-count.md). It avoids fitting a finite grid of shifts. The inputs are per class and conditional on the geometric arguments in that note.

| Charge | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|
| $a^A_e$ | 0 | 306 | 128256 | 19032160 | 1598375424 |
| $4(a^A_o-a^A_e)$ | 1 | 168 | 5220 | 223104 | 3138450 |

The two rows vanish below charge 3. No zero-flux inputs or partner gap are used. Assume the following.

1. Both vectors are holomorphic on the upper half plane with expansions $q^{-s_i}\sum_{k\ge0}a^i(k)q^k$ for real $s_i$. Translation $T$ acts by the same phase on all components of a given vector. The two vectors may have different phases.
2. $Z^A(F\tau)=(\sqrt{2}\tau)^{-12}K Z^B(\tau)$ and the reverse law has $K^{-1}$, for a constant invertible matrix $K$. This permits constant changes of polarization and arbitrary relative normalization. No other backgrounds are mixed into these equations.

**Claim.** The two rows force $s_A+s_B\ge10$. Using only data through charge 5 or 6 gives respectively $s_A+s_B\ge8$ or $\ge9$ under the same assumptions.

**Proof of the degree bound.** Put $S_*=s_A+s_B$, $m=S_*-6$, and choose $p=24(5-s_A)$ as a change of variables, without positing any microscopic counterterm. Then
$E_p(F\tau)=2^{p/2}\tau^{12}E_{24-p}(\tau)$.
Thus $f_A(F\tau)=2^{p/2-6}K f_B(\tau)$ and the reverse map is its inverse. The powers at infinity are $q^{k-3}$ in $f_A$ and $q^{k-m}$ in $f_B$. In particular

$$f_A(T\tau)=f_A(\tau),\qquad
f_A(U\tau)=e^{-2\pi i m} f_A(\tau),\qquad U=FTF.$$

The second formula follows by passing through $f_B$ and back. Since $(TU)^2=-I$ and $f_A$ has a nonzero component of weight zero, $e^{-2\pi i m}=(-1)^\delta$ for $\delta=0$ or 1. Thus $m\in\mathbb Z+\delta/2$.

For this section write $R$ for an auxiliary square root, independent of the preceding flux ratios. The only extra character needed is realized by
$R=(1+64u)^{1/2}$ with $R(\infty)=1$. Indeed $\tau_*=(1+i)/2$ is the order-two elliptic point fixed by $TU$. Since $F\tau_*=\tau_*-1$, one has $u(\tau_*)^2=2^{-12}$. Here $q$ is negative and $u=q\prod(1+q^n)^{24}<0$, so $u(\tau_*)=-1/64$. The simple zero of $1+64u$ downstairs is double upstairs. A holomorphic square root exists on the upper half plane, is fixed by $T$, and changes sign under $TU$ because of its simple zero there. Hence its sign under $U$ is negative. If $\delta=1$, each component of $f_A$ vanishes at this elliptic point and its translates, so division by $R$ creates no interior pole. At the cusp 0, $R(F\tau)$ has leading power $q^{-1/2}$.

For each input row the resulting invariant function $f_A/R^\delta$ is bounded at infinity and has pole order at most $m-\delta/2$ at 0. Consequently it is a polynomial in $u$ of degree at most $m-\delta/2$. A negative bound allows only zero. If $S_*<10$ the degree is at most 3 in either character. The same reasoning gives degree at most $n-1$ when $S_*<6+n$.

**Proof from coefficients.** For either input row $a$, put $Y_a=\sum_{j=0}^4 a(3+j)q^j$ and
$P_p=\prod_{r\text{ odd}}(1-q^r)^p\prod_{r\text{ even}}(1-q^r)^{24}$ over positive $r$. The coefficient that must vanish for $S_*<6+n$ is

$$[u^n]P_pY_a R^{-\delta}
=[q^n]\left(\frac{q}{u}\right)^n\frac{qu'}u P_pY_a(1+64u)^{-\delta/2}.$$

It is a polynomial in $p$ of degree at most $n$. At $n=4$, the following table lists all coefficients in **ascending degree**. The scales are 24 on the $4D$ row and 6 on the even row. Multiplication by the scales leaves the zeros unchanged.

| $\delta$ | Row | Constant | $p$ | $p^2$ | $p^3$ | $p^4$ |
|---|---|---:|---:|---:|---:|---:|
| 0 | $4D$ | -166028976 | -4561782 | -54253 | -390 | 1 |
| 0 | even | 3041979264 | -63249504 | 319590 | -306 | 0 |
| 1 | $4D$ | -429950640 | -9423734 | -82285 | -262 | 1 |
| 1 | even | 1485085056 | -44235168 | 290214 | -306 | 0 |

For each sign the quartic and cubic retain their degrees and have gcd 1 modulo 13. Hence their resultant is nonzero in characteristic zero. They have no common complex root, including irrational real choices of $p$. For $\delta=0$ a short independent certificate uses reduction modulo 7. Neither polynomial has a root there, so the irreducible cubic cannot divide the quartic. The [exact checks](checks.txt) also give coprime pairs modulo 13 for $n=2,3$, proving the shorter bounds.

The degree argument is sharp for just these two rows and unrestricted partner data. At $S_*=10$ one may interpolate both rows by polynomials of degree 4 after multiplication by $P_p$, then define the partner by the inverse exchange. Its series starts at allowed powers because $m=4$. This formal construction makes no claim of geometric realizability.

**If the difference maps to a difference.** For the plain Fourier exchange and a partner difference supported at $k\ge d$, the $4D$ degree bound improves to $m-d-\delta/2$. Both quartics above are monic and have no root modulo 11. Hence for rational $p$ the $4D$ row alone requires $S_*\ge10+d$. For arbitrary real $p$ its degree-three and degree-four obstructions are coprime modulo 11 for each sign, requiring $S_*\ge9+d$. With $d=3$ these two lower bounds are 13 and 12 respectively. This sharpening needs the specified partner gap and the row exchange. It does not apply to arbitrary $K$.

## Reproduction and limits

From the repository root run

```sh
python3 -I research/outer-twist/flux/check.py
```

Compare with [checks.txt](checks.txt). The [script](check.py) exhausts the local torus representatives and their pairings, checks the theta transformations on a mod-2 hyperbolic plane, checks the K3 Gauss sum using $U^3\oplus E_8(-1)^2$, and evaluates the coefficient tests with exact rational arithmetic. It computes the obstruction coefficients by both residue extraction and triangular elimination and tests admissible synthetic examples. The lattice bijection and the modular degree bounds are proved above by hand.

A different interacting spectrum, different input counts, nonholomorphic terms, an interior pole, weight other than $-12$, or additional sectors under translation can invalidate the coefficient test. A change of constant basis alone cannot. No step here derives a full twisted K3 index from the finite defect group.
