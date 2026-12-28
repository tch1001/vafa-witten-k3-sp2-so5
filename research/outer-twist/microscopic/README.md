# The signed permutation model for the $A_3$ index on K3

## Result and scope

A free-string calculation gives an exact answer **in a specified orbifold model**. In both the temporal and spatial descriptions, the relative odd-minus-even series is the constant $1/4$. The determinant of the free tensor, or a gravitational normalization replacing it, decides what happens one charge later.

| Completion of the relative trace | $D(4)/D(3)$ | $D(5)/D(3)$ |
|---|---:|---:|
| Relative trace alone | 0 | 0 |
| Reflected center in time | $-24$ | 276 |
| Reflected center in space | 24 | 300 |
| Ordinary center in time | 24 | 324 |
| Ordinary center in space | 0 | 24 |
| Wu's symmetric normalization | 12 | 102 |

Each row compares consecutive powers of $q$ after factoring out the leading power. In particular the temporal and spatial *relative* answers agree on this difference and **disagree on individual components**. The temporal and spatial zero-flux leading coefficients are respectively $11/64$ and $5/32$. This is a concrete obstruction to identifying the two full vectors within this model. No assumption about a shared vector enters the calculation.

The evidence for choosing the free orbifold is partial. The untwisted K3 calculation and the field content have published support. Here we additionally assume the reflected trace of the interacting theory can be computed by a free permutation orbifold, use a specific treatment of the continuum, and choose a lift to the permutation sectors. The charge-graded physical VW coefficients require a further normalization. These steps need independent justification before applying any row to the physical gauge theory.

## Where the model comes from

* [Cherkis and Schwarz](https://arxiv.org/abs/hep-th/9703062) reduce the wrapped five-brane to a heterotic string. [Minahan, Nemeschansky, Vafa and Warner, §3.1 and equations (3.3)–(3.7)](https://arxiv.org/pdf/hep-th/9802168#page=11) give the K3 field content, ordinary center insertion and covering calculation. Their ordinary trace inserts $F_R^4$ to saturate the center modes.
* [García-Etxebarria and Regalado, §2.3](https://doi.org/10.1007/JHEP12(2017)042) describe the additional symmetry which reflects the five scalars and reverses the self-dual two-form while preserving the supercharges. On relative $A_3$ tensors, simultaneous reflection agrees with the diagram involution up to a Weyl permutation. The commuting supersymmetry requires the right fermions to transform as well.
* [Persson and Volpato, equations (3.18), (3.39)](https://arxiv.org/pdf/1312.0622#page=21) give the covering construction and its lift dependence in a different setting. This motivates the bookkeeping by commuting permutations. Their Mathieu or CHL examples do not identify a K3 symmetry with the $A_3$ reflection. In particular the order-two Mathieu class with eight transpositions has a different oscillator spectrum.
* [Lee and Yi, equations (4.7)–(4.8)](https://arxiv.org/pdf/1702.01749#page=17) provide a separate check on the zero-mode prescription in quantum mechanics. Their twisted $O^-(6)$ Cartan sum at $y=1$ is $(8/2+1/8)/24=11/64$. Their work also explains the distinction between a rational twisted partition function and a bound-state index.

No one of these references proves the free orbifold ansatz on K3 with the outer twist.

## Temporal insertion

Write $\Lambda=H^2(K3,\mathbb Z)$, $V=\Lambda/2\Lambda$, $Q(v)=L^2/2\bmod 2$ for a lift $L$ of $v$, and $\chi_v=(-1)^{Q(v)}$. Use $q=e^{2\pi i\tau}$ and put

$$
 G(q)=\eta(\tau)^{-24},\qquad
 h(q)=q^{-1}\prod_{m\ge1}(1+q^m)^{-24}
      =\frac{G(q^2)}{G(q)},\qquad h_n=h(q^n).
$$

The seed has five noncompact scalars, nineteen additional left-moving bosons, three additional right-moving bosons and eight right-moving real fermions. The nonzero right oscillators cancel. Reflection on all twenty-four left oscillators gives $h$.

### Commuting permutations and zero modes

Take a spatial permutation $g$ and temporal permutation $t$ with $gt=tg$. The temporal action includes the reflection. On a connected component $g$ has $a$ cycles of length $d$, permuted transitively by $t$. After $a$ applications there is a rotation $b\bmod d$. This is the cover $(a\tau+b)/d$.

For the $a$ zero-mode copies let $P_a$ denote the cyclic permutation. The signed temporal transformation on their labels is $-P_a$. For odd $a$,

$$
 \det(1+P_a)=2,\qquad
 \operatorname{Str}_{\rm zero}(-P_a)
   =\frac{\det(1+P_a)^4}{|\det(1+P_a)|^5}=\frac12 .
$$

The numerator is the supertrace on exterior powers of four complex fermions per copy in the chosen vacuum convention. The denominator follows by integrating the reflected heat kernel on five real directions. For one real direction it is $\int dx\, K_\beta(x,-x)=1/2$. Compact lattice momenta are dealt with separately. For even $a$ a right-moving fermion zero mode is invariant. We take the unsaturated supertrace at fixed finite volume first, giving zero, then remove the volume regulator. Exchanging limits or treating a continuum contribution differently can change the problem. This prescription is an assumption in the noncompact model.

The signed diagonal tensor contributes $h/2$. Remove it to get the relative trace. A pair with $c$ surviving components therefore carries $2^{1-c}/4!$ before the oscillator factors and any lift sign. Summing all commuting pairs allows disconnected covers. Restricting to the usual connected Hecke sum would remove precisely the term responsible for the flux difference.

### Lattice constraint

The reflection fixes the flux $2L\bmod 4\Lambda$ of $A_3$. Represent it with total momentum $2L$. To restore that momentum after negation, shift every individual momentum by $L$. A length-$d$ string with total momentum $p$ undergoes

$$p\longmapsto -p+dL.$$

In an odd temporal orbit the fixed point requires $p=dL/2$. This is integral only for even $d$ when $v\ne0$. Its lattice energy is purely diagonal and disappears on dividing out the center at that total momentum. The spatial rotation still contributes the level-matching phase $\exp(2\pi i b\,p^2/(2d))$, up to the harmless reversal of the lattice sign. It is $1$ for $d=4$, and $\chi_v^b$ for $d=2$. Thus the only surviving spatial types for nonzero flux are $4$ and $2+2$. The temporal swap in $2+2$ has even $a$ and vanishes.

### Which lift of reflection?

Use the permutation sign $\operatorname{sgn}(g)$ on the temporal insertion. This is a choice of the action on permutation-twisted vacua. It can be implemented by the mixed cocycle on $S_N\times\mathbb Z_2$,

$$
 c((g,a),(t,b))=\operatorname{sgn}(g)^b,\qquad
 \epsilon((g,a),(t,b))=\operatorname{sgn}(g)^b\operatorname{sgn}(t)^a
$$

for commuting pairs. Multiplicativity proves the cocycle equation. This leaves the untwisted permutation orbifold unchanged. We take trivial intrinsic $S_N$ discrete torsion. In addition use a factor $(-1)^{p^2/2}$ for the fixed lattice momentum on a single two-cycle. This is needed for the odd-flux $A_1$ comparison below, cancels in the pair of two-cycles, and is trivial for $p=2L$ on a four-cycle. Equivalently the lattice phase for $A_1$ is a flux-sector convention. The $A_3$ results do not depend on inserting it separately on the two-cycles.

There is a reason to check the mixed sign. In $A_1$ reflection on the relative line agrees with the transposition itself. The transposition acts on the length-two vacuum with phase $\exp(\pi i(-1+p^2/2))$ from level matching. This gives the two-cycle sign used here. Extending the same sign character coherently in $N$ is a model input. A four-cycle has a conjugate pair of imaginary eigenvalues and a real negative eigenline. Reflection is not a power of this cycle on all three directions, so its phase is not fixed by the $A_1$ argument alone.

### Rank-one control to all orders

Define $B_\pm(A)=(A(\sqrt q)\pm A(-\sqrt q))/2$ and $P_d(A)=\sum_n [q^{dn}]A\,q^n$. Products over odd and even integers give

$$
 G(\sqrt q)G(-\sqrt q)=-G(q)^3/G(q^2),\qquad
 \frac{h(\sqrt q)}{h(q)}=-\frac{G(-\sqrt q)}{G(q)} .
$$

Hence $-B_+(h)/h=B_+(G)/G$ and $B_-(h)/h=B_-(G)/G$. The single two-cycle gives precisely these relative even and odd components. At zero flux the two singleton strings add $h/4$. Multiplication by the ordinary unreflected center $G$ restores the full $SU(2)$ zero-flux result,

$$
 G\left(\frac h4-\frac{B_+(h)}h\right)=\frac{G(q^2)}4+B_+(G).
$$

The charges zero through four are $1/4,0,30,3200,176337$. Omitting the permutation sign gives $-18$ at charge two. This checks the formerly missing multicover contribution and demonstrates why the lift matters. It is a calibration of the model, with the phase fixed using the inner action.

### Rank four

The commuting-pair sum gives, for $v\ne0$,

$$
 T_v=-\frac{P_4(h)}h+\frac{B_{\chi_v}(h)^2}{4h}.
$$

The coefficient $1/4$ is the product of the two indistinguishable cycles' $1/2!$ and the extra zero-mode factor $1/2$. The difference of squares has the elementary product identity

$$
 h(\sqrt q)h(-\sqrt q)
  =-q^{-1}\prod_m(1+q^m)^{-48}\prod_{n\ {\rm odd}}(1-q^n)^{-24}=-h(q).
$$

Consequently $T_o-T_e=1/4$ to all orders. Only the two mixed rotations $(b_1,b_2)=(0,1),(1,0)$ distinguish the fluxes. The four-cycle cancels for either common sign. The result still assumes the two-cycle ground lifts square to one, the prescribed rotation phases, and no extra flux-dependent sign on the whole component.

At zero flux there are six contributions. The ordered pairs below denote $(d,a)$, after summing the rotations.

| Components | Relative contribution |
|---|---:|
| four $(1,1)$ | $h^3/192$ |
| $(1,1),(1,3)$ | $h_3/6$ |
| $(1,1),(1,1),(2,1)$ | $-hP_2(h)/8$ |
| $(1,1),(3,1)$ | $P_3(h)/2$ |
| $(2,1),(2,1)$ | $P_2(h)^2/(4h)$ |
| $(4,1)$ | $-P_4(h)/h$ |

In particular $T_0=(11/64)q^{-3}-(3/8)q^{-2}+\cdots$. The first two rows give the leading term independently of the sign choice on even cycles.


## Spatial calculation in $D_3$ coordinates

Set the covering modulus to $2\tau$, so a half-frequency oscillator has integral exponent one in $q$. Realize $A_3$ as $D_3$ with Weyl group the signed permutations of three coordinates having an even number of sign changes. The lattice is

$$
 \Gamma=\{(x,y,z)\in\Lambda^3:x+y+z\in2\Lambda\}.
$$

The spatial transformation $r=-s$ uses $s$ in this Weyl group. Let $t$ be the temporal Weyl element commuting with $s$. A fixed real label plane with no $t$-invariant vector contributes $1/\det(1-t)$ from the zero modes, and an invariant vector gives zero in the chosen prescription. The fixed-plane lattice momentum must be zero. The complexified eigenlines of $r$ have oscillators at shifted frequencies. For one real line the three factors used most often are

| $(r,t)$ | Oscillators, including vacuum energy |
|---|---:|
| $(+,-)$ | $h_2$ |
| $(-,+)$ | $q\prod_{m\ {\rm odd}}(1-q^m)^{-24}=1/h$ |
| $(-,-)$ | $q\prod_{m\ {\rm odd}}(1+q^m)^{-24}=h/h_2$ |

For an eigenangle $a\in[0,1)$ the ground exponent per label is $2[-1+6a(1-a)]$. This uses cancellation of right-moving nonzero modes with the Ramond vacuum convention. The five cycle types of $s$ in $S_4$ have ground exponents $3,0,-3,1/3,-3/2$ in the order $1,2,2+2,3,4$.

### Result by spatial conjugacy class

Write $\delta_v=1$ for $v=0$ and zero otherwise. The following entries sum to $S_v$.

| Type of $s$ | Contribution |
|---|---:|
| $1$ | $\dfrac{2^{22}}{24h^3}-\dfrac{512}{hh_2}+\dfrac1{3h_3}+\delta_v\!\left(2^{19}\dfrac h{h_2^2}-512\dfrac h{h_4}\right)$ |
| $2$ | $\dfrac18(h_2/h^2-\chi_v)$ |
| $2+2$ | $\delta_v\!\left(\dfrac{h_2^2}{32h}+\dfrac{h_4h}{8h_2}\right)$ |
| $3$ | $P_3(1/h)$ |
| $4$ | $-\delta_v h\,[h(i\sqrt q)+h(-i\sqrt q)]/8$ |

The absolute signs and flux support in this table use the ground-state lifts specified below. They also follow by exchanging the torus cycles component by component using the finite Fourier transform. The spatial calculation checks oscillator spectra and finite representations. It does not prove that the interacting theory selects these lifts.

### Single transposition gives the entire flux difference

Take $s:(x,y,z)\mapsto(y,x,z)$. The $r$-fixed line is $u=(1,-1,0)$, the anti-invariant plane has axes $a=(1,1,0)$ and $b=(0,0,1)$. Its integral sublattice is $M=\Lambda a+2\Lambda b$. The quotient

$$
 M/(1-r)\Gamma \simeq V,\qquad
 \lambda a+2\mu b\longmapsto \lambda+\mu\bmod 2
$$

is immediate from $(1-r)(x,y,z)=(x+y)a+2zb$. The mod-two pairing on $M$ is zero, so the finite ground representations are one-dimensional. Label them by the characters $(-1)^{v\cdot(\lambda+\mu)}$. These vacua all occur at fixed-line momentum zero.

Only two of the four centralizer elements negate $u$. Their common weight is $(1/4)(1/2)=1/8$. For $t=s$ both anti axes are preserved, giving $h_2/h^2$ with positive vacuum phase. For $t=\operatorname{diag}(-1,-1,+1)$ the axis $a$ is negated and $b$ preserved. The oscillator trace is exactly

$$
 h_2\cdot(h/h_2)\cdot(1/h)=1.
$$

The axis $\Lambda a$ has the doubled lattice form of the $A_1$ relative line. Its ground character on $\lambda a$ is $(-1)^{v\cdot\lambda}$. Using the $A_1$ lift on that line assigns the vacuum phase $-\chi_v$. Consistency with the temporal answer fixes the same phase since the two mixed rotations there give $-\chi_v/8$ and $\chi$ is its own normalized Fourier transform on $V$. A choice of characters of $M/(1-r)\Gamma$ alone does not determine this lift. With this choice, all other rows depend only on $\delta_v$, so $S_o-S_e=1/4$ exactly.

At charge four the expansion $(h_2/h^2-1)/8=6q+\cdots$ and $P_3(1/h)=300q+\cdots$ gives $S_e(4)=306$. The same coefficient occurs for odd flux. This cancellation occurs before restoring a free tensor.

### Double transposition gives the vacuum and charge one

Take $r=\operatorname{diag}(+1,+1,-1)$. The projected lattice on the fixed plane is $\Lambda^2$, while the anti lattice $2\Lambda$ equals $(1-r)\Gamma$. Thus there is one ground state at zero fixed-plane momentum in the trivial sector. For nonzero $v$ the momentum coset excludes zero. In invariant-lattice notation the fixed sublattice is $\{(x,y):x+y\in2\Lambda\}$, whose dual modulo the projected lattice is represented by $(L/2,L/2)$.

The centralizer of order eight acts on the fixed plane as the signed permutations of two axes. The anti-line sign is the product of their two signs. For the three elliptic elements choose the invariant vacuum. The element $-I$ has weight $1/4$ and anti-line sign $+$. Each of the two quarter-turns has weight $1/2$ and anti-line sign $-$. The oscillator formula in the table follows, giving

$$
 [q^{-3}]S_0=\tfrac18(\tfrac14+1)=\tfrac5{32},\qquad
 [q^{-2}]S_0=\tfrac{24}8(\tfrac14-1)=-\tfrac94 .
$$

No other sector has pole order greater than $3/2$. This proves both low coefficients directly in this prescription. The next coefficient from this row is $363/8$. The four-cycle adds $6$.

One can test the dependence on the lift here. Removing the mixed cocycle changes the sign of the two quarter-turn contributions, which come from odd temporal Weyl permutations. The two coefficients would become $-3/32,15/4$. Taking the ordinary action on the spatial double-transposition vacuum, which gives the untwisted $B_2$ Weyl sum, selects the displayed signs. This additional low-charge check relies on the choice of vacuum representation.

### Three-cycles and four-cycles

For $s$ a coordinate three-cycle, $r$ has no invariant line. Its eigenangles are $1/2,1/6,5/6$, giving the oscillator product $1/h(q^{1/3})$. The quotient $\Gamma/(1-r)\Gamma$ has a copy of $V$ as labels and one ground character per sector in this model. Indeed $1+s$ has determinant two per lattice component, and $(1+s)^{-1}=(1-s+s^2)/2$. The latter maps $(x,y,z)\in\Gamma$ to the diagonal triple with entries $(x+y+z)/2$ minus $s(x,y,z)$. This is integral and pairs integrally with $\Gamma$, giving a trivial commutator. Since $s=r^4$, the order-three centralizer projects this oscillator series to integer powers, giving $P_3(1/h)$.

For a four-cycle, $r$ is a quarter-turn on the first two coordinates and fixes the third. Its projected invariant lattice is $\Lambda$, and the anti lattice $\{(x,y):x+y\in2\Lambda\}$ equals $(1-r)\Gamma$. The fixed sublattice on the third line is $2\Lambda$, so only $v=0$ has zero momentum. Only $t=s^{\pm1}$ in its cyclic centralizer negate that line. Each contributes weight $1/8$. The fixed line gives $h_2$. The remaining fractional oscillators have exponents $2n+1/2,2n+3/2$ for $n\ge0$, with opposite phases $\pm i$. For example,

$$
 h(q)h(i\sqrt q)
 =-i\,q^{-3/2}
 \prod_{m\ge1}(1+q^{2m})^{-24}
 \prod_{n\ge0}(1+i q^{2n+1/2})^{-24}(1-i q^{2n+3/2})^{-24}.
$$

Here $s^2=r^2$ has phase $-1$ on the vacuum from a double rotation. The two conjugate choices of square root are paired with the oscillators as in the table. The mixed permutation sign fixes the overall minus. In particular this term starts $6q^{-1}-656+\cdots$.

### Identity permutation and the finite ground space

Here $r=-I$ and there is no invariant direction. Use the finite Heisenberg construction with commutator $(-1)^{\alpha\cdot\beta}$ on $\Gamma/2\Gamma$. The radical is represented by $(0,0,2\mu)$ for $\mu\in V$. Reduction of all three entries modulo $2$ gives the quotient $\{(x,y,z)\in V^3:x+y+z=0\}$ of dimension $44$ over $\mathbb F_2$. Its pairing in the first two coordinates is the off-diagonal hyperbolic pairing on $V\oplus V$. Each central character $v$ therefore has a representation of dimension $2^{22}$, realized on $\mathbb C[V]$. For general background on the twisted group algebra construction see [Dong and Nagatomo](https://arxiv.org/abs/math/9808088). The K3 lattice is indefinite, so we use the finite algebra here without assuming a theorem about a positive-definite chiral vertex algebra applies to the full theory.

Define the normalized Fourier matrix $A_{xy}=2^{-11}(-1)^{x\cdot y}$, the diagonal $B_{xx}=\chi_x$, and $X_v|x\rangle=|x+v\rangle$, $Z_v|x\rangle=(-1)^{x\cdot v}|x\rangle$. The K3 Gauss sum gives $A^2=B^2=(AB)^3=1$. A signed lift of the coordinate permutations uses generators $-A,-B$. Realize the three nontrivial even sign changes by $\chi_v X_v,\chi_v Z_v,X_v Z_v$. Conjugation by $A$ exchanges the first two, and conjugation by $B$ exchanges the first and third. These are explicit matrices for the semidirect product. Their traces in the five temporal classes are

$$
 2^{22},\quad -2^{11},\quad 2^{22}\delta_v,\quad 1,\quad -2^{11}\delta_v .
$$

Multiplying by class sizes $1,6,3,8,6$ and by the respective half-frequency oscillator products $h^{-3}, (hh_2)^{-1},h/h_2^2,h_3^{-1},h/h_4$ gives the identity row. This verifies the stated ground traces by a finite representation. The matching with the lattice sectors uses the indicated choice of the signed action.


## Checking the component exchange without identifying the two vectors

A useful verification applies the torus exchange to the **individual** commuting pairs. Take $\tau'=-1/(2\tau)$ and denote by $H_{d,b}(\tau)=h(e^{2\pi i(\tau+b)/d})$. In the temporal calculation group the terms by the cycle type of the permutation $t$ accompanying reflection. In the next table $h,H$ are evaluated at $\tau'$.

| Type of $t$ | Temporal terms grouped by the future spatial type |
|---|---:|
| $1$ | $\delta_v(h^3/192-hH_{2,0}/16+H_{3,0}/6)+H_{2,0}^2/(16h)-H_{4,0}/(4h)$ |
| $2$ | $-\delta_v hH_{2,1}/16-\chi_v/8$ |
| $2+2$ | $H_{2,1}^2/(16h)-H_{4,2}/(4h)$ |
| $3$ | $\delta_v(h_3+H_{3,1}+H_{3,2})/6$ |
| $4$ | $-(H_{4,1}+H_{4,3})/(4h)$ |

The finite Fourier transform sends $\delta$ to $2^{-11}\mathbf1$, $\mathbf1$ to $2^{11}\delta$, and $\chi$ to itself. Apply it to each row. The following identities give exactly the five spatial expressions, where the right sides now use $q=e^{2\pi i\tau}$.

$$
 \begin{aligned}
 h(\tau')&=4096/h,& H_{d,0}(\tau')&=4096/h_d,\\
 H_{2,1}(\tau')&=-h_2/h,&H_{4,2}(\tau')&=-h_4/h_2,\\
 h(3\tau')&=4096/H_{3,0}(\tau),&
 H_{3,b}(\tau')&=4096/H_{3,b}(\tau)\quad(b=1,2),\\
 H_{4,b}(\tau')&=h((-i)^b\sqrt q)\quad(b=1,3).
 \end{aligned}
$$

In this display $h$ with a modulus argument abbreviates the eta quotient. The first line follows from Dedekind inversion, the second from $h(\sqrt q)h(-\sqrt q)=-h(q)$. For the third line use invariance of $h$ under $\Gamma_0(2)$ with matrix $\left(\begin{smallmatrix}(1+2b^2)/3&b\\2b&3\end{smallmatrix}\right)$ acting on $-3/[2(\tau+b)]$. For the last line use $\left(\begin{smallmatrix}b&(b^2-1)/4\\4&b\end{smallmatrix}\right)$ acting on $(2\tau-b)/4$. The coset-independent terms and signs of the spatial trace are thus consistent with a specific Fourier exchange. This is a putative transformation between distinct temporal and spatial vectors.

## Restoring a center

The natural integral extension of the negation of relative coordinates to $\Lambda^4$ is negation of every coordinate. Its reflected center contributes $h/2$ in time and $2^{11}/h$ in space. These factors have weight zero. Their leading powers and constants differ. The ratio table at the top divides each series by its own leading coefficient.

One can instead add a decoupled unreflected center with the ordinary insertion saturating its fermion modes and remove its lattice theta series as in the ordinary K3 calculation. Its oscillator factors are $G(q)$ and $G(q^2)$, up to constant normalizations. The spatial zero-flux coefficients then start $5/32,-9/4,441/8,-992$, the temporal ones $11/64,15/4,63,677$. The geometric extension that fixes the center acts by $x_i\mapsto -x_i+\tfrac12\sum_jx_j$. It preserves the invariant sublattice of even total momentum, but fails to preserve the full lattice $\Lambda^4$ at primitive odd total momentum. Tensoring an independent free center is a possible prescription. It does not follow automatically from the integral lift on four wrapped strings.

Wu's [equations (4.8), (4.13) and footnote 2](https://arxiv.org/pdf/0802.2047#page=8) describe a normalization choice. The symmetric one gives $1/E=(G(q)G(q^2))^{1/2}$, so $q^{3/2}/E=1+12q+102q^2+\cdots$. The value $12$ follows immediately from that completion of the relative constant. The microscopic calculation alone cannot select it.

## Reproduction

Run the following in this directory.

~~~sh
python3 -I check.py
~~~

[The script](check.py) enumerates the commuting $S_4$ pairs, checks the rank-one signs in every sector, computes the temporal and spatial series separately, and tests their Laurent polynomial forms through $q^{16}$. For each spatial class it also constructs the products directly from the oscillator frequencies and compares them with the table. It verifies the finite Weyl representation on one hyperbolic plane before tensoring eleven copies. [Recorded results](check.txt) include each spatial class. The two all-orders difference identities are product identities proved above. No numerical test of a power series establishes the identification with interacting Vafa–Witten theory.
