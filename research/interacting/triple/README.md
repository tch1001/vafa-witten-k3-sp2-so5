# Three coincident point defects and the fourth flux ratio

**Result within the local model.** At length three the point multiplicity space has group $O(3)$. Its nonzero nilpotent Higgs fields make a measurable difference. Including them gives
$$
 [q^4]\frac{Z_e}{Z_o-Z_e}=2126578176,
$$
in agreement with the [spatial torus trace](../../outer-twist/global/README.md). Restricting the very same chart to zero Higgs gives $2126606976$, larger by $28800$. This is a fourth-coefficient test. The numerical difference happens to equal the earlier discrepancy in a different quantity at charge five.

The assumptions on the quadratic self-dual chart, the class of graded objects, the rational groupoid limit and the Euler numbers of the base strata are the same as in the [length-two calculation](../nullcone/README.md). This time we specify the **joint nullcone** of the extension and Higgs coordinates. Semisimple Higgs elements with nonzero eigenvalues are outside this fibre. No assertion about an interacting compactification or a theorem identifying its integration measure is made.

## 1. Local representation and weight

Let $W$ be the three-dimensional quadratic multiplicity space at a point. Write $V$ for the self-dual extension space. The Higgs potential on the stack chart is $f=\langle\phi,\mu(x)\rangle$ for the quadratic moment map of $V$. The critical equations are $\mu(x)=0$ and $\phi x=0$. The group is a finite hull stabilizer times $O(W)$, or $O(2)_X\times O(W)$ when the bundle part is $X\otimes\mathbb C^2$ with $\dim\operatorname{Ext}^1(X,X)=2g$. We suppress the zero-weight motions of the base. With torus axes $e_1$ for the bundle and $e_2$ for the point, the moving weights in the doubled case are

| Opposite pair | Dimension per sign | Representation |
| --- | ---: | --- |
| $2e_1$ | $2g$ | traceless symmetric bundle multiplicity motions |
| $e_2,2e_2$ | 2 each | two copies of $\operatorname{Sym}^2_0 W$ |
| $e_1,e_1+e_2,e_1-e_2$ | 2 each | two copies of the tensor product of the multiplicity spaces |

Here $W$ has weights $0,\pm e_2$. For a finite hull retain only the second row and four copies of $W$. The odd orthogonal group is $SO(3)\times\mu_2$. The two rational forms have the same order and identical counts, so the effective denominator for the point is $G=t(t^2-1)$, the order of $SO(3)$ over a finite field of odd size $t$. Central signs on the mixed arrows give the same dimension counts. In the nonsplit form of the bundle plane rationality exchanges its two weights.

### Why the critical weight is +1 in this chart

At $\phi=0$ rotate the Higgs coordinate by a unit complex number. The function rotates with weight one and the action fixes the point, so the local monodromy is the identity. The Lefschetz number of local monodromy at a critical point is zero by [A'Campo's theorem](https://arxiv.org/abs/2104.05385). Thus the Milnor fibre has Euler number zero. The same reasoning works even where the terms of the moment map have linear parts in local coordinates.

At a nonzero nilpotent Higgs field the bundle component is zero. Slice the point component transversely to its orbit as $e+s f_-$ in an $\mathfrak{sl}_2$ triple. The spin-two representation $\operatorname{Sym}^2_0 W$ has rank four for both nonzero nilpotent and nearby semisimple actions. Its paired copies give an even nondegenerate quadratic block with smooth spectators. For a finite hull the spin-one action has constant rank two as well. In the doubled case, with bundle Higgs coordinate $a$, the mixed block pairs the opposite bundle weights by the matrix $aI+\rho(e+s f_-)$. An invertible two-by-two minor and determinant $a(a^2-cs)$, $c\ne0$, reduce this matrix by analytic row and column operations to two unit entries and $a\beta$, where $\beta=a^2-cs$ is a coordinate. Up to smooth variables, the resulting potential has the form
$$
 \sum_i p_i q_i+a\left(\sum_j X_jY_j+\beta\langle u,v\rangle\right).
$$
At the nilpotent base point $a=p_i=q_i=0$. Rotating $a$ and the $p_i$ gives the same weight-one argument. In the finite case only the quadratic terms are needed. By [Behrend's critical-locus formula (4)](https://arxiv.org/pdf/math/0507523#page=8) the atlas sign and the smooth stack pullback leave sign $(-1)^{\dim V}=+1$. The orbit directions split off in the slice have even dimension. This check uses the indicated potential on the full chart before restricting to the graded fibre.

## 2. A finite-stabilizer hull

Every nonzero unstable extension at zero Higgs has one attracting isotropic line of $W$. Indeed the positive spin-one and spin-two spaces are binary forms of degree two and four with a root of multiplicity strictly greater than half the degree. For each occupied summand that root is unique, and a weakly compatible line must give the same root. There are $t+1$ choices. The positive space has dimension $4+4=8$. The moment map vanishes since its positive root has weight one and each quadratic monomial has weight at least two.

At nonzero nilpotent Higgs there are $t^2-1$ choices. The line is fixed, the two spin-two copies each retain the highest weight, and the four spin-one copies do likewise. The fixed positive space has dimension six. With one step of flag weight $-1/2$ the results are
$$
 \lim_{t\to1}\frac{(t+1)t^8/2-t}{G}=15/4,\qquad
 \lim_{t\to1}\frac{(t^2-1)t^6}{2G}=1/2 .
$$
The subtraction by $t$ counts the origin once in the unflagged zero-Higgs space. The total weight is $17/4$.

## 3. Doubled hull and zero Higgs

For a split bundle plane, the directions of one-parameter subgroups form a graph with two poles (the two bundle lines), joined by $t+1$ paths (the isotropic point lines). Each path has four edges, separated by two diagonal rays and the pure point ray. An edge is a two-step flag with a specified order. Its interior requires strict attraction in a generic direction. A vertex is a one-step flag and allows zero weight.

Write $C$ for the sum of the strictly attracting counts on the open edges and $R$ for the sum of the strictly attracting vertex counts, each vertex multiplied by its degree minus one. Then
$$
 N=C-R+t,\qquad F_1=2C-R,\qquad F_2=C.
$$
To see this, the strict directions for a nonzero unstable tuple form a connected tree of compatible chambers and intervening rays. Any two flags lie in a common apartment, obtained by using two distinct isotropic point lines as the opposite lines of $W$. Strict inequalities along the shorter arc between two attracting directions persist by positive linear combination. A cycle would include both opposite poles, impossible for a nonzero tuple. At a strict vertex every adjacent edge works. A weakly compatible vertex is incident to an attracting edge by perturbation towards a strict direction in a common apartment. If two incident edges work, their common vertex is strict, by taking positive combinations in an apartment. Thus the edges count the tuple once after subtracting the excess at internal vertices, and the weak flags are the incident vertices. For the zero tuple the full graph has Euler characteristic $1-t$, accounting for the $+t$ in $N$. With bundle plane nonsplit only the pure point ray can be rational. For a rational unstable tuple an attracting direction can be taken rational, equivalently by the rational instability criterion. The pure point direction follows also by reflecting the bundle grading and using convexity. No bundle isotropic line is rational in this form.

Set $a=t^{2g+2}, b=t^4, c=t^2$. In an edge with dominant bundle grading there are $A_X=abc^2$ solutions. In a point-dominant edge the only possible nonzero component of the moment map is the point root. It pairs the two-dimensional $e_1$ space with the $-e_1+e_2$ space by a nondegenerate pairing (up to interchanging bundle signs). There are $t^2+(t^2-1)t$ solutions for these two vectors, including the zero first vector. The count is $A_P=t^{2g+6}(t^2+(t^2-1)t)$. On the strict bundle, point and diagonal rays the counts are $ac^2,bc^2,abc$. Therefore
$$
 C=2(t+1)(A_X+A_P),\qquad
 R=2tac^2+(t+1)bc^2+2(t+1)abc .
$$
The split contribution is the limit of $(3C/8-R/2+t)/(2(t-1)G)$, namely $15g/4+15/2$. The nonsplit one is the limit of $((t+1)bc^2/2-t)/(2(t+1)G)$, namely $15/16$.

## 4. Doubled hull and nonzero nilpotent Higgs

There are $t^2-1$ nonzero nilpotents, each selecting one path in the graph. Its two end vertices cannot be strict for a nonzero point Higgs field. The kernel retains two highest spin-two modes, the two copies of the highest spin-one modes at each bundle sign, and the bundle motions. Their occupied point weights cannot add to the root weight one in the point moment map. Opposite bundle motions cannot both occur. All moment equations therefore hold on these positive spaces.

Per nilpotent the two bundle-dominant edges have $t^{2g+4}$ solutions each. The two point-dominant edges have $t^{2g+6}$ each. The strict diagonal counts are $t^{2g+4}$ and the strict point count is $t^6$. Use
$$
 C'=2(t^2-1)(t^{2g+4}+t^{2g+6}),\qquad
 R'=(t^2-1)(2t^{2g+4}+t^6).
$$
There is no origin correction. The split limit of $(3C'/8-R'/2)/(2(t-1)G)$ is $g/2+1/4$. The nonsplit limit of $(t^2-1)t^6/(4(t+1)G)$ is $1/8$. Summing all four terms gives
$$
 \boxed{w_{3,g}=17g/4+141/16=(17/4)(g+1/4)+31/4.}
$$
The excess over the finite-hull weight times the bare doubled weight is independent of $g$. Dropping nilpotent Higgs fields would give excess $15/2$ instead.

## 5. From local weights to the fourth coefficient

For three distinct points the Euler factor is $\binom{24}3$. For a double and a simple point it is $24\cdot23$. For one triple point it is 24. On a doubled hull the first two support types use the [previous torus calculation](../nullcone/README.md), replacing $g$ by $g+3$ at three simple points and by $g+1$ in the double-point weight when the other point is simple. Each simple point adds two positive bundle directions. The finite hull weights there are 1 and $13/4$.

An independent way to organize the result uses the local series through length three
$$
 W(x)=1+x+\tfrac{13}4x^2+\tfrac{17}4x^3,\qquad
 H(x)=x+\tfrac72 x^2+\tfrac{31}4x^3.
$$
The doubled-hull excess on several points adds once per distinguished support, multiplying by the finite weights at the remaining points. This follows from the explicit three support types above. Hence the common point factor is $W(q)^{24}$ and the excess after dividing it out is
$$
 24H(q)/W(q)=24q+60q^2+48q^3+O(q^4).
$$
These are precisely the first three terms of the [divisor-sum correction](../diagonal/README.md). Also $W(q)^{24}=1+24q+354q^2+3920q^3+O(q^4)$, which differs from the spatial oscillator series by the common factor $1+6q^2+O(q^4)$. This neither determines higher coefficients nor selects a four-dimensional normalization.

Using the [prior bundle inputs](../../2026-12-18-stable-growth/stable-growth.md), the assembled numbers through the available length are

| Flux | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Odd | $1/4$ | 306 | $211299/2$ | 10579396 | — |
| Nonzero even | 0 | 306 | 105648 | 10579396 | 532278432 |

Thus $D_3,\ldots,D_6=(1/4,0,3/2,0)$. Charge seven in odd flux would require length four and is unnecessary at this order. The [exact check](check.py) computes the local residues, sums the three support types and divides the resulting series before comparing to the independently expanded spatial vector. It also turns off the nilpotent terms as a sensitivity test. See the [recorded output](checks.txt).

The next independent test is length four. Its $O(4)$ point group has rank two even before including the doubled bundle. The nullcone and critical weights computed here do not cover that case. The earlier [zero-flux rank-one failure](../../2026-12-18-defect-strata/defect-strata-self-dual-model.md) also remains a limitation.
