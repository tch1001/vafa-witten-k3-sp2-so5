# The weight at the 48 special points (odd SO(5) flux, charge 4, strict vector rule)

Status (17 Dec 2026): local model derived by hand, its normal cones computed in Macaulay2, the stratum numbers checked by point counts over three finite fields. No Lean. No existing repo file was changed.

Scripts and outputs: `scripts/` in this folder.
- `conelib.m2`: normal cone of an ideal, its components, multiplicities and supports, with built-in consistency checks.
- `check_cones.m2`: the slice at a special point and the two neighbouring strata.
- `unsliced_check.m2`: the same computation on the full framed equations, without the hand-made slice.
- `fixed_points.m2`: the torus-fixed repeated-point defects, with Higgs field.
- `strata_count.py`: point counts of the strata over $\mathbb F_3,\mathbb F_5,\mathbb F_7$ and the assembly of the count.

Notation as in `../2026-12-16-shift-and-flux/charge4-flux-count.md` section 5: $S$ is the K3 surface, $V_p=U\oplus G_p$ with $U=\langle e_1,e_2\rangle$ the trivial hyperbolic plane and $G$ the rigid rank-3 bundle, a type (iii) defect is a plane of normals $R\subset V_p$ with quotient $Q=k_p^2$. "SP2" is $Sp(2)$.

## 1. Result

**The weight at the 48 special points is $w=+2$.** It is the sum of three pieces that meet there: $+1$ from the family of bundles, $-2$ from the family of point defects (the Quot scheme), and $+3$ from a non-reduced piece of multiplicity 3 that the earlier count did not see.

The same local model changes two more weights of the charge-4 note, because the non-reduced piece is not confined to the 48 points:

| locus of repeated-point defects (type iii) | Euler number | earlier weight | weight in the local model |
|---|---:|---:|---:|
| $a\neq0$ (generic plane $R$) | $24\cdot(3-\tfrac32)$ | $-2$ | $-2$ |
| $a=0$, $R$ not isotropic, not torus-fixed | $24\cdot(7-3)$ | $-2$ | $+1$ |
| the 48 special points ($a=0$, $R$ isotropic) | $48$ | $-2$ ($w$ unknown) | $\mathbf{+2}$ |
| torus-fixed planes $R\subset G_p$ | $72\cdot\tfrac14$ | $0$ | $+3$ |
| vertices $R=U_p$ | $24\cdot\tfrac14$ | $-3$ | $-3$ |

Here $a=\det(i|_U)$ is the function of section 3.2; $a=0$ means that $R^\perp$ contains a vector of $U$. Euler numbers are written as objects minus half the equality flags.

Effect on the odd-flux count at charge 4 (per odd class, strict vector rule):

| | $a_{\rm odd}(4)$ | minus $a_{\rm even}(4)=306$ |
|---|---:|---:|
| charge-4 note (weight $-2$ at the 48 points) | $-5838$ | $-6144$ |
| only the 48 points changed to $w=+2$ | $-5646$ | $-5952$ |
| all weights of the local model | $-5304$ | $\mathbf{-5610}$ |
| bridge prediction, shift $9/2$ | | $3$ |
| bridge prediction, shift $5$ | | $16$ |

So pinning $w$ does not bring the strict vector rule anywhere near 3 or 16. The count is dominated by the cyclic half-charge defects ($-5736$), which the local model does not touch.

How sure.

- **Medium to high**: $w=+2$ for the strict vector rule. The multiplicities $1,1,3$ are machine-checked for the stated equations, in the slice and in the full equations, over two primes. The equations are derived by hand (section 3). Their key term, the gluing equation $t\,a=0$, agrees with the obstruction $c\,xy$, $c\neq0$, that `odd-flux-rule.md` section 5.3 found independently from an Ext computation.
- **Medium**: the changed weights $+1$ and $+3$ away from the 48 points. They follow from the same equations plus one line-bundle argument (section 3.2).
- **High**: whatever $w$ is, the strict vector rule misses 3 and 16 by thousands.
- **Does $w$ depend on the odd-flux rule?** Yes. $w=+2$ is the Behrend weight of the strict rank-5 moduli stack at those points. `odd-flux-rule.md` argues that this rule should be replaced by twisted rank-4 symplectic sheaves. In that rule the same 48 points sit on a normal crossing of two smooth branches and get weight $1+1=2$. The two values agree by arithmetic ($1-2+3$ against $1+1$), not for a structural reason I can see. The spinor germ is exactly the part $X=Y=0$, $Z=0$ of the vector germ below, which is $\{t\,a=0\}$, so the two notes agree on the geometry.

## 2. What the 48 points are

They are the sheaves
$$E=\mathcal O\perp S_0\otimes S_0',\qquad S_0'=\ker(S_0\to k_p),$$
the non-locally-free limits of the bundles $\mathcal O\perp S_0\otimes S_-$, $S_-\in M_{10}$. They form $\mathbb P(S_0)$, a $\mathbb P^1$-bundle over $S$ with $e=48$, a divisor in the fourfold $M_{10}$.

In the Quot description of the charge-4 note they are the type (iii) points whose plane of normals $R$ is **totally isotropic and perpendicular to a unit vector $u\in U$**. Then $R$ is an isotropic plane of the nondegenerate 4-space $u^\perp=\langle u'\rangle\oplus G_p$, one of its two rulings; $-1_U$ swaps the rulings, so modulo the torus there is a $\mathbb P^1$ of them over each $p$. The symmetry group is $\mu_2$ (the reflection in $u$), and there are no equality flags: $d(\ell_i)+d(\ell_i^\perp)=3$.

At these points two families meet: the 4-dimensional family of bundles $M_{10}$ and the 11-dimensional family of sheaves with two half-charge defects (the Quot scheme modulo $O_2$). The Quot chart is therefore not the whole local model, which is why the charge-4 note could not weigh them.

## 3. The local model

### 3.1 Framed orthogonal sheaves near a repeated point

A strict orthogonal sheaf is a torsion-free $E$ with a symmetric $q:E\to E^\vee$. Since $\mathrm{Hom}(E,E^\vee)=\mathrm{Hom}(E,R\mathcal{H}om(E,\mathcal O))$, such a form is a map from the monad of $E$ to the dual monad. For a framed sheaf on the plane with $c_2=n$ and framing $W=\mathbb C^5$ with its form $\Gamma$, the monad data are the usual $(B_1,B_2,i,j)$ on $K=\mathbb C^n$, and the map of monads is one more linear map $\Omega:K\to K^*$ with
$$\Omega^T=-\Omega,\qquad \Omega B_a=B_a^T\Omega,\qquad j=\Gamma^{-1}i^T\Omega,\qquad [B_1,B_2]+i\,\Gamma^{-1}i^T\,\Omega=0,$$
stable, modulo $GL(K)$. Two known cases are inside this family. $\Omega=0$ gives $j=0$ and commuting $B_a$: the Quot scheme of $\mathcal O^5$ with the restricted form. $\Omega$ invertible gives the usual description of $SO(5)$ instantons with gauge group $Sp(K)$.

For $n=2$ write $\Omega=t\,\omega_0$ and let $X,Y\in\mathfrak{sl}_2\cong\mathbb C^3$ be the traceless parts of $B_1,B_2$ (the traces move the centre of mass). The equations become
$$t\,X=0,\qquad t\,Y=0,\qquad X\times Y=t\,Z(i),$$
where $Z(i)\in\mathbb C^3$ is the Gram matrix $i\,\Gamma^{-1}i^T$ of the plane $R$ (so $Z=0$ exactly when $R$ is isotropic) and $X\times Y$ stands for the commutator. At $t=0$ this is the Quot scheme: $X\times Y=0$ is the cone over $\mathbb P^1\times\mathbb P^2$ (two parallel displacement vectors), and $X=Y=0$ is the type (iii) locus. At $t\neq0$ it forces $X=Y=0$ and $Z=0$: the one-instanton family, which over the isotropic planes $OG(2,5)=\mathbb P^3$ is the total space of $\mathcal O(-2)$. The first-order direction $t$ exists only at isotropic $R$. Where $Z\neq0$ one can solve $t=(X\times Y)_3/Z_3$, and then $t^2=0$, $tX=tY=0$: the variable $t$ survives as a nilpotent.

### 3.2 Gluing into the K3 surface

For the global sheaf the local-to-global sequence reads
$$0\to H^1(\mathcal A)\to T^1\to H^0(\mathcal T^1)\to H^2(\mathcal A)=\mathfrak{so}(2)^*,$$
with $\mathcal A$ the sheaf of infinitesimal isometries; $H^2(\mathcal A)=H^0(\Lambda^2(\mathcal O^2\oplus G))^*$ is one-dimensional, spanned by the rotation $J$ of $U$. So the moduli stack is locally the framed model cut by **one** more equation $\kappa$, modulo $O_2$.

- The first-order obstruction of a framed deformation is the pairing of $J$ with $j\,i\in\mathfrak{so}(W)$ (the leading term of the framed sheaf at infinity). With $j=\Gamma^{-1}i^T\Omega$ this is
$$\langle J,\,j\,i\rangle=\Omega(i e_1,i e_2)=t\,a,\qquad a=\det(i|_U).$$
  $a$ vanishes exactly when $R^\perp\cap U\neq0$.
- $\kappa$ vanishes on the Quot scheme, whose ideal in the framed ring is $(t)$, so $\kappa=t\,h$. The colon ideal of $t$ is $(X,Y)$, so $h$ restricted to the type (iii) locus is well defined up to a unit. Over each $p$ that locus is $Gr(2,5)$, $t$ is the tautological section of $\Lambda^2K^*$, and so $h$ is a section of $\Lambda^2K=\mathcal O_{Gr}(1)$. Sections of $\mathcal O_{Gr}(1)$ are determined by their restriction to $OG(2,5)$ (both spaces are $\Lambda^2W^*$), and on $OG(2,5)$ the first-order computation gives $h=a$. Hence $h=a$ on all type (iii) points, up to a unit.
- Terms of higher order in $t$ can be absorbed into the coordinate $a$ where $Z=0$, and vanish where $Z\neq0$ because $t^2=0$ there.

Check against geometry: at $t\neq0$ the equation leaves the instantons over $\{a=0\}\cap OG(2,5)$, a quadric surface in $\mathbb P^3$, which after the centre of mass and the torus quotient is 4-dimensional and meets $t=0$ in the special locus. That is $M_{10}$ near its divisor $\mathbb P(S_0)$. The tangent space at a special point comes out as $2+12=14$ both from the sequence above and from the chart.

### 3.3 The slice at a special point

At a special point $Z$ and $a$ are four independent coordinates on $Gr(2,5)$ ($OG(2,5)$ is smooth of codimension 3 and $\{a=0\}$ cuts it in a quadric that is smooth along the special locus). The chart of the stack before the $O_2$ quotient is therefore $\mathbb C^2_p\times\mathbb C^2\times\Sigma$ with $\Sigma\subset\mathbb C^{11}$ the slice
$$\boxed{\;t\,X=0,\qquad t\,Y=0,\qquad X\times Y=t\,Z,\qquad t\,a=0\;}\qquad (X,Y,Z\in\mathbb C^3;\ t,a\in\mathbb C).$$
Its reduction has two components: the Quot slice $\{t=0,\ X\times Y=0\}$ of dimension 8, and the line $\{X=Y=Z=0,\ a=0\}$ with coordinate $t$, the family of bundles. The scheme is not reduced along $\{X=Y=0,\ t=0,\ a=0\}$.

### 3.4 The neighbouring strata

- $a\neq0$ (any $Z$): $t=0$, the chart is the Quot chart, the cone $X\times Y=0$.
- $a=0$, $Z\neq0$, not torus-fixed: eliminate $t$; with $q=X\times Y$ the chart is
$$q_1=q_2=0,\qquad q_3X=q_3Y=0,\qquad q_3\,a=0\qquad\text{in }\mathbb C^7,$$
  times $\mathbb C^7$. The cone $q=0$ carries an embedded point.
- Torus-fixed $R\subset G_p$: here $i|_U=v\in\mathrm{Mat}_{2\times2}$ are four coordinates of torus weight $\pm1$ and $a=\det v$ vanishes to second order. With the Higgs field $z\in\mathfrak{so}(2)$ the chart is
$$q_1=q_2=0,\qquad q_3X=q_3Y=0,\qquad q_3\det v=0,\qquad z\,v=0\qquad\text{in }\mathbb C^{11}.$$
- Vertex $R=U_p$: $a$ is a unit, so $t=0$ and the chart is the Quot chart with Higgs field, as in the charge-4 note: $X\times Y=0$, $z\cdot(\text{coordinates of nonzero weight})=0$ in $\mathbb C^{13}$.
- Cyclic defects (types i, ii): one of $X,Y$ is a unit, so $t=0$. Nothing changes there.

## 4. Behrend weights

By Behrend, $\nu=\mathrm{Eu}(c)$ with $c=\sum_{C'}(-1)^{\dim\pi(C')}\,\mathrm{mult}(C')\,[\pi(C')]$ over the components $C'$ of the normal cone. The stack weight is $(-1)^{\dim O_2}\,(-1)^{d}\,\nu_{\rm model}$ with $d$ the number of trivial directions of the chart. Euler obstructions at the vertex of a cone over a smooth projective variety are $\chi$ minus $\chi$ of a hyperplane section: 2 for the cone over $\mathbb P^1\times\mathbb P^2$ and 2 for the cone over a quadric surface.

Macaulay2 output (`check_cones.out.txt`, `fixed_points.out.txt`), each run over $\mathbb F_{32003}$ and $\mathbb F_{101}$ with the same result. The library asserts that the cone has the dimension of the ambient space, is pure, and that its degree is the sum of multiplicity times degree of the components. It returns line with multiplicity 1 and origin with multiplicity 2 for the test ideal $(xy,y^2)$, and the two components of multiplicity 1 of the repo's own charge-3 chart $\{Bu=0\}$ (`k3-main.md` section 4.2, ambient weight 3).

**Slice at a special point** ($d=4$, stack weight $=-\nu$):

| support | dim | mult | Eu | term |
|---|---:|---:|---:|---:|
| Quot slice $\{t=0,\ X\times Y=0\}$ | 8 | 1 | 2 | $+2$ |
| bundle line $\{X=Y=Z=0,\ a=0\}$ | 1 | 1 | 1 | $-1$ |
| $\{X=Y=0,\ t=a=0\}$ | 3 | 3 | 1 | $-3$ |

$\nu_\Sigma(0)=-2$, so $w=+2=(+1)+(-2)+(+3)$ in stack signs: bundles, Quot, embedded piece.

`unsliced_check.m2` repeats this on the full equations in the 17 variables $(X,Y,t,i)$ with $\kappa=t\det(i|_U)$: three components with supports of dimension 14, 7, 9 and multiplicities 1, 1, 3, all three through a special point, the last two not through a generic type (iii) point. This confirms the slice.

**$a=0$, $Z\neq0$** ($d=7$, stack weight $=+\nu$): main component (dim 5, mult 1, Eu 2) gives $-2$, the origin (mult 3) gives $+3$. Weight $+1$.

**$a\neq0$**: one component, mult 1. Weight $-2$, as in the charge-4 note.

**Fixed $R\subset G_p$, at $z=0$** ($d=4$, stack weight $=-\nu$):

| support | dim | mult | Eu | term |
|---|---:|---:|---:|---:|
| $\{z=0,\ q=0\}$ | 8 | 1 | 2 | $+2$ |
| $\{z=0,\ X=Y=0,\ \det v=0\}$ | 3 | 3 | 2 | $-6$ |
| origin | 0 | 6 | 1 | $+6$ |
| $\{v=0,\ q=0\}$ | 5 | 1 | 2 | $-2$ |
| $\{v=0,\ X=Y=0\}$ | 1 | 3 | 1 | $-3$ |

$\nu=-3$, weight $+3$. Without the non-reduced piece only the first and fourth rows remain and the weight is 0, the value of the charge-4 note.

**Vertex $R=U_p$, at $z=0$** ($d=2$): main component $+2$, $\{(X_1,Y_1,z)\}$ gives $-1$, origin with mult 2 gives $+2$. $\nu=3$, weight $-3$. This reproduces the charge-4 note.

At an $O_2$-fixed point with both lines as equality flags the rule gives $\nu(z=0)\big[\tfrac{L}{L^2-1}-\tfrac1{2(L-1)}\big]+\nu(z\neq0)\,\tfrac{L-1}{2(L+1)}\to\tfrac14\nu(z=0)$, as in the charge-4 note.

## 5. The count

`strata_count.py` counts the planes $R\subset\mathbb F_q^5$ of each stratum by brute force for $q=3,5,7$ and both forms of $O_2$, and compares with closed forms (all agree). Per point of $S$, for the semistable planes that are not torus-fixed:

| stratum | split count | anisotropic count | torus quotient | reflection-fixed | objects | $\ell_1$-flags |
|---|---|---|---:|---:|---:|---:|
| $a\neq0$ | $q^6-1$ | $q^6-1$ | 6 | 0 | 3 | 3 |
| $a=0$, not isotropic | $q^5+2q^4+2q^3-2q^2-2q-1$ | $q^5+2q^4+2q^3-2q-1$ | 13 | 1 | 7 | 6 |
| special | $q^2-1$ | $(q+1)^2$ | 2 | 2 | 2 | 0 |

They add up to the charge-4 note's $21,\,3,\,9$. Then
$$B_{\rm new}=24\Big[(-2)\big(3-\tfrac32\big)+(+1)\big(7-3\big)+(+2)\cdot2\Big]=24\cdot5=120\qquad(\text{earlier }-360),$$
$$F_{\rm new}=\tfrac{72}{4}\cdot(+3)=54\quad(\text{earlier }0),\qquad C=\tfrac{24}{4}\cdot(-3)=-18\quad(\text{unchanged}),\qquad A=-5736\quad(\text{unchanged}),$$
$$a_{\rm odd}(4)=276-5736+120+54-18=-5304,\qquad a_{\rm odd}(4)-a_{\rm even}(4)=-5304-306=-5610 .$$
With only the 48 points changed: $-6144+48\,(w+2)=-5952$.

The bridge wants 3 at shift $9/2$ and 16 at shift 5. Neither is in reach for any weight of ordinary size at the 48 points, as the charge-4 note already said. The reason is the size of the cyclic term $A$, which is a feature of the strict vector rule and is what `odd-flux-rule.md` removes.

## 6. Relation to `odd-flux-rule.md`

That note replaces the rank-5 rule by twisted symplectic rank-4 sheaves. Its dictionary (section 4 there) identifies the whole-charge defects with the type (iii) points with isotropic $R$, that is with $Z=0$ here, and drops everything else. Its germ at the 48 points is $\{xy=0\}\times\mathbb C^3$, with $y$ transversal to $\mathbb P(S_0)$ in $M_{10}$ and $x$ transversal to $M_{10}$. In the present coordinates $y=t$ and $x=a$, and setting $X=Y=0$, $Z=0$ in the slice of section 3.3 leaves exactly $t\,a=0$. So:

- the present model contains the germ of that note and confirms its normal crossing with a second derivation (there: $\mathrm{Ext}^2$ pairing and a Brill-Noether multiplicity; here: the $\mathfrak{so}(2)$ moment map);
- the weight 2 of that note at the 48 points and the $w=+2$ here are weights for two different rules. If the odd-flux rule is changed as that note proposes, the present $w$, the $+1$ and the $+3$ are no longer used, and the rest of this note is only a statement about the strict vector rule.

## 7. Derived, checked, assumed, not done

Checked by script
- the normal-cone components and multiplicities of all five charts, with the built-in consistency checks, over two primes;
- the slice against the full framed equations;
- the stratum counts over three finite fields for both forms of $O_2$, the Euler numbers, and the arithmetic of section 5.

Derived by hand, not machine-checked
- the framed equations of section 3.1 (maps of monads);
- the gluing equation $\kappa=t\,a$ up to a unit (first-order obstruction, then the $\mathcal O_{Gr}(1)$ argument);
- that $(Z,a)$ are independent coordinates at the special points;
- the Euler obstructions (2 for both cones) and the signs of section 4.

Assumed
- the framed model on the plane is a smooth cover of the local deformations of the germ of $(E,q)$, as for sheaves without a form;
- the rule's weight is the intrinsic Behrend function of the classical stack also where it is not a critical locus (the repo's modelling choice);
- from the charge-4 note, unchanged: the list of bundles (276), the cyclic term $A$, the even-class number 306, and the treatment of $O_2$-fixed points with factor $\tfrac14$.

Not done
- an independent derivation of the non-reduced structure along $a=0$ away from the 48 points (for example from the cotangent complex of the pair $(E,q)$ directly);
- the same analysis at charge 5.

## 8. References

- K. Behrend, *Donaldson-Thomas type invariants via microlocal geometry*, math/0507523 (the formula $\nu=\mathrm{Eu}(c_X)$).
- H. Nakajima, *Lectures on Hilbert schemes of points on surfaces*, chapter 2 (monads and framed sheaves).
- T. Gómez, I. Sols, *Stable tensors and moduli space of orthogonal sheaves*, math/0103150.
- This repo: `work/k3-main.md`; `research/2026-12-16-shift-and-flux/charge4-flux-count.md`; `research/2026-12-17-odd-flux-rule/odd-flux-rule.md` and `research/2026-12-17-check-306/charge4-even-306-check.md` (17 Dec).
