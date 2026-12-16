# A low-charge test of a counting rule for Sp(2) and SO(5)₊

**Research draft · 14 December 2026 · K3.** This note tests a proposed counting rule under explicit geometric and modular assumptions. The geometry below is an original working derivation for review. The cited papers supply ingredients. They do not claim the resulting Sp(2) series. The geometric arguments have not been formally verified.

## What the calculation says

Take a complex projective K3 surface S with Pic(S) = ℤH, H ample and H² divisible by four. For instance one can take a very general quartic surface. Write Sp(n) for the compact group with fundamental representation of dimension 2n. Write X for the **unhalved** zero-flux series of Sp(2), with the universal power of q removed. The proposed strict sheaf rule gives the following values.

| Charge k | Strict Sp(1) check | Strict Sp(2) sector X | One nonzero even SO(5) flux | One odd SO(5) flux |
|---|---:|---:|---:|---:|
| 0 | 1/4 | 5/32 | 0 | 0 |
| 1 | 0 | 0 | 0 | 0 |
| 2 | 30 | 15/2 | 0 | 0 |
| 3 | 3200 | **2400** | 0 | 1/4 |

**The first global test fails for this model with a shared zero sector.** The charge-three coefficient required by the other entries is **119/4**. The direct calculation gives **2400**. The discrepancy is 9481/4. There is no independent calculation here of the full liftable SO(5) compactification. Identifying its zero sector with X is a separate hypothesis. A direct, more tentative calculation in the five-dimensional representation finds a discrepancy already at charge one, detailed in §6.

This failure matters because the proposed rule already passes the ordinary rank-one checks. It shows why a successful SU(2) calibration alone cannot settle the physical answer. Neither 15/2 nor 2400 can presently be claimed as a physical Sp(2) coefficient.

## 1. Define the rule before using the counts

A **boundary object** is a limiting configuration that can have point singularities. Our first model allows torsion-free sheaves with a bilinear form that is nondegenerate off those points. Morphisms preserve the form exactly. In the orthogonal problem we also choose an orientation. On K3, a chosen volume form identifies a Higgs field with a skew-adjoint endomorphism Φ. Require the underlying sheaf with form to satisfy the [Gómez–Sols inequality, §5](https://arxiv.org/html/math/0103150#S5). For every isotropic subsheaf A, meaning the pairing vanishes on A, its Hilbert polynomial obeys

    P(A) + P(A⊥) ≤ P(E).

We use strict isometries even though the tensor conventions in that paper can permit rescaling. We choose the following numerical rule for this classical stack. A **flag** is a strictly increasing chain of nonzero saturated isotropic subsheaves preserved by Φ. Every member must attain equality in the displayed inequality. Write Fₘ for the stack with a flag of length m, so F₀ is the stack of objects. Pull the intrinsic Behrend function ν of F₀ back to every flag. It is a signed local weight that can differ at singular points. Use the compactly supported Hodge–Deligne realization, write L for the class of the affine line, and take both Hodge variables to 1 together after adding the terms.

    C = lim [ F₀ − ½ F₁ + ⅜ F₂ ] weighted by ν.

There are at most two steps in the ranks studied. These coefficients are the first terms of the binomial expansion with exponent −1/2. [Bu, §4.1](https://arxiv.org/html/2503.20667v1#S4.SS1) gives them for a different category. **Using them on all equality flags here is our independent modeling choice.** For example the plane O ⊕ Iₚ in §3 is allowed even though its factors have different reduced Hilbert polynomials. We neither invoke a general no-pole theorem for this choice nor assume a global virtual class. The limits below are computed directly. In particular [Bμ₂] = 1 in this realization, as follows by presenting it as the quotient of the multiplicative group by the square action of the same group.

For Sp(1), the alternating form amounts to a determinant trivialization. The inequality is ordinary Gieseker semistability. The [rank-one comparison](../outputs/strict-rank-one.html) accounts for the determinant and trace explicitly and relates the flag formula to [Tanaka–Thomas, §5.1](https://arxiv.org/pdf/1702.08488#page=22). In charge two the three contributions are 0 from distinct spectral points, −6 from repeated split points, and 36 from nonsplit length-two objects, giving 30. Removing the vertical Higgs direction changes 36 to 24 and fails the check. The [original pair calculation](../outputs/su2-reproduction-and-sp2-audit.html) reached the same answer using Joyce–Song sections.

## 2. A reduction valid through charge three

For Sp(2) take k = c₂(E). The inequality forces slope semistability. Indeed a maximal positive-slope destabilizing subsheaf is isotropic by the slope inequality for maps to its dual and violates the coefficient of degree one in the polynomial test. Passing to the double dual preserves slope semistability. A slope-zero semistable sheaf of rank r has at most r global sections. Saturate the span of a maximal generically independent family of sections. Its determinant has degree at most zero and has a section, hence is trivial. Determinant ratios make every other section a constant linear combination. For a bundle, equality trivializes the bundle.

Thus χ(E) = 8 − k and h²(E) ≤ 4 imply h⁰(E) ≥ 4 − k. Given a nonzero section s let A = O·s. The image J of pairing E with s obeys

    P(A) + P(A⊥) = P(E) + P(O/J).

So J = O. A local companion to s splits a trivial symplectic plane locally. In particular G = A⊥/A is torsion-free of rank two, det G = O and c₂(G) = k. It is Gieseker semistable. Indeed a saturated line in G lifts to a saturated isotropic plane K in E. Such a plane equals its orthogonal, so 2P(K) ≤ P(E) gives precisely the rank-two condition.

At k = 0 the same section bound and Bogomolov inequality make E trivial. Its Higgs stack is smooth of dimension zero, so the weight is one. Let aᵢ be the class of the Lie algebra modulo GLᵢ and bᵢ the analogous quotient for Sp(i). Affine unipotent parts cancel between each parabolic and its Lie algebra. The empty flag, line, plane and full flag give

    a₁ = L/(L−1),     a₂ = L³/((L−1)(L²−1)),
    b₁ = L²/(L²−1),  b₂ = L⁶/((L²−1)(L⁴−1)),
    b₂ − ½(a₁b₁+a₂) + ⅜ a₁²  →  5/32.

At k = 1 no such G exists. It has no section by Gieseker semistability, but χ(G) = 3 and h²(G) ≤ 2. This proves the zero in the second row.

At k = 2 or 3 we need the hull of G. A section of G would destabilize it, so h⁰(G) = 0. The rank-two bundle G** is self-dual and has χ ≥ 1, hence admits a section. With no divisorial zero, it exhibits G** as an extension of I_Z by O, where the length of Z is c₂(G**). If the length is one, Ext¹(Iₚ,O) = H¹(Iₚ)* = 0, so the extension cannot be locally free. If it is at least two, the intersection of that section with G has colength at most k−2 in O, strictly less than k/2 for k = 2,3. This contradicts semistability. Thus G** = O². We have

    0 → G → O⊗W → Q → 0,    dim W = 2,    length Q = k.
    h²(G) = 2,    h¹(G) = k−2,    H⁰(G) = 0.

Taking the locally split reduction by s on the double dual now gives E** = O⁴, since the two extensions by trivial bundles split by H¹(O) = 0. In a symplectic frame V = ℂs ⊕ W ⊕ ℂt of the hull, s pairs with t and W is the orthogonal plane. The restriction of the quotient map E** → E**/E to s⊥ kills s and is exactly W⊗O → Q. It surjects because E pairs onto O with s. The remaining image of t is a section of Q. Its class modulo W is an element of H¹(G).

To check the equality flags in this description, positive-degree subsheaves are excluded by the trivial hull. Negative-degree subsheaves give a strict inequality in degree one. For a saturated degree-zero subsheaf the determinant line is trivial, so its Plücker coordinates are constant. It is the intersection with a constant subspace R ⊂ V. Put d(R) = length of the image of O⊗R in Q. The required inequality is d(R)+d(R⊥) ≥ k. Equality is the precise flag test.

## 3. Charge two without assuming a product measure

When k = 2 the class of t vanishes. Choose its lift in E by subtracting a vector of W. The two global sections span a nondegenerate plane U, giving the intrinsic orthogonal splitting

    E = (O⊗U) ⊥ G.

Since H¹(E) = 0 the sections lift over small extensions and give a rank-two bundle in flat families by base change. The symplectic retraction splits it off in families. Since H⁰(G) = 0 and Φ is skew, both off-diagonal blocks of Φ vanish. Conversely every such split object passes the subspace test below. Thus the strict classical Higgs stack is a product, including infinitesimal deformations. Its intrinsic Behrend weight is a product by the [smooth-pullback and product rules](https://arxiv.org/pdf/0810.5645#page=37).

* A line inside U always attains equality. A line inside W does so precisely when its defect is one, since R⊥ then projects to the same W-line. A mixed line has positive defect and its orthogonal maps onto W, so cannot attain equality.
* For an isotropic plane R = R⊥ equality requires d(R) = 1. A surjective projection to W gives defect two. A zero projection would put the plane in the nondegenerate U. Thus R meets U in a line. Orthogonality forces it to split as a line in U plus a line of defect one in W.
* The same description works with Φ-invariance on the two lines. A complete equality flag in such a plane can start with either line. Mixed lines are excluded.

Write M,N for the object classes of the trivial block and G, and F,D for their one-line classes, all with ambient weights. For flag motives the reduced strata suffice. Lines, planes and both complete flags give

    MN − ½(FN + MD + FD) + ⅜(2FD)
      = (M − ½F)(N − ½D).

This proves factorization for the stated rule. The regular limits are 1/4 and 30, hence **X₂ = 15/2**. Our earlier product assumption had no such flag argument. This derivation still depends on which flags and which intrinsic weights one chooses.

## 4. Charge three and the change of symmetry

For k = 3, G is stable since χ(G) = 1 rules out equality for a line. Its Mukai vector (2,0,−1) is primitive and has square four. Its coarse moduli space T is smooth of dimension six and has the Euler number of the Hilbert scheme of three points by [Yoshioka, Theorem 0.1 and its corollary](https://arxiv.org/pdf/math/9907001#page=2). The coefficient of q³ in the [K3 Hilbert-scheme product](https://arxiv.org/pdf/2006.10368#page=18) is

    e(T) = binomial(26,3) + 24² + 24 = 3200.

The scalar automorphism of G acts with weight χ(G) = 1 on the determinant of cohomology. Twisting the universal family by the inverse of this line descends it to T. The remaining determinant-trivialization stack is a square-root gerbe, Zariski locally a product with Bμ₂, so has the same realization. This explains the base factor.

### 4.1 Two strata over each G

Now H¹(G) has dimension one. The class of t in H⁰(Q)/W is either zero or nonzero. In the first case E is split, with two sections. In the second it has a unique section line A. Using a shear t ↦ t+w plus the compensating change of W by multiples of s, one removes any W component of the lift. Rescaling s and t inversely identifies all nonzero classes. Conversely the resulting kernels are semistable. For a split kernel the same subspace argument as at charge two applies with each W-line of defect at least two. For a nonsplit kernel, a line outside A⊥ has orthogonal mapping onto H⁰(Q), so the sum of defects is strictly greater than three. A line in A⊥ other than A maps to a W-line of defect at least two. Its orthogonal contains it. A plane projects to H⁰(Q) with dimension at least two if it misses A, and otherwise contains a line in A⊥ independent of A. In either case its defect is at least two.

Consequently only lines of global sections give equality. There are no equality planes because three is odd. At a split object the symmetry group is SL₂ × μ₂. For a nonsplit object the group preserving A acts on s by a scalar a, on W modulo A by ±1 from the automorphisms of G, and on the quotient paired with s by a⁻¹. Preservation of the nonzero extension forces a = ±1 with matching sign. The W part of the shear must vanish, leaving only t ↦ t+cs and the simultaneous signs. Thus the group is the additive group times μ₂. Its Lie algebra gives an affine line of Higgs fields. The reduced parametrizations hold over strata of T by locally choosing frames, a lift of H⁰(Q)/W and a determinant. In particular neither residual μ₂ is counted by dividing by two.

### 4.2 Why the split stratum cannot be weighted as a smooth stack

Here is the local calculation that needs the most scrutiny. Work on a smooth local chart of T with a determinant trivialization. In the family of G the two sections of G* and the length-three quotient can be constructed locally by base change over the smooth reduced chart, as all fibre dimensions are constant. Choose a section q of H⁰(Q) spanning its quotient by W. A two-parameter transverse family maps O⊗(U ⊕ W) to Q by

    (v,w) ↦ u(v) q + image(w),     u ∈ U*.

Its kernel carries the restricted form. The group SL(U) acts on u, so this gives a map of the local base times [U*/SL(U)] to the sheaf stack before Higgs fields. At u = 0 the map on stabilizers is the inclusion of SL₂ into SL₂ × μ₂. On first-order deformations, obstruction to lifting the two sections is a map U → H¹(G). In the displayed family it is exactly u times the class of q, up to sign, so all such maps occur. When this obstruction vanishes, both sections lift. Their pairing stays nondegenerate, so the deformation splits and is a deformation of G up to change of symplectic frame. This gives precisely the six remaining tangent directions. It proves a tangent isomorphism, including the stabilizer Lie algebras.

For clarity, after pullback by a smooth atlas the source is smooth and the representable map is an isomorphism on ordinary tangent spaces at the chosen point. A minimal completed local presentation of the target is a quotient of a power series ring in that many variables. Its composite to the smooth source has invertible linear part, hence is an isomorphism of power series rings. The quotient ideal is therefore zero. This proves étaleness locally, without assuming an unobstructed target. The open étale locus contains the origin in each fibre under consideration and is SL₂-invariant. Every nonzero orbit has that origin in its closure, extending the calculation to the nonsplit stratum.

A skew endomorphism is an infinitesimal automorphism. The étale map identifies the relative Lie algebras of stabilizers, including on nonreduced test schemes. Up to the smooth base and the SL₂ action the Higgs chart is consequently

    Z = { (u,B) in ℂ² × sl₂  |  Bu = 0 },

using the symplectic identification U* ≅ U. This is a complete intersection of two equations of the expected dimension three. Its two components are the affine three-space of matrices at u = 0 and the closure Y of the locus u ≠ 0. Both are generically smooth, hence their cycle multiplicities are one and the complete intersection is reduced.

The second component is the cone over the smooth rational normal scroll of type (1,2). Indeed over a line ℓ ⊂ U we have u ∈ ℓ and B ∈ Sym²ℓ under sl₂ ≅ Sym²U. Off the origin these data uniquely recover ℓ and give a smooth locus. The projectivization is the ruled surface from O(−1) ⊕ O(−2) over the projective line. Its Euler number is four. A general hyperplane cuts a section of Euler number two, since the linear and quadratic coefficients have no common zero. Thus the Euler obstruction of Y at the vertex is 4 − 2 = 2 by [Aluffi, Proposition 3.17](https://www.math.fsu.edu/~aluffi/archive/paper503.pdf#page=15).

For a complete intersection the normal cone is a vector bundle. [Behrend, §§1.1–1.2](https://arxiv.org/pdf/math/0507523#page=7) therefore gives the signed sum of the Euler obstructions of the components. The chart sign (−1)³ cancels the smooth SL₂ atlas sign, and the base dimension is even.

| Locus | Ambient weight ν | Unweighted flag limit per G |
|---|---:|---:|
| Split, B = 0 | 3 | −1/4 |
| Split, nonzero nilpotent B | 2 | 1/2 |
| Split, invertible B | 1 | 0 |
| Nonsplit, all B | 1 | 1/2 |

For the first row the flag expression is 1/[SL₂] − 1/(2[Borel]). For the second the numerator classes are L²−1 in sl₂ and L−1 in the Borel. For the third the corresponding classes are L³−L² and L²−L. In the fourth row the Higgs line cancels the additive stabilizer and the unique line flag leaves the factor 1−1/2. Equivalently the nonzero u orbit is a homogeneous SL₂-space with additive stabilizer. This gives

    X₃ = 3200 · (3·(−1/4) + 2·(1/2) + 0 + 1/2) = 2400.

A useful robustness check is independent of the exact vertex weight. If the four weights are constant integers on the stated strata, the answer is a multiple of 800. The target 119/4 is already excluded under that weaker condition.

## 5. The nonzero SO(5) sectors

Magnetic flux v is the obstruction to lifting the oriented orthogonal bundle to Spin(5). For v ≠ 0 call it odd if an integral lift ξ satisfies ξ² ≡ 2 modulo four, and even otherwise. Use k = c₂/2 for the five-dimensional representation. Here is why the nonzero-flux calculation does not need a singular correction through charge three.

For a strict orthogonal sheaf the bundle V = E** has the same flux, since deleting points leaves H² unchanged. It is slope semistable and c₂(V) ≤ 2k. For a self-dual complex in the alternative model one instead uses V = H⁰(E)**, with the same bound. Riemann–Roch gives 2h⁰(V) ≥ 10−c₂(V) ≥ 4. Hence there is an isotropic section over ℂ. Reducing by it as in §2, now allowing point defects, gives a slope-semistable rank-three orthogonal bundle G with the same flux and c₂(G) ≤ c₂(V). Taking double duals can only decrease c₂ here.

If G had a section, an isotropic reduction would leave a trivial rank-one bundle, or a nonisotropic splitting would leave an oriented plane L ⊕ L⁻¹, trivial by slope and the Picard assumption. Both would imply v = 0. Thus H⁰(G) = H²(G) = 0. Riemann–Roch forces

    6 ≤ c₂(G) ≤ c₂(V) ≤ 2k ≤ 6.

All defects vanish. The section reduction splits because H¹(G) = H¹(O) = 0. Thus E = O² ⊥ G with G stable and rigid. The rank-three Pontryagin congruence gives ξ² ≡ −6 modulo four. It is essential to do this in rank three, where the fourth Stiefel–Whitney class vanishes. Only odd flux survives.

For each such v, the corresponding Brauer class is nontrivial because H² of the polarization is a multiple of four. Under SO₃ ≅ PGL₂ the required G is the adjoint of a twisted rank-two bundle. The normalized data have 4n−ξ² = 6, so the dimension 4n−ξ²−6 is zero. The argument of [Jiang–Kool, Proposition 3.7](https://arxiv.org/pdf/2006.10368#page=17) gives a smooth space deformation equivalent to the Hilbert scheme of zero points. This gives a single bundle. The [flux derivation](../outputs/k3-nonzero-flux.html) gives the details of the correspondence.

The oriented automorphism group is O₂, acting by its determinant on G. The Higgs stack is [so₂/O₂], smooth of dimension zero. The only equality flags are the two isotropic lines in the trivial plane. Indeed a saturated degree-zero subsheaf of this polystable bundle of rank one or two must come from its trivial factors. A projection into the stable rank-three G would have image of negative slope, impossible for a quotient of a slope-zero semistable sheaf. O₂ exchanges the two lines, and the stabilizer of one is the multiplicative group. Thus each odd sector gives

    L²/(L²−1) − L/(2(L−1)) → 1/4.

There are 2²¹ − 2¹⁰ = 2,096,128 odd classes by the K3 Gauss sum in [Jiang–Kool, §3.4](https://arxiv.org/pdf/2006.10368#page=18). Their contribution at k = 3 is 524032.

## 6. Put the two sides together

Write Y for the liftable SO(5) sector. Use the dual global form [SO(5)₊](https://arxiv.org/html/1305.0318), so the nonzero fluxes are summed without a sign. In the conventions of the [first test and proof](../outputs/sp2-so5-first-test.html) the coefficients are taken after removing the common vacuum power q^(−9/2).

    A = X/2,     B = Y + 524032 q³ + O(q⁴).
    L₀(x) = 872x₀ − 222x₁ + 12x₂ + x₃.

Assume [Wu’s symmetric choice, (4.8)–(4.13)](https://arxiv.org/pdf/0802.2047#page=8), ordinary integral charge expansions starting at zero and the analytic hypotheses in the linked proof. In particular, after multiplication by η(τ)¹²η(2τ)¹² the functions are weight-zero modular functions for Γ₀(2), holomorphic away from its two cusps, with poles of order at most three. The Fricke law implies L₀(B) = 4096 L₀(A), hence

    2048 L₀(X) − L₀(Y) = 524032.

If X and Y have the same four coefficients, this forces L₀(X) = 256. The strict calculation instead yields

    L₀(X) = 872·(5/32) + 12·(15/2) + 2400 = 10505/4.
    Required X₃ = 256 − 872·(5/32) − 12·(15/2) = 119/4.

The underlying Lie algebras agree and a smooth liftable SO(5) bundle on K3 has a unique spin lift up to isomorphism. Neither fact identifies two compactifications in different representations. The equality of zero sectors is a substantive part of this test. If it is dropped, the unsimplified identity remains the test. In particular, keeping X fixed would require L₀(Y) = 4,854,528. This is a predicted combination, not an independent count of Y.

### A warning from the vector representation

There is a concrete reason to question the choice of compactification. If one admits **all** strict orthogonal sheaves in the vector representation, the same inequality even allows a spurious half-charge boundary with trivial flux. This separate diagnostic does not enter the integer-charge table.

Take c₂(E) = 1. Then V = E** is trivial. Indeed it is slope semistable, self-dual and 2h⁰(V) ≥ 10 − c₂(V) ≥ 9, so its five sections trivialize it. Thus E is the kernel of a surjection O⁵ → kₚ. Write W ⊂ ℂ⁵ for the kernel hyperplane in the fibre. If W is degenerate, its radical line R gives d(R) = d(R⊥) = 0, violating semistability. For nondegenerate W, every isotropic subspace R ⊂ W gives d(R) = 0 and d(R⊥) = 1. Every other isotropic subspace has both defects one. Therefore the admissible sheaves are exactly O⁴ ⊥ Iₚ and equality flags lie in the trivial block. Their bundle on the punctured surface has zero flux.

Here h¹(E) = 0, so all four global sections lift across small extensions and split off the nondegenerate trivial summand. The complementary rank-one sheaf with form is the ideal of a point with determinant and quadratic form fixed locally. One can see this in families by lifting its embedding into O using Ext¹(Iₚ,O) = 0, then taking the flat length-one quotient. The remaining scalar in the form has a local square root. This gives the smooth local sheaf stack with base S and oriented stabilizer O₄ acting by determinant on Iₚ. Higgs fields are in so₄ and the stack dimension is two, giving intrinsic weight +1.

The empty flag contribution is L⁶[BO₄] by the vector bundle relation. Use [Dhillon–Young, Theorem 3.7](https://arxiv.org/pdf/1411.2710) for the orthogonal group motives. The isotropic line, plane and complete flag have Levi groups GL₁ × O₂, GL₂ and GL₁² respectively. The two families of maximal planes are exchanged under O₄. After cancellation of the unipotent parts the result per point is

    L⁶/((L²−1)(L⁴−1)) − L³/((L−1)(L²−1)) + ⅜ L²/(L−1)²
      = L²(3L²+4L+3)/(8(L+1)²(L²+1)) → 5/32.

This gives 24·5/32 = 15/4 at the formal exponent c₂/2 = 1/2. Yet a smooth liftable SO(5) bundle on K3 has integral instanton number. The defect cannot be obtained in a flat family of such bundles with that Chern class. Thus unconditionally including every singular orthogonal sheaf in the physical sum already fails the charge test. Restricting to admissible topological charges removes this particular example. It does not prove that the weights at integral charges are correct.

### The difference persists at integral charge one

A separate, more delicate computation of the liftable sector uses c₂(E) = 2 in the vector representation. It matters because the strict symplectic count has X₁ = 0. One can test the proposed equality of sectors before assuming any modular law. The [vector-sheaf derivation, §§7–8](../outputs/k3-nonzero-flux.html#vector) gives the following provisional result.

| Type of orthogonal defect | Contribution to Y₁ |
|---|---:|
| Four independent global sections | 243/8 |
| Three sections, one isotropic normal in a nondegenerate plane | −75 |
| Three sections, degenerate plane of normals | −81/2 |
| Repeated point with quotient kₚ ⊕ kₚ | (24/16)ν₂₂ |
| Other strata after summation | 0 |

Here ν₂₂ is the local stack Behrend weight at the origin of a commuting-matrix chart. A proposed normal-cone calculation gives −3 and hence **Y₁ = −717/8**. More robustly, the other rows imply

    8Y₁ = −681 + 12ν₂₂ ≡ 3 modulo 4.

No constant integer ν₂₂ can restore Y₁ = 0. The stratification, the flag weights and the normal cone at the four-section locus are substantive hypotheses in this diagnostic. In particular this congruence does not establish a physical coefficient. It indicates that even projecting to integral charges need not make these strict compactifications compatible. In that situation the 119/4 test in §6 concerns a proposed *common* sector, while the two separate sheaf calculations require the unsimplified test and independent Y₂ and Y₃.

## 7. A second model and what the earlier −6 missed

[Bu’s definition](https://arxiv.org/html/2503.20667v1#S6.SS5) counts objects isomorphic to their derived dual. A singular torsion-free sheaf with a pairing need not have this property. In the chosen self-dual stability the reduced charge-one object in the symplectic case is O²ⁿ ⊕ kₚ[−1]. The shifted point is a complex supported at p that contributes one unit of charge. The nonreduced equations matter for the weight. Our [local chart and all-rank derivation](../outputs/k3-complex-charge-one.html) obtain a symmetric quadratic family uᵀQ u, giving ambient weight (−1)^rank(Φ) on the reduced locus. The table uses the numerical integration rule in Bu (4.2.5.1).

| Sp(1) Higgs field at charge one | Per point, after flags | K3 contribution |
|---|---:|---:|
| Zero | −1/4 | −6 |
| Nonzero nilpotent | −1/2 | −12 |
| Invertible | 0 | 0 |
| Total | −3/4 | **−18** |

The previous dimensional-reduction guess of −6 happens to equal the first row. This coincidence does not prove the old method literally omitted the second row. Our working result for positive symplectic rank n is

    C(n, k=1) = 24 [zⁿ] (1−z)^(3/4).

Here z counts rank. In particular the series gives −9/4 at Sp(2). [Independent finite flag summation](../outputs/k3-charge-one-check.py) agrees through Sp(6). The geometric identification of the local chart, including its scheme structure, is the main step to review. This calculation suggests a mismatch with the ordinary SU(2) answer 0 even before rank four. Treating these complexes and the strict sheaves as the same boundary would conceal the discrepancy.

## 8. What is settled and what is still open

* The rank-one calculation tests the determinant conventions and the semistable correction. The rank-four charge-two number now follows from an explicit flag enumeration for this model. This does not derive the physical measure.
* The modular constraint, exact coefficient arithmetic and flag identity can be checked independently. The proposed geometry, including the charge-three slice and the physical identification of flux weights, remains research work. Failing the conditional test rejects the combination of hypotheses. It does not disprove S-duality.
* The next comparison should transport the Spin(5) and SO(5) data through the same degeneration, keeping track of the representation used to add point singularities. A compactification in the vector representation need not reproduce a spinor-representation count. The independent quantity still needed for the two separate sheaf prescriptions is L₀(Y). Its value cannot be selected by fitting the duality law.

[Exact checks in Python](../outputs/k3-model-test.py) · [Results](../outputs/k3-model-test.json) · [Lean 4 arithmetic proof](../outputs/K3FirstTest.lean) · [First modular test](../outputs/sp2-so5-first-test.html)

The Lean file runs with Lean 4.33.1 and imports only Std. It proves the scaled integer implication, the contradiction for the proposed numbers, the polynomial flag identity and the stated rational arithmetic. It also proves the charge-three divisibility obstruction and a charge-one congruence for the orthogonal model. The geometric inputs are assumed and the analytic transformation law is outside the formal proof.
