# Nonzero SO(5) flux through charge three on a Picard-rank-one K3

14 December 2026. Research derivation for review. I use Bu's numerical self-dual count in one explicitly chosen stability condition, and distinguish that choice from the physical Vafa–Witten integral. I have not found a published computation of these sectors in this precise model.

## Proposed result and conventions

Take a complex projective K3 surface S with Pic(S) = ℤH, H ample, H² divisible by four (for example, a very general quartic). Write v ∈ H²(S, ℤ/2) for the magnetic flux and q₂(v) = ξ²/2 mod 2 for any integral lift ξ. Take the orthogonal sign, identity involution, trivial dualizing line and zero shift in [Bu, Example 6.2.5 and §6.5](https://arxiv.org/html/2503.20667v1#S6.SS5). Use the usual β = 0 surface tilt with the phase chosen so that slope-zero bundles have phase zero. Take rational ample ω. Use the rank-five vector representation and the charge k = c₂(E)/2. On bundles this follows from [Wu, Appendix B, (B.1)](https://arxiv.org/pdf/0802.2047#page=11) since the adjoint representation is Λ², c₂(Λ²E) = 3c₂(E) for c₁ = 0, and the dual Coxeter number is 3.

For **nonzero** v the proposed component calculation gives

| charge | q₂(v) = 0 | q₂(v) = 1 |
|---|---:|---:|
| 0, 1, 2 | 0 | 0 |
| 3 | 0 | 1/4 |

This is a deduction for a specific refinement by flux of the orthogonal numerical count. Bu's notation for the total Chern class does not separately specify these fluxes. I give the refinement and its justification below. The physical weighting, global relative normalization, and identification of zero-flux compactifications remain to be established. In particular this is not the application of a rank-three instanton count as a rank-five answer, since the stabilizer and its flags change the answer.

## 1. Phase zero, bundle on the complement of points, and discrete flux

The β = 0 tilted heart before shifting has objects with H⁻¹ torsion-free with all slopes ≤ 0, and H⁰ consisting of torsion and a torsion-free part with slopes > 0. At zero imaginary central charge only a slope-zero semistable H⁻¹ and zero-dimensional H⁰ survive. Shift by [−1] to put this at phase zero. Thus for our E,

- F = H⁰(E) is slope-semistable torsion-free of slope zero.
- T = H¹(E) has finite length.
- No other cohomology occurs.

This is the surface construction of [Bridgeland, §§6–7](https://arxiv.org/pdf/math/0307164#page=14), with the central charge in Bu's Example 6.2.5. For the K3 Mukai-vector convention the same slice is obtained by taking the squared ample parameter there to be ω² + 2 and rescaling the imaginary component by a positive constant. In particular the central charge here used on a bundle with c₁ = 0, rank r is rω²/2 + c₂. The slice is of finite length.

Let V = F**. It is a slope-semistable bundle. Away from a finite subset E coincides with V, with a perfect symmetric form. The form and inverse extend to V by Hartogs. Its determinant is trivial since Pic(S) has no 2-torsion. We have

    c₂(V) = 2k − length(V/F) − length(T).

Define v to be the ordinary second Stiefel–Whitney class of V. Removing finitely many points leaves H²(S, ℤ/2) unchanged, by the cohomology of a punctured real four-ball. This invariant is locally constant in families on this slice. For a given base point choose compact topological representatives of a finite basis of 2-cycles avoiding the finite exceptional subset, using transversality. The locus where the family of perfect complexes is a vector bundle in degree zero is open. Compactness gives a base neighborhood with honest orthogonal bundles along each representative. Their topological w₂ evaluations are constant under continuous variation there. This gives constancy on connected components of finite type complex algebraic parameter spaces via local path connectedness of the analytification. The same applies on atlases of the stacks. Alternatively, the rigid components identified below can be integrated separately.

## 2. A rank-three reduction holds without a polystability assumption

Suppose k ≤ 3. For a rank-five orthogonal V, Serre duality and Riemann–Roch give

    2 h⁰(V) ≥ χ(V) = 10 − c₂(V) ≥ 4.

The quadratic form on the space of sections takes values in ℂ. In dimension at least two there is a nonzero isotropic vector s over ℂ, including when the form is degenerate. Its zero set has no divisor by slope semistability, since a divisor would give a positive-slope line subsheaf. The image of pairing with s is an ideal sheaf I_Z of finite colength. The quotient V / O·s is torsion-free since s has no divisorial zero and comes from a line bundle (saturation would lie in the same reflexive line). Put

    0 → s⊥ → V → I_Z → 0,
    0 → O → s⊥ → G' → 0,     G = (G')**.

Then G is a rank-three orthogonal bundle. The kernel has slope zero and is semistable as a subsheaf of V, hence its slope-zero quotient G' and its reflexive hull are semistable. The induced form extends from the complement of finitely many points. Additivity of the Chern character gives

    c₂(V) = c₂(G) + length Z + length(G/G').

On the common bundle locus the reduction removes a topologically trivial hyperbolic plane. For example take a smooth section pairing to 1 with s, then subtract half its square times s to make it isotropic. Thus w₂(G) = v.

If v ≠ 0, G has no nonzero section. A nonisotropic section would split off O and leave an oriented rank-two orthogonal bundle L ⊕ L⁻¹, trivial by semistability and Picard rank one. An isotropic section would yield the same reduction as above, leaving a rank-one orthogonal bundle, trivial since Pic has no 2-torsion. Both contradict v ≠ 0. Hence h⁰(G) = h²(G) = 0 and

    0 ≥ χ(G) = 6 − c₂(G),      6 ≤ c₂(G) ≤ c₂(V) ≤ 2k ≤ 6.

All inequalities are equalities. There are no point defects, k = 3, and H¹(G) vanishes. The two extensions split by H¹(G*) = H¹(G) = H¹(O) = 0. Orthogonal splitting follows by choosing a companion section pairing to 1. We have E = V ≅ O² ⊥ G. The bundle G is slope-stable. A saturated rank-one slope-zero subsheaf or rank-one slope-zero quotient would give a section of G or its dual by passage to the double dual, contrary to h⁰(G) = 0.

Moreover v must be odd. On a rank-three bundle w₄ = 0, so p₁ ≡ ℘(w₂) mod 4 by [Aharony–Seiberg–Tachikawa, §6](https://arxiv.org/html/1305.0318). Here p₁ = −c₂(G) = −6 ≡ 2 mod 4, and ℘(v) = ξ² mod 4. This inference uses the reduction to rank three, since in rank five there is an extra 2w₄ term.

For v = 0 the no-section argument fails. This calculation imposes no vanishing on the zero-flux sector.

## 3. Existence and uniqueness of G

Use SO(3,ℂ) ≅ PGL₂(ℂ). For an odd v the Kummer sequence sends v to a nontrivial order-two Brauer class, since all algebraic classes have square divisible by four here. Choose a projective-line bundle with class v and an integral lift ξ. The passage between PGL₂ bundles of this class and rank-two twisted bundles is up to line-bundle twist. Concretely, one chooses local matrix lifts and imposes the same scalar cocycle by scalar rescaling of the lifts. The remaining ambiguity is tensoring by a line bundle. In [Jiang–Kool, §§2.1–2.2, Theorem 2.10 and proof of Proposition 3.7](https://arxiv.org/pdf/2006.10368#page=17), take the twisted Chern character normalized to (2, ξ, ξ²/2 − n). Equality of the projective obstruction class permits the normalized first Chern class ξ, and Pic(S)[2] = 0 removes residual ambiguity.

For the adjoint bundle End₀(A) of the twisted rank-two bundle A,

    c₂(End₀ A) = 4n − ξ².

This also follows by comparing χ(End A) = 8 − c₂(End₀ A) with Jiang–Kool's twisted Riemann–Roch. Set n = (6 + ξ²)/4, an integer. The expected dimension is 4n − ξ² − 6 = 0. Jiang–Kool's proof invokes Yoshioka, Theorem 3.16, giving a smooth moduli space deformation equivalent to Hilb⁰(S), hence exactly one point. A torsion-free object here must be locally free, because taking its double dual would reduce n by a positive integer while remaining twisted stable (the Brauer class is nontrivial), contradicting nonnegativity of the smooth moduli dimension. Its trace-free endomorphism bundle is stable. A section of End₀ A is excluded by simplicity. A positive-degree line subsheaf gives a nonzero twisted morphism A → A(−D) for D of positive degree, impossible by slope stability. The dual argument excludes a destabilizing rank-two subsheaf. Thus the unique G exists for every odd v.

## 4. Symmetry weight and self-dual Hall flags

The orthogonal deformation space of E is H¹(Λ² E) = 0 by Λ²G ≅ G and H¹(G) = H¹(O) = 0. Schur's lemma and H⁰(G) = 0 give the full isometry group O₂ × μ₂. For the oriented problem it is O₂ embedded by g ↦ (g, det g). The skew-adjoint Higgs fields are exactly 𝔰𝔬₂, since K_S is trivial. Rigidity of the orthogonal bundle means the classical Higgs stack here is smooth, with the quotient chart [𝔰𝔬₂ / O₂] for the oriented problem and the extra Bμ₂ for the full orthogonal problem. Its dimension is zero, so the stack Behrend function equals +1 by the smooth atlas rule in [Joyce–Song, §4.1](https://arxiv.org/pdf/0810.5645#page=37).

The two slope-stable bundles O and G are simple objects of the phase-zero slice. A rank-zero subobject or quotient is excluded by Ext¹(T, bundle) = 0 and Hom(bundle,T[−1]) = 0. Any proper positive-rank subobject of lower rank would contradict slope stability by taking H⁰. Since the underlying object is semisimple in this slice, the only nontrivial isotropic flags are single isotropic lines in O². Both lines are Higgs-invariant. O₂ exchanges them, with stabilizer ℂ*. Counting them as two unrelated quotients would be incorrect.

By [Bu, equations (4.1.3.1), (4.2.5.1), and §6.5.5](https://arxiv.org/html/2503.20667v1#S4.SS1), the single flag has coefficient −1/2. Let L denote the class of the affine line. The classes [Bμ₂] = 1 and [BO₂] = L/(L²−1) follow by expressing each as a quotient of the corresponding invertible symmetric forms by GL. In dimension two invertible forms have class L³−L², since singular forms constitute the affine cone on a conic with class L². Hence

    [𝔰𝔬₂/O₂] − ½ [𝔰𝔬₂/ℂ*]
    = L²/(L²−1) − L/[2(L−1)]
    = L/[2(L+1)]  →  1/4.

This calculation treats the stabilizer and the isotropic flag together before taking the numerical limit. It differs from a finite groupoid cardinality. It also differs from Bu's point quiver without the Higgs line.

## 5. Consequence for the first duality test

Write X for the unhalved Sp(2) zero sector, Y for the zero sector of SO(5), and U_v for its individual nonzero sectors. Suppose the topological weights, normalizations and analytic hypotheses of [the previous test](../outputs/sp2-so5-first-test.html) apply to these counts. In particular the SO(5) summand has the same unit convention as the number above. There are N_odd = 2²¹−2¹⁰ = 2,096,128 odd classes by the K3 quadratic Gauss sum, as in [Jiang–Kool, §3.4](https://arxiv.org/pdf/2006.10368#page=18). Thus modulo q⁴,

    A = X/2,     B = Y + 524032 q³.

Writing L₀(x) = 872 x₀ − 222 x₁ + 12 x₂ + x₃, the first relation becomes

    2048 L₀(X) − L₀(Y) = 524032.

The additional assumption X = Y through charge three simplifies this to L₀(X) = 256, since 524032 = 2047·256. This is a prediction, not a determination of X₃. Equivalence of the smooth Spin(5)/SO(5) lift does not imply equivalence of the two compactifications at point defects.

## 6. Independent check of the modular algebra and one-sided identities

The first test is correct conditional on its stated hypotheses. Define H(q) = q h(q), D = −q d(log h)/dq, and P as there. Then

    C_j(A) = [q^(3+j)] D P H^j A

extracts the h^(−j) coefficient of f by the constant-term derivative argument. Consequently C_j(A) = 4096^(j−1) C_(−j)(B) for |j| ≤ 3, and C_j(A) = 0 for j > 3, with the same vanishing for B. The first two one-sided tests are

    C₃(A) = a₆ − 60a₅ + 1470a₄ − 12184a₃ − 312255a₂
                   + 13668252a₁ − 289053890a₀ = 2²⁴ b₀,
    C₄(A) = a₇ − 84a₆ + 3186a₅ − 66072a₄ + 519963a₃
                   + 14067756a₂ − 658721402a₁ + 15496965864a₀ = 0.

The second test needs no SO(5) counts. The first uses only b₀, which equals 2a₀ if the trivial sectors agree in this normalization. They test the same modular assumptions, not an independent verification of those assumptions.

## 7. Separate calculation for strict SO(5) sheaves at k = 1

This section changes the compactification. Take torsion-free sheaves with a generically nondegenerate symmetric form, strict oriented isometries, and the underlying-sheaf semistability inequality of [Gómez–Sols, Definition 5.4 and proof of Proposition 5.7](https://arxiv.org/pdf/math/0103150#page=24). As in the audit, this choice uses their stability test without identifying tensor morphisms with strict ones.

### Classification

V = E** is an orthogonal slope-semistable bundle of rank five, c₂(V) ≤ 2. Riemann–Roch gives h⁰(V) ≥ 4. Four linearly independent global sections are generically independent. Indeed, the saturated image of sections is semistable of degree zero since its determinant has a nonzero section and its degree is nonpositive. Selecting a generic basis of the image trivializes its double dual (the determinant is a nonzero constant), so the number of independent sections is at most the generic rank. The constant Gram form on four independent sections has rank at least three inside a nondegenerate five-space. It splits a trivial nondegenerate rank-three summand. Its orthogonal rank-two complement is trivial by slope semistability and Picard rank one. Thus E is the kernel of a length-two quotient O⁵ → Q of a fixed nondegenerate quadratic space V₀.

Put W = H⁰(E), R = W⊥, and R_p the image of (Q_p / 𝔪_p Q_p)* in V₀ under the quotient and the form. For a constant subspace L in V₀ put d(L) = length im(O⊗L → Q). Each saturated degree-zero isotropic subsheaf is E ∩ (O⊗L) for a constant isotropic L by saturation in the trivial bundle and the same determinant argument. Its orthogonal corresponds to L⊥. Negative-degree subsheaves already satisfy strict inequality at the linear term, since the two degrees agree up to a nonpositive correction from the pairing's cokernel. The GS test reduces to

    d(L) + d(L⊥) ≥ 2.

Since d(L⊥) ≥ d(L), it suffices to check L ⊂ W. By Nakayama's lemma the map L⊥⊗O → Q is surjective precisely when R_p ∩ L = 0 for every support point. Any vector in R_p ∩ W is automatically isotropic because R_p ⊂ W⊥. Thus semistability is equivalent to

    R_p ∩ W = 0  for every p in Supp Q.

The equality flags consist of nested L with either L ⊂ W or d(L) = d(L⊥) = 1. In particular E = O³ ⊕ I_p ⊕ I_q with distinct p,q and the diagonal symmetric form is semistable. Hence retaining only O⁴ ⊕ I_Z misses contributions even at this charge.

### A candidate unweighted equality-flag sum

Define a specific diagnostic by assigning weight +1 to every Higgs object and taking the compactly supported Hodge polynomial of each quotient stack with the Lefschetz variable t. For a fixed form-preserving automorphism group G and a G-orbit of flags with stabilizer P, the Higgs fields preserving the flag lie in Lie P. Use [Lie P/P] with coefficients 1, −1/2, 3/8 respectively for empty, single and double flags. Take the sum before specializing t to 1. Use all flags satisfying equality at each stage. This is a chosen arithmetic prescription for this strict category. The ambient Behrend function, the correct choice of flags and their relation to physical VW localization have not been established. This computation does not assume that the value +1 holds for the ambient stack. It defines an unweighted test.

For the O⁴ ⊕ I_Z family, W is nondegenerate and the oriented group is O₄ acting on the remaining axis by its determinant. Nontrivial equality flags are lines, planes and line-in-plane flags in W with Levi groups GL₁×O₂, GL₂ and GL₁², respectively. The disconnected component interchanges the two families of maximal planes. The unipotent-radical affine factors cancel. Thus the full expression is

    t⁶/[(t²−1)(t⁴−1)] − t³/[(t−1)(t²−1)] + (3/8)t²/(t−1)²  →  5/32.

This uses the Hodge classes of classifying stacks, which can also be obtained from rational cohomology of BO₄. The two-dimensional and three-dimensional analogues have the common functions X = t²/(t²−1) for the adjoint quotient by O₂ or SO₃, Y = t/(t−1) for a single isotropic line flag. Put D = X − Y/2, so D(1) = 1/4.

For dim W = 3, classify Q as k_p ⊕ k_q with p ≠ q, O_Z supported at one point and of length two, or k_p². The first case uses two distinct projective normals a,b, the second a dual-number normal a + εb with independent coefficients up to multiplication by a unit, and the third the entire plane R. In the first two cases the normals span R. In the second case R_p is the line of a. In the third R_p = R and semistability forces R nondegenerate.

- If R is nondegenerate and the normals of the simple quotients at the support include precisely m isotropic lines, then the extra equality flags beyond W arise exactly from these lines. Indeed d(L) = d(L⊥) = 1 requires L to contain an isotropic normal and project to that same line in R. The possibilities for each such line A are A itself and A ⊕ ℓ for an isotropic line ℓ in W. The two nested flags end in A ⊕ ℓ and start at either A or ℓ. For m = 0 or 1 the isometry group on R is finite. Its action on the SO₃ factor on W can be removed by multiplying its W component by the determinant of its R component. The sum is X − [Y + mX + mY]/2 + (3/8)2mY = (1−m/2)D. This gives 1/4 for m = 0 and 1/8 for m = 1.
- For nondegenerate R and Q = k_p² the two null lines in R are exchanged by the O₂ factor. The oriented group is SO₃×O₂ via determinant compensation on W. The sum factors as D², giving 1/16. More explicitly the single flags contribute XY + YX + Y², the double flags contribute 2Y², and the empty flag contributes X².
- For distinct supports with two isotropic normals use the ordered cover U = S×S minus the diagonal. The group on the R plane is a torus, with the swap of supports acting by inversion. Write U⁺, U⁻ for the invariant and anti-invariant compactly supported Hodge polynomials. The adjoint expression for this family on R is X U⁺ + t/(t²−1) U⁻. To see this, the compactly supported Hodge series of Bℂ* is t⁻¹ ∑_{j≥0} t^(−j), with swap acting by (−1)^j on the jth term. Tensor with the cohomology of U, retain invariants, then include the adjoint line factor t. The line-flag expression is Y(U⁺+U⁻). The corrected R factor is D(U⁺−U⁻), which vanishes numerically because the swap on U is free. This factor multiplies D from W.
- For degenerate R the radical is a line u, since rank-zero Gram would violate semistability. The simple normals are anisotropic and there are no d = 1 equality flags. In coordinates R = ⟨u,v⟩ with v anisotropic, the two distinct ordinary normals can be normalized as v ± u, or the dual-number normal as v + εu. An isometry preserving the data acts on R by ±1. Its oriented stabilizer has Levi O₂ acting on W/u and a two-dimensional unipotent radical translating lifts of lines in W/u. Indeed in a Witt basis u,v,W/u,u* the sign on u and v is the determinant on W/u, and the radical fixes v and adds multiples of u to lifts of W/u. The line u contributes X, the nonradical isotropic lines form a single orbit with contribution Y, the planes all contain u and contribute Y, and the two nested flag orbits contribute Y each. The result X − (X+2Y)/2 + (3/8)2Y = D/2 has limit 1/8. For the support swap the isometry interchanging v ± u acts by u ↦ −u, u* ↦ −u*, fixing v and W/u, so it acts trivially on the reductive quotient.

The orbit parameters follow from elementary isometries of a two-dimensional quadratic plane and Witt extension. For distinct anisotropic nondegenerate normals the invariant (a·b)²/(a²b²) ranges over ℂ minus 1, with zero allowed. Its Euler characteristic is zero. In the punctual case with a anisotropic and R nondegenerate, after normalizing a and subtracting multiples of a from b, the squared length of the transverse derivative ranges over ℂ*, again giving zero. The other cases have a single orbit for each fixed labeled support and punctual tangent direction. The base parameter for the latter is ℙ(TS) of Euler characteristic 48.

| Stratum | Base Euler factor | Corrected unweighted contribution |
|---|---:|---:|
| dim W = 4 | 324 | 405/8 |
| dim W = 3, R nondegenerate, m = 0 | 0 | 0 |
| R nondegenerate, m = 1, distinct and punctual | 552 + 48 | 75 |
| R nondegenerate, m = 2, distinct, after swap | 0 | 0 |
| Q = k_p² | 24 | 3/2 |
| R degenerate, distinct and punctual | 276 + 48 | 81/2 |
| Total for this specific unweighted prescription | | 1341/8 |

The last table is an exploratory calculation using equality flags and rational Hodge integration. Independent checks of the orbit strata and the correct integration rule are needed before using any such value for comparison with a different compactification.

## 8. Incorporating the intrinsic stack Behrend function in the strict k = 1 model

This is a further research calculation for independent review. Use the same flags as in §7, now weighted by the intrinsic Behrend function of the original Higgs stack on the underlying GS-semistable strict sheaves, pulled back to every flag. It is distinct from Bu's complex count. No identification with a physical Vafa–Witten integral is asserted. My calculation gives

    Y₁ = −717/8.

The useful intermediate result is 8Y₁ = −681 + 12ν₂₂, where ν₂₂ is the stack weight at the repeated-point commuting-chart vertex. In particular even if that vertex calculation needs revision, a constant integer ν₂₂ cannot yield zero.

### Deformations and chart reduction

When dim W = 3, χ(E) = 8, h⁰(E) = 3 and h²(E) = 5 imply H¹(E) = 0. Thus Ext¹(E,O) = 0 by Serre duality. The five maps E → O lift over every Artin thickening and give an injection into O⁵ with flat length-two cokernel by the local flatness criterion. They form a basis of the relative Hom space by induction on small extensions. The symmetric form comes from a constant nondegenerate form in these frames, since the maps E → O are generated by restrictions from O⁵ and the form extends uniquely on the complement of the finite support by Hartogs, including over an Artin base. After an oriented change of frame the chart is the stable open of the length-two Quot scheme modulo SO₅. An infinitesimal automorphism is a skew matrix preserving the kernel. This identifies Higgs fields with the Lie stabilizer functor, including nilpotent base directions.

On the cyclic quotient locus (including two distinct supports), the Quot chart is smooth of dimension 12. It is a bundle of generating maps modulo units over Hilb²(S), with fibre dimension 10−2. When the stabilizer Lie dimension is 3 it is locally constant, the minimum in this chart. Thus the total Higgs stack has dimension 12+3−10 = 5 and Behrend value −1. This includes the one-isotropic-normal and degenerate-plane cases, and the m = 0 case of zero Euler factor. For distinct supports with two isotropic normals one can separate the smooth SO₃ adjoint factor. The two remaining normals vary on two projective lines acted on by a torus. At its fixed pair the Lie-stabilizer equations are z x = z y = 0 in local coordinates. The point weight is constant separately at z = 0 and z ≠ 0, so the support-swap cancellation of §7 still yields zero. In detail, the z = 0 factor after subtracting flags is (U⁺−U⁻)/(2(t+1)), while the full z-line factor is t times this expression, and both vanish numerically.

For dim W = 4, E = O⁴ ⊥ I_Z. Locally over Hilb²(S) choose a complement q to the constants in H⁰(O_Z). Map O⊗(W⊕ℂ) onto O_Z by (v,a) ↦ a + u(v)q for u ∈ W*. Its kernel with restricted form gives a transverse family. The O₄ action on W* includes the determinant character from the complementary axis, which has no effect on the Lie equation. The obstruction to lifting the four sections belongs to Hom(W,H¹(E)) = W*, and all these classes are realized by u. With zero obstruction the lifted sections span a nondegenerate plane of rank four and split orthogonally. The complement deforms the rank-one ideal I_Z with its form, hence is locally a Hilb² deformation. In more detail, the deformed ideal embeds into its determinant line via the canonical rank-one determinant map, with flat length-two quotient. The determinant line is trivial locally over the base by H¹(O) = 0, and any nondegenerate symmetric form on its bundle locus extends by Hartogs to a unit times the standard one in the chosen line. The tangent and automorphism maps thus agree with the smooth slice of Hilb² times [W*/O₄]. A representable local map from a smooth chart inducing a tangent isomorphism after passage to smooth atlases is étale at the point in this situation, by presenting the target completed local ring minimally and composing with the source power series ring. The Higgs chart is the Lie stabilizer in this slice.

### The four-dimensional incidence chart

In coordinates it is { (u,B) ∈ ℂ⁴ × 𝔰𝔬₄ | Bu = 0 }. The determinant twist of the disconnected group makes no difference to the differential. Up to the smooth Hilb² factor and group atlas, both even dimensional, this is the relevant Behrend problem. Its components are A = {u = 0} of dimension 6 and C = {Bu = 0, Pf B = 0} of dimension 7. For C identify the skew matrix with the complementary 2-vector via a volume form. Then C is the cone over Gr(2,5) by its Plücker equations. Both components are generically smooth. There is no further distinguished component of the normal cone. The exceptional divisor of the blow-up has dimension nine, while fibres lie in ℙ³ by the four equations, and the intersection of A and C has dimension five. All possible extra components would lie over that intersection.

Use [Behrend's signed normal-cone cycle, §§1.1–1.2](https://arxiv.org/pdf/math/0507523#page=7) and [Aluffi's vertex Euler obstruction formula, Proposition 3.17](https://www.math.fsu.edu/~aluffi/archive/paper503.pdf#page=15). We get ν = Eu_A − Eu_C. For u = 0 the weights at ranks 4, 2, 0 of B are respectively 1, 0 and −1. At the vertex the Euler obstruction of C is 10−8 = 2. A generic hyperplane cuts the locus of planes isotropic for an alternating rank-four form on five-space. Those containing its kernel have Euler characteristic 4, as ℙ³. The others form an affine rank-two bundle over LG(2,4), a smooth quadric threefold with Euler characteristic 4.

Restrict the O₄ expression from §7 to B = 0. Its corrected Hodge expression is

    1/[(t²−1)(t⁴−1)] − 1/[8t²(t−1)²]   →   −3/32.

Indeed the line, plane and nested flag stabilizers have unipotent radicals of dimensions 2, 1 and 2. For B invertible the ambient class is t²(t−1)(t³−1)/[(t²−1)(t⁴−1)] by counting nondegenerate skew matrices, the line expression is t/(t+1), and the plane and nested expressions are each 1. Their corrected limit is 3/8−(1/2)(1/2+1)+3/8 = 0. The remaining rank-two corrected limit 1/4 has weight zero. Thus the weighted contribution of dim W = 4 is 324·3/32 = 243/8.

### The repeated-point chart

For Q = k_p² and nondegenerate R, the global sections lift, splitting a smooth SO₃ adjoint factor. In the remaining two-space the images of a basis trivialize the vector space H⁰(Q) in families. Hence the length-two quotient is locally a pair of commuting 2×2 matrices X,Y recording the local coordinates of the surface. The residual Higgs variable Z lies in 𝔰𝔬₂ and commutes with both. Work in a null basis and remove the two smooth trace directions. Write the traceless X,Y by their diagonal coordinates a,b and off-diagonal pairs u,v ∈ ℂ², with Z = diag(z,−z). The equations in affine seven-space are the seven quadrics

    P = av−bu,       Q' = u∧v,       U = zu,       V' = zv.

Their zero fibre has components C' = {z = 0, rank(X,Y) ≤ 1} of dimension four, an affine Segre cone over ℙ²×ℙ¹, and B' = {u=v=0} of dimension three. Both are generically smooth. Off the origin in their intersection, eliminate v when a ≠ 0, or u when b ≠ 0. There are locally only four generators, so no exceptional component can dominate any subset of the two-dimensional intersection off the origin. At the origin the exceptional fibre is all ℙ⁶ with multiplicity two. To see this, take output directions with U∧V' and Q' nonzero. For a representative, z² = (U∧V')/Q', u = U/z, v = V'/z and P determines a,b. The simultaneous choice of sign changes every input by −1, giving the same projective input direction. The resulting projective inverse is regular there, as one sees by setting z = 1 and rescaling the other coordinates. The graph closure of the affine-to-projective map over this dense output open is the line bundle of input lines, with ideal vanishing to order two on the zero section by quadratic homogeneity. This proves the multiplicity claim for the blow-up.

Thus at the origin the scheme Behrend function is Eu_C' − Eu_B' + 2 = 2−1+2 = 3. The Segre cone Euler obstruction is 6−4 = 2 since a general hyperplane section is a ℙ¹-bundle over ℙ¹. The residual group O₂ has dimension one, so ν₂₂ = −3 after the atlas sign. In the flag calculation only z = 0 survives numerically. Its O₂ expression is t/(t²−1) − 1/[2(t−1)] = 1/[2(t+1)], with limit 1/4, the same limit as the entire O₂ expression. Multiply by 1/4 for the SO₃ factor and by 24 for the choice of p.

### Combining the strict weighted terms

    Y₁ = 243/8 − 75 − 81/2 + (24/16) ν₂₂
       = (−681 + 12ν₂₂)/8
       = −717/8.

The odd numerator already rules out Y₁ = 0 under this model even with the final vertex weight left as an undetermined constant integer. The use of a common zero sector for spinor and vector compactifications would fail this charge-one check if the calculation survives independent review. This does not rule out matching through a different compactification or a different physical integration rule.

### More checks on the orbit and weight bookkeeping

1. For distinct supports use R = span(a,b) in the two-dimensional normal case. The image length of L counts exactly the normals whose restriction to L is nonzero. If both image lengths are one, the same normal must annihilate L and L⊥ since L ⊂ L⊥. That normal lies in L and is isotropic. For a dual-number quotient a + εb the image has length one exactly when a annihilates L while b does not, so again a ∈ L is necessary for equality. For the quotient k_p², the image dimension on L⊥ is 2 − dim(R ∩ L), so again a null normal belongs to L. If R is nondegenerate, any plane containing that null line A and projecting to a line in R splits uniquely as A ⊕ ℓ with ℓ an isotropic line in W. Mixed lines in this plane project nontrivially to R without containing A, so none can form an additional equality flag. These observations give the complete single and nested flag counts used above.

2. For distinct m = 1, projective scaling puts the Gram matrix of the ordered normals in the form ((0,1),(1,1)). There is exactly one orbit and the support of the isotropic normal is distinguished, giving 24·23 = 552. In the punctual case with a null, rescale and add a multiple of a to b to put a·b = 1 and b² = 0. This uses precisely multiplication by an invertible dual-number scalar and the base choice of a tangent parameter. There is again one orbit with residual ±identity on R. The punctual tangent direction contributes 2·24 = 48. The SO₃ factor acts transitively on its isotropic lines, and its simultaneous det compensation on W commutes with this action. Thus the m = 1 corrected weight per support before the Behrend sign is 1/8, yielding −(552+48)/8 = −75 with that sign.

3. For degenerate R, take a Witt frame u,v,e₊,e₋,u* with u·u* = e₊·e₋ = v² = 1 and remaining products zero. Then R = ⟨u,v⟩ and W = ⟨u,e₊,e₋⟩. The support-preserving isometry acts by a common sign on v ± u, or on v and u in the dual-number case. This follows from the nonzero mutual pairing in the first case, and from preserving v² and v·u in the second. In particular no scaling of u survives independently. The two arbitrary parameters in the unipotent radical translate the u coefficients of e₊ and e₋ independently, with the action on u* forced by the form. The reductive quotient O₂ interchanges e₊ and e₋ through its determinant-minus-one component. There is one orbit of each of the lines u, lines of the form e± + c u, planes ⟨u,e±⟩, and the two types of nested flags depending on whether their line is u. The stabilizer in the first orbit has Levi O₂ and in all other orbits has Levi SO₂. Swapping distinct supports acts trivially on the Levi via u ↦ −u and u* ↦ −u*. Therefore the base factors are 24·23/2 = 276 and 2·24 = 48, and the signed total is −(276+48)/8 = −81/2.

4. In the nondegenerate m = 2 distinct-support case, on the ordered cover choose a null basis of R. The projective normals near the fixed pair vary as a + x b and b + y a, and the torus weights on x,y are opposite and nonzero. The stabilizer Lie chart on this slice is { z x = z y = 0 }. Thus the weight is constant on each of z = 0 and z ≠ 0 over x = y = 0. It is independent of the SO₃ Higgs coordinate because the W component splits: H¹(E) = 0 lifts its three sections in families and the nondegenerate pairing gives a retraction. Permuting supports acts on this factor by a compensating scalar and hence trivially on the SO₃ adjoint and isotropic-line spaces. For z = 0 the corrected R expression is explicitly

       [t U⁺ + U⁻]/(t²−1) − (U⁺+U⁻)/[2(t−1)]
       = (U⁺−U⁻)/[2(t+1)].

   For the entire z-line it is t times this expression. The z ≠ 0 contribution is their difference. Both specializations vanish independently, and multiplication by the regular SO₃ factor D cannot change this. This verifies cancellation with the stack weight without needing its numerical value at the crossing.

5. In the dim W = 4 transverse argument one needs only the first-order deformation count of I_Z. Its Ext¹ dimension is four by Riemann–Roch and simplicity. The tangent map of Hilb² to this group is injective by applying Hom(I_Z,−) to 0 → I_Z → O → O_Z → 0, since Hom(I_Z,I_Z) → Hom(I_Z,O) is an isomorphism. The four-dimensional Hilbert tangent space therefore maps isomorphically. Forms on these rank-one deformations add no directions up to strict isometry, since off the finite support they differ by a scalar unit and a square root exists locally. This avoids needing a rank-one determinant map for arbitrary families in the étaleness argument.

6. The congruence 8Y₁ ≡ 3 mod 4 follows from −681 + 12ν₂₂ whenever ν₂₂ is a constant integer. Even allowing the four-dimensional vertex sign to vary as a constant integer would leave the weaker condition −243ν₄ + 12ν₂₂ − 924 = 0. Computing ν₄ = −1 suffices to rule it out, independently of the explicit repeated-point calculation.
