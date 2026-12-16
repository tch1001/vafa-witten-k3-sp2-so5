# A charge-one calculation in the numerical self-dual Higgs-complex model

This is a proposed proof for the particular numerical invariant of [Bu, §§4.1–4.2, 6.5](https://arxiv.org/html/2503.20667v1). It uses the phase-zero geometric stability below. Neither the proof nor the number is a published result I located. The comparison with gauge theory is open. The most delicate point for independent review is the local singularity calculation in §3.

## 1. What the formula asks for

Use a complex projective K3 surface S, a volume form, and a rational ample class ω. Take I=id, L=O, s=0, ε=−1 in Bu §6.2.2. Take the self-dual surface stability in Bu Example 6.2.5 with central charge

    Z(E) = rk(E) ω²/2 − ch₂(E) + iω·c₁(E).

This uses the Chern character. We take the usual tilt at slope zero with skyscrapers at phase 1. In its phase-zero category E has ordinary cohomology F=H⁰(E), a slope-zero semistable torsion-free sheaf, and T=H¹(E), a finite-length sheaf. Indeed in the tilted heart E[1] has F and T as its two cohomology sheaves. Their contributions to Im Z are nonnegative and must both vanish. See [Bridgeland, §6](https://arxiv.org/pdf/math/0307164) for the tilted heart. The charge k=−ch₂(E)=−ch₂(F)+length(T) is nonnegative by Bogomolov and the Hodge index theorem. On K3 it is integral even before imposing c₁=0. A phase-zero object of charge zero has F semistable with c₁=0 by equality in Hodge index, and T=0.

For θ of rank d=2n, c₁=0 and k=1, Bu §6.5.5 calls for the integral of the *numerical* Behrend function of the ambient self-dual Higgs stack against the epsilon motive. By (4.1.3.1) and (4.2.5.1), each self-dual flag with m isotropic steps has multiplier binom(−1/2,m). The weight comes from the total Higgs object, even for a term represented by a flag stack. Bu distinguishes the motivic invariant (4.3.6.2). No specialization of the latter is used here.

## 2. Classifying the reduced locus and flags

Write V=ℂ^d with alternating form J and Pₚ=kₚ[−1].

For a semistable vector bundle W of slope zero and rank r, h⁰(W)≤r. Indeed, saturate the image of a maximal set of generically independent sections. Its determinant has nonpositive degree and a nonzero section, hence is trivial. Determinant ratios express every other section in their span over ℂ. Equality implies W is trivial because the determinant of the r sections is nowhere zero. The same bound holds for W*. Apply this to W=F** with c₁(F)=0 and c₂(F)≤1. Then

    h⁰(W)+h⁰(W*) ≥ χ(W) = 2r−c₂(W) ≥ 2r−1,

so W or W* has r sections and W is trivial. This argument also proves that every phase-zero, charge-zero object of rank r is O^r.

At charge one, if T=0 then F is singular. Its derived dual has nonzero H¹ by local duality applied to F**/F. Otherwise F=O^d and T=kₚ. The extension O^d → E → Pₚ has class in Ext¹(Pₚ,O^d). A nonzero class dualizes to a nonzero map O^d → kₚ, which is surjective. Its kernel then represents the derived dual of E, contradicting H¹(E)≠0. Thus

    E ≅ O⊗V ⊕ Pₚ.

There are no degree-zero mixed maps in either direction. A shifted Koszul resolution of Pₚ in degrees −1,0,1 supports a nondegenerate graded skew pairing. In a local resolution Λ²U → U → O with differential contraction with (x,y), take the wedge on U and minus the natural product between degrees −1 and 1 in both orders. The latter two terms are odd. A trivialization of det T_S supplies the required global line identification. The multiplicity of Pₚ is therefore orthogonal, with group μ₂. The skew-adjoint Higgs endomorphism is φ∈sp(V) on O⊗V and zero on Pₚ.

This classification also describes reduced families. Over a reduced finite-type base all fibre dimensions of the perfect Rπ_*E are constant, hence A=H⁰Rπ_*E is a vector bundle compatible with base change. Its evaluation O⊗A → E is symplectically nondegenerate by the fibre description. The adjoint gives an orthogonal splitting. The complement is a flat family of length-one sheaves shifted by −1, so is the sheaf of a graph tensored by a line and shifted. Graph duality gives the line a symmetric pairing valued in the pullback of det T_S, trivialized as above. Thus the reduced stack is

    S × Bμ₂ × [sp(V)/Sp(V)].

Every noncentral graded piece in the left half of a self-dual flag occurs paired with its dual, with the same nonnegative integral charge. Hence all those pieces have charge zero. These flags therefore consist of ordinary φ-invariant isotropic flags in V. The central subquotient still contains the shifted point. In the reduced flag stacks replace [sp(V)/Sp(V)] by [Lie(P)/P] for the corresponding parabolic P. Multiplicity flags in the shifted point would contribute at least two units of charge. Bu §§2.1.6, 2.2.8 and 3.2 define the underlying filtration operation.

## 3. Local equations without a general formality assumption

Let Y be the derived stack of phase-zero self-dual surface objects, before the Higgs field. Its tangent is the fixed part of RHom(E,E)[1] under the derivative of inverse-dualization. Fixed parts are exact over ℂ. At E as above, writing g=dim sp(V)=d(d+1)/2, the cohomology groups of the tangent in degrees −1,0,1 are

    sp(V),     TₚS ⊕ V,     sp(V).

Indeed the O block has H¹(O)=0 and contributes sp(V) in degrees −1 and 1. The point block contributes TₚS from the two point motions, exhausting Ext¹(Pₚ,Pₚ). Its Ext⁰ and Ext² fixed parts vanish. In a Koszul model the degree-two map between the two odd terms is symmetric under transpose and killed by negative transpose. Alternatively the 0-shifted symplectic structure pairs obstruction and automorphism Lie spaces. The two mixed Ext¹ spaces are dual by Serre duality and identified by the involution. Each is a copy of V after J is fixed. There is no other tangent cohomology. The derived stack is quasi-smooth near this point. For the 0-shifted structure see also [Bu, Proper moduli spaces, §1.3](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/blms.70447).

Choose a smooth atlas U→Y of relative dimension a. Its tangent at a lift has dimension a−g+2+d, and its obstruction dimension is g by the tangent sequence. By [Arinkin–Gaitsgory, Corollary 2.1.6 and §8.1](https://arxiv.org/pdf/1201.6343#page=17) one can locally present U as a derived zero locus on a smooth scheme. Eliminate equations with independent linear terms by the implicit function theorem. This gives a local analytic presentation by exactly g equations with zero linear parts on smooth M of dimension a−g+2+d.

The reduction of Y is S × BSp(V) × Bμ₂ by §2 without φ. Smooth base change thus gives U_red a smooth germ of dimension a−g+2. At every nearby point of this germ the tangent dimension of U is dim M by the same calculation. Consequently the equations belong to the square of the ideal of U_red. In coordinates (s,u) cutting out U_red by u=0, they are sums of terms uᵢuⱼ with analytic coefficients. The normal tangent is the mixed V.

Their quadratic terms span all Sym² V*. To see the required scheme-theoretic inclusion, forget the form and consider the universal perfect complex over the atlas modulo the cube of the maximal ideal m at the point. Write e for its first-order class in Ext¹(E,E)⊗m/m². The class e∪e vanishes in Ext²(E,E)⊗m²/m³ by multiplication of the two coefficient factors. Indeed, filtering the complex by the powers of m yields consecutive extension classes. In the Artin ring A with m³=0 and W₀=m/m², take the exact sequence 0→W₀→A/m²→ℂ→0 and tensor over ℂ with W₀. Map it to 0→m²→m→W₀→0 by multiplication on the left, (b⊗w)↦b·s(w) for any linear lift s of W₀ to m in the middle, and the identity on the right. These maps are A-linear. Derived tensoring with the universal complex over A identifies the consecutive connecting maps as e and e multiplied by W₀. Their composite vanishes since the first connecting map lifts through the object obtained by tensoring with m itself, using 0→m→A→ℂ→0. Equivalently this is the ordinary quadratic obstruction of a perfect complex. In the O-to-O block the mixed maps are a row uᵀJ times a generator O→Pₚ[1], and a column u times a generator Pₚ→O[1], up to nonzero constants. Their Yoneda pairing is nonzero by Serre duality. No other products contribute to this block since Ext¹(O,O)=0. Thus all entries of u(uᵀJ) vanish in m²/m³. This proves the claim about the span, a stronger assertion than just set-theoretic non-liftability of nonzero vectors.

There are exactly g monomials uᵢuⱼ with i≤j. The coefficient matrix expressing the g equations as their combinations is invertible at the point, hence locally invertible. Changing equation basis therefore identifies the derived chart with the derived zeros of these monomials.

By [Bu, §6.5.3](https://arxiv.org/html/2503.20667v1#S6.SS5), the self-dual Higgs stack is the shifted cotangent of Y. The classical truncation of this shifted cotangent pulls back along any smooth atlas to the classical singularity cone of that atlas by [Arinkin–Gaitsgory, §§8.1.5–8.1.6](https://arxiv.org/pdf/1201.6343#page=76). Its local equation as a critical locus follows directly from the dual Jacobian presentation or [Jiang–Thomas, Proposition 2.8](https://arxiv.org/pdf/1408.2541#page=6). In coordinates it is the critical locus of

    W(u,Q) = uᵀQ u,     Q symmetric,

with a−g+2 additional smooth coordinates. At u=0 the identification of the obstruction variable with the Higgs field is dual to the Yoneda map above. Under the Serre trace pairing this sends φ to a nonzero scalar multiple of Jφ, in particular preserving rank. More intrinsically, the quadratic obstruction Sym² V→sp(V) is an isomorphism, equivariant under Sp(V), and its dual identifies the symmetric form by the same trace pairing.

## 4. Numerical Behrend value

At Q of rank r the analytic Schur complement and congruence split W into

    x₁²+…+xᵣ² + zᵀR z

near the origin with R a free symmetric matrix of size d−r. Other variables are smooth spectators. The circle acting by (z,R)↦(λz,λ⁻²R) preserves this function and a sufficiently small ball. The Euler characteristic of its Milnor fibre equals that of the fixed locus. For r>0 this is a nondegenerate quadratic Milnor fibre with Euler characteristic 1−(−1)^r. For r=0 the fixed locus is empty. By [Behrend, equation (4)](https://arxiv.org/pdf/math/0507523#page=8) the ambient scheme sign is (−1)^(a+2+d), and the smooth atlas sign is (−1)^a. Since d is even,

    ν(E,φ) = (−1)^rank(φ).

This sign is independent of any motivic orientation. The use of the cone before replacing the stack by its reduction matters here.

## 5. Explicit numerical integral at d=2

Take L to be the affine-line class. In Bu's localized stack motive ring [Bμ₂]=1 by writing it as the quotient of G_m by the square action of G_m. The remaining quotient groups are special. The only nontrivial flag of positive half-rank is a line. Write G=SL₂, H its Borel. Then [G]=L(L²−1), [H]=L(L−1). The weighted contributions per point, with the coefficient −1/2 for flags, are

    φ=0        1/[G] − 1/(2[H])                     → −1/4
    rank 1    −(L²−1)/[G] + (L−1)/(2[H])            → −1/2
    rank 2     (L³−L²)/[G] − (L²−L)/(2[H])          →  0.

The rank-one locus is the nonzero nilpotent cone in sl₂, a punctured line bundle over ℙ¹. In the Borel it is a punctured affine line. The eigenline double cover in rank two is already accounted for by using the two quotient presentations, without assuming a product with a two-element set. The sum is regular at L=1. The proposed computation of Bu's numerical class gives

    24 (−1/4 − 1/2) = −18.

The earlier −6 coincides with the zero-Higgs contribution alone. That coincidence does not prove that the old motivic argument literally dropped the nilpotent term. The two calculations use different procedures. The reference Tanaka–Thomas SU(2) count is zero. A single nonzero overall rescaling cannot identify this candidate with those invariants in the same charge convention. Nothing here establishes a physical partition function or precludes a different geometric compactification or a more complicated comparison.

## 6. Extension to every symplectic rank

Here is a new algebraic evaluation of the full numerical flag sum under §§1–4. The parameter z tracks symplectic rank n and Q=L⁻¹. The result for n≥1 is

    vw^(sd)_(2n,0,1) = 24 [zⁿ] (1−z)^(3/4).

The constant 24, if included, counts the isolated type Pₚ at virtual rank zero. All series limits below are coefficientwise. Only rational functions in L enter any fixed coefficient. The statement is for the numerical self-dual Higgs-complex definition.

### A. Symmetric matrix parity

Let F_d be the rank-parity weighted motive of the space of symmetric d×d matrices and H_d=Q^{d(d+1)/2}F_d. Partition by entry (1,1) and the remaining first row. A nonzero diagonal pivot extracts rank one, a zero row extracts no rank, and a nonzero off-diagonal pivot with zero diagonal extracts rank two. For d≥2 this gives

    F_d = (1−(L−1)L^{d−1}) F_{d−1}
          + L^{d−1}(L^{d−1}−1) F_{d−2}.

In the last term pick a nonzero vector in the remaining first row, pivot on it, and keep the free corresponding row and column in the lower symmetric block. These reductions are piecewise trivial by choosing the first nonzero coordinate. Since H₀=1 and H₁=2Q−1, the normalized recurrence reduces by induction to

    H_d = Q^d + (Q^d−1)H_{d−1}
        = 1 + 2 ∑_{ℓ=1}^d ∏_{i=0}^{ℓ−1} (L^i Q^d−1).

The second expression follows by iterating the recurrence for H_d+1. The terms vanish for ℓ>d as well.

### B. Reduction to the nullity of one upper block triangular matrix

For residual symplectic rank r and final isotropic subspace of dimension b, write n=r+b. A flag in this subspace is specified by positive block sizes b₁,…,b_m with sum b, and parabolic P in GL_b. Let p be its Lie algebra. The associated symplectic parabolic has class

    [Sp_{2r}] [P] L^{2rb+b(b+1)/2}.

The parity sign is the rank parity of a symmetric matrix with blocks of sizes b,2r,b, of the form

    | 0    0    Uᵀ |
    | 0    R    X  |
    | U    Xᵀ   Y  |

where U runs through p up to transpose and sign, R and Y are symmetric, and X is unrestricted. If t=dim ker U then a pivot on U removes rank 2(b−t), leaving a free symmetric matrix of size 2r+t and t zero rows and columns. The remaining free entries give exactly the affine factors expected because

    2r(b−t) + b(b+1)/2 − t(t+1)/2 + (2r+t)(2r+t+1)/2
    = 2rb + b(b+1)/2 + r(2r+1).

For a formal exponent s=−1/2 define

    K_{b,t} = ∑_{compositions of b} binom(s,m) [U∈p with nullity t]/[P].

Include the empty flag at b=0. With a_j=1/∏_{i=1}^j(1−Q^i), b_r^*=1/∏_{i=1}^r(1−Q^{2i}), put

    A(z)=∑ a_j z^j,     B(z)=∑ b_r^* z^r.

The weighted flag sum per point of the K3 is

    C(z,L) = ∑_{r,b,t} z^{r+b} b_r^* K_{b,t} H_{2r+t}.

With H replaced by 1 it is exactly B(z)A(z)^s. Indeed [p]/[P] is the product of a_{b_i}. The factor (1+… )^s is the ordinary binomial series over compositions.

### C. The needed nullity averages

For a function of t, write the normalized sum

    M[f] = A(z)^(−s) ∑_{b,t} z^b K_{b,t} f(t).

We claim that for every Laurent polynomial f(X) with coefficients regular at L=1,

    lim_{L→1} M[f(L^t)] = f(1+sz) evaluated at L=1.

To prove this, let [t choose ℓ]_L be the Grassmannian motive. Integrate it over U by marking an ℓ-plane W⊂ker U. For a fixed composition, write w_i for the dimensions added by W along the flag, and let B_j=∑_{i≤j}b_i, W_j=∑_{i≤j} w_i. The locus of W has class

    ∏_i [b_i choose w_i]_L · L^{∑_i w_i(B_{i−1}−W_{i−1})}.

This follows by taking the graded subspaces and then their lifts modulo the lower parts of W. For such W the condition U(W)=0 imposes ∑_i w_iB_i independent linear equations on p, as seen in an adapted basis. After normalizing by [P] the combined motive is therefore

    ∏_i (a_{b_i} [b_i choose w_i]_L L^{−w_i b_i}) · L^{−∑_{i<j} w_i w_j}
    = Q^{ℓ(ℓ−1)/2} ∏_i (a_{b_i−w_i} a_{w_i} Q^{w_i(w_i+1)/2}).

Summing all nonempty blocks by the binomial formula gives

    M[[t choose ℓ]_L] = Q^{ℓ(ℓ−1)/2} z^ℓ [u^ℓ] D(u)^s,
    D(u)=∑_{w≥0} a_w Q^{w(w+1)/2} u^w = 1/A(−Qu).

The last equality follows from the q-binomial identity, or from the two generating-function recurrences. Hence for the Newton polynomial N_ℓ(X)=∏_{i<ℓ}(X−L^i),

    M[N_ℓ(L^t)] = [GL_ℓ] Q^{ℓ(ℓ+1)/2} (−z)^ℓ [u^ℓ]A(u)^(−s).

Use log A(u) = ∑_{m≥1} u^m/(m(1−Q^m)). Only the ℓth power of its linear term can give a pole of order ℓ in [u^ℓ]A(u)^(−s). It cancels against the zero of [GL_ℓ] with limiting prefactor ℓ!. The displayed normalized moment therefore tends to (sz)^ℓ, proving the claim for polynomials, since N_ℓ(X) tends to (X−1)^ℓ. For negative powers work modulo z^{N+1}. Only t≤N occurs and N_{N+1}(L^t)=0. Invert X modulo this monic polynomial whose constant term is a unit at L=1. The resulting polynomial agrees with X⁻¹ on all terms needed, and evaluates at L=1 to the truncated inverse of 1+sz. This proves the Laurent case.

### D. Combining the limits

The normalized B-average of Q^{2rj} for j≥0 is B(zQ^{2j})/B(z)=∏_{i=0}^{j−1}(1−zQ^{2i}), tending to (1−z)^j. The r and t averages are independent after dividing by B(z)A(z)^s. By §C and s=−1/2 they evaluate any polynomial in Q^{2r+t} at

    X=(1−z)/(1−z/2)

in the limit. Modulo z^{N+1}, the expression for H_{2r+t} in §A can first be truncated at ℓ=2N since 2r+t≤2N. It follows that

    lim C(z,L)/(B(z)A(z)^s)
      = 1+2∑_{ℓ≥1} (X−1)^ℓ = X/(2−X) = 1−z.

Finally log(B A^(−1/2))=∑_{j≥1} z^j/(2j(1+Q^j)), so its limit is the logarithm of (1−z)^(−1/4). The asserted rank series follows. In particular the first two positive ranks give −18 and −9/4. The latter agreement with the earlier dimensional-reduction guess follows here from a different calculation and does not establish physical agreement.

## 7. A caution about Euler specialization

The discrepancy between numerical integration and a proposed motivic route presents no formal paradox. For the motive [pt→Bμ₂], first taking fibrewise Euler gives the constant function 2 since its fibre is μ₂. Integrating by the conventions in Bu §§3.1.4–3.1.6 then gives 2χ([Bμ₂])=2. Direct motivic integration of this motive gives [pt], whose Euler characteristic is 1. No poles occur in this example. A theorem identifying the two procedures for a particular family of vanishing cycles would therefore need additional hypotheses. This toy example is not a calculation of the motivic invariant.

## 8. Independent finite-field check of §6C

I directly enumerated upper block triangular matrices rather than using the Grassmannian identity to classify them. This checks the nullity moments through isotropic dimension three at L=2,3 and the two expressions in §6A through dimension eleven. Such checks test the algebra only.

```python
from itertools import product, combinations
from fractions import Fraction as F
from collections import defaultdict
from math import prod

def rank(M,p):
    M=[row.copy() for row in M]
    r=0
    for col in range(len(M)):
        pivot=next((i for i in range(r,len(M)) if M[i][col]%p),None)
        if pivot is None:
            continue
        M[r],M[pivot]=M[pivot],M[r]
        for i in range(r+1,len(M)):
            scale=M[i][col]*pow(M[r][col],-1,p)%p
            M[i]=[(x-scale*y)%p for x,y in zip(M[i],M[r])]
        r+=1
    return r

def parity(d,q):
    vals=[1,2-q]
    for m in range(2,d+1):
        vals.append((1-(q-1)*q**(m-1))*vals[-1]
                    + q**(m-1)*(q**(m-1)-1)*vals[-2])
    return vals[d]

def binom(s,n):
    return prod((s-i)/(i+1) for i in range(n))

s=F(-1,2)
for p in [2,3]:
    Q=F(1,p)
    def gl(n):
        return prod(p**n-p**i for i in range(n))
    def a(i):
        return F(p**(i*i),gl(i))
    def powA(b,s):
        if not b:
            return 1
        total=0
        for m in range(1,b+1):
            for cuts in combinations(range(1,b),m-1):
                c=(0,)+cuts+(b,)
                total+=binom(s,m)*prod(a(j-i) for i,j in zip(c,c[1:]))
        return total
    for b in range(1,4):
        vals=defaultdict(F)
        for m in range(1,b+1):
            for cuts in combinations(range(1,b),m-1):
                c=(0,)+cuts+(b,)
                cols=[sum(j>=v for v in cuts) for j in range(b)]
                pairs=[(i,j) for i in range(b) for j in range(b) if cols[i]<=cols[j]]
                par=F(p**len(pairs),prod(a(j-i) for i,j in zip(c,c[1:])))
                for cells in product(range(p),repeat=len(pairs)):
                    M=[[0]*b for i in range(b)]
                    for (i,j),v in zip(pairs,cells):
                        M[i][j]=v
                    vals[b-rank(M,p)]+=binom(s,m)/par
        for ell in range(b+1):
            direct=sum(m*prod(p**t-p**i for i in range(ell)) for t,m in vals.items())
            formula=powA(b-ell,s)*gl(ell)*Q**(ell*(ell+1)//2)*(-1)**ell*powA(ell,-s)
            assert direct==formula,(b,ell,direct,formula)
    for d in range(12):
        v=1+2*sum(prod(p**i*Q**d-1 for i in range(l)) for l in range(1,d+1))
        assert v==parity(d,p)*Q**(d*(d+1)//2)
print('All tests passed')
```
