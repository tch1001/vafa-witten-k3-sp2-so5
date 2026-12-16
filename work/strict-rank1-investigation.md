# A direct strict symplectic rank-one calculation on K3

This is an independent working argument for the specified classical stack and numerical rule. It calculates \(1/4,0,30\) and supplies a comparison with the ordinary rank-two Tanaka–Thomas pair formula. Its extension to a higher-rank physical path integral or to Bu's derived self-dual complexes needs a separate argument.

## 1. What the rule means

Work over \(\mathbb C\) with a projective polarized K3 surface \(S\) of Picard rank one and a trivialization of its canonical bundle. For charge \(k\), use the stack \(M_k^{\rm str}\) of Gieseker semistable torsion-free rank-two sheaves \(E\) with a chosen isomorphism \(\det E\simeq\mathcal O_S\) and a traceless Higgs endomorphism \(\phi\). All morphisms preserve the chosen trivialization. On the locally free locus of a rank-two sheaf, the determinant trivialization is precisely an alternating form, and the skew-adjoint endomorphisms are precisely traceless ones. The form extends along \(\bigwedge^2 E\to\det E\). At a singularity it need only be nondegenerate away from the singular set. The endomorphism preserves the Harder–Narasimhan filtration so underlying and Higgs semistability agree. For a saturated rank-one subsheaf \(D\), its orthogonal is \(D\), so equality of the symplectic Hilbert-polynomial inequality in this rank is \(2P_D=P_E\).

Let \(F_k^{\rm str}\to M_k^{\rm str}\) retain a choice of a saturated \(\phi\)-invariant rank-one subsheaf satisfying that equality. Write \([Y]_\nu\) for the compactly supported rational Hodge–Deligne realization of the stack \(Y\), weighted by the **ambient object stack** Behrend function pulled back to \(Y\). The flag stack never receives its own intrinsic Behrend function here. Set \(\mathbb L=uv\) and take \(u,v\to1\) after cancellation, for instance \(u=v=t\to1\). The rule to test is

\[
C_k=\lim_{\mathbb L\to1}\left([M_k^{\rm str}]_\nu-\tfrac12[F_k^{\rm str}]_\nu\right).
\]

In the calculations below the limits are regular. A quotient by a special group is evaluated by dividing by the class of that group. This follows from [Bridgeland, §3.3, especially Lemmas 3.8–3.9](https://arxiv.org/pdf/1002.4372#page=12). Neither a nonspecial normalizer nor a finite stabilizer is treated by division by its order. The weight \(-1/2\) matches the one-step coefficient in [Bu, (4.1.3.1)](https://arxiv.org/pdf/2503.20667#page=22). The ordinary sheaf argument in §4 below independently explains that coefficient for rank two.

## 2. Direct low-charge calculation

At charge zero every semistable sheaf here is trivial. Indeed \(E^{**}\) is slope semistable and its second Chern class is nonpositive, hence vanishes by Bogomolov, leaving no defect of \(E\). Riemann–Roch and \(h^0(E^\vee)\le 2\) give two sections and they generically span, since a degree-zero saturated rank-one subsheaf has at most one section. Their constant determinant trivializes \(E\). The trivial bundle has no first-order deformations. Thus \(M_0^{\rm str}=[\mathfrak{sl}_2/SL_2]\) is smooth of stack dimension zero, with weight \(+1\). Lines give its Borel subgroup version. Consequently

\[
C_0=\lim_{\mathbb L\to1}
\left(\frac{\mathbb L^2}{\mathbb L^2-1}
 -\frac{\mathbb L}{2(\mathbb L-1)}\right)=\frac14.
\]

At charge one, a section destabilizes because \(\chi(E)/2=3/2<2\). Then \(\chi(E)=3\) contradicts \(h^2(E)=h^0(E^*)\le2\). The bound follows since \(E^*\) is slope semistable of degree zero, so two independent sections cannot lie in the same rank-one subsheaf, and three sections are linearly dependent by their constant pairwise determinants. Thus \(C_1=0\).

At charge two the objects and flags have the following description. Apply [Tanaka–Thomas Lemma 5.19](https://arxiv.org/pdf/1702.08488#page=22) with Higgs field zero to \(E\). It follows that it is an extension of two point ideals. Alternatively, an elementary model useful for keeping all Higgs fields is
\[
0\to E\to H^0(Q)\otimes\mathcal O_S\to Q\to0,\qquad \operatorname{length}(Q)=2.
\]
Indeed \(h^0(E)=0\), \(\chi(E)=2\) and \(h^2(E)\le2\) imply \(h^1(E)=0\), \(h^2(E)=2\). The two sections of \(E^*\) have nonzero constant determinant by the slope bound. They identify \(E^{**}\) with the trivial bundle of rank two. Taking the quotient gives the sequence above. Conversely, evaluation of the global sections of a length-two sheaf onto that sheaf is surjective. Its kernel has no sections and lies in the trivial bundle. A positive-slope subsheaf is then impossible, and only a trivial rank-one subsheaf of degree zero could destabilize on a Picard-rank-one surface.

Endomorphisms of \(E\) induce endomorphisms of \(Q\) by functoriality of the double dual. Conversely every endomorphism of \(Q\) preserves the sequence. Thus adding \(\phi\) amounts to considering a length-two sheaf on \(X=S\times\mathbb A^1\), with trace zero for the extra coordinate, and with a volume on the two-dimensional space of global sections. At the level of families, relative derived Hom from \(E\) to \(\mathcal O\), pushed to the base, has only degree zero on each fibre by Serre duality and the two vanishings just proved. It is therefore locally free of rank two in degree zero and commutes with base change. Its evaluation gives the relative embedding, with fibrewise injectivity giving a flat length-two quotient. Conversely evaluation of a flat family of length-two sheaves gives flat kernels and is inverse to this construction. The determinant agrees with the determinant of the space of sections, as can be seen on the complement of the finite-support locus, followed by relative Hartogs extension in codimension two. In this description equality lines correspond to invariant length-one submodules. A saturated equality line has degree zero and defect one, so its constant double-dual line maps onto a length-one subsheaf of \(Q\). Intersecting the preimage of a length-one submodule with \(E\) recovers the corresponding saturated line by using its one-dimensional subspace of global sections.

The Behrend weight is \(+1\) throughout the object stack by §3. There are three strata.

### Distinct spectral factors

Write \(C=\{(x,y,\lambda)\in S^2\times\mathbb A^1:(x,\lambda)\ne(y,-\lambda)\}\), with involution \(\sigma(x,y,\lambda)=(y,x,-\lambda)\), and \(D=C/\langle\sigma\rangle\). This action is free. Writing \(T\subset SL_2\) for the diagonal torus and \(N\) for its normalizer, the object and flag stacks on this stratum are \([C/N]\) and \([C/T]\). The action on \(C\) factors through \(N/T\). The group \(N\) need not split as a semidirect product.

Compute the first class via the \(SL_2\)-space \(Z=(C\times(SL_2/T))/\langle\sigma\rangle\). The identification \(SL_2/T=(\mathbb P^1)^2\setminus\Delta\) realizes its Weyl involution by swapping the two lines. In \(Z\), the piece with one line at infinity is \(C\times\mathbb A^1\), using the unique ordering with the first line at infinity. The piece with both lines finite is a rank-two vector bundle over \(D\) minus a diagonal line subbundle, by descent of the permutation representation along the étale double cover. Thus
\[
[Z]=\mathbb L[C]+(\mathbb L^2-\mathbb L)[D].
\]
The combined class is
\[
\frac{[Z]}{\mathbb L(\mathbb L^2-1)}
 -\frac{[C]}{2(\mathbb L-1)}
=\frac{[D]-[C]/2}{\mathbb L+1}.
\]
Its limit is zero because \(e_c(C)=2e_c(D)\). Only the Euler characteristics here can be related by the degree of the cover in general. Replacing the unflagged class with half the flagged one at the outset would miss the exchange monodromy.

### Repeated split factor

The repeated spectral factor must be at \((x,0)\). The stabilizer of the unflagged object is \(SL_2\). The stabilizer with a line selected is its Borel subgroup, of class \(\mathbb L(\mathbb L-1)\). This gives
\[
[S]\left(\frac1{\mathbb L(\mathbb L^2-1)}
       -\frac1{2\mathbb L(\mathbb L-1)}\right)
 =-\frac{[S]}{2\mathbb L(\mathbb L+1)}\ \longrightarrow\ -6.
\]

### Nonsplit length-two object

A nonsplit object supported at \((x,0)\) has a unique simple submodule, so the flag step leaves a factor \(1/2\). In a frame whose first line is that submodule, the nonzero extension parameter belongs to the punctured fibre of \(T_S\oplus\mathcal O_S\). The group of changes of the frame with fixed determinant and first line is the special Borel subgroup, acting via the square character on the extension parameter. This yields
\[
\frac{[S](\mathbb L^3-1)}{2\mathbb L(\mathbb L-1)}
\ \longrightarrow\ 36.
\]
In particular the residual \(\mu_2\) in the automorphism group produces no extra factor \(1/2\) in this realization. The same conclusion follows from \([B\mu_2]=[\mathbb G_m/\mathbb G_m]=1\) with the square action. The nonzero vertical direction is included. Keeping only tangent directions along the surface in this summand would replace 36 by 24.

The three contributions give
\[
C_2=0-6+36=30.
\]
In fact the last two summands combine to
\([S](\mathbb L^2+2\mathbb L+2)/(2(\mathbb L+1))\).
This direct calculation never uses 30 as a numerical input.

## 3. Independent check of the ambient Behrend signs

For two distinct spectral points the ordered support and trace condition give a smooth base of dimension five, with a one-dimensional stabilizer. The stack is smooth of dimension four, so its sign is positive. Near a repeated spectral point choose analytic coordinates on \(S\) and a volume frame. On a length-two module the three coordinate operators take the form \(xI+A,\ yI+B,\ C\), with \(A,B,C\) traceless. Their commuting equations are the vanishing of all two-by-two minors of the matrix with columns \(A,B,C\) in a basis of \(\mathfrak{sl}_2\), since the bracket identifies \(\bigwedge^2\mathfrak{sl}_2\) with \(\mathfrak{sl}_2\). Scheme-theoretically the chart is therefore \(\mathbb A^2\times\operatorname{Crit}(\det_3)\) modulo \(SL_2\). At rank one of this matrix the chart is smooth of dimension seven, covering all nonsplit objects, including mixed horizontal and vertical extensions. Its quotient has sign \(+1\). At the zero matrix the ambient critical chart has dimension eleven. The determinant Milnor fibre has Euler characteristic zero, since the circle acting on rows by \(\mathrm{diag}(z,z^{-1},1)\) acts freely on the nonzero determinant fibre and preserves a round Milnor ball. Hence the chart has Behrend value \((-1)^{11}(1-0)=-1\). The smooth \(SL_2\) atlas has relative dimension three, giving value \(+1\) on the quotient.

These intrinsic signs use [Behrend, Proposition 1.5 and the critical-locus formula](https://arxiv.org/pdf/math/0507523#page=8) and [Joyce–Song, Theorem 4.3, Corollary 4.5 and equation (4.2)](https://arxiv.org/pdf/0810.5645#page=37). A second check on fixed points follows from [Tanaka–Thomas Proposition 5.9 and Remark 5.10](https://arxiv.org/pdf/1702.08488#page=19). Their trace-free stack retaining scalar automorphisms has sign \(-1\) there. Adding a determinant trivialization is a smooth torsor of relative dimension one, changing the sign to \(+1\).

## 4. A direct comparison with the Tanaka–Thomas extraction rule

The following argument explains why the single flag coefficient works in symplectic rank one. It extends at the level of the stated numerical prescription to any even charge \(k=2d\) on the same surface. Use the full Higgs stack \(M\) with determinant **class** trivial, retaining scalars and allowing the trace, and its rank-one equality flag stack \(F\). All weights below pull back from \(\nu_M\), except for the strict stacks where they pull back from \(\nu_{M^{\rm str}}\). The trace-free stack \(M^0\) satisfies \(M=M^0\times\mathbb A^1\) by translation of the Higgs field. Adding a trivialization of the determinant gives a \(\mathbb G_m\)-torsor over \(M^0\). Both maps are smooth of relative dimension one, so their sign changes cancel. The same maps apply to flags. Consequently
\[
 [M^{\rm str}]_\nu-\tfrac12[F^{\rm str}]_\nu=
 \frac{\mathbb L-1}{\mathbb L}\left([M]_\nu-\tfrac12[F]_\nu\right).
\]
This uses the relative determinant line over a base, and does not require a global section of the torsor.

Take \(n\gg0\), \(m=\chi(I_Z(n))\) for a length-\(d\) subscheme, and write \(P\) for the stable Joyce–Song pair space with its intrinsic Behrend weight. The map forgetting the section is smooth of relative dimension \(2m\), with no change of sign. A bad nonzero section lies in a unique invariant saturated equality line. Indeed over the generic point the section determines its line, and a saturated subsheaf is the intersection of that line with \(E\). An equal-polynomial line in a semistable object is necessarily saturated. Its corresponding nonzero-section flag therefore maps by geometric bijection onto the bad nonzero sections, with identical stabilizers. Using vector bundles of sections over the two stacks gives
\[
 [P]_\nu=(\mathbb L^{2m}-1)[M]_\nu-(\mathbb L^m-1)[F]_\nu.
\]
Substitution makes the cancellation explicit,
\[
[M^{\rm str}]_\nu-\tfrac12[F^{\rm str}]_\nu=
\frac{\mathbb L-1}{\mathbb L(\mathbb L^{2m}-1)}
\left([P]_\nu-\tfrac12(\mathbb L^m-1)^2[F]_\nu\right).
\]

For the flag term the ordered rank-one factors range over \((S^{[d]}\times\mathbb A^1)^2\) with two scalar automorphism groups. After multiplying by \((\mathbb L-1)^2\), these two denominators disappear. Over strata of the ordered base with constant dimensions of Hom and Ext, the remaining stacks of exact sequences are extension vector spaces divided by additive Hom groups. This follows either from the two-term complex presenting the relative extension stack after stratification or the usual Hall extension description in [Tanaka–Thomas §2.2](https://arxiv.org/pdf/1702.08488#page=11). Additive factors specialize to one. The Behrend weight is constant along scalar orbits of nonzero extension vectors, as rescaling produces isomorphic middle objects. Their weighted Euler characteristic vanishes. At the split extension the full-trace object stack has weight \(+1\). For coincident eigenvalues this follows by translating to zero and applying Proposition 5.9 and Remark 5.10. For distinct eigenvalues it is smooth locally a product of the two rank-one stacks of even stack dimensions \(2d\). Therefore
\[
\lim_{\mathbb L\to1}(\mathbb L-1)^2[F]_\nu=e(S^{[d]})^2.
\]
The resulting strict limit is
\[
 C_{2d}=\frac{e(P,\nu_P)-\tfrac12 m^2e(S^{[d]})^2}{2m}.
\]
This is precisely the positive K3 convention of [Tanaka–Thomas (4.2)](https://arxiv.org/pdf/1702.08488#page=15) and [(5.18)](https://arxiv.org/pdf/1702.08488#page=22). The rank-one Higgs pair invariant there is \(e(S^{[d]})\). At odd charge there is no equal-polynomial rank-one factor. The same argument with section rank \(r_n=\chi(E(n))\) gives \(C_k=(-1)^{r_n}e(P,\nu_P)/r_n\), agreeing with their primitive case. This comparison is via geometry of sections, without identifying Hall integration maps in different categories.

## 5. Scope

The comparison uses our particular classical determinant-trivialized rank-two stack and strict equality-line rule. At a point ideal \(I_x\), its derived dual has nonzero degree-one cohomology, so a singular generically symplectic sheaf is not automatically one of the self-dual Higgs complexes of [Bu, §6.5](https://arxiv.org/pdf/2503.20667#page=50). This calculation does not identify those compactifications or derive the physical measure for higher rank. In rank four a chain of equality subsheaves can contain a plane isomorphic to \(\mathcal O\oplus I_x\), which fails ordinary Gieseker semistability. Counting such a chain needs an explicit rule and cannot be inferred from Bu's semistable-factor product. The same concern applies to derived-dual quotient conditions.
