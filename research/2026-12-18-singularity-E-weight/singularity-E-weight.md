# The weight of the E singularity (three defects at one point)

Date: 2026-12-18. Follows `research/2026-12-18-three-coincident-weight/` (three defects at one point count 52 + 4ν_E, ν_E not computed).

## Answer

1. **ν_E = 3.** The Euler obstruction of the 13-dimensional germ X1 at its origin is 3, so under the convention of the earlier notes (Behrend weight = Euler obstruction, the sign is the same at every point) the E point weighs 3. Method: the Brasselet–Lê–Seade formula with a linear form that is checked to be generic, plus torus localisation (sections 3 and 4). It is calibrated (section 5) and cross-checked through a second set of fixed points, but that cross-check uses the same method; a fully independent second method (Lê–Teissier polar multiplicities) was not done.
2. **Three defects at one point on a stable SP2 bundle count 20·1 + 16·2 + 4·3 = 64** (weight 1 gives 40).
3. **The guess ∏(1-q^m)^-4 (1-q^2m)^-4 fails**: it needs 56 (ν_E = 1). Its four-defect value 175 therefore has no support.
4. **Totals and the growth bound do not move.** ν_E first enters the totals at charge 8, so the charge 4 to 7 tables of the previous note stand (odd minus even at charge 7: 782,308.5; shifts 15/2 and 8 still fail). The local coefficients 1, 4, 18, 64 are all at or above the weight 1 values 1, 4, 14, 40, so the growth bound stays at shift 8 or more (same assumption as before: no stratum counts negatively). 119/4 (shift 9/2) still cannot hold together with the rule; 119/4 against 2400 is not decided here.
5. **Four defects are not cheap**: 65 singular points in 6 kinds, two of them (excess 6 and 8) new; each kind needs its own germ and its own generic form (section 6).

## 1. The germ, rechecked

- `main` and the shared copy were both on f5a59ca before this note.
- **X1** (`x1lib.m2`, derived by hand): B1, B2 ∈ sl3 (16 variables of weight 1) and w (weight 2). With C = [B1,B2]: third row of C = 0, Ω = [[C10, C11, C12], [−C00, −C01, −C02], [C12, −C02, w]], and ΩB1, ΩB2 symmetric. This comes from solving the moment equation C = −A0 Ω with A0 = k0∧k1 = J ⊕ 0 at the E point, after splitting off the traces and the three framing parameters.
- **Same germ as the previous note** (`rr_x1.m2`): dimension 13, 7 minimal generators (3 quadrics, 4 cubics), Betti 1, 7, 12, 7, 1, tangent cone of degree 9 with Betti 1, 7, 12, 8, 2, prime. These are the invariants that `e1.m2` printed.
- **Own gauge slice at E** (`rr_slice.m2`, i = [I3 | x], all of B1, B2, Ω free): dimension 18 and multiplicity 9, as X1 × C^5 should give.
- **By hand**: X1 is smooth wherever det Ω ≠ 0 (in an Ω-orthonormal frame B1, B2 become symmetric with a non-zero antisymmetric commutator, and nothing non-zero in so3 commutes with two such matrices, so the commutator map is a submersion), and on the w axis (the four equations (ΩB_a)_{2j} − (ΩB_a)_{j2}, j = 0, 1, have linear parts B_a,2j there).
- **Symmetries (by hand)**: the torus (t1, t2, a, b), with B_a(i,j) of character t_a + c_i − c_j, c = (a, −a, b), and w of character t1 + t2 − 2b; SL2 rotating (B1, B2) (C and Ω are unchanged, the equations are linear in B_a); SL2 conjugating colours 0 and 1.

## 2. Torus-fixed points of P(X1)

The fixed points of the full torus on the weighted projective variety P(X1) are the 17 coordinate points and two lines of diagonal matrices (B1 diagonal, B2 = 0, and the reverse).

| points | type | script |
|---|---|---|
| B1 or B2 = E20, E21 (a7, a8, b7, b8); the w point | smooth | `coordpts.m2` |
| B1 or B2 = E01, E02, E10, E12 (a2, a3, a4, a6, b2, b3, b4, b6) | cone over Gr(2,5) × smooth (Betti 1,5,5,1, linear parts of the skew matrix span 10) | `grcheck.m2`, `fcheck.m2` |
| diagonal, positions of colours 0 and 2 (or 1 and 2) equal, e.g. B1 = diag(1,−2,1) | cone over Gr(2,5) × smooth (tangent cone: one linear form and the 5 Pfaffian quadrics, degree 5) | `p2germ.m2`, `grlocal.m2` |
| diagonal, colours 0 and 1 equal (B1 = diag(1,1,−2)), and all other diagonal points | smooth | `pair.m2`, `diagchk.m2` |

Colours 0 and 1 are paired by the form, so their collision is smooth; colours 0, 2 and 1, 2 span isotropic planes and give the Gr(2,5) cone, as in the two-defect note. An earlier run in this session showed Betti 1, 6, 8, 3 at a3, but its grading was not contracting; with a contracting cocharacter (`fcheck.m2`) the point is of Gr(2,5) type. The Euler obstruction of the Gr(2,5) cone is 2 (`grEu.m2`, Schubert calculus: ∫ c(T Gr)/(1+σ1) = 2, χ(Gr) = 10).

## 3. Method

**Brasselet–Lê–Seade**: Eu_X(0) = χ(X ∩ B_ε ∩ {l = δ}, Eu_X) for a linear form l that is generic at 0, meaning dl is not a limit of tangent hyperplanes at 0. X1 is weighted homogeneous with positive weights and l has weight 1, so this is χ(X1 ∩ {l = 1}, Eu). If l is a weight vector for a subtorus, the subtorus that fixes l acts on {l = 1}, and the Euler characteristic weighted by Eu (which is invariant) is the same sum over its fixed points.

**Genericity criterion (by hand).** For l of weight 1: dl is a limit of tangent hyperplanes at 0 if and only if dl lies in the closed conormal fibre Λ̄_q at some point q ≠ 0 of X1. (Rescale a sequence (p_n, ξ_n) → (0, dl) by the contracting action until p_n sits on the unit weighted sphere; the w component of ξ_n is damped by an extra factor, the rest of dl is unchanged.) The set of such q is closed in P(X1) and invariant under the torus that rescales l, so if it is non-empty it contains a fixed point of that torus (Borel). So it is enough to test the fixed points. At a smooth point Λ̄_q is the conormal space; at a point of type Gr(2,5) cone × smooth it is the set of covectors that vanish on the smooth factor and whose Gr part is a tangent hyperplane of the Gr(2,5) cone (the dual Grassmannian).

**Coordinates fail this test.** Every off-diagonal coordinate and w is conormal at some smooth fixed point (`conorm.m2`), so none of them is generic. The diagonal coordinates pass at smooth points but a1 alone vanishes on the stratum tangent at the Gr points b3, b6 (`fcheck.m2`).

## 4. The computation with l = a1 + b5

l = B1(0,0) + B2(1,1) is a weight vector for the subtorus {t1 = t2}. Its fixed components on P(X1) are the lines L_i = P(a_i, b_i) for i = 2, 3, 4, 6 (Gr type), 7, 8 (smooth), the w point, and the P^3 of diagonal pairs.

- **Lines L_i.** Every point of L_i is g·p_i for p_i a coordinate point and g in the rotating SL2. The pull-back g*l is u1 a1 + u2 b1 + u3 a5 + u4 b5 with U = [[u1, u2], [u3, u4]] = [[1, 0], [0, 1]]·g, so det U = 1. At each p_i the script finds the subspace K of such forms that vanish on the stratum tangent (Gr points) or are conormal (smooth points) (`genchk.m2`): a2: 2b1 + b5; a4: b1/2 + b5; a7: 2b1 + b5; a8: b1/2 + b5; a3: b1, b5, a1/2 + a5; a6: b1, b5, 2a1 + a5. At a3 and a6 the forms of K that lie in the dual Grassmannian are only a1/2 + a5 (resp. 2a1 + a5) and some x b1 + z b5 (`dualgr.m2`). Every one of these has det U = 0, so no point of any L_i is bad.
- **w point.** Conormal space spanned by da7, da8, db7, db8 (`conorm.m2`); l is not in it.
- **Diagonal pairs.** At smooth diagonal pairs with l = 0, l is never conormal (`diagchk.m2`, also for a second form). The singular diagonal pairs are exactly the collision lines (0,2) and (1,2) (`diagchk.m2`). At B1 = diag(1,−2,1) the forms vanishing on the stratum tangent are 2a1 + a5 and 2b1 + b5, at diag(−2,1,1) a1/2 + a5 and b1/2 + b5 (`grlocal.m2`); again det U = 0, so no bad point.

So l is generic. The subtorus fixing l is the 2-torus (a, b); its fixed points on {l = 1} are the diagonal pairs with B1(0,0) + B2(1,1) = 1, an affine 3-space. Its strata: the three collision loci, each an affine line, disjoint (a triple collision is 0, not on {l = 1}); Euler obstruction 1 on the (0,1) line, 2 on the (0,2) and (1,2) lines, 1 elsewhere. The rest has χ = 1 − 3 = −2. So

**Eu(0) = −2·1 + 1·1 + 1·2 + 1·2 = 3** (`localise.py`).

**Cross-check through other fixed points.** χ(P(X1), Eu) by the full torus: 5 smooth coordinate points, 8 Gr points, two diagonal lines carrying 4 each: 29. χ(P(X1) ∩ {l = 0}, Eu) by the {t1 = t2} fixed points (the four Gr lines 4 each, the two smooth lines 2 each, the w point, the plane of diagonal pairs with l = 0: 5): 26. Difference 3. This only checks the bookkeeping: it uses the same genericity and the same local types.

## 5. Calibrations

- Smooth point: 1.
- Gr(2,5) cone: 2 by Schubert calculus (`grEu.m2`), the value the earlier notes used.
- Two-defect germ with the trace kept (Gr(2,5) cone × smooth): with l = B1(0,0), which is generic because it has a component along the smooth trace direction, the same bookkeeping gives the fixed line B1 = diag(1, s), smooth except the collision point: 0·1 + 1·2 = 2. Correct.
- Two-defect germ with the trace removed: a diagonal form would give 1, which is wrong. The genericity test catches it: p00 + 2 q00 is conormal at smooth fixed points on three of the fixed lines (`calibY.m2`). So the test is not vacuous.

## 6. Consequences

- **Three defects at one point**: 64. Local coefficients so far 1, 4, 18, 64. A factor with only (1−q^m) and (1−q^2m) terms is fixed by the first three (∏(1−q^m)^-4 (1−q^2m)^-4) and gives 56, so that shape is out. Three coefficients cannot fix a closed form.
- **Totals**: unchanged up to charge 7 (ν_E enters first at charge 8).
- **Growth bound**: stays at shift 8 or more, under the same no-negative-strata assumption.
- **Four defects** (census in the previous note): 65 singular points, (0,27,8,5)×24 (excess 3, probably Gr type), (0,28,10,6)×8 and (0,28,11,7)×16 (excess 4), (0,30,12,6)×8 and (0,30,13,7)×8 (excess 6), (0,32,18,10)×1 (excess 8). The method of this note applies, but each kind needs its germ, its torus-fixed strata and a checked generic form; the excess 6 and 8 kinds are new singularities. Not a quick check.

## 7. Split of the work

- **By script** (Macaulay2 1.22 over ZZ/32003; Python exact integers): recheck of X1 and of the slice at E; Jacobian ranks at fixed points; germ types and the Gr(2,5) test; conormal tests at smooth fixed points; the forms vanishing on stratum tangents; the dual Grassmannian test; the symbolic check on the plane of diagonal pairs; the calibration on the two-defect germ; the Gr(2,5) Euler obstruction; the bookkeeping (`localise.py`).
- **By hand**: the derivation of X1 and its smoothness off det Ω = 0; the SL2 symmetries; the genericity criterion (rescaling, Borel); Λ̄ at Gr points; moving the test from L_i to coordinate points with SL2; the Brasselet–Lê–Seade formula on a weighted cone; the localisation step; germ = tangent cone for Pfaffian germs with independent linear parts (Buchsbaum–Eisenbud).
- **Assumed**: the monad equations as the local model of the rule's stack (first order only, from the defect-weight note); Behrend weight = Euler obstruction at these points (no extra normal-cone components, not checked); computations mod 32003 represent characteristic 0.

## 8. Suggested next test

Weigh the four-defect points with this method, starting with the 24 points of excess 3 (probably Gr(2,5), weight 2) and the 24 of excess 4 (compare with E). That gives the fifth local coefficient and tests any closed form for 1, 4, 18, 64. An independent check of ν_E = 3 by Lê–Teissier polar multiplicities would remove the single-method caveat but is heavy (12 polar multiplicities of a 13-dimensional germ).
