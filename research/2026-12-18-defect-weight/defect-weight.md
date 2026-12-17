# The weight of one point defect, from the rule's own sheaf model

Date: 2026-12-18. Status: research note, not peer reviewed. Scripts and their outputs are next to this note.

## 0. Result

**One point defect on a stable SP2 bundle gets weight 1 for each of its positions, and the positions at a point form a projective 3-space, so the rule's own model counts 4 per point (96 on K3). This confirms the rule's "four kinds of defect" at first order. It is not 2 and not 3/2.**

- The one-defect sheaf is a smooth point of the rule's stack: its tangent space has dimension 6k - 20, the same as the space of bundles of that charge. It has no Higgs fields and its automorphisms are just plus and minus 1. So its Behrend weight is +1.
- Three derivations agree: the tangent space of the pair (sheaf, form) by Macaulay2, the monad (ADHM type) model by an exact Python script, and a local to global argument by hand.
- The same method gives 2 for SU(2), N for SU(N), 2n for SP(n).
- The stringy value 2 and the value 3/2 are not weights inside this model. They count a different space. The sheaf space is a resolution of the singular space of ideal instantons that is not crepant (discrepancy n - 1 = 1 for SP2), and that discrepancy is exactly the gap between 4 and 2.
- New, and not asked for: with the rule's own Behrend weight, **two defects at the same point count 18, not 14**. Of the 14 torus fixed sheaves, the 4 whose two normal directions span an isotropic plane sit at a singular point (a cone over the Grassmannian Gr(2,5)) of weight 2. The earlier notes on charges 4 to 7 took every weight to be 1, so their rows with two or more defects at one point are not the rule's literal values.

Nothing here gives a number for SP2 at charge 3, so 119/4 against 2400 stays open.

## 1. The model, and what a one-defect symplectic sheaf is

The rule (work/k3-main.md, section 1): torsion free sheaves E with a form w: Lambda^2 E -> O that is nondegenerate away from points, strict isometries, Higgs field a skew endomorphism, weighted by the intrinsic Behrend function of the classical stack (plus flag corrections at semistable objects, which do not occur here).

A one-defect sheaf on a stable symplectic bundle V of rank 2n is E = ker(V -> k_p), with the form restricted from V. Its data: the point p and the covector lambda in P(V_p^*) = P^{2n-1}. Locally E = R^{2n-1} + m, with R the local ring and m the ideal of the point. The symplectic group of V_p acts transitively on covectors, so all one-defect sheaves at p look alike. Their Euler number is 2n, which is 4 for SP2.

Definitions tried, and how the answer depends on them:

| Reading | T1 at the defect sheaf | Weight per position | Count per point |
|---|---|---|---|
| Pair (E, w), w on the plain exterior square (the rule) | local 3, global 6k - 20 | 1 | 2n = 4 |
| Same with the derived exterior square | same: for m the derived exterior square equals the plain one (by hand) | 1 | 4 |
| Framed sheaves on the plane, monad equations | 2n + 2 = local 3 + framing 2n - 1 | 1 | 4 |
| SP(1) as SU(2): trace free sheaf model instead of the form model | same T1; T2 is 0 instead of 1 | 1 | 2 |
| Ideal instantons (bundle plus a point, the singular space C^{2n}/±1), stringy count | not a sheaf model | n.a. | 2n/n = 2 |

Inside the strict sheaf model there is no ambiguity that changes the number. The only way to get 2 is to change the space.

## 2. Tangent and obstruction spaces of the pair (script: one_defect_t1.m2)

Deformations of the pair are governed by a three step sequence built from Ext(E,E) and Ext(Lambda^2 E, O):

Hom(E,E) -> Hom(Lambda^2 E, O) -> T1 -> Ext^1(E,E) -> Ext^1(Lambda^2 E, O) -> T2 -> Ext^2(E,E) -> Ext^2(Lambda^2 E, O) -> T3 -> 0.

T1 is computed directly as first order deformations of a presentation with a form, modulo changes of basis. Results over the local ring of a point, all by Macaulay2:

| Group | T1 (local) | of which form only | Ext^1(E,E) | T2 | T3 |
|---|---|---|---|---|---|
| SP(1) | 3 | 0 | 3 | 1 | 1 |
| SP(2) | 3 | 0 | 5 | 1 | 1 |
| SP(3) | 3 | 0 | 7 | 1 | 1 |

- Local T1 = 3 for every n: two directions move the point, one smooths the defect. Of the 2n + 1 sheaf directions, 2n - 2 do not carry the form.
- T2 = T3 = 1 at a defect sheaf, and both vanish at a bundle. The model's own obstruction space jumps by one along the defect locus, and T3 is not zero. So the pair's deformation theory is not a symmetric (Tanaka and Thomas type) obstruction theory there, and no virtual localisation formula can be read off from it directly. The Behrend weight is still defined, and it is what the rule uses.
- For comparison, an orthogonal sheaf with one length-one defect (a half charge defect) has no smoothing direction: T1 is 2 or 3, and only the two that move the point carry the form. This agrees with the earlier notes, which treated those defects as an artifact.

## 3. The smoothing family (by hand, checked by script)

Take the sheaf F_t = R^3 / (x, y, t) with the form w_t(a, b) = det((x, y, t), a, b). At t = 0 it is m + R with the form restricted from R^2 (so E = F_0 + a trivial symplectic summand of rank 2n - 2). For t not 0 it is a symplectic bundle. So the one obstruction class in T2 does not obstruct: the smoothing direction integrates. monad_complex.py, part C, checks the three claims symbolically.

## 4. The monad model (script: monad_complex.py)

Framed symplectic sheaves on the plane with second Chern number k and rank 2n are given by B1, B2 in End(K), i: W -> K, and a symmetric Omega: K -> K^*, with

e_a = Omega B_a - B_a^T Omega = 0, mu = [B1, B2] + i G^{-1} i^T Omega = 0,

stability, modulo GL(K). (This is the framed symplectic sheaf description in the literature; I use it from memory and check it against section 2 below.) The equations satisfy one identity, sym(Omega mu) = sym(e_1 B2 - e_2 B1), so they form a four term complex with Euler characteristic 2k(n + 1).

For k = 1 the space is C^2 times the total space of O(-2) over P^{2n-1}: smooth of dimension 2n + 2. The fibre coordinate is Omega = t, the defect locus is the zero section t = 0. The script finds, with exact rank computations:

| | T0 | T1 | T2 | T3 |
|---|---|---|---|---|
| SP(n), n = 1..4, at a defect sheaf (t = 0) | 0 | 2n + 2 | 1 | 1 |
| SP(n), at a bundle (t = 1) | 0 | 2n + 2 | 0 | 0 |
| SL(N), N = 2..5, ADHM, at a defect sheaf | 0 | 2N | 0 | |

T1 is the same on both sides of the defect divisor, so the space is smooth across it, and the framed T1 equals the local T1 of section 2 plus the 2n - 1 framing directions. Second method, same answer.

## 5. From the local model to K3, and the weight (by hand)

Let V be stable of charge k - 1 on K3 and E a one-defect sheaf in it, of charge k. Let A be the sheaf of infinitesimal isometries of V that preserve E; sp(V)/A has length 3 for SP2. Then

0 -> H^1(A) -> T1(E, w) -> H^0(local T1) -> H^2(A),

and H^2(A) is dual to Hom(A, O) = H^0(sp(V)) = 0 because V is stable. H^0(A) = 0 for the same reason. So

T1 = h^1(A) + 3 = (6(k - 1) - 20 + 3) + 3 = 6k - 20.

The bundles of charge k have dimension 6k - 20, the defect sheaves form a divisor in their closure (section 3 gives the smoothing, and it globalises because H^2(A) = 0). So the stack is smooth at E. Higgs fields are H^0(A) = 0, automorphisms are ±1, there are no equality flags. The Behrend weight is (-1)^(6k - 20) = +1.

Count: for each stable V and each point, the Euler number of P^3 times weight 1, so **4 per point, 96 on K3**.

A second reading through the shifted cotangent bundle of the derived stack (where the extra T2 and T3 would enter) gives the same 4: over the defect divisor the extra fibre is an affine line modulo the additive group, of class 1.

## 6. Why not 2 or 3/2

Calibration first, same two scripts: SU(2) gives 2 (P^1 of defect sheaves, each a smooth point), SU(N) gives N, SP(n) gives 2n. For SU(N) the sheaf space is the Gieseker space, a crepant resolution of the ideal instanton space, so sheaf count and stringy count agree (both N).

For SP(n) the sheaf space near a one-defect sheaf is the total space of O(-2) over P^{2n-1}, which resolves C^{2n}/±1. The symplectic form pulled back from the bundle side degenerates on the zero section, and its top power vanishes there to order n - 1 (script, part D, n = 1, 2, 3). So the resolution is crepant only for n = 1. The stringy count divides by the discrepancy plus one: 2n / n = 2 for every n. That is the earlier note's 2, and it is a statement about the singular space with its own volume form, not about the sheaves.

The value 3/2 (from the factor with eta(tau) eta(2 tau) to the power -36) does not appear in any reading tried here.

## 7. Extra: two defects at the same point (scripts: two_defects.m2, euler_obstruction.py)

Not asked for, done because the same method reaches it and it changes earlier numbers.

Two defects at p on a stable SP2 bundle: quotients of V of length 2 at p. The torus fixed ones number 14 = 8 + 6:

- 8 with a cyclic quotient (a covector and a direction in the surface),
- 6 with quotient k_p + k_p, one for each coordinate plane of covectors. Of these, 4 planes are isotropic for the inverse form and 2 are not.

By hand, at a quotient k_p + k_p, the framed monad equations reduce after a slice to X, Y, T in C^3 and a scalar z (the pairing of the two covectors), with

X x Y = z T, T.X = 0, T.Y = 0.

- Plane not isotropic (z a unit): T = X x Y / z, a graph, smooth. Weight 1.
- Plane isotropic (z vanishes at the point): the slice is the affine cone over Gr(2,5) in its Plücker embedding. It has an isolated singular point, dimension 7. Its normal cone has one component of multiplicity 1, so the Behrend weight is the Euler obstruction up to the sign of the dimension, and the Euler obstruction of a cone over a smooth variety is the Euler number of the variety minus that of a hyperplane section: 10 - 8 = 2. Weight 2.
- Cyclic quotient: smooth, weight 1. (Checked at the fixed point and at two other cyclic points. The rest of the cyclic locus has a free scaling and adds nothing to Euler numbers.)

By script:
- two_defects.m2, part A: local T1 of the pair plus framing directions equals the framed T1 of the monad complex at five sheaves (8, 8 for SP(1); 12, 15, 12 for SP(2)). So the monad equations and the pair model agree to first order, including the jump to 15 at the isotropic plane.
- part B: tangent cones of the framed equations. Linear of dimension 16 at the cyclic and non isotropic points. At the isotropic point: prime, codimension 3, degree 5, five quadrics, Betti numbers 1, 5, 5, 1; the hand slice equals the Plücker ideal of Gr(2,5) after an explicit linear change of coordinates; singular locus the origin; normal cone one component of multiplicity 1.
- euler_obstruction.py: point counts over the fields with 2, 3, 5 elements give 10 and 8; the complement has q^4 + q^6 points. By hand: the complement is a C^2 bundle over the non isotropic planes of a symplectic C^4, which retract to a 4-sphere, Euler number 2.

Tally with the rule's Behrend weights: 8 x 1 + 2 x 1 + 4 x 2 = **18**, against 14 with every weight 1. For SU(2) everything is smooth and the count is 5 either way.

Limits of this part: the singularity type at the isotropic point rests on the monad equations to second order. The first order agreement with the pair model is checked, the second order is not checked independently. The local to global step is the same as in section 5 (H^2(A) = 0 for stable V) and is by hand.

A guess, from this one coefficient only: 1, 4, 18 are the first terms of prod (1 - q^m)^-4 (1 - q^2m)^-4, whose next term is 56 (against 40). On K3 that would be (eta(tau) eta(2 tau))^-96, the same shape as the factor the bridge wants but with 96 in place of 36. The extra 4 equals the Euler number of the isotropic planes, which is the number of short roots of SP2.

## 8. What it implies

- **Kinds of defect.** At first order the rule has four kinds per point, confirmed by its own deformation theory. Single defects cannot be reweighted to 2 or 3/2 inside the model.
- **Allowed shift.** The growth bound (shift at least 8 at four kinds) stands. If the two-defect weight 18 reflects a real extra factor, the rule's own count grows faster than four kinds and the bound gets worse, not better. Shift 9/2 is not reachable from the rule by any change of single-defect weight.
- **119/4 against 2400.** Unchanged. Charge 3 for SP2 is defects on the trivial bundle, which is not stable, and the repo's main note already uses a Behrend weight there. This note does not recompute it.
- **Earlier counts at charges 4 to 7.** They took weight 1 everywhere. Rows with one defect per point are confirmed. Rows with two or more defects at one point on a stable bundle are not the rule's literal values: each isotropic two-defect position weighs 2. So the "no shift up to 8 fits" statements were made for the weight-1 version of the rule; the literal rule needs the corrected local counts before those comparisons are final.
- **The model itself.** T2 = T3 = 1 at defect sheaves, for every n and even for SP(1), where the trace free SU(2) model has T2 = 0. The strict form model is not a symmetric obstruction theory at defects. A Vafa and Witten count defined by a virtual class of this model would need a choice there; the Behrend weight does not.

## 9. What is script, what is by hand, what is assumed

Script (exact arithmetic, all asserts pass):
- one_defect_t1.m2: local T1, T2, T3 and Ext groups for SP(1), SP(2), SP(3), and the orthogonal comparison.
- monad_complex.py (28 checks): the monad complex at k = 1 and k = 2, the SL(N) calibration, the smoothing family, the vanishing order n - 1.
- two_defects.m2 (6 checks): first order match of the two models at two defects, tangent cones, the Gr(2,5) identification, the normal cone.
- euler_obstruction.py (15 checks): the Euler obstruction 2 and the tally 18.

By hand:
- the local to global sequence and T1 = 6k - 20 (section 5),
- smoothness from T1 = dimension, and weight (-1)^dim,
- the reduction of the two-defect chart to X x Y = zT, T.X = T.Y = 0,
- the Euler obstruction formula for a cone, and the free scaling on the cyclic locus,
- the stringy count 2n/n,
- the derived exterior square of m, and the shifted cotangent reading at the end of section 5.

Assumed:
- the monad equations as the local model of framed symplectic sheaves (from memory of the literature; checked here only to first order against the pair model),
- that the rule's stack near a defect sheaf on K3 is the local model times a smooth factor (follows from H^2(A) = 0 if the local model is right),
- the product guess in section 7 rests on one coefficient.

## 10. Suggested next test

The rule's own Behrend weight for three defects at one point of a stable SP2 bundle, by the same two scripts (monad equations at k = 3, tangent cones and normal cones at the 40 torus fixed sheaves). The guess predicts 56; weight 1 gives 40. If 56 holds, redo the charge 5 to 7 totals with the factor prod (1 - q^m)^-4 (1 - q^2m)^-4 and rerun the bridge comparison.

## 11. Files

- scripts/one_defect_t1.m2, scripts/monad_complex.py, scripts/two_defects.m2, scripts/euler_obstruction.py
- scripts/conelib.m2 (copy of the normal cone helper from research/2026-12-17-weight-48-points/)
- output/*.out.txt: the outputs of the four scripts
- Tools: Macaulay2 1.22, Python 3 with sympy 1.14.
