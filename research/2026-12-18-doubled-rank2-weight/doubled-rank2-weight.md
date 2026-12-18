# The weight of the doubled rank-2 (O(2)) points, computed from the local model (Dec 18, 2026)

**Result.** In the local model built from deformation theory (formality on K3, the Higgs field of local K3, Bu's self-dual flag coefficients, finite-field counts summed over every O(2) torsor), the doubled rank-2 points weigh **5/4 in both sectors**:

| point | stabiliser | rule | this computation |
|---|---|---|---|
| even: X ⊗ W, per X (X in a K3 of rank-2 sheaves) | O(2) | b = 5/4 | **5/4** = 1/4 (X ⊗ W) + 2 × 1/2 (P¹ of self-extensions) |
| odd: S₀ ⊗ W with one point instanton at p, per p | O(2) × O(1) | a = 3 | **5/4** = 1/4 (ideal point) + 2 × 1/2 (P¹ of half-split extensions) |
| rigid S₀ ⊗ W (κ) | O(2) | 1/4 | **1/4** |

So **odd minus even at charge 4 is 24(a − b) = 0**, not the rule's 42 and not duality's 3. The rule's b is right; its a is wrong, and all of the 42 comes from the odd-sector defect family, which the local model does not contain. The two O(2) components matter for exactly one term, the weight 1/4 at the closed point: the split torsor gives 1/2, the non-split one gives 0, the flag gives −1/2 × 1/2. Twisting the orientation by the determinant of O(2) flips 1/4 to −1/4 and leaves the P¹ terms alone, so over **every** choice of orientation on either side D(4) ∈ {−12, 0, 12}. Duality's 3 needs a − b = 1/8, which no choice reaches.

This moves the open problem off the rule's O(2) weights and onto the bridge (or onto the identification of these self-dual invariants with the physical Sp(2) Vafa–Witten number): the shift note's D = κ/E needs D(4) = 12κ = 3, the honest local weights give 0 with κ = 1/4.

## 1. The local model (by hand)

**Formality.** For a polystable sheaf on K3 the dg Lie algebra RHom(E, E) is formal (Kaledin–Lehn–Sorger, Budur–Zhang), so the moduli near E is the quadratic moment-map reduction of Ext¹ by Aut(E). On local K3 (where Vafa–Witten lives) one adds the Higgs field φ ∈ Lie Aut(E) and the potential f = ⟨φ, μ(a)⟩. Self-dual objects follow Bu (arXiv 2302.00038, 2503.20667): only the self-dual part of each Ext, and ε^sd = Σ C(−1/2, n)·(Hall-module products), so here 1, −1/2, 3/8, with no (L − 1) factor.

**Even sector, X ⊗ W.** X is a stable rank-2 sheaf with a symplectic form, W a 2-dimensional orthogonal space, Aut = O(2). sp(X ⊗ W) = sl(X) ⊗ (1 ⊕ V₂) ⊕ so(W), with V₂ the traceless q-symmetric endomorphisms of W (the standard O(2) representation, weights ±2). So

- Ext¹_sd = T_X ⊗ 1 (moving X) ⊕ T_X ⊗ V₂ = C² ⊕ (x, y), x, y ∈ T_X = C², weights +2, −2;
- the so(2) part of the bracket is ½ tr(AB)[s, t], so μ = ω(x, y), the Mukai form on T_X;
- Higgs field φ ∈ so(2), on which the swap acts by −1; f = φ·ω(x, y).

**Odd sector, S₀ ⊗ W plus one point instanton.** In Bu's self-dual complexes a point instanton is O_p[−1] with an orthogonal form (Aut O(1), the ADHM dual group of an Sp instanton). The polystable object is S₀ ⊗ W ⊕ O_p[−1], Aut = O(2) × O(1). Ext¹_sd = T_p (moving p) ⊕ Ext²(O_p, S₀ ⊗ W) = C² ⊕ (S₀|_p ⊗ W), the only obstruction is H²(ad S₀ ⊗ W) = so(2)* (the Ext² cross terms and the O(1) parts vanish), and μ is the O(2) moment map on S₀|_p ⊗ W, μ = ω(u₊, u₋). The diagonal μ₂ acts trivially, the effective group is again O(2) acting on C² ⊗ W. **The odd chart is isomorphic to the even chart**, with p in place of X. This is why a = b.

**Fibre over the polystable point.** Points whose orbit closure contains it: φ = 0 (φ² is invariant) and u Q⁻¹ uᵀ = 0, i.e. x = 0 or y = 0. The fibre is the closed point plus the two half-lines, which the swap identifies: one P¹ of self-extensions (even) or half-split extensions (odd).

**Behrend function (by hand).** At the origin f = φ·(nondegenerate quadric in 4 variables); its Milnor fibre {φq = 1} ≅ {q ≠ 0} has a free C* action, so χ = 0 and ν = (−1)^dim on the chart, +1 on the stack. Off the origin μ is a submersion and Crit is smooth of the right dimension, ν = +1. So ν ≡ 1 on the fibre in both sectors.

**What replaces the rule's defect family.** The rule's odd defects are torsion-free sheaves F_u, u ∈ P³ minus the two Lagrangian lines, modulo O(2): (P¹ × P¹)/swap, χ = 3. In the chart these u are points with μ(u) ≠ 0 or not on the fibre: only u₊ ∥ u₋ is unobstructed (the diagonal, the rule's "limits of bundles"), and those smooth into the stable bundles S₀ ⊥ S₋ (the 276), whose Uhlenbeck contraction collapses P(S₀) onto the ideal point, like Hilb² → Sym². The fibre is instead the ideal point and the two lines the rule excludes as Gómez–Sols unstable. There is no Gieseker-type chamber to resolve this: O(2) × O(1) has only characters of finite order, so King stability is trivial and the reduction μ = 0 has no symplectic resolution.

## 2. The computation (by script)

`scripts/local_weights.py` (standard library; output `out/local_weights.txt`), brute force over F₃, F₅, F₇, then the closed form at q → 1 (evaluated exactly at q = 1 + 10⁻⁴⁰):

- |O(split)| = 2(q − 1), |O(non-split)| = 2(q + 1), the stabiliser of an isotropic line has q − 1 elements, and Σ 1/|O| = q/(q² − 1) = [BO(2)].
- Fibre counts: 2q² − 1 for the split form, 1 for the non-split form (its Frobenius swaps the two lines), the same under the O(1) twist; attracting locus q².
- ε^sd = [(2q² − 1)/(2(q − 1)) + 1/(2(q + 1))] − ½·q²/(q − 1) → **5/4** for both sectors. Closed point: 1/2 + 0 − 1/4 = 1/4. κ: q/(q² − 1) − ½/(q − 1) = 1/(2(q + 1)) → **1/4**.
- With the orientation twisted by det of O(2) (non-split torsor counted with −1): 3/4 and κ = −1/4. D(4) over all twists: −12, 0, 12.

## 3. Calibration

Run (all pass):

1. **SU(2), class 2[I_p] on K3** (Joyce–Song / Toda multiple cover, 1 + 1/4 per point, total 30 = Tanaka–Thomas charge 2). Chart: commuting nilpotent triples (B₁, B₂, φ) in sl₂, counted by brute force: 1 + (q + 1)(q³ − 1). (q − 1)ε → **5/4**, 24 × 5/4 = **30**. The same count without the Higgs field gives 3/4, so the Higgs field is required; this fixed the method before it touched SP2.
2. **SO(3), one point on the rigid twisted S₀** (known 48 = 24 × χ(P¹) inside 324 = e(Hilb²)). Chart C² ⊕ C², torus, f = φ⟨w, u⟩: **2** per point.
3. **SP2 charge 0, O⁴** (the rule's X₀ = 5/32): Springer counts of nilpotent cones (sp₄ over F₃ checked by brute force, 3⁸), ε^sd = S₂ − ½(A₁S₁ + A₂) + ⅜A₁² → **5/32**.
4. **κ = 1/4**, the rule's value.

Not run:

- **SU(2) at charge 4 (176,337)**: needs every stratum of the charge-4 moduli, not done.
- **The coincident-defect counts 4, 18, 64, 215, 676.** These are values of the rule's own torsion-free (Quot) local model, not known answers, so they cannot calibrate a different model. They do not transfer: at zero flux the Sp(4) moment map on a point instanton is u ⊗ u, so Crit forces u = 0 and there are no defect directions at all. One point on O⁴ weighs 5/32 here, against the rule's P³ (4).

## 4. Bearing on κ, X₀..X₂ and 119/4

- **κ = 1/4 holds** in this model (−1/4 under the det twist). **X₀ = 5/32 holds.**
- **X₁ does not.** The same model gives zero-flux charge 1 = 24 × 5/32 = **15/4** (O⁴ plus one point instanton, weight 5/32 per point), where the rule has 0 (all one-defect O⁴ sheaves are strictly semistable and the flags cancel them). In X₃ = 1024κ + 1025ε − 872X₀ + 222X₁ − 12X₂ this alone adds 222 × 15/4 = 832.5. X₂ (two points, O(2) dual group, and the other charge-2 strata) was not recomputed. So **119/4 is not a number to rely on**; the formula is untouched, but see the next point.
- **The real conflict.** The shift note derives Z_odd − Z_even = κ/E, so D(4) = 12κ. Here D(4) = 0 with κ = 1/4 and no orientation choice helps. Either the shift argument (six-dimensional origin, counterterm, z = 0) is wrong for SP2 on K3, or Bu's self-dual invariants are not the physical Sp(2) Vafa–Witten numbers (for example in how the O(2) and O(1) component groups enter), or there is an odd charge-4 object outside both lists. The doubled rank-2 weight itself is no longer the open point.

## 5. What was done how

- **By script:** all finite-field counts (O(2) orders, torsors, parabolic, fibre and attracting-locus counts, twisted counts, commuting nilpotent triples in sl₂, the sp₄ nilpotent cone over F₃), every q → 1 limit, the assembly 306 = 276 + 30 on both sides and the list of D(4) under twists.
- **By hand:** the charts (formality, the decomposition of sp(X ⊗ W), μ = ω(x, y), the odd Ext groups and their identification with the even chart), the fibre over the polystable point, the Behrend function, the reading of the rule's defect family, the zero-flux moment map u ⊗ u.
- **Assumed, not proven:**
  1. Formality of RHom for polystable symplectic sheaves on K3 (proved for sheaves; assumed for Bu's self-dual complexes, including O_p[−1]).
  2. Bu's self-dual invariants with ν (his ε^sd and integration map) are the right SP2 Vafa–Witten numbers, with the Higgs field of local K3 as in Tanaka–Thomas.
  3. A point instanton is O_p[−1] with an O(1) form; no other self-dual point objects at charge 4.
  4. The motivic Euler characteristic as Bu defines it ([BZ/2] = 1), and the orientation either trivial or det-twisted (both computed).
  5. The rest of the charge-4 lists from the earlier notes: 276 on each side with weight 1, the odd 276 being the open part of the Uhlenbeck chart (S₀ ⊥ S₋), and 24 points / 24 X's.
  6. The Behrend function computed on the fibre only, by the Milnor-fibre and smoothness arguments above.
