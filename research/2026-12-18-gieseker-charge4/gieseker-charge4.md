# Gieseker stability at charges 4, 5, 6, and what the literature says (Dec 18, 2026)

**Result.**

1. **Under Gieseker stability the charge-4 difference is −282, not −6.** The model-reconciliation note got −6 by assuming that the 276 strata the two flux sectors share stay in. They do not. On the odd side those 276 objects are orthogonal sums S₀ ⊥ A₁, where S₀ is the rigid piece and A₁ a piece one step up. χ(S₀) = χ(A₁) + 1, so S₀ is a direct summand with larger reduced Hilbert polynomial. **Every one of them is Gieseker-unstable.** On the even side the 276 are N ⊥ N′ with both pieces from the same K3 moduli, equal χ, and all stay. So under Gieseker:
   - odd(4) = 24 (only the one-defect S₀ ⊗ W family, weight 1 per point);
   - even(4) = 306 (unchanged);
   - **D(4) = odd − even = −282.**
2. **Charges 5 and 6, from the existing scripts.** Duality (κ/E, κ = 1/4) wants 3, 51/2, 166.

   | charge | Gieseker odd | Gieseker even | Gieseker D | rule D |
   |---|---|---|---|---|
   | 4 | 24 | 306 | **−282** | 42 |
   | 5 | 103,911 | 51,456 | **52,455** | 1,305 |
   | 6 | 9,703,616 | 14,802,016 | **−5,098,400** | 55,776 |

   The sign alternates and the size grows fast, while κ/E has positive, slowly growing coefficients. **Gieseker stability is further from duality than the rule at every charge tested.** Zero flux, from the reconciliation note: Gieseker gives 0, 0, 0 at charges 1 to 3, against the bridge's 479/4 at charge 3.
3. **Literature.**
   - **Bu, arXiv 2503.20667.** The body of §6.5 ("Vafa–Witten type invariants for surfaces") was not reachable in any copy (see Sources). In the parts read, Bu counts orthogonal and symplectic Higgs *complexes* on del Pezzo, K3 and abelian surfaces, using self-dual Bridgeland-type stability conditions, as "a motivic version and an orthosymplectic analogue" of Tanaka–Thomas. Nothing read claims an identification with physical Vafa–Witten invariants or S-duality. His thesis only suggests that SO(2n+1) and Sp(2n) "duality relations might be explored".
   - **Bu's semistability of a self-dual object is semistability of the underlying object, for a self-dual stability condition** (thesis Thm 2.3.4; definition by isotropic subobjects, Def 2.3.3). Gieseker stability is not self-dual in that sense. My inference, not his statement: Serre duality on K3 flips the slope term of the Hilbert polynomial but not the χ/r term. So his theorem supports neither "Gieseker" nor "Gómez–Sols" as the physical choice. It points at a self-dual one: slope, or Bridgeland as he uses.
   - **No paper found that computes Sp(2) or SO(5) Vafa–Witten invariants on any surface**, by sheaves or by physics.
   - **Tanaka–Thomas** use Gieseker stability of Higgs pairs for U(r) and SU(r) only.
   - **Gómez–Sols** (math/0103150, Remark 5.12) give an example of an orthogonal sheaf that is stable as an orthogonal sheaf but Gieseker-unstable as a sheaf. They note that the two notions agree for slope stability.

So the open choice is now sharper. The rule (Gómez–Sols) and Gieseker both fail the bridge, Gieseker badly. The stability that Bu's framework favours is a self-dual one (slope or Bridgeland), and it has not been counted here.

## 1. What changes under Gieseker (by hand)

Gieseker-semistable implies Gómez–Sols-semistable. For an isotropic E, p(E) ≤ p(F) and p(E^⊥) ≤ p(F) give P(E) + P(E^⊥) ≤ P(F). So the Gieseker objects are a subset of the rule's list, and the rule's strata list (charge6-count.md) covers them.

The Gieseker reading counts these objects with the same weights and the same flag formula (F₀ − ½F₁ + ⅜F₂ over **isotropic** equality flags, every Behrend weight 1). A strictly semistable object whose only destabilisers are non-isotropic therefore has no flag and counts like a stable one. This is how the reconciliation note set up the Gieseker reading. It is my definition, not taken from a paper.

The pieces X are stable with Hom(X, X) = C, so the only slope-0 rank-2 subsheaves are F ∩ X⊗ℓ (ℓ ⊂ W a line) or F ∩ X and F ∩ X′. Rank 1 and rank 3 subsheaves have negative slope. Family by family:

- **Orthogonal sum X ⊥ X′ with l defects.** Let δ = χ(X) − χ(X′) and j, j′ be the colengths of F ∩ X and F ∩ X′. F is semistable iff 2j ≥ l + δ and 2j′ ≥ l − δ. The rule kept all of these (no isotropic slope-0 subsheaf).
- **X ⊗ W with l defects.** Every line ℓ ⊂ W is tested, not only the two isotropic lines e±: 2j_ℓ ≥ l for all ℓ. Two lines cannot both fail (j_ℓ + j_ℓ′ ≥ l), so a Gieseker-unstable, rule-semistable F has a unique bad line, and it is non-isotropic.
- **Self-extensions of X, L(i,1) bundles, slope-stable rank-4 bundles with defects: unchanged.** The only slope-0 rank-2 subsheaf of a self-extension is the Lagrangian, which the rule already tests. A second one G with G ∩ X = 0 would kill the extension class, but Ext¹(X,X) → Ext¹(G,X) is injective for locally free X. For L bundles the same is assumed, not proved.

## 2. The local counts (script, with the arguments by hand)

`scripts/gieseker.py`, output `out/gieseker.txt`, 13 checks pass.

**Orthogonal sums.** The torus T_loc × T_X × T_X′ preserves j and j′. Its fixed points are 4-tuples of monomial ideals with j + j′ = l, so the Euler number of the semistable locus is the number of fixed points with 2j = l + δ. That is the existing engine B table at j = (l + δ)/2. The script checks engine B against a direct count of 4-tuples of partitions for every configuration. Consequences:
- l = 0, δ ≠ 0: everything is unstable (this is the odd 276 at charge 4).
- l odd, δ = 0: Euler number 0.
- Otherwise only the slice j = (l + δ)/2 survives.

**X ⊗ W.** Write U for the set the rule keeps and Gieseker removes. It fibres over the non-isotropic lines, a single O(2)-orbit with stabiliser {±1, ±r}, and its fibre U₁ over ℓ₁ is {j_ℓ₁ < l/2}. U contains no isotropic equality flags (j_± > l/2 there). In the rule's formula the split form contributes e(U₁)/2. The non-split form contributes the r-twisted count, e(U₁^r)/2. A torus diag(s, t) on (ℓ₁, ℓ₁^⊥) preserves U₁ and contains r, so both Euler numbers equal the number of fixed points with 2j < l:

  Δ(config) = Σ_{2j<l} B(config)[j],  A_G = A − Δ.

| defects | none | one | two points | double point | three points | 2 + 1 | triple point |
|---|---|---|---|---|---|---|---|
| rule A | 1/4 | 3 | 12 | 27/2 | 64 | 62 | 50 |
| Δ removed | 0 | 2 | 4 | 5 | 32 | 28 | 20 |
| Gieseker A_G | 1/4 | **1** | 8 | 17/2 | 32 | 34 | 30 |

**Independent check.** At m distinct points a defect is a 2×2 matrix up to scale, and j_ℓ drops exactly when the matrix has rank 1 with kernel ℓ. The script counts these over F_q for both forms of W, with and without the extra lines, interpolates and takes the rule's limit. It reproduces the rule's 3, 12, 64 and Gieseker's 1, 8, 32. The one-defect value 1 also matches the reconciliation note's P² minus a conic. The fixed-line formula is not checked this way at the double and triple points.

## 3. Calibration

Run:

| check | known | result |
|---|---|---|
| SU(2) on K3, charges 2 and 4 (reran `2026-12-17-su2-calibration/scripts/su2_calibration.py`, 42 checks) | 30, 176,337 (Tanaka–Thomas 1702.08488 Thm 1.7) | 30, 176,337 |
| SO(3) nonzero flux (reran `2026-12-17-odd-flux-rule/scripts/so3_calibration.py`) | e(Hilb) values, nothing at charge 7/4 | rank-2 picture right |
| rule regression inside `gieseker.py`: 306, 348, 128,256, 129,561, 19,032,160, 19,087,936 | earlier notes | reproduced |
| Gieseker A_G at 1, 2, 3 distinct points, from the definition over F_q | — | equals A − Δ |

Two of these deserve a caveat:
- **The rank-2 checks calibrate Gieseker too, but only partly.** In rank 2, Gómez–Sols and Gieseker agree, and the SU(2) assembly already keeps only pairs I ⊕ I′ of equal χ, which is the rank-2 form of the δ condition. What rank 2 cannot test is the extra lines in X ⊗ W (in rank 2 every line is isotropic) or a non-isotropic destabiliser.
- **There is no known SP2 number to calibrate the rank-4 Gieseker step against.**

Not run: nothing needed a package that was missing. The charge-3 SU(2) check (3200) still needs numba, as in the reconciliation note, and was not rerun.

## 4. What this means for the project

- **Neither stability gives D = κ/E: 3, 51/2, 166.**
  - Rule: 42, 1,305, 55,776.
  - Gieseker: −282, 52,455, −5,098,400.
  - The bridge also fails at zero flux for both: 2400 and 0 against 119/4 and 479/4.
- **Gieseker loses the odd/even balance.** Under the rule the 276 shared strata cancel. Under Gieseker they survive only on the even side, because the even pieces have equal χ and the odd pieces never do (v² = −2 against 2, 6, 10). This asymmetry is what you would expect from a stability that is not self-dual. It is a reason to doubt Gieseker as the physical choice that is independent of the bridge.
- **Next step (not started):** count with slope stability, which is self-dual and is the case in which Bu's theorem and Gómez–Sols Remark 5.12 both say that the symplectic and underlying notions agree. All the rule's objects are slope-semistable, so the difference would come from the treatment of strictly semistable objects (Joyce-type weights for slope), not from the object list.

## 5. Done how

- **By script** (`scripts/gieseker.py`, standard library; it imports the charge-6 scripts read-only):
  - engine B against the fixed-point count;
  - Δ and A_G;
  - the direct F_q check at distinct points;
  - the full assembly at charges 4 to 6 for both readings, with the rule regression;
  - κ/E coefficients.
  - Reran the SU(2) and SO(3) calibration scripts.
- **By hand:**
  - Gieseker ⊂ Gómez–Sols;
  - the list of slope-0 rank-2 subsheaves of each family;
  - χ(R2_m) = χ(R2_0) − m;
  - the uniqueness of a bad line;
  - the reduction U = O(2) ×_Stab U₁ and the r-twisted count;
  - the torus arguments;
  - that self-extensions are unchanged.
- **Read off papers** (by a helper with web access; arXiv shell downloads were refused):
  - Bu 2503.20667 (abstract, §1–§5.3) and his Oxford DPhil thesis (Def 2.3.3, Thm 2.3.4–2.3.5, §1.4.4, §1.5.5);
  - Bu 2512.24275 §4.2–4.3;
  - Tanaka–Thomas 1702.08487 §2.1 and 1702.08488 §2.1, Thm 1.7, §5.1, (5.16);
  - Gómez–Sols math/0103150 Def 5.4, Remark 5.12;
  - Wu 0802.2047 §4–5;
  - Schirren 2510.24531;
  - Kim et al. 1607.08557;
  - Duan et al. 2103.06044.
  - Bu's Cor 5.3.4 (DT invariants independent of the stability for numerically symmetric stacks) was seen only in a page summary and is not verified. If it applies to K3 Higgs complexes, Joyce-type invariants would not see the stability choice at all.

**Not reached:**
- the body of Bu §6.5 and thesis §4.3 and §8.4 (every copy cut off before them);
- the last part of each long PDF;
- Thomas, "Equivariant K-theory and refined Vafa–Witten invariants".

**Assumed, not proven:**
1. The rule's strata list at charges 4 to 6 is complete (hand classification in charge6-count.md). The slope-stable counts at odd charge 5 and charge 6 rest on its conjectural Lefschetz step. They are unchanged here.
2. The Gieseker reading uses the rule's flag formula over isotropic flags, with weight 1 for strictly semistable objects destabilised only by non-isotropic subsheaves.
3. The pieces X are stable, all pieces in a flux class share c₁^B, and only χ separates them (Picard rank 1).
4. Euler numbers by torus localisation at the punctual level, and the r-twisted count's limit equals e(U₁^r). This was checked from the definition only at distinct points.
5. The L(i,1) bundles have no slope-0 rank-2 subsheaf other than the Lagrangian.
6. κ = 1/4 and the bridge's κ/E, as in shift-pinned.md.
