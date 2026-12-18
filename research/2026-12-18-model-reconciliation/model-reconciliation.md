# Reconciling the rule, the local model and Gieseker stability (Dec 18, 2026)

**Result.**

1. **The local model is the one that is wrong at charge 1.** Its 15/4 comes from one hand step: a point instanton O_p[−1] with an O(1) form is put next to O⁴ as a polystable summand of the same phase, and weighs X₀ × [BO(1)] = 5/32 per point. The identical step for Sp(1) = SU(2) gives 24 × 1/4 = **6** at charge 1 (or **−18** with the Behrend signs the repo's earlier self-dual complex note used), against the known **0**. The SU(2) charge 1 moduli of Gieseker-semistable sheaves is empty (Mukai vector (2,0,1), v² = −4), which is why Tanaka–Thomas get 0. The same object is the whole odd chart at charge 4, so the local model's a = 5/4 and D(4) = 0 are not evidence against anything. Its X₀ = 5/32 and κ = 1/4 do not use the step and stand.
2. **The rule is not cleared either.** It passes every SU(2) and SO(3) check because in rank 2 its stability test (Gómez–Sols: isotropic subsheaves only) is the same as Gieseker stability. In rank 4 the two differ exactly on non-locally-free symplectic sheaves. Every object behind the rule's X₂ = 15/2 and X₃ = 2400 contains a copy of O and is Gieseker-unstable as a sheaf; under Gieseker stability the zero-flux SP2 values at charges 1, 2, 3 are **0, 0, 0**, the same pattern as SU(4) (whose Vafa–Witten series is also 0 at charges 1 to 3). At charge 4 in odd flux the rule keeps a P¹ of defects (u₊ ∥ u₋) whose sheaf is Gieseker-unstable; dropping it gives a = 1 and **D(4) = −6**.
3. **Odd minus even = κ/E is satisfied by no reading.** Rule: X₃ = 2400 against the bridge's 119/4, D(4) = 42 against 3. Gieseker: X₃ = 0 against the bridge's 479/4 (same formula, its own X₁ = X₂ = 0), D(4) = −6 against 3. Local model: fails SU(2). Every way of weighing the O(2) points on the table gives D(4) in {−30, −18, −12, −6, 0, 12, 42}; none gives 3. The relation survives only as the shift note's physics prediction; no sheaf count supports it, and the bridge chain (six-dimensional origin, counterterm, κ, X₀) is now at least as suspect as the counts.
4. **Rule versus Bu versus physics.** The rule is not Bu's invariant: Bu (arXiv 2503.20667) counts orthogonal and symplectic Higgs *complexes*, which is the local model's kind of object, and calls the result an orthosymplectic analogue of Tanaka–Thomas, with no claim to equal the physical Sp(n) Vafa–Witten partition function in the parts I could read (the fetch cut off before §6.5). No theorem identifies any of the three readings with the physical SP2 numbers, and the differences are changes of objects (point instantons; non-locally-free sheaves admitted or not), not a known factor. I found no wall-crossing formula that turns one into another for SP2 on K3.

## 1. Where the 15/4 comes from (script and hand)

In `doubled-rank2-weight.md` the 15/4 is not a script output: `local_weights.py` prints 24 × X₀ after a hand sentence ("the Sp(4) moment map u ⊗ u kills every defect direction, so the fibre is the charge 0 fibre times BO(1)"). The step has three parts:

- (a) O_p[−1] with an O(1) form is an object of the same phase as O⁴, so O⁴ ⊕ O_p[−1] is polystable;
- (b) the moment map on the cross term u ∈ V (V = C⁴ symplectic) is u ⊗ u, so Crit forces u = 0;
- (c) [BO(1)] = 1/2 + 1/2 = 1 and ν = 1.

Parts (b) and (c) are fine as computations. Part (a) is the choice of objects, and it is testable: the same three parts for Sp(1), with V = C² and X₀(Sp(1)) = S₁ − ½A₁ → 1/4 (the correct SU(2) charge 0 value), give 6 at charge 1 (`scripts/reconcile.py`, part C). With the Behrend signs (−1)^{rank φ} on the Higgs strata, `defect-strata-self-dual-model.md` already found −18 for the same chart. The known value is 0 either way, and it is 0 because there are no semistable sheaves of class (2,0,1) at all (part B of the script). So in the framework that Tanaka–Thomas's theorem uses, O² ⊕ O_p[−1] is not an object. The local model re-admits exactly the objects that the earlier note showed break SU(2).

The only fix inside the model is an orientation twist by the sign of O(1): the two O(1) torsors then cancel and every point-instanton chart weighs 0. That rescues charge 1 for SU(2) and SP2, but the odd charge-4 chart S₀ ⊗ W ⊕ O_p[−1] is a point-instanton chart too, so a = 0 and D(4) = −30 (or −18 with the det(O(2)) twist on the even side). Not 3.

**Does the step touch charges 0 and 2?**

- Charge 0 (X₀ = 5/32): no point instantons, untouched. Its Sp(1) analogue 1/4 is right.
- κ = 1/4 (rigid S₀ ⊗ W at odd charge 3): a sheaf chart with no defects, untouched. Both models agree.
- Charge 2 (X₂ = 15/2): the local model never computed it. Its 15/2 is the rule's number. Run consistently, the model would add O⁴ ⊕ two point instantons (distinct points with O(1) × O(1); one point with O(2)), so its X₂ is unknown. For Sp(1) the same additions would have to vanish for 30 to survive; the doubled-rank2 note's SU(2) charge 2 check used only the 2[I_p] chart and did not test them.

## 2. Rule against Gieseker (hand, with script checks)

**Rank 2.** For a rank-2 symplectic (det-trivial) torsion-free sheaf the isotropic subsheaves are the rank-1 ones, and a saturated L is its own perp, so the Gómez–Sols inequality P(L) + P(L^⊥) ≤ P(F) is 2P(L) ≤ P(F): Gieseker. So every SU(2) and SO(3) calibration the rule has passed is also a Gieseker calibration, and none of them can tell the two apart.

**Rank 4, zero flux, charge k ≤ 3.** Every rule object is F = ker(O⁴ → Q) with len Q = k. The constant sections k⁴ → H⁰(Q) have a kernel of dimension at least 4 − k ≥ 1, so O ⊗ v ⊂ F, and O has reduced χ 2 against (8 − k)/4 for F. So F is Gieseker-unstable. Independently, the script lists the Gieseker-semistable sheaves of class (4, 0, 4 − k): none at k = 1, 2, 3 (Picard rank 1). The Vafa–Witten SU(4) series, computed in the same script, is 1/16, 0, 0, 0, 63/2 at charges 0 to 4, which matches. The Gómez–Sols test passes these F because O ⊗ v is isotropic and the test adds its perp, which absorbs the defect. So **all of the rule's 15/2 and 2400 is made of sheaves that Gieseker stability rejects.**

**Rank 4, odd flux, charge 4.** The rule's defect family is F_u = ker(S₀ ⊗ W → O_p), u = (u₊, u₋) mod scale, torus and swap. If u₊ ∥ u₋, u has rank 1 with a non-isotropic kernel w, so S₀ ⊗ w ⊂ F_u with reduced χ χ(S₀)/2 > (2χ(S₀) − 1)/4: Gieseker-unstable, though Gómez–Sols keeps it (S₀ ⊗ w is not isotropic, so it is never tested). Off the diagonal F_u is Gieseker-stable with finite stabiliser: (P¹ × P¹ minus the diagonal)/swap, count (q² + q)/2 → **a = 1**. The even chart X ⊗ W and its self-extensions are Gieseker-semistable either way, b = 5/4. So D(4) = 24(1 − 5/4) = **−6**.

**SO(3) precedent.** `odd-flux-rule.md` already found that the same isotropic-only test, applied to the rank-3 vector picture of SO(3), admits all of Quot and puts 72 at a charge (7/4) where the known answer has nothing, while the rank-2 (Gieseker) picture is right. That is the same mechanism in the one place where the answer is known.

## 3. Calibration

Run:

| check | known | result |
|---|---|---|
| SU(2) zero flux, charges 0–4, VW formula (script, part A) | 1/4, 0, 30, 3200, 176,337 | reproduced |
| SU(2) charge 1, Gieseker moduli (script, part B) | 0 | empty, 0 |
| SU(2) charges 2 and 4 under the rule (reran `research/2026-12-17-su2-calibration/scripts/su2_calibration.py`, 42 checks) | 30, 176,337 | 30, 176,337 |
| SU(2) charge 1 under the local model's step (part C) | 0 | **6** (ν = 1), −18 (Behrend signs, earlier note): fails |
| SU(4) charges 1–3, Gieseker moduli against VW formula | 0, 0, 0 | empty, matches |
| SO(3) nonzero flux (reran `research/2026-12-17-odd-flux-rule/scripts/so3_calibration.py`) | e(Hilb^{2n}) | rank-2 (= Gieseker = rule in rank 2) right; isotropic-only vector picture wrong |

Not run:

- SU(2) charge 3 = 3200 under the rule: the script (`research/2026-12-18-charge3/scripts/su2.py`) needs numba, which is not installed here. It is quoted from `charge3-recount.md`; by hand it is e(M(2,0,−1)) = e(Hilb³ K3) = 3200, a moduli space with no strictly semistable points, so rule and Gieseker agree.
- The Gieseker reading at charge 4 beyond the defect family: the 276 strata on each side were taken from the rule's list and assumed unchanged. They come from `charge4-flux-count.md`, which works partly in the vector picture; if Gieseker drops some of them on one side only, D(4) moves.
- The local model at SU(2) charge 2 with point-instanton strata (see section 1).
- A calibration of SP2 specifically: there is no known SP2 number on K3 to test against, which is the point of the project.

## 4. What this means

- The conflict is not "rule versus local model". The local model is out (it fails SU(2) at charge 1). What is left is a choice the SU(2) and SO(3) checks cannot see: Gómez–Sols stability (the rule) or Gieseker stability of the underlying sheaf. They give 2400 or 0 at charge 3, and 42 or −6 for D(4).
- Neither satisfies the bridge at s = 9/2. For Gieseker's X₁ = X₂ = X₃ = 0 the bridge would need κ = 545/4096 with X₀ = 5/32, and κ, X₀ are the two numbers every model agrees on. The κ-free ratio D(4)/D(3) is 12 for duality, 168 for the rule, −24 for Gieseker.
- So the bridge chain now fails against every sheaf reading that passes SU(2). The shift note lists its unproven inputs (six-dimensional origin on K3, c_R = 12 per rank, unitarity, a flux-independent counterterm); one of them, or the identification of B2 and C2 into one series, is the next place to look. A second possibility is that the physical SP2 number is none of the three sheaf counts, for example that the Sp(2) instanton moduli need a compactification that neither stability gives. I have no computation that decides between these.

## 5. Done how

- **By script** (`scripts/reconcile.py`, standard library; output `out/reconcile.txt`): the SU(2) and SU(4) VW series; the Gieseker JH types for rank 2 and 4 at charges 0–4; X₀(Sp(1)) = 1/4 and X₀(Sp(2)) = 5/32 and the charge 1 values 6 and 15/4 under the point-instanton step, 0 under the O(1) twist; the count (q² + q)/2 → 1; the D(4) table; the bridge evaluations. Reran the repo's SU(2) calibration (42 checks pass) and SO(3) calibration.
- **By hand:** that the 15/4 rests on step (a); the rank-2 equality of Gómez–Sols and Gieseker; the O ⊗ v argument at zero flux; the rank and kernel of u at odd charge 4 and the stability of F_u off the diagonal; the reading of Bu's paper (abstract and introduction only).
- **Assumed, not proven:**
  1. Picard rank 1 (so slope-zero factors have c1 = 0) in the Gieseker moduli lists, and the existence criterion for stable sheaves (w² ≥ −2, w primitive when w² = −2).
  2. The Vafa–Witten SU(4) formula on K3 (proved by Tanaka–Thomas in rank 2 only); it is used as a cross-check, not as an input.
  3. The Gieseker odd defect stratum has ν = +1 and [Bμ₂] = 1, like the rule's weight-1 strata.
  4. The 276 shared strata at charge 4 are the same under Gieseker; the even X ⊗ W weight b = 5/4.
  5. The bridge formula for X₃ and κ = 1/4, X₀ = 5/32 as in the shift note.
  6. Bu's §6.5 (not read) does not contain a K3 comparison that changes point 4 of the result.
