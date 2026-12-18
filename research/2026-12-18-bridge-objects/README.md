# Bu's objects and the bridge's object assumption (Dec 18, 2026)

## Result

1. **Bu's objects do not give 3.** With Higgs complexes that carry a self-dual structure
   (Bu, arXiv 2503.20667) in place of sheaves, odd minus even at charge 4 in nonzero flux is
   D(4) = 30(w − 1), where w is what one self-dual point object weighs per point of K3:
   0 at w = 1 (the finite-field count of the chart), −30 at w = 0 (the O(1)-twisted chart),
   30 at w = 2. With the det O(2) orientation twists at w = 1 it is −12, 0 or 12.
   Duality's 3 needs w = 11/10, which no chart gives.
2. **The same framework cannot be calibrated.** One weight w would have to give SU(2) charge 1
   = 6w = 0 (so w = 0) and SO(3) odd flux charge 5/2 = 276 + 24w = 324 (so w = 2). No w does both.
3. **The bridge assumption that has to give is the shared family** (row 8 of the audit), in a
   precise form: the point-defect sector that every count so far feeds into the bridge is not
   what the physical partition function counts. Sheaf counts (rule, Gieseker, slope) pass
   SU(2) and SO(3) but grow like the rank-4 punctual Quot factor ∏(1 − q^m)^−96, which forces
   shift s ≥ 8, i.e. c_L ≥ 156 against 72 from the six-dimensional origin. Bu-type objects have
   the right growth (one point object per point needs only s ≥ 2) but fail the SU(2)/SO(3)
   calibration. The only other way out is to drop the upper bound s ≤ 9/2 (pole order /
   six-dimensional origin) all the way to s ≥ 8; no smaller change (weight, per-sector
   counterterm, minus sign, other kernels) fixes growth.
4. **Effect on 119/4.** If the shared family goes, the relation behind 119/4,
   X3 = 1024κ − 872 X0 + 222 X1 − 12 X2, can stand as physics, but its inputs (X2 = 15/2 is
   the rule's charge 2 number, κ = 1/4) are no longer computed by anything trusted, so 119/4
   is not a reliable number. If instead the upper bound goes, the shift is free and X3 becomes
   an input: no prediction at all, and 2400 is back in play only as input.

Nothing here decides 119/4 against 2400.

## Part 1: what enters and leaves with Bu's objects (by hand)

Duality is derived duality D = RHom(−, O) on complexes, not the dual of a sheaf.

- **Leave: every defect sheaf.** A torsion-free sheaf F that is not locally free has
  Ext^1(F, O) ≠ 0, so D(F) has cohomology in degree 1 and is not isomorphic to F. No
  self-dual structure exists, so the rule's defect strata (ker(S0 → C_p), its Quot cousins,
  the coincident-defect strata 4, 18, 64, 215, 676) are not objects at all.
- **Enter: point objects O_p[−1].** D(O_p[−1]) = O_p[−1] (Ext^2(O_p, O) = C), with an
  orthogonal O(1) form. Charts of the form V ⊥ O_p[−1] appear where the rule had defects.
- **The rule's P¹ of defect sheaves collapses.** For Sp(1), ker(S0 → k_p) over a point
  sweeps a P¹. In the derived self-dual chart only the σ-fixed part of the ordinary chart
  [C²_u × C²_v / C*] survives (u, σu), with a finite isometry group, which is an A1 chart
  C²/μ2. The ordinary chart weighs 2 = e(P¹); the self-dual one weighs w. Finite-field
  count of the chart (script, Part A): q² summed over both torsors, so w = 1; O(1)-twisted 0.
- **Orthogonal sums.** The 276 orthogonal-sum strata are self-dual in both pictures and
  cancel in odd minus even as before (assumed, as in earlier notes).
- **Slope's new hull** (S0 extended by ker(S0 → C_p), +24) has JH factors S0, S0, O_p[−1]
  and lies inside the S0 ⊗ W ⊥ O_p[−1] chart; it is not counted again.
- **Charge 4.** Odd chart S0 ⊗ W ⊥ O_p[−1] weighs a = (5/4)w per point (scaling of the
  doubled rank-2 chart), even chart X ⊗ W weighs b = 5/4 (that note's value), so
  D(4) = 24(a − b) = 30(w − 1).

Two findings by hand that bear on the earlier notes:

- **Gieseker is never self-dual on K3.** χ(E^∨) = χ(E) on K3 (Serre duality, trivial K),
  so the χ/r tie-breaker is duality-even, and the Gieseker comparison of a subsheaf with the
  dual quotient is not symmetric. That is why Gieseker's odd and even counts are so lopsided
  (−282). Rule, Gieseker and slope disagree in rank 4, so at most one of them can be the
  stability-independent invariant that Bu's framework claims for local K3.
- **The B = 0 point is not a genuine stability condition.** For spherical O, Z(O) is real
  negative at B = 0, and O and O_p[1] both sit at phase 1, so RHom(−, O) cannot map phase
  slices uniformly there. "Bu's objects = the B = 0 local model" therefore needs Bu's
  stability independence (Cor 5.3.4) or a limit argument; not checked.
- **The doubled rank-2 note's SO(3) calibration** ("2 per point, pass") used torus
  stabilisers, i.e. the ordinary chart, while its SP2 chart used Bu's isometry groups. With
  Bu's groups throughout, the SO(3) check needs w = 2 and SU(2) needs w = 0 (point 2 above).

### Which earlier defect weighings carry over

- **To Bu's objects: none.** defect-weight.md (4 per point), four-defect-kinds.md,
  kind9-weight.md (5 defects 676) and the coincident counts 4, 18, 64, 215, 676 weigh defect
  sheaves, which are not self-dual objects. coincident-defects.md (stringy 2, 29/5, 58/5) is
  closer in spirit (crepant side) but still counts ideal instantons, not O_p[−1].
- **To slope and Gieseker: all of them, unchanged, on slope-stable hulls** (the slope and
  Gieseker notes say so: same local Quot model). They differ only on the trivial hull and on
  X ⊗ W.

## Part 2: which bridge assumption gives (script + hand)

Script `scripts/bridge_objects.py` (Part D) recomputes the bridge with the plain kernel at
weight −12 and the audit's own column solver, for every count we have.

| shift s | free numbers fixed by | rule | Gieseker | slope | Bu w = 1 / w = 0 |
|---|---|---|---|---|---|
| 9/2 | charges 0–3 | ch4 wants 3, has 42 | −282 | 18 | 0 / −30 |
| 5 | 0–3 | wants 16, has 42 | −282 | 18 | 0 / −30 |
| 11/2 | 0–4 | ch5 wants 3173/2, has 1305 | wants −4603/2, has 52455 | no test | no test |
| 6 | 0–4 | wants 3147, has 1305 | wants −17589, has 52455 | no test | no test |
| 13/2 | 0–5 | ch6 wants 232518, has 55776 | wants −556602, has −5098400 | no test | no test |
| 7 | 0–5 | wants 159608, has 55776 | wants 2838344, has −5098400 | no test | no test |
| 15/2, 8 | 0–6 | no test | no test | no test | no test |

The rule column reproduces the audit. Gieseker fails at every testable shift; a free-weight
Fricke scan on the Gieseker series (`scripts/gieseker_free_weight.py`, reusing the audit's
`fricke_free_weight.py`) finds no exact fit (best miss 10%).

Assumptions tested, one at a time:

| assumption dropped | can any of the three counts fit? | why |
|---|---|---|
| weight −12 | no | changes the power of τ only; the growth bound comes from ∏(1 − q^m)^−96, a power law shift does not touch it; audit scan over weights already empty |
| pole order (upper bound s ≤ 9/2) | only if s ≥ 8 (c_L ≥ 156) | then rule/slope/Gieseker are not yet excluded (no test at 15/2, 8), but the six-dimensional c = 72 must go too |
| shared family | yes, in the sense that the target becomes a different count | point defects of sheaves give 96 kinds; a physical count with 72 or fewer per point is allowed |
| same counterterm in every flux sector | no | per-sector constants rescale, cannot change growth; poles inside the upper half plane would give geometric growth, not this |
| six-dimensional origin behind c = 72 | same as pole order | c = 72 is what fixes s = 9/2 from above |

So the one assumption that must give is the shared family: the counts fed to the bridge
must not include the sheaf point-defect sector as it stands. If one keeps the shared family,
both the pole order and the six-dimensional origin must go together (s ≥ 8).

Growth (script, Part E), for the SP2 kernel: point objects with N kinds per point bound the shift from below;
N = 96 (rank-4 punctual Quot, shared by rule, Gieseker, slope) gives s ≥ 8;
N = 24 (one self-dual point object per point) gives s ≥ 2. Controls: SU(2) gives s ≥ 2 (true 2),
SU(4) gives s ≥ 4 (true 4).

Reading the duality target: κ/E = (1/4) q^−3/2 ∏(1 − q^n)^−12 (1 − q^2n)^−12; D(4) = 3 is
(1/4)·12 = (1/4)(e(K3)/2), i.e. a − b = 1/8 per point.

## Bu §6.5

Not read. Tried once by another route: arXiv e-print (export.arxiv.org), alphaxiv.org and
web.archive.org were all refused by this environment's proxy. Stopped there as asked.

## Calibrations

Ran (all pass, outputs in `out/calibrations/`):
- `research/2026-12-17-su2-calibration/scripts/su2_calibration.py`: rule gives SU(2) 30 at
  charge 2 and 176,337 at charge 4 (Tanaka–Thomas 1702.08488 Thm 1.7); 42 checks, 0 failed.
- `research/2026-12-17-odd-flux-rule/scripts/so3_calibration.py`: rank-two picture
  276 + 48 = 324 right, vector picture wrong.
- `research/2026-12-18-bridge-audit/scripts/su2_regression.py`: SU(2) → SO(3) bridge,
  2^−12 τ^−12 Σ fluxes at −1/τ, relative error 6.8e−15; series 1/4, 0, 30, 3200, 176337;
  kernels square to the identity.
- This note's own Part A–E checks: `out/bridge_objects.txt`, failures 0.

Could not run: SU(2) charge 3 (needs numba, not installed); SU(2) charge 4 in the derived
self-dual framework (no chart list for it beyond charge 1); any SP2-specific calibration (none
known).

## What was done how

- **By script:** Part A finite-field groupoid counts of the chart; Part B/C tables in w;
  Part D bridge predictions for every count and shift; Part E growth bounds and κ/E;
  Gieseker free-weight scan; the three calibration reruns.
- **By hand:** which objects are self-dual (Ext^1(F, O) ≠ 0 for defect sheaves,
  D(O_p[−1]) = O_p[−1]); collapse of the P¹ to the A1 chart; the slope hull inside the chart;
  χ(E^∨) = χ(E) and the Gieseker asymmetry; the B = 0 phase problem; the w-argument; the
  assumption table and its growth reasoning.
- **Read off notes / papers, not rechecked:** a = (5/4)w scaling and b = 5/4
  (doubled-rank2-weight.md); X0(Sp1) = 1/4; the counts 42, −282, 18, 1305, 52455, 55776,
  −5098400 (charge notes, gieseker-charge4.md, slope-stability.md); SO(3) 324 and SU(2) 0 at
  charge 1; Tanaka–Thomas values; Bu's stability-independence statement (Cor 5.3.4) as
  summarised in model-reconciliation.md, not read in the paper here.

## Assumptions not proven

1. Bu's invariants on local K3 are stability-independent (Cor 5.3.4), and they agree with the
   B = 0 local model despite B = 0 not being a genuine stability condition.
2. One weight w per self-dual point object, the same in Sp(1), SO(3) and SP2 charts.
3. a = (5/4)w and b = 5/4 (the doubled rank-2 chart values and their scaling).
4. The 276 orthogonal-sum strata cancel in odd minus even.
5. X0(Sp1) = 1/4 and Behrend signs +1 on the charts used.
6. No negative strata for the growth bound (holds in every enumerated row up to charge 7).
7. κ = 1/4 and the bridge's weight −12, shift pinning s = 9/2 (shift-pinned.md) when used as
   the target.
8. The counts themselves (Lefschetz model, rule local weights, Gieseker and slope strata).
