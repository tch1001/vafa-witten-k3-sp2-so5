# Kind 9 of five defects at one point (Dec 18, 2026)

**Answer: kind 9 weighs 4.** Five defects at one point then count

    552 + 4·k14 + 8·k5 + 16·k9 = 552 + 28 + 32 + 64 = 676,

not 660, so **M(q)^4 fails at q^5** (it predicts 660). The coincident-defect counts are 4, 18, 64, 215, 676.

The weight is settled by conormal (polar) data rather than by another slice: the forms that gave 3 are exactly the forms tangent to one stratum, and the forms that gave 4 are tangent to none.

## The result in one picture

For a weight-1 form l and a kind-9 stratum S (parametrised, l|_S = N/D), l lies in the conormal space of S at a point z exactly when grad_z(l|_S) = 0. Because l has weight 1 and S is stable under the scaling, a critical point gives a whole scaling orbit of them running into the fixed point, so l is then a limit of tangent hyperplanes at the fixed point: a degenerate form for the Brasselet–Lê–Seade (BLS) count. `scripts/crit9.py` computes, for each stratum, the ideal of forms with such a point (Singular: critical equations, saturated by the chart determinant, the denominator, r, x and the weight-1 coordinates, then eliminated).

| stratum (type) | polar locus of weight-1 forms |
|---|---|
| E^ij (r01 r11 r11) | Le2 = 0, 2Ld2 = Le3, 3Lc2 = Ld3 (codim 3) |
| E^ab (r11 r12) | Le2 = 0, 2Ld2 = Le3 (codim 2) |
| S1 (r10 r11 + two) | codim 4 (Ld2 + 2Le3 = 0 and three more) |
| S1, colour-3 double (r02 r10 r11), slope / vertical | Ld2 + 2Le3 = 0 and a cubic / a quadric |
| D1 (r21 + two) | codim 3 |
| D1, colour-3 double (r02 r21), slope / vertical | a quartic / a quadric |
| S2 (r01 r10 r12), slope / vertical | Ld2 + 2Le3 = 0 and a cubic / a quadric |
| D2 (r01 r22), slope s | a quartic |
| **D2, vertical: colour-3 double tangent to colour 1's double** | **(Le3 − 2Ld2)² + 5Le2(Ld3 − 3Lc2) = 0, which is Δ** |
| S3 (r10 r13): curvilinear / vertical / fat m² | Ld2 + 2Le3 = 0 and the discriminant of the punctual cubic / Le2 = 0 / Ld2 + 2Le3 = 0 |
| P (r23, punctual): slope / vertical | discriminant of the punctual cubic g / Le2 = 0 |

(E^ab with a vertical colour-3 double point is not in the chart U_(2,1): the three boxes would lie on one vertical line.) Full ideals: `out/crit_symbolic_*.txt`.

Every one of the 17 loci is a proper subvariety. Evaluated at the forms used so far (`scripts/polar_eval.py`, `out/polar_eval.txt`):

| form (Lc2, Lc3, Ld2, Ld3, Le2, Le3) | count gave | degenerate on |
|---|---|---|
| G = (1, 6, 3, 8, 1, 3), the generic run | **4** | **no stratum** |
| (6, 6, 5, 13, 1, 5), the run on Δ | 3 | D2 vertical (and the edge of D2 at s = ∞) only |
| 2c2 + 5d3, the (1,2) slice | 3 | 14 of the 17 strata, D2 vertical among them |

So the value 3 comes only from forms tangent to the vertical part of D2, and the one form that is tangent to nothing gives 4. A direct check (numeric Gröbner basis, `crit9.py 1,6,3,8,1,3` and `crit9.py 6,6,5,13,1,5`) confirms: G has no critical point on any stratum; the Δ form has exactly one critical orbit, on D2 vertical along x + y = 0.

By hand, D2 vertical: colour 1 a vertical double point at (x, y), colour 3 a vertical double point there and a single box at (−4x, −4y); l restricts to −(A x² + B x y + 5Le2 y²)/x with A = 3Lc2 − Ld3, B = 4Ld2 − 2Le3. Its gradient vanishes when y = −Bx/(10Le2) and B² = 20 A Le2, which is Δ. This is the boundary v = 0 of E^ij in the old note (colour 1's two points merge, and colour 3's two boxes on them merge vertically): there the conic "degenerates to a parabola". The boundary is a separate stratum of weight 2, not the weight-4 E^ij, which is why the conormal sees it although the count merged nothing.

## Why a generic weight-1 form is safe (the worry in the old note)

The old note feared that every weight-1 form could be degenerate, because a0 has weight 2 and no slice reaches a fully generic form. A dimension count rules this out (by hand):

- Let w be the weight function on the cell X ≅ C^7 (six weight-1 coordinates, a0 of weight 2) and W1 ⊂ T*_0 the weight-1 covectors. A weight-1 form l is degenerate exactly when (z, l) lies in the characteristic cycle CC(w) at some z ≠ 0 (rescale a sequence running into 0 out to the weighted unit sphere; the a0 part of the covector only shrinks). For such forms the BLS count can jump; off them it is constant on a connected set.
- For a component N*V of CC(w) not inside {ξ_a0 = 0}, its part over W1 has dimension ≤ 6, and the map to P(W1) = P^5 is constant along the scaling orbit and along rescaling of ξ, so its image has dimension ≤ 4.
- For a component inside {ξ_a0 = 0}, V is invariant under a0-translation, which gives a third direction along which the map is constant, so again the image has dimension ≤ 4, unless V is the a0-axis itself.
- Along the a0-axis colour 3 is the fat point m² at the origin and colour 1's two points sit apart from it, so w ≡ 1 there and N*(a0-axis) is not in CC(w).

So the degenerate weight-1 forms form a hypersurface at most, a generic weight-1 form is BLS-generic, and the explicit loci above confirm it stratum by stratum.

## Kind 9 = 4

- The scaling identities of the old note give Eu(k9) = 3 + χ(E^ij) + χ(E^ab) + (w_p − 2)χ(Pγ) with w_p = 2.
- χ(E^ab) = 0 for every form, and χ(E^ij) = 1 off Δ (symbolic, `scripts/k9gen.py` from the kind-14 folder).
- So Eu = 4 on the complement of the polar loci, and the full count at G (every stratum fitted at p = 7..29, `../2026-12-18-kind14/out/k9.types.json`) gives 4 directly.
- The (1,2) slice value 3 and the Δ value 3 are degenerate values.

## Calibration

- **Kind 14 (known: 7, and the (1,2) slice wrongly gives 8).** Kind 14's punctual stratum uses the same chart, so the P rows above apply to it. The generic (1,1) form G has three distinct roots of the punctual cubic and Le2 ≠ 0, so it is off both P loci. Every (1,2) form a·c2 + b·d3 has Le2 = 0, so l vanishes on the vertical punctual curve: degenerate. The polar criterion flags exactly the slice that gave the wrong value. Only the punctual strata of kind 14 were checked, not all 20 of its types.
- **Kind 9's own two runs.** The criterion predicts that the Δ form is degenerate and G is not; the counts differ exactly there (3 against 4), and they agree on every stratum the polar loci do not touch (E^ab, S3γ, S3δ, Pγ).
- **Kinds 10 and 12.** Same colour-1 pair with a0 of weight 2; weight-1 forms gave their settled values 2 and 4, as the dimension count says they must. The form da0 alone (which gave a wrong 3 for kind 10) has weight 2, so the dimension count does not cover it; scaling limits of conormals pick out the top-weight covector da0, so it is expected to be degenerate.
- A degenerate form can still give the right value (the (1,2) slice is degenerate for kind 5 and K4a and gave their right values). The criterion says where a value may jump, not that it must.

## What this means

- Coincident defects: 4, 18, 64, 215, 676. M(q)^4 = prod (1 − q^m)^(−4m) gives 4, 18, 64, 215, 660, so it fails at five defects, and the growth argument built on it (exp(c n^(2/3)), faster than any modular form) loses its basis. The series is unidentified past q^4.
- The clash at SP2 charge 3 (119/4 from the duality path against 2400 from the rule) is untouched.

## Done by script, by hand, assumed

- **By script:** the restriction of l to all 18 strata (`scripts/strata9.py`, sympy); the polar ideals (`scripts/crit9.py symbolic`, Singular 4.3.2, `sat` from elim.lib, `eliminate`); the numeric critical-point checks at G and the Δ form; the evaluation of every locus at the forms used (`scripts/polar_eval.py`).
- **By hand:** the stratum parametrisations (which colour-3 boxes sit on which colour-1 points, the centre of mass); the D2-vertical computation and its match with Δ; the dimension count showing degenerate weight-1 forms are a proper subset; w ≡ 1 along the a0-axis; the scaling identities and w_p = 2 (from the kind-14 note).
- **Assumed:** the monad local model; Behrend weight = Euler obstruction; the lower weights used at collision points; that the localisation formula Eu = χ(cell ∩ {l = 1}; w) holds for forms off the polar loci of the cell's weighted stratification (the old method's foundation, calibrated on kinds 5, 10, 12, 14 and K4a); the standard fact that χ of the Milnor fibre with coefficients in w is constant off the characteristic cycle. The stratum list of the table is the collision types with their tangency cases; the dimension count does not need it to be complete, but the statement "G is degenerate on no stratum" covers only these 17.

## Files

- `scripts/base.py` (chart, from the kind-14 folder), `scripts/strata9.py` (all strata, l restricted), `scripts/crit9.py` (polar loci; `python3 crit9.py symbolic [strata]` or `python3 crit9.py Lc2,Lc3,Ld2,Ld3,Le2,Le3`), `scripts/polar_eval.py`, `scripts/k9gen.py` (copy). Needs sympy and Singular.
- `out/crit_symbolic_small.txt`, `out/crit_symbolic_D1.txt`, `out/crit_symbolic_S1.txt`: the polar ideals. `out/polar_eval.txt`: the evaluation table.
