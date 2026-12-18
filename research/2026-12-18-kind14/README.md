# Kinds 14, 5 and 9 of five defects at one point (Dec 18, 2026)

**Answer: kind 14 weighs 7 and kind 5 weighs 4. Kind 9 is not settled: 4 or 3.** With the 552 already weighed (research/2026-12-18-five-defects), five defects at one point count

    552 + 4·k14 + 8·k5 + 16·k9  =  552 + 28 + 32 + 16·k9  =  676 (k9 = 4)  or  660 (k9 = 3).

Guess 1's total 668 is out, since it needs k14 = 9. M(q)^4 predicts 660, so it survives exactly when kind 9 weighs 3. The count method gives 4 for every generic form it can reach, and 3 only on a special hypersurface of forms, but those forms are never fully generic for kind 9 (no cocharacter makes all of kind 9's coordinates weight 1), so 4 is not certified either. Details below.

## The results

| kind | colours (0,1,2,3) | points | even scaling (1,1) | scaling (1,2) | verdict |
|---|---|---|---|---|---|
| k14 | (),(2,1),(1),(1) | 4 | **7** (all coordinates weight 1: a cone, generic form) | 8 | **7**: the (1,2) forms are not generic (see below) |
| k5 | (),(1),(1),(2,1) | 8 | **4** (all coordinates weight 1) | **4** | **4** |
| k9 | (),(1,1),(),(2,1) | 16 | **4** for a generic weight-1 form; **3** on the hypersurface Δ | **3** (its forms lie on Δ) | 4 or 3, not settled |

The (2,1) scaling is useless for kind 9: its attracting cell contains rotated copies of the kind-9 point itself, so the count returns Eu = Eu.

## Kind 14 = 7

- **Even scaling (1,1), by script.** Every chart coordinate of kind 14 has weight 1, so the slice {traces = 0} is a cone and the slicing form ranges over all linear forms: the plain Brasselet–Lê–Seade set-up. The collision types were split into strata (`scripts/sym/`), the four small strata were counted from their explicit equations, and the decomposition rebuilds the brute-force totals exactly at p = 7, 11, 13, 17, 19, 23, 29 (`scripts/sym/check14.py`). With a symbolic form (`scripts/sym/gen.py`) the strata keep their Euler numbers off a proper closed set of forms, so 7 holds on a Zariski-open set of forms.
- **Scaling (1,2), by script.** c3 has weight 0 and is set to zero (normal slice); the forms are the weight-1 forms, a 3-dimensional family (d3 of colour 1, x0 of colours 2 and 3). No punctual points. All 19 collision types have closed forms (`scripts/k14w12check.py`) that reproduce the counts at p = 7, 13, 19, 23, 29 (p = 11 is a bad prime for this form: five types are off there). They give Eu = 1 + Σ (w − 1) χ = **8**.
- **Which to trust.** The (1,1) slice uses fully generic forms; the (1,2) slice uses a small family of special forms. A form that is not generic gives a wrong value without any warning (as already seen for the two-defect germ), so the (1,2) value 8 means its forms are degenerate for kind 14. One concrete sign (sympy): the cubic g that governs the punctual locus and three of kind 14's strata (sym/gen.py) has three distinct roots for a generic form, but a (1,2) form can only touch c2 and d3 of colour 1, which leaves g = (L_d3 − L_c2)·s0²·s1, a double root every time. The same double root occurs for kind 5 and K4a under (1,2), where the value happens to survive. A count of kind 14 on the full (1,1) slice with the (1,2) form was started and stopped: p = 11 and 17 are bad primes for it and the clean primes would take hours.

## Kind 5 = 4

- Even scaling (1,1), by script and by hand: all coordinates weight 1; Eu = 7 − w_p with punctual weight w_p = 3, which rebuilds the correction at p = 7 and 11 (five-defect run, `out/k5.s1.txt` there).
- Scaling (1,2), by script: no punctual points, 1 + corr(1) fits 4 at 5 primes and stays 4 with p = 29 (`out/alt.k5w12.*`).

## Kind 9: 4 or 3

**Set-up.** Colour 1 is a vertical pair, x = b0 + b1 y, y² = a1 y + a0; colour 3 sits in the (2,1) chart. Under (1,1), b1 has weight 0 and is set to zero. By hand: SL(2) is symplectic, fixes colour 3's fat point m² and turns colour 1's tangent, so the whole b1-line lies in kind 9's stratum and b1 = 0 is a normal slice. a0 (minus the product of colour 1's two y-roots) has weight 2, every other coordinate weight 1. So the forms are the weight-1 forms only: a hyperplane W1 in the space of covectors.

**Strata under (1,1), by script** (`scripts/k9tc.py`, `scripts/k9fit.py`, counts by collision type at p = 7..29 with a form whose punctual cubic splits; all types classified, totals match the run):

| stratum | χ (generic form) | χ (form on Δ) |
|---|---|---|
| S1 | −2 | −1 |
| D1 | 0 | 1 |
| S2 | −3 | −2 |
| D2 | 3 | 2 |
| S3γ | 1 | 1 |
| S3δ | 1 | 1 |
| E^ab | 0 | 0 |
| E^ij | 1 | 0 |
| Pγ (punctual) | −1 | −1 |

These obey three identities (by hand, from scalings): χ(S1) + 2χ(E^ij) + χ(E^ab) + χ(D1) = 0, χ(S2) + χ(E^ab) + χ(D2) = 0, χ(S3γ) = −χ(Pγ). Together they give

    Eu(k9) = 3 + χ(E^ij) + χ(E^ab) + (w_p − 2)·χ(Pγ),   w_p = 2.

w_p = 2 because a punctual point (colour 3 curvilinear, colour 1 a pair at the same place) straightens to kind 10 (tangents transverse) or kind 8 (tangents equal), and both weigh 2.

**What decides it is χ(E^ij)**, by script with a symbolic form (`scripts/sym/k9gen.py`). On E^ij (colour 1's two points apart, colour 3 at a third point) the slice is cut out by an equation whose quadratic part at x = 0 is −L_e2 (25u² − v²)/4 (u, v: sum and difference of colour 1's y-roots), so its conic always touches the line x = 0. For a generic weight-1 form χ(E^ij) = 1 (count p² − 2p + 2 at the primes where 34 is a square), so **Eu = 4**. On the hypersurface

    Δ:  (L_e3 − 2 L_d2)² + 5 L_e2 (L_d3 − 3 L_c2) = 0

the conic degenerates to a parabola, χ = 0, and **Eu = 3**. A run with a form on Δ (c2 6, c3 6, d2 5, d3 13, e2 1, e3 5; `scripts/k9tcd.py`, `scripts/k9fitd.py`, p = 7..23) confirms every entry of the right-hand column. E^ab gives χ = 0 for every form (l restricted to it is linear in the slope).

**Scaling (1,2), by script.** b1 and c3 set to zero; forms 2 c2 + 5 d3. All strata polynomial, no punctual points, **Eu = 3**, the same for two forms at good primes (`out/k9alt.w12.*`, `out/alt.k9w12s2.*`). But these forms have L_d2 = L_e2 = L_e3 = 0, so they satisfy Δ identically: the (1,2) value is the Δ value, not an independent count.

**Calibration of the (1,2) scaling** on the settled four-defect kind K4a (weight 3): correction 2p², Eu = 3, right (`out/alt.K4aw12.json`). So (1,2) is right on K4a and kind 5, wrong on kind 14.

## Genericity: not certified

What the runs show:
1. The answer depends on the form. For kind 14 the fully generic form gives 7 and the (1,2) family gives 8. For kind 9 the weight-1 family gives 4 off Δ and 3 on Δ.
2. For kind 9 no slice reaches a fully generic form. a0 always has twice the weight of a1 (colour 1's y-roots), so a homogeneous form is either a weight-1 form (no a0 term) or a multiple of a0 plus higher-order terms.
3. Why that may matter (by hand, not checked): on every stratum where colour 1's two points sit apart vertically, the tangent space contains the a0 direction, so that stratum's degenerate covectors all lie in W1. A dimension count allows them to fill W1, and then every weight-1 form would be degenerate and 4 would be wrong. Against this: kinds 10 and 12 have the same colour-1 pair with a0 of weight 2, and weight-1 forms give their settled values 2 and 4.
4. A slicing function of weight 2 (new counter `scripts/cl5q.c`, which adds a quadratic part to the form) does not help. On kind 10, f = a0 + 3·a1(colour 3) + a quadratic gives the right value 2, but f = a0 alone gives 3 at the primes where −1 is a square, so the covector da0 is itself degenerate there. For kind 9, a0 is the only weight-2 coordinate, so this test would rest on that same covector; not run. On kind 12 the weight-2 counts are not polynomial in p.
5. In the usual picture (the Euler obstruction of a function, Brasselet–Massey–Parameswaran–Seade), a degenerate form shows up on a special locus of forms, which points to 4 being the generic value and Δ the degenerate locus. This is a reading, not a proof.

To settle kind 9: compute the fibre over the fixed point of the conormal space of each kind-9 stratum, or the Euler obstruction of the weight-1 form directly, and check whether a generic weight-1 form avoids it. That needs Gröbner-basis work beyond these scripts.

## What it means for the clash at charge 3

- The duality path gives 119/4 at SP2 charge 3 and the rule count gives 2400. Nothing here touches charge 3 directly; that clash stays open.
- **If kind 9 weighs 3:** five coincident defects give 660, the q^5 coefficient of M(q)^4, so the pattern 4, 18, 64, 215, 660 holds one more step. If M(q)^4 held for all n, its growth exp(c n^(2/3)) is faster than any modular form, so no shift could fit, which points at the rule rather than the shift. Still not a proof.
- **If kind 9 weighs 4:** the count is 676, M(q)^4 fails at five defects, and the growth argument loses its basis. The series of coincident defects is then unidentified past q^4.

## Done by script, by hand, assumed

- **By script:** all point counts and per-type counts (`cl5td.c`, which is `cl5.c` from the five-defect folder with a type dump; `cl5q.c` with a quadratic part); closed forms for kind 14 under (1,2) and their check at p = 29; the kind-9 stratum fits for two forms; the symbolic E^ij and E^ab computations and Δ (sympy); kind 14's decomposition against the brute-force totals; calibrations on K4a (1,2) and kind 10 (weight-2 function).
- **By hand:** the localisation itself; b1 = 0 as a normal slice for kind 9; the three χ identities; straightening of punctual points (curvilinear colours) to kinds 10, 8 and 13; the closed forms for kind 14 under (1,2) (guessed from four primes, then checked); the tangent-space argument in point 3 above.
- **Assumed:** the monad local model; Behrend weight = Euler obstruction; the lower weights (kinds 8, 10, 13 and the four-defect values) used for collision points; genericity of the forms used, which fails for (1,2) on kind 14 and is open for kind 9.

## Files

- `scripts/`: new scripts. They import `cl.py`, `drv.py`, `punct5.py`, `kinds.py`, `tcount.py` and `hom.inc` from `../2026-12-18-five-defects/scripts/` (copy them alongside); `run4.py` is copied here. Build: `gcc -O2 -o cl5td cl5td.c -lm` and the same for `cl5q.c`.
  - `altrun.py name shape primes w1 w2 zero seed tag`: any kind, any cocharacter; per-type counts and punctual signatures to `out/alt.TAG.json`. `altrun2.py` also takes the whole form (`LFULL`, `LVAR`) and a quadratic part (`LQ`, with `CLX=./cl5q`).
  - `altfit.py`, `fitcorr.py`: per-type and total fits at q = 1. `k14w12check.py`: kind 14 under (1,2).
  - `k9tc.py`, `k9tcd.py`, `k9fit.py`, `k9fitd.py`, `k9fit2.py`, `k9alt.py`, `k9punct.py`: kind 9 by stratum.
  - `sym/`: sympy strata for kinds 14 and 9 (`check14.py`, `gen.py`, `k9.py`, `k9gen.py`).
- `out/`: the runs named above. `alt.k14coneW12form.*` is the stopped full-slice count of kind 14 with the (1,2) form (p = 7..17 only, not fitted).
