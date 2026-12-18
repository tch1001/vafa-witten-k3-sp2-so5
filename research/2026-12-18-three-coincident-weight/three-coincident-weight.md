# Three defects at one point under the rule's Behrend weight

Date: 2026-12-18. Follows `research/2026-12-18-defect-weight/` (one defect weighs 4 per point, two coincident defects 18).

## Answer

1. **Three defects at one point on a stable SP2 bundle count 52 + 4ν_E**, where ν_E is the Behrend weight of one new singularity (kind E below) that this note could not compute. The guessed local factor ∏(1-q^m)^-4 (1-q^2m)^-4 predicts 56, so **the guess holds exactly when ν_E = 1**, the weight of a smooth point. Weight 1 everywhere gives 40.
2. **The two-defect 18 is confirmed** by a second, independent method (contracting slice plus a Buchsbaum–Eisenbud test, below).
3. **Corrected totals.** The only row of the charge 4 to 7 tables that uses two or more defects at one point *on a stable bundle* is the charge 7 row "stable bundle of charge 5 + two defects at one point". It goes up by 96 per bundle. Charge 7: odd 1,603,821,028.5, even 1,603,038,720, odd minus even **782,308.5** (was 784,612.5). Charges 4, 5, 6 do not change. **No shift fits**: shift 8 wants 5,792,614.5, shift 15/2 wants 12,598,170.75; charges 6 (shifts 13/2, 7) are unchanged and still fail.
4. **Growth bound.** If the Behrend weights are never below the weight 1 counts, the rule grows at least as fast as before, so shifts below 8 stay excluded. If the guessed factor is right, the defects count 96 + 96/2 = 144 kinds on K3 and the bound moves to shift 12. Either way 119/4 (shift 9/2) cannot hold together with the rule; 119/4 against 2400 is not decided by this note.

## 1. The method

The local model is the framed symplectic monad of the defect-weight note: B1, B2 ∈ End(K), i: W → K with W = C^4 (colours 0–1 and 2–3 paired by the form), Ω symmetric; equations ΩB_a − B_a^TΩ = 0 and [B1,B2] + i G^-1 i^T Ω = 0, modulo GL(K); dimension 2k(n+1) = 6k. The rule's local count at k defects is the Behrend-weighted Euler number of the punctual space, which torus localisation turns into the sum of the Behrend weight over the torus-fixed points (the weight is constant on torus orbits).

- **Fixed points** (`fixed_points.py`): 2n-tuples of partitions (one per colour) of total size k. For each, the ranks of the four-term complex T0..T3 at that point, with the check T1 − T2 + T3 = dimension. A point with T1 = dimension is smooth, weight 1.
- **Calibration**: SP(1) = SU(2) gives 2, 5, 10 fixed points at k = 1, 2, 3, all smooth (the known 2, 5, 10). SL(2), SL(3), SL(4) with the ordinary ADHM complex: every fixed point smooth up to k = 4 (2, 5, 10, 20; 3, 9, 22, 51; 4, 14, 40, 105). So the method reproduces SU(N) and the weight 1 Quot numbers 4, 14, 40, 105.
- **Singular points** (`slicegen.py`, `germs.m2`): for each singular kind, a cocharacter of the torus that makes every coordinate of a gauge slice positive. The slice is then a positively graded affine scheme, isomorphic to the germ. Macaulay2 gives its minimal presentation (embedding dimension, codimension, Betti numbers).
- **Gr(2,5) test**: a codimension 3 Gorenstein germ with 5 generators is cut out by the Pfaffians of a 5×5 skew matrix (Buchsbaum–Eisenbud). If the 10 entries of that matrix have independent linear parts, the germ is the cone over Gr(2,5) times a smooth factor, whose weight is 2 (Euler obstruction of the Gr(2,5) cone, `euler_obstruction.py` of the defect-weight note).

## 2. Two defects at one point: 18 again

14 fixed points: 8 one-colour (smooth), 2 with a non-isotropic pair of colours (smooth), 4 with an isotropic pair (T = (0,15,6,3)). The isotropic slice: dimension 12 in 15 variables, codim 3, Betti 1, 5, 5, 1, and the linear parts of the skew matrix span 10. So it is the Gr(2,5) cone times C^5, weight 2, and the count is 10 + 4 × 2 = **18**, as in the defect-weight note (which used tangent and normal cones instead).

## 3. Three defects at one point

40 fixed points (`fixed_points.py`, k = 3):

| kind | colours | count | (T0,T1,T2,T3) | germ | weight |
|---|---|---|---|---|---|
| A, B | one colour | 12 | (0,18,3,3) | smooth (slice of A is C^18) | 1 |
| C | two colours, pair not isotropic | 8 | (0,18,4,4) | smooth | 1 |
| D | two colours, isotropic pair | 16 | (0,21,7,4) | Gr(2,5) cone × C^11 (codim 3 in 21 variables, linear parts span 10) | 2 |
| E | three colours | 4 | (0,22,10,6) | new: codim 4 in 22 variables, Betti 1, 7, 12, 7, 1, seven generators of order 2 | ν_E, not computed |

Count: 12 + 8 + 16 × 2 + 4 ν_E = **52 + 4 ν_E** (all weights 1 gives 40, the Quot number).

What is known about E. By hand: the two framing entries of the third colour that pair with colours 0 and 1 enter only through i G^-1 i^T, which a change of basis brings to J ⊕ 0; the rest splits off. The germ is then X0 × C^3 with X0 = {B1, B2 ∈ gl3, Ω ∈ Sym3 : [B1,B2] + A0 Ω = 0, ΩB_a symmetric}, A0 = J ⊕ 0 (`e0.m2`: same Betti numbers 1, 7, 12, 7, 1). Taking out the traces leaves X1 (`e1.m2`): dimension 13 in 17 variables (16 of weight 1, one of weight 2), prime, cut out by 3 quadrics and 4 cubics. Its ordinary tangent cone has degree 9 and Betti numbers 1, 7, 12, 8, 2 and is not prime, so X1 is not a cone over its tangent cone and the Euler-obstruction shortcut used for Gr(2,5) does not apply. Two routes failed here: Chern–Schwartz–MacPherson classes in Macaulay2 ran out of memory even on the Gr(2,5) test, and polar multiplicities in 17 variables were too large to try.

**Verdict on the guess.** 56 needs ν_E = 1. That is plausible (a singular point can have Euler obstruction 1) but not shown; ν_E = 2, like the Gr(2,5) points, would give 60 and kill the guessed factor at its first new coefficient. So the guess is neither confirmed nor refuted.

## 4. Four defects at one point (census only)

105 fixed points (k = 4): 40 smooth ((0,24,4,4) × 20, (0,24,5,5) × 12, (0,24,6,6) × 8), 65 singular ((0,27,8,5) × 24, (0,28,10,6) × 8, (0,30,12,6) × 8, (0,28,11,7) × 16, (0,30,13,7) × 8, (0,32,18,10) × 1). Weights not computed. The guessed factor predicts 175; all 65 singular points at weight 2 would give 170.

## 5. Corrected totals at charges 4 to 7 (`corrected_totals.py`)

The script re-reads the weight 1 row tables of `research/2026-12-18-charge7/output/charge7_total.out.txt` (rows add to the published totals) and changes the coincident part of the one row that uses the local count on a stable bundle: 24 × 14 × s5 → 24 × 18 × s5, s5 = 48,552 (odd) and 48,576 (even). Stable bundles start at charge 5, so the first such row with two defects at one point is at charge 7, and the first with three is at charge 8 (outside the data). ν_E does not enter any total up to charge 7.

| charge | odd, weight 1 | odd, corrected | even, weight 1 | even, corrected | odd − even, old | odd − even, new |
|---|---|---|---|---|---|---|
| 4 | 348 | 348 | 306 | 306 | 42 | 42 |
| 5 | 129,561 | 129,561 | 128,256 | 128,256 | 1,305 | 1,305 |
| 6 | 19,087,936 | 19,087,936 | 19,032,160 | 19,032,160 | 55,776 | 55,776 |
| 7 | 1,599,160,036.5 | 1,603,821,028.5 | 1,598,375,424 | 1,603,038,720 | 784,612.5 | 782,308.5 |

Bridge against the corrected odd − even:

| charge | shift | bridge wants | count | fit |
|---|---|---|---|---|
| 6 | 13/2 | 232,518 | 55,776 | no |
| 6 | 7 | 159,608 | 55,776 | no |
| 7 | 15/2 | 12,598,170.75 | 782,308.5 | no |
| 7 | 8 | 5,792,614.5 | 782,308.5 | no |

Shifts 17/2 and 9 need charge 8 (five-defect and three-defect-at-a-point counts), not tested.

**What is not corrected.** Rows with two or more defects at one point on *non-stable* objects (orthogonal sums, X ⊗ W, L bundles) still use the weight 1 Quot numbers, because their local models (larger automorphism groups) were not weighed. Their size: odd − even 348 at charge 5, 26,832 at charge 6, 900,006 at charge 7. At charge 7 the miss at shift 8 is 5,010,306, about 5.6 times that whole odd − even share, and at charge 6 the miss at shift 7 (103,832) is about 3.9 times it. A Behrend correction of the size seen so far (18/14 on the coincident part) cannot close either gap, but this is a size argument, not a computation.

## 6. Growth bound with the corrected factor

The bridge audit's bound: a local factor ∏(1-q^m)^-c at each of 24 points behaves like 24c/12 = 2c in shift units, so c = 4 (weight 1) gives shift 8. A factor (1-q^2m)^-b adds b/2. Under the guessed factor (c = 4, b = 4) the defects count 144 kinds on K3, bound shift 12. What is proved here is weaker: the corrected local coefficients are 1, 4, 18, 52 + 4ν_E, so the bound stays at least 8 as long as ν_E ≥ −3 and higher coefficients are not below the weight 1 ones. Same assumption as before: no stratum counts negatively.

## 7. Split of the work

- **By script**: fixed-point census and calibration (Python, exact), slices and germ presentations, the Gr(2,5) linear-part test, the E models X0 and X1 and their tangent cone (Macaulay2 1.22, over ZZ/32003, so a field-of-definition caveat on ranks), the corrected totals and bridge comparison (23 checks).
- **By hand**: the reduction of E to X0 × C^3 (checked by matching Betti numbers), the localisation step (count = sum of weights over fixed points), the row bookkeeping (which rows use the stable-bundle local count), the growth-bound arithmetic.
- **Assumed**: the monad equations as the local model of the rule's stack (from the defect-weight note, first order only); weight 2 for the Gr(2,5) cone (Euler obstruction from that note); Macaulay2 computations mod 32003 representing characteristic 0.

## 8. Suggested next test

The Behrend weight of the E singularity X1 (13-dimensional, 3 quadrics and 4 cubics in 17 variables). One way: the Lê–Teissier formula with polar multiplicities, or a resolution of X1 using its C^* action. ν_E = 1 confirms the guessed factor at three defects; anything else kills it and fixes the three-defect count.
