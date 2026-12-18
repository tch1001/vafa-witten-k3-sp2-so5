# 2026-12-18: four defects at one point on a stable SP2 bundle

**Answer (partial).** Of the 65 singular torus-fixed points, the 24 of excess 3 are weighed: all are a cone over Gr(2,5) times a smooth factor, weight 2. The other 41 are not weighed. So the four-defect count is

  count = 88 + 8 w(K4a) + 16 w(K4b) + 8 w(K6a) + 8 w(K6b) + w(K8),

with 88 = 40 smooth points + 24 x 2. The 8 points K4a have every invariant of E x C^6 that was computed (weight 3 if the isomorphism holds, not proved). The closed form that fits 1, 4, 18, 64 is M(q)^4 = prod (1-q^m)^(-4m) (M = MacMahon's function), which predicts 215; that needs 16 w(K4b) + 8 (w(K6a) + w(K6b)) + w(K8) = 103 when w(K4a) = 3, so it is neither confirmed nor ruled out. Totals up to charge 8 do not change.

Weight means the Euler obstruction, the reading of the Behrend weight inherited from `research/2026-12-18-defect-weight/` and used for E (`research/2026-12-18-singularity-E-weight/`).

## 1. The fixed points (script: `census4.py`, output `output/census4.out.txt`)

Four defects at one point: 105 torus-fixed points (4-tuples of partitions of 4 over the colours 0, 1, 2, 3; colour pairs {0,1} and {2,3} via Gamma). 40 are smooth. The 65 singular ones fall in 7 kinds up to two symmetries, the x <-> y swap (which transposes partitions) and the Sp(4) Weyl group on colours:

| kind | points | colours | excess (embdim - 24) | contracting slice |
|---|---|---|---|---|
| K3a/K3b | 16 | {(1),(3)} or {(1),(1,1,1)} on an isotropic pair | 3 | yes |
| K3c | 8 | {(2),(1,1)} on an isotropic pair | 3 | no |
| K4a | 8 | {(1),(2,1)} on an isotropic pair | 4 | yes |
| K4b/K4c | 16 | three colours, a partner colour doubled | 4 | no |
| K6a | 8 | {(2),(2)} or {(1,1),(1,1)} isotropic | 6 | yes |
| K6b | 8 | three colours, the unpaired colour doubled | 6 | yes |
| K8 | 1 | (1),(1),(1),(1) | 8 | yes |

The three kinds with no contracting cocharacter have tangent characters in opposite pairs (for example (1,-1,-1,1)), so no positive grading exists (checked over a box of size 10).

## 2. Excess 3: all Gr(2,5), weight 2

- **K3a, K3b** (script, graded): on the contracting slice the germ has 27 coordinates, 5 minimal generators of order 2, codim 3, Betti 1, 5, 5, 1, and the 5 x 5 skew syzygy matrix has entries whose linear parts span 10. By Buchsbaum-Eisenbud the germ is the cone over Gr(2,5) times C^17 (`betest.m2`, `output/be_K3a.out.txt`, `be_K3b`).
- **K3a again** (script, second method, ungraded): the ordinary tangent cone of the germ has 5 quadrics, codim 3, degree 5, Betti 1, 5, 5, 1, linear span 10 (`tcbe.m2`, `output/tcbe_K3a.out.txt`).
- **K3c** (script + one step by hand): no contracting slice, so the germ is local, not graded. Its tangent cone (computed with `tangentCone`, 206 s) is 3 linear forms and 5 quadrics, codim 3 after the linear forms, degree 5, Betti 1, 5, 5, 1, linear span 10 (`output/tc_K3c.out.txt`, `tcbe_K3c`). By hand: a local ring whose associated graded ring is Gorenstein of codim 3 with 5 quadric generators is itself Gorenstein of codim 3 with at most 5 generators (standard basis), so it is Pfaffian by Buchsbaum-Eisenbud, and the linear parts of its skew matrix are those of the tangent cone, span 10; taking them as coordinates gives the Gr(2,5) cone times a smooth factor.

The Gr(2,5) cone weighs 2 (calibrated in the E note, and the two-defect germ, which is of this type, weighs 2).

## 3. Excess 4

- **K4a** (script): germ with 28 coordinates, 7 generators of order 2, Betti 1, 7, 12, 7, 1; ordinary tangent cone of dimension 24, degree 9, Betti 1, 7, 12, 8, 2. The E germ (three defects, slice of 22 coordinates) gives the same numbers with dimension 18 (`tcE.m2`, `output/tcE.out.txt`). So every computed invariant matches E x C^6; the isomorphism is not proved, so w(K4a) = 3 is evidence, not a result.
- **K4b/K4c**: local germ of embedding dimension 28 (linear-part rank 14 on a 42-coordinate slice; `localgerm.m2`). Its tangent cone did not finish in 20 minutes on this machine. Not weighed.

## 4. Excess 6 and 8

- **K6a, K6b** (script): germ with 30 coordinates, 10 generators (all of order 2), Betti 1, 10, 35, 52, 35, 10, 1 = (1, 5, 5, 1) squared; tangent cone of 10 quadrics, codim 6, degree 25 = 5 x 5. These are the numbers of two Gr(2,5) cones. But no 5 of the 10 torus-eigen quadrics cut out a codim 3 piece (`split6c.m2`, `output/split_K6a.out.txt`, `split_K6b`). By hand: for a product of two Gr cones the two factors are fixed by the torus (they are read off the components of the singular locus), so the quadrics would split into two torus-stable sets of 5, and the weight spaces here are one-dimensional. So the tangent cone, and hence the germ, is not a product of two Gr(2,5) cones, and the guess "weight 4" has no basis. Not weighed.
- **K8** (by hand + script): with i = Id one gets Omega = -J[B1,B2], and the germ is {(B1,B2) in gl4 x gl4 : J[B1,B2] symmetric, J[B1,B2] B_a symmetric}: 32 coordinates, dimension 24, 15 minimal generators (5 quadrics, 10 cubics). E x E would have 14 minimal generators (7 + 7, a number that does not depend on coordinates), so it is a new singularity, the 4 x 4 analogue of E. Its resolution was stopped at 11 GB. Not weighed.

## 5. The closed form and what it would mean (script: `count4.py`)

- Any prod (1-q^m)^(-a_m) through 1, 4, 18, 64 has a1, a2, a3 forced; they come out 4, 8, 12 = 4m. That is MacMahon's function to the fourth power, M(q)^4 = 1 + 4q + 18q^2 + 64q^3 + 215q^4 + 660q^5 + ... The fit itself carries no information (three free exponents, three numbers); only the pattern 4m does, and it is tested by 215 at four defects.
- 215 is reached for example by w(K4a) = 3, w(K4b) = 2, w(K6a) = w(K6b) = 4, w(K8) = 7; the "E-like" values w(K4b) = 3, w(K6) = 4, w(K8) = 9 would give 233. Since K6 is not a product of Gr cones, none of these values is backed. If every unweighed point weighs at least 1 (all weights found so far are 1, 2, 3), the count is at least 129 (145 with w(K4a) = 3); there is no upper bound.
- If M(q)^4 were the local factor: its coefficients grow like exp(c n^(2/3)), faster than any eta quotient, so no finite shift could fit the bridge with the rule's Behrend weights. Without it, the growth bound stays where it was (shift 8 or more): coincident counts only add to the one-defect factor.
- Totals: four defects at one point first enter at charge 9 (stable bundles start at charge 5), so the totals up to charge 8 are unchanged.
- 119/4 against 2400: not decided. Nothing here touches charge 3.

## 6. Split of the work

- By script (Macaulay2 1.22 over ZZ/32003, Python exact): census; slices; germs; Betti numbers; BE tests (graded and on tangent cones); K4a and E tangent cones; K6 splitting search; M(q)^4 and the bookkeeping (7 checks).
- By hand: symmetry classes; the step from tangent cone to germ for K3c; the argument that a Gr x Gr product would split torus-equivariantly; the K8 equations.
- Assumed: the monad equations as local model; Behrend weight = Euler obstruction; Gr(2,5) cone weight 2 (calibrated earlier); mod-p arithmetic.

## 7. Next test

Weigh K4b and K6a by the Brasselet-Le-Seade localisation used for E (certified generic form, torus-fixed slice). Those two numbers (with K4a = 3) leave w(K8) as the only free term and make 215 a clean test.
