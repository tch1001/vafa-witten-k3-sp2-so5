# 2026-12-18: the remaining four-defect kinds, and the test of M(q)^4

**Answer.** All 65 singular four-defect points are now weighed: K4a 3, K4b/K4c 3, K6a 2, K6b 4, K8 7. So four defects at one point on a stable SP2 bundle count

  88 + 8·3 + 16·3 + 8·2 + 8·4 + 7 = **215**,

which is the coefficient of q^4 in M(q)^4 = prod (1-q^m)^(-4m). The fit through 1, 4, 18, 64 used up the free exponents, so 215 is the first coefficient that could have failed, and it holds. Next prediction: 660 for five defects at one point.

Weight means the Euler obstruction (the reading of the Behrend weight inherited from `research/2026-12-18-defect-weight/`). One method only, and the genericity of the linear form is not certified (see section 5).

## 1. Method: configuration localisation (script `scripts/cl.py`)

Same chain as for E (`research/2026-12-18-singularity-E-weight/`), pushed one step further.

1. Brasselet–Lê–Seade: Eu_X(p) = chi(X ∩ {l = 1}, Eu) for a generic linear form l on a conical germ.
2. Localise by the compact torus T' = (a, b) (the Sp(4) torus): chi(·, Eu) = chi(fixed part, Eu), with l taken T'-invariant.
3. New step: near p the T'-fixed part of the sheaf space is prod_c Hilb^{k_c}(C^2), one Hilbert scheme per colour c, k_c = boxes of colour c (Macaulay2 check `scripts/tfix.m2`, `output/tfix.txt`: for K4a, K6a, K6b, K8 and K3a the T'-fixed part of the slice is smooth of dimension 8 = 2·4). Directions of the Sp(4) orbit are not T'-invariant, so they drop out by themselves. We remove the overall translation (centre of mass 0) and, where p has a positive-dimensional GL2 orbit, set its slope coordinate to 0 (normal slice).
4. Take the attracting cell of p under a positive (t1, t2) cocharacter (weights (w1, w2) per point in `scripts/run4.py`). It is conical, so the global fibre {l = 1} works even at K4b, whose full germ has no contracting cocharacter.
5. At a point of {l = 1} the sheaf splits into configurations at several support points, each with fewer than four boxes, so its weight is the product of known local weights: one colour 1; two colours on a nonisotropic pair 1, on an isotropic pair 2 (Gr(2,5)); three colours 3 (E). Where all four boxes sit at one point (punctual), a handler in `run4.py` uses: one colour 1; two 2-box colours, nonisotropic 1, isotropic with distinct directions 2 (kind K3c); one box plus a curvilinear 3-box colour, nonisotropic 1, isotropic 2 (by hand: an analytic change of coordinates of (C^2, 0) straightens the curve and fixes the single box, which gives kind K3a, weight 2 from the earlier note). Anything else raises an error; none occurred in the final runs.
6. chi(·, Eu) is computed by counting F_p points of the cell inside {l = 1}, each weighted by its Eu, at several primes, and interpolating the polynomial count at q = 1 (exact fractions).

## 2. Calibrations (script)

| germ | known | CL gives | output |
|---|---|---|---|
| E (three defects) | 3 | 3 (two forms) | `cal3.txt` |
| Gr(2,5) x smooth, both shapes | 2 | 2 | `cal3.txt` |
| smooth (several) | 1 | 1 | `cal3.txt`, `S22.s1.txt`, `S21.s1.txt`, `S21k3.s1.txt` |
| K3c (excess 3, earlier note: 2) | 2 | 2 | `K3c.s1.txt` |
| K3a (excess 3, earlier note: 2) | 2 | 2 (two slices) | `K3a.s2.txt`, `K3a0.s1.txt` |
| pure two-defect Gr(2,5) germ, trace removed | 2 | **1** | `cal3.txt` |

The last row is the known failure from the E note: with the translation removed, every T'-invariant form on that germ is non-generic. It shows the method can fail silently when l is not generic.

## 3. Results (script)

| kind | points | example | dim of cell | P(q) on {l=1} | Eu | checks |
|---|---|---|---|---|---|---|
| K4a | 8 | ((1),(),(2,1),()) | 5 | q^5 + q^3 + q^2 | 3 | two forms, 6 and 5 primes |
| K4b | 16 | ((1),(2),(1),()) | 4 | q^4 + 2q^2 | 3 | two forms, two cocharacters; K4c ((2),(1),(1),()) gives the same counts |
| K6a | 8 | ((2),(),(2),()) | 4 | q^4 + q^2 | 2 | two forms, two cocharacters, both slices |
| K6b | 8 | ((1),(1),(2),()) | 4 | q^4 + 2q^2 + 1 | 4 | two forms, two cocharacters |
| K8 | 1 | ((1),(1),(1),(1)) | — | q^5 + 4q^3 + 2q | 7 | exact Möbius sum over set partitions (`k8mob.py`), checked by direct count at p = 7, 11 |

Each value interpolates to the same integer from the first and last five (or six) primes in 7..23, and every alternative form, cocharacter or slice gives the same weighted sums prime by prime. The K4a value matches the earlier guess E x C^6.

## 4. Consequences

- Four defects at one point: 215. M(q)^4 is confirmed one coefficient past the fit. It predicts 660 for five defects.
- Since 16·3 + 8·(2+4) + 7 = 103, the earlier test needed w(K8) = 7 given the other values; K8 was cheap here (exact sum).
- If M(q)^4 holds for every number of defects, the local factor grows like exp(c n^(2/3)), faster than any eta quotient, so no shift fits the bridge with the rule's Behrend weights. This is one more coefficient, not a proof.
- Four defects first enter the totals at charge 9, so the totals up to charge 8 and the growth bound (shift 8 or more) are unchanged. 119/4 against 2400 is not decided.

## 5. What is script, by hand, assumed

- **Script:** T'-fixed part smooth of dim 8 (Macaulay2), the cells and charts, all F_p counts and interpolations, calibrations, K8 Möbius sum.
- **By hand:** the localisation step (BLS + compact torus), that the T'-fixed part near p is the product of Hilbert schemes (checked in dimension only), the product rule for weights at split configurations, the straightening of a curvilinear punctual point.
- **Assumed:** the monad local model; Behrend weight = Euler obstruction; that the T'-invariant forms used are generic for BLS. The last point is not certified: the Iso2 calibration shows a non-generic form gives a wrong answer without any error. The evidence for genericity is that every calibration with a known answer passes and the values do not change with the form, cocharacter or slice.

## 6. Files

`scripts/`: `cl.py` (engine), `run4.py` (points and punctual handler), `par.py` (parallel runs, used for K4a), `k8mob.py`, `cal3.py`, `chart21.py` (the (2,1) Hilbert chart, sympy), `mkslices.py` + `mslices.m2` + `tfix.m2` (T'-fixed slices; need `model.m2`, `glib.m2`, `slicegen.py` from `../2026-12-18-four-coincident-weight/scripts/`). Usage: `python3 run4.py K6a 1 7,11,13,17,19,23`, `python3 par.py K4a 1 7,11,13,17,19,23 4`.
`output/`: one file per run (`NAME.sSEED.txt`), `cal3.txt`, `k8mob.txt`, `tfix.txt`.

## Suggested next test

Five defects at one point: M(q)^4 predicts 660. The same localisation applies, with the four-defect weights above as local inputs; the new work is the census of five-defect fixed points and the punctual cases with five boxes.
