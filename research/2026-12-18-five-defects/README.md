# Five defects at one point (Dec 18, 2026)

**Answer: not settled.** Twelve of the fifteen kinds of five-defect points are weighed, and every one agrees with both guesses. With the 72 weight-one points they give 552. The three missing kinds need 108 for M(q)^4 (total 660) or 116 for guess 1 (total 668). Kind 14 alone separates the two: weight 7 gives 660, weight 9 gives 668. Kinds 5, 9 and 14 could not be weighed, because their point counts are not polynomials in p (explained below).

## The count so far

Points of the local model with five boxes: 252 (4-tuples of partitions). 72 have weight 1 (one colour, or only non-isomorphic colours). The other 180 fall in 15 kinds up to the symmetries.

| kind | colours (0,1,2,3) | points | guess 1 | guess 2 (M(q)^4) | weighed | how |
|---|---|---|---|---|---|---|
| k1 | (),(1),(),(1,1,1,1) | 16 | 2 | 2 | **2** | count, no punctual points |
| k2 | (),(1),(),(2,1,1) | 16 | 3 | 3 | **3** | count; seed 3 fits 3 on primes 7..23 (seed 1 at 13, seed 2 at 17 were bad primes) |
| k3 | (),(1),(),(2,2) | 8 | 2 | 2 | **2** | count 0 + punctual locus (chi 2) of a kind-1 type (weight 2) |
| k4 | (),(1),(1),(1,1,1) | 16 | 3 | 3 | **3** | count |
| k5 | (),(1),(1),(2,1) | 8 | 4 | 4 | not settled | counts not polynomial |
| k6 | (),(1),(1,1),(1,1) | 8 | 3 | 3 | **3** | count 1 + punctual point (chi 1) straightened to kind 7 (weight 3) |
| k7 | (),(1),(1,1),(2) | 8 | 3 | 3 | **3** | count |
| k8 | (),(1,1),(),(1,1,1) | 16 | 2 | 2 | **2** | count 1 + punctual locus (chi 1) of a kind-10 type (weight 2) |
| k9 | (),(1,1),(),(2,1) | 16 | 3 | 3 | not settled | counts not polynomial |
| k10 | (),(1,1),(),(3) | 16 | 2 | 2 | **2** | count |
| k11 | (),(1,1),(1),(1,1) | 16 | 4 | 4 | **4** | count 1 + punctual point (chi 1) straightened to kind 12 (weight 4) |
| k12 | (),(1,1),(1),(2) | 16 | 4 | 4 | **4** | count |
| k13 | (),(1,1,1),(1),(1) | 8 | 4 | 4 | **4** | count |
| k14 | (),(2,1),(1),(1) | 4 | 9 | 7 | not settled | counts not polynomial; decides 660 against 668 |
| k15 | (1),(1),(1),(1,1) | 8 | 8 | 8 | **8** | count |

Weighed: 72 + 32 + 48 + 16 + 48 + 24 + 24 + 32 + 32 + 64 + 64 + 32 + 64 = 552.
Missing: k5 (8 points), k9 (16), k14 (4).

The kind names list the shape of each colour in the attracting chart (the transposed shape where the chart needed it); "count" means configuration localisation with the q = 1 interpolation reaching a stable value with check primes (outputs in `out/`).

## Method

Same as the four-defect note (research/2026-12-18-four-defect-kinds): Eu(p) = chi(cell ∩ {l = 1} ∩ {traces = 0}, w), counted over F_p for several primes, collision points weighted by the known local weights, interpolated at q = 1. Points where every box sits at one point other than the base point (punctual points) are counted with a placeholder weight 1 and weighed by hand afterwards: an analytic change of coordinates of (C², 0) straightens them to a torus-fixed point of a known kind.

New for five boxes (by script):
- `cl5.c` (every point) and `cl5i.c` (one coordinate solved in an inner loop, candidate collisions found from root tables) in C, with an exact module-meeting test (`hom.inc`) before the weight is evaluated. Charts added for the shapes (3,1) and (2,2).
- Both counters reproduce the four-defect values: K8 7, K4b 3, K6b 4, K6a 2. On kind 14 at p = 13 they give the same total and punctual count (`bcheck.py`).
- `tcount.py` splits a count by collision type (which colours share which support point, and the weight there), so each stratum can be fitted on its own.

## Why kinds 5, 9 and 14 fail

The q = 1 interpolation is only valid when the slice {l = 1} meets every stratum in a variety whose F_p point count is a polynomial in p. For kinds with a three-box colour of shape (2,1), a random small-integer form does not give that.

1. **The punctual locus is a twisted cubic** (by hand, checked against the dumped points). In the (2,1) chart, the curvilinear three-box points at the base point are (c2, c3, d2, d3, e2, e3) = k (x y², y³, −x² y, −x y², x³, x² y). So l restricts to k·g(x, y) with g = l_e2 x³ + (l_e3 − l_d2) x² y + (l_c2 − l_d3) x y² + l_c3 y³, and the slice is P¹ minus the three roots of g. With the seed-1 form g = 4x³ + 2x²y − 4xy² + 5y³ is irreducible, and the punctual counts for kind 14 at p = 7, 11, 13, 17, 19, 23, 29 were 5, 11, 14, 15, 20, 24, 29 = p + 1 − (number of roots of g mod p). Choosing the form so that g = (x − y)(x − 2y)(x + 3y) makes the punctual count p − 2 at every prime (chi −1, as expected).
2. **Other strata do the same** (sympy, `geo.py`). On the stratum where colour 1 has a point a and a double point at b with slope s, colour 2 sits at b and colour 3 at a, the form restricts to Q(b, s)/(2(b_x s − b_y)), and Q contains the quadratic 23 + 11m − 5m² in the slope m of b, with discriminant 581 = 7·83, which does not split over Q.
3. **What the counts show.** With the punctual cubic split, kind 14's correction is still not polynomial over 7 primes. Split by collision type (20 types, `out/k14.types.split3.json`), several types lose exactly p or 2p points at one prime in three (for example the weight-4 type "colour 1 + 3 at one point, colour 1 twice + colour 2 at another" counts 44, 112, 171, 291, 344, 531 at p = 7..23, against p² + 2 = 51, 123, 171, 291, 363, 531). Recounting with every slope in the weight routine changes nothing, and the two counters agree, so the jumps are arithmetic of the strata, not a bug.

The types that do fit give, for kind 14: punctual locus chi −1 (weight 4 after straightening to kind 13), two weight-2 types chi 1, two weight-3 types chi 1, one weight-3 type chi 3, three weight-4 types chi 3. The eight biggest weight-2 types and three others do not fit, so kind 14 has no value yet.

## Genericity of the form

Could not be certified. That needs the limiting tangent data of every stratum at the fixed point, which these scripts do not compute.

What I did instead (by script): values are stable across seeds, across forms built from different coordinate families (kinds 12 and 13: all colours, one colour dropped, single colours only; `lfam.py`), across different choices of solved variables, and against check primes. New caveat found here: even a form that is generic over C gives wrong F_p counts when it meets a stratum in points that are not rational, and a random form with small integer coefficients does this for (2,1) colours. The kinds in the table above that are marked weighed all reach a stable value with check primes, so this does not affect them.

## What M(q)^4 would mean (by hand, not checked)

- M(q)^r = Σ χ(Quot_{C³}(O^r, n)) q^n: the Euler characteristics of length-n quotients of a rank-r trivial sheaf on a 3-fold, counted by r-tuples of plane partitions. Equivalently Σ χ(Hilb^n Y) q^n = M(q)^{χ(Y)} for a 3-fold Y (Cheah). The local model's fixed points are 4-tuples of ordinary partitions (4, 14, 40, 105, 252), and the weights inflate them to the plane-partition count (4, 18, 64, 215). So the Euler-obstruction weighting makes coincident defects on the surface count like points of a 3-fold with a rank-4 framing.
- For a gauge theory on a surface, point-like contributions should look like Hilbert schemes of points on the surface: Π (1 − q^m)^{−r·χ(S)}, coefficients growing like exp(c √n), which is what modularity needs.
- M(q)^4 grows like exp(3.19 n^{2/3}) (Meinardus; for M(q) alone 2.01 n^{2/3}), faster than any modular form or eta quotient. If the local factor is M(q)^4 to all orders, no shift fixes it.
- So M(q)^4 points at the rule (the Euler-obstruction-weighted count of this moduli space) being wrong, not at the shift. A virtual count (Behrend function with signs, or the Vafa-Witten obstruction theory) would replace these weights.
- It does not touch charge 3 directly: coincident defects first matter at higher charge, so 2400 against 119/4 is still not decided by this.

## Split

- By script: all point counts, both counters and their cross-check, per-type fits, the twisted-cubic punctual counts, the restriction of l on the stratum in item 2.
- By hand: the twisted-cubic parametrisation, straightening of punctual points (kinds 3, 6, 8, 11 and the kind-14 punctual locus), the product rule for weights, the reading of M(q)^4 and the growth argument.
- Assumed: monad local model, Behrend weight = Euler obstruction, the form is generic (not certified).

## Next test

Settle kind 14 symbolically: for each of its 20 collision types, compute the restriction of l and the Euler characteristic of the slice by hand or sympy (two are done here), or pick a form that splits every polynomial that appears and recount over 7 primes. Weight 7 confirms 660; weight 9 gives 668 and breaks M(q)^4.

## Files

- `scripts/`: cl5.c, cl5i.c, hom.inc (counters); drv.py, drv2.py, cl.py, kinds.py, run5.py, punct5.py (drivers); tcount.py, tfit.py, rfit.py (per-type counts and fits); geo.py (stratum restriction of l); bcheck.py (counter cross-check); lfam.py (form families); val5.py, val6.py (four-defect validation).
- `out/`: run outputs per kind; `k14.types.*.json` per-type counts.
