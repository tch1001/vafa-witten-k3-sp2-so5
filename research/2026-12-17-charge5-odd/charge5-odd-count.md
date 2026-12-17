# The odd SO5 flux class at charge 5

17 December 2026. Scripts in `scripts/`. Run `python3 -I scripts/charge5_odd.py` (standard library and gcc, about 20 seconds, 21 checks).

## Result

| | charge 4 | charge 5 | odd minus even at charge 5 |
|---|---|---|---|
| corrected odd rule, weight 2 at the special points (the repo's weights) | 396 | **132,162** | 2,754 (even 129,408) |
| same objects, weight 1 everywhere | 348 | **129,561** | 1,305 (even 128,256) |
| closure of the bundles only | 324 | same as the rows above | |

At charge 5 the local model is irreducible, so every sheaf is a limit of bundles and the third reading has no separate value there.

**Shift 6 does not survive.** With the charge 4 inputs the bridge at shift 6 fixes odd minus even at charge 5:

| odd count at charge 4 | bridge at shift 6 wants | this count gives |
|---|---|---|
| 396 (rule) | 6,219, so odd(5) = 135,627 | 2,754, so 3,465 short |
| 348 (weight 1) | 3,147, so odd(5) = 131,403 | 1,305, so 1,842 short |
| 324 (bundle closure) | 1,611, so odd(5) = 131,019 | 2,754 (rule) or 1,305 (weight 1) |

No pairing of the readings fits at shift 6 or 25/4. From shift 13/2 up the bridge has a free number left after all counts, so it fits and tests nothing.

**Which input is most likely wrong.** Not the weight: the two weights differ by 2,601 at charge 5 and both miss by thousands. Between the rule and the bridge this count cannot decide on its own, but the pattern points at the bridge with a single shift: every new count so far (2400, 306, the odd count at charge 4, the even count at charge 5, now this one) has pushed the shift up by using the number that was free, and the counts themselves pass the internal checks below. Order of suspicion: bridge first, rule second, weight last.

**Caveat.** The even count 129,408 is taken from `research/2026-12-17-charge5-even/` as it stands. This odd count needed two additions that only showed up when the hand list was checked by machine (section 3). The even count has not had that kind of check.

## 1. Objects

Notation as in `odd-flux-rule.md`: $S_0$ the rigid rank 2 twisted bundle (class $v_0$), $M_{10}=M(v_-)$ with $e=324$, of which $\Delta$ ($e=48$) are the sheaves $S'_{p,w}=\ker(S_0\to k_p)$ and 276 are bundles, $M(v_{--})$ with $e=25{,}650$ (11,178 bundles), $P$ a plane with a symmetric form. The charge 5 odd class is $2v_-$. An object is a semistable twisted symplectic sheaf $F$ of rank 4; $E=F^{**}$ is a symplectic bundle and $F=\ker(E\to Q)$ with $Q$ of length 0, 1 or 2.

| stratum | weight 1 | rule | how |
|---|---|---|---|
| slope-stable bundles | 48,552 | 48,552 | hand: $70{,}956-48-2\cdot11{,}178$ |
| $S_0\perp S_{--}$, bundles | 11,178 | 11,178 | hand |
| $S_1\perp S_2$, distinct bundles | 37,950 | 37,950 | hand: $\binom{276}{2}$ |
| $S\otimes P$ and self-extensions, $S$ a bundle | 621 | 690 | hand: $276\,(\tfrac14\nu+\tfrac42)$, $\nu=1$ or 2 |
| one defect on $S_0\perp S$ | 26,496 | 26,496 | hand: $276\cdot24\cdot4$, smooth points |
| one defect on the unstable bundles $E_{p,w}$ | 1,128 | 1,128 | hand: $48\,(23+\tfrac12)$, smooth points |
| two defects on $S_0\otimes P$, two points | 3,312 | 5,520 | script: 12 or 20 per pair, 276 pairs |
| two defects on $S_0\otimes P$, one point | 324 | 648 | script: 27/2 or 27 per point, 24 points |
| **total** | **129,561** | **132,162** | |

Charge 4 with the same script: bundles 276, one defect on $S_0\otimes P$ gives 3 per point at weight 1 and $1+2\cdot2=5$ with the weights, so $276+72=348$ and $276+120=396$; $e(M_{10})=324$.

Inputs from the literature: $e$ of O'Grady's ten-dimensional resolution, 176,904, with fibres $\mathbb P^1$ and a three-dimensional quadric over the singular locus, giving 70,956 stable sheaves of class $2v_-$; Yoshioka's theorem for twisted sheaves (assumed to apply, as in the even note).

## 2. The rule on the defect strata (by script)

For sheaves inside $S_0\otimes P$ the automorphisms are $O(P)$, and the rule is the point count of the quotient stack with the flag correction, summed over both forms of $P$ over $\mathbb F_q$:

$$\Phi(q)=\frac{N^+(q)-\tfrac12F^+(q)}{2(q-1)}+\frac{N^-(q)}{2(q+1)},\qquad \text{count}=\lim_{q\to1}\Phi(q),$$

$N^\pm$ the semistable points for the split and the non-split form, $F^+$ the pairs (point, isotropic subsheaf $S_0\otimes L$ meeting $F$ in colength one). `quot_count.c` enumerates the Quot schemes for eight primes, split by the invariants that fix the weight; `charge5_odd.py` fits polynomials (seven primes, the eighth as a test), checks there is no pole, and takes the limit class by class. It reproduces the charge 4 values 1 and 2 per point, which is the test that the method is the rule of `odd-flux-rule.md`.

The weight of each class is the Euler obstruction of the local model (framed symplectic sheaves with $c_2=2$ cut by the $\mathfrak{so}(P)$ moment map, `model.m2`). Machine checks: the model is irreducible and reduced with a single normal cone component of multiplicity 1 (`cone_full.m2`), so the Behrend weight is the Euler obstruction; tangent cones at a representative point of every class that contributes (`tangent_cones.m2`) are a linear space (weight 1), a quadric of rank 4 times a linear space (weight 2), a $3\times3$ determinant or the cone $\{\mathrm{rank}\le1,\ \lambda N=0\}$ (weight 3, Euler obstructions computed in `eu_checks.m2`). The weight 4 at $S'\otimes P$ is a hand value; each unit of it moves the rule total by 12.

## 3. What the machine checks changed

The first hand list gave 128,337 and 130,842. Two families were missing.

1. Four sheaves per point: $S_0\perp F_2$ with $F_2\subset S_0$ of colength two along a tangent direction. The finite-field count gave 5 per direction where the hand list had 3. With them the orthogonal sums add up to $e(M(v_{--}))+\binom{324}{2}=77{,}976$, as they must.
2. Sheaves with one defect on $E_{p,w}$, the nonsplit extension of $S'_{p,w}$ by $S_0$. It is a symplectic bundle, unstable at charge 4, but $\ker(E_{p,w}\to k_q)$ is semistable when the defect is not zero on $S_0$. Each has one flag and counts $\tfrac12$: 1,128 in all. With them the strictly semistable part takes a uniform shape, $324\,(\tfrac14+\tfrac42)+\binom{48}{2}\cdot3=4{,}113$: every point of $M_{10}$, bundle or not, carries $\tfrac14$ plus four half-weighted extensions, and every pair of distinct points of $\Delta$ carries three half-weighted extensions in each direction. Both identities are checks in the script.

## 4. By script and by hand

By script: all contributions with $F^{**}=S_0\otimes P$ at charge 4 and 5 (finite-field counts, limits, flags), the assembly, the two identities above, the bridge comparison (solver of `research/2026-12-17-shift-fit/scripts/bridge.py`, read only), and the Macaulay2 checks of the weights 1, 2, 3.

By hand: the list of strata (which bundles $E$ occur), the Euler numbers of the bundle strata and of the two one-defect strata, the identification of each finite-field class with its weight, the weight 4 at $S'\otimes P$, and the local model itself (same framework as `weight-48-points.md`, symmetric form in place of the antisymmetric one).

## 5. Next test

Run the same scripted rule on SU(2) at charge 4 on K3. The class is doubled in the same way (the local models and scripts carry over), strictly semistable sheaves occur, and the answer is known: $e(K3^{[5]})+\tfrac14e(K3^{[2]})=176{,}337$. If the rule returns 176,337 the rule stands and the bridge is what fails; if it returns something else, the rule or its weight is wrong, and the two weights can be told apart on the same number.
