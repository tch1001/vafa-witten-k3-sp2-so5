# Odd minus even at charge 6

18 Dec 2026. Scripts are in `scripts/`, recorded outputs in `output/`. No Lean. Standard library Python only.

## Result

**With every weight 1, the odd SO(5) flux class at charge 6 counts 19,087,936 and the even class 19,032,160. Odd minus even is 55,776.**

**The bridge does not fit at either shift.** Re-derived from scratch before comparing, it wants 232,518 at shift 13/2 and 159,608 at shift 7 with weight 1 inputs. The count is 4.2 and 2.9 times smaller.

**The rule weight column at charge 6 is not computed.** The bridge's rule weight targets (456,918 at shift 13/2, 336,056 at shift 7) are therefore untested. Section 6 says what is missing and why the weight 1 column is the one to trust.

| | charge 4 | charge 5 | charge 6 |
|---|---|---|---|
| odd class, weight 1 | 348 | 129,561 | **19,087,936** |
| even class, weight 1 | 306 | 128,256 | **19,032,160** |
| odd minus even, weight 1 | 42 | 1,305 | **55,776** |
| bridge, shift 13/2, weight 1 inputs | input | input | 232,518 |
| bridge, shift 7, weight 1 inputs | input | input | 159,608 |
| bridge, shift 13/2, rule weight inputs (90, 2,685) | input | input | 456,918 |
| bridge, shift 7, rule weight inputs | input | input | 336,056 |

The charge 4 and charge 5 columns are not copied from the earlier notes. The same code that gives the charge 6 column recomputes them, and the script fails if they differ from 306, 348, 128,256 and 129,561.

**What it means.** With weight 1, every shift from 9/2 to 7 has now failed on a count. From shift 15/2 up, the number 55,776 is absorbed as an input and the bridge predicts nothing until charge 7. The bridge has not yet predicted a single SO(5) number correctly; each failure was repaired by raising the shift by one half, which frees one number. That points at the bridge (the single shift, or the invariance of the odd minus even sector) and not at the shift's value.

**How solid.** The count rests on a list of families made by hand and on one conjectural step in the even class (section 7). No single family, dropped or counted twice, moves 55,776 onto either bridge value; the script checks this.

**The one next test.** Odd minus even at charge 7, weight 1. Shift 8 predicts 11,585,229/2 = 5,792,614.5. Shift 15/2 would need 50,392,683/4, a quarter-integer, and the count at charge 7 has only half-integer terms, so 15/2 is already out if the four numbers above are right. Charge 7 is heavy: it needs the four-defect local counts and the stable bundles one level up.

## 1. The bridge, re-derived

`bridge_d6.py` rebuilds the odd minus even sector without reading the earlier solver. Write $D(n)$ for odd minus even at charge $n$. The script solves the invariance condition at each shift and prints the relation as a linear form:

- shift 6: $D(5)=64\,D(4)+459$ (the relation of the last note);
- shift 13/2: $D(6)=12\,D(5)+4330\,D(4)+139992\,D(3)$;
- shift 7: $D(6)=64\,D(5)+1836\,D(4)-4096\,D(3)$;
- shift 15/2: $D(7)=12\,D(6)+4330\,D(5)+139992\,D(4)+1594179\,D(3)$;
- shift 8: $D(7)=64\,D(6)+1836\,D(5)-4096\,D(4)-3990\,D(3)$.

With $D(3)=\tfrac14$ and weight 1 inputs $D(4)=42$, $D(5)=1305$: 232,518 and 159,608. With rule weight inputs $D(4)=90$, $D(5)=2685$: 456,918 and 336,056. These are the four numbers the last note quoted; the independent derivation agrees.

## 2. What is counted

The rule is the one of `work/k3-main.md`, section 1, as calibrated on SU(2) (`su2-calibration.md`): the limit $L\to1$ of $F_0-\tfrac12F_1+\tfrac38F_2$ on the stack of semistable symplectic sheaves of rank 4 in the flux class, every Behrend weight 1. In practice:

- a stable object counts 1;
- a strictly semistable object with one invariant flag and automorphisms $\pm1$ counts $\tfrac12$;
- $X\otimes W$ and its subsheaves, where the automorphism group is $O(2)$ or a subgroup, are counted from the definition. With $N^\pm(q)$ the number of semistable points for the split and non-split form over $\mathbb F_q$ and $F^+$ the number of pairs (point, invariant flag), the contribution is
$$\lim_{q\to1}\left[\frac{N^+-\tfrac12F^+}{2(q-1)}+\frac{N^-}{2(q+1)}\right].$$

**Stability.** A sheaf $F$ sits in its double dual $E$, a symplectic bundle, with colength $l$. If $E$ has a Lagrangian subbundle $\Lambda$ whose quotient has $d$ defects, and $F\cap\Lambda$ has colength $j$ in $\Lambda$, then $F$ is semistable when $2j\ge d+l$ for every such $\Lambda$ and stable when the inequality is strict. Organised by Uhlenbeck stratum, with $l$ the total number of points of the stratum, this reads $2j\ge l$ for every family below.

## 3. The list of strata and families

`strata.py` lists every Uhlenbeck stratum by machine: every way to write the class as a sum of rank 2 pieces, a rank 4 piece and points. Its check is that the Euler numbers and signatures of the strata add up to those of the Hilbert schemes ($e(K3^{[9]})=143{,}184{,}000$ and so on). `charge6_total.py` loops over that list and stops if a stratum is not one of the three types below or has more than three points, so no stratum is skipped.

The rank 2 pieces: in the odd world $S_0$ (rigid), $A_1$ (276), $A_2$ (11,178), $A_3$ (177,400); in the even world $N$ (24, a K3), $B$ (2,048), $N_2$ (48,576). $X\otimes W$ has charge $3+2i$ in the odd world and $4+2i$ in the even world.

Over each stratum the symplectic sheaves are, by a hand classification that is complete for at most three points:

1. **One rank 4 piece.** A slope-stable symplectic bundle with defects. All stable. Each defect point of length 1, 2, 3 contributes the Euler number 4, 14, 40 of the punctual Quot scheme.
2. **Two different rank 2 pieces.** An orthogonal sum $X\perp X'$ with defects. All stable.
3. **One rank 2 piece twice.** Three kinds of bundle:
   (a) $X\otimes W$ with defects (engine A below);
   (b) non-split symplectic self-extensions of $X$, a $\mathbb P(\mathrm{Ext}^1(X,X))$ of bundles, each with one Lagrangian and automorphisms $\pm1$ (engine B);
   (c) the bundles $L$: extensions of $X'$ by $X$, where $X'$ is $X$ with one defect at a point $p$. There are $24\times2$ of them for each $X$ (the point and a line in the fibre). Away from $p$ they look like (b), at $p$ they have their own local model (engines B and C).

The slope-stable symplectic bundles themselves (family 1 with no defect) are counted by `charge6_mustable.py`: the duality acts on the moduli space of slope-stable bundles, its Lefschetz number is computed stratum by stratum with Kac polynomials (`kac.py`), and the orthogonal bundles, $2^{19}-2^9=523{,}776$ in each class, are removed. Odd: 0, 48,552, 4,842,352 at charges 4, 5, 6. Even: 0, 48,576, 4,841,728.

## 4. The local counts

`defects.py` counts, from the definition and over $\mathbb F_p$ and $\mathbb F_{p^2}$ for 13 primes, the subsheaves of each local model with defects of total length up to 3, split by the invariant $j$. It fits polynomials in $q$ with spare primes as a test. 82 checks pass, among them: the totals 4, 14, 40; the mass formula; independence of the chosen representative; the product structure at two points; the non-split form counted from the definition over $\mathbb F_4$, $\mathbb F_9$, $\mathbb F_{25}$.

Engine A, the contribution of $X\otimes W$ with defects per configuration of points:

| defects | none | one | two points | double point | three points | 2 + 1 | triple point |
|---|---|---|---|---|---|---|---|
| value | 1/4 | 3 | 12 | 27/2 | 64 | 62 | 50 |

Engine B, the number of subsheaves of a bundle with one Lagrangian, by $j$: one defect 2, 2; two points 4, 8, 4; a double point 5, 4, 5; three points 8, 24, 24, 8; 2 + 1 gives 10, 18, 18, 10; a triple point 10, 10, 10, 10.

Engine C, the special point of an $L$ bundle: one defect 3, 1; a double point 7, 5, 2.

## 5. The count

Odd class, charge 6 (`output/charge6_total.out.txt`):

| family | stratum | count |
|---|---|---|
| slope-stable symplectic bundles | top | 4,842,352 |
| stable bundle of charge 5, one defect | | 4,660,992 |
| $A_1\perp A_2$ | | 3,085,128 |
| $A_1\otimes W$, one defect | | 19,872 |
| self-extensions of $A_1$, one defect | | 52,992 |
| $A_1\perp A_1'$, one defect | | 3,643,200 |
| $S_0\perp A_3$ | | 177,400 |
| $S_0\perp A_2$, one defect | | 1,073,088 |
| $S_0\perp A_1$, two defects | double point, two points | 92,736 + 1,218,816 |
| $S_0\otimes W$, three defects | triple, 2 + 1, three points | 1,200 + 34,224 + 129,536 |
| $L$ bundles on $S_0$, two more defects | same three | 96 + 7,728 + 48,576 |
| **total** | | **19,087,936** |

Even class, charge 6:

| family | stratum | count |
|---|---|---|
| slope-stable symplectic bundles | top | 4,841,728 |
| stable bundle of charge 5, one defect | | 4,663,296 |
| $B\otimes W$ | | 512 |
| self-extensions of $B$ | | 6,144 |
| $B\perp B'$ | | 2,096,128 |
| $N\perp N_2$ | | 1,165,824 |
| $N\perp B$, one defect | | 4,718,592 |
| $N\otimes W$, two defects | double point, two points | 7,776 + 79,488 |
| self-extensions of $N$, two defects | same two | 8,064 + 105,984 |
| $L$ bundles on $N$, one more defect | same two | 576 + 26,496 |
| $N\perp N'$, two defects | same two | 92,736 + 1,218,816 |
| **total** | | **19,032,160** |

Split by the number of points in the stratum, odd minus even is $-5{,}456$ (none), $+68{,}256$ (one), $-228{,}384$ (two), $+221{,}360$ (three). The answer is a small difference of large terms, which is why section 7 matters.

## 6. The rule weight column

At charge 4 and 5 the "rule weights" differed from 1 at a handful of special points (2 at nodes, and 2, 3 or 4 at the special defect points of $S_0\otimes W$), fixed by tangent cones computed in Macaulay2 and, for the 4, by hand. At charge 6 the same reading needs the weights at three-defect points of $S_0\otimes W$, at two-defect points of $N\otimes W$, at the $L$ bundles and along the singular bundle strata. No note has them, this container has no Macaulay2, and they are not small computations. So the rule weight column is left empty and not estimated.

Two facts bear on how much that matters. The SU(2) calibration reproduced the known values with every weight 1 and ruled out the Euler obstruction reading that produced the larger weights. And at charge 5 the rule weights only doubled the difference (2,685 against 1,305), while the bridge's rule weight targets at charge 6 need 8.2 or 6.0 times the weight 1 difference.

## 7. What is by script and what is by hand

By script: the bridge relations and predictions; the Kac polynomials; the list of strata and its Euler number and signature checks; the Lefschetz sums; every local defect count; the assembly; the regression at charges 4 and 5; the comparison.

By hand: the Lefschetz argument itself (that the duality acts on each stratum as the stated reflection) and the orthogonal count 523,776; the classification of section 3, family 3, into (a), (b), (c), and that no further bundle occurs for at most three points; the number of $L$ bundles, $24\times2$ per $X$, and that all of them are symplectic with automorphisms $\pm1$; the local model of their special point; that the quotient by the swap does not change the Euler number for orthogonal sums.

Conjectural: the even class at charge 6 and the odd class at charge 5 are not primitive, and the Lefschetz count there is an extension of the method beyond where it is proved. It passed one test, the odd class at charge 5 (48,552, which enters the independently scripted 129,561).

Where an error would have to sit to rescue the bridge: the difference would have to move by 103,832 (shift 7) or 176,742 (shift 13/2). The family that rests most on hand arguments is the $L$ bundles, 56,400 in the odd class and 27,072 in the even class. Without the even ones the difference would be 82,848, without the odd ones $-624$, without both 26,448. None fits. The script also checks that dropping or doubling any single row of section 5 does not land on either bridge value.

## 8. The next test

Odd minus even at charge 7 with weight 1, as in the Result. It needs: defects of length 4 in `defects.py` (more local types, same method), the strata of $K3^{[10]}$ and $K3^{[11]}$ in `strata.py` and `charge6_mustable.py`, and the $L$ bundles with two defects on the quotient, which first become semistable with four points. If the count is 5,792,614.5, shift 8 is alive and the bridge has made its first correct prediction. If not, the bridge with a single shift has failed at every shift where it says anything, up to 8.
