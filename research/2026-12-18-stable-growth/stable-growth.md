# Growth of the stable symplectic bundles, and the growth bound rerun

18 Dec 2026. Scripts are in `scripts/`, recorded outputs in `output/`. No Lean. Standard library Python only.

## Result

**The slope-stable symplectic bundles grow like a power of the charge, $k^{23}$, with no exponential growth. So the growth bound does not move: it stays at shift 8. But with the growth rate known, the bound now closes from above as well: at shift 8 the bridge wants $238{,}313\,y^{-12}$ times what the rule's stable families give, and above shift 8 exponentially more. No shift fits the rule, unless the strictly semistable families (0.7% of the count at charge 7, and falling) take over at large charge.**

Counts of slope-stable symplectic bundles, by script, every one an Euler number in the Lefschetz model of the earlier notes:

| charge | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|
| odd class | 0 | 48,552 | 4,842,352 | 188,488,740 | **4,211,861,856** | **63,887,282,328** | **722,655,177,456** |
| even class | 0 | 48,576 | 4,841,728 | 188,496,768 | **4,211,793,312** | **63,887,716,736** | **722,653,028,928** |
| odd minus even | 0 | -24 | 624 | -8,028 | 68,544 | -434,408 | 2,148,528 |

Charges 4 to 7 are the numbers of the earlier notes, reproduced by the new code. Charges 8 to 10 are new, and rest on one modelling step that charges 4 to 7 do not test (section 1).

**What it leaves.** The rule's stable families behave like a form of weight $-24$ with exponential rate 8. The bridge has weight $-12$. Changing the weight alone does not repair it, and the pole order is not the problem. The input that clashes is the shared family at the point defects: the rule gives every stable bundle the factor $\prod(1-q^m)^{-96}$, four kinds of defect, where weight $-12$ together with bundles growing like $k^{23}$ leaves room for three kinds, 72 in place of 96.

**What the counts suggest (conjecture).** With the defect factor $(\eta(\tau)\eta(2\tau))^{-36}$ the bridge has shift exactly 9/2, the shift that gives SP2 charge 3 = 119/4. At that shift the bridge fixes both SO(5) classes completely. Divided by the defect factor it wants bundle level numbers that agree with [self-dual stable bundles + half of the pairs] to 5% at charge 5, 0.3% at charge 7 and 2 parts in 100,000 at charge 10, with the same leading constant 10/32 exactly. It is not an exact fit, and the weighting was chosen after seeing the constants.

## 1. The count

**Method.** As in the charge 6 and 7 notes: the moduli space of rank 4 twisted sheaves of the class at charge $k$ is taken to be a deformation of $K3^{[n]}$ with $n=4k-15$, and the duality $E\mapsto E^\vee$ acts on it with Lefschetz number $L(n)=[q^n]\prod(1+q^{2m-1})^{24}$. Subtracting the Lefschetz numbers of all boundary strata (sheaves that are not slope-stable bundles) leaves the Euler number of the self-dual slope-stable bundles. Subtracting the orthogonal ones $A\otimes B$ leaves the symplectic ones.

**New engine** (`scripts/engine.py`). The earlier code took one Kac polynomial per stratum, which stops being practical at charge 8. The new code sums all point strata at once, with 24 point vertices sharing one variable. It is checked against the old code stratum sum by stratum sum at charges 4 to 7 in both classes.

**Closed formula** (found from the engine, then checked against it for charges 4 to 24):
$$\mathrm{Fix}(x)=\Lambda(x)\prod_m(1-x^{2m})^{48}-x^{\mathrm{off}}\sum_i \mathrm{LF2}[g_i]\,x^{2i}\,\bigl(g_i-1+B(x)\bigr),$$
with $\Lambda(x)=\sum_k L(4k-15)x^k$, $\mathrm{LF2}=\prod(1-q^m)^{-24}(1-q^{2m})^{48}$ the Euler numbers of the rank 2 pieces, $B(x)=(1-x^2)^{24}+\sum_k(24x^k+48x^{2k})/(1-x^{2k})$, and off $=3$, $g_i=2i$ in the odd class, off $=4$, $g_i=2i+1$ in the even class. It comes from three facts the script checks on 2,634 cases: one rank 4 piece plus points has Lefschetz sum $[y^l]\prod(1-y^{2m})^{-48}$; two different rank 2 pieces plus points have Lefschetz sum 0; one rank 2 piece twice plus points has $[y^l]\prod(1-y^{2m})^{-48}(g-1+B(y))$.

| charge | all slope-stable (odd) | self-dual (odd) | orthogonal (odd) | self-dual (even) | orthogonal (even) |
|---|---|---|---|---|---|
| 8 | 3,134,053,821,840 | 4,803,271,008 | 591,409,152 | 4,803,201,888 | 591,408,576 |
| 9 | 195,148,592,595,880 | 72,980,524,728 | 9,093,242,400 | 72,980,967,808 | 9,093,251,072 |
| 10 | 7,815,256,128,230,736 | 825,853,813,488 | 103,198,636,032 | 825,851,566,656 | 103,198,537,728 |

**The one new modelling step.** From charge 8 on there are boundary strata "slope-stable bundle of lower charge, plus points" where the bundle itself moves in a family that is not all self-dual. I let such a stratum enter the Lefschetz sum with the Euler number of the self-dual bundles of the lower charge. The other reading (all bundles of the lower charge) gives negative counts at charges 8 to 10 in both classes, so it is ruled out; neither reading changes anything up to charge 7. This step is a conjecture, like the Lefschetz model itself.

**Orthogonal bundles.** They are $A\otimes B$ with $A$, $B$ stable of rank 2 and fluxes $\beta$, $\alpha+\beta$. The script counts the flux pairs by the values of the quadratic form: $2^{20}-2^{10}$, $2^{20}+2^{10}$, $2^{20}$, $2^{20}$, the same in both classes. The member with zero flux needs the number of stable SU(2) bundles; it is 0 for $c_2=3$ (script: both sums agree; by hand: $\chi=4-c_2>0$ forces a section). The first unknown one, $c_2=4$, enters only at charge 11. So the symplectic counts are exact in the model up to charge 10, and beyond it only up to a relative error of about $2^{-20}$.

## 2. Growth

$$s(k)\;\approx\;\frac{7}{32}\,\pi^{24}\,\frac{k^{23}}{23!}$$

| charge | 5 | 6 | 7 | 8 | 9 | 10 | 24 | 400 |
|---|---|---|---|---|---|---|---|---|
| $s(k)$ over the law | 0.563 | 0.848 | 0.953 | 0.987 | 0.997 | 0.9997 | 1.000000 | 1.000000 |
| $s(k)/s(k-1)$ | | 99.7 | 38.9 | 22.3 | 15.2 | 11.3 | 2.66 | 1.059 |

The local exponent is 23.000 from charge 12 on. The ratio of successive counts falls to 1, so there is no exponential growth. At $x=e^{-t}$, $t\to0$, the generating functions times $(t/\pi)^{24}$ tend to 1/4 (self-dual), 1/32 (orthogonal), 7/32 (symplectic) and 1/8 (the pairs $X\oplus Y$ of the tables), to 5 digits or better in both classes. The two classes differ by less than 3 parts in a million at charge 10, with alternating sign.

In modular terms the bundle series have weight $+24$. This is the pattern of SU($N$) on K3, where the bundles have weight $12(N-1)$ and the defects weight $-12N$: here $24=12(h^\vee-1)$ with $h^\vee=3$ for SP2. (Heuristic remark, not used below.)

## 3. The growth bound, rerun

The bridge audit showed: the rule gives every stable bundle the defect factor $\prod(1-q^m)^{-96}$, which grows like $e^{8\pi/y}$ at $\tau=iy$, $y\to0$, and the bridge at shift $s$ grows like $e^{\pi s/y}$. With the bundle growth now known, both sides have exact leading terms:

$$\text{rule, stable families:}\quad Z_{\rm odd}(iy)\;\ge\;\tfrac{11}{32}\,2^{-24}\,y^{24}\,e^{8\pi/y}\,(1+o(1)),\qquad \text{bridge:}\quad Z_{\rm odd}(iy)=\tfrac{5}{1024}\,y^{12}\,e^{\pi s/y}\,(1+o(1)).$$

The 11/32 is 7/32 from the stable bundles plus 4/32 from the pairs, each with the factor $\prod(1-q^m)^{-96}$. The script checks that these two families are exactly the rows "stable bundle + defects" and "orthogonal sum + defects" of the tables at charges 4 to 7 in both classes.

| shift | what happens as $y\to0$ |
|---|---|
| below 8 | The rule's stable families alone exceed the bridge value. Excluded, as before. The bound stays at 8 because the bundles add no exponential growth of their own. |
| 8 | Same exponential, wrong power: the bridge is $238{,}313\,y^{-12}$ times the stable families. The count would need coefficients growing like $k^{35}$ where the stable families give $k^{23}$. |
| above 8 | The bridge is exponentially larger than the stable families. |

A second way to see the size of the gap: the Euler numbers of the moduli of all rank 4 sheaves of the class, $\sum_k e(K3^{[4k-15]})x^k$, grow like $2^{-26}y^{12}e^{8\pi/y}$, the same type as the bridge at shift 8, and the bridge is $5\times2^{16}=327{,}680$ times that. The counted totals are 14.5, 0.74, 0.13, 0.04 times $e(K3^{[4k-15]})$ at charges 4 to 7, falling.

**So the rule's growth is incompatible with the bridge at every shift, on these assumptions:**

| assumption | status |
|---|---|
| Bridge bookkeeping, and the leading term $\tfrac{5}{1024}y^{12}e^{\pi s/y}$ with $a_0(0)=5/32$ | Checked (bridge audit); exact consequence of the bridge |
| Stable families carry the factor $\prod(1-q^m)^{-96}$ | The rule; verified row by row at charges 4 to 7 only |
| Counts of slope-stable symplectic bundles and their growth | Lefschetz model, a conjecture; charges 8 and up also use the new step of section 1 |
| No stratum counts negatively (needed below shift 8) | True for all 120 rows at charges 4 to 7; not proven beyond |
| Strictly semistable families do not out-grow the stable ones (needed at shift 8 and above) | Not proven. Their share falls 20.7%, 4.2%, 1.5%, 0.7% (odd) and 9.8%, 3.1%, 1.2%, 0.6% (even) at charges 4 to 7 |

The last line is the only way out for the pair "rule + bridge": families that are 0.7% of the count at charge 7 would have to become all of it.

## 4. What it leaves for the bridge

The bridge's unproven inputs were the weight $-12$, the pole order, and the shared family for the flux classes.

- **Weight.** The rule's stable families look like weight $-24$ at rate 8. A bridge of weight $-24$ was tested on odd minus even at shifts 6 to 19/2: no fit (at shift 8 it wants 227,488 at charge 6 against 55,776). Weights $-36$ and $-48$ fail too. So the weight alone is not the repair.
- **Pole order.** It only enters through the shift. A deeper pole is a larger shift, which is worse.
- **Shared family.** This is where the clash sits. The rule's count is a count of rank 4 sheaves, with four kinds of point defect (96 per unit of charge). Weight $-12$ and bundles of weight $+24$ leave weight $-36$ for the defects: three kinds, 72. This is also Wu's central charge 72 and $h^\vee=3$.

A crude test of "three kinds" (multiply the counted odd minus even by $\prod(1-x^m)^{24}$) fits no shift, but it is not a fair test: the defect strata would have to be recounted, not rescaled.

## 5. What generating function the counts suggest

**For the rule as it stands** (script, exact on the rows named): $Z_v\approx\prod(1-x^m)^{-96}\,[S_v(x)+\mathrm{Pairs}_v(x)]$ with $S=\mathrm{Fix}-\mathrm{Orth}$ from section 1 and Pairs in closed form. It reproduces the stable and pair rows exactly at charges 4 to 7 and is 99.3% of the total at charge 7. It has weight $-24$ and satisfies no bridge.

**At bundle level, a different picture (conjecture, with script-checked identities).** Take $Z_v=\Phi\,B_v$ with $\Phi=(\eta(\tau)\eta(2\tau))^{-36}$, which transforms into itself under the bridge map with weight $-36$. Then:

1. The shift is exactly 9/2, and the bundle series $B_v$ have weight $+24$, coefficients $\sim k^{23}$. This is the growth found in section 2.
2. The bridge wants $B_{\rm odd}\to 2a_0(0)=10/32$ times $(\pi/t)^{24}$. The counts give 8/32 (self-dual stable bundles) + 2/32 (pairs at weight 1/2) = 10/32. With the rule's four kinds of defect the same constant is off by a factor $2^{18}$.
3. Exact identities: $\mathrm{LF2}(z)\,\mathrm{LF2}(-z)=\prod(1-x^m)^{24}(1-x^{2m})^{24}$ with $x=z^2$, and from it
$$\tfrac12\,\mathrm{Pairs}+\tfrac14\,(X\otimes W)\ \text{objects},\ \text{odd minus even}\;=\;\tfrac{x^3}{4}\prod(1-x^m)^{24}(1-x^{2m})^{24}.$$
The right side times $\Phi$ is the bridge's unique solution for odd minus even at shift 9/2, $D=\tfrac14,3,\tfrac{51}{2},\dots$ So the rank 2 part of the bundle counts, with orbifold weights 1/2 and 1/4, gives the shift 9/2 function at every charge.
4. At shift 9/2 the bridge has no free number left: $a_0(0),a_0(1),a_0(2)=5/32,0,15/2$ and the quarter at charge 3 fix everything, including $a_0(3)=119/4$. The two SO(5) classes would be

| charge | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| bridge at 9/2, odd | 1/4 | 1059/8 | 81,483 | 39,761,259/4 | 2,335,991,565/4 |
| bridge at 9/2, even | 0 | 1035/8 | 162,915/2 | 39,760,595/4 | 583,996,965 |
| counted under the rule, odd | 1/4 | 348 | 129,561 | 19,087,936 | 1,599,160,036.5 |
| counted under the rule, even | 0 | 306 | 128,256 | 19,032,160 | 1,598,375,424 |

Divided by $\Phi$, against self-dual stable bundles + half the pairs from section 1 (even class; the odd class differs from these relative differences by less than a tenth of each, except at charge 4, where it is -11.9%):

| charge | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|
| bridge at 9/2 over $\Phi$ | 1035/8 | 76,800 | 7,079,870 | 271,011,840 | 6,027,157,965 | 91,301,611,520 | 1,032,405,831,480 | 9,247,696,527,360 |
| self-dual + pairs/2 | 138 | 73,152 | 6,996,480 | 270,187,392 | 6,022,314,864 | 91,285,582,208 | 1,032,381,244,992 | 9,247,750,547,328 |
| relative difference | -6.7% | 4.7% | 1.2% | 0.30% | 0.080% | 0.018% | 0.0024% | -0.0006% |

**How much this is worth.** Two series of weight 24 with the same leading constant must converge to each other, so the agreement of the leading term is one number, 10/32, matched by a weighting I picked after seeing the constants (self-dual, not symplectic only; pairs at 1/2). The agreement goes somewhat beyond that: each series is still 4% away from the pure power law at charge 7, and they are 0.3% from each other. But it is not exact, the difference changes sign at charge 11, and at charge 4 it is negative ($-69/8$ and $-117/8$), so it is not a set of forgotten families with positive weights. In the zero flux sector the same division gives $5/32,-45/8,1515/16,\dots$ with alternating signs, so there $\Phi$ is not a defect factor on a count of bundles. And the rule's own rows without defects, odd minus even, are $\tfrac14,-30,573,-5456,\tfrac{66813}{2}$ against the $\tfrac14,-6,57,-224,-\tfrac{483}{2}$ that shift 9/2 wants; the script gives the exact formula for the remainder (pairs counted 1 and not 1/2, and the terms with one rank 2 bundle twice).

## 6. Established, conjecture, script, hand

**By script (exact arithmetic, 19 + 36 checks, all pass):** the counts of section 1 inside the Lefschetz model; the regression at charges 4 to 7 (stable bundle numbers, stratum sums, table rows, totals); the closed formula against the engine to charge 24; the growth law and constants; the growth bound table and the constants 238,313 and 327,680; the weight and shift scan; the identities of section 5; the full solution of the bridge at shift 9/2 and its comparison with the bundle counts.

**By hand:** the Lefschetz model and the new step at charge 8 and above (conjectures); the list of strata types; the argument that there is no stable SU(2) bundle with $c_2=3$; the reading of the asymptotics as weights; the interpretation in sections 4 and 5.

**Established:** in the model, the stable symplectic bundles grow like $k^{23}$, so the bound stays at shift 8. The rule's stable families behave like weight $-24$, rate 8, and no weight $-12$ bridge at any shift has that behaviour.

**Conjecture:** that the strictly semistable families cannot rescue a shift of 8 or more; that the defect counting (four kinds) is the wrong input and not the bundles; that the true series is $\Phi$ times a bundle series at shift 9/2, with SP2 charge 3 = 119/4.

**Not done:** charge 8 totals (they need five-defect local counts); any recount of defect strata with three kinds.

## 7. The one next test

**Charge 4 under the shift 9/2 reading.** At shift 9/2 the bridge fixes both classes at charge 4: 1059/8 (odd) and 1035/8 (even), that is 987/8 and 1035/8 at bundle level after one defect on the charge 3 object at 36 in place of 96. Charge 4 is small: 276 pairs, the object $X\otimes W$ with one defect, and the few remaining rows, which sum to 72 (odd) and 30 (even) under the rule. Every weight can be examined by hand. If no sensible weights give 987/8 and 1035/8, the shift 9/2 reading is dead too. If they do, charge 5 (76,857 and 76,800 at bundle level) is the confirmation, and it fixes how three kinds of defect are to be counted.

## Files

- `scripts/engine.py`: the stratum engine (all point strata at once).
- `scripts/stable_bundles.py`: the counts, the closed formula, the regression. Run `python3 -I stable_bundles.py 24`, about a minute. Output `output/stable_bundles.out.txt`, `output/stable_bundles.json`.
- `scripts/growth.py`: growth law, table rows, growth bound, weight scan, shift 9/2 identities and comparison. Run `python3 -I growth.py`, a few seconds, after `stable_bundles.py`. Output `output/growth.out.txt`.
- `scripts/kac.py`, `scripts/strata.py`: unchanged from `research/2026-12-18-charge7/scripts/`, used for the regression. `growth.py` also reads `research/2026-12-18-charge7/output/charge7_total.out.txt`.
