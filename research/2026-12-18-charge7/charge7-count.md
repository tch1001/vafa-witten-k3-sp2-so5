# Odd minus even at charge 7

18 Dec 2026. Scripts are in `scripts/`, recorded outputs in `output/`. No Lean. Standard library Python only.

## Result

**With every weight 1, the odd SO(5) flux class at charge 7 counts 1,599,160,036.5 and the even class 1,598,375,424. Odd minus even is 784,612.5.**

**Shift 8 does not fit.** The bridge at shift 8, re-derived by a second method before comparing, wants 11,585,229/2 = 5,792,614.5. The count is 7.4 times smaller. Shift 15/2 wants 50,392,683/4 = 12,598,170.75 and does not fit either.

| | charge 4 | charge 5 | charge 6 | charge 7 |
|---|---|---|---|---|
| odd class, weight 1 | 348 | 129,561 | 19,087,936 | **1,599,160,036.5** |
| even class, weight 1 | 306 | 128,256 | 19,032,160 | **1,598,375,424** |
| odd minus even, weight 1 | 42 | 1,305 | 55,776 | **784,612.5** |
| bridge, shift 15/2 | input | input | input | 12,598,170.75 |
| bridge, shift 8 | input | input | input | 5,792,614.5 |

The columns for charges 4, 5 and 6 are recomputed by the same code that gives the charge 7 column. The script fails if they differ from the earlier notes.

**Is shift 8 excluded by the half alone? No.** The half in 5,792,614.5 is not a normalisation slip. The shift 8 relation has integer coefficients,
$$D(7)=64\,D(6)+1836\,D(5)-4096\,D(4)-3990\,D(3),$$
and the half is $-3990\times\tfrac14$, from the one object $S_0\otimes W$ at charge 3, which the rule counts as $\tfrac14$. The count at charge 7 is a half-integer for the same reason: the odd class contains the 11,178 objects $A_2\otimes W$, each counted $\tfrac14$. So integrality alone excludes nothing at shift 8, and the comparison has to be made on the numbers. (Shift 15/2 wants a quarter-integer, which the count cannot give; the last note already said so.)

**What it means.** At weight 1, every shift from 9/2 to 8 has now failed on a count. From shift 17/2 up, 784,612.5 is absorbed as an input and the bridge predicts nothing until charge 8 (502,191,589 at shift 17/2, 147,077,700 at shift 9). The growth argument of the bridge audit said that no shift below 8 can hold together with the rule; shift 8 itself is now out as well.

**How solid.** The same caveats as at charge 6, plus two new hand steps (section 6). The answer is a small difference of large terms (section 4). No single family, dropped or counted twice, moves 784,612.5 onto 5,792,614.5; the script checks this.

**The one next test** is in section 7: count only the slope-stable symplectic bundles at charges 8 to 10, which needs no local counts, and rerun the growth bound with them.

## 1. The bridge at shift 8, derived again

`bridge7.py` does not import the earlier solvers and uses another parametrisation. It starts from the statement of the bridge, checks the two flux sums by brute force over all $2^{22}$ classes (factorised over the blocks of $U^3\oplus E_8^2$), and gets that $f=E\,(Z_o-Z_e)$, with $E=\eta(\tau)^{12}\eta(2\tau)^{12}$, is invariant under $\tau\to-1/(2\tau)$. With $x=(\eta(\tau)/\eta(2\tau))^{12}$, which goes to $64/x$, and a pole of order $p=s-\tfrac32$ at the cusp only, $f=\sum_kc_kx^k$ with $c_{-k}=64^kc_k$, $|k|\le2p$, $k\equiv2p$ mod 2. The script solves for the $c_k$ by exact elimination from the first $D(n)$ and reads off the next one.

- shift 6, 13/2, 7: it returns the relations of the earlier notes (3,147, 232,518, 159,608 at weight 1 inputs).
- shift 15/2: $D(7)=12\,D(6)+4330\,D(5)+139992\,D(4)+1594179\,D(3)=50{,}392{,}683/4$.
- shift 8: $D(7)=64\,D(6)+1836\,D(5)-4096\,D(4)-3990\,D(3)=11{,}585{,}229/2$.

`charge7_total.py` also runs the charge 6 solver (`bridge_d6.py`) and checks that the two derivations agree. The pole order and the weight $-12$ are inputs of the bridge, not proven.

## 2. What is new at charge 7

The rule, the stability condition and the three kinds of family are those of `charge6-count.md`, sections 2 and 3. Both classes at charge 7 sit on $K3^{[13]}$. `strata.py` lists 23 boundary strata in the odd class and 16 in the even class by machine; `charge7_total.py` walks that list and checks that every stratum carries a family.

Four things did not occur at charge 6.

**(a) Four defects.** Only the odd class has strata with four points, and only over $S_0\oplus S_0$. `local4.py` counts the subsheaves of $X\otimes W$ of colength 4 at one point without classifying modules of length 4: a subsheaf $F\subset\Lambda^+\oplus\Lambda^-$ is a triple $(K,G,\varphi)$, $K=F\cap\Lambda^+$, $G$ the image of $F$ in $\Lambda^-$, $\varphi\in\mathrm{Hom}(G,\Lambda^+/K)$, and the number of $\varphi$ with image of given length depends only on the isomorphism classes of $\Lambda^+/K$ and $\Lambda^-/G$, which have length at most 3. The same decomposition, run at lengths 2 and 3, reproduces all 16 entries of the finite-field tables of `defects.py`, which were made by a different method. The total is checked against the closed formula for the punctual Quot scheme.

Engine A, the contribution of $S_0\otimes W$ with four defects, per configuration of points:

| defects | four points | 2 + 1 + 1 | 2 + 2 | 3 + 1 | one point of length 4 |
|---|---|---|---|---|---|
| value | 256 | 248 | 229 | 200 | 577/4 |

Engine B at a point of length 4: 20, 20, 25, 20, 20 by $j$. Engine C, the special point of an $L$ bundle with three more defects: 15, 12, 10, 3.

Two of these I checked by hand from the definition. Four simple points: a configuration is semistable when at most two of the four defects kill a given Lagrangian; the split form gives $\tfrac12\cdot24\cdot4\cdot8/2=192$, the non-split form $256/4=64$, total 256. The $L$ bundles with three more simple defects: 8 stable and 24 strictly semistable sheaves per bundle, so 20, times 8 bundles, 160 per four points, and $10626\times160=1{,}700{,}160$ as in the table.

**(b) A new kind of bundle, $L(2)$.** An $L$ bundle is an extension of $X'$ by $X$ where $X'$ is $X$ with defects; at charge 6 only one defect could occur. With $d$ defects the stability condition needs $d\le l/2$, so $d=2$ first occurs at four points. By hand: such a bundle is given by the quotient $Q=X/X'$ of length 2 and a non-degenerate symmetric form on $Q$ up to scale. Two distinct points give a $\mathbb C^*$ of forms, Euler number 0. $Q=k^2$ at one point gives $\mathbb P^2$ minus a conic, Euler number 1. $Q$ a jet gives 4 quotients times an affine line, Euler number 4. The sheaves $F$ in such a bundle are strictly semistable and need $F\cap\Lambda$ to map onto the whole quotient; `local4.py` counts those near the special point in the two local models (1, 1, 2 for the jet type, none beyond $F=E$ for the type $k^2$). Rows: 60,720 + 6,900 + 2,208 + 96 + 0 = 69,924 in the odd class.

**(c) Orthogonal bundles of a new type.** A slope-stable self-dual bundle of rank 4 is symplectic or orthogonal, and the orthogonal ones are $A\otimes B$. At charge 6 both factors were rigid. At charge 7 one is rigid and the other moves in a K3 surface: $24\times(2^{20}-1)=25{,}165{,}800$ in the odd class, $24\times2^{20}=25{,}165{,}824$ in the even class. The number of flux classes is counted by brute force over the lattice mod 2; the Euler number 24 per class is by hand.

**(d) The top stratum.** Slope-stable symplectic bundles at charge 7, from the Lefschetz number $L(13)=216{,}072{,}192$ minus the boundary terms minus (c): 188,488,740 odd, 188,496,768 even. The script reproduces 48,552 / 48,576 and 4,842,352 / 4,841,728 at charges 5 and 6.

## 3. The count

Odd class, charge 7 (`output/charge7_total.out.txt`, where each stratum is its own row):

| family | count |
|---|---|
| slope-stable symplectic bundles | 188,488,740 |
| stable bundle of charge 6, one defect | 464,865,792 |
| stable bundle of charge 5, two defects | 16,313,472 + 214,405,632 |
| $A_2\otimes W$ and self-extensions of $A_2$ | 2,794.5 + 44,712 |
| $A_2\perp A_2'$, $A_1\perp A_3$, $S_0\perp A_4$ | 62,468,253 + 48,962,400 + 1,612,875 |
| $A_1\perp A_2$ and $S_0\perp A_3$, one defect | 296,172,288 + 17,030,400 |
| $A_1\otimes W$, self-extensions, $L$ bundles, two defects | 1,003,536 + 2,623,104 + 311,328 |
| $A_1\perp A_1'$ and $S_0\perp A_2$, two defects | 180,338,400 + 53,117,856 |
| $S_0\perp A_1$, three defects | 44,548,608 |
| $S_0\otimes W$, four defects | 4,403,178 |
| $L$ bundles on $S_0$, three more defects | 2,376,744 |
| $L(2)$ bundles on $S_0$, two more defects | 69,924 |
| **total** | **1,599,160,036.5** |

Even class, charge 7:

| family | count |
|---|---|
| slope-stable symplectic bundles | 188,496,768 |
| stable bundle of charge 6, one defect | 464,805,888 |
| stable bundle of charge 5, two defects | 16,321,536 + 214,511,616 |
| $B\perp N_2$, $N\perp N_3$ | 99,483,648 + 13,565,952 |
| $B\otimes W$, self-extensions, one defect | 147,456 + 589,824 |
| $B\perp B'$ and $N\perp N_2$, one defect | 201,228,288 + 111,919,104 |
| $N\perp B$, two defects | 233,570,304 |
| $N\otimes W$, self-extensions, $L$ bundles, three defects | 3,959,040 + 3,873,792 + 1,353,600 |
| $N\perp N'$, three defects | 44,548,608 |
| **total** | **1,598,375,424** |

Split by the number of points in the stratum, odd minus even is $+33{,}406.5$ (none), $-622{,}080$ (one), $+3{,}709{,}872$ (two), $-9{,}186{,}432$ (three), $+6{,}849{,}846$ (four). The four-point term is entirely the last three rows of the odd table.

## 4. The no-negative-strata assumption

The growth argument of `bridge-audit.md` assumes that no stratum counts negatively, so that the stable bundles with point defects alone bound the count from below. Against the strata the scripts enumerate:

- All 120 rows of the tables at charges 4 to 7, both classes, are non-negative. Seven are zero: the empty top stratum at charge 4 (both classes), the four rows where an $L$ bundle would need more defects than the stratum has, and the $L(2)$ row at four distinct points, where the bundles form a $\mathbb C^*$.
- The rows of stable bundles with defects are exactly $s_5\,p_{96}(2)+s_6\,p_{96}(1)+s_7$ with $p_{96}$ the coefficients of $\prod(1-q^m)^{-96}$: 884,073,636 odd and 884,135,808 even, a little over half of each total.

So the assumption holds for everything enumerated up to charge 7, at the level of rows. Two limits. A row is an Euler number of a family, and inside a row some pieces are Euler numbers of open sets that could be negative in principle; none of the rows comes out negative. And this says nothing about charge 8 and beyond, where the argument is used.

## 5. Where an error would have to sit

To reach the shift 8 value the difference would have to rise by 5,008,002. The rows that rest most on hand arguments: the $L$ bundles, 2,688,072 odd and 1,353,600 even; the $L(2)$ bundles, 69,924; the four-defect rows of $S_0\otimes W$, 4,403,178; the orthogonal bundles removed from the top stratum, which differ by 24 between the classes. No single row, dropped or doubled, lands on the prediction (checked by the script). The four-point rows would have to roughly double.

## 6. Established, conjecture, script, hand

**Established by script, given the family list:** the bridge relations and the two predictions, by two independent derivations; the list of strata, with its Euler number and signature checks; all local counts, with the cross-checks named above; the assembly; the regression at charges 4, 5, 6; the row signs; the comparison.

**By hand:** as at charge 6, the classification of the bundles over each stratum, the Lefschetz argument and the count of the $L$ bundles. New at charge 7: the description and count of the $L(2)$ bundles and the claim that no bundle with three or more defects in its quotient occurs; the Euler number 24 per class of the orthogonal bundles; the hand checks of two table entries in section 2.

**Conjecture:** the Lefschetz count of self-dual bundles in classes that are not primitive, and now also its treatment of the stratum "stable bundle of charge 6 plus a point", which is taken to contribute nothing (the script asserts that its sign term is 0). The top stratum enters the difference only as $-8{,}028$.

**Not done:** the rule weight column, for the reason given in the charge 6 note.

## 7. The one next test

Counting charge 8 would test shifts 17/2 and 9, needs five-defect local counts, and on the pattern so far would fail and free one more number. I would not do that next.

I would count only the slope-stable symplectic bundles, at charges 8 to 10. That needs the Lefschetz sums and the orthogonal bundles but no local counts, so it is cheap. Then rerun the audit's growth bound with them. The audit used only $s_5=48{,}552$ times the point defects and got shift 8 or more. The bundle numbers themselves grow: 48,552, 4,842,352, 188,488,740, which is 99%, 90% and 87% of the Lefschetz numbers $L(5)$, $L(9)$, $L(13)$. If they keep an exponential growth of their own, the bound moves above 8, and the first charge at which the bridge predicts anything moves out with it (charge 9 at shift 10). Counting single charges could then never test the bridge, and the comparison would have to be made on growth rates and on the power law that weight $-12$ implies. If instead the ratio to $L$ keeps falling and the bundle numbers grow slower than any exponential, shift 8 was the only candidate and it has failed. Either outcome says more than one more charge would. This paragraph is a plan, not a result: I have not computed the growth rate.
