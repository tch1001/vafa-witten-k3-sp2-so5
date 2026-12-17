# The counting rule on SU(2): calibration at charge 4, and a machine check of the even count

17 December 2026. Scripts and outputs are in `scripts/`. No Lean.

## Result

**The rule reproduces the known SU(2) value exactly: 176,337 at charge 4 on K3, and 30 at charge 2.** Every weight is 1. The competing reading of the weight, the one that gave 2 at nodes, gives 177,228 and 36 and is ruled out on this example.

**The even count does not move.** The machine check finds no missing family: 128,256 objects, 129,408 with the 1,152 nodal ones counted twice.

**The bridge still fails at shift 6.** The calibration lowers the odd count's rule column by 69, to 132,093. Odd minus even at charge 5 is then 2,685 (or 1,305 with every weight 1); the bridge wants 6,219, 3,147 or 1,611. The rule passes where it can be tested, so the bridge is the more suspect of the two. One part of the rule is still untested, and it is named in section 6.

## 1. The known value, and where it was confirmed

Tanaka and Thomas, "Vafa-Witten invariants for projective surfaces II: semistable case", arXiv 1702.08488, Theorem 1.7. On a K3 surface, rank 2, trivial determinant, the coefficient at charge $k=c_2$ is

$$e\big(K3^{[2k-3]}\big)+\tfrac14\,e\big(K3^{[k/2]}\big),$$

the second term only for even $k$. Charges 0 to 4: $\tfrac14,\ 0,\ 30,\ 3200,\ 176{,}337$, with $176{,}337=176{,}256+81$. The script recomputes the Euler numbers from $\prod(1-q^n)^{-24}$. The repo held no formula for this number; the value 176,337 quoted in the odd count's note agrees with the theorem.

One more input from the literature: de Cataldo, Rapagnetta and Saccà, arXiv 1905.03217, give $e=176{,}904$ for O'Grady's ten-dimensional space, and O'Grady's resolution has fibre $\mathbb P^1$ over a pair of distinct points and a three-dimensional quadric ($e=4$) over a diagonal point. So the stable sheaves of class $2w$ have Euler number $176{,}904-2\cdot52{,}326-4\cdot324=70{,}956$.

## 2. The rule on SU(2)

The rule is the one of `work/k3-main.md`, section 1: $\lim_{L\to1}\big[F_0-\tfrac12F_1\big]$ on the stack of pairs (sheaf, Higgs field), weighted by the Behrend function of that stack; $F_1$ counts pairs with an invariant flag where the stability inequality is an equality. In rank 2 there is no two-step flag, so the $\tfrac38F_2$ term does not occur.

Class $2w$ with $w=v(I_Z)$, $Z$ of length $n$ ($n=1$ at charge 2, $n=2$ at charge 4). The semistable sheaves are stable, or S-equivalent to $I\oplus I'$.

**Diagonal point $I\otimes\mathbb C^2$.** Chart: $x\in\mathfrak{sl}_2^{\,2n}$, moment map $\mu=\sum[x_{2k-1},x_{2k}]$, Higgs field $\Phi\in\mathfrak{sl}_2$, potential $f=\mathrm{tr}(\Phi\,\mu(x))$, stack $[\mathrm{Crit}f/SL_2]$. Counted over $\mathbb F_p$ from the definition and in closed form:

| stratum of the fibre | charge 2 | charge 4 |
|---|---|---|
| $x=0$, $\Phi=0$ | $-\tfrac14$ | $-\tfrac14$ |
| $x=0$, $\Phi$ nilpotent | $\tfrac12$ | $\tfrac12$ |
| $x=0$, $\Phi$ semisimple (both forms) | $0$ | $0$ |
| nonsplit self-extensions | $1$ | $2$ |
| total | $\tfrac54$ | $\tfrac94$ |

Closed forms: $N_0=\#\mu^{-1}(0)=q^4+q^3-q$ and $q^9+q^8-q^5$; $\ (F_0-\tfrac12F_1)\to\tfrac14+n$.

**Off-diagonal point $I\oplus I'$.** Chart: $f=c\,(a\cdot b)$ with $a,b\in\mathbb C^{m}$, $m=\dim\mathrm{Ext}^1(I,I')$ (0 and 2), group $\mathbb G_m$. The split point contributes 0 (two flags), the nonsplit extensions contribute $m$.

**Assembly.**

| | stable | pairs | diagonal | total | known |
|---|---|---|---|---|---|
| charge 2 | 0 | $276\cdot0$ | $24\cdot\tfrac54$ | **30** | 30 |
| charge 4 | 70,956 | $52{,}326\cdot2$ | $324\cdot\tfrac94$ | **176,337** | 176,337 |

Without the $\tfrac14$ per diagonal point the charge 4 sum is $176{,}256=e(K3^{[5]})$: the strata are an honest decomposition of a space with that Euler number, and the rule adds exactly Tanaka and Thomas's $\tfrac14e(K3^{[2]})$.

## 3. The weights

The Behrend function of the Higgs chart has magnitude 1 at every point over the strictly semistable locus. Four independent checks:

- Milnor fibres by point count: $\{f=1\}$ has $(q^{6n}-N_0)q^2$ points, which vanishes at $q=1$.
- At $(0,\Phi\ne0)$ the critical locus is Morse-Bott (Hessian rank $4n$).
- At a nonsplit point there is an exact normal form, $f=2u\varphi_h'-2v\varphi_l'-2\varphi_e(a_3'c_4'-a_4'c_3')$, verified as a polynomial identity in Macaulay2 (`normal_form.m2`).
- Normal cones in Macaulay2 (`weights.m2`, `weights_charge4.m2`): at charge 2 two components, multiplicities 2 and 1, Behrend function $2-3=-1$; at charge 4 three components of dimension 9, 6, 7 with multiplicities 1, 2, 1, Behrend function $-4+2\cdot3-3=-1$.

The reason is general: $f$ is linear in $\Phi$, so the Milnor fibre has Euler number 0 along $\Phi=0$.

**The other reading.** Take instead the Euler obstruction of the sheaf chart, with no Higgs direction: 2 and 4 at the vertex, 1 and 2 at nonsplit points. It gives $24\cdot\tfrac32=36$ and $177{,}228$, off by 6 and 891, all from the diagonal stratum. This is the reading that produced weight 2 at nodes in the SO(5) counts.

## 4. What this changes in the odd count

The odd count's rule column used weight 2 at $S\otimes P$, the Euler obstruction of the rank 8 quadric $x_+\!\cdot x_-=0$. That point is a bundle with a Higgs field, and its Higgs chart is $\mathrm{Crit}\,z\,(x_+\!\cdot x_-)$, the same kind as the off-diagonal chart above. Its Behrend function is $-1$ (normal cone in `weights.m2`, part 1b, and the Milnor count). So

$$132{,}162\ \longrightarrow\ 132{,}162-276\cdot\tfrac14=132{,}093 .$$

The weight 1 column, 129,561, is unchanged.

## 5. Machine check of the even count

`even_check.py`, 26 checks. The odd count moved because its hand list missed two families. Here:

1. `charge5_even.py` reruns with output identical to the recorded one (47 checks).
2. Every symplectic bundle of charge at most 6 is listed by Mukai vector, in three kinds: stable underlying sheaf, orthogonal sum of two rank 2 pieces, or with a Lagrangian subsheaf whose quotient has colength $l$. Charges 0 to 3 are empty. Charge 4 has only the semistable ones already in the count. The first unstable bundle ($l=1$) has charge 5.
3. So neither loophole of the odd count exists at charge 5. A defect of length two would need a double dual of charge 3. A defect on an unstable bundle would need an unstable bundle of charge 4; the analogue of the family the odd list missed enters at charge 6.
4. Defects on $N\otimes P$ counted from the definition over $\mathbb F_p$, both forms of $O_2$, not through the chart: $q^2$ with a nondegenerate restriction and $q+1$ incident, at five primes. These are the 576 and the 1,152.
5. Sum rules. Orthogonal sums $N\perp B$: $49{,}152+26{,}496+1{,}152=76{,}800=e(M_8)\,e(M_{12})$. Objects: $e(K3^{[5]})-e(M_8\times M_{12}^{\rm lf})+e(\text{incidence})=176{,}256-49{,}152+1{,}152=128{,}256$, the sum of the six strata.

**The count stands: 128,256 objects.** The only weight that is not 1 is at the 1,152 incident sheaves $N\perp N'$. They are nodes of the moduli space, have finite stabiliser and no Higgs field, so the argument of section 3 does not reach them. The rule as written gives them weight 2 (129,408); a symmetric model $\mathrm{Crit}(zQ_6)$ would give 1 (128,256).

## 6. Rule or bridge

| odd minus even at charge 5 | even 129,408 | even 128,256 |
|---|---|---|
| odd 132,093 (rule column, corrected) | 2,685 | 3,837 |
| odd 129,561 (weight 1) | 153 | 1,305 |

The bridge at shift 6 wants $64\cdot\mathrm{odd}(4)-19{,}125$: 6,219, 3,147 or 1,611 for $\mathrm{odd}(4)=396,\ 348,\ 324$. No entry meets a target. The consistent pairings are the rule columns with 396 (2,685 against 6,219) and weight 1 throughout with 348 (1,305 against 3,147).

What the calibration establishes: the mechanics of the rule are right on honest sheaves. The stack limit, the $-\tfrac12$ flag term, the nonsplit extensions and the weight from the Higgs chart together give Tanaka and Thomas's number to the unit, and the alternative weight does not.

What it cannot test, because SU(2) has none of it:

- **Defect points.** A rank 4 symplectic sheaf whose form degenerates at a point has obstructions that are not dual to Higgs fields. In rank 2 the form is the determinant and this never happens. These strata hold 30,528 objects in the even class and about 31,260 in the odd class, against a gap of a few thousand.
- The $\tfrac38F_2$ term.
- Whether twisted symplectic sheaves are the right objects for the two flux classes.

So the previous note's test comes out on the side it named: the rule returns 176,337, the rule stands where it is tested, and the bridge is what fails at shift 6. The qualification is the defect strata. They are the one place where the rule is still a choice, and they are large enough to matter.

## 7. By script and by hand

By script: every finite-field count (from the definition at small primes, in closed form up to $p=23$), the limits, the flags, the Milnor counts, the normal form identity, the normal cones, the assembly, the alternative reading, the even check of section 5, the bridge targets.

By hand: the local models (quadratic Kuranishi map at $I\otimes\mathbb C^2$ and $I\oplus I'$), the stratification of the moduli spaces, the two literature inputs of section 1, the Euler obstructions 4 and 3, 3 that enter the charge 4 normal cone (cone over $X$: $\chi(X)-\chi(X\cap H)$; a Macaulay2 run of the 4 did not finish in 28 minutes), the three-kinds classification of symplectic bundles in section 5, and the reading of each stratum's weight.

## 8. The one next test

Recount only the defect strata of the two charge 5 classes in a model with a symmetric obstruction theory (the self-dual complex model of `work/bu-charge-investigation.md`), after running that model on SU(2) at charge 4. SU(2) at charge 4 contains sheaves that are not locally free and the answer is the same 176,337, so it calibrates the second model exactly where the first one is untested. If the recount leaves the gap, the rule is exonerated and the bridge fails; if it closes the gap, the fault was the weight at defect points.
