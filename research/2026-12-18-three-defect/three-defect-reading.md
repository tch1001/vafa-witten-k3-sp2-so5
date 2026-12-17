# The three-defect reading, tested at charges 4 and 5

18 Dec 2026. Script in `scripts/`, recorded output in `output/`. No Lean. Standard library Python only.

## Result

**The three-defect reading fails the exact test. It does not come from dropping or merging one of the rule's four kinds of point defect, it does not reproduce the bridge at shift 9/2 at charge 4 or 5 under any weighting of the bundles, and it gives no count of its own for SP2 at charge 3. So it does not settle 119/4 against 2400.**

The reading under test is the lead of the stable-growth note: every sector is a count of bundles times one defect factor,
$$Z_v=\Phi\,B_v,\qquad \Phi=(\eta(\tau)\eta(2\tau))^{-36}=q^{-9/2}\prod_m(1-q^m)^{-36}(1-q^{2m})^{-36},$$
with the bridge at shift 9/2.

| charge 4 | odd class | even class |
|---|---|---|
| bridge at shift 9/2 wants | 1059/8 = 132.375 | 1035/8 = 129.375 |
| reading, every bundle counted 1 | 285 | 306 |
| reading, pairs at 1/2 | 147 | 168 |
| reading, pairs at 1/2, no self-extensions | 147 | 144 |
| reading, pairs at 1/2, stable and pairs only | 138 | 138 |
| rule with four kinds of defect (earlier notes) | 348 | 306 |

The closest version misses by 45/8 (odd) and 69/8 (even). The miss sits in the bundle rows, not in the defect rows and not in the Lefschetz model.

## 1. Which kind of defect the reading drops: none

The rule lets a symplectic bundle of rank 4 lose any subsheaf of finite colength. At one point of K3 that gives 4, 14, 40 sheaves at length 1, 2, 3 (four kinds; over the whole K3 the factor $\prod(1-q^m)^{-96}$).

$\Phi$ is the 24th power of $\prod(1-q^m)^{-3/2}(1-q^{2m})^{-3/2}$. At one point that is **3/2, 39/8, 131/16**. These are not whole numbers, so $\Phi$ does not count a subset of the rule's defect sheaves, and it is not the rule with one kind removed (that would be 3, 9, 22). Over K3 the first coefficient is 36, which is not a multiple of 24, so no family of one-point defects on a fixed bundle has that Euler number.

What "three" means in $\Phi$: it has 72 eta factors where the rule has 96, so its weight is $-36$. But half of the 72 cost two units of charge. At small coupling it grows like 9/4 kinds, not 3.

A geometric reason for dropping a kind does not exist at length 1: the one-point defects on a bundle $E$ at $p$ are the lines in the fibre $E_p$, a $\mathbb P^3$, and the symplectic group acts on it with one orbit. No kind is singled out by the form. (By hand.)

Two factors that would be honest counts, for comparison:

| factor | at one point, length 1 | grows like | shift it needs |
|---|---|---|---|
| rule, $\eta(\tau)^{-96}$ | 4 | 4 kinds | 8 |
| one kind dropped, $\eta(\tau)^{-72}$ | 3 | 3 kinds | 6 |
| $\Phi$ | 3/2 | 9/4 kinds | 9/2 |

A factor $\eta(\tau)^{-a}\eta(2\tau)^{-b}$ can only be shared by all sectors of the bridge if $a=b$ (its own shift then equals the shift its growth needs). That is why three kinds in the weight came out as 36 + 36 and not as 72 + 0.

## 2. The SU(2) calibration

For SU(2) the reading changes nothing. In Lie terms the reading is "24 times the dual Coxeter number" eta factors; the rule is "one kind per unit of rank". For SU(2) both are $\eta(\tau)^{-48}$ (2 and 2). For SP2 they are 72 and 96 (3 and 4). So 30 at charge 2 and 176,337 at charge 4 hold under either, and **the SU(2) calibration cannot tell three from four**. A general change to how the rule counts defects is excluded: the rank-scaled factor $(\eta\eta)^{-18}$ on SU(2) gives 543/4 and 395,247/4 in place of 30 and 176,337.

The SU(2) answer also shows what to expect of "bundles times one factor". Tanaka and Thomas's zero flux series is a sum,
$$\tfrac14\,\eta(2\tau)^{-24}\;+\;\text{stable part},$$
diagonal objects with one kind of defect that costs two units, plus the stable sheaves. In the flux sectors where every semistable sheaf is stable, "bundles times $\eta(\tau)^{-48}$" is exact (script: the bundle series is the known one). In the zero flux sector it is false: dividing by $\eta(\tau)^{-48}$ gives $\tfrac14,-12,300,\dots$, negative at charge 1 and 300 at charge 2 where no bundle exists. The numbers 30 and 176,337 sit in that sector. Both SO(5) classes have strictly semistable objects at every charge, starting with the 1/4 at charge 3.

## 3. Charge 4 and charge 5, exactly

Under the reading the total at charge $k$ is $B(k)+36\,B(k-1)+738\,B(k-2)+\dots$ with $B$ the bundles.

**Bundles at charge 4** (earlier notes, fully listed): odd class 276 pairs $S_0\perp A$ and nothing else; even class 276 pairs $N\perp N'$, 24 bundles $N\otimes W$ at 1/4 each, 24 self-extensions. Below charge 4 there is only $S_0\otimes W$ in the odd class, 1/4. So the odd total is $B_{\rm odd}(4)+9$ and the even total is $B_{\rm even}(4)$. The table above lists the weightings.

**What weight would fit.** The odd class has one kind of bundle at charge 4, so the bridge fixes the weight of a pair: $(987/8)/276=329/736=0.447$. That is not 1 (the rule), not 1/2 (the count with automorphism group $\mu_2\times\mu_2$) and not 1/4. With it the even class needs exactly 6 more, which is $N\otimes W$ at 1/4 and the self-extensions at 0. The same targets read $1035/8=276\times\tfrac{15}{32}$ and $987/8=276\times\tfrac{15}{32}-6$.

**Charge 5.** With the weights forced at charge 4 the reading gives bundle numbers 70,581.75 (odd) and 70,547.5 (even); the bridge wants 76,857 and 76,800. Solving four free weights (stable, pairs, $X\otimes W$, self-extensions) from the four numbers at charges 4 and 5 gives stable bundles a weight of 1.129 and then misses charges 6 and 7 by 156,000 and 7.7 million. No weighting by kind of family fits.

**Where the eighths come from.** Every output of the bridge is a linear form in its four inputs (script, part A):
$$Z_{\rm even}(4)=732\,a_0(0)+72\,a_0(1)+2\,a_0(2),\qquad Z_{\rm odd}(4)=Z_{\rm even}(4)+12\,Z_{\rm odd}(3).$$
With the rule's inputs $5/32,\,0,\,15/2,\,1/4$ this is $915/8+15\,(+3)$. So 88% of the charge 4 value is 732 times the weight of the trivial SP2 bundle, and the eighths come from $5/32$ alone. The objects at charge 4 carry weights 1, 1/2 or 1/4, so no choice among those weights can produce $1035/8$.

## 4. SP2 at charge 3

The reading has no number of its own here.

- At charges 1, 2, 3 every semistable symplectic sheaf has hull $O^4$ (k3-main, sections 2 to 4), so there are no bundles, and the rule's 0, 15/2, 2400 are all defects on the trivial bundle.
- Dividing the bridge's zero flux series by $\Phi$ gives $5/32,\,-45/8,\,1515/16,\,-1913/2,\dots$: negative where there are no bundles. So $\Phi$ is not a defect factor on a count of bundles in this sector. (Already seen in the stable-growth note; the SU(2) analogue is $\tfrac14,-12$.)
- Taken literally, "trivial bundle times $\Phi$" gives $45/8,\ 1845/16,\ 6915/4$ at charges 1, 2, 3. That contradicts the inputs 0 and 15/2 that fix the bridge.
- Made self-consistent (inputs recounted as $5/32,\,45/8,\,1845/16$), the bridge returns $-61/4$ at charge 3 and a bundle number of $-1744$ there. In general the bundle number at charge 3 is $-12800\,B_0(0)+1024\,B_{\rm odd}(3)$ when charges 1 and 2 are empty; it vanishes only if $B_{\rm odd}(3)/B_0(0)=25/2$, and the rule has $8/5$. So "bundles times $\Phi$" contradicts the bridge on three numbers alone: 5/32, 1/4, and the absence of bundles at charges 1 to 3.

119/4 is the bridge's output at shift 9/2 from the rule's own inputs, as before. The bridge's zero flux series at shift 9/2 is $5/32,\,0,\,15/2,\,119/4,\,546939/32,\,-218448,\dots$; the negative value at charge 5 was already in the Dec 16 notes and is reproduced here.

## 5. The inexactness the last note saw

The last note compared the bridge divided by $\Phi$ with [self-dual stable bundles + half the pairs]: difference $-117/8$ and $-69/8$ at charge 4, positive from charge 5 to 10, negative from 11.

- **Not the Lefschetz model, at charge 4.** There are no stable bundles at charge 4 (24 fixed points minus 24 non-stable ones) and the objects are listed by hand. The miss is in how the strictly semistable bundles are weighted, or in the inputs.
- **Not a missing family.** At charge 5 the difference is 3,741 (odd), larger than all diagonal rows of the odd class together (621). And it changes sign.
- **The pair weight is part of it but not all.** Pairs at 1/2 give the right leading constant, but the bridge wants 0.447 at charge 4.
- **The piece that is exact** is odd minus even: the bridge at shift 9/2 gives $\tfrac14(\eta(\tau)\eta(2\tau))^{-12}$ and nothing else, and that equals [half the pairs + a quarter of $X\otimes W$] times $\Phi$ at every charge. This is an identity between rank 2 bundle series and holds whatever the rest does.
- The apparent pattern $1059/8=138-36\times\tfrac5{32}$ is a coincidence: the coefficient of $a_0(0)$ is 732, not $-36$.

## 6. What a single defect factor would have to satisfy

Three requirements on a factor $\eta(\tau)^{-a}\eta(2\tau)^{-b}$ shared by all sectors:

1. Weight: the stable bundle counts grow like $k^{23}$ (stable-growth note, Lefschetz model), so $a+b=72$.
2. The bridge: $a=b$.
3. The count of one-point defects on a stable bundle is $a/24$ per point.

(1) and (2) force $a=b=36$, so 3/2 per point. The sheaf count is 4. A second honest count is 2: a one-point defect on a stable SP(n) bundle sits over the cone $\mathbb C^{2n}/\pm1$, the sheaf space replaces the vertex by $\mathbb P^{2n-1}$ with normal bundle $O(-2)$, and that blow-up has discrepancy $n-1$, so the stringy Euler number is $2n/n=2$ for every $n$ (by hand, standard facts, smoothness of the sheaf space along the divisor assumed). For SU(2) the two counts agree, 2 and 2, so the calibration is blind to this as well. 3/2 is neither. **The three requirements cannot hold together, so no single factor times bundles can be right**, with either count. The SU(2) answer is a sum of such terms, not one.

One more observation (script): the bridge at shift $s$ is built from the blocks $\eta(\tau)^{12k-12}\eta(2\tau)^{-12k-12}$. At half-integer shift (7/2, 9/2) every block has a half-integer number of charge 1 defect kinds (3/2, 5/2, 7/2). Whole numbers need an integer shift; a block with two kinds exists from shift 3, with four kinds from shift 5. This is a heuristic against 9/2, not a proof.

## 7. What is established and what is not

| Statement | Status |
|---|---|
| $\Phi$ at a point is 3/2, 39/8, 131/16; it is no sub-count of the rule's defects | Script, exact |
| The reading leaves 30 and 176,337 alone; SU(2) cannot tell 72 from 96 | Script, exact, given the Tanaka-Thomas formula |
| Charge 4 and 5 under the reading against the bridge at shift 9/2: no fit under any weighting by kind | Script, exact, from the rows of the charge 7 note |
| The rows themselves (276, 6, 24, and charges 5 to 7) | Earlier notes; family lists by hand, stable counts in the Lefschetz model (conjecture) |
| Bridge values and linear forms at shift 9/2 | Script, exact; agree with the Dec 16 notes digit for digit |
| "Bundles times $\Phi$" is inconsistent on 5/32, 1/4 and no bundles at charges 1 to 3 | Script, exact; the three inputs are the rule's and k3-main's |
| One orbit of one-point defects; stringy count 2 | By hand |
| Requirement (1), $a+b=72$ | Rests on the Lefschetz model, conjecture |
| The bridge itself (weight $-12$, shared family) and the rule's weights 5/32 and 1/4 | Assumptions, as before |

The bridge solver in this folder is the one of the stable-growth note; its numbers were not re-derived by a third method today.

## 8. The one next test

Work out the stringy count of two and of three defects at one point on a stable SP2 bundle (the one-point value is 2). The growth bound that puts the rule at shift 8 rests on the sheaf count, four kinds. The stringy series decides what the bound becomes: growth like 9/4 kinds would allow 9/2, 3 kinds would point at 6, 2 kinds at 4. It is a local computation, it does not use the bridge or the Lefschetz model, and SU(2) cannot be used to check it, so it should be done two ways (discrepancies on the punctual Quot scheme, and the orbifold count on the ADHM space with group O(2), O(3)).
