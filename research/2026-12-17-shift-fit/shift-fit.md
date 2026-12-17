# Fitting the shift to all counts at once

Status (17 Dec 2026): the fit is exact rational linear algebra, done by script in two independent forms of the bridge. The charge 5 count in section 5 is a hand derivation with scripted arithmetic, not an independent point count. No Lean. No existing file was changed.

Scripts and outputs: `scripts/` in this folder (shared working copy: `collab/scratch/shiftfit/`)
- `bridge.py`: the S-duality bridge of the 16 Dec notes as an exact solver, in the eigenform version and in a Laurent version that imposes the duality law coefficient by coefficient.
- `shift_fit.py`, `shift_fit.out.txt`: the fit, the exact relations, the leave-one-out test, the predictions.
- `even5_count.py`, `even5_count.out.txt`: bookkeeping of the charge 5 even class.

"SP2" is $Sp(2)$. Notation as in `sp2-zeros-check.md`: $s$ is the shift, $z=s-\tfrac92$ the number of zeros, $X_n$ the zero-flux SP2 count at charge $n$, $a_{\rm even}(n)$ and $a_{\rm odd}(n)$ the counts for one even and one odd SO(5) flux class, $\kappa=a_{\rm odd}(3)=\tfrac14$.

## 1. Result

**No shift fits all the counts with a test passed.**

- Shifts $\tfrac92,\tfrac{19}4,5,\tfrac{21}4$ are excluded by the counts in hand: at least two independent relations fail at each, and no single changed input rescues any of them.
- Shifts $\tfrac{11}2$ and $\tfrac{23}4$ fit, but only because they have exactly as many free numbers (14) as there are counts (14). Nothing is tested.
- From $s=6$ up there is always a free number left.
- The first real prediction of $s=\tfrac{11}2$ is $a_{\rm even}(5)=\tfrac{18105}{2}$. The arithmetic is right (both solvers), and it does not depend on which odd count is used. It is very unlikely to be the rule's number: a hand count of that class gives an integer of about $124{,}000$ (section 5), fourteen times larger, and a half-integer there needs a weight with denominator 128 or more.
- Against that hand count every shift from 5 up is too small by a factor 5 to 14. The shift that comes closest is the original $\tfrac92$ ($81{,}457.5$, a factor 1.5 off, with nothing free).

How sure: the fit statements are exact. The statement that $\tfrac{11}2$ fails rests on the hand count of section 5, which no script has checked independently. Its order of magnitude is robust (above $70{,}000$ under the crudest bookkeeping), its last digits are not.

**The one next test:** an independent script count of the even class at charge 5. If it confirms an integer near $124{,}000$, then $\tfrac{11}2$ and $\tfrac{23}4$ are gone too, $s=6$ would fit only by absorbing the number, and the conclusion is that raising the shift does not repair the bridge.

## 2. Inputs

| input | value | source | standing |
|---|---|---|---|
| $X_0,X_1,X_2$ | $\tfrac5{32},0,\tfrac{15}2$ | repo rule | agreed |
| $X_3$ | $2400$ | repo rule | disputed (bridge at $\tfrac92$ gives $\tfrac{119}4$) |
| flux classes, charges 0 to 2 | 0 | dimension | agreed |
| $a_{\rm even}(3),a_{\rm odd}(3)$ | $0,\tfrac14$ | repo rule | agreed |
| $a_{\rm even}(4)$ | $306$ | `charge4-even-306-check.md` | confirmed by script |
| $a_{\rm odd}(4)$ | $396$, $348$ or $324$ | `odd-flux-rule.md` | three readings, all tried |

Which version of the weights each number rests on:

- $306$ rests on the repo's weights in the even class ($276+24+6$, all Behrend weights $+1$). The 48 special points are in the odd class, so `weight-48-points.md` does not touch it.
- $396=276+24+2\cdot48$ is the four-dimensional (spinor) rule with weight 2 at the 48 special points. `weight-48-points.md` (commit 7498afd) finds $+2$ at those points in the strict vector rule and notes that the spinor rule gives $1+1=2$ at the same points, so it supports $396$ over $348$ (weight 1 there). $324$ uses no weight at those points.
- In the strict vector rule the odd count moves from $-5838$ to $-5304$ with the new weights (difference to the even class $-5610$, was $-6144$).

**The $+2$ weight does not change which shift fits.** With $-5838$, $-5646$ or $-5304$ every shift up to $\tfrac{21}4$ fails as before, and $\tfrac{11}2$, $\tfrac{23}4$ fit with nothing free. $a_{\rm even}(5)=\tfrac{18105}2$ is unchanged, because the odd count does not enter it. What changes at $\tfrac{11}2$ is the rest: $X_4\approx-5.1$ million and $a_{\rm odd}(5)=-57185$ with $-5304$, where the spinor readings give positive numbers (`shift_fit.out.txt` section 8).

## 3. The fit

Bridge assumptions A1 to A3 as in `sp2-zeros-check.md`. "Base" means everything up to charge 3 except $X_3$ (11 numbers).

| $s$ | zeros | parameters | after base | with $X_3=2400$, $306$, odd count |
|---|---|---|---|---|
| $4,\tfrac{17}4$ | $<0$ | 9 | inconsistent | |
| $\tfrac92$ | 0 | 11 | fixed | 3 relations fail |
| $\tfrac{19}4$ | $\tfrac14$ | 11 | fixed | 3 relations fail |
| $5$ | $\tfrac12$ | 12 | 1 free | 2 relations fail |
| $\tfrac{21}4$ | $\tfrac34$ | 12 | 1 free | 2 relations fail |
| $\tfrac{11}2$ | 1 | 14 | 3 free | fits, 0 free |
| $\tfrac{23}4$ | $\tfrac54$ | 14 | 3 free | fits, 0 free |
| $6,\tfrac{25}4$ | $\tfrac32,\tfrac74$ | 15 | 4 free | fits, 1 free |
| $\tfrac{13}2$ | 2 | 17 | 6 free | fits, 3 free |

The same table holds for each of the three odd counts. At half-integer shifts the two forms of the solver agree on every number; quarter shifts exist only in the eigenform version.

## 4. The exact relations, and what each shift predicts

With $X_1=0$ and the flux zeros put in:

**$s=\tfrac92$** (nothing free)

$$X_3=1024\kappa-872X_0-12X_2=\tfrac{119}4,\qquad a_{\rm even}(4)=732X_0+2X_2=\tfrac{1035}8,\qquad a_{\rm odd}(4)-a_{\rm even}(4)=12\kappa=3 .$$

$a_{\rm even}(5)=\tfrac{162915}2\approx 81{,}458$, $a_{\rm odd}(5)-a_{\rm even}(5)=\tfrac{51}2$.

**$s=5$** (one free number)

$$X_3=32\,a_{\rm even}(4)+1024\kappa+480X_0-24X_2,\qquad a_{\rm odd}(4)-a_{\rm even}(4)=64\kappa=16 .$$

With $306$: $X_3=9943$, $a_{\rm odd}(4)=322$, $a_{\rm even}(5)=25{,}824$. With $2400$: $a_{\rm even}(4)=\tfrac{2249}{32}$. The near miss: $322$ against the reading $324$, and $a_{\rm even}(4)=308$ would give $324$ exactly. But $306$ is script-confirmed and $X_3$ would have to be about $10{,}000$.

**$s=\tfrac{21}4$**: $X_3=32\,a_{\rm even}(4)+\dots=10054.56$ with $306$; difference $90\kappa=\tfrac{45}2$; $a_{\rm even}(5)=20{,}760$.

**$s=\tfrac{11}2$** (three free numbers, used up by $X_3$, $a_{\rm even}(4)$, $a_{\rm odd}(4)$)

$$a_{\rm even}(5)=2X_3+12\,a_{\rm even}(4)+72X_2+3536X_0-2048\kappa=4800+3672+540+\tfrac{1105}2-512=\tfrac{18105}2 .$$

The odd count does not enter. The half comes from $3536\cdot\tfrac5{32}$, so it is there for any integers $X_3$ and $a_{\rm even}(4)$. With $X_3=\tfrac{119}4$ instead of $2400$ the value is $4312$. The odd count fixes the rest: $X_4=\tfrac{22240257}{32},\tfrac{20667393}{32},\tfrac{19880961}{32}$ and $a_{\rm odd}(5)=11215,10639,10351$ for $396,348,324$. The one zero of $f_{\rm odd}-f_{\rm even}$ sits at $t=-348,-156,-60$ (the corner $\tau=\tfrac{1+i}2$ is $t=-104$).

**$s=\tfrac{23}4$**: $a_{\rm even}(5)=\tfrac{128403}8\approx16{,}050$ for every odd reading.

**$s=6$**: one number free after all 14 counts. A charge 5 even count $N$ would fix it and test nothing; the first test would then be $a_{\rm odd}(5)-a_{\rm even}(5)$ ($1611$ with odd count $324$, $6219$ with $396$) or $X_4$.

SP2 at charge 3, in one line: only $s=\tfrac92$ and $\tfrac{19}4$ predict it ($\tfrac{119}4$, $\tfrac{5741}{16}$). At $5$ and $\tfrac{21}4$ it is tied to the even count and comes out near $10{,}000$. From $\tfrac{11}2$ up it is a free input, so $2400$ is allowed but not explained.

## 5. The even class at charge 5, by hand

Not a script count. The steps:

1. In the SP2 picture an even-class object at charge $k$ is a twisted rank 4 symplectic sheaf with Mukai vector $v=(4,2\xi,\tfrac{\xi^2}2+4-k)$, $v^2=8k-32$. At $k=5$ in an even class $v$ is primitive with $v^2=8$, so the moduli space $M_v$ of stable sheaves is smooth, of dimension 10 and of K3$^{[5]}$ type, with Euler number $176{,}256$ (Yoshioka's theorem for twisted sheaves; assumed to apply).
2. The SP2 dimension $6k-20$ and the rank 4 dimension $8k-30$ are both 10 at $k=5$. So every deformation of a stable symplectic bundle is symplectic, the duality involution is the identity on $M_v$, and every slope stable sheaf in $M_v$ is symplectic.
3. The only splitting is into rank 2 pieces from the surface $M_8$ ($e=24$) and the sixfold $M_{12}$ ($e=3200$, of which $1152$ not locally free). Sheaves in $M_v$ that are not slope stable are extensions of a point of $M_8$ by a point of $M_{12}$; their locus has Euler number $127{,}680$ (incidence space $154{,}752$, counted two ways, corrected for sheaves with two or a line of subsheaves). So the slope stable part $U$ has $e(U)=48{,}576$.
4. The SP2 objects, with the rule's conventions ($[B\mu_2]=1$, Behrend weight $+1$ at smooth points of an even-dimensional space):

| stratum | Euler number | weight |
|---|---:|---|
| slope stable ($U$) | 48576 | $+1$ |
| $S_+\perp S_-$, both locally free | 49152 | $+1$ |
| generic one-point defects | 0 | |
| split, one piece not locally free | 26496 | $+1$ (argued smooth) |
| three boundary strata | 2304, 576, 1152 | not pinned |

$$a_{\rm even}(5)=124{,}224+\text{(weights)}\times\{2304,576,1152\}.$$

All boundary weights $+1$ gives $128{,}256$; boundary weights anywhere between $-2$ and $+3$ give $116{,}160$ to $136{,}320$; bundles only gives $97{,}728$; weighting every $\mu_2$ point by $\tfrac12$ instead of 1 gives $88{,}416$. There are no objects with a continuous symmetry outside the three boundary strata, whose Euler numbers are all multiples of 576, so the count is an integer unless a weight has denominator 128 or more.

Consistency check of the method: the same Mukai vector at $k=4$ in an even class is twice an isotropic class, which is the structure the charge 4 count found (pairs of points of $M_8$).

| shift | bridge $a_{\rm even}(5)$ | hand count / bridge |
|---|---:|---:|
| $\tfrac92$ | 81457.5 | 1.5 |
| $\tfrac{19}4$ | 44973.1 | 2.8 |
| $5$ (with 306) | 25824 | 4.8 |
| $\tfrac{21}4$ (with 306) | 20760 | 6.0 |
| $\tfrac{11}2$ | 9052.5 | 13.7 |
| $\tfrac{23}4$ | 16050.4 | 7.7 |

To reach $124{,}224$ at $s=\tfrac{11}2$ by changing one input, $X_3$ would have to be about $60{,}000$ or $a_{\rm even}(4)$ about $9{,}900$.

## 6. Is $\tfrac{18105}2$ right, and is a half-integer a problem

It is the correct value of the bridge at $s=\tfrac{11}2$. Fractions are not forbidden in this problem ($X_0=\tfrac5{32}$, $\kappa=\tfrac14$ come from objects with a continuous symmetry). But in the even class at charge 5 such objects sit only in the boundary strata, so a half-integer is not available to the rule there. The half-integer and the size both speak against $s=\tfrac{11}2$.

## 7. Which input is most likely wrong

No single count, changed alone, makes any shift fit (leave-one-out, `shift_fit.out.txt` section 4). One overall factor on the zero-flux counts, or on the flux counts, does not do it either (section 7 of the output). So the fault is shared.

Two things stand out.

- $X_3=2400$ is the number that forces the shift up, and each step up makes the charge 5 prediction worse. At $s=\tfrac92$, with nothing free, the bridge is within a factor 2.4 and 1.5 of the rule in the even class at charges 4 and 5, and wrong by a factor 80 only at $X_3$. If one input has to go, it is $2400$.
- Dropping $2400$ does not make $\tfrac92$ exact: $306$ against $\tfrac{1035}8$ and the odd-even difference (18 to 90 against 3) still miss. An observation, not a result: with $\mu_2$ points weighted $\tfrac12$ the rule's even counts move to $138$ to $168$ at charge 4 and $88{,}416$ at charge 5, against $129.4$ and $81{,}457.5$. That is close but not equal, and $81{,}457.5$ is not a number my strata can produce.

So the most likely single culprit is the zero-flux count $2400$, and the second suspect is the weight the rule gives to objects with a finite symmetry. The shift is the least likely place for the fault.

## 8. Derived, checked, assumed, not done

- Derived: the exact relations of section 4; the stratification of section 5.
- Checked by script: every bridge number here, in two forms at half-integer shifts; all earlier numbers of the 16 and 17 Dec notes ($\tfrac{119}4$, $\tfrac{546939}{32}$, $\tfrac{1035}8$, $3$, $16$, $9943$, $322$, $\tfrac{18105}2$, $\tfrac{22240257}{32}$, $11215$); the arithmetic of section 5.
- Assumed: A1 to A3; Yoshioka's theorem for these twisted sheaves; smoothness at the split stratum with one non locally free piece.
- Not done: an independent count of the even class at charge 5 (a brute force point count like the 306 check was not in reach in this session); the weights on the three boundary strata; the odd class at charge 5 (there $v$ is twice a class of square 2, a different and harder space); a numerical check of the duality law at quarter shifts.
