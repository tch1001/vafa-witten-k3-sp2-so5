# Scripted count of the even class at charge 5: 129,408

**Result.** Under the repo's counting rule one even SO(5) flux class at charge 5 counts to $a_{\text{even}}(5)=129{,}408$: there are $128{,}256$ objects, and the rule counts the $1152$ most singular ones twice. This confirms the earlier hand count (about 124,000 plus three small strata), it is 14 times the $18105/2$ that the bridge predicts at shift $11/2$ and 1.6 times the $81{,}457.5$ at shift $9/2$, and no change to the SP2 count 2400 alone closes either gap.

Date: 2026-12-17. Script: `scripts/charge5_even.py` (standard library, exact arithmetic, 47 checks, all pass, about 20 seconds). It first reproduces $306$ at charge 4 with its own code, then does charge 5. Nothing from the earlier charge-5 script (`2026-12-17-shift-fit/scripts/even5_count.py`) is reused; the bridge solver `bridge.py` of that folder is imported read only for section 6.

## 1. What the rule says at charge 5

The rule (`work/k3-main.md` section 1, in the spinor picture of `2026-12-17-odd-flux-rule`) is applied to twisted rank-4 symplectic sheaves $F$ with $c_2(F)=k$:

$$C=\lim_{L\to1}\Big[F_0-\tfrac12F_1+\tfrac38F_2\Big],\qquad [B\mu_2]=1,\quad [BO_2]=\frac{L}{L^2-1}.$$

For an even class $\xi^2=4m$ the Mukai vectors are

$$v_k=(4,\,2\xi,\,2m+4-k),\qquad v_k^2=8k-32,\qquad w_b=(2,\,\xi,\,b),\quad w_b^2=4m-4b .$$

A flag needs a rank-2 piece with $2b=2m+4-k$. At $k=5$ the right side is odd, so

$$F_1=F_2=0,\qquad\text{nothing is strictly semistable},\qquad |\mathrm{Aut}|\in\{2,4\},$$

and the rule reduces to a weighted Euler number of the coarse space $M_{\rm sp}$ of stable symplectic sheaves:

$$a_{\text{even}}(5)=\sum_{\text{strata}} e(\text{stratum})\cdot\nu .$$

At $k=4$ the same script gives $276+24\cdot\big(\tfrac12\cdot2+\tfrac14\big)=306$.

## 2. The strata

$M=M_8$ is the surface of stable rank-2 pieces with $w^2=0$ ($e=24$, all locally free). $M_{12}$ is the sixfold with $w^2=4$ ($e=3200$; locally free part $2048$, the rest $1152$). $S$ is the K3 surface.

| | stratum | space | $e$ | symmetry | weight |
|---|---|---|---:|---|---:|
| 1 | slope-stable bundles $U$ | $M_v$ minus $\Sigma$ | 48,576 | $\mu_2$ | 1 |
| 2 | $S_+\perp S_-$, both locally free | $M_8\times M_{12}^{\rm lf}$ | 49,152 | $\mu_2\times\mu_2$ | 1 |
| 3 | one point defect on a pair $N_1\perp N_2$ | $\mathbb P^3/(\mathbb Z/2)$ over pairs $\times\,S$ | 26,496 | $\mu_2$ or $\mu_2\times\mu_2$ | 1 |
| 4 | defect on a non-split extension | $\mathbb P(T_M)\times S\times(\mathbb P^3-\mathbb P^1)$ | 2,304 | $\mu_2$ | 1 |
| 5 | defect on $N\otimes\mathbb C^2$, open part | $M\times S\times(\mathbb P^2-\text{conic})$ | 576 | $\mu_2$ | 1 |
| 6 | defect on $N\otimes\mathbb C^2$, incident part $N\perp N'$ | $M\times S\times\mathbb P^1$ | 1,152 | $\mu_2\times\mu_2$ | 2 (rule) or 1 |

$$48{,}576+49{,}152+26{,}496+2304+576+1152=128{,}256\ \text{objects},\qquad a_{\text{even}}(5)=128{,}256+1152=129{,}408 .$$

Here $\Sigma\subset M_v$ (the Gieseker-stable sheaves that are not slope-stable bundles, $e=98{,}304+26{,}496+2304+576=127{,}680$) and $e(M_v)=e(\mathrm{K3}^{[5]})=176{,}256$.

As a polynomial in $L$ (virtual Poincaré polynomial):

$$[M_{\rm sp}]=L^{10}+23L^9+301L^8+2919L^7+20589L^6+81120L^5+20104L^4+2875L^3+300L^2+23L+1 .$$

The earlier hand count was $124{,}224$ (rows 1 to 3) plus rows 4, 5, 6 with unknown weights. The weights are now $1$, $1$ and $2$.

## 3. The local model at the deepest points

Near a sheaf with double dual $N\otimes P$ ($P$ a rank-2 quadratic space) and a point defect at $p$, the chart is

$$\{\kappa(x)+s\,m(y)=0\}\big/O(P),\qquad x=t_1\otimes A_1+t_2\otimes A_2,\quad [A_1,A_2]=\kappa(x)\,z_0,\quad [y]\in\mathbb P^3,\quad m(y)=\det(w_1,w_2),$$

with $A_i$ self-adjoint and traceless on $P$, $s$ the size of the defect, and $y$ unstable when an isotropic line of $P$ is kept by $A_1,A_2$ and contains $y$. Brute force over $\mathbb F_p$, $p=3,5,7,11,13$, both forms of $P$, as a groupoid:

| stratum of the chart | class | $L=1$ |
|---|---|---:|
| defect on $N\otimes P$, incident | $L+1$ | 2 |
| defect on $N\otimes P$, open | $L^2$ | 1 |
| defect on a non-split extension | $L^2(L+1)^2$ | 4 |
| defect on a pair | $(L^2-1)(L^3+L^2+L+1)$ | 0 |
| bundles | $L^6+L^4-2L^2$ | 0 |
| total | $L^6+L^5+3L^4+2L^3$ | 7 |

The chart contracts onto its compact core $L^4+2L^3+2L^2+L+1$ (rows 1, 2, 3). If the chart were rationally smooth its class would be the dual of the core:

$$\underbrace{L^6+L^5+3L^4+2L^3}_{\text{counted}}-\underbrace{(L^6+L^5+2L^4+2L^3+L^2)}_{\text{dual of core}}=(L+1)\cdot L^2(L-1).$$

The singular points are exactly $\{x=0,\ s=0,\ m(y)=0\}$, the incident line, and the Hessian there has rank 6 in 8 variables: a node of dimension 5 times a smooth factor. $L^2(L-1)$ is the duality defect of one such node.

## 4. The global duality test

A compact space with only finite-quotient singularities has a palindromic class. $[M_v]$ is palindromic. $[M_{\rm sp}]$ is not, and the failure is exactly the node footprint along the incident locus $I$ ($[I]=(1+L)(L^2+22L+1)^2$, $e=1152$):

$$[M_{\rm sp}]-L^{10}[M_{\rm sp}](1/L)=L^8+44L^7+485L^6-485L^4-44L^3-L^2=[I]\cdot L^2(L-1).$$

After blowing up the node locus the class is palindromic ($e=134{,}016$). Six of seven plausible bookkeeping mistakes (ordered pairs, a stratum dropped, $\Sigma$ too large, and so on) break this identity. The seventh does not: row 4 has class $L^2(L+1)^2[M][S]$, which is itself palindromic, so the test cannot see it. Row 4 rests on the chart count of section 3 instead.

## 5. The weight at the 1152 incident points

$$\text{node of dimension }n-1\text{ in }n\text{ variables}:\quad \mathrm{Eu}=2,\,0,\,2,\,0,\,2\quad(n=2,\dots,6),$$

from point counts of the complex links. $n=2$ is the normal crossing $\{xy=0\}$, where the repo already uses weight 2. Read the same way, the node of dimension 5 has weight $2$, giving $129{,}408$. If the node is read instead as a critical locus $\mathrm{Crit}(z\,Q_6)$, the Milnor fibre $\{zQ_6=1\}$ has $(q-1)(q^5-q^2)$ points, Euler number 0, weight $+1$, giving $128{,}256$. The two readings differ by under 1 percent, and nothing below depends on the choice.

## 6. Against the bridge

At shift $11/2$:

$$a_{\text{even}}(5)=2X_3+12\,a_{\text{even}}(4)+72X_2+3536X_0-2048\kappa=\frac{18105}{2}\qquad(X_3=2400,\ a_{\text{even}}(4)=306).$$

| | value | ratio to $129{,}408$ |
|---|---:|---:|
| this count, rule weights | 129,408 | 1 |
| this count, node once | 128,256 | 0.99 |
| earlier hand count, rows 1 to 3 | 124,224 | 0.96 |
| bridge, shift $9/2$ | 81,457.5 | 0.63 |
| bridge, shift $11/2$ | 9,052.5 | 0.070 |

To reach the count at shift $11/2$ by changing one input:

$$X_3=\frac{250311}{4}\approx 62{,}578\quad(\text{not }2400).$$

Even the slope-stable bundles alone ($48{,}576$) exceed $18105/2$, and that would still need $X_3\approx22{,}162$. An integer $a_{\text{even}}(5)$ at shift $11/2$ forces $X_3\equiv\tfrac14 \bmod \tfrac12$, which $2400$ is not.

Across shifts (solver of the shift-fit folder):

| shift | bridge value of $a_{\text{even}}(5)$ |
|---|---|
| $9/2$ | $81{,}457.5$, and $306$, $2400$ already fail there |
| $19/4$ | $44{,}973.1$, same |
| $5$ | $25{,}824$ with $306$; $20{,}166.8$ with $2400$; both together already fail |
| $21/4$ | $20{,}760$ with $306$; $8{,}799.7$ with $2400$; both together already fail |
| $11/2$ | $9{,}052.5$ |
| $23/4$ | $16{,}050.4$ |
| $\ge 6$ | free: the count is an input and tests nothing |

No shift below 6 gives $129{,}408$ or $128{,}256$, nor any of the variants $97{,}728$ (bundles only), $89{,}856$ ($\mu_2\times\mu_2$ points at $\tfrac12$), $48{,}576$. At shift 6 with $a_{\text{even}}(5)=129{,}408$ and odd$(4)=324$ everything fits with nothing free, and the bridge then predicts

$$a_{\text{odd}}(5)=131{,}019,\qquad X_4=\frac{32867079}{8}.$$

## 7. What this means

1. The hand count was right. The gap to $18105/2$ is real and is not a slip in the charge-5 count.
2. It is not $2400$ alone. Repairing shift $11/2$ through $X_3$ needs about $62{,}000$; through $a_{\text{even}}(4)$ it needs about $10{,}000$ instead of $306$.
3. It is not the shift alone, below 6. Every shift from $9/2$ to $23/4$ misses, under every reading of the weights tried.
4. What is left: either the shift is at least 6, where the three rule counts $2400$, $306$, $129{,}408$ are all inputs and the first real tests are $a_{\text{odd}}(5)=131{,}019$ and $X_4$; or the counting rule itself (in the flux sectors, or at charge 3) or an assumption of the bridge is what fails.

## 8. Machine-checked and by hand

Machine-checked (in the script):

- which splittings, flags, destabilising subsheaves and double duals can occur at charges 3, 4, 5, for $m=-3,\dots,3$;
- charge 4: the masses of the three strata and $306=276+24+6$;
- the chart of section 3: the class of each stratum at five primes, stabiliser orders (only 2 and 4), the singular locus and its Hessian rank;
- all Euler numbers and classes of section 2 from the classes of $\mathrm{K3}^{[n]}$, and the duality identity of section 4, exactly;
- the Euler obstructions and Milnor fibre counts of section 5;
- every bridge number of section 6.

By hand (assumed in the script):

- the standard results for twisted sheaves on K3: $M_v$ and $M_{12}$ are of $\mathrm{K3}^{[n]}$ type, $M_8$ is a K3 surface, generic polarisation, all even classes alike;
- the identification of each global stratum with the space in the table (for example $\Sigma_1$ as a $\mathbb P^1$ bundle over $M_8\times M_{12}^{\rm lf}$); row 1 is obtained by subtraction, so it inherits these;
- that every slope-stable bundle in $M_v$ is symplectic (from the absence of orthogonal bundles at charge 5, $2k-16=-6<-4$);
- the local model of section 3 and its scheme structure, and smoothness at defect points over backgrounds with $H^2=0$;
- the classes in the chart table were fitted at $p=3,5,7$ and then confirmed at $p=11,13$; the bundle row of the chart is not used in the global count.

The duality test supports the hand parts, with two limits: it cannot see an error whose class is palindromic of degree 10 (row 4 is such a class), and it does not fix the weight at the nodes.

How sure: $128{,}256$ objects is solid given the standard results above. Weight 2 against 1 at the $1152$ points is a choice of reading, worth 0.9 percent. The conclusion of section 7 holds for either.

## 9. Files

- `scripts/charge5_even.py`: the count (47 checks).
- `scripts/charge5_even.out.txt`: recorded output.
