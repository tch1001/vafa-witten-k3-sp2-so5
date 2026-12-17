# The self-dual complex model does not calibrate on SU(2), so it cannot recount the defect strata

18 December 2026. Script and output are in `scripts/`. No Lean.

## Result

**The calibration fails, at charge 1.** The self-dual complex model of `work/bu-charge-investigation.md` gives $\tfrac14$ at charge 0, the known value, and $-18$ at charge 1, where the known SU(2) value on K3 is 0. It was meant to be checked against 176,337 at charge 4; it never gets that far, and I did not compute its charge 4 number, because a model that is wrong at charge 1 cannot be trusted with the charge 5 defect strata. As asked, the recount was not run.

**Where it departs.** The model counts different objects from the rule. A point defect in the model is a shifted point sheaf attached to a bundle, with symmetry group $\mu_2$, and it costs one unit of charge; a sheaf that fails to be locally free is never an object by itself. The model and the sheaf rule share objects only where there is no defect at all. The departure comes from the self-duality condition and not from the change of heart: the same heart without self-duality gives 0 and 30 at charges 1 and 2, the known values (section 3).

**What this says about rule and bridge.** Nothing new against the rule. The model was the one independent way to re-weigh the defect strata, and it is not a second opinion on the same objects, so the defect weights stay where yesterday's note left them: the largest defect stratum is common to both classes, and the weights that are a real choice sit on about 1,152 even and 3,600 odd objects, already tabulated. The bridge at shift 6 still wants 6,219, 3,147 or 1,611 for odd minus even at charge 5 against counts of 2,685 or 1,305. The bridge, or the choice of twisted symplectic sheaves as the objects for the flux classes, remains the suspect.

## 1. The model

Objects are complexes $E$ with $E\cong E^\vee$ (derived dual) in a tilted heart: $F=H^0(E)$ is torsion free and slope semistable of slope zero, $T=H^1(E)$ has finite length, and charge is $c_2(F)+\operatorname{len}T$. Invariants are Behrend-weighted, with the same flag correction $F_0-\tfrac12F_1+\dots$ as the rule. For Sp(1) = SU(2) the repo's note works out charge 1: the only object over a point $p$ is $\mathcal O^2\oplus k_p[-1]$, with group $SL_2\times\mu_2$, and its Higgs chart is the critical locus of $f(u,\varphi)=u^TQ_\varphi u$ on $\mathbb C^2\times\mathfrak{sl}_2$, $Q_\varphi$ the symmetric matrix of $\varphi$. The reduced locus is $u=0$ and the weight there is $(-1)^{\operatorname{rank}\varphi}$.

## 2. The calibration

Known values (Tanaka and Thomas, arXiv 1702.08488, Theorem 1.7; recomputed from $\prod(1-q^n)^{-24}$): $\tfrac14,\ 0,\ 30,\ 3200,\ 176{,}337$ at charges 0 to 4.

| charge | model | known |
|---|---|---|
| 0 | $\dfrac{L}{2(L+1)}\to\tfrac14$ | $\tfrac14$ |
| 1 | $24\cdot\dfrac{L^2-2L-2}{2L(L+1)}\to24\cdot\big(-\tfrac34\big)=-18$ | 0 |

At charge 1 the three strata of Higgs fields give, per point, $-\dfrac1{2L(L+1)}\to-\tfrac14$ (zero), $-\dfrac1{2L}\to-\tfrac12$ (nonzero nilpotent) and $\dfrac{L-1}{2(L+1)}\to0$ (invertible). The script recounts all of this from the chart over $\mathbb F_p$, $p=3,5,7,11$: the strata, the invariant lines, the group orders, and the Milnor fibres of $f$ that give the weight ($(L^2-1)L^2$, $L^2+L$, $L-1$ points, Euler numbers 0, 2, 0, hence $+1,-1,+1$). It agrees with the repo's own table in `work/k3-main.md` section 7, which already recorded $-18$ and the mismatch. The repo's all-rank formula $24[z^n](1-z)^{3/4}$ gives $-18$ for SU(2) and $-\tfrac94$ for SP2.

So the premise of this test was wrong. Yesterday's note proposed it on the grounds that SU(2) at charge 4 would calibrate the model on sheaves that are not locally free. The model has no such objects.

## 3. Diagnosis

**The objects (by hand).** Write $W=F^{**}$, $Q=W/F$, and $T^D=\mathcal Ext^2(T,\mathcal O)$. Dualising the triangle $F\to E\to T[-1]$ gives

$$0\to H^0(E^\vee)\to F^*\to T^D\to H^1(E^\vee)\to Q^D\to0 .$$

If $E\cong E^\vee$ then $W$ is a symplectic bundle, $Q$ embeds in $T^D$ with some cokernel $C$, and $0\to C\to T\to Q^D\to0$. Hence

$$\text{charge}=c_2(W)+2\operatorname{len}Q+\operatorname{len}C .$$

Three consequences. A sheaf defect ($Q\neq0$) always comes with a shifted part and costs two units, where the rule charges one. A bare shifted point ($C$) costs one unit and has no counterpart among sheaves. And if $T=0$ then $Q=0$: a sheaf that is not locally free is never an object. For SU(2) the two models share objects only at charge 0 (the trivial bundle) and from charge 4 on (stable bundles); at charge 1 the model has $\mathcal O^2\oplus k_p[-1]$ and the sheaf rule has nothing, which is the $-18$ against 0. The script lists the numerical types.

In gauge theory terms the shifted point with group $\mu_2=O(1)$ looks like the point instanton of the ADHM description of Sp(N), which has no resolution parameter. That is my reading, not something I checked. For Sp(1) = SU(2) the validated answer is the sheaf one.

**The heart is not the cause (script plus a hand argument).** Drop self-duality and keep the heart. Near $\mathcal O^r$ plus points at $p$ the objects are representations of the quiver with vertices $\mathcal O$ and $P$, one arrow between them and one loop at $P$, doubled. The script counts absolutely indecomposable representations over $\mathbb F_2$ and $\mathbb F_3$: $q,\ 0,\ q$ for (rank, charge) $=(1,1),(2,1),(2,2)$. Globalised over K3 by hand, with the usual $\tfrac14$ for the double cover: rank 2 gives $24\cdot0=0$ at charge 1 and $24+\tfrac{24}4=30$ at charge 2, the known values. The assembly is a heuristic; the three counts are exact. So the same heart is fine for SL(2), and what breaks the Sp(1) count is the identification of self-dual complexes with SU(2) sheaves.

## 4. The defect strata at charge 5

Not recounted. For the record, the numerical types the model would have, by the formula above carried over to the two flux classes (not derived for twisted objects): odd class, $(c_2(W),\operatorname{len}Q,\operatorname{len}C)=(5,0,0),(4,0,1),(3,1,0),(3,0,2)$; even class, $(5,0,0),(4,0,1)$. The rule's defect types are $(c_2(W),\operatorname{len}Q)=(4,1)$ in both classes and $(3,2)$ in the odd class. None of the rule's defect strata is a stratum of the model. A recount in the model would replace the defect objects, not re-weigh them, and by section 2 it would replace them with the wrong ones.

## 5. Rule or bridge

The rule: calibrated on SU(2) through charge 4 with every weight 1 (yesterday). Its open choices at charge 5 are the weight at the 1,152 even nodes (2 or 1) and at the odd two-defect strata; every pairing of those choices gives odd minus even between 153 and 3,837, with 2,685 (rule weights) and 1,305 (weight 1) the consistent ones. One more robustness fact, by arithmetic: SP2 at charge 3 is 2,400 whether the Higgs strata are weighted $(3,2,1,1)$ as in the repo or $(1,1,1,1)$ as SU(2) suggests, since $3\cdot(-\tfrac14)+2\cdot\tfrac12=-\tfrac14+\tfrac12$.

The bridge: at shift 6 it reduces to one relation for $D(n)=\mathrm{odd}(n)-\mathrm{even}(n)$,

$$D(5)=64\,D(4)+1836\,D(3)-4096\,D(2)-3990\,D(1)-117504\,D(0)=64\,D(4)+459,$$

with no input from the SP2 side. $D(4)=90,\ 42,\ 18$ needs $D(5)=6{,}219,\ 3{,}147,\ 1{,}611$. The one near miss, $(18,\ 1{,}305)$, would fit with $D(3)=\tfrac1{12}$ in place of $\tfrac14$, but that predicts $D(6)=\tfrac{158480}3$, so it is a coincidence.

So: the rule passes every test it can be given, the only independent model of the defects turns out to count other objects and fails on SU(2), and the bridge fails at every shift up to $\tfrac{25}4$. I read that as the bridge being off, or the flux classes needing other objects than twisted symplectic sheaves. From shift $\tfrac{13}2$ on the bridge has not been tested at all.

## 6. By script and by hand

By script (`scripts/self_dual_calibration.py`, 22 checks, standard library only): the known values; the model at charges 0 and 1 from finite-field counts of the chart, the closed forms and their limits; the Milnor fibre counts and the normal form identity; the quiver counts over $\mathbb F_2$, $\mathbb F_3$; the lists of numerical types; the bridge relation, the targets, and the $D(6)$ predictions, using yesterday's solver unchanged.

By hand: that the chart of section 1 is the right local model (taken from the repo's note, not rederived); the exact sequence and the charge formula of section 3; which bundles exist ($c_2=1$ impossible for SU(2), first bundles at charges 3 and 4 for the two classes); the globalisation in the type A check; the carry-over to flux classes in section 4. The model's charge 4 number was not computed.

## 7. The one next test

Count odd minus even at charge 6. From the numbers in hand the bridge fixes exactly one further quantity, and it is this one: at shift $\tfrac{13}2$ it predicts $D(6)=456{,}918$ with the rule's weights and $232{,}518$ with weight 1; at shift 7, $336{,}056$ and $159{,}608$ (at $\tfrac{27}4$, half-integers: $\tfrac{844025}2$ and $\tfrac{410729}2$). SP2 at charge 4 is not fixed by the bridge at these shifts, so counting it would test nothing. Only the difference is needed, so strata common to the two classes drop out, as the largest one did at charge 5. A match at either shift would be hard to get by accident; a miss at both leaves only shifts from $\tfrac{15}2$ up, where the bridge has too many free numbers to be tested by counts of this size, and at that point the bridge should be set aside as a constraint.
