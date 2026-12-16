# Charge 4: odd minus even flux count for SO(5) on K3

Status: computed by hand, with scripts for the exact arithmetic and for the point counts. No Lean. Nothing in the repo was changed.

Scripts and outputs: `collab/scratch/charge4/`
- `flux_lattice.py` (+ `.out.txt`): the mod-2 lattice counts, the Gauss sums, and $\kappa$.
- `charge4_count.py` (+ `.out.txt`): the charge-4 strata, checked by brute force over $\mathbb F_2,\mathbb F_3,\mathbb F_5$, and the assembly.
- `bridge_with_306.py` (+ `.out.txt`): what the duality bridge says once the even-class number is put in. It reuses the `Bridge` class of `collab/scratch/shift/shift_scan.py` read only.

## 1. Result

The number is **neither 3 nor 16**.

Per flux class, in the repo's counting rule at charge 4 ($c_2(V)=8$):

$$a_{\text{even}}(4)=276+24+6=306,$$

$$a_{\text{odd}}(4)=\underbrace{276}_{\text{bundles}}\;\underbrace{-\,5736-360-18}_{\text{sheaves with point defects}}\;=\;-5838 ,$$

$$a_{\text{odd}}(4)-a_{\text{even}}(4)=-6144+48\,(w+2),\qquad\text{bundles only: }276-306=-30 .$$

Here $w$ is the one weight I could not pin down (48 special points, section 5.4); $w=-2$ is the value the chart used everywhere else would give.

What this does to the shift question (section 6):

- The even class has no defects at all at charge 4, so 306 is the clean number. Shift $9/2$ predicts $1035/8$ for it. **306 does not fit shift 9/2**, with or without the odd number.
- At shift 5 the bridge gives $X_3 = 32\,a_{\text{even}}(4)+151$. With 306 that is $X_3=9943$, **not 2400**. Shift 5 also needs $a_{\text{odd}}(4)=322$.
- From shift $11/2$ up, 306 and $X_3=2400$ are compatible, because charge-4 flux counts are free inputs there.

Which assumption breaks: the test assumed the repo rule would return a charge-4 difference of 3 or 16. It does not, for two separate reasons.

1. In the odd class the rule's strict sheaves include pairs of half-charge point defects. They already exist at charge $7/2$, so the integer-charge assumption A2 of the bridge fails for that compactification, and they dominate the charge-4 count with weight $-1$ on an 11-dimensional family. This is the same effect as the repo's own vector-model numbers $Y_1=-717/8$ and the charge-$1/2$ value $15/4$.
2. Independently of defects, the even-class number 306 matches neither bridge prediction ($1035/8$ at $9/2$, $2249/32$ at 5 with $X_3=2400$).

Charge 5 was asked for later. It is not within reach by this method: it needs chains of three and four defects and bundle moduli of dimension 6 and 8. Not done.

## 2. What the lattice gives and what it does not

The mod-2 lattice $H^2(K3,\mathbb Z/2)=(U^3\oplus E_8^2)/2$ with $q_2(v)=\xi^2/2 \bmod 2$ gives only the **number of classes** of each kind:

$$n_{\text{even}}=2^{21}+2^{10}-1=2098175,\qquad n_{\text{odd}}=2^{21}-2^{10}=2096128,$$

$$\sum_{v}(-1)^{q_2(v)+u\cdot v}=2^{11}(-1)^{q_2(u)} .$$

Both are reproduced exactly by `flux_lattice.py`. The count **per class** at a given charge is not lattice data. It needs the moduli of bundles with that flux and the repo's weighting (flags with coefficients $1,-\tfrac12,\tfrac38$, intrinsic Behrend function, $[B\mu_2]=1$, $[BO_2]=L/(L^2-1)$, limit $L\to1$).

Method check at charge 3 (repo, section 5 of `work/k3-main.md`):

$$\kappa=\lim_{L\to1}\left[\frac{L^2}{L^2-1}-\frac{L}{2(L-1)}\right]=\frac14,\qquad \kappa\,n_{\text{odd}}=524032 .$$

Reproduced.

## 3. Which bundles exist at charge 4

Write $k=c_2(V)/2$, so charge 4 is $c_2(V)=8$. Riemann-Roch gives $\chi(V)=10-c_2(V)=2$, so $h^0(V)\ge1$: there is always a section.

**Section not isotropic.** Then $V=\mathcal O\perp W$ with $W=S_+\otimes S_-$, where $S_\pm$ are twisted rank-two bundles with the same flux and adjoint bundles $G_\pm$,

$$c_2(V)=\tfrac12\big(c_2(G_+)+c_2(G_-)\big),\qquad \dim M(G)=c_2(G)-6,\qquad c_2(G)\equiv-\xi^2 \pmod 4 .$$

So $c_2(G_+)+c_2(G_-)=16$ with

- even class: $c_2(G)\in\{8,12,\dots\}$, so $(8,8)$. Each $G_\pm$ moves in a K3-type surface $M$, $e(M)=24$.
- odd class: $c_2(G)\in\{6,10,\dots\}$, so $(6,10)$. $S_0$ rigid, $S_-$ in a fourfold $M_{10}$ deformation equivalent to $\mathrm{Hilb}^2$, $e(M_{10})=324$.

The same bookkeeping at charge 3 gives $(6,6)$ in the odd class, i.e. $\mathcal O^2\perp G_{\text{rigid}}$, and nothing in the even class. That is the repo's charge-3 statement.

**Section isotropic.** In spinor language $V=\Lambda^2_0F$, the section is a nilpotent self-adjoint $\varphi$ of the twisted symplectic rank-four $F$, $N=\ker\varphi$ is a Lagrangian twisted rank-two bundle and $F$ is an extension of $N_1\subset N$ by $N$.

- even class: $N_1=N$, $F=F_e$ with $e\in H^1(G)=T_NM$. Non-split ones are parametrised by $\mathbb P(T_M)$, $e=48$; the split one is $\mathcal O^2\perp G$.
- odd class: $N=S_0$, $N_1=S_0'\subset S_0$ of colength one, and $\mathrm{Ext}^1(S_0',S_0)=\mathbb C$. The unique non-split extension is locally free but its form is symmetric, not symplectic (its only non-scalar endomorphism has rank one at the point). So there is **no** new odd bundle here.

## 4. Even class: 306

Three strata, all with intrinsic weight $+1$.

| stratum | objects | symmetry | flags | contribution |
|---|---|---|---|---|
| $\mathcal O\perp S_+\otimes S_-$, $G_+\not\cong G_-$ | $(M\times M\setminus\Delta)/S_2$, $e=276$ | $\mu_2$ | none | $276$ |
| non-split $V_e$ | $\mathbb P(T_M)$, $e=48$ | trivial | one isotropic line | $48\,(1-\tfrac12)=24$ |
| $\mathcal O^2\perp G$ | $M$, $e=24$ | $O_2$ | two lines, as at charge 3 | $24\cdot\tfrac14=6$ |

$$a_{\text{even}}(4)=\frac{24^2-24}{2}+\frac{48}{2}+\frac{24}{4}=306 .$$

Near the diagonal the local model is $[\mathrm{Crit}(z\,\omega(x,y))/O_2]\times T$; the Milnor fibres have Euler number 0, so the Behrend weights stay $+1$. No point defects are possible: a defect would need an even-class bundle of charge below 4, and there is none.

Robustness: whatever weights one puts on the two diagonal strata, $a_{\text{even}}(4)=276+24a+48b$. For $1035/8$ one needs $a+2b=-391/64$, for $2249/32$ one needs $a+2b=-6583/768$. Neither is possible with the rule's weights, whose denominators divide 8.

## 5. Odd class

### 5.1 Bundles: 276

$V=\mathcal O\perp S_0\otimes S_-$ with $S_-$ locally free. The non-locally-free $S_-$ are the kernels $S_0\to k_p$, a $\mathbb P^1$-bundle $\mathbb P(S_0)\to S$ with $e=48$. Symmetry $\mu_2$, no flags, weight $+1$:

$$324-48=276 .$$

### 5.2 Sheaves with point defects (strict vector rule)

The rule's strict orthogonal sheaves with $E^{**}=\mathcal O^2\perp G_{\text{rigid}}$ and $c_2=8$ are the points of a Quot scheme of length-two quotients $Q$ (dimension 12) modulo $O_2$. Write $V_p=U\oplus G_p$ with $U=\langle e_1,e_2\rangle$ hyperbolic, $\ell_i=\langle e_i\rangle$.

- type (i): $Q=k_p\oplus k_q$, normals $a\in\mathbb P(V_p)$, $b\in\mathbb P(V_q)$;
- type (ii): $Q=\mathcal O_Z$ curvilinear, $a+\varepsilon b$;
- type (iii): $Q=k_p^2$, a plane $R\subset V_p$.

Semistability (Gómez-Sols, as in the repo), with $d(L)$ the length of the image of $L$ in $Q$:

$$d(\ell_i)+d(\ell_i^\perp)\ \ge\ 2\quad(i=1,2),\qquad\text{equality}\iff \ell_i\ \text{is an equality flag}.$$

Each single defect carries half a unit of charge. That is why this compactification already has odd-class sheaves at charge $7/2$.

The classes of the semistable strata as polynomials in $L$ are built in `charge4_count.py` and agree with brute-force point counts over $\mathbb F_2,\mathbb F_3,\mathbb F_5$ (six counts each). Euler numbers of the $\mathbb C^*$-quotients of the non-fixed parts (derivative at $L=1$):

| | type (i) | type (ii) | type (iii) |
|---|---|---|---|
| objects | 58 | 15 | 21 |
| with $\ell_1$ an equality flag | 26 | 7 | 9 |
| reflection-fixed points | 8 | 1 | 3 |

### 5.3 Weights and assembly

Bases: $e\big((S^2\setminus\Delta)/S_2\big)=276$, $e(\mathbb P(T_S))=48$, $e(S)=24$.

- Cyclic points (types i, ii) off the torus-fixed locus: the stack is smooth of dimension 11, weight $-1$.
- Type (iii) off the fixed locus: a Segre-cone point of Quot, weight $-2$.
- Torus-fixed points: the $z\neq0$ loci cancel between objects and flags; smooth fixed points at $z=0$ have weight 0; the vertex $R=U_p$ has weight $-3$ and symmetry factor $\tfrac14$.

$$A=-\Big[\,276\cdot\tfrac{58+8}{2}+48\cdot\tfrac{15+1}{2}\;-\;\tfrac12\big(276\cdot26+48\cdot7\big)\Big]=-(9492-3756)=-5736,$$

$$B=-2\Big[\,24\cdot\tfrac{21+3}{2}-\tfrac12\cdot24\cdot9\Big]=-2\,(288-108)=-360,\qquad C=\tfrac{24}{4}\cdot(-3)=-18 .$$

$$a_{\text{odd}}(4)=276-5736-360-18=-5838,\qquad a_{\text{odd}}(4)-a_{\text{even}}(4)=-6144 .$$

($-6144=-10\chi^2-16\chi$ at $\chi=24$. That it equals $-256\cdot24$ is a coincidence.)

### 5.4 The 48 points I could not weigh

The planes $R$ of type (iii) that are the limits of the bundle family (the sheaves $\mathcal O\perp S_0\otimes S_0'$) form a locus with $e=48$ after the $O_2$ quotient. There the Quot chart is not the whole deformation space, because the family of bundles also passes through. I used $-2$ as for the other type (iii) points. With an unknown weight $w$:

$$a_{\text{odd}}(4)-a_{\text{even}}(4)=-6144+48\,(w+2).$$

No value of $w$ of ordinary size brings this to 3 or 16.

## 6. What the bridge says with 306 put in

`bridge_with_306.py`, exact, with the repo data through charge 3 (odd $0,0,0,\tfrac14$; even $0,0,0,0$; $X_0,X_1,X_2$):

| shift | bridge prediction for $a_{\text{even}}(4)$ | with $a_{\text{even}}(4)=306$ |
|---|---|---|
| $9/2$ | $1035/8$ (no freedom left) | inconsistent |
| $5$ | free, tied to $X_3$ by $X_3=32\,a_{\text{even}}(4)+151$ | $X_3=9943$, $a_{\text{odd}}(4)=322$, difference 16; $X_3=2400$ inconsistent |
| $11/2$ | free | consistent with $X_3=2400$; one parameter left |
| $6$ | free | consistent with $X_3=2400$; two parameters left |

So if the even-class number is right, shift $9/2$ fails on the even class alone, shift 5 needs $X_3=9943$, and 2400 survives only from $11/2$ up.

A pointer, **not derived**: at shift 5 the bridge wants $a_{\text{odd}}(4)=322=276+46$. If the odd class is compactified by twisted sheaves instead of strict vector sheaves, the only boundary is the 48 points of section 5.4, and counting each as $+1$ gives $276+48=324$ and a difference of 18. That is close to 16 and far from 3, but I have not worked out the weight at those points in that model, so this is only a place to look.

## 7. Derived, checked, assumed, not done

Checked by script
- lattice counts, Gauss sums, $\kappa=\tfrac14$, the charge-3 total 524032;
- the six stratum classes, against the definition of $d(L)$ over three finite fields; they vanish at $L=1$ as a free $\mathbb C^*$ action requires;
- all bridge statements of section 6 (exact linear algebra).

Derived by hand, not machine-checked
- the list of bundles in section 3, including the absence of extra odd bundles;
- the even-class strata and their weights (306);
- the Behrend weights $-1,-2,0,-3$ of section 5.3 and the reflection-fixed counts $8,1,3$.

Assumed
- the Quot chart is the full local model at cyclic defect points, as in the repo's own charge-1 analysis in `work/duality-investigation.md`;
- all even classes behave alike, including the one class $v\equiv H$ with trivial Brauer class.

Not done
- the weight $w$ at the 48 points;
- the odd class in a twisted-sheaf compactification;
- charge 5.
