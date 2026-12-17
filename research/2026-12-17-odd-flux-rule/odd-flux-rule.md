# How point defects in odd SO(5) flux should be counted

Status (17 Dec 2026): derived by hand, with scripts for the arithmetic, an SO(3) calibration, a finite-field check of the dictionary between the two pictures, and the bridge. No Lean. No existing repo file was changed.

Scripts and outputs: `collab/scratch/oddflux/` (in the repo: `research/2026-12-17-odd-flux-rule/scripts/`)
- `so3_calibration.py`: what the strict vector rule would give for SO(3) with odd flux, against the known answer.
- `dictionary_check.py`: brute force over $\mathbb F_3,\mathbb F_5,\mathbb F_7$ of the dictionary of section 4.
- `count_assembly.py`: Euler numbers, weights and the charge-4 totals.
- `bridge_oddflux.py`: the duality bridge with the new numbers (reuses `shift_scan.py`, read only).

Notation: $S$ is the K3 surface of the repo, $k=c_2(V)/2$ is the SO(5) charge of the rank-5 bundle $V$, an odd class is a flux $v$ with $\xi^2\equiv 2 \pmod 4$. "SP2" is $Sp(2)$.

## 1. Result

**Half-charge point defects should count zero.** They exist only because the repo's rule compactifies the odd-flux sector in the five-dimensional representation. In the four-dimensional (spinor) representation, which is the one that reproduces the known SO(3) answer on K3, every point defect carries a whole unit of charge. With that rule the odd-class number at charge 4 is **396** (324 if only limits of bundles are kept), so odd minus even is **90** (or 18). Neither is 3 or 16.

| rule for one odd class at charge 4 | $a_{\rm odd}(4)$ | minus $a_{\rm even}(4)=306$ |
|---|---:|---:|
| strict sheaves in the 5-dim representation (repo rule, charge-4 note) | $-5838$ | $-6144$ |
| bundles only | 276 | $-30$ |
| 4-dim representation, limits of bundles only | 324 | 18 |
| 4-dim representation, all semistable sheaves, weight 1 everywhere | 348 | 42 |
| 4-dim representation, all semistable sheaves, repo's weights | **396** | **90** |
| bridge prediction, shift $9/2$ | $1059/8$ | 3 |
| bridge prediction, shift $5$ (with even $=306$) | 322 | 16 |

Answers to the four questions of the brief.

1. *Is the repo's rule wrong for odd flux?* Yes, from charge $7/2$ on, that is wherever its strict rank-5 sheaves have point defects. Through charge 3 there are no defects, so the charge-3 value $\kappa=\tfrac14$ per odd class stands.
2. *Corrected rule.* Apply the repo's own SP2 rule (torsion-free sheaves with a symplectic form, strict isometries, Gómez–Sols test, flags $1,-\tfrac12,\tfrac38$, intrinsic Behrend weight) to **twisted** symplectic rank-4 sheaves $F$ whose Brauer class is the flux, with $V=\Lambda^2_0F$. Section 3.
3. *Corrected odd count at charge 4.* $276+24+2\cdot48=396$. Section 5.
4. *Odd minus even.* $396-306=90$; the conservative variant gives $18$. Shift $9/2$ wants 3, shift 5 wants 16. Section 6.

How sure.

- **High**: half-charge defects are artifacts and the five-dimensional rule is wrong for sheaves with point defects. Two independent reasons, one topological and one a calibration against a known answer (section 2).
- **Medium**: the corrected rule. It is the repo's zero-flux rule moved to twisted sheaves, and it is what works for SO(3). For SP2/SO5 on K3 there is no known answer to calibrate against, and the same rule in zero flux is the one that gives 2400 where the bridge at shift $9/2$ wants $119/4$.
- **Medium to low**: the number 396 itself. The list of objects ($276+48+24$) is solid. The two soft spots are the weight 2 at the 48 special points and whether the 24 sheaves that are not limits of bundles belong in the count. That is why the table shows 324 and 348 as well.
- In every variant the difference is neither 3 nor 16. Fixing the odd rule does not rescue shift $9/2$ or shift 5; the even-class number 306 already excluded them (charge-4 note, section 6).

## 2. Why the half-charge defects are artifacts

### 2.1 Charge is quantised in whole units

The generator of $\pi_3(SO(5))$ has $c_2=2$ in the vector representation and $c_2=1$ in the spinor representation (in the ADHM description, $k$ instantons of $SO(N)$ have a rank-$N$ bundle with $c_2=2k$). So when a family of SO(5) bundles degenerates, the charge that concentrates at a point is a whole number, and the rank-5 sheaf loses an **even** length there. A strict orthogonal sheaf with a single length-one defect (a "type (i)" point with one normal, charge $\tfrac12$) is not the limit of bundles even locally. The repo's own warning in `work/k3-main.md` section 6 (the value $15/4$ at charge $\tfrac12$ in zero flux) is the same effect.

### 2.2 SO(3) calibration

For SO(3) with odd flux on K3 the answer is known: at charge $\tfrac32+n$ the count is $e(\mathrm{Hilb}^{2n}(K3))=1,\,324,\,25650,\dots$ (Vafa–Witten; Yoshioka; Jiang–Kool). It is the Euler number of a smooth moduli space of **twisted rank-two sheaves**, the spinor representation of SO(3). This is also what `so5-sanity-check.md` used.

Now apply the repo's strict rule to SO(3) the way it is applied to SO(5), in the vector (rank 3) representation. Let $G_0$ be the rigid bundle, $c_2(G_0)=6$, charge $\tfrac32$. Because $G_0$ is stable, every finite-colength subsheaf $E\subset G_0$ passes the Gómez–Sols test. So the rule admits all of $\mathrm{Quot}(G_0,n)$ at charge $\tfrac32+\tfrac n4$ (`so3_calibration.py`):

| colength $n$ | charge | $e(\mathrm{Quot}(G_0,n))$ | known answer |
|---:|---:|---:|---:|
| 1 | $7/4$ | 72 | no such charge |
| 2 | $2$ | 2700 | no such charge |
| 4 | $5/2$ | 1412550 (plus 276 bundles) | 324 |

At $n=1$ the family is the smooth fourfold $\mathbb P(G_0)$ with trivial stabilisers, so its weight is $+1$ (taking the Quot chart as the local model, as the charge-4 note does) and the rule puts 72 at charge $7/4$. The known answer has nothing there. So the strict vector rule fails for SO(3) in exactly the way the charge-4 note saw for SO(5): fractional charges and huge defect families.

### 2.3 Where the true boundary sits

The known SO(3) number $324=276+48$ at charge $\tfrac52$ contains 48 non-locally-free twisted sheaves $S_0'=\ker(S_0\to k_p)$, each with weight $+1$. In the rank-3 picture such a sheaf is $\mathrm{Sym}^2 S_0'\cong\mathcal O\oplus\mathfrak m\oplus\mathfrak m^2\subset G_0$ locally, of colength $0+1+3=4$: one whole unit of charge, and a very special $\mathbb P^1$ of points inside the 16-dimensional $\mathrm{Quot}(G_0,4)$ over each $p$. The right count keeps these and nothing else. The vector rule keeps everything else as well.

## 3. The corrected rule

For a flux $v\neq0$ let $\alpha_v$ be its Brauer class. An SO(5) bundle with flux $v$ is $V=\Lambda^2_0F$ for an $\alpha_v$-twisted rank-4 bundle $F$ with a symplectic form with values in an (untwisted) line bundle. The charge-4 note already used this for bundles.

**Rule.** Count $\alpha_v$-twisted torsion-free rank-4 sheaves $F$ with a symplectic form that is nondegenerate off finitely many points, with strict isometries, the Gómez–Sols inequality $P(A)+P(A^\perp)\le P(F)$ for isotropic $A\subset F$, equality flags with coefficients $1,-\tfrac12,\tfrac38$, and the intrinsic Behrend weight, exactly as the repo does for SP2 in zero flux. The charge is $c_2(F)$, normalised so that the bundles have the charge $c_2(V)/2$.

What this changes and what it does not.

- A point defect is a colength-one subsheaf of a twisted symplectic bundle. It raises the charge by 1. Charges are integers in every sector, so assumption A2 of the bridge holds again.
- Zero flux: the liftable SO(5) sector is the SP2 sector $X$ by definition. The mismatch "$Y_1=-717/8$ against $X_1=0$" of `k3-main.md` section 6 was produced by half-charge defects and disappears.
- Charges up to 3, both kinds of flux: no defects, same objects, same flags (an isotropic line of $V$ is $\Lambda^2$ of a Lagrangian rank-2 subsheaf of $F$). Odd classes keep $\tfrac14$ at charge 3.
- Even classes at charge 4: no defects are possible (there is no even-class bundle of charge below 4), same three strata and flags, so **306 is unchanged**.
- Odd classes at charge 4: the defect strata $-5736-360-18$ of the charge-4 note are replaced by the strata of section 5.

## 4. Dictionary between the two pictures

Take the charge-3 odd bundle $F=S_0\otimes\mathbb C^2$ with form $\omega_0\otimes q$, where $S_0$ is the rigid twisted rank-two bundle and $q$ is the symmetric form on $\mathbb C^2$ with isotropic lines $N_1,N_2$. Then $V=\Lambda^2_0F=U\perp G_0$ with $U$ the trivial hyperbolic plane, $e_i=\Lambda^2(S_0\otimes N_i)$ its isotropic lines.

A whole-charge defect is $F'=\ker(\varphi:F\to k_p)$ with $\varphi=\omega(u,\cdot)$, $u\in\mathbb P(F_p)=\mathbb P^3$. In the vector picture it is the strict orthogonal sheaf
$$E_R=\{s\in V:\ s(p)\perp R\},\qquad R=R_u=u\wedge u^\perp\subset V_p,$$
of colength 2 with quotient $k_p^2$: the charge-4 note's type (iii), with a **totally isotropic** plane of normals. Checked by brute force over three finite fields (`dictionary_check.py`):

1. $u\mapsto R_u$ is a bijection from $\mathbb P^3$ to the totally isotropic planes of $V_p$ (there are $(q+1)(q^2+1)$ of each).
2. $R_u$ is spanned by the values at $p$ of $\Lambda^2F'$ inside $V$.
3. $e_i\in R_u \iff u\in S_{0,p}\otimes N_i \iff \varphi$ vanishes on $S_0\otimes N_i$.
4. The vector Gómez–Sols test for $E_{R_u}$ (the charge-4 note's $d(\ell_i)+d(\ell_i^\perp)\ge2$) holds exactly when the spinor test for $F'$ holds, namely when $\varphi$ is nonzero on both $S_0\otimes N_i$. There is never equality: the sum is 1 or 3.
5. The semistable $u$ have class $(L+1)^2(L-1)$; those with $u$ decomposable (rank-one $\varphi$) have class $(L+1)(L-1)$.

So in the vector picture the physical defects are the type (iii) points with totally isotropic $R$. Types (i) and (ii), type (iii) with any other plane, and every single (half-charge) defect have no counterpart and count zero.

For a rank-one $\varphi=\varphi_0\otimes\lambda$ one gets $F'=S_0\oplus S_0'$ and $E_R=\mathcal O\perp S_0\otimes S_0'$. These are the "48 points" of the charge-4 note, section 5.4.

## 5. Odd class at charge 4 in the corrected rule

### 5.1 The objects

Let $v_0$ be the Mukai vector of $S_0$ ($v_0^2=-2$) and $v_-=v_0-\mathrm{pt}$, so $v_-^2=2$ and $\langle v_0,v_-\rangle=0$. A semistable twisted symplectic sheaf $F$ of charge 4 has a slope-semistable symplectic hull $F^{**}$ of charge 4 or 3 (there is nothing below 3).

- $F$ locally free. Its stable factors have rank 2 (there are no twisted sheaves of odd rank) and classes $v_0$, $v_-$, since a stable rank-4 bundle of class $w=v_0+v_-$ does not exist: $w^2=0$, $w$ is primitive, and the K3 surface of stable sheaves of class $w$ consists of the non-locally-free sheaves $F'_p$ below. By section 3 of the charge-4 note the only symplectic bundles are $F=S_0\oplus S_-$ with $S_-$ locally free in the fourfold $M_{10}$ of class $v_-$, $e(M_{10})=324$. The non-locally-free points of $M_{10}$ are $\mathbb P(S_0)$, $e=48$. So there are $324-48=276$ bundles.
- $F$ not locally free. Then $F^{**}=S_0\otimes\mathbb C^2$ and $F=F'=\ker\varphi$ as in section 4, with $\varphi=(\varphi_1,\varphi_2)$, $\varphi_i\in S_{0,p}^*$ the restrictions to $S_0\otimes N_i$.

### 5.2 Stability, flags, symmetry

Isotropic subsheaves of the same slope as $F'$ are contained in $S_0\otimes N_i$, and $A_i=F'\cap(S_0\otimes N_i)$ is its own orthogonal in $F'$. The test $2P(A_i)\le P(F')=2P(S_0)-1$ says: **both $\varphi_i\neq0$**. Equality is impossible by parity, so there are no flags, here or on the bundles $S_0\oplus S_-$.

Modulo the torus of $O(2)$ the semistable $\varphi$ over $p$ form $\mathbb P^1\times\mathbb P^1\ni([\varphi_1],[\varphi_2])$, and the reflection swaps the factors. So the defects form
$$\bar B=\text{relative }\mathrm{Sym}^2\text{ of }\mathbb P(S_0^*)\to S,\qquad\text{a }\mathbb P^2\text{-bundle},\quad e(\bar B)=72 .$$
The diagonal $\Delta=\{[\varphi_1]=[\varphi_2]\}$, $e=48$, is the locus of rank-one $\varphi$, that is $F'=S_0\oplus S_0'$: this is exactly $\bar B\cap M_{10}$. Stabilisers are $\mu_2$ on $B^\circ=\bar B\setminus\Delta$ and $\mu_2\times\mu_2$ on $\Delta$ and on the bundles, so they contribute a factor 1.

On $B^\circ$ ($e=24$, fibre $\mathbb P^2$ minus a conic) the underlying sheaf is $F'_p$, the stable sheaf of class $w$ attached to $p$, and the point of the fibre is the choice of symplectic form. $S_0$ is not a subsheaf of $F'_p$, so these are **not limits of bundles**. (The same happens for SU(2) at charge 2, where the whole count 30 comes from sheaves $I_p\oplus I_q$ that are not limits of bundles.)

### 5.3 Weights

All points have finite stabiliser, so the Higgs stack is the sheaf stack and the weight is the Behrend function of its germ.

- Bundles $S_0\oplus S_-$: $T^1=H^1(\mathrm{ad}\,S_-)$, smooth of dimension 4, weight $+1$.
- $B^\circ$: $T^1$ has dimension $2$ (moving $F'_p$ in its K3 surface) $+\,2$ (the form: $\mathrm{Hom}(\Lambda^2F'_p,L)/\mathrm{End}(F'_p)$ has dimension $3-1$). This equals $\dim B^\circ$, so the stack is smooth there, weight $+1$.
- $\Delta$, at $F'=S_0\oplus S_0'$. Here $\mathrm{Ext}^1(F',F')=\mathrm{Ext}^1(S_0',S_0')\oplus\mathrm{Ext}^1(S_0,S_0')\oplus\mathrm{Ext}^1(S_0',S_0)$ has dimension $4+1+1$.
  - The class $\eta_2\in\mathrm{Ext}^1(S_0',S_0)$ does not carry the symplectic form: its obstruction $\tilde\omega_0\circ\eta_2\in\mathrm{Ext}^1(S_0',S_0)$ is nonzero. (This is the charge-4 note's remark that the non-split extension has a symmetric form.) The class $\eta_1\in\mathrm{Ext}^1(S_0,S_0')$ does carry it, because $\iota\circ\eta_1\in\mathrm{Ext}^1(S_0,S_0)=0$ for the inclusion $\iota:S_0'\subset S_0$; it is the direction of $\bar B$. Also $\mathrm{Hom}(\Lambda^2F',L)/\mathrm{End}(F')=0$. So $T^1=\mathrm{Ext}^1(S_0',S_0')\oplus\mathbb C\eta_1$ has dimension 5.
  - The two branches $M_{10}=\{x=0\}$ and $\bar B=\{y=0\}$ are smooth of dimension 4 and meet in $\Delta$ of dimension 3, so they are transversal in $T^1$. Here $x$ is the $\eta_1$ coordinate and $y$ is the coordinate of $\mathrm{Ext}^1(S_0',S_0')$ transversal to $\mathbb P(S_0)\subset M_{10}$.
  - The quadratic obstruction is $\theta\circ\eta_1\in\mathrm{Ext}^2(S_0,S_0')\cong\mathbb C$ for $\theta\in\mathrm{Ext}^1(S_0',S_0')$. It is $c\,xy$ with $c\neq0$ exactly when the Brill–Noether divisor $\{\mathrm{Hom}(S_-,S_0)\neq0\}=m\,\mathbb P(S_0)$ has multiplicity $m=1$. Its class is $\theta(v_0)$, of Beauville–Bogomolov square $v_0^2=-2$, and the form is even, so $m^2q(D)=-2$ forces $m=1$.
  - A germ in $\mathbb C^5$ whose reduction is $\{xy=0\}$ and whose ideal has a nonzero quadratic term is exactly $\{xy=0\}\times\mathbb C^3$, a reduced hypersurface.
  - The repo's recipe for a reduced complete intersection (`k3-main.md` section 4.2: the normal cone is a vector bundle, so the weight is the signed sum of the Euler obstructions of the components) gives $(-1)^4(1+1)=$ **weight 2**.

### 5.4 Assembly

$$a_{\rm odd}(4)=\underbrace{276}_{\text{bundles}}+\underbrace{24}_{B^\circ}+\underbrace{2\cdot48}_{\Delta}=396,\qquad a_{\rm odd}(4)-a_{\rm even}(4)=396-306=90 .$$

Variants: weight 1 on $\Delta$ gives $348$ (difference 42); dropping $B^\circ$, so that only the closure $M_{10}$ of the bundles is counted, gives $e(M_{10})=324$ (difference 18). The last one is the direct analogue of the SO(3) answer and is the pointer at the end of the charge-4 note.

## 6. Comparison with 3 and 16, and the bridge

`bridge_oddflux.py`, exact, with the repo data through charge 3 and $a_{\rm even}(4)=306$:

| shift | bridge | with odd $=396$ (348, 324) |
|---|---|---|
| $9/2$ | odd$-$even $=3$, even $=1035/8$ | inconsistent already on 306 |
| $5$ | odd$-$even $=16$, odd $=322$, $X_3=9943$ | inconsistent |
| $11/2$ | charge-4 numbers are free inputs | consistent with $X_3=2400$; then nothing is free: $X_4=22240257/32$, even(5) $=18105/2$, odd(5) $=11215$ (10639, 10351) |
| $6$ | free inputs | consistent, one parameter left |

So the corrected odd count does not bring the test back to 3 or 16. The nearest miss is the conservative variant, $324$ against the $322$ that shift 5 wants, but shift 5 also needs $X_3=9943$ instead of 2400. What survives is what the charge-4 note found: with 306 and 2400 the shift has to be at least $11/2$, and there the charge-4 difference is an input, not a test. At shift $11/2$ the next testable number is the even class at charge 5, $18105/2$, which does not depend on the odd count.

## 7. Derived, checked, assumed, not done

Checked by script
- the SO(3) numbers of section 2.2;
- the dictionary of section 4 (five statements, three finite fields);
- the Mukai pairings, Euler numbers and totals of section 5;
- all bridge statements of section 6.

Derived by hand, not machine-checked
- the list of semistable twisted symplectic sheaves at charge 4 (section 5.1) and the absence of flags;
- the tangent spaces and the normal-crossing germ at $\Delta$ (section 5.3), hence the weight 2;
- that $B^\circ$ is smooth and not in the closure of the bundles.

Assumed
- the charge-4 note's classification of odd bundles (276) and its even-class number 306;
- that the intrinsic Behrend function of the classical stack of symplectic sheaves is the right weight at a point where that stack is not a critical locus. The normal crossing $\{xy=0\}$ is not one, and the symplectic-sheaf problem has extra obstruction spaces at defect points. This is the repo's modelling choice, inherited here, and it is the main reason the weight 2 is soft;
- that sheaves which are not limits of bundles are counted, as the repo's zero-flux rule does.

Not done
- a calibration of the weight at $\Delta$ against anything independent. A model with a symmetric obstruction theory (for example self-dual complexes as in Bu, the repo's "second model") could give a different weight there;
- charge 5;
- the one even class with trivial Brauer class, treated like the others as in the charge-4 note.

## 8. References

- C. Vafa, E. Witten, *A strong coupling test of S-duality*, hep-th/9408074 (SO(3) on K3 with flux).
- K. Yoshioka, *Moduli spaces of twisted sheaves on a projective variety*, math/0411538.
- Y. Jiang, M. Kool, *Twisted sheaves and SU(r)/Z_r Vafa–Witten theory*, arXiv:2006.10368.
- T. Gómez, I. Sols, *Stable tensors and moduli space of orthogonal sheaves*, math/0103150.
- Y. Tanaka, R. Thomas, *Vafa–Witten invariants for projective surfaces II*, arXiv:1702.08488.
- K. Behrend, *Donaldson–Thomas type invariants via microlocal geometry*, math/0507523.
- K. O'Grady; K. Yoshioka: the Mukai isometry $\theta:v^\perp\to H^2(M_v,\mathbb Z)$ for moduli of (twisted) sheaves on K3.
- This repo: `work/k3-main.md`; `research/2026-12-16-shift-and-flux/charge4-flux-count.md`, `so5-sanity-check.md`, `shift-derivation.md`, `sp2-zeros-check.md`.
