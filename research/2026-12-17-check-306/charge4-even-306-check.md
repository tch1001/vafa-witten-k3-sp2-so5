# Script check of the even-class count at charge 4: 306 holds

**Result.** Under the repo's counting rule the charge-4 count for one even SO(5) flux class is $a_{\text{even}}(4)=276+24+6=306$: each of the three terms is reproduced independently by script, nothing is dropped or double counted, and so the rule's numbers do not fit shift $9/2$ (which needs $1035/8$), fit shift $5$ only with $X_3=9943$ instead of $2400$, and can stand next to $2400$ only from shift $11/2$ up, where the duality bridge no longer predicts charge 4.

Date: 2026-12-17. Scripts: `even306_check.py`, `odd5838_check.py`, `bridge_306.py` (standard library, exact arithmetic, 56 + 25 + 8 checks, all pass). This note checks section 4 of `charge4-flux-count.md` (Dec 16), where 306 was derived by hand.

## 1. The three terms

$M$ is the surface of stable twisted rank-two bundles with $c_2(G)=8$, a K3-type surface with $e(M)=24$.

| stratum | objects | symmetry | flags | rule's contribution | status |
|---|---|---|---|---|---|
| stable $\mathcal O\perp S_+\otimes S_-$, $G_+\not\cong G_-$ | unordered pairs of points of $M$, $e=276$ | $\mu_2$ | none | $276$ | confirmed |
| non-split extensions $V_e$ | $\mathbb P(T_M)$, $e=48$ | trivial | exactly one | $48\,(1-\tfrac12)=24$ | confirmed |
| split $\mathcal O^2\perp G$ | $M$, $e=24$ | $O_2$, Higgs line $\mathfrak{so}_2$ | two | $24\cdot\tfrac14=6$ | confirmed |

In closed form, for a surface with Euler number $e$:

$$a_{\text{even}}(4)=\frac{e(e-1)}{2}+\frac54\,e,\qquad e=24:\ 276+30=306 .$$

The $\tfrac54$ per point of $M$ is $\tfrac12\cdot 2+\tfrac14$: a $\mathbb P^1$ of non-split extensions with weight $\tfrac12$ each, and the split bundle with $\lim_{L\to1}\big[\tfrac{L^2}{L^2-1}-\tfrac{L}{2(L-1)}\big]=\tfrac14$, the same $\kappa=\tfrac14$ as the repo's charge-3 odd bundle.

## 2. How each term was rebuilt

Nothing from the Dec 16 script is reused. `even306_check.py` counts two explicit models of the moduli stack near the diagonal by brute force over $\mathbb F_p$, as groupoids: both forms of the symmetry group (hyperbolic and anisotropic plane), every object weighted by $1/|\mathrm{Aut}|$. That is the point count that matches the repo's conventions $[B\mu_2]=1$, $[BO_2]=L/(L^2-1)$.

**A. Which bundles occur (enumeration).** $\chi(V)=2$, so there is always a section. With $c_2(G_+)+c_2(G_-)=16$, $c_2(G)\equiv0\bmod4$ and $c_2(G)\ge6$, the only splitting type is $(8,8)$; the only extension type is $(8,\text{colength }0)$. There is no even-class bundle with $c_2=0,2,4,6$, so no sheaves with point defects can occur in the even class at charge 4. The same enumeration returns the repo's charge-3 statement and the odd-class types $(6,10)$, $(6,\text{colength }1)$. For the one even class with trivial Brauer class the Mukai vector is $(2,H,1)$ on a quartic, primitive of square 0, so $M$ is a K3 surface.

**B. Model 1, bundle side.** At $\mathcal O^2\perp G$: $P$ = the plane of sections with its quadratic form, $T=H^1(G)=T_GM$ with Mukai's symplectic form. Deformations $x=p_1\otimes t_1+p_2\otimes t_2$, Higgs field $z\in\mathfrak{so}(P)$, potential $f=z\,(p_1\wedge p_2)$, stack $[\mathrm{Crit}(f)/O(P)]\times T$. Brute force for $p=3,5,7,11,13$:

| per point $G$ of $M$ | mass $F_0$ | flag mass $F_1$ | stabiliser | Hessian rank |
|---|---|---|---|---|
| stable (pairs with centre $G$) | $q^2-1$ | $0$ | order 2 | 2 |
| non-split | $q+1$ | $q+1$ | trivial | 2 |
| split | $q^2/(q^2-1)$ | $q/(q-1)$ | $SO(P)$ on the Higgs line, $O(P)$ at the origin | 4, 0 |

The closed forms are fitted from $p=3,5,7,11$ and predict the independent count at $p=13$. Stabilisers are computed element by element for $p\le7$.

**Behrend weights.** Stable, non-split and Higgs-line points are Morse-Bott with even Hessian rank, so $\nu=+1$. At the origin the Milnor fibre $\{z\,(p_1\wedge p_2)=1\}$ has $q^4-q^3-q^2+q$ points (counted for $p=2,\dots,13$), Euler number 0, so $\nu=+1$ there as well. All weights are $+1$, as the Dec 16 note said.

**C. Model 2, spinor side.** A rank-two quadratic space $U$, commuting self-adjoint $A,B$ (the two coordinates of the points of $M$), a skew Higgs field $\Phi$ commuting with both, flags = invariant isotropic lines. This is global on the affine plane, so it also sees pairs of distinct points. For $p=3,5,7$: each pair of distinct points, rational or conjugate, has mass exactly 1 and no flag ($p^4-p^2$ in all); the non-split and split strata agree with model 1 point for point, masses and flags.

**D. Calibration.** The same code with $SL_2$ in place of $O_2$ is the strict Sp(1) problem at charge two. It returns $0+24+6=30$, the repo's and Vafa-Witten's value.

**E. Assembly.** With the point-count polynomial $q^2+22q+1$ of a K3-type surface: rational pairs 276, conjugate pairs 0 at $q=1$, so $276$; $48\cdot\tfrac12=24$; $24\cdot\tfrac14=6$.

## 3. Dropped or double counted? Audit

- Pairs are unordered and counted once: swapping $G_+,G_-$ is an isomorphism of $SO(5)$ bundles (model 2 shows mass 1 per unordered pair).
- The diagonal is not counted inside the 276. It is replaced by the two diagonal strata, which are disjoint from each other and from the pairs (three orbit types in model 1, exhausting the critical locus).
- Each non-split extension has exactly one equality flag, never zero or two (checked on every point). Stable pairs have none.
- The split bundle's two flags exist only in the hyperbolic form; the anisotropic form contributes objects but no flags. Leaving out the anisotropic form would change $[BO_2]$ and is the easiest way to get this term wrong; with it the term is $\tfrac14$.
- No two-step flags enter: the symmetry has rank one.
- No defect sheaves: see A.

No term changes. The corrected number is the same number, 306.

## 4. What the scripts do not prove

- That the moduli stack near the diagonal is the quadratic model $[\mathrm{Crit}(z\,\omega)/O_2]\times T$. This is the same hand derivation the repo uses for $\kappa=\tfrac14$ at charge 3. Model 2 is a second hand derivation, and the two agree by machine.
- That all even classes behave alike. The Mukai-vector check is for the class with trivial Brauer class only.
- Generic polarisation, so that no twisted rank-two bundle is strictly slope-semistable.

**Convention sensitivity.** Every even-class bundle at charge 4 is reducible, and the only place a convention enters is the residual $\mu_2$ of the 276 pairs. The rule counts $[B\mu_2]=1$. For comparison only:

| way of counting | $a_{\text{even}}(4)$ |
|---|---|
| repo rule | 306 |
| pairs weighted $\tfrac12$ (orbifold count), diagonal as in the rule | 168 |
| coarse $\mathrm{Sym}^2M$ | 300 |
| $\mathrm{Hilb}^2M$ | 324 |

None equals $1035/8=129.375$ or $2249/32\approx70.28$. Even the orbifold count of the generic stratum alone, 138, is already above what shift $9/2$ allows. An unexplained observation: $1035/8=276\cdot\tfrac{15}{32}$ exactly.

## 5. What it means for the shift

`bridge_306.py` (the Dec 16 bridge code, repo data through charge 3):

| shift | what the bridge says about $a_{\text{even}}(4)$ | with 306 |
|---|---|---|
| $9/2$ | fixed: $732X_0+72X_1+2X_2+12\,a_{\text{even}}(3)=1035/8$ | inconsistent |
| $5$ | tied to charge 3: $X_3=32\,a_{\text{even}}(4)+151$ | $X_3=9943$, $a_{\text{odd}}(4)=322$; with $X_3=2400$ inconsistent ($2400$ needs $2249/32$) |
| $11/2$ | free | consistent with $2400$, one free number left |
| $6$ | free | consistent with $2400$, two free numbers left |

Two points are new.

1. At shift $9/2$ the even charge-4 number depends only on $X_0,X_1,X_2$. It does not involve $\kappa$, the odd class or the disputed $X_3$. So this is a second clash between the rule and shift $9/2$, independent of $2400$ versus $119/4$, and it sits in a sector with honest bundles only.
2. Shift $5$ is not rescued either: it would need $X_3=9943$.

So with the rule as it stands, duality through this bridge survives only for $s\ge 11/2$, where charge 4 is an input and tests nothing. If the shift is $9/2$, then the rule's even-class count is not what duality sees, or one of the bridge assumptions fails.

## 6. Odd class: how far the script reaches

`odd5838_check.py` counts the defect strata of section 5 of the Dec 16 note as groupoids over $\mathbb F_3,\mathbb F_5$ (and $\mathbb F_7$ for types (i) and (iii)), both forms of $O_2$, from the definition of $d(L)$, with arithmetic in $\mathbb F_{p^2}$ for the anisotropic form.

| | type (i) | type (ii) | type (iii) | status |
|---|---|---|---|---|
| torus quotient | 58 | 15 | 21 | confirmed by independent code |
| with an equality flag | 26 | 7 | 9 | confirmed by independent code |
| reflection-fixed | 8 | 1 | 3 | by hand on Dec 16, machine-checked now |

The reflection-fixed numbers come out of the anisotropic form: there everything is semistable and the counts are $[\mathbb P^4]^2-[\mathbb P^2]^2$, $q^4[\mathbb P^4]-q^2[\mathbb P^2]$, $[\mathrm{Gr}(2,5)]-[\mathbb P^2]-1$, with values $16,2,6$ at $q=1$, twice $8,1,3$.

With the weights $-1$ and $-2$ this gives $A=-5736$ and $B=-360$, and with the note's $276$ and $C=-18$ the total $276-5736-360-18=-5838$. The arithmetic is right. The weight $-1$ (smooth points of Quot) and $-2$ (Euler obstruction $6-4=2$ of the Segre cone) are consistent if the Quot chart is the whole local model.

Not reached by script: the bundle count $324-48=276$, the fixed-point term $C=-18$, the weight at the 48 limit points, and whether the Quot chart is the whole local model. Those are the subject of the two sibling tasks (odd flux counting rule, weight at the 48 points).

## 7. Files

- `even306_check.py`, `even306_check.out.txt`: sections 1 to 4.
- `bridge_306.py`, `bridge_306.out.txt`: section 5. Needs `shift_scan.py` from the Dec 16 scripts, read only.
- `odd5838_check.py`, `odd5838_check.out.txt`: section 6.

Run each with `python3 -I <script>`. Runtimes: 2 s, a few seconds, about 45 s.
