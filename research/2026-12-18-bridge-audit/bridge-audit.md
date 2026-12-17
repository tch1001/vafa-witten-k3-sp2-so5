# Audit of the SP2 to SO5 bridge

Dec 18, 2026. Scripts and outputs: `research/2026-12-18-bridge-audit/` in the repo.
Counts used: the weight 1 column of `charge6-count.md` (odd class 1/4, 348, 129,561, 19,087,936 and even class 0, 306, 128,256, 19,032,160 at charges 3 to 6).

## Result

1. **No error found in the bridge's bookkeeping.** The flux sums, the Gauss sum, the normalisation and its sign, and the integer charge in all flux classes check out, and the same code passes SU2 / SO3 on K3.
2. **No corrected bridge comes out.** Five changes were tried (free weight, flipped sign, the other quadratic refinement, modularity on one side only, the simply laced transformation). Each fails on the counts at every shift where it says anything.
3. **New: a growth bound.** The rule's own point defects grow too fast for any shift below 8. The argument is short (section 3) and needs one assumption: no stratum of the rule counts negatively. So the shifts in the literature (3, 7/2, 9/2) cannot describe the rule's counts once the charge is large, whatever the low numbers are. The bridge and the rule can only meet at shift 8 or higher, and there the data up to charge 6 cannot test the bridge.
4. **The scan finds nothing.** No modular or quasi-modular form of level 1, 2 or 4 in the families scanned fits 42, 1,305, 55,776, or the odd and even series, exactly. With four numbers per series the scan has limited power; this is said plainly in section 4.
5. **The one next test** is unchanged but now sharper: odd minus even at charge 7 with weight 1. Shift 8, the lowest shift the growth bound allows, predicts 11,585,229/2 = 5,792,614.5 (recomputed here independently).

## 1. The bridge, and what it assumes

Write $Z_v=q^{-s}\sum_n a_v(n)q^n$ for the three kinds of flux class $v\in H^2(K3,\mathbb Z_2)$: zero, even nonzero ($n_e=2{,}098{,}175$ classes), odd ($n_o=2{,}096{,}128$). The bridge is

$$Z_u(F\tau)=2^{-11}\,(\sqrt2\,\tau)^{-12}\sum_v(-1)^{u\cdot v}Z_v(\tau),\qquad F:\tau\to-\frac1{2\tau},$$

with integer charge in every class, and no pole away from the cusp. With $E=\eta(\tau)^{12}\eta(2\tau)^{12}$ and $x=(\eta(\tau)/\eta(2\tau))^{12}$, it says that $E\cdot(Z_{odd}-Z_{even})$ is a Laurent polynomial in $x$, symmetric under $x\to64/x$, of top degree $2s-3$.

| # | Assumption carried over from SU2 / SO3 | Status | How checked |
|---|---|---|---|
| 1 | Group: $T$ and $F$ with factor 2 (SP2 is not simply laced, long and short roots swap) | standard for SP2; the simply laced alternative $\tau\to-1/\tau$ was tested and fails (section 2) | by hand; `level1_scan.py` |
| 2 | Integer charge in all three classes, so $T$ is a common phase | **holds**: $p_1\equiv\mathcal P(w_2)+2w_4$ mod 4 and the K3 lattice is even | by hand |
| 3 | Flux sums: the $3\times3$ matrix with rows $(1,n_e,n_o)$, $(1,1023,-1024)$, $(1,-1025,1024)$ | **holds** | `flux_kernel.py`, brute force over all $2^{22}$ classes |
| 4 | Normalisation $2^{-11}$ and its sign | **holds**: $F^2=1$ forces $\pm2^{-11}$; the minus sign fails on the counts at every shift up to 15/2 | `su2_regression.py` part 3, `bridge_variants.py` |
| 5 | Which quadratic refinement labels odd and even: plain kernel $(-1)^{u\cdot v}$, or the kernel twisted by $(-1)^{q(u)+q(v)}$ (pairs SP2 with the other SO5 theory) | plain kernel fixes odd minus even, twisted fixes odd plus even; **the twisted one fails** at shifts 9/2 to 7 (for example 17,700,008 against 38,120,096 at shift 7) | `flux_kernel.py`, `bridge_variants.py` |
| 6 | Weight $-12$ | **unproven** for SP2 (it is $-\chi/2$ in every known case). With the weight left free, no fit | `fricke_free_weight.py`: weights $-48$ to $48$ in steps of 1/2 |
| 7 | Pole only at the cusp, of order $s$ | **unproven, and the weak point**. The three assumptions give $s\ge9/2$ and no upper bound; each half unit of shift adds one free number. Up to charge 6 the bridge is untestable from shift 15/2 up | `bridge_variants.py` |
| 8 | One shared family: the objects the rule counts are the ones duality acts on, on both sides | **unproven**. Wu says his symmetric choice needs "a more sophisticated compactification". Section 3 shows the rule's objects cannot be such a family at any shift below 8 | by hand, `growth_bound.py` |
| 9 | The role of the shift: a single $s$ for all classes | forced by rows 2 and 3 once row 8 is granted | by hand |

SU2 / SO3 regression (`su2_regression.py`): the same kernel code reproduces the flux-refined Vafa-Witten law at a test point (relative error $10^{-14}$) and the series 1/4, 0, 30, 3200, 176,337. No failures.

## 2. Corrected bridges tried

| Variant | What it says | Verdict |
|---|---|---|
| The bridge as it stands (plain kernel, plus sign, weight $-12$) | wants odd minus even = 3 / 16 at charge 4 (shifts 9/2, 5), 3,147 at charge 5 (shift 6), 232,518 and 159,608 at charge 6 (shifts 13/2, 7) | fails at every shift up to 7; no test from 15/2 |
| Minus sign | anti-invariant combination | fails at every shift up to 15/2 (wants $-6{,}554$ at charge 6 there) |
| Twisted kernel, either sign | tests odd plus even | fails up to 7 (plus) and 15/2 (minus) |
| Free weight | $E^{w/12}\times$ a polynomial in $t=x^2+24+4096/x^2$, with the characters the group allows | no exact fit; closest is weight $-59/2$, off by 0.57% at charge 6 with one test, not a form one would expect |
| Simply laced transformation $\tau\to-1/\tau$ | odd minus even (or plus) is $\eta^{-24s}\times$ a level 1 form of weight $12s-12$ | fails at shifts 4 to 13/2 (shift 4 wants 6, 81, 800); no test from 7 |
| Modularity on one side only (level 2, poles free at both cusps) | covered by the level 2 scan of section 4 | no exact fit |
| Sum over vacua in the style of Bourget and Troost for so(5) (6 vacua, $T$-cycles 1, 2, 3) | orbits of rescaled eta products under $T$ and $F$ | no orbit with cycles 1, 2, 3 exists among single or paired eta factors (`vacuum_orbits.py`, `vacuum_pair_orbits.py`); sums of up to 3 rescaled eta products: no exact fit (`vacuum_scan.py`) |

So nothing replaces the bridge. What is left is the bridge with shift 8 or more.

## 3. The growth bound

**Input from the rule** (`charge6-count.md`): a slope-stable symplectic bundle with point defects is always counted, and a defect of length $l$ at a point contributes 4, 14, 40, ... (the Euler numbers of the punctual Quot scheme in rank 4, generating function $\prod(1-q^m)^{-4}$). Over K3 this gives the factor $\prod(1-q^m)^{-96}$ on top of every stable bundle. The charge 6 tables confirm it: $48{,}552\times96=4{,}660{,}992$ and $48{,}576\times96=4{,}663{,}296$.

**Lower bound.** If no stratum counts negatively,

$$Z_{odd}(iy)\ \ge\ 48{,}552\;e^{-2\pi y(5-s)}\prod_m(1-e^{-2\pi ym})^{-96}\ \sim\ C\,y^{48}\,e^{8\pi/y}\qquad(y\to0).$$

**Upper bound from the bridge.** With $\tau'=i/(2y)$, so $F\tau'=iy$ and $q'=e^{-\pi/y}$,

$$Z_{odd}(iy)=2^{-5}\,y^{12}\,\big[Z_0-1025\,Z_{even}+1024\,Z_{odd}\big](\tau')\ \le\ C'\,y^{12}\,e^{\pi s/y},$$

because every series on the right starts no lower than $q'^{-s}$.

**Hence $s\ge8$.**

Checks and remarks.

- The same argument for SU2 gives $s\ge2$ (rank 2 defects, $\prod(1-q^m)^{-48}$, and $\tau\to-1/\tau$), and 2 is the true value: there the bound is sharp. For SU(N) it gives $N$, also the true value.
- The factor 2 in $F$ matters: it is what turns the rank 4 defect growth into 8 and not 4.
- In terms of coefficients: a shift $s$ allows growth $e^{4\pi\sqrt{sn/2}}$, the defects alone grow like $e^{4\pi\sqrt{4n}}$. The difference shows only at large charge (`growth_bound.py`, part 4: beyond charge 30 or so for shift 9/2 if the constants are of order 1), so the four counted charges could never have shown it.
- The assumption. Every row counted so far is positive. If some strata counted negatively and cancelled the defect growth, the bound would fail. Then the series left after dividing by $\prod(1-q^m)^{-96}$ (it starts 1/4, 324, 97,269, 8,170,112 in the odd class) would have to be exponentially small as $q\to1$, which needs signs.
- Reading (heuristic). The rule's defects are the same as for SU(4) bundles (any quotient of the rank 4 bundle at a point), so they grow like SU(4). The dimension of the SP2 moduli space ($6k-20$ complex) would suggest growth $e^{4\pi\sqrt{3n}}$, that is shift 6, and shift 6 fails on the counts (3,147 and 139,760 wanted). This is a concrete form of row 8: the rule's compactification is larger at the defects than a shift below 8 can hold.

What this does to the open problem: the value 119/4 for SP2 at charge 3 came from shift 9/2. The growth bound says shift 9/2 and the rule cannot both hold, independently of 2400 and of the counts at charges 4 to 6. Either the true SP2 / SO5 functions have shift 8 or more, or the rule counts more at the defects than the duality sees.

## 4. Scan for modular and quasi-modular forms

Targets: odd minus even (1/4, 42, 1,305, 55,776), odd plus even, odd, even; also with alternating signs in the level 2 and level 4 scans.

| Family | Range | Exact fits with at least one test |
|---|---|---|
| Level 1: $\eta^e\times$ polynomial in $E_2,E_4,E_6$ (degree $\le2$ in $E_2$) | $e\in[-240,48]$, weight of the polynomial $\le72$, vanishing order $\le6$; 482,341 tested cases | 0 |
| Level 2: $\eta(\tau)^a\eta(2\tau)^b\times\{1,\ \varepsilon,\ E_2(\tau),E_2(2\tau),\ \text{their squares and product}\}\times$ up to 5 powers of $1/h$ | $a,b\in[-96,96]$ | 0 (10 near misses with one test each, all refuted exactly, `form_scan_exact.py`) |
| Level 4: $\eta(\tau)^a\eta(2\tau)^b\eta(4\tau)^c\times$ up to 3 powers of the level 4 functions | $a,b,c\in[-48,48]$ | 0 |
| Fricke family with free weight | weights $-48$ to $48$, step 1/2 | 0 |
| Sums of up to 3 rescaled eta products (vacuum sums) | 715 base functions, shifts 3 to 12, 930,519 candidates | 0 |

Here $\varepsilon=2E_2(2\tau)-E_2(\tau)$ and $h=(\eta(\tau)/\eta(2\tau))^{24}$.

Limits. Each series has four nonzero numbers. A family with three or more free numbers leaves one test, and near misses at the $10^{-5}$ level turn up by chance; none is exact. With two or more tests the best relative miss is $2\times10^{-3}$. So "nothing fits" means: nothing of small level with at most two free numbers, and nothing exact with three. A form with four or more free numbers cannot be excluded with this data.

## 5. Established, conjecture, script, hand

Established by script (exact arithmetic unless noted):
- the duality matrix and Gauss sum over all $2^{22}$ classes; both kernels square to the identity;
- which combination each kernel fixes, and the sign;
- SU2 / SO3 regression (floating point at one test point, plus exact series);
- every "wants" number in sections 2 and 4, and the charge 7 predictions 11,585,229/2 (shift 8) and 50,392,683/4 (shift 15/2), which agree with `charge6-count.md`;
- the ingredients of the growth bound: the factor 96 in the charge 6 tables, the asymptotic form of the defect factor.

By hand:
- integer charge in the flux classes;
- the two inequalities of section 3 and the conclusion $s\ge8$;
- the reading of the rule's defects as SU(4) defects.

Conjecture or assumption:
- weight $-12$, and the pole only at the cusp;
- the shared family (row 8);
- no negative strata, for the growth bound;
- the counts themselves at charges 5 and 6 rest on the hand-made list of families and on the Lefschetz argument of `charge6-count.md`.

Leads looked at and left as leads (not results): the SO5 flux sum as a charge-conjugation-twined SU(4) function from the six-dimensional twisted $A_3$ theory. I found internal contradictions in my own version of it (rank 2 and charge 5) and did not pursue it.

## 6. The one next test

Odd minus even at charge 7 with weight 1.

- Shift 8 predicts 5,792,614.5. It is now the only shift that both the counts and the growth bound allow and that charge 7 can test (17/2 has a free number there).
- If the count is 5,792,614.5: the bridge makes its first correct prediction, with shift 8, and SP2 at charge 3 is then input, not 119/4.
- If not: the bridge with one shift fails everywhere below 17/2, and the growth bound says why low shifts never had a chance. The mismatch is then about the compactification (row 8), not about a number.

Cost: heavy, as `charge6-count.md` says (defects of length 4, strata one level up).

## 7. Scripts

Python 3 standard library, plus numpy for `flux_kernel.py`, `form_scan.py` and `vacuum_scan.py`. Run each from `scripts/`; outputs are in `output/` under the same name.

| Script | What it does | Time |
|---|---|---|
| `qs.py` | exact q-series library and the counts | |
| `flux_kernel.py` | flux sums by brute force | 7 s |
| `su2_regression.py` | SU2 / SO3 check and the four sign and kernel variants | 1 s |
| `bridge_variants.py` | the four variants against the counts, shifts 9/2 to 17/2 | 1 s |
| `next_charge.py` | charge 7 and 8 predictions at shifts 15/2 and 8 | 1 s |
| `growth_bound.py` | ingredients of the growth bound | 1 s |
| `fricke_free_weight.py` | free weight scan | 23 s |
| `level1_scan.py` | simply laced transformation and level 1 scan | 6 s |
| `form_scan.py`, `form_scan_exact.py` | level 2 and level 4 scans, exact recheck of near misses | 214 s, 1 s |
| `vacuum_orbits.py`, `vacuum_pair_orbits.py`, `vacuum_scan.py` | vacuum sums | 1 s, 1 s, 27 s |
