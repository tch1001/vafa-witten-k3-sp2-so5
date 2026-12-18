# Slope stability for SP2 on K3: the count, and whether it fits (Dec 18, 2026)

**Result.** Slope stability does not fit the duality bridge either. It fails at zero flux and in nonzero flux.

| quantity | slope (this note) | rule (Gómez–Sols) | Gieseker | duality (κ/E, s = 9/2) |
|---|---|---|---|---|
| SP2 charge 0 | 5/32 | 5/32 | 5/32 | (input) |
| SP2 charge 1 | 0 | 0 | 0 | (input) |
| SP2 charge 2 | **147/2** | 15/2 | 0 | (input) |
| SP2 charge 3 | **5561** | 2400 | 0 | 119/4 with the rule's inputs; **−3049/4** with slope's own inputs |
| odd − even, charge 4 | **18** | 42 | −282 | 3 |
| odd − even, charges 5, 6 | not counted | 1305, 55,776 | 52,455, −5,098,400 | 51/2, 166 |

So all three stabilities tried (Gómez–Sols, Gieseker, slope) miss the bridge, and all three miss it already at charge 4 in nonzero flux, where no zero-flux count enters. Slope is no closer than the rule at zero flux (the bridge with slope's own inputs wants −3049/4 and slope gives 5561) and lands between rule and duality at charge 4 (18 against 42 and 3).

Bu §6.5 (arXiv 2503.20667) was again not reachable (section 6), so whether Bu's invariants are meant to be the physical Vafa–Witten numbers is still not settled from the text.

## 1. What slope stability changes (by hand)

Slope semistability of a symplectic sheaf F is slope semistability of the underlying sheaf, and F is slope semistable iff its reflexive hull F^∨∨ is. Two things follow.

**(a) The object list grows: hulls that are not the rule's.** Gómez–Sols and Gieseker exclude every sheaf whose hull has an isotropic slope-0 subsheaf with too large χ; slope keeps them. At zero flux the only hull the rule allows is O⁴. Slope also admits, up to charge 3 (classification by hand: h⁰(V) ≥ χ/2 forces O^{h⁰} ⊂ V saturated, then Bogomolov):
- charge 2: V = E_Z ⊕ O², with E_Z the non-split extension 0 → O → E_Z → I_Z → 0, Z of length 2 (one per Z, Euler number of Hilb² K3 = 324);
- charge 3: V = E_Z ⊕ O² with one point defect, and V = O² ⊕ E′_{W,ξ}, E′ an extension of I_W (length 3) by O with class ξ in P(Ext¹(I_W, O)) = P¹ generating at every point of W (Euler number of the (W, ξ) space: −1976);
- c₂ = 1 is impossible, and the other rank-4 extension of I_W by O² is not self-dual (h⁰ = 3 against h⁰ of the dual = 2), so it is excluded.

In nonzero flux, charge 4: the new hull is the non-split extension 0 → S₀ → V → K → 0 with K = ker(S₀ → C_p), one for each point p and each line in the fibre S₀|_p. Ext¹(K, S₀) = C, the extension is locally free and self-dual (its class spans ker of the quotient at p, which is the ω-orthogonal line), End V = C[n]/n², the forms are aω + bω∘n (a ≠ 0), no nonzero nilpotent Higgs field, and S₀ is its only slope-0 rank-2 subsheaf. Weight 1 − ½ = ½ per V, Euler number of the parameter space 24 × 2 = 48: **24**. It is Gieseker- and Gómez–Sols-unstable (2P(S₀) > P(V)), so neither earlier count had it.

**(b) The weights change for strictly semistable objects.** Under slope, every isotropic slope-0 saturated subsheaf is an equality flag, whatever its χ. So the flag formula w = 1 − ½ #(isotropic flags of length 1) + ⅜ #(length 2) uses all of them, and for sheaves with trivial hull it depends only on the Higgs field Φ: w(Φ) = 1 − ½(#Φ-stable lines + #Φ-stable Lagrangians) + ⅜ #Φ-stable chains (rank 2: lines only).

Where the difference sits, family by family:

| family | slope vs rule | slope vs Gieseker |
|---|---|---|
| trivial hull O⁴ with defects (zero flux) | different weights (flags always on) | Gieseker removes all of them |
| new hulls (E_Z ⊕ O², E′, and the S₀-extension in flux) | slope only | slope only |
| orthogonal sums X ⊥ X′, X ≇ X′ | **same** (no isotropic slope-0 subsheaf) | Gieseker removes the χ-unbalanced ones (the odd 276 at charge 4) |
| X ⊗ W with defects | different: both Lagrangians are always flags, so the split form weighs 0 and the non-split form 1 | different |
| X ⊗ W, self-extensions, L bundles, no defects | same | same |
| self-extensions and L(i,1) bundles with defects | different (Lagrangian always a flag); not counted here | different |
| slope-stable rank-4 bundles with defects | same | same |

So the difference from the rule is in the defect families and the new hulls, not in the orthogonal sums. The difference from Gieseker is in all three.

## 2. Zero flux (script, with hand inputs)

`scripts/slope_local.py` (F_q stack count with the slope weight, reusing the charge-3 engine without numba), `scripts/dcount.c` + `dcount.py` (new: counts of colength-n Φ-invariant subsheaves of O⁴ at a point, i.e. n-dimensional quotients of F_q[x,y] ⊗ V with z acting by Φ, orbit-reduced, in C), `scripts/dfit.py` (exact polynomials from 10 primes, one spare prime each, then q → 1), `scripts/ez_stratum.py` (generic-fibre model of the new hulls).

Local constants c_τ (per configuration of defect points), exact as rational functions of q, limit q → 1:

| τ | c_τ at q → 1 | values at p = 3, 5 (the old engine, matched exactly) |
|---|---|---|
| ∅ | 5/32 | 21/640, 49/3744 |
| (1) | 0 | 0, 0 |
| (1,1) | 1/8 = lim q/(4(q+1)) | 3/16, 5/24 |
| (2) | −1/16 = lim −q/(4(q+1)²) | −3/64, −5/144 |
| (1,1,1) | 21/8 | 327/16, 1709/24 |
| (2,1) | 5/8 | 411/8, 2657/8 |
| (3) | 0 | 951/8, 8471/6 |

The Φ-invariant subsheaf counts D_n(Φ) per Jordan type of Φ (Φ = 0 is the punctual Quot scheme, closed form); Euler numbers at q = 1 agree with counts of torus-fixed monomial submodules (e.g. 3, 10, 26 for type 2+1+1):

| Φ type | D₁ | D₂ | D₃ |
|---|---|---|---|
| 0 | [4]_q | 1+q+2q²+2q³+3q⁴+2q⁵+2q⁶+q⁷ | degree 11, Euler 40 |
| 2+1+1 | 1+q+q² | 1+q+2q²+2q³+3q⁴+q⁵ | 1+q+2q²+3q³+4q⁴+5q⁵+6q⁶+3q⁷+q⁸ |
| 2+2 | 1+q | 1+q+2q²+2q³+q⁴ | 1+q+2q²+3q³+4q⁴+4q⁵+q⁶ |
| 4 | 1 | 1+q+q² | 1+q+2q²+q³+q⁴ |

New-hull strata (generic-fibre model, groupoid count Σ_ω Σ_Φ w / |Aut V|, all forms enumerated at p = 3, closed form fitted at p = 3, 5, 7):
- E_Z ⊕ O²: 1/(4(q+1)) → **1/8** per Z;
- E_Z ⊕ O² with one defect: off Z −(q−1)/(4(q+1)) → 0, on Z 1/4 (600 = Euler number of {(Z, p ∈ Z)});
- E′_{W,ξ} ⊕ O²: same algebra and forms as E_Z ⊕ O², **1/8**.

Assembly (Euler numbers 276, 24; 2024, 552, 24; 324; 600; −1976):
- X₂ = 276·(1/8) + 24·(−1/16) + 324·(1/8) = **147/2**;
- X₃ = 2024·(21/8) + 552·(5/8) + 24·0 + 600·(1/4) − 1976·(1/8) = 5658 + 150 − 247 = **5561**.

Bridge at s = 9/2 with slope's own inputs: X₃ = 1024κ − 872X₀ + 222X₁ − 12X₂ = 256 − 545/4 − 882 = **−3049/4**. Slope's 5561 misses it by far, and misses the rule-input value 119/4 too.

## 3. Calibration

| check | known | result | how |
|---|---|---|---|
| SU(2) slope, charges 1, 2, 3 (same machinery: weights from Φ, E_Z strata, one-defect strata, groupoid convention) | 0, 30, 3200 (Gieseker = Tanaka–Thomas; slope must agree by Joyce, the Euler form of local K3 vanishes) | 0, 30, 3200 | script (slope_local.py N=2, ez_stratum.py), assembly by hand |
| SU(4) slope, abelian log weights, charges 1, 2 | 0 | 0 (trivial hull and E_Z ⊕ O² both 0 at p = 3) | script (su4_check.py), p = 3 only |
| new counter vs old engine | — | D_n equal at p = 3 (all types, n ≤ 3) and p = 5 (n = 3); c_τ equal at p = 3, 5 | script |
| SU(2) rule, charges 2 and 4 (reran 2026-12-17-su2-calibration) | 30, 176,337 (Tanaka–Thomas 1702.08488 Thm 1.7) | 42 checks, 0 failed | script |
| SO(3) nonzero flux (reran 2026-12-17-odd-flux-rule/so3_calibration.py) | rank-2 picture | runs, exit 0; unaffected by slope (odd c₁ in rank 2 has no strictly semistable objects) | script |
| rule control for X ⊗ W, one defect | rule A = 3 | 3 | charge4_slope.py |

Not run: SU(2) slope at charge 4 (needs length-4 module types; the rule's SU(2) charge 4 check stands but does not test slope's extra strata), SU(4) slope at charge 3, and SU(4) at p > 3. Nothing needed an uninstallable package: numba is listed by the project but not installed, so I used numba-free copies of the engine (engine_nb.py, driver_nb.py) and a C counter instead.

**There is no known SP2 number to calibrate the rank-4 step.** What rests on it: the SP2 weight formula with Bu-type coefficients ⅜ for chains, the groupoid convention for the new hulls in rank 4, and the hand classification of rank-4 hulls.

## 4. Nonzero flux, charge 4 (by hand, assembled by script)

`scripts/charge4_slope.py`, output `out/charge4_slope.txt`.
- **Odd:** 276 orthogonal sums S₀ ⊥ A₁ (unchanged) + X ⊗ W with one defect, 24 × A_slope(1) + new hulls 24.
  - A_slope for X ⊗ W: Higgs field 0; both Lagrangians F ∩ (X ⊗ e±) are equality flags for every F, so the split form weighs 1 − ½ − ½ = 0 and the non-split form (e± not rational) weighs 1 with |Aut| = 2(q+1). Per configuration: e(punctual Quot of O⁴)/4 = 1/4, 1, 4, 7/2, 16, 14, 10 (none, one, two points, double, three, 2+1, triple). Rule 1/4, 3, 12, 27/2, 64, 62, 50; Gieseker 1/4, 1, 8, 17/2, 32, 34, 30. The same F_q set-up reproduces the rule's 3 at one defect.
  - odd(4) = 276 + 24 + 24 = **324**.
- **Even:** 306 as in the rule. All even objects at charge 4 have no defects, and with no defects the slope flags are the rule's flags (2P(X) = P(X ⊗ W), 2P(X) = P(E) for self-extensions). There is no even piece low enough to make a new hull at charge 4.
- **odd − even = 18.** Duality wants 3.

Charges 5 and 6 were not counted. They need: the self-extension and L(i,1) families with defects re-weighed (Lagrangian always a flag), new hulls with colength-2 quotients and on the R2₁ pieces, and defects on the new hulls. That classification is by hand and was not done. Charge 4 already decides the question.

## 5. Which bridge assumptions would have to give

Starting from bridge-audit.md (rows 6–8) and shift-pinned.md. Now three stabilities fail at charge 4 nonzero flux, where only the odd/even flux bookkeeping and κ/E enter. So either
1. **row 8, one shared family**, fails: the objects these sheaf counts see are not the ones S-duality acts on for SP2 (Wu's "more sophisticated compactification"; Bu counts Higgs *complexes* with Bridgeland-type stability, not sheaves). This is the most likely to give: every sheaf-theoretic choice tried misses, in different directions (42, −282, 18 against 3);
2. or the pinning of κ/E fails: the six-dimensional A₃-with-Z₂-twist origin on K3 (unworked by anyone), right-moving c of 12 per unit of rank, no state below the ground state, the same counterterm in every flux sector (shift-pinned.md), or **row 6** (weight −12) / **row 7** (pole only at the cusp);
3. or the counting conventions in rank 4 fail (Behrend weight 1, flag coefficients from binom(−1/2, n), the groupoid convention for automorphisms), which no rank-2 check can test.

A side observation: the rule and slope give different self-dual invariants already at SP2 charge 2 (15/2 against 147/2). If Bu's Cor 5.3.4 (stability independence for numerically symmetric self-dual stacks, seen only in a summary, unverified) applies to K3 Higgs sheaves, then at most one of Gómez–Sols and slope is a stability condition in Bu's sense. Slope is self-dual; Gómez–Sols's condition on P(E) + P(E^⊥) is not a stability condition on the underlying category in that sense (my reading).

## 6. Bu §6.5

Not reached. Tried: arxiv.org/html/2503.20667v1 and arxiv.org/pdf/2503.20667 (fetch gives only the front matter and §1–§4, the shell's direct download is refused by the proxy), ar5iv.labs.arxiv.org/html/2503.20667 (stored copy cut off around §4–§5.2), arxivlens (PDF view does not load). From §1.1.9 only: §§6.3 and 6.5 give "motivic Vafa–Witten type invariants for del Pezzo, K3 and abelian surfaces", "a motivic version and an orthosymplectic analogue" of Tanaka–Thomas, counting orthosymplectic Higgs complexes. Nothing read identifies them with physical Vafa–Witten numbers or says which stability is physical. Cor 5.3.4 not reached either.

## 7. Done how

- **By script:** all F_q counts (slope_local.py, dcount.c), the exact D_n polynomials and c_τ limits (dfit.py, 10 primes, one spare each; the degree-8 type-2+1+1 D₃ uses 9 points plus 1 check), the new-hull strata at p = 3, 5, 7 (ez_stratum.py), the SU(2) and SU(4) slope checks, the reruns of the SU(2) and SO(3) calibrations, the charge-4 assembly and the rule control (charge4_slope.py).
- **By hand:** the slope weight depending only on Φ; the zero-flux hull classification up to charge 3; Euler numbers 600 and −1976 of the new-hull parameter spaces; the groupoid convention (checked on stable objects and on SU(2)); the family-by-family comparison of section 1; the charge-4 new hull (Ext¹ = C, local freeness, self-duality, End, forms, unique slope-0 subsheaf, weight ½); A_slope for X ⊗ W; that even(4) is unchanged; the assembly of X₂ and X₃.
- **Read off papers / notes:** Tanaka–Thomas values 30 and 176,337; the rule, Gieseker and bridge numbers from gieseker-charge4.md, charge3-recount.md, model-reconciliation.md, shift-pinned.md, bridge-audit.md; Bu §1.1.9.

## 8. Assumed, not proven

1. The flag formula with Bu-type coefficients and Behrend weight 1 is the right count for slope-semistable symplectic Higgs sheaves in rank 4 (rank 2 calibrated; rank 4 not).
2. Only nilpotent Higgs fields count at q = 1, F_q point counts are polynomial and their q → 1 limit gives the Euler-characteristic count (checked by polynomial fits, not proved).
3. The zero-flux hull classification up to charge 3 is complete (E_Z ⊕ O², E′ ⊕ O² and O⁴ only).
4. The generic-fibre model of the new hulls (algebra and forms) is exact for the stack count, and the defect-on-Z computation (600 × ¼) uses the fibre at a point of Z as worked out by hand.
5. Euler numbers 324, 600, −1976 of the parameter spaces (by hand; −1976 from the stratification by type of W).
6. At charge 4 in flux: S₀ is the only piece below A₁ (e(R2₀) = 1 as in the existing tables), the S₀-extension list is complete, its symplectic form is skew as argued, and no even piece gives a new hull.
7. X ⊗ W carries no nonzero nilpotent Higgs field (End X = C, o(2) is a torus).
8. The rule's engine counts only trivial hulls; whether Gómez–Sols-semistable objects with other hulls exist at charge 3 and were missed was not audited (E_Z ⊕ O² itself is Gómez–Sols-unstable: the line s ⊂ E_Z gives P(E) + P(E^⊥) = 8 > 6).
9. κ = 1/4 and the bridge formula, as in shift-pinned.md.
