# A shift of 8 or more, taken seriously (Dec 18, 2026)

The question: two routes (the rank-4 point-defect growth in `stable-growth.md` and `bridge-objects.md`) say the sheaf counts need a shift s ≥ 8, i.e. a central charge c_L = 24(s − 3/2) ≥ 156, against the 72 that the shift run derived. Does s ≥ 8 hold together?

## Result

**No. A shift of 8 or more does not hold together, and the reason is that 8 is the SU(4) number, not an SP2 number.**

1. **c = 72 is the only value the six-dimensional reading allows for C2.** B2 ≅ C2 is one theory, so both cusps carry the same pole: c = č, which for a Z2 twist means c = 48 E_σ = 72 n_odd (n_odd = σ-odd Cartan directions). With fixed rank 2 the only solution is the A3 twist: R = 3, n_odd = 1, c = 72. 156 = 6.5 χ is neither a parent rank times χ nor 72 n_odd; with the A3 twist it would give č = 240 on the other side.
2. **A shift of exactly 8 is excluded by the T-phase.** The counterterm 1/E has T-phase −1 (pole 3/2), and a σ-twined trace has integer exponents L0 − c/24, so s ∈ ℤ + ½. The SU(N) control has integer s = N, as it must. The smallest allowed shift ≥ 8 is 17/2, which needs c ≥ 168 = 7χ, again not a C2 value. With c = 72 even the twisted side, with no twist energy at all, reaches only 15/2.
3. **What 8 is: twice the SU(4) shift.** The SU(4) function on K3 has s = 4 (c = 72, counterterm η⁻²⁴, no twist). Read through F's factor 2 it has pole 8, an integer. That is exactly the rank-4 defect bound (96/12 = 8). So the sheaf counts grow like the untwisted A3 theory, not like a twisted theory with a bigger central charge.
4. **Wu favours 72.** The six-dimensional reading reproduces all 14 of Wu's c and č. Three readings built to give 156 for C2 (parent shift through F; 2c + χ/2; (13/6)c) reproduce none of the 14.
5. **The bridge at s ≥ 8 predicts nothing below charge 7.** From 15/2 up, every combination has 7 or more free numbers, fixed by charges 0 to 6. SP2 charge 3 is an input from s = 5 up (119/4, 2400, 0 and 5561 all extend to full solutions at s = 8). Odd minus even at 4, 5, 6 is input from 15/2 up.
6. **None of the three counts fits at any s ≥ 8.**
   - Rule: fails at s = 8 at charge 7 (wants 11,585,229/2, has 1,569,225/2) and at 15/2 (wants 50,392,683/4). At 17/2 and 9 it is untestable with the data in hand.
   - Gieseker and slope: no test at any s ≥ 15/2 (Gieseker would want −457,672,291/2 at charge 7 for s = 8; slope is untestable from 11/2 up).
   - Size, for all three: at s = 8 the bridge's odd class is 327,680 = 5 × 2¹⁶ times the Euler number of the whole moduli space of rank-4 sheaves of the class, and exponentially more above 8. For SU(2) the true count equals the Euler number of its moduli space to leading order (ratio → 1). The rule's counts fall to 0.04 of that Euler number by charge 7. A count of rank-4 sheaves with weights of order one cannot reach s ≥ 8.
7. **What it does to 119/4.** Nothing new: 119/4 is a prediction only at s = 9/2. At s ≥ 8 it would be an input like 2400. Since s ≥ 8 does not hold together, 119/4 stays where the last two runs left it: a sound formula with untrusted inputs (X2 = 15/2, κ = 1/4).

**Which step would have to be wrong for s ≥ 8.** Not the bridge's 9/2: that is a *lower* bound, s = 3/2 + k* + z, and at s = 8 it only asks for z = 7/2 zeros of the flux difference. (One of them comes free: for any integer shift, D·E has only odd powers of x and vanishes at (1+i)/2, where x = −8i.) Not the counterterm: a zero-free factor with pole 13/2 at the one cusp of ⟨T, F⟩ needs weight −52, not −12. The step that breaks is the upper bound's other half: that Z_SP2 is 1/E times a σ-twined trace of a unitary theory whose c_L is 72, i.e. the six-dimensional origin on K3. Its c_L = 24r is the same anomaly reduction that SU(N) calibrates for N = 2 to 6, so if anything goes it is the claim that the twisted theory on K3 factorises this way at all, which nobody has worked out. But dropping it does not rescue the counts: they still fail at charge 7 and by the factor 327,680. **So the evidence points where the last run pointed: the shared family, i.e. the rank-4 sheaf counts carry SU(4)'s point defects, which duality for SP2 does not see.**

## 1. The central charge, redone (by hand, checked by script)

Setup (from the shift run, not rederived): the A3 (2,0) theory on K3 × T² with the outer automorphism σ along one cycle. The σ-trace side has c = c_L(T[K3, A3]) = rank × χ = 72. The twisted side has č = 2(c − 24 E_σ), with E_σ = χ Σ a(1−a)/4 over the phases of σ on the Cartan (free bosons): one odd direction, E_σ = 3/2, so č = 72.

Without assuming the answer, three conditions fix c:
- c = rank(parent) × χ (anomaly; SU(N) control N = 2 to 6).
- c = č, because B2 and C2 are one theory and the bridge maps one cusp to the other with the same pole. For Z2 twists this is c = 48 E_σ = 72 n_odd, i.e. parent rank R = 3 n_odd (script: enumeration R ≤ 24).
- fixed rank R − n_odd = 2.

Together: R = 3, n_odd = 1, c = 72. The self-dual list goes on as 144 (R = 6, n_odd = 2: E6 → F4), 216, …, but none of those has fixed rank 2.

**Shift from the central charge.** Z = N(τ)·Ẑ(τ), N = 1/E. Ẑ is a σ-twined trace, so its q-exponents are L0 − c_L/24 with integer spin (the right movers sit in their ground state), hence integers, all ≥ −c_L/24 (unitarity). So s = 3/2 + (pole of Ẑ) ∈ ℤ + ½ and s ≤ 3/2 + ⌊c_L/24⌋.

| target shift | c needed if c/24 could be fractional | with integer spin |
|---|---|---|
| 8 | 156 | impossible (s must be in ℤ + ½) |
| 17/2 | 168 = 7χ | 168 |
| 9 | 180 | impossible |

Control: SU(N) has counterterm η⁻²⁴ (pole 1, T-phase 1) and c_L = 24(N−1), so s = N, an integer, which is right (shift_bound.py, rerun).

Twisted side with c = 72: pole 2(c/24 − E_σ) + 3/2 ≤ 15/2, since E_σ ≥ 0 in a unitary theory. So no twist energy, however chosen, reaches 8.

**156 has no natural form here.** It is 24·(13/2): half a parent rank. As c = č it would need E_σ = 13/4, which is 13/6 odd directions. The forms that do produce it are 72 + 24z with z = 7/2 (the shift-derivation note's count of zeros) and 2·72 + 12. The second is the SU(4) number seen through F: 2 × (72/24 + 1) = 8, an integer shift, as SU(4)'s is. That is also exactly where the rank-4 defect growth puts the sheaf counts (96 kinds per point, 96/12 = 8; the SU(4) control of that bound gives 4 under τ → −1/τ).

## 2. Wu's 14 central charges (script)

| reading | matches Wu's c | matches Wu's č | C2 gives |
|---|---|---|---|
| six-dimensional, c = rank(parent)·χ | 14/14 | 14/14 | 72 |
| parent shift through F, c = 24 n(R+1) − 36 | 0/14 | 0/14 | 156 |
| doubled, c = 2c_6d + χ/2 | 0/14 | 0/14 | 156 |
| rescaled, c = (13/6) c_6d | 0/14 | 0/14 | 156 |

The three alternatives are my constructions, chosen to give 156 for C2; they are examples, not every possible reading. Wu's numbers themselves come from his own argument, so this checks consistency with Wu, not the physics. Within that limit, Wu favours 72.

## 3. The bridge at s = 9/2 to 9 (script)

D = Z_odd − Z_even, V+ = Z_0 + 2047 Z_even, V− = Z_0 − 1025 Z_even − 1024 Z_odd; E·D, E·V± are Laurent polynomials in x, even or odd under x → 64/x, of top degree 2s − 3.

| shift | free numbers D, V+, V− | inputs | SP2 charge 3 | odd − even predicted at 4, 5, 6 |
|---|---|---|---|---|
| 9/2 | 4, 4, 3 | charges 0–3 | predicted (119/4 with the rule's inputs) | 4, 5, 6 |
| 5 | 4, 4, 4 | 0–3 | input | 4, 5, 6 |
| 11/2, 6 | 5, 5, 4–5 | 0–4 | input | 5, 6 |
| 13/2, 7 | 6, 6, 5–6 | 0–5 | input | 6 |
| 15/2, 8 | 7, 7, 6–7 | 0–6 | input | none |
| 17/2, 9 | 8, 8, 7–8 | 0–7 | input | none |

Tests (odd minus even; rule = weight 1, charge 7 from `charge7-count.md`):

| shift | rule | Gieseker | slope |
|---|---|---|---|
| 9/2 | fails (3 vs 42) | fails (3 vs −282) | fails (3 vs 18) |
| 5 | fails (16 vs 42) | fails | fails (16 vs 18) |
| 11/2 to 7 | fails at every tested charge | fails | no test |
| 15/2 | fails at charge 7 (50,392,683/4 vs 1,569,225/2) | no test (would want 507,480,603/4) | no test |
| 8 | fails at charge 7 (11,585,229/2 vs 1,569,225/2) | no test (would want −457,672,291/2) | no test |
| 17/2, 9 | no test (would want 502,191,589 or 147,077,700 at charge 8) | no test | no test |

So no count fits at any shift; at 17/2 and above nothing can be tested with charges up to 7. The size argument closes that window instead.

**Size (script, numerical).** The odd class's rank-4 moduli deform to K3^[4k−15] (stable-growth.md). Its Euler numbers sum to 2⁻²⁶ y¹² e^{8π/y}(1 + o(1)) at x = e^{−2πy} (checked to 8 digits at y = 0.5, 0.35, 0.25). The bridge's odd class at shift s is (5/1024) y¹² e^{πs/y} (bridge audit, from a0(0) = 5/32). At s = 8 that is 327,680 times the Euler number of the whole moduli space; above 8 it is exponentially more. Control: SU(2)'s true zero-flux count is e(K3^[2k−3]) + e(K3^[k/2])/4, so it equals the Euler number of its moduli space to leading order (ratio 1.000 at charges 10 and 30). The rule's odd totals over e(K3^[4k−15]) are 14.5, 0.74, 0.13, 0.04 at charges 4 to 7. Rule, Gieseker and slope share the slope-stable families and the defect factor, so the same holds for all three.

## 4. The lower bound and the counterterm at s = 8

- **Lower bound (bridge, s = 3/2 + k* + z).** At s = 8 it needs z = 7/2. Allowed. For any integer shift D·E has only odd powers of x, and at τ = (1+i)/2, where x = −8i and 64/x = −x, every term cancels: a zero forced by the integer shift, not by the data. The rule's shift-8 fit does not vanish at the F-fixed point i/√2 (x = 8). So the lower bound does not cap s, and it is not the step that fails. (The brief's "both gave an upper bound of 9/2" should read: the bridge gave s ≥ 9/2, the counterterm argument gave s ≤ 9/2.)
- **Counterterm.** Zero-free, weight −12, character of ⟨T, F⟩: the orders sum to −12/8 = −3/2 at the single cusp, so 1/E with pole 3/2 is forced. A pole of 13/2 would need weight −52. The counterterm cannot supply s = 8.
- **The trace bound.** Pole of Ẑ ≤ c_L/24 = 3. This is where s = 8 would have to enter: c_L ≥ 156 (or ≥ 168 with integer spin), or Z not being 1/E times a unitary σ-twined trace. The anomaly value c_L = 24r is calibrated on SU(N); σ is a symmetry and does not change c_L. What is unproven is the factorisation for the twisted theory on K3 itself.

## Calibrations

Ran, all pass (outputs in `out/calibrations/`):
- `2026-12-18-bridge-audit/scripts/su2_regression.py`: SU(2) → SO(3) bridge on K3, relative error 6.8e−15; series 1/4, 0, 30, 3200, 176,337; kernels square to the identity.
- `2026-12-17-su2-calibration/scripts/su2_calibration.py`: the rule gives SU(2) 30 at charge 2 and 176,337 at charge 4 (Tanaka–Thomas arXiv 1702.08488 Thm 1.7); 42 checks, 0 failed.
- `2026-12-18-shift/scripts/central_charges.py` (Wu, 14 cases) and `shift_bound.py` (SU(N) poles N = 2 to 6, SU(2) series, 1/E modular check).
- In this note's script: the SU(N) T-phase / integer-shift control, the SU(2) count-over-Euler-number control, regressions 119/4 at 9/2, 3, 51/2, 166 at 9/2, and 11,585,229/2 at 8.

None of the readings proposed here changes the SU(2) side: the spin and T-phase argument gives integer s = N for SU(N), and the size control is SU(2) itself. Could not run: any SP2-specific calibration (none known), and a direct computation of Ẑ for the twisted A3 theory on K3.

## How it was done

- **By script** (`scripts/central_charge_156.py`, standard library, exact rationals except Part D's two point values and Part E's asymptotics; output `out/central_charge_156.txt`, 0 failures): the self-dual twist enumeration; the shift / c table and the SU(N) control; the twisted-side maximum 15/2; the Wu matches for four readings; the free-number table, the tests and the s = 8 freedom of a0(3); the forced zero at x = −8i; e(K3^[n]), the SU(2) ratio, the rank-4 asymptotic and the factor 327,680.
- **By hand:** the integer-spin argument for s ∈ ℤ + ½; E_σ ≥ 0 from unitarity; reading 8 as SU(4) through F; the counterterm weight −52 for pole 13/2; which step of the upper bound would have to break.
- **Read off notes, not rechecked here:** the counts (rule weight 1 including charge 7, Gieseker, slope); a0(0..2) = 5/32, 0, 15/2; k* = 3; the bridge's leading constant 5/1024; the deformation of the odd class to K3^[4k−15]; Wu's (4.11) as encoded in the shift run's script (Wu not reread).

## Assumptions not proven

1. Z_SP2 = (1/E)·Ẑ with Ẑ the σ-twined trace over T[K3, A3] (six-dimensional origin on K3).
2. Integer spin in the σ-twined trace, with the right movers in their ground state, so Ẑ has integer exponents. Calibrated only by SU(N) having integer shifts.
3. Unitarity: L0 ≥ 0 in both sectors, so no state below −c/24 and E_σ ≥ 0.
4. Free-boson twist energy E_σ = 3/2 per odd direction, used for the interacting theory.
5. B2 ≅ C2: the bridge has equal poles at both cusps.
6. c_R = 12r, so c_L = 72 (as in the shift run).
7. For the size argument: every count is a sum over strata of the rank-4 moduli space with weights of order one and Euler numbers of one sign, and the strictly semistable families do not outgrow the rest by the factor 327,680.
8. The counts themselves (Lefschetz model, the rule's local weights, Gieseker and slope strata), as in their notes.

## One next test

Since 8 is the SU(4) number, check the counts against SU(4) directly: compare the rule's zero-flux and flux-class series with the charge-conjugation-twined SU(4) Vafa–Witten function on K3 (the six-dimensional A3 theory with σ inserted but read under τ → −1/τ). The bridge audit tried a version of this and found internal contradictions; with the shift now pinned to the SU(4) value it is the cleanest way to test what the rule really counts.

Bu §6.5 was not attempted, as asked.
