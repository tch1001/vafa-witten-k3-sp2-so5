# Where the SP2 rule overcounts at charge 4 (odd minus even flux)

**Result, in one line.** The whole charge-4 excess sits on one kind of object: symplectic sheaves whose polystable point is a rank-2 piece taken twice, X ⊗ W with W a 2-dimensional orthogonal space, so that the stabiliser is O(2). Everything else cancels between odd and even flux. SU(2) never tests how the rule weighs such objects. I could not find a principled reweighting that gives the duality value 3, so there is no corrected charge-4 count yet. This note says exactly where the search stopped.

## 1. Where D sits (by script)

`scripts/overcount.py` regroups the rule's own stratum list (`output/charge6_total_rerun.txt`, a fresh run of `research/2026-12-18-charge6/scripts/charge6_total.py`, every weight 1). The strata are split into O(2) strata (X ⊗ W, its self-extensions, the L(i,1) bundles) and the rest (slope-stable bundles, orthogonal sums of different pieces, and their point defects, all with finite stabilisers). D = odd − even, and duality is D = κ/E, κ = 1/4.

| charge | rule D | duality D | rule D on O(2) strata | rule D elsewhere | O(2) strata would need |
|---|---|---|---|---|---|
| 3 | 1/4 | 1/4 | 1/4 | 0 | 1/4 |
| 4 | 42 | 3 | 42 | 0 | 3 |
| 5 | 1305 | 51/2 | 1353 | −48 | 147/2 |
| 6 | 55,776 | 166 | 59,184 | −3,408 | 3,574 |

At charge 4 the 276 pairs O ⊥ S₊⊗S₋ (even) and S₀ ⊕ S₋ (odd) cancel exactly, and D is

    D(4) = 24·a − 24·b,   a = 3   (odd: S₀ ⊗ W with one defect, per point of K3)
                          b = 5/4 (even: X ⊗ W, weight 1/4, plus its P¹ of self-extensions, weight 1/2 each, per X in a K3-type moduli space)

so the rule gives 72 − 30 = 42.

**A test that does not depend on κ.** κ is itself the weight of an O(2) object (the rigid S₀ ⊗ W at charge 3), so it is suspect too. The ratios do not use it: D(4)/D(3) is 168 for the rule and 12 for duality, D(5)/D(3) is 5,220 against 102, D(6)/D(3) is 223,104 against 664. Whatever κ is, the defect strata around X ⊗ W are weighted far too heavily relative to X ⊗ W itself.

## 2. Why SU(2) to SO(3) cannot see it (by hand)

- **SO(3), nonzero flux.** A twisted rank-2 Mukai vector (2, ξ, s) with ξ ≠ 0 mod 2 is primitive, so there are no strictly semistable sheaves at all. The SO(3) odd and even sectors are smooth Hilbert-type moduli spaces and the rule has nothing to weigh.
- **SU(2), zero flux.** Strictly semistable sheaves are I_Z₁ ⊕ I_Z₂ and their extensions. Their stabilisers are C*×C* or GL₂, which are connected, and there the rule's weights reproduce Joyce–Song and Toda (TT's 30 = 24 + ¼·24 at charge 2, and 176,337 at charge 4; `su2-calibration.md`).
- **SP2, nonzero flux.** The strictly semistable points are X ⊗ W with stabiliser O(2) = SO(2) ⋊ Z₂, where the Z₂ swaps the two Lagrangians X ⊗ ℓ±. Nothing in the SU(2) or SO(3) checks has a disconnected stabiliser, so the rule's treatment of these points ([BO(2)] = L/(L²−1), the flag terms, and the weights of defects inside X ⊗ W) has never been calibrated.

That is the contrast the brief asked for. The fault is absent for SU(2) because the objects are absent.

## 3. What the fault is not

- **Not the flag coefficients.** The rule is lim[F₀ − ½F₁ + ⅜F₂]. The −½ is forced: L²/(L²−1) + c·L/(L−1) has no pole at L = 1 only for c = −½ (checked by script). −½ and ⅜ are the coefficients of (1+x)^(−1/2), the self-dual analogue of the Joyce–Song logarithm (my reading; I recall Bu's self-dual invariants use the same expansion, but I did not check the paper). So the coefficients are not a free choice. The problem is in which objects enter the stack near X ⊗ W, or in how they are weighed.
- **Not a natural Euler number for the one-defect space.** For the charge-4 odd stratum, the defect space is P³ minus two lines (the defect must meet both Lagrangians), modulo O(2): (P¹ × P¹) × Bμ₂ modulo the swap. Keeping the even side at b = 5/4, duality needs a = 11/8. The natural values are 1 (naive stack), 3 (coarse Sym²P¹, which is what the rule uses), 5/2 and 5 (orbifold with the swap's twisted sector), and 10 (fully stringy). They give D(4) = −6, 42, 30, 90, 210. None gives 11/8. Keeping a = 3 instead would need b = 23/8, and that is no natural value either.
- **Not one family on its own.** The charge-6 note already showed that no single family, dropped or doubled, moves D(6) onto a duality value. The same holds at charge 4: dropping the even self-extensions gives 66, dropping the even X ⊗ W gives 48.

## 4. Where the search stopped

1. Among charges 4 to 6 there are 16 different O(2) stratum types (family × defect pattern) and only three equations, D(4), D(5), D(6). A type-by-type refit can always hit the targets, so a fit proves nothing. The weights have to come from a local computation.
2. The computation that would settle it, and which I did not do, is the honest contribution of an O(2) point: the self-dual stack near X ⊗ W, with the Z₂ that swaps the Lagrangians, and its point defects. The possible routes are a motivic self-dual invariant with orientation data (Bu's framework), or a physical local model of an Sp(2) point instanton sitting on an Sp(1) × O(2) background. My one structural lead: duality's D = κ·f²⁴ with f = Π(1−qⁿ)^(−1/2)(1−q²ⁿ)^(−1/2) = 1 + ½q + (11/8)q² + … reads as "rigid background with weight κ, point instantons anywhere on K3 with local factor f". So duality wants ½ per point at first order, relative to the background, where the rule gives 12. I have not derived f from geometry, so this is a reading, not a result.
3. The absolute bridge values cannot be used as targets yet. Duality at s = 9/2 asks for even(4) = 1035/8 and odd(4) = 1059/8, both below the 276 pairs that both sides share. Those values come from the zero-flux inputs X₀ = 5/32 and X₂ = 15/2, and these are themselves rule values of objects with large disconnected stabilisers (O⁴ with Sp(2) at charge 0). Only the difference D is free of zero-flux inputs, which is why it is the clean test.

## 5. Bearing on what the shift run assumes

- **κ = 1/4** (used both in the shift run and in 119/4) is an O(2)-object weight from the same rule. It is now suspect, although nothing here shows that it is wrong. The ratio test in section 1 does not need it.
- **119/4** also uses X₀ and X₂, which are of the same suspect type. The formula D = κ/E is untouched, but the number 119/4 is weaker than the shift note says.
- **The rule's charge-3 flux data** (one rigid S₀ in odd flux, nothing in even) is not affected. Only its weight κ is in question.
- The six-dimensional origin, c_R = 12 per unit of rank, unitarity and the common counterterm are untouched by this work.

## 6. What was done how

- **By script:** the regrouping by stratum type and the table in section 1, the κ-free ratios, the duality series, the needed a and b, the candidate Euler numbers and their D(4), the pole condition, and the count of 16 types. The rule's own rows are a fresh run of the charge-6 script, which still passes its checks (306, 348, 128,256, 129,561).
- **By hand:** the O(2) description of the strata, the SU(2) and SO(3) contrast, the one-defect space as (P¹ × P¹) × Bμ₂ modulo the swap and its Euler numbers, the reading of −½ and ⅜ as the (1+x)^(−1/2) coefficients, and the local-factor reading of κ·f²⁴.
- **Assumed:** the rule's strata list is complete (from the charge 4–6 notes), and the non-O(2) strata are weighed correctly, so that the O(2) strata would need 3, 147/2 and 3,574.
