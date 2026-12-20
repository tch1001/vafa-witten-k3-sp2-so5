# Modular scan: Gamma_0(4) at c = 72, and Gamma_0(2) over c = 48 to 120 (Dec 20, 2026)

## Result

**Nothing fits.** No modular form in any space scanned matches any reading of the SP2 odd-minus-even
counts D wherever a charge is left to test. Nothing fits with two or more charges tested, so there is
no charge 3 value or central charge to report. This closes the modular line.

- **Gamma_0(4) at c = 72, weight -12.** Forms are R/E with E = eta(t)^12 eta(2t)^12 and R a rational
  function of h = eta(t)^8/eta(4t)^8 with poles only at the three cusps (h = -16 at the cusp 1/2,
  checked). The pole bounds pulled back from Gamma_0(2) give 13 free coefficients; the stricter bound in
  each cusp's own parameter gives 8. The readings have 5 to 8 counted charges (zeros at 0 to 2 included),
  so every fit is refused: nothing is left to test. With the duality's F-symmetry the form is
  Gamma_0(2)-invariant (F conjugates Gamma_0(4) to Gamma_0(2) cap Gamma^0(2), and the two generate
  Gamma_0(2)), so the space is the c = 72 one already done: kappa/E, which fails at charge 4.
- **Gamma_0(2), c = 48 to 120 in steps of 8 (shift s = c/16 in steps of 1/2), weights -10 to -14 in
  half steps.** A weight -w form is u^j/E summed over the j the pole bounds allow, E an eta quotient of
  weight w; a (c, w) is skipped when no such form reaches charge 3. Variants: with no F-symmetry, and,
  where E is F-symmetric (weight 12 at c = 56, 72, 88, 104, 120), with c_(-j) = +-2^(-12 j) c_j.
  168 (reading, c, weight, variant) cases: 118 had at least one charge left to test and all 118 fail;
  50 had nothing left to test and were refused. Free coefficients run from 3 to 13; tested charges from
  1 to 5. The most constrained cases fail too: c = 56 with the F-symmetry (3 free, the rule tested at 5
  charges), and c = 48 (4 free, the rule tested at 4).
- **Calibration.** The same scan on SU(2) (H = Z_0 - Z_e, charges 0 to 7: 1/4, 0, 6, 0, 81, 0, 800, 0)
  finds exactly one fit with a charge tested: shift 2, weight -12, 2 free and 6 tested, the known
  answer. No other (shift, weight) in the grid fits it.

Zero flux (the charge 3 sector) was not rescanned: it needs the full two-sector form under SL(2, Z),
and the odd-minus-even part, which is its necessary condition, already fails everywhere it can be
tested.

## What was done how

- By script (`out/modular_scan.txt`, 0 failures): the eta-quotient checks (u, h + 16 identity, F on u
  and E numerically), the SU(2) calibration, the Gamma_0(4) fits, the full scan table.
- By hand: that weight -w forms holomorphic on H are rational functions of the Hauptmodul over an eta
  quotient; the pole bounds (order at least -s in the Gamma_0(2) cusp parameter at every cusp); the
  Gamma_0(4) cusp data (widths 1, 4, 1; E has orders 3/2, 3, 3/2); the F-symmetry argument for
  Gamma_0(4).
- Assumed: the recorded counts of each reading; the same shift on both sides of the duality.
