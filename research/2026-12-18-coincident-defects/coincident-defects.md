# Coincident point defects on a stable SP2 bundle, counted the stringy way (18 Dec 2026)

Question (from the three-defect note): the stringy count of one point defect on a stable SP2 bundle is 2. What is it for two and three coincident defects, done two ways, and does the growth look like 9/4 kinds of defect (shift 9/2), 3 kinds (shift 6) or 2 kinds (shift 4)?

## 1. Result

- Stringy count of 1, 2, 3 coincident defects on a stable SP2 bundle: **2, 29/5, 58/5**. For SU(2) the same code gives 2, 5, 10, the Hilbert scheme values.
- The counts fit a closed form that the method gives for every number of defects: local series **prod (1-q^m)^-2 (1-q^2m)^-4/5**. Two kinds of defect exactly as for SU(2), plus 4/5 of a kind at even lengths, which comes from instantons in the short-root SU(2) subgroups. For SP(n) the 4/5 is 2n(n-1)/(2n+1).
- Growth: **12/5 kinds**. Not 9/4 (shift 9/2), not 2 (shift 4), not 3 (shift 6), not the rule's 4 (shift 8). A factor growing like 12/5 kinds needs shift 24/5, so the smallest half-integer shift it allows is 5.
- On K3 the factor is 48, 6216/5, 114368/5, ...: **fifths** from two defects on, and as an eta quotient eta(tau)^-48 eta(2tau)^-96/5 with leading power q^-18/5. It cannot be a modular factor of the bridge at any shift. The stringy count is therefore not the weight the bridge sees, although it reproduces SU(2).
- Charges 4 and 5 against the bridge at shift 9/2: no fit (section 6). At charge 4 only the odd class moves.
- 119/4 against 2400: still open. This note removes the stringy count as a way to 9/2; it gives no number of its own for SP2 at charge 3 (section 7).

## 2. Local model and the formula (by hand)

Near "stable SP(n) bundle with k point defects at one point", the Uhlenbeck space is, across the bundle directions, the cone X_k = centred space of SP(n) instantons of charge k on C^2 with point-like ones included. ADHM data: K = C^k with a symmetric form, B1, B2 self-adjoint and traceless on K, J in K (x) W with W = C^2n symplectic, [B1, B2] + (J, J) = 0, modulo O(k). dim X_k = 2k(n+1) - 2. For n = 1 this is SU(2). The stringy count phi_k is the stringy Euler number of X_k at its vertex (the other strata of X_k have Euler number 0 by scaling).

Formula. Let C* act on X_k by scaling, w_k = k(n+1) - 1 times the sum of the two axis weights = weight of the volume form. Blowing up the vertex with these weights gives a line bundle over the quotient P_k = [X_k minus vertex / C*] with discrepancy w_k - 1, so

    phi_k = E_k / w_k,   E_k = stringy orbifold Euler number of P_k.

E_k is the integral over P_k of a local value: at a point y where P_k is a finite quotient, the number of conjugacy classes of the stabiliser of y in O(k) x C*; at a point with a cluster of m >= 2 coincident point defects, that times phi_m (the stabiliser acts on the cluster's slice through a connected group).

Checks of the formula on known cases: C^d gives 1; C^2n modulo +-1 gives 2; the minimal nilpotent orbit of sl_N gives N; the symmetric product of C^2 gives the numbers of partitions (by script, n = 0); SU(N) at charge 2 gives N(N+3)/2 (by hand, encoded); SU(N) at every charge gives prod (1-q^m)^-N (method C below).

## 3. Three ways of computing E_k

**Method A, torus localisation (script, k = 1, 2, 3).** The torus (two axis weights and the maximal torus of SP(n)) acts on P_k; E_k is the sum of local values over its fixed points, which are the one-dimensional torus orbits in X_k. The list (by hand, from the characters of the torus on the ADHM data; for k = 2 it is the list of one-dimensional orbits of a hypertoric variety):

- points on a coordinate axis, trivial bundle. For k = 3 this is a line of configurations with three special ones;
- an instanton in a long-root SP(1) (2n slots) of charge 1, 2 or 3, with stabiliser of order 2, 3, 4, and the remaining points at the origin;
- a charge 1 instanton in a short-root SU(2) (2n(n-1) orbits; it has SP charge 2), stabiliser of order 2, and the remaining point at the origin.

The script builds one representative of each, finds its stabiliser among monomial matrices by brute force, and counts conjugacy classes. SP2: E_1 = 8, E_2 = 58, E_3 = 928/5 over w = 4, 10, 16. A second C*, with weights (1, 3) on the axes, gives the same phi.

**Method B, sector enumeration (two defects).** P_2 is an orbifold, so E_2 is the sum, over the 8 conjugacy classes (g, c) of O(2) x C* that fix something, of the Euler number of the fixed locus modulo the centraliser. Each fixed locus is a projective space, a product, or a quotient of one by an involution, and its Euler number is read off from that (by hand, encoded in the script). SP2: 18 + 6 + 2 + 8 + 6 + 2 + 8 + 8 = 58. The script checks that A and B agree in each of the 8 sectors for n = 1..4.

**Method C, generating function (every k).** Write F = sum phi_k q^k = prod (1-q^m)^(-c_m). The points-on-an-axis part of E_k has a closed form, 2 [q^k] (F D - F + 1) with D = sum_m c_m q^m / (1-q^m)^2, from a Burnside count of coloured configurations on a line (by hand). The script checks it against the stratified brute-force sum of method A at k = 2 and 3 (10, and 20 + 4 phi_2). The rest of E_k is sum_j R_j phi_(k-j), with R_j = sum of stabiliser orders over the torus-fixed orbits of honest instantons of charge j. Together:

    sum over m dividing k of  c_m ((n+1) m - k/m)  =  R_k / 2.

A torus-fixed orbit of honest instantons is fixed by a subtorus of the gauge torus of corank one, so the instanton lives in one root SU(2) (by hand). For SU(2) the known answer prod (1-q^m)^-2 means R_k = 4 sigma(k) (the script finds 4, 12, 16 at k = 1, 2, 3 directly). Hence for SP(n): R_k = 4n sigma(k) from the n long roots plus 4n(n-1) sigma(k/2) from the n(n-1) short roots, whose instantons cost twice the charge. Solving gives c_m = 2 for m odd and 2 + 2n(n-1)/(2n+1) for m even. The same argument for SU(N), with N(N-1)/2 roots, gives c_m = N at every charge, the known Gieseker answer; that is the calibration of the whole chain at every charge.

For three defects, A and C share the instanton list but not the axis part, which is where the delicate strata sit.

## 4. The counts

| coincident defects | 1 | 2 | 3 | 4 (closed form) |
|---|---|---|---|---|
| SU(2), stringy = Hilbert scheme | 2 | 5 | 10 | 20 |
| SP2, stringy | 2 | 29/5 | 58/5 | 638/25 |
| 9/4 kinds | 2.25 | 5.91 | 12.49 | |
| Phi = (eta(tau) eta(2tau))^-36, per point | 3/2 | 39/8 | 131/16 | |
| 3 kinds | 3 | 9 | 22 | |
| rule, 4 kinds | 4 | 14 | 40 | |

SP(n) in general: phi_2 = (2n^2 + 8n + 5)/(2n + 1), phi_3 = 2 phi_2.

## 5. Kinds and shift

Matching each SP2 count alone to prod (1-q^m)^-K gives K = 2, 2.22, 2.16. The closed form settles the growth: prod (1-q^m)^-a (1-q^2m)^-b grows like a + b/2 kinds, so K = 2 + 2/5 = 12/5. The bridge at shift s can only carry a factor growing like s/2 kinds, so the stringy factor asks for shift at least 24/5: the smallest allowed is 5, and 9/2 is out by a small margin (12/5 against 9/4). Under the rule's 4 kinds the bound was 8.

It is also not a consistent factor at shift 5 or anywhere else: a factor eta(tau)^-a eta(2tau)^-b fits the bridge only if a = b, and here a = 48, b = 96/5.

## 6. Charges 4 and 5

Totals = the rule's bundle rows (charge 7 note) times a defect factor, the same on every row (an assumption; the factor was derived for stable bundles only).

| | odd, charge 4 | even, charge 4 | odd, charge 5 | even, charge 5 |
|---|---|---|---|---|
| stringy factor, every bundle 1 | 288 | 306 | 559299/5 | 112416 |
| stringy factor, pairs at 1/2 | 150 | 168 | 403359/5 | 81216 |
| Phi, every bundle 1 | 285 | 306 | 216843/2 | 108744 |
| rule as counted | 348 | 306 | 129561 | 128256 |
| bridge at shift 9/2 | 1059/8 | 1035/8 | 81483 | 162915/2 |

At charge 4 the stringy factor changes only the odd class: one defect on the charge 3 object counts 48 x 1/4 = 12, against 9 with Phi and 24 with the rule. Odd minus even comes out negative (-18, then -2781/5), where the bridge wants 3 and 51/2. The even class at charge 4 has no defects at all, so no defect count can move it from 306 (or 168): the miss is in the bundle rows, as the three-defect note found. Fifths appear at charge 5, and no bridge value has a 5 below the line.

## 7. What this means for 119/4 against 2400

- SP2 at charge 3 is made of defects on the trivial bundle only. The trivial bundle is not stable, so the stringy count of this note does not apply to it and gives no third number beside 119/4 and 2400.
- The lead was: a geometric defect count with 9/4 kinds would make shift 9/2, hence 119/4, consistent. The stringy count is the natural candidate and it is not that: 12/5 kinds, fifths, not a modular factor.
- So there are now two defect counts that both reproduce SU(2): the rule (4 kinds, whole numbers, shift at least 8) and the stringy count (12/5 kinds, fifths, shift at least 5). Neither is compatible with the bridge at 9/2, and the stringy one is not compatible with the bridge at all. Nothing here speaks for 119/4; nothing here tests 2400 directly.

## 8. Status of each statement

Established by script (33 checks, exact fractions): the stabiliser groups and class numbers of every representative; E_1, E_2, E_3 and phi for n = 1..4; the SU(2) values 2, 5, 10; the n = 0 values 2, 3; agreement of methods A and B in all 8 sectors; the axis formula of method C at k = 2, 3; the solution of the recursion (SU(N) and SP(n) to charge 16); the K3 numbers and the tables above.

By hand: the identification of the local model with the Uhlenbeck slice (standard, assumed); phi = E/w; the two rules for the local value; the list of torus-fixed orbits; the Euler numbers of the 8 fixed loci in method B; the Burnside derivation of the axis formula; the reduction of fixed instantons to root SU(2)s; R_k = 4 sigma(k) for SU(2) beyond k = 3 (inferred from the Hilbert scheme answer, not enumerated). Short-root orbits are tested only at charge 2 (methods A and B); SU(2) and SU(N) cannot test the doubling of their charge.

Conjecture or assumption: that the stringy count is the weight Vafa-Witten theory gives a defect (this note is evidence against it for SP2); that one defect factor multiplies every bundle row, including strictly semistable ones; the growth bound itself (no negative strata), as in the bridge audit.

## 9. One next test

Compute the weight the rule's own sheaf model gives a single point defect on a stable SP2 bundle from its deformation theory: tangent and obstruction spaces at a one-defect symplectic sheaf, and the Behrend weight of that stratum. 4 per point confirms the rule, 2 would give the stringy count, 3/2 the factor Phi. It is one local number, it separates the three readings (they agree on SU(2), where all give 2), and it needs no global count.

(A direct enumeration of four coincident defects, target 638/25 with SU(2) at 20, would check the closed form but would not bear on the bridge.)

Files: `research/2026-12-18-coincident-defects/` in the repo (`scripts/coincident_defects.py`, `scripts/stab.py`, `output/coincident_defects.out.txt`).
