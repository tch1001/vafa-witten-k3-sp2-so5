# Sp(2) low charges (0, 1, 2) against S-duality: quick check

16 Dec 2026, about 11:15 to 11:30 UTC. Written by the "SP2 low-charge comparison" task session.
Read-only on the repo (HEAD cc5f6ac, nothing edited or pushed). Exact arithmetic in
`sp2-low-charge-check.py` next to this note (standard library, run with `python3 -I`).

## Question

The strict rule gives X = 5/32, 0, 15/2, 2400 at charges 0 to 3. Charge 3 was compared with a
duality target, 119/4. Were charges 0, 1, 2 ever compared with an independent duality-side number?

## Answer

No, and under the repo's bridge they cannot be. All three are inputs.

Bridge assumptions used (same as README, work/k3-main.md section 6, outputs/sp2-so5-first-test.html):
Wu's symmetric normalization, the weight-zero functions f, g on Gamma_0(2) with poles of order at most
three at the two cusps, f(W tau) = g(tau)/4096, nonzero SO(5) flux counts 0, 0, 0 at charges 0 to 2 and
1/4 per odd class at charge 3, and a shared zero-flux series through charge 3.

Why they are inputs: after multiplying by eta(tau)^12 eta(2 tau)^12 the Sp(2) series is
q^-3 P X = c3 h^3 + c2 h^2 + c1 h + c0 + c-1/h + c-2/h^2 + c-3/h^3. The three polar coefficients are

    c3 = X0,   c2 = X1 + 60 X0,   c1 = X2 + 36 X1 + 366 X0.

Duality exchanges the two cusps. It ties c-j to cj and fixes c0, but puts no condition on c1, c2, c3.
So X0, X1, X2 are exactly the free numbers. The charge-3 target is built from them:

    X3 = 256 - 872 X0 + 222 X1 - 12 X2 = 256 - 872(5/32) + 222(0) - 12(15/2) = 119/4.

Checked by exact linear algebra: with the flux-refined law (the 3x3 matrix in outputs/sp2-so5-checks.py)
and the repo's nonzero-flux counts through charge 3, the solution space has dimension exactly 3, and
every triple (X0, X1, X2) tried, including arbitrary rationals, gives a unique consistent solution.
Without the nonzero-flux counts there are 11 free numbers: the 9 polar coefficients of the three
sectors (charges 0 to 2 in each) plus 2 more. The first constraint of any kind is at charge 3.

## What can still be checked at low charge

| Charge | Sp(2) strict rule | Second number available | Verdict |
|---|---:|---|---|
| 0 | 5/32 | Same flag rule on the trivial SO(5) bundle: 5/32 | Agrees, but automatically. so(5) = sp(4) and the parabolics correspond, so this tests nothing. |
| 1 | 0 | Repo's tentative strict SO(5) zero-flux count: -717/8 (duality-investigation.md section 8). Repo's working value in Bu's self-dual complex model for Sp(2): -9/4 (k3-main.md section 7). | Does not agree with the shared-zero-sector assumption. Already recorded in the repo as provisional. Different compactifications, so not a duality verdict on the value 0. |
| 2 | 15/2 | None. No SO(5) zero-flux count at charge 2 exists in the repo. | Nothing to compare. |

One quick web search found no published Sp(2)/SO(5) K3 series to compare with. I did not read further
literature.

Side remark: 1/4 and 5/32 are the z and z^2 coefficients of (1-z)^(-1/4). That is a pattern in the
rule's own rank series at charge 0, not an outside check.

## New consistency check: the completed series

Under the same assumptions that give 119/4 (no extra ones), the whole Sp(2) zero-flux series is fixed
by X0, X1, X2:

    c-j = 2 * 4096^(j-1) * cj  (j = 1, 2, 3),   c0 = 256.

As linear forms:

    X3 =     256 -      872 X0 +   222 X1 -  12 X2
    X4 =    3072 +    85311 X0 -  4728 X1 +  92 X2
    X5 =   26112 -  1543680 X0 + 67709 X1 - 448 X2
    X6 =  169984 + 93955904 X0 + 49296 X1 + 3927 X2

For the repo's inputs (5/32, 0, 15/2) the completed series is

    5/32, 0, 15/2, 119/4, 546939/32, -218448, 29760093/2, 2131254195/4, ...

Charge 5 is negative. With X0 = 5/32 and X1 = 0 it is -215088 - 448 X2, so negative for every
nonnegative charge-2 value. With X1 = 0 and X2 >= 0, a nonnegative charge 5 needs X0 <= 17/1005
(about 0.017), far below 5/32.

How to read this: it is a warning sign about the low inputs and the bridge taken together, not a
proof that any one of them is wrong. The known K3 series for SU(N) have nonnegative coefficients, but
this rule uses signed weights, so a negative coefficient is not forbidden. The inference that
negativity is a problem is mine. The direct value 2400 plays no role in this check.

The completed series was cross-checked against the repo's own one-sided identities
(duality-investigation.md section 6): C3(A) = 2^24 b0, C4(A) = 0 and L(B) = 4096 L(A) all hold exactly.

## Where the low charges could be tested independently

Duality maps the three low Sp(2) charges to nonzero-flux SO(5) counts at charges 4, 5, 6. Using the
flux-refined law (one more assumption than the global test: each flux class transforms by the 3x3
matrix), for one even nonzero flux class

    U_e(4) = 732 X0 + 72 X1 + 2 X2
    U_e(5) = 517872 X0 + 10784 X1 + 72 X2
    U_e(6) = 63550712 X0 + 541200 X1 + 1380 X2

and one odd class is the same plus 3, 51/2, 166 (the odd minus even difference is q^3/(4P) exactly).
For the repo's inputs: even 1035/8, 162915/2, 39760595/4 and odd 1059/8, 81483, 39761259/4 at charges
4, 5, 6. Nobody has computed these sectors beyond charge 3. An independent count of a single even
class at charge 4 would be the first real test of the low-charge values: it should equal 1035/8.
I made no estimate of that count.

## Not done

- No new geometric count. No check of the bridge assumptions themselves.
- Lean was not involved. Repo scripts run from a scratch copy: sp2-so5-first-test.py passes.
