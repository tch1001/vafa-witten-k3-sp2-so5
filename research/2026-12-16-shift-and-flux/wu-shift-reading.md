# Reading of Wu's shift (16 Dec 2026)

Thread: "Read Wu's nine-halves shift". Paper: Siye Wu, "S-duality in Vafa-Witten theory for non-simply laced gauge groups", arXiv:0802.2047v1 (14 Feb 2008, 14 pages, the only arXiv version).
Nothing in the repo was changed, committed or pushed.

## Result in three sentences

The number 9/2 is nowhere in the paper. It is what Wu's (4.13) gives when you put in rank 2 and K3, and Wu introduces (4.13) with the words "it is not possible to fix the constants ... uniquely. A possible solution is".
So in the paper it is a choice, and the paper names one other choice (footnote 2).
For SP2 specifically that other choice needs the SP2 side and the SO5 side to be two different series, so with the repo's shared zero-flux series 9/2 follows from Wu's central charge c = 72, and the assumption that actually carries the weight is c = 72 (pole order 3), which Wu "claims" from consistency checks and does not derive.

## How I read it

- Sections 3, 4, 5, both footnotes of Section 4, Appendix A (root lengths, Coxeter numbers) and (B.1) to (B.8): read line by line from the rendered arXiv HTML, equation by equation as images, then (4.3) to (4.19) and the two footnotes checked against PDF pages 7, 8 and 9.
- Sections 1 and 2: read once, not checked against the PDF.
- The earlier note quoted (4.11) and (4.13) from a summary. Both equation numbers are right.

## The equations, in Wu's order

Notation: r = rank, n = ratio of squared lengths of long and short roots, r_long and r_short = numbers of long and short simple roots, chi = Euler number, sigma = signature, q = exp(2 pi i tau).

Simply laced set-up (Section 3, PDF pages 5 and 6):

$$Z_v(\tau)=q^{-s}\sum_{k\in\mathbb Z-\frac12(v|v)}\chi(\overline{\mathcal M}_{k,v})\,q^k \tag{3.1}$$

Wu's only words on the origin of the prefactor: "The factor q^{-s} comes from the modification of the action to ensure S-duality in curved space", and s is "a linear combination of the Euler number chi and the signature sigma".

$$\hat Z_v(\tau)=\eta(\tau)^{-w}Z_v(\tau),\qquad \hat Z_v(\tau+1)=e^{-\pi\sqrt{-1}\,c/12-\pi\sqrt{-1}(v|v)}\hat Z_v(\tau),\qquad c=24s+w \tag{3.3, 3.4}$$

$$s=(r_{\mathfrak g}+1)\chi/24,\qquad w=-\chi,\qquad c=r_{\mathfrak g}\chi \tag{3.10}$$

(3.10) is introduced with "it is believed that" and is backed by the SU(2) and SU(N) examples (K3, CP^2, half K3, rational surfaces).

$$\sum_k\chi(\overline{\mathcal M}_{k,\tilde v}(\tilde X))q^k=\frac{q^{(r_{\mathfrak g}+1)/24}}{\eta(\tau)^{r_{\mathfrak g}+1}}\,\theta_a(\tau)\sum_k\chi(\overline{\mathcal M}_{k,v}(X))q^k \tag{3.13}$$

Wu: the eta power "comes from the boundary components of the moduli spaces included during compactification". Without the boundary, Kapranov's result (3.14) gives only the theta function, for any gauge group.

Non-simply laced (Section 4, PDF pages 7 to 9). Two sets of functions, Z_u for the algebra g and Z_mu for its Langlands dual, with their own prefactors:

$$Z_\mu(\tau)=q^{-\check s}\sum_{k\in\mathbb Z-\frac12(\mu|\mu)}\chi(\overline{\mathcal M}_{k,\mu})\,q^k \tag{4.2}$$

Theta functions, from Wu's companion paper [36] (arXiv:0802.2038):

$$\hat\vartheta_a(\tau)=\eta(\tau)^{-r_{\rm long}}\eta(n_{\mathfrak g}\tau)^{-r_{\rm short}}\vartheta_a(\tau),\qquad \hat\vartheta_a(\tau+1)=e^{-\pi\sqrt{-1}\,n_{\mathfrak g}r_{\mathfrak g}\check h({}^L\mathfrak g)/12h(\mathfrak g)+\pi\sqrt{-1}(a|a)}\hat\vartheta_a(\tau) \tag{4.5, 4.6}$$

The S law is an assumption. Wu: "Following (3.2) and (4.4), we assume that the partition functions transform under S according to"

$$Z_u\!\left(-\frac1{n_{\mathfrak g}\tau}\right)=\frac{n_{\mathfrak g}^{w_{\rm long}/2}}{|\mathcal Z|^{b_2/2}}\left(\frac{\tau}{\sqrt{-1}}\right)^{w/2}\sum_{\mu}e^{2\pi\sqrt{-1}\langle\mu|u\rangle/\sqrt{n_{\mathfrak g}}}Z_\mu(\tau),\qquad w=w_{\rm long}+w_{\rm short} \tag{4.7}$$

and the same with w_short for Z_mu.

$$\hat Z_u(\tau)=\eta(\tau)^{-w_{\rm long}}\eta(n_{\mathfrak g}\tau)^{-w_{\rm short}}Z_u(\tau),\qquad \hat Z_\mu(\tau)=\eta(\tau)^{-w_{\rm short}}\eta(n_{\mathfrak g}\tau)^{-w_{\rm long}}Z_\mu(\tau) \tag{4.8}$$

$$\hat Z_u(\tau+1)=e^{-\pi\sqrt{-1}\,c/12-\pi\sqrt{-1}(u|u)}\hat Z_u(\tau),\qquad \hat Z_u\!\left(-\frac1{n_{\mathfrak g}\tau}\right)=\frac1{|\mathcal Z|^{b_2/2}}\sum_\mu e^{2\pi\sqrt{-1}\langle\mu,u\rangle/\sqrt{n_{\mathfrak g}}}\hat Z_\mu(\tau) \tag{4.9}$$

$$c=24s+w_{\rm long}+n_{\mathfrak g}w_{\rm short},\qquad \check c=24\check s+w_{\rm short}+n_{\mathfrak g}w_{\rm long}\qquad\text{(text under (4.9))}$$

**Where the central charge comes from.** Wu first recalls Vafa and Witten's own proposal, c = c_1(g) chi with c_1(g) = dim g / (1 + dual Coxeter number), then writes "We would like to suggest different values of c and č so as to be compatible with the action of the Hecke group. We claim that (4.9) holds with"

$$c=n_{\mathfrak g}r_{\mathfrak g}\frac{\check h({}^L\mathfrak g)}{h(\mathfrak g)}\chi=(r_{\rm long}+n_{\mathfrak g}r_{\rm short})\chi,\qquad \check c=n_{\mathfrak g}r_{\mathfrak g}\frac{\check h(\mathfrak g)}{h(\mathfrak g)}\chi=(r_{\rm short}+n_{\mathfrak g}r_{\rm long})\chi \tag{4.11}$$

The support offered is: (i) "As chi(X~) = chi(X) + 1, this is consistent with the factorisation"

$$\hat Z_{\tilde X,\tilde u}(\tau)=\hat\vartheta_a(\tau)\hat Z_{X,u}(\tau) \tag{4.12}$$

and (ii) the check in (4.15) to (4.19) that the matrices then satisfy the Hecke group relations.

**Where the shift comes from.** The very next sentences (PDF page 8): "With the lack of mathematical examples in the non-simply laced case, it is not possible to fix the constants s, š, w_long, w_short uniquely. A possible solution is"

$$w_{\rm long}=-\frac{r_{\rm long}}{r_{\mathfrak g}}\chi,\qquad w_{\rm short}=-\frac{r_{\rm short}}{r_{\mathfrak g}}\chi,\qquad s=\frac{1+r_{\mathfrak g}^{-1}}{24}c,\qquad \check s=\frac{1+r_{\mathfrak g}^{-1}}{24}\check c \tag{4.13}$$

$$\sum_k\chi(\overline{\mathcal M}_{k,\tilde u}(\tilde X))q^k=\left(\frac{q^{(r_{\rm long}+n_{\mathfrak g}r_{\rm short})/24}}{\eta(\tau)^{r_{\rm long}}\eta(n_{\mathfrak g}\tau)^{r_{\rm short}}}\right)^{1+r_{\mathfrak g}^{-1}}\theta_a(\tau)\sum_k\chi(\overline{\mathcal M}_{k,u}(X))q^k \tag{4.14}$$

(and the mirror formula for mu). Wu's comment: "the fractional powers of the eta functions suggest that a more sophisticated compactification of the moduli spaces is necessary when the group is non-simply laced. It is possible [footnote 2] to achieve integer powers at the expense of losing the symmetry between g and Lg. Then the moduli spaces M_{k,u} and M_{k,mu} would have to be compactified differently."

## Putting in SP2 on K3

C_2 = sp(4): r = 2, n = 2, r_long = r_short = 1, h = 4, dual Coxeter number 3 for both C_2 and B_2. K3: chi = 24, sigma = -16.

- (4.11): c = č = 3 chi = 72. The hatted functions start at q^(-c/24) = q^(-3). This is the repo's "pole order 3".
- (4.13): w_long = w_short = -12, so the normaliser is eta(tau)^12 eta(2 tau)^12, as in the repo.
- (4.13): s = š = (3/2)(72)/24 = **9/2**.

Equivalently 9/2 = c/24 + chi/16 = 3 + 1/2 + 1: three from the central charge, one half from eta(tau)^12, one from eta(2 tau)^12.
So the shift is fixed by a central charge and a split of the modular weight, with Euler number terms only. Wu allows signature terms in principle but his values have none.

The repo uses this correctly: Z_Sp = Z_0 / 2 and Z_SO5 = sum over fluxes follow from Wu's (2.6), (2.10); the factor 2^(-18) tau^(-12) follows from (4.7) with n^(w_long/2) = 2^(-6), |Z|^(b_2/2) = 2^11 and the halving.

## Every alternative the paper mentions

1. **Footnote 2 (PDF page 8), the integer-power option.** "For example, the first factors on the right hand sides of the two equations in (4.14) can be replaced by

   $$\frac{q^{(r_{\mathfrak g}+1)/24}}{\eta(\tau)^{r_{\mathfrak g}+1}}\qquad\text{and}\qquad\frac{q^{n_{\mathfrak g}(r_{\mathfrak g}+1)/24}}{\eta(n_{\mathfrak g}\tau)^{r_{\mathfrak g}+1}}$$

   respectively." Wu gives no constants for it. Working them out (my arithmetic, same c and č, same (4.12)):

   $$w_{\rm long}=-(1+r_{\rm short})\chi,\quad w_{\rm short}=r_{\rm short}\chi,\quad s=\frac{(r_{\mathfrak g}+1)\chi}{24},\quad \check s=\frac{n_{\mathfrak g}(r_{\mathfrak g}+1)\chi}{24}$$

   For rank 2 on K3: shifts **3 and 6** (one side each), normalisers eta(tau)^48 / eta(2 tau)^24 and eta(2 tau)^48 / eta(tau)^24. The paper does not say which side gets which.

2. **Vafa and Witten's original central charge**, c = c_1(g) chi, recalled before (4.11). For sp(4), c_1 = 10/4, so c = 60 on K3, pole order 5/2. Wu rejects it in footnote 3 (PDF page 9) only for F_4 and G_2: "If c = c_1(g) chi, then (4.16) would be e^{4 pi i chi/15} for F_4 and e^{3 pi i chi/5} for G_2." He does not say it fails for B_r or C_r. (I did not open Vafa and Witten section 3.3.)

3. Nothing else. No third set of constants, and no worked example for any non-simply laced group on any surface.

## Is 9/2 forced? What the paper's own constraints fix (my inference, not Wu's words)

The paper's constraints are the two relations under (4.9), the values (4.11), and total weight w_long + w_short = -chi (true of both (4.13) and footnote 2). Four unknowns, three constraints. For rank 2 on K3 the one-parameter family is

$$w_{\rm short}=-24t,\quad w_{\rm long}=-24(1-t),\quad s=4+t,\quad \check s=5-t,\qquad s+\check s=9 .$$

t = 1/2 is (4.13); t = -1 and t = 2 are footnote 2 read in its two directions. Only the sum s + š = 9 is fixed.

For rank 2 there is one more fact. B_2 and C_2 are the same Lie algebra, SO(5) = Sp(4)/Z_2, the dual Coxeter numbers agree, and for r = 2 Wu's (4.17) gives (u|u) = x^2 and (mu|mu) = y^2. So {Z_u} and {Z_mu} are generating functions for the same bundles on the same moduli spaces.

- If they are the same series (the repo's shared zero-flux series, one vector (z_0, z_even, z_odd)), then s = š, the two lines of (4.7) must coincide, so w_long = w_short, and s = š = 9/2. **Given Wu's c = 72, 9/2 is then forced.**
- An unequal split is possible only in the way Wu himself states: the two sides "compactified differently". Then the SP2 series and the SO5 zero-flux series are different series, the shifts are 3 and 6, and the bridge as built (shared series, eta^12 eta^12) does not apply. The repo's own warning, strict SO5 count -717/8 against SP2 count 0 at charge 1, points the same way.

So the live assumption is not (4.13) but (4.11), c = 3 chi. How well is that pinned down?

- The Hecke check (4.15) to (4.19) uses c and č only through c + č. For B_r, C_r it needs c + č = 3 r chi mod 12. On K3 with c = č that is c = 0 mod 6: 48, 60, 66, 72, 78, 84, 96 all pass. It does not select 72.
- The blow-up check (4.12) fixes how c changes when chi goes up by one. A blow-up also lowers sigma by one, so chi + sigma is unchanged, and a term b (chi + sigma) in c is invisible to it.
- Together: c = 3 chi + 3 j (chi + sigma), any integer j, passes both of Wu's checks on every four-manifold. On K3 (chi + sigma = 8) that is c = 72 + 24 j, pole order 3 + j, shift 9/2 + j. j = 1 is shift 11/2, the row of the earlier table where 2400 is no longer a contradiction.
- What excludes j != 0 in Wu is only the analogy with the simply laced formula c = r chi, where examples settle it. For non-simply laced groups there are no examples, as Wu says.

## Does the derivation apply to K3 with SP2 and SO5?

- Formally yes. Wu's hypotheses hold: K3 is simply connected, and r (chi + sigma)/4 = 4 is an integer (B.8).
- But the paper contains no K3 statement for a non-simply laced group. The Conclusions list it as open: "One of the important problems is to compute the partition functions, either mathematically for simple examples of four-manifolds such as K3". Everything K3-specific in the repo is substitution into (4.11) and (4.13).
- Wu does not say which compactification his Euler numbers refer to. With (4.13) the rank 2 blow-up factor is (q^(1/8) / (eta(tau) eta(2 tau)))^(3/2), fractional powers, and Wu reads that as needing "a more sophisticated compactification". The repo feeds in strict sheaf-type counts (5/32, 0, 15/2, 2400). Nothing in the paper says those counts are the ones the symmetric normalisation describes.
- The S law (4.7) itself is assumed by analogy with the theta functions, not derived.

## Small things noticed

- (4.9), second line, has e^{+pi i č/12}; (4.15) has e^{-pi i č/12}. One is a sign typo. Irrelevant on K3, where č/12 = 6.
- (4.18) prints chi/4 where r chi/4 is needed to match (4.16) and (4.19). Irrelevant here.
- Under (4.11) Wu writes "formula (3.3) holds if c = c_1(g) chi"; the T law is (3.4).

## What I could not read

- The published version, JHEP 05 (2008) 009. Only arXiv v1 was read; the journal text may differ.
- Wu's reference [36], arXiv:0802.2038, the source of (4.4) and (4.6).
- Vafa and Witten section 3.3 (the c_1(g) proposal) and Kapranov's paper.
- shift-derivation.md and shift-literature.md did not exist yet when this was written, so nothing here is checked against them.

## Suggested next checks

1. An independent argument for the central charge of SP2 (pole order 3 against 4, or 5/2), since that is the one number everything hangs on.
2. SP2 charges 4 to 7. The zero-flux function is a Laurent polynomial in h with powers 3 to -3, seven numbers, so charges 0 to 6 fix it and charge 7 tests the pole order with no SO5 input at all.
