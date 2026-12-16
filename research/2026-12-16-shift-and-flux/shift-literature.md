# Literature survey: how the shift is fixed for SP2 = Sp(4) and SO(5) on K3 (16 Dec 2026)

Thread: "Survey papers on the shift". Nothing in the repo was changed, committed or pushed.
Companion notes: `wu-shift-reading.md` (Wu read line by line), `so5-sanity-check.md` (the clash),
`shift-derivation.md` (not written yet when this was finished, 13:20 UTC).

## Result in four sentences

No paper computes or fixes the Vafa-Witten shift for Sp(4), SO(5) or any other non-simply-laced group, on K3 or anywhere else.
Wu's 9/2 is the only value that appears in print, and Wu offers it as "a possible solution".
The only other published proposal is Vafa and Witten's own guess for the central charge, which Wu sets aside; taken literally it gives a smaller shift, 7/2.
Nothing published supports a shift above 9/2, and nothing published excludes one either: every consistency check in the literature sees the shift only modulo 1.

## How this was read

Four helper agents read the papers in parallel and I checked the load-bearing statements again at the source.
arXiv could only be read through a fetch tool whose reader paraphrases; equations below are as that reader returned them unless marked **verbatim** (read directly from the rendered page).
"Twice" means two separately worded fetches, or two helpers independently, agreed. Anything read once is marked "once". Section 8 lists what was only skimmed or not opened.

## 1. Candidate shifts for SP2 / SO5 on K3

Notation: $Z(\tau)=q^{-s}\sum_k \chi(\mathcal M_k)\,q^k$, $q=e^{2\pi i\tau}$, K3 has $\chi=24$, $\sigma=-16$. For $B_2=C_2$: rank $r=2$, $n=2$, $r_{\rm long}=r_{\rm short}=1$, $\dim=10$, $h^\vee=3$.

| shift $s$ | where it comes from | status | what the earlier bridge does with it (table in `so5-sanity-check.md`) |
|---|---|---|---|
| 3 | "rank + 1" (the ADE convention of Sasaki, eq. 2.1) or $h^\vee$, extended naively; also one side of Wu's footnote 2 (the other side is then 6) | my extrapolation; Wu's footnote gives no constants | predicts charge 2 = 6015/128, not 15/2 |
| 7/2 | Vafa-Witten's conjecture $c=c_1(G)\chi$ with their own $c=24s+w$, $w=-\chi$ | "tempting ... to conjecture", never checked; Wu shows it fails the Hecke relations for $F_4$ and $G_2$ | predicts charge 2 = 555/16 |
| 4 | (a) Vafa-Witten's $c=60$ put into Wu's relation with the even weight split; (b) the "gap" argument: first charge with non-negative instanton dimension, $12k-40\ge 0$ | both are my inferences from published formulas | predicts charge 3 = -40945/64 |
| **9/2** | Wu (4.11) + (4.13) | "A possible solution"; forced by Wu's $c=72$ once the two sides share one series (see `wu-shift-reading.md`) | 119/4 against 2400 |
| 11/2 | in no paper | passes the same two checks as 9/2 (see `wu-shift-reading.md`) | 2400 allowed as an input |

So every alternative that has any published basis is **smaller** than 9/2 and makes the clash with the direct counts worse. A larger shift has no source.

## 2. Wu, the baseline

Siye Wu, "S-duality in Vafa-Witten theory for non-simply laced gauge groups", arXiv:0802.2047 (JHEP 05 (2008) 009). Sections 3 and 4 read (twice by fetch here; line by line in `wu-shift-reading.md`).

$$c=(r_{\rm long}+n_{\mathfrak g}r_{\rm short})\chi,\qquad \check c=(r_{\rm short}+n_{\mathfrak g}r_{\rm long})\chi \tag{4.11}$$

$$w_{\rm long}=-\frac{r_{\rm long}}{r_{\mathfrak g}}\chi,\quad w_{\rm short}=-\frac{r_{\rm short}}{r_{\mathfrak g}}\chi,\quad s=\frac{1+r_{\mathfrak g}^{-1}}{24}\,c,\quad \check s=\frac{1+r_{\mathfrak g}^{-1}}{24}\,\check c \tag{4.13}$$

with, in the text under (4.9), $c=24s+w_{\rm long}+n_{\mathfrak g}w_{\rm short}$ and $\check c=24\check s+w_{\rm short}+n_{\mathfrak g}w_{\rm long}$.
For rank 2 on K3: $c=\check c=72$, $s=\check s=9/2$. For simply laced groups the same formulas give $s=(r+1)\chi/24$ (Wu's (3.10), introduced with "it is believed").

- Before (4.13): "it is not possible to fix the constants $s$, $\check s$, $w_{\rm long}$, $w_{\rm short}$ uniquely. A possible solution is".
- Footnote 2: the eta factors in the blow-up formula (4.14) can instead be $q^{(r+1)/24}/\eta(\tau)^{r+1}$ and $q^{n(r+1)/24}/\eta(n\tau)^{r+1}$ "respectively". Worked out (my arithmetic, agrees with `wu-shift-reading.md`): shifts 3 and 6 on K3 for rank 2.
- Footnote 3: with Vafa-Witten's $c=c_1(\mathfrak g)\chi$ the Hecke relation (4.16) would give $e^{4\pi i\chi/15}$ for $F_4$ and $e^{3\pi i\chi/5}$ for $G_2$. Nothing is said about $B_r$, $C_r$.
- No worked example for any group on any manifold. The conclusions list computing K3 as an open problem.

Companion paper, Wu, "Miniscule representations, Gauss sum and modular invariance", arXiv:0802.2038 (once): theta functions weighted by $\eta(\tau)^{-r_{\rm long}}\eta(n\tau)^{-r_{\rm short}}$ and the Hecke group relations. It does not fix $s$.

## 3. Simply laced physics papers: where the shift comes from

**Vafa, Witten, "A strong coupling test of S-duality", hep-th/9408074.** Section 3 read twice by fetch; four passages of sections 3 to 5 read verbatim by a helper. Sections 4.2 to 4.4 and 6 not read.

- $Z=\frac{q^{-s}}{\#Z(G)}\sum_n\chi(\mathcal M_n)q^n$ (eq. 3.3, number from one fetch). The shift is a shift "in the zero point of the instanton number", from unknown c-number terms in the action of the form $e(\tau)\chi+f(\tau)\sigma$. It is fixed by examples (K3, $\mathbb{CP}^2$), not derived.
- $c=24s+w$, with $\hat Z=\eta^{-w}Z\sim q^{-c/24}$. From $(ST)^3=1$: $c=(N-1)\chi$ mod 4 for SU(N).
- **Verbatim:** "The same mod 4 condition can be shown for simply laced groups with (N−1) replaced by the rank of the group. For non-simply laced group G, it is tempting given the analogy with conformal field theory to conjecture that $c=c_1(G)\chi$ where $c_1(G)=\dim G/(1+h(G))$ is the central charge of the WZW theory with target G at level 1 ($h(G)$ is the dual Coxeter number of G)."
- With their $w=-\chi$ (which they say looks independent of the gauge group): $s=(c_1(G)+1)\chi/24$. For Sp(4), SO(5): $c_1=5/2$, $c=60$, **$s=7/2$**. The last step is my arithmetic; each ingredient is theirs. **Disagrees with 9/2.**
- K3, SU(N), N prime (end of section 4.1; equation number not obtained):
  $$Z_0=\frac1{N^2}G(q^N)+\frac1N\sum_{b=0}^{N-1}G(\omega^bq^{1/N}),\qquad G=\eta^{-24},\ \omega=e^{2\pi i/N}.$$
- **Verbatim**, why the leading power is $q^{-N}$: "For SU(N) the dimension of instanton moduli space on K3 is 4kN − 4(N²−1), so after the trivial instanton at instanton number 0, instantons appear first at k = N. That agrees with the fact that in the above formula $Z_0\sim q^{-N}/N^2+O(1)$ with a gap between $q^{-N}$ and $q^0$."
- Section 5: the $G(q^N)/N^2$ term is the Higgs vacuum of the mass-deformed theory and the $N$ other terms are the confining vacua.

**Minahan, Nemeschansky, Vafa, Warner, "E-strings and N=4 topological Yang-Mills theories", hep-th/9802168** (once). Prefactor $q^{-n\chi/24}$ (eq. 3.1); K3 as a Hecke sum (eq. 3.7)
$$Z_n(\tau)=\frac1{n^2}\sum_{ad=n,\ 0\le b<d}d\,Z_1\!\Big(\frac{a\tau+b}{d}\Big),$$
from $n$ heterotic strings. U(n), SU(n) only. Silent on 9/2.

**Labastida, Lozano, "The Vafa-Witten theory for gauge group SU(N)", hep-th/9903172** (once, noisy). Weight $-\chi/2$ (eq. 5.22), $Z_{SU(N)}(-1/\tau)=N^{-\chi/2}(\tau/i)^{-\chi/2}Z_{SU(N)/\mathbb Z_N}(\tau)$ (eq. 5.24). SU(N) only. Silent.

**Dijkgraaf, Park, Schroers, "N=4 supersymmetric Yang-Mills theory on a Kähler surface", hep-th/9801066** (once, noisy). SU(2), SO(3) only (eq. 6.1, 6.2). Silent.

**Sasaki, "Hecke operator and S-duality of N=4 super Yang-Mills for ADE gauge group on K3", hep-th/0303121** (twice, two helpers), and **Jinzenji, Sasaki, "An approach to N=4 ADE gauge theory on K3", hep-th/0203179** (once).

- $$Z^X_v(\tau):=q^{-\frac{(r+1)\chi(X)}{24}}\sum_k\chi(\mathcal M(v,k))\,q^k \tag{2.1}$$
  for every ADE group, "required by modular property". So for $D_n$ and $E_n$ the convention is rank + 1, not $h^\vee$ (E_8 starts at $q^{-9}$, not $q^{-30}$).
- Reason given in hep-th/0203179 (eq. 3.2, once): $\chi(\mathrm{ALE}(\mathcal G))=r+1$.
- Gap condition (eq. 2.3, once): $\dim\mathcal M_k=4h(k-r)-4r$, so irreducible instantons need $k\ge r+1$.
- The construction does not reproduce the leading term for $E_6$ (starts at $q^{-9}$, not $q^{-7}$) and for $D_{4N+1}$ (once).
- Nothing on B, C, F, G. A naive "rank + 1" reading gives 3 for SP2 (my extrapolation). Not 9/2.

Also Jinzenji, Sasaki, hep-th/0109159 (SU(N), once) and Sasaki, hep-th/0404194 (ADE, one fetch): same convention, no non-simply-laced groups.

## 4. Mathematics papers

All type A sources agree on shift $r\,e(S)/24$ (so $r$ on K3) and weight $-e(S)/2$. None treats Sp or SO.

**Bu, "Orthosymplectic Donaldson-Thomas theory", arXiv:2503.20667** (section 6.5 read in full, directly from the page; Example 6.2.5 only in outline). Defines $\mathrm{vw}_\alpha(\tau)$, $\mathrm{vw}^{\rm sd}_\theta(\tau)\in\mathbb Q$ for O(n) and Sp(2n) Higgs complexes on surfaces with $K_S\le0$ (6.5.5); on K3 it proves only that they are locally constant in the stability condition (6.5.7). No generating series, no power of $q$, no K3 numbers, no modularity or S-duality statement, no citation of Wu. **So the paper the repo's counts come from says nothing about the shift.**

Later work, one fetch each: Bu, "Proper moduli spaces of orthosymplectic complexes", arXiv:2512.24275; Schirren, "A virtual structure for symplectic Higgs bundles", arXiv:2510.24531 (Sp(r) Vafa-Witten invariants are left as future work). No K3 computation in either.

**Tanaka, Thomas, arXiv:1702.08487 and 1702.08488** (first 100k characters each). K3 (II, eq. 1.8):
$$\sum_{c_2}\mathsf{VW}_{r,c_2}\,q^{c_2}=\sum_{d\mid r}\frac d{r^2}\,q^{r}\sum_{j=0}^{d-1}\eta\big(e^{2\pi ij/d}q^{r/d^2}\big)^{-24},$$
no shift in the series, the explicit $q^r$ is the shift. U(r), SU(r) only.

**Thomas, arXiv:1810.00078** (once): same $q^r$ convention, refined (eq. 1.3). **Maulik, Thomas, arXiv:1806.02657** (once): no normalization statement seen.

**Jiang, Kool, "Twisted sheaves and SU(r)/Z_r Vafa-Witten theory", arXiv:2006.10368** (three fetches). Prefactor $r^{-1}q^{-\frac1{2r}\chi(\mathcal O_S)+\frac r{24}K_S^2}$, equivalent to shift $r\,e(S)/24$. Conjecture 1.2:
$$\mathsf Z^{SU(r)}_{c_1}(-1/\tau)=(-1)^{(r-1)\chi(\mathcal O_S)}\Big(\frac{r\tau}{i}\Big)^{-\frac{e(S)}2}\mathsf Z^{SU(r)/\mathbb Z_r}_{c_1}(\tau).$$
On K3 both sides have leading pole $q^{-r}$. Type A only. (Their eq. 17 came back as $r^{-11}\tau^{-12}$ against $r^{-12}\tau^{-12}$ from the conjecture; unresolved, irrelevant to the shift.)

**Jiang, arXiv:1909.04241; Jiang, Tseng, arXiv:2003.09562** (once each): same convention, type A.

**Göttsche, Kool, arXiv:1703.07196; Göttsche, Kool, Laarakker, arXiv:2108.13413** (once each, garbled): SU(r) and SU(r)/$\mu_r$ only, same prefactor as Jiang-Kool.

**Manschot, "Vafa-Witten theory and iterated integrals of modular forms", arXiv:1709.10098** (first 100k characters): $h_{N,0}=\sum c_N(n)q^{n-\Delta}$, $\Delta=N\chi(M)/24$ (eq. 2.1, 2.3). U(N) only.

## 5. Duality for non-simply-laced groups

These fix the coupling map and the convention for $\tau$, and nothing about weight, shift or curvature terms.

- **Kapustin, Witten, hep-th/0604151** (sections 2 to 4.3, two fetches; rest not available). $\tau\to-1/(n_{\mathfrak g}\tau)$ (eq. 2.17), with both $\tau$'s normalized so the minimal instanton number is 1: "(Thus we set $n_{\mathfrak g}=2$ for Spin(2k+1) and Sp(k).)" No statement on $\chi$, $\sigma$ dependence found in the part read.
- **Argyres, Kapustin, Seiberg, hep-th/0603048** (whole paper, twice). $\tau^\vee=-1/(q\tau)$; for $B_r$, $C_r$ "only the $\Gamma_0(2)$ subgroup is the self-duality group". Partition functions only cited.
- **Girardello, Giveon, Porrati, Zaffaroni, hep-th/9502057** (sections 6.3, 6.4, twice). On $T^4$: $\mathcal Z(G,1/S)=\mathcal Z(\hat G,S/2)$ for non-simply-laced $G$ (eq. 6.31), no prefactor. $T^4$ is flat, so weight and shift vanish there. hep-th/9406128 not opened.
- **Dorey, Fraser, Hollowood, Kneipp, hep-th/9605069** (once). Duality group $\Gamma_0(2)$ for Sp(n), SO(2n+1); dyon spectrum only.
- **Kaidi, Zafrir, Zheng, arXiv:2205.01104** (once). Hecke group for twisted compactifications; a footnote says the partition function has an Euler-characteristic normalization ambiguity $\lambda^{\chi(X_4)}$.
- **Ong, Tan, arXiv:2203.17115** (once). S-duality of Vafa-Witten partition functions "up to a possible phase factor of modular weights"; no values.

**Six-dimensional origin** (Vafa, hep-th/9707131; Tachikawa, arXiv:1110.0531; Witten, arXiv:0905.2720 section 5.5.3; Duan, Lee, Nahmgoong, Wang, "Twisted 6d (2,0) SCFTs on a circle", arXiv:2103.06044; once each). Non-simply-laced N=4 theories come from a simply laced (2,0) theory on a circle with an outer-automorphism twist ($A_3$ with a $\mathbb Z_2$ twist for rank 2). Duan et al. compute twisted elliptic genera on $\mathbb R^4\times T^2$, weight 0 under $\Gamma_0(n)$. Nobody has put the twisted theory on K3 $\times T^2$. This is the most concrete route to an actual derivation of the shift (my judgement).

## 6. Massive vacua of the mass-deformed theory for so(5)

This is how Vafa and Witten got the K3 answer for SU(N), so it is the natural independent handle.

- **Bourget, Troost, "Counting the massive vacua of N=1\* super Yang-Mills theory", arXiv:1506.03222** (once) and **Wyllard, hep-th/0703246** (twice): so(5) and sp(4) each have 6 massive vacua on $\mathbb R^4$: 1 Higgs + 2 with unbroken sp(2) + 3 confining.
- **Bourget, Troost, "Duality and modularity in elliptic integrable systems and vacua of N=1\* gauge theories", arXiv:1501.05074** (sections 2.6, 3.1, 3.2, four fetches). On $\mathbb R^3\times S^1$ there are 7 extrema: "The vector valued septuplet splits into a singlet modular form and a sextuplet vector valued modular form" (for $\Gamma_0(4)$). The singlet is $\propto E_2(\tau)-2E_2(2\tau)$ (eq. 2.18, 2.24). In the sextuplet the Higgs vacuum has an integer-power $q$-series (2.16), the confining triplet a $q^{1/3}$ series (2.17), a doublet a $q^{1/2}$ series (2.18); the Higgs vacuum is dual to a confining one. Duality is $\tau^B=-1/(2\tau^C)$ (eq. 2.7).
- No paper assigns an effective coupling to each so(5) vacuum, and the vacuum values are not $E_2$ at a rescaled argument, so the Vafa-Witten sum has no ready-made analogue. Ritz, hep-th/0606050 (SU(N) only), Naculich, Schnitzer, Wyllard, hep-th/0103047 (classical vacua only), Kumar, Troost, hep-th/0112109 (superpotential, no vacua for B, C): once each, silent.
- Constraint for anyone building the sum (my inference): the six vacua form one duality orbit whose $T$-cycles have lengths 1, 3, 2. The naive SU(N)-style assignment (Higgs at $6\tau$, confining at $(\tau+b)/3$) gives cycle lengths 1, 3, 3, 1, which does not match.

## 7. What the literature does and does not fix (my synthesis)

1. **Modularity sees the shift only modulo 1.** The shift enters every published transformation law through the $T$ phase $e^{-\pi i c/12}$, with $c$ linear in $s$. So no modular argument can tell 9/2 from 7/2 or 11/2. The actual value is a pole-order statement and needs either geometry (where the trivial connection sits) or a physical computation.
2. **For simply laced groups the value is supported three ways**: explicit K3 and $\mathbb{CP}^2$ computations, the blow-up formula, and the gap (instantons first appear at $k=r+1$). For $A$, $D$, $E$ all three give rank + 1 per $\chi/24$. Since rank + 1 = $h^\vee$ = order of the centre for SU(N), only $D$, $E$ show that it is rank + 1, and that part rests on Sasaki's convention, which fails for $E_6$ in his own construction.
3. **For non-simply-laced groups none of the three supports exists.** Wu extends the blow-up structure by analogy; Vafa-Witten extend the central charge by analogy and get a different number; nobody has extended the gap argument. Doing so with the standard dimension formula on K3, $\dim\mathcal M_k=4h^\vee k-4\dim G=12k-40$ for Sp(4), puts the first instantons at $k=4$ (my inference). That would suggest shift 4 and vanishing at charges 1 to 3, which sits badly with both 9/2 and the direct counts 15/2 and 2400. This is a heuristic, not a result.
4. **The repo's counts and Wu's normalization have never been connected in print.** Bu's invariants come with no generating series and no duality statement. Wu says his symmetric choice needs "a more sophisticated compactification". Whether Bu's compactification is that one is open.

## 8. Only skimmed, or not opened

- Read through a paraphrasing reader only, once: everything marked "once" above. Equation numbers there should be rechecked before being cited.
- First 100k to 120k characters only: Kapustin-Witten, Tanaka-Thomas I and II, Thomas, Manschot, and Garner, Kool, Manschot, Tanaka, "Quantum field theory and four-manifolds", arXiv:2610.30288 (lecture notes; the Vafa-Witten chapters were not reached).
- Abstract or reference list only: Billo, Frau, Fucito, Lerda, Morales, arXiv:1507.08027 (modular anomaly for B, C, F, G prepotentials; a possible lead on $\Gamma_0(2)$ quasi-modular structure).
- Not opened: Girardello et al. hep-th/9406128; Göttsche-Kool arXiv:1808.03245; Vafa-Witten sections 4.2 to 4.4 and 6; the JHEP version of Wu; Bu's thesis.
- No citation list for Wu's paper could be obtained. About sixteen keyword searches for an explicit Sp(N), SO(2N+1) or $G_2$ partition function on K3 found none. That is an absence in the searches, not proof that none exists.

## 9. Leads worth following

1. Twisted $A_3$ (2,0) theory on K3 $\times T^2$: a twined Hecke-type sum would give the shift directly.
2. The so(5) vacuum sum, using Bourget-Troost's orbit structure (cycle lengths 1, 3, 2).
3. The gap test on the repo's own counts: does a gauge-theoretic count vanish at SP2 charges 1 to 3?
