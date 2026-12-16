# Deriving the shift for SP2 to SO5 on K3 (16 Dec 2026)

Thread: "Derive the SP2 to SO5 shift". Nothing in the repo was changed, committed or pushed.
Scripts and their output: `collab/scratch/shift/shift_scan.py`, `shift_extra.py` (exact rationals, standard library; run with `python3 -I`).
Companion notes, read but not edited: `wu-shift-reading.md`, `shift-literature.md`, `so5-sanity-check.md`.

## Result in four sentences

Nine halves is not an arbitrary choice: it is the **smallest** shift the duality bridge can carry, because the first SO5 bundle with nonzero flux on K3 sits at charge 3 and only in the odd-flux classes.
The same counting applied to SU(2) and SO(3) gives exactly the known shift 2, with no slack.
No shift turns 2400 into a prediction: below 9/2 the bridge has no solution, at 9/2 it gives 119/4, and from 5 upward charge 3 is simply a free input.
So a mis-set shift below 9/2 is ruled out as the cause of the clash; what is left is either a shift of 5 or more (no published support), or one of the inputs (the rule counts, or the idea that both sides share one zero-flux series).

## 0. Setup, and what is assumed

$q=e^{2\pi i\tau}$, $F:\tau\mapsto-1/(2\tau)$ (the repo's $W$), $T:\tau\mapsto\tau+1$.

$$E(\tau)=\eta(\tau)^{12}\eta(2\tau)^{12}=q^{3/2}\prod_{m\ge1}(1-q^m)^{12}(1-q^{2m})^{12},\qquad h(\tau)=\Big(\frac{\eta(\tau)}{\eta(2\tau)}\Big)^{24},\qquad E(F\tau)=(\sqrt2\,\tau)^{12}E(\tau),\quad h(F\tau)=\frac{4096}{h(\tau)} .$$

Three kinds of SO5 flux on K3: zero (1 class), even nonzero ($n_e=2^{21}+2^{10}-1$ classes), odd ($n_o=2^{21}-2^{10}$ classes).

$$Z_v(\tau)=q^{-s}\sum_{n\ge0}a_v(n)\,q^n,\qquad a_0(n)=X_n\ \ (\text{unhalved zero-flux counts: } \tfrac5{32},\,0,\,\tfrac{15}2,\,2400\text{ from the rule}).$$

**Assumed, not derived here:**

- **A1** Flux-refined duality in Vafa and Witten's form, with one family of functions on both sides (the repo's "shared zero-flux series"):
  $$Z_u(F\tau)=2^{-11}(\sqrt2\,\tau)^{-12}\sum_v(-1)^{u\cdot v}Z_v(\tau).$$
- **A2** Every flux sector has integer charge. (Reason: for an SO5 bundle $k=-p_1/2$ and $p_1\equiv\mathcal P(w_2)+2w_4$ mod 4, and K3 is even, so $k\in\mathbb Z$. For SO(3) this fails: odd flux has half-integer charge.)
- **A3** The $Z_v$ are holomorphic on the upper half plane and meromorphic at the cusps.
- **Flux data from the repo** (`work/k3-main.md`): nonzero flux contributes nothing below charge 3; at charge 3 only odd classes contribute, one rigid bundle each, weight $\kappa=\tfrac14$; even classes start at charge 4.

## 1. SU(2) and SO(3): where the 2 comes from

Three ways to see the shift 2 for SU(2) on K3 ($\chi=24$, $G=\eta^{-24}$).

**(a) Geometry.** A rank $N$ sheaf with charge $k$ has Mukai vector $(N,0,N-k)$, its moduli space deforms to a Hilbert scheme of $N(k-N)+1$ points, and Göttsche's series for those is $q\,G(q)$. So the count at charge $k$ sits at $q^{k-N}$ and
$$Z^{SU(N)}=q^{-N}\big(\tfrac1{N^2}+\dots\big),\qquad s=N=\frac{N\chi}{24}.$$

**(b) Pole counting (the argument that carries over).** With the K3 Gauss sums, $S:\tau\mapsto-1/\tau$ acts on $(Z_0,Z_e,Z_o)$ by the same matrix as below, and
$$H:=Z_0-Z_e\ \xrightarrow{\ S\ }\ 2^{10}\tau^{-12}\,(Z_e+Z_o).$$
$H$ is a weight $-12$ form on $\Gamma_0(2)$. At the cusp $\infty$ it starts $X_0q^{-s}$. At the cusp $0$ it starts where the nonzero flux starts, $q^{k_*-s}$ with $k_*=\tfrac32$ (the rigid odd-flux bundle). The valence formula on $\Gamma_0(2)$ (orders sum to $k/4=-3$, the cusp $0$ counted in $q^{1/2}$) gives
$$-s+2(k_*-s)+z=-3\quad\Longrightarrow\quad s=1+\tfrac23k_*+\tfrac z3=2+\tfrac z3,\qquad z=\#\{\text{zeros of }H\}\ge0 .$$
So $s\ge2$, with equality exactly when $H$ has no zeros, and then $H=X_0\,\eta(2\tau)^{-24}$. The true answer is $s=2$, $H=\tfrac14\eta(2\tau)^{-24}$: **the bound is saturated.** Acting with $S$ and $T$ on $H$ rebuilds everything:
$$Z_0=\tfrac14G(2\tau)+\tfrac12\big[G(\tfrac\tau2)+G(\tfrac{\tau+1}2)\big],\quad Z_e=\tfrac12\big[G(\tfrac\tau2)+G(\tfrac{\tau+1}2)\big],\quad Z_o=\tfrac12\big[G(\tfrac\tau2)-G(\tfrac{\tau+1}2)\big].$$
Script section 4: zero-flux counts $\tfrac14,0,30,3200,176337$; even flux $24,3200$; odd flux $1,324,25650$; the $S$ law holds numerically to $10^{-14}$ with the flux counts $n_e,n_o$ and the factor $2^{-11}$.

**(c) Central charge.** Vafa and Witten: $c=24s+w$, $w=-\chi$, $c=(N-1)\chi$, so $s=N\chi/24$. Same number.

In (b) the three combinations $Z_0-Z_e$, $Z_e+Z_o$, $Z_o-Z_e$ are the three vacua of the mass-deformed theory, $G(2\tau)$, $G(\tau/2)$, $G((\tau+1)/2)$, and each is free of zeros. That is the SU(2) meaning of "no slack".

## 2. SP2 and SO5: the same count

**Step 1, the duality matrix (derived from A1).** With $f_v=E\,Z_v$ (weight zero) and the Gauss sums $\sum_v(-1)^{v^2/2+u\cdot v}=2^{11}(-1)^{u^2/2}$:

$$\begin{pmatrix}f_0\\f_e\\f_o\end{pmatrix}(F\tau)=2^{-11}\begin{pmatrix}1&n_e&n_o\\1&2^{10}-1&-2^{10}\\1&-(2^{10}+1)&2^{10}\end{pmatrix}\begin{pmatrix}f_0\\f_e\\f_o\end{pmatrix}(\tau).$$

Subtracting the last two rows:

$$\boxed{\,D:=f_o-f_e\quad\text{satisfies}\quad D(F\tau)=D(\tau)\,}$$

The other two eigen-combinations are $f_0\pm2^{-11}(f_0+n_ef_e+n_of_o)$, even and odd under $F$.

**Step 2, $T$ is a common phase (from A2).** Unlike SU(2), all three $f_v$ pick up the same phase under $T$. So $D$ is a modular function (with a character) for the whole group generated by $T$ and $F$, which has a single cusp. $(FT)^4=1$ forces $s\in\tfrac14\mathbb Z$ and nothing more: this is the sense in which modularity alone cannot see the shift.

**Step 3, pole count (derived).** $Z_o-Z_e$ has weight $-12$ and starts at $q^{k_*-s}$, where $k_*$ is the first charge at which an odd class and an even class count differently. The valence formula for the group generated by $T$ and $F$ (orders sum to $k/8$; check: $E$ has weight 12, order $\tfrac32$, no zeros) gives

$$k_*-s+z=-\tfrac{12}8\quad\Longrightarrow\quad\boxed{\,s=\tfrac32+k_*+z,\qquad z\ge0\,}$$

with $z$ the number of zeros of $Z_o-Z_e$ in a fundamental domain (elliptic points counted with weight $\tfrac12$, $\tfrac14$).
The repo's flux data say $k_*=3$. Hence

$$s\ \ge\ \tfrac92,\qquad s=\tfrac92\iff Z_{\rm odd}-Z_{\rm even}=\frac{\kappa}{\eta(\tau)^{12}\eta(2\tau)^{12}}=\kappa\,q^{-9/2}\big(q^3+12q^4+102q^5+664q^6+\dots\big).$$

Script section 1 confirms it exactly: with "odd minus even first nonzero at charge 3" the bridge has no solution for $s=3,\tfrac72,4$ and has solutions for $s=\tfrac92,5,\tfrac{11}2,6$.

**Step 4, link to Wu (derived, given his weights).** If the two sides are allowed different shifts $s,\check s$ and different series (Wu's footnote 2), the same count on $\Gamma_0(2)$ with its two cusps gives
$$s+\check s=3+k_*+\check k_*+z\ \ge\ 9 .$$
Wu's relations fix only $s+\check s=9$ (see `wu-shift-reading.md`). In his variables $c+\check c=24(s+\check s)-3\chi$, so
$$c=\check c=72+12z .$$
(Here $z$ counts zeros on $\Gamma_0(2)$, twice the $z$ of step 3. For one shared family this is $c=24s-36=72+24z$ with the $z$ of step 3: $s=5$ is $c=84$, $s=\tfrac{11}2$ is $c=96$.)
**Wu's claimed central charge $c=3\chi=72$ is exactly the statement $z=0$**: the first odd-flux bundle sits at charge 3 and the flux difference has no zeros, as in SU(2). So his "claim" has an independent check from the repo's own flux geometry. It is the minimal case, not one option among equals.

**What is not derived.** That $z=0$. It holds for SU(2) and for every SU(N) vacuum function, and $s=\tfrac92$ makes $Z_{\rm odd}-Z_{\rm even}$ a single eta quotient, the direct analogue. But nothing here proves it.

## 3. Which shift gives 2400 at charge 3

For $2s\in\mathbb Z$ every $f_v$ is a Laurent polynomial in $h^{1/2}$ with exponents $p,p-1,\dots,-p$, $p=s-\tfrac32$, so the whole bridge is a finite exact linear problem (script sections 2, 3). With the repo's flux data imposed strictly:

| shift $s$ | $c=24s-36$ | what the bridge does |
|---|---|---|
| 3 | 36 | no solution at all |
| 7/2 | 48 | no solution with the odd-flux bundle; without it, predicts $X_1=-\tfrac{45}8$ (rule: 0) |
| 4 | 60 | no solution with the odd-flux bundle; without it, predicts $X_2=0$, $X_3=-640$ (rule: $\tfrac{15}2$, 2400) |
| **9/2** | **72** | $X_0,X_1,X_2$ free, then $X_3=\tfrac{119}4$, $X_4=\tfrac{546939}{32}$, $X_5=-218448$ |
| 5 | 84 | $X_0,\dots,X_3$ free (2400 allowed), then $X_4=\tfrac{732187}{32}$, $X_5=\tfrac{701211}4$ |
| 11/2 | 96 | $X_0,\dots,X_3$ free, and $X_4$ too unless both flux counts at charge 4 are supplied |
| 6 | 108 | three more free numbers |

At $s=\tfrac92$ the general statement is

$$X_3=1024\,\kappa+1025\,\varepsilon-872X_0+222X_1-12X_2=1024\,\kappa+1025\,\varepsilon-\tfrac{905}4,$$

($\kappa,\varepsilon$ = count of one odd, one even class at charge 3). With $\kappa=\tfrac14,\varepsilon=0$: $\tfrac{119}4$. To reach 2400 one would need $\kappa=\tfrac{10505}{4096}\approx2.56$, or $X_2=-\tfrac{9121}{48}$. Neither is a sensible count.

**Answers to the three questions.**

1. *Which shift makes charge 3 equal 2400?* None produces it. The smallest shift that tolerates it is $s=5$, where it is an input, not an output.
2. *Is it of the form $9/2+j$?* No, $5=\tfrac92+\tfrac12$. The first value of that form is $\tfrac{11}2$ ($j=1$, $c=96$), which also tolerates 2400 and predicts nothing at charge 4 or 5 unless the two flux counts at charge 4 are supplied as well.
3. *Does any candidate central charge produce it naturally?* No. Wu's 72 gives $\tfrac{119}4$. Vafa and Witten's 60 (shift 4, or $\tfrac72$ with their own weight) and the ADE-style 3 are below the bound and have no solution. $c=84$ and $c=96$ appear in no paper; 84 passes Wu's Hecke check on K3 ($c\equiv0$ mod 6) but corresponds to a half-integer $j$ in his blow-up family.

Correction to the earlier table in `so5-sanity-check.md` (not edited): its shift-5 row forced odd flux = even flux, which drops the charge-3 bundle; that is where 208155/32 came from (script F reproduces it with $\kappa=0$). With the bundle kept, charge 4 at shift 5 is 732187/32. Its rows below 9/2 let nonzero flux appear below charge 4.

## 4. Tests that would separate 9/2 from 5

Both need a direct count at charge 4, which the repo does not have yet.

| quantity at charge 4 | $s=\tfrac92$ | $s=5$ (with $X_3=2400$) |
|---|---|---|
| odd class minus even class | $12\kappa=3$ | $16$ |
| one even class | $\tfrac{1035}8$ | $\tfrac{2249}{32}$ |
| zero flux $X_4$ | $\tfrac{546939}{32}\approx17092$ | $\tfrac{732187}{32}\approx22881$ |

The cheapest is the first row: it only needs the nonzero-flux bundles at charge 4, the same kind of count the repo already did at charge 3.
Also worth noting: at $s=\tfrac92$ with the rule inputs the predicted series turns negative at charge 5 ($-218448$), while the $s=5$ series stays positive ($2400,\ 22881,\ 175303,\ 1.9\times10^7$). That is a hint, not a proof, that the rule inputs and $\tfrac92$ do not belong together.

## 5. Side remark: vacuum functions (incomplete)

$1/E$ is the unique zero-free weight $-12$ form for the full group, the SP2 analogue of $G=\eta^{-24}$. Script section 5 checks numerically that
$$\Big\{\frac1{E(3\tau)},\ \frac1{E(\tau/3)},\ \frac1{E((\tau+1)/3)},\ \frac1{E((\tau+2)/3)}\Big\}$$
is closed under $T$ and $F$: $F$ swaps the first two (factors $3^{\pm12}$) and fixes the last two, $T$ fixes the first and cycles the other three. This matches the Higgs vacuum plus three confining vacua, with Higgs dual to a confining one, reported for so(5) in `shift-literature.md` section 6, and $1/E(3\tau)=q^{-9/2}(1+12q^3+\dots)$ starts at $h^\vee\cdot\tfrac32=\tfrac92$. But this orbit alone gives $X_1=X_2=0$, $X_3=12X_0$, so it is not the whole partition function; the two vacua with unbroken sp(2) are missing and I did not find functions for them. **Not a derivation.**

## 6. Derived, checked, assumed

- **Derived:** the duality matrix and the invariance of $f_o-f_e$; $s=\tfrac32+k_*+z$; $s\ge\tfrac92$ from the repo's flux data; $c=72+12z$; the SU(2) analogue giving 2.
- **Checked by script (exact):** no solution below 9/2; the table in section 3; $X_3$ as a function of $\kappa,\varepsilon$; the charge-4 predictions; the SU(2) series.
- **Assumed:** A1 to A3, in particular one shared family of functions on both sides; the repo's flux data ($k_*=3$); $z=0$ whenever I say "9/2 exactly".
- **Not settled:** whether the true shift is 9/2 or larger. If it is 9/2, the rule count 2400 (or one of $X_0,X_1,X_2,\kappa$) cannot be the number the duality sees. If the rule counts are right, the shift is at least 5 and Wu's $c=72$ is wrong by at least 12.
- **Not done:** an actual vacuum-sum or six-dimensional derivation of the SP2 series; any direct count at charge 4.
