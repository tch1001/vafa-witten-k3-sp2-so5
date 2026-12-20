# Bu §6.5 and Schirren, and the locally-free lead (Dec 20, 2026)

## Result

**Neither source could be read where it matters, and the lead that comes out of Schirren's paper
doesn't give the 1/8 per point.**

**What could be read.**
- Bu, arXiv:2503.20667 §6.5: the arXiv HTML and PDF copies the fetch tool holds stop at 120,000
  characters (§5.2 to §5.3); a direct download of the PDF was refused by this session's network
  settings, so §6.5 is still unread. Bu's DPhil thesis on the Oxford archive ("Orthosymplectic
  enumerative geometry", 2025) covers the same theory; its §8.4 "Vafa-Witten type invariants for
  surfaces" is past the readable part too. What the thesis introduction says: the invariants count
  "orthosymplectic Higgs complexes on S" for del Pezzo, K3 and abelian surfaces (§1.4.4), "defined using
  certain Bridgeland stability conditions" (§1.5.3); they are motivic, "different from [Tanaka and
  Thomas's] approach using equivariant localization" (§1.4.4), and the torus-localisation version "is
  not yet constructed" (§1.5.3, as fetched); for surfaces no numerical values are given (§1.4.2 gives
  numbers for quivers only). §1.5.5 names the dual pair SO(2n+1), Sp(2n) as a possible direction for
  modularity, not a result.
- Schirren, arXiv:2510.24531: the readable part reaches §2.5 (definitions of symplectic Higgs bundles
  §2.3, orientations §2.4: "every O(2)-bundle splits into its isotropic lines"). Sections 3 to 9 were not
  reached. Already read: §1.3 leaves Sp(r) Vafa-Witten invariants to future work and notes "some
  stability issues with O(r)"; its minimality assumption on ch(E) forces E locally free.

**What this implies for defining SP2 invariants on K3.** Bu's framework counts Higgs complexes with
Bridgeland stability (the kind of object behind the Dec 18 local model, which fails SU(2) at charge 1
when point instantons are separate summands); its K3 values are not stated. Schirren's covers locally
free symplectic Higgs bundles only.

**The locally-free lead, tested.** Counting only locally free objects removes the odd one-defect
family on S0 (x) W (not locally free) and keeps everything else at charge 4 (the 276 orthogonal sums
on both sides, N (x) W and its self-extensions, the rigid S0 (x) W). That gives D(4) = 276 - 306 = -30,
still a multiple of 6, with D(4)/kappa = -120, not 12. The same restriction fails SU(2): at charge 2
every semistable sheaf is not locally free, so it gives 0 against the known 30. So the locally-free
definition is not the physical one at these charges, and it doesn't give 1/8 per point.

## What was done how

- By script (`out/locally_free.txt`, 0 failures): the charge-4 total with only locally free pieces,
  the ratio, the SU(2) control.
- By hand: which charge-4 pieces are locally free; that a v^2 = 0 rank-2 moduli on K3 has no
  non-locally-free points; that at SU(2) charge 2 no stable bundle exists on a Picard-rank-1 K3.
- Not read: Bu §6.5 and thesis §8.4; Schirren §3 to §9.
