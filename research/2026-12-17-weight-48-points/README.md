# 2026-12-17: the weight at the 48 special points

Follow-up to `research/2026-12-16-shift-and-flux/charge4-flux-count.md`, which left one weight $w$ open in the odd-class count at charge 4: odd minus even $= -6144 + 48(w+2)$. New files only; nothing else in the repo was changed. No Lean.

- `weight-48-points.md`: the note. The 48 points are the rank-5 orthogonal sheaves whose plane of normals at the double point is totally isotropic and perpendicular to a unit vector of the trivial plane. Near one of them the moduli stack is cut out by $tX=0$, $tY=0$, $X\times Y=tZ$, $t\,a=0$. Its Behrend weight under the strict vector rule is $w=+2$ (one from the bundle branch, minus two from the defect branch, plus three from an embedded piece of multiplicity 3). The same equations change two neighbouring weights: $-2$ becomes $+1$ where $a=0$, and the torus-fixed points get $+3$ instead of 0. The odd-class number becomes $-5304$, so odd minus even is $-5610$ ($-5952$ if only the 48 points are changed). The bridge wants 3 (shift 9/2) or 16 (shift 5); neither is in reach under this rule.
- `scripts/conelib.m2`: normal cone of an ideal with its components, multiplicities and supports, and three built-in consistency checks.
- `scripts/check_cones.m2`: the slice at a special point, the neighbouring stratum, and the repo's own charge-3 chart as a calibration.
- `scripts/unsliced_check.m2`: the same computation on the full framed equations in 17 variables, without the hand-made slice.
- `scripts/fixed_points.m2`: the torus-fixed points, with the Higgs field included.
- `scripts/strata_count.py`: brute-force counts of the strata over the fields with 3, 5 and 7 elements against closed forms, then the assembly of the count (17 checks).
- `scripts/*.out.txt`: recorded outputs.

Run from `scripts/`. The `.m2` files need Macaulay2 (1.22 was used); the Python script is standard library only.

```sh
M2 --script check_cones.m2 32003     # second argument: the prime; 101 was also run
M2 --script fixed_points.m2 32003
M2 --script unsliced_check.m2
python3 -I strata_count.py
```

Caveats: the multiplicities are machine-checked for the stated equations, over two primes. The equations themselves, the gluing equation $t\,a=0$ and the Euler obstructions of the cones are derived by hand. The leading term of the gluing equation agrees with the obstruction found independently in `research/2026-12-17-odd-flux-rule/odd-flux-rule.md`. That note argues the strict vector rule is the wrong rule for odd flux; $w=+2$ is the weight under the strict vector rule only. Section 7 of the note lists what is derived, checked, assumed and not done.
