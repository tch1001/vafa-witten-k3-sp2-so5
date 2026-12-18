-- Germs at the singular torus-fixed points via contracting slices (slicegen.py), with the
-- Buchsbaum-Eisenbud test: codim 3 Gorenstein with 5 generators is given by the 4x4 Pfaffians of a
-- 5x5 skew matrix; if the 10 entries of that matrix have independent linear parts the germ is the
-- cone over Gr(2,5) (affine cone, dim 7) times a smooth factor, whose Behrend weight is
-- (-1)^codim-shift * Eu = 2 (Euler obstruction of the Gr(2,5) cone, research/2026-12-18-defect-weight).
load "model.m2";
load "slices_all.m2";
linpart = f -> sum select(terms f, t -> sum first exponents t == 1);
for nm in {"Iso2","A","D","E"} do (
    I := (value("slice"|nm))();
    assert isHomogeneous I;
    Qm := minimalPresentation((ring I)/I);
    Im := ideal Qm; Tm := ring Im;
    C := res Im;
    << nm << ": dim " << dim Im << ", embedding dim " << numgens Tm << ", codim " << codim Im
       << ", Betti " << toString apply(length C + 1, j -> rank C_j)
       << ", ordinary orders of generators " << toString sort apply(flatten entries mingens Im, g -> if g == 0 then 0 else min apply(exponents g, e -> sum e)) << endl;
    if codim Im == 3 and rank C_1 == 5 then (
        ents := flatten entries C.dd_2;
        L := matrix{apply(ents, f -> if f == 0 then 0_Tm else linpart f)};
        << "   span of linear parts of the 25 entries of the skew syzygy matrix: "
           << rank sub(jacobian L, apply(gens Tm, v -> v => 0)) << " (10 means cone over Gr(2,5) x smooth)" << endl;
    );
);
