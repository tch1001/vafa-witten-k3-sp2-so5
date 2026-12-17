-- Shared helper: the normal cone of an ideal I in a polynomial ring R, its irreducible
-- components, their multiplicities and their supports in Spec R.
--   coneData I   returns a list of (dim of support, multiplicity, support ideal)
-- The normal cone is Spec of gr_I(R) = Rees(I)/I, computed by eliminating u from
-- (w_k - u f_k).  The multiplicity of a component P is the length of the local ring of
-- the cone at P, computed as degree(P-primary part)/degree(P) for the standard grading.
-- Built-in consistency check: degree(cone) = sum over components of multiplicity * degree(P).
coneData = I -> (
    R := ring I;
    kk := coefficientRing R;
    n := numgens R;
    g := flatten entries gens I;
    m := #g;
    w := symbol w; u := symbol u;
    S := kk[gens R, w_1..w_m, u];
    gS := apply(g, f -> sub(f, S));
    J := ideal apply(m, k -> S_(n+k) - S_(n+m)*gS#k);
    T := kk[gens R, w_1..w_m];
    rees := sub(eliminate(S_(n+m), J), T);
    NC := rees + sub(I, T);
    assert(dim NC == n);                       -- the normal cone has the dimension of the ambient space
    mp := minimalPrimes NC;
    tops := select(mp, P -> dim P == dim NC);
    assert(#tops == #mp);                      -- and it is pure-dimensional
    wv := apply(m, k -> T_(n+k));
    out := apply(tops, P -> (
        others := select(tops, P2 -> P2 != P);
        f := product apply(others, P2 -> (first select(flatten entries gens P2, h -> h % P != 0)));
        Q := if #others == 0 then NC else saturate(NC, f);
        mult := degree Q / degree P;
        supp := sub(eliminate(wv, P), R);
        (dim supp, mult, supp, degree P)));
    assert(degree NC == sum apply(out, d -> d#1 * d#3));
    apply(out, d -> (d#0, d#1, d#2))
    );
