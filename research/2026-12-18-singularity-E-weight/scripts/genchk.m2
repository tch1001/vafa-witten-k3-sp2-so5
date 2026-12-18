load "x1lib.m2";
wt = (t1,t2,a,b) -> {t1, t1+2*a, t1+a-b, t1-2*a, t1, t1-a-b, t1-a+b, t1+a+b, t2, t2+2*a, t2+a-b, t2-2*a, t2, t2-a-b, t2-a+b, t2+a+b, t1+t2-2*b};
linpart = f -> sum select(terms f, t -> sum first exponents t == 1);
e = j -> apply(17, i -> if i == j then 1 else 0);
findc = v -> (
    for t1 from 1 to 6 do for t2 from 1 to 6 do for a from -4 to 4 do for b from -4 to 4 do (
        W := wt(t1,t2,a,b); if W#v == 0 and all(select(17, j -> j != v), j -> W#j > 0) then return W);
    null);
-- restrictions of forms a1, b1, a5, b5 to the singular-stratum tangent at a Gr point p_v: returns kernel of
-- (u1..u4) -> u1 a1 + u2 b1 + u3 a5 + u4 b5 restricted to T_qS
kerAtGr = v -> (
    wts := findc v; others := select(17, j -> j != v);
    S := kk[apply(16, i -> z_i), Degrees => apply(others, j -> wts#j)];
    f := map(S, R, apply(17, j -> if j == v then 1_S else S_(position(others, o -> o == j))));
    I := f IX; Q := S/I; Qm := minimalPresentation Q; Tm := ring ideal Qm; Im := ideal Qm;
    phi := Q.minimalPresentationMap; C := res Im;
    assert(rank C_1 == 5 and rank C_2 == 5);
    lins := apply(flatten entries C.dd_2, g -> if g == 0 then 0_Tm else linpart g);
    Lmat := sub(jacobian matrix{lins}, apply(gens Tm, x -> x => 0));
    vecs := apply({0, 8, 4, 12}, j -> (lf := S_(position(others, o -> o == j)); sub(jacobian matrix{{lift(phi(sub(lf,Q)), Tm)}}, apply(gens Tm, x -> x => 0))));
    -- project away span(Lmat): kernel of [vecs | Lmat] restricted to first 4 coordinates
    K := gens ker (fold((A,B) -> A | B, vecs) | Lmat);
    K4 := K^{0..3};
    {Lmat, vecs, mingens image K4});
-- smooth point p_v: kernel of u -> sum u_k e_k modulo N*_q
kerAtSmooth = q -> (
    M := sub(JX, matrix{q});
    E4 := transpose matrix apply({0,8,4,12}, j -> apply(17, i -> if i == j then 1_kk else 0_kk));
    K := gens ker (E4 | M); mingens image K^{0..3});
z17 = toList(17:0_kk);
if not instance(printResults, Boolean) or printResults then for v in {1, 2, 3, 5} do (r := kerAtGr v; << "Gr point " << toString((gens R)#v) << ": kernel in (a1,b1,a5,b5) " << toString entries transpose r#2 << endl);
if not instance(printResults, Boolean) or printResults then for v in {6, 7} do << "smooth point " << toString((gens R)#v) << ": kernel " << toString entries transpose kerAtSmooth(replace(v, 1_kk, z17)) << endl;
