load "x1lib.m2";
wt = (t1,t2,a,b) -> {t1, t1+2*a, t1+a-b, t1-2*a, t1, t1-a-b, t1-a+b, t1+a+b, t2, t2+2*a, t2+a-b, t2-2*a, t2, t2-a-b, t2-a+b, t2+a+b, t1+t2-2*b};
linpart = f -> sum select(terms f, t -> sum first exponents t == 1);
fChk = (v, wts, forms) -> (
    others := select(17, j -> j != v);
    assert all(others, j -> wts#j > 0);
    S := kk[apply(16, i -> z_i), Degrees => apply(others, j -> wts#j)];
    f := map(S, R, apply(17, j -> if j == v then 1_S else S_(position(others, o -> o == j))));
    I := f IX; assert isHomogeneous I;
    Q := S/I; Qm := minimalPresentation Q; Tm := ring ideal Qm; Im := ideal Qm;
    phi := Q.minimalPresentationMap;
    C := res Im;
    ents := flatten entries C.dd_2;
    lins := apply(ents, g -> if g == 0 then 0_Tm else linpart g);
    Lmat := sub(jacobian matrix{lins}, apply(gens Tm, x -> x => 0));
    << "point " << toString((gens R)#v) << ": dim " << dim Im << ", emb " << numgens Tm << ", Betti " << toString apply(length C + 1, j -> rank C_j)
       << ", gen degrees (ordinary) " << toString sort apply(flatten entries mingens Im, g -> min apply(exponents g, e -> sum e))
       << ", span of linear parts of first syzygies " << rank Lmat << endl;
    for fm in forms do (
        lf := sum(17, j -> fm#j * (if j == v then 0_S else S_(position(others, o -> o == j))));
        img := phi(sub(lf, Q));
        lfl := sub(jacobian matrix{{lift(img, Tm)}}, apply(gens Tm, x -> x => 0));
        << "   form " << toString fm << ": vanishes on stratum tangent? " << (rank(Lmat | lfl) == rank Lmat) << endl);
    );
e = j -> apply(17, i -> if i == j then 1 else 0);
F = {e 0, e 4, e 8, e 12, e(0)+e(8)};
-- find a positive cocharacter for each F point
findc = v -> (
    for t1 from 1 to 6 do for t2 from 1 to 6 do for a from -4 to 4 do for b from -4 to 4 do (
        W := wt(t1,t2,a,b); if W#v == 0 and all(select(17, j -> j != v), j -> W#j > 0) then return W);
    null);
for v in {2, 5, 10, 13} do (W := findc v; if W === null then << "no cocharacter for " << v << endl else fChk(v, W, F));
