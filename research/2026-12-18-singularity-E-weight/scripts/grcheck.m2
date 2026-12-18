load "x1lib.m2";
-- characters of the 17 coordinates under (t1,t2,a,b)
wt = (t1,t2,a,b) -> {t1, t1+2*a, t1+a-b, t1-2*a, t1, t1-a-b, t1-a+b, t1+a+b, t2, t2+2*a, t2+a-b, t2-2*a, t2, t2-a-b, t2-a+b, t2+a+b, t1+t2-2*b};
linpart = f -> sum select(terms f, t -> sum first exponents t == 1);
-- For a Gr(2,5)-type coordinate point p_v: decide whether a linear form l (given as coefficient list on the 17 coords)
-- vanishes on the tangent space of the singular stratum (then it may be a limit of tangent hyperplanes there).
grChk = (v, wts, forms) -> (
    others := select(17, j -> j != v);
    S := kk[apply(16, i -> z_i), Degrees => apply(others, j -> wts#j)];
    f := map(S, R, apply(17, j -> if j == v then 1_S else S_(position(others, o -> o == j))));
    I := f IX; assert isHomogeneous I;
    Q := S/I; Qm := minimalPresentation Q; Tm := ring ideal Qm; Im := ideal Qm;
    phi := Q.minimalPresentationMap;
    C := res Im; assert(rank C_1 == 5 and codim Im == 3);
    ents := flatten entries C.dd_2;
    lins := apply(ents, g -> if g == 0 then 0_Tm else linpart g);
    Lmat := sub(jacobian matrix{lins}, apply(gens Tm, x -> x => 0));   -- columns: linear parts of the 25 entries
    << "point " << toString((gens R)#v) << ": span of skew-entry linear parts " << rank Lmat << endl;
    for fm in forms do (
        lf := sum(17, j -> fm#j * (if j == v then 0_S else S_(position(others, o -> o == j))));   -- form restricted to the slice through p_v
        img := phi(sub(lf, Q));
        lfl := sub(jacobian matrix{{lift(img, Tm)}}, apply(gens Tm, x -> x => 0));
        r0 := rank Lmat; r1 := rank (Lmat | lfl);
        << "   form " << toString fm << ": vanishes on stratum tangent? " << (r1 == r0) << endl);
    );
e = j -> apply(17, i -> if i == j then 1 else 0);
fa1 = e 0; fa5 = e 4; fb1 = e 8; fa1b1 = e(0) + e(8);
F = {fa1, fa5, fb1, fa1b1};
grChk(1, wt(2,3,-1,0), F);    -- a_2: B1 = E01
grChk(3, wt(2,3,1,0), F);     -- a_4: B1 = E10
grChk(9, wt(3,2,-1,0), F);    -- b_2: B2 = E01
grChk(11, wt(3,2,1,0), F);    -- b_4: B2 = E10
