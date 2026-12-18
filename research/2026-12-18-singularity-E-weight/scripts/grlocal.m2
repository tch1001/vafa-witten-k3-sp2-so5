load "x1lib.m2";
-- Gr-type check at a non-coordinate point q via its tangent cone (germ = tangent cone for Pfaffian germs with independent linear parts)
grLocal = (qpt, forms) -> (
    Sl := kk[y_1..y_17, MonomialOrder => {Weights => toList(17:-1)}, Global => false];
    phi := map(Sl, R, apply(17, i -> Sl_i + qpt#i));
    T0 := kk[y_1..y_17];
    tc := trim sub(ideal leadTerm(1, gens gb phi IX), T0);
    gs := flatten entries mingens tc;
    lin := select(gs, g -> first degree g == 1);
    qd := select(gs, g -> first degree g == 2);
    << "  tangent cone: " << #lin << " linear, " << #qd << " quadrics, codim " << codim tc << ", degree " << degree tc << endl;
    -- singular stratum tangent: linear forms + first partials of quadrics
    parts := flatten apply(qd, g -> apply(gens T0, x -> diff(x, g)));
    coef := L -> transpose matrix apply(L, g -> apply(gens T0, x -> sub(diff(x, g), kk)));   -- 17 x #L coefficient matrix
    Ms := coef(lin | select(parts, g -> g != 0));
    << "  span of (linear parts + partials of quadrics): " << rank Ms << " (11 expected: 1 linear + 10 Plucker)" << endl;
    F := transpose matrix apply(forms, fm -> apply(17, i -> fm#i * 1_kk));
    K := gens ker (F | Ms); K = mingens image K^(toList(0..#forms-1));
    << "  forms vanishing on the stratum tangent (kernel in given forms): " << toString entries transpose K << endl;
    if numcols K == 0 then return;
    -- dual test in coordinates m (10 Plucker forms) + rest
    mcols := {}; scan(numcols Ms, j -> if rank(Ms_mcols | Ms_{j}) > #mcols then mcols = append(mcols, j));
    Bm := Ms_mcols; comp := {};
    scan(17, i -> (ei := transpose matrix{apply(17, k -> if k == i then 1_kk else 0_kk)}; if rank(Bm | (if #comp > 0 then fold((A,B)->A|B, comp) else map(kk^17,kk^0,0)) | ei) > 11 + #comp then comp = append(comp, ei)));
    Bfull := Bm | fold((A,B)->A|B, comp);
    U := kk[m_1..m_11, s_1..s_6, p_1..p_(numcols K)];
    xs := flatten entries (inverse transpose Bfull * transpose matrix{take(gens U, 17)});
    toU := map(U, T0, xs);
    TCU := ideal apply(qd, g -> toU g) + ideal(toU(lin#0));
    xi := sum(numcols K, c -> U_(17+c) * sum(#forms, k -> sub(K_(k,c), U) * sum(17, i -> forms#k#i * xs#i)));
    mv := take(gens U, 11);
    J := (jacobian gens TCU)^(toList(0..10));
    xim := transpose matrix{apply(mv, v -> diff(v, xi))};
    Z := saturate(TCU + minors(5, J | xim), ideal mv);
    E := eliminate(take(gens U, 17), Z);
    << "  degenerate forms (kernel parameters): " << toString flatten entries mingens E << endl;
    );
z17 = toList(17:0_kk);
fs = {apply(17, i -> if i == 0 then 1 else 0), apply(17, i -> if i == 8 then 1 else 0), apply(17, i -> if i == 4 then 1 else 0), apply(17, i -> if i == 12 then 1 else 0)};  -- a1, b1, a5, b5
<< "P2 = (diag(1,-2,1), 0):" << endl; grLocal(replace(4, -2_kk, replace(0, 1_kk, z17)), fs);
<< "P3 = (diag(-2,1,1), 0):" << endl; grLocal(replace(4, 1_kk, replace(0, -2_kk, z17)), fs);
