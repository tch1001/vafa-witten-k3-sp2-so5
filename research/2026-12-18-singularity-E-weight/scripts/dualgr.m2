printResults = false; load "genchk.m2";
-- At a Gr point p_v, decide which forms u1 a1 + u2 b1 + u3 a5 + u4 b5 (u in the kernel K) lie in the dual-Grassmannian cone
dualTest = v -> (
    wts := findc v; others := select(17, j -> j != v);
    S := kk[apply(16, i -> z_i), Degrees => apply(others, j -> wts#j)];
    f := map(S, R, apply(17, j -> if j == v then 1_S else S_(position(others, o -> o == j))));
    I := f IX; Q := S/I; Qm := minimalPresentation Q; Tm := ring ideal Qm; Im := ideal Qm;
    phi := Q.minimalPresentationMap; C := res Im;
    n := numgens Tm;
    lins := apply(flatten entries C.dd_2, g -> if g == 0 then 0_Tm else linpart g);
    Lmat := sub(jacobian matrix{lins}, apply(gens Tm, x -> x => 0));   -- n x 25
    cols := {}; scan(numcols Lmat, j -> if rank(Lmat_cols | Lmat_{j}) > #cols then cols = append(cols, j));
    Mb := Lmat_cols;  -- n x 10, columns = coefficient vectors of m_1..m_10
    comp := {}; scan(n, i -> (ei := transpose matrix{apply(n, k -> if k == i then 1_kk else 0_kk)}; if rank(Mb | (if #comp > 0 then fold((A,B)->A|B, comp) else map(kk^n,kk^0,0)) | ei) > 10 + #comp then comp = append(comp, ei)));
    Bm := Mb | fold((A,B)->A|B, comp);   -- new coords y = Bm^T x  (y_k = sum_i Bm_(i,k) x_i)
    assert(rank Bm == n);
    U := kk[m_1..m_10, s_1..s_(n-10), xx, yy, zz];
    xs := flatten entries (inverse transpose Bm * transpose matrix{take(gens U, n)});   -- x = (Bm^T)^-1 y
    toU := map(U, Tm, xs);
    quad := g -> sum select(terms g, t -> sum first exponents t == 2);
    TC := ideal apply(flatten entries mingens Im, g -> toU quad g);
    << "  tangent cone in m,s coords: support vars " << toString support TC << ", codim " << codim TC << ", degree " << degree TC << endl;
    vecs := apply({0, 8, 4, 12}, j -> (lf := S_(position(others, o -> o == j)); sub(jacobian matrix{{lift(phi(sub(lf,Q)), Tm)}}, apply(gens Tm, x -> x => 0))));
    Kb := (kerAtGr v)#2;   -- 4 x r
    << "  kernel basis (a1,b1,a5,b5): " << toString entries transpose Kb << endl;
    pars := {xx, yy, zz};
    xi := sum(numcols Kb, c -> pars#c * sum(4, k -> sub(Kb_(k,c), U) * toU(((vars Tm) * sub(vecs#k, Tm))_(0,0))));
    xiv := xi;  -- linear in Tm coords times params
    << "  form support: " << toString support xiv << endl;
    mvars := take(gens U, 10);
    J := jacobian(gens TC) ;  -- (all vars) x 5
    Jm := J^(toList(0..9));   -- rows for m vars
    xim := transpose matrix{apply(mvars, mv -> diff(mv, xiv))};
    Z := TC + minors(4, Jm | xim);
    Z = saturate(Z, ideal mvars);
    E := eliminate(take(gens U, n), Z);
    << "  degenerate locus in kernel parameters: " << toString flatten entries mingens E << endl;
    );
for v in {2, 5} do (<< "Gr point " << toString((gens R)#v) << endl; dualTest v);
