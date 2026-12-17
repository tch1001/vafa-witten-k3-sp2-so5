-- One point defect: tangent and obstruction spaces of the pair (sheaf, form), local at the defect.
-- Run:  M2 --script one_defect_t1.m2
--
-- Setting.  R = QQ[x,y].  V = R^r with a constant form G (alternating for SP, symmetric for SO).
-- E = kernel of V -> k_p, s |-> lambda(s(0)), a one-defect sheaf with the restricted form.
-- Presentation 0 -> R --phi--> P = R^(r+1) --pi--> E -> 0.
--
-- First-order deformations of the pair (E, form), directly from the definition:
--   a deformation is (phi + eps psi, G0 + eps W) with (G0 + eps W)(phi + eps psi, .) = 0,
--   i.e.  psi^T G0 + phi^T W = 0,   W of the same symmetry as G0 = pi^T G pi,
--   modulo the trivial ones  psi = g phi - c phi,  W = -(g^T G0 + G0 g),  g in End(P), c in R.
--   T1 = homology of   End(P) + R  --d0-->  P + Forms(P)  --d1-->  P^*.
-- Obstruction spaces from the long exact sequence of
--   Hom(E,E) -> Hom(F,R) -> T1 -> Ext^1(E,E) -> Ext^1(F,R) -> T2 -> Ext^2(E,E) -> Ext^2(F,R) -> T3 -> 0
-- with F = Lambda^2 E (SP) or Sym^2 E (SO):  T2 = ext1F - (ext1E - (T1 - c0)) + (kernel on Ext^2), T3 = ext2F - image.

R = QQ[x,y];
mm = ideal(x,y);

len = M -> (if M == 0 then 0 else (assert(dim M == 0); degree M));

-- sgn = -1 alternating, +1 symmetric.  G = constant r x r form, lam = covector (list of r numbers).
analyse = (name, sgn, G, lam) -> (
    r := numRows G;
    -- basis change so that lam = last coordinate: columns b_1..b_(r-1) span ker lam, b_r with lam(b_r)=1
    L := matrix {lam};
    K := gens ker L;                                   -- r x (r-1)
    piv := position(lam, c -> c != 0);
    br := map(QQ^r, QQ^1, (i,j) -> if i == piv then 1/(lam#piv) else 0);
    B := sub(K | br, R);                               -- r x r, invertible over QQ
    -- pi : P = R^(r+1) -> V ; e_j -> b_j (j<r), f_1 -> y b_r, f_2 -> -x b_r
    piM := B_{0..r-2} | (y * B_{r-1}) | (-x * B_{r-1});
    phi := map(R^(r+1), R^1, (i,j) -> if i == r-1 then x else if i == r then y else 0);
    assert(piM * phi == 0);
    G0 := transpose(piM) * sub(G, R) * piM;            -- (r+1) x (r+1)
    assert(transpose G0 == sgn * G0);
    n := r+1;
    -- basis of forms on P of the given symmetry
    pairs := if sgn == -1 then flatten apply(n, a -> apply(toList(a+1..n-1), b -> (a,b)))
             else flatten apply(n, a -> apply(toList(a..n-1), b -> (a,b)));
    formOf := (a,b) -> map(R^n, R^n, (i,j) -> if (i,j) == (a,b) then 1 else if (i,j) == (b,a) and a != b then sgn else 0);
    Wb := apply(pairs, formOf);
    nA := #pairs;
    coord := W -> matrix apply(pairs, p -> {W_(p#0,p#1)});   -- column of coordinates of a form
    -- d1 : P + Forms -> P^*,  (psi, W) -> G0^T psi + W^T phi   (as a column)
    d1 := (transpose G0) | fold((a,b) -> a | b, apply(Wb, W -> (transpose W) * phi));
    -- d0 : End(P) + R -> P + Forms
    Eb := flatten apply(n, a -> apply(n, b -> map(R^n, R^n, (i,j) -> if (i,j) == (a,b) then 1 else 0)));
    col := g -> (g * phi) || coord(-(transpose(g) * G0 + G0 * g));
    d0 := fold((a,b) -> a | b, apply(Eb, col)) | ((-phi) || map(R^nA, R^1, 0));
    assert(d1 * d0 == 0);
    T1 := prune homology(d1, d0);
    t1 := len T1;
    -- form-only deformations modulo isometric reparametrisations: psi = 0
    c1 := fold((a,b) -> a | b, apply(Wb, W -> (transpose W) * phi));       -- Forms -> P^*
    d0P := fold((a,b) -> a | b, apply(Eb, g -> g * phi)) | (-phi);         -- End(P)+R -> P
    N := gens ker d0P;
    d0A := (fold((a,b) -> a | b, apply(Eb, g -> coord(-(transpose(g) * G0 + G0 * g)))) | map(R^nA, R^1, 0)) * N;
    assert(c1 * d0A == 0);
    c0 := len prune homology(c1, d0A);
    -- Ext dimensions
    E := image piM;
    F := if sgn == -1 then exteriorPower(2, E) else symmetricPower(2, E);
    e1E := len Ext^1(E,E); e2E := len Ext^2(E,E);
    e1F := len Ext^1(F,R^1); e2F := len Ext^2(F,R^1);
    t2 := e1F - (e1E - (t1 - c0));    -- valid when Ext^2(E,E) = 0
    t3 := e2F;
    assert(e2E == 0);
    << name << endl;
    << "   rank " << r << ", form " << (if sgn == -1 then "alternating" else "symmetric") << ", lambda = " << toString lam
       << ", lambda isotropic: " << toString((matrix{lam} * inverse(G) * transpose(matrix{lam}))_(0,0) == 0) << endl;
    << "   T1 (pair, local) = " << t1 << "   [of which form-only: " << c0 << "]   annihilated by the maximal ideal: " << toString(isSubset(mm, ann T1)) << endl;
    << "   Ext^1(E,E) = " << e1E << ", Ext^2(E,E) = " << e2E << ", Ext^1(F,R) = " << e1F << ", Ext^2(F,R) = " << e2F << endl;
    << "   T2 = " << t2 << ",  T3 = " << t3 << ",  T1 - T2 + T3 = " << t1 - t2 + t3 << endl;
    (t1, t2, t3, c0, e1E));

J = n -> matrix apply(2*n, i -> apply(2*n, j -> if j == i+1 and i % 2 == 0 then 1 else if i == j+1 and j % 2 == 0 then -1 else 0/1));
hyp = N -> matrix apply(N, i -> apply(N, j -> if i + j == N-1 then 1/1 else 0));   -- antidiagonal symmetric form

<< "== SP(n): rank 2n, alternating form ==" << endl;
resSP = apply({1,2,3}, n -> analyse("SP(" | toString n | ")", -1, J n, apply(2*n, i -> if i == 2*n-1 then 1 else 0)));
-- a second covector, to see that the answer does not depend on the choice (one orbit)
analyse("SP(2), another covector", -1, J 2, {1,2,3,5});

<< endl << "== SO(N): symmetric form, single length-one defect (a half-charge defect) ==" << endl;
resSO = {
    analyse("SO(3), covector not isotropic", 1, hyp 3, {1,0,1}),
    analyse("SO(3), covector isotropic", 1, hyp 3, {0,0,1}),
    analyse("SO(5), covector not isotropic", 1, hyp 5, {1,0,0,0,1}),
    analyse("SO(5), covector isotropic", 1, hyp 5, {0,0,0,0,1})};

<< endl << "== checks ==" << endl;
-- SP(n): three local directions (two move the point, one smooths), T2 = T3 = 1, for every n
scan(resSP, t -> assert(t#0 == 3 and t#1 == 1 and t#2 == 1 and t#3 == 0));
<< "SP(n), n = 1,2,3: T1 = 3, T2 = 1, T3 = 1, no form-only deformations   PASS" << endl;
scan(#resSP, k -> assert((resSP#k)#4 == 2*(k+1)+1));
<< "SP(n): Ext^1(E,E) = 2n+1, so 2n-2 sheaf directions do not carry the form   PASS" << endl;
-- SO(N), one length-one defect: only the two point directions, no smoothing direction
scan(resSO, t -> assert(t#0 - t#3 == 2));
<< "SO(N), length-one defect: the only sheaf directions that carry the form move the point (no smoothing)   PASS" << endl;
