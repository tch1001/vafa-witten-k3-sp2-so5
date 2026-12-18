-- Independent recheck of the reduction of the E germ to X1 x C^5.
-- Own gauge slice at the E point: i = [I_3 | x] (colours 0,1,2 -> k0,k1,k2, colour 3 -> x), B1,B2,Omega free.
kk = ZZ/32003;
S = kk[p_(0,0)..p_(2,2), q_(0,0)..q_(2,2), x_0..x_2, o_(0,0),o_(0,1),o_(0,2),o_(1,1),o_(1,2),o_(2,2)];
B1 = transpose genericMatrix(S, p_(0,0), 3, 3);
B2 = transpose genericMatrix(S, q_(0,0), 3, 3);
iM = matrix{{1,0,0,x_0},{0,1,0,x_1},{0,0,1,x_2}};
Om = genericSymmetricMatrix(S, o_(0,0), 3);
Gi = -sub(matrix{{0,1,0,0},{-1,0,0,0},{0,0,0,1},{0,0,-1,0}}, S);
E1 = Om*B1 - transpose(B1)*Om; E2 = Om*B2 - transpose(B2)*Om;
Mu = B1*B2 - B2*B1 + iM*Gi*transpose(iM)*Om;
I = ideal(E1_(0,1),E1_(0,2),E1_(1,2),E2_(0,1),E2_(0,2),E2_(1,2)) + ideal flatten entries Mu;
-- local invariants at the origin (the E point): work in the local ring via tangent cone
lead = f -> (m := min apply(exponents f, e -> sum e); sum select(terms f, t -> sum first exponents t == m));
tcone = (J) -> (
    T := ring J;
    Tl := kk[gens T, MonomialOrder => {Weights => apply(gens T, v -> -1)}, Global => false];
    G := gens gb sub(J, Tl);
    trim ideal apply(flatten entries G, f -> sub(lead f, T)));
TCe = tcone I;
<< "own E slice: dim " << dim I << ", tangent cone: dim " << dim TCe << " degree (multiplicity) " << degree TCe
   << " Betti " << toString apply(length res TCe + 1, j -> rank (res TCe)_j) << endl;
