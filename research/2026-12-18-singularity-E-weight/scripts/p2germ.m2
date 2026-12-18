load "x1lib.m2";
-- translate to P2: a_1 = 1, a_5 = -2 (B1 = diag(1,-2,1)), everything else 0
S = kk[y_1..y_17, MonomialOrder => {Weights => toList(17:-1)}, Global => false];
phi = map(S, R, {y_1+1, y_2, y_3, y_4, y_5-2, y_6, y_7, y_8, y_9, y_10, y_11, y_12, y_13, y_14, y_15, y_16, y_17});
I = phi IX;
T0 = kk[y_1..y_17];
tc = sub(ideal leadTerm(1, gens gb I), T0);
tc = trim tc;
C = res tc;
<< "tangent cone at P2: dim " << dim tc << ", degree " << degree tc << ", Betti " << toString apply(length C + 1, j -> rank C_j)
   << ", gen degrees " << toString flatten degrees source gens tc << endl;
-- linear part of the tangent cone (smooth directions)
lin = ideal select(flatten entries gens tc, g -> first degree g == 1);
<< "linear forms in tangent cone: " << numgens lin << endl;
