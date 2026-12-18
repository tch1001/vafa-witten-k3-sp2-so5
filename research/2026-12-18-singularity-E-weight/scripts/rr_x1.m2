-- Independent recheck of the reduction of the E germ to X1 x C^5.
-- Own gauge slice at the E point: i = [I_3 | x] (colours 0,1,2 -> k0,k1,k2, colour 3 -> x), B1,B2,Omega free.
kk = ZZ/32003;
lead = f -> (m := min apply(exponents f, e -> sum e); sum select(terms f, t -> sum first exponents t == m));
tcone = (J) -> (T := ring J; Tl := kk[gens T, MonomialOrder => {Weights => apply(gens T, v -> -1)}, Global => false]; G := gens gb sub(J, Tl); trim ideal apply(flatten entries G, f -> sub(lead f, T)));
-- X1
R = kk[a_1..a_8, b_1..b_8, w];
sl3 = v -> matrix{{v#0, v#1, v#2},{v#3, v#4, v#5},{v#6, v#7, -v#0-v#4}};
C1 = sl3 {a_1,a_2,a_3,a_4,a_5,a_6,a_7,a_8}; C2 = sl3 {b_1,b_2,b_3,b_4,b_5,b_6,b_7,b_8};
Cm = C1*C2 - C2*C1;
-- Omega solved from [B1,B2] + A0 Omega = 0: rows 0,1 of Omega are J*rows of C; row 2 by symmetry; Omega_22 = w
Om1 = matrix{{Cm_(1,0), Cm_(1,1), Cm_(1,2)},{-Cm_(0,0), -Cm_(0,1), -Cm_(0,2)},{Cm_(1,2), -Cm_(0,2), w}};
F1 = Om1*C1 - transpose(C1)*Om1; F2 = Om1*C2 - transpose(C2)*Om1;
IX1 = ideal(Cm_(2,0), Cm_(2,1), Cm_(2,2), Om1_(0,1) - Om1_(1,0), F1_(0,1),F1_(0,2),F1_(1,2),F2_(0,1),F2_(0,2),F2_(1,2));
IX1 = trim IX1;
TCx = tcone IX1;
<< "X1 (own derivation, w eliminated by hand): dim " << dim IX1 << ", min gens " << numgens IX1
   << ", Betti " << toString apply(length res IX1 + 1, j -> rank (res IX1)_j)
   << ", tangent cone degree " << degree TCx << " Betti " << toString apply(length res TCx + 1, j -> rank (res TCx)_j) << endl;
<< "X1 prime: " << isPrime IX1 << endl;
