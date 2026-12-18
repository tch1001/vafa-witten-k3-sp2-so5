kk = ZZ/32003;
-- E model with trace-free B (the point E and its translates split off)
R = kk[a_1..a_8, b_1..b_8, o_(0,0),o_(0,1),o_(0,2),o_(1,1),o_(1,2),o_(2,2), Degrees => join(toList(16:1), toList(6:2))];
sl3 = v -> matrix{{v#0, v#1, v#2},{v#3, v#4, v#5},{v#6, v#7, -v#0-v#4}};
B1 = sl3 {a_1,a_2,a_3,a_4,a_5,a_6,a_7,a_8}; B2 = sl3 {b_1,b_2,b_3,b_4,b_5,b_6,b_7,b_8};
Om = matrix{{o_(0,0),o_(0,1),o_(0,2)},{o_(0,1),o_(1,1),o_(1,2)},{o_(0,2),o_(1,2),o_(2,2)}};
A0 = matrix{{0,1,0},{-1,0,0},{0,0,0}};
E1 = Om*B1 - transpose(B1)*Om; E2 = Om*B2 - transpose(B2)*Om;
I0 = ideal(E1_(0,1),E1_(0,2),E1_(1,2),E2_(0,1),E2_(0,2),E2_(1,2)) + ideal flatten entries (B1*B2 - B2*B1 + sub(A0,R)*Om);
Q = minimalPresentation(R/I0); J = ideal Q; T = ring J;
<< "X1: dim " << dim J << ", embedding dim " << numgens T << ", Betti " << toString apply(length res J + 1, j -> rank (res J)_j)
   << ", weighted gen degrees " << toString sort apply(flatten entries mingens J, g -> first degree g) << ", var degrees " << toString apply(gens T, v -> first degree v) << endl;
<< "prime: " << isPrime J << endl;
-- ordinary tangent cone
Tl = kk[gens T, MonomialOrder => {Weights => apply(gens T, v -> -1)}, Global => false];
G = gens gb sub(J, Tl);
lead = f -> (m := min apply(exponents f, e -> sum e); sum select(terms f, t -> sum first exponents t == m));
Tg = kk[gens T];
TC = trim ideal apply(flatten entries G, f -> sub(lead f, Tg));
<< "ordinary tangent cone: dim " << dim TC << ", degree " << degree TC << ", Betti " << toString apply(length res TC + 1, j -> rank (res TC)_j)
   << ", gen degrees " << toString sort apply(flatten entries mingens TC, g -> first degree g) << endl;
<< "TC prime: " << isPrime TC << endl;
