kk = ZZ/32003;
R = kk[a_(0,0)..a_(2,2), b_(0,0)..b_(2,2), o_(0,0),o_(0,1),o_(0,2),o_(1,1),o_(1,2),o_(2,2), Degrees => join(toList(18:1), toList(6:2))];
B1 = transpose genericMatrix(R, a_(0,0), 3, 3); B2 = transpose genericMatrix(R, b_(0,0), 3, 3);
Om = matrix{{o_(0,0),o_(0,1),o_(0,2)},{o_(0,1),o_(1,1),o_(1,2)},{o_(0,2),o_(1,2),o_(2,2)}};
A0 = matrix{{0,1,0},{-1,0,0},{0,0,0}};
eqs = (B,O,A,RR) -> (E1 := O*B#0 - transpose(B#0)*O; E2 := O*B#1 - transpose(B#1)*O;
   ideal(E1_(0,1),E1_(0,2),E1_(1,2),E2_(0,1),E2_(0,2),E2_(1,2)) + ideal flatten entries (B#0*B#1 - B#1*B#0 + sub(A,RR)*O));
I0 = eqs({B1,B2}, Om, A0, R);
Q = minimalPresentation(R/I0); J = ideal Q;
<< "E model: dim " << dim I0 << ", embedding dim " << numgens ring J << ", Betti " << toString apply(length res J + 1, j -> rank (res J)_j)
   << ", gen degrees " << toString sort apply(flatten entries mingens J, g -> first degree g) << endl;
