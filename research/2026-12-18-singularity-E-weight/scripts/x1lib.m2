-- X1: the E germ with traces and the smooth framing factor split off (hand derivation, checked against e1.m2).
kk = ZZ/32003;
R = kk[a_1..a_8, b_1..b_8, w, Degrees => join(toList(16:1), {2})];
sl3 = v -> matrix{{v#0, v#1, v#2},{v#3, v#4, v#5},{v#6, v#7, -v#0-v#4}};
B1 = sl3 {a_1,a_2,a_3,a_4,a_5,a_6,a_7,a_8}; B2 = sl3 {b_1,b_2,b_3,b_4,b_5,b_6,b_7,b_8};
Cm = B1*B2 - B2*B1;
Om = matrix{{Cm_(1,0), Cm_(1,1), Cm_(1,2)},{-Cm_(0,0), -Cm_(0,1), -Cm_(0,2)},{Cm_(1,2), -Cm_(0,2), w}};
F1 = Om*B1 - transpose(B1)*Om; F2 = Om*B2 - transpose(B2)*Om;
IX = trim ideal(Cm_(2,0), Cm_(2,1), Cm_(2,2), F1_(0,1),F1_(0,2),F1_(1,2),F2_(0,1),F2_(0,2),F2_(1,2));
JX = jacobian IX;
-- singular locus via random compressed 4x4 minors
randMinors = (n) -> (
    g := numgens IX;
    apply(n, i -> (
        r1 := random(kk^4, kk^g); r2 := random(kk^17, kk^4);
        det(sub(r1,R) * transpose(JX) * sub(r2,R)))));
