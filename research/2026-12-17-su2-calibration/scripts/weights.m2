-- Behrend weights of the Higgs charts from the normal cone (helper conelib.m2 of the charge 5 odd note),
-- and the Euler obstructions that the "sheaf chart" reading would use instead (helper eulib.m2).
--   nu(0) = sum over cone components  (-1)^(dim support) * multiplicity * Eu_support(0).
load "conelib.m2"; load "eulib.m2";
kk = ZZ/32003;
euAt0 = P -> (if dim P == 0 then 1 else if (degree P == 1) then 1 else first euCone P);
behrend0 = I -> (
    cd := coneData I;
    tot := 0;
    scan(cd, d -> (
        eu := euAt0 d#2;
        << "   cone component: support dim " << d#0 << ", multiplicity " << d#1 << ", Eu at 0 = " << eu << ", support " << toString d#2 << endl;
        tot = tot + (-1)^(d#0) * d#1 * eu));
    tot);

-- (1) g = psi * (y1 y4 - y2 y3) on C^5: the off-diagonal chart c (a.b) at its origin, and the reduced model at
--     a nonsplit self-extension with Phi = 0.
R1 = kk[psi, y1,y2,y3,y4];
g = psi*(y1*y4 - y2*y3);
<< "(1) Crit of psi*(y1 y4 - y2 y3) on C^5" << endl;
nu1 = behrend0 ideal jacobian matrix{{g}};
<< "   Behrend function at the origin: " << nu1 << " ;  (-1)^5 (1 - chi(Milnor fibre)) with chi = 0 is -1" << endl;
assert(nu1 == -1);

-- (1b) z * (x+ . x-) on C^9, x+, x- in C^4: the Higgs chart at S (x) P in the odd SO(5) count at charge 5
R1b = kk[z, p1,p2,p3,p4, m1,m2,m3,m4];
g8 = z*(p1*m1 + p2*m2 + p3*m3 + p4*m4);
<< "(1b) Crit of z*(x+ . x-) on C^9" << endl;
I8 = ideal jacobian matrix{{g8}};
cd8 = coneData I8;
use R1b;
Q8 = ideal(z, p1*m1 + p2*m2 + p3*m3 + p4*m4);
nu8 = 0;
scan(cd8, d -> (
    -- Eu of the cone over a smooth quadric of dimension 6: chi(Q^6) - chi(Q^5) = 8 - 6 = 2
    eu := if dim d#2 == 0 or degree d#2 == 1 then 1 else if d#2 == Q8 then 2 else error "unexpected support";
    << "   cone component: support dim " << d#0 << ", multiplicity " << d#1 << ", Eu at 0 = " << eu << ", support " << toString d#2 << endl;
    nu8 = nu8 + (-1)^(d#0) * d#1 * eu));
<< "   Behrend function at the origin: " << nu8 << " ;  (-1)^9 (1 - chi(Milnor fibre)) with chi = 0 is -1" << endl;
assert(nu8 == -1);

-- (2) charge 2 diagonal chart: f = tr(Phi [x1,x2]) on C^9
R2 = kk[a1,b1,c1, a2,b2,c2, ph,pe,pl];
mat = (a,b,c) -> matrix{{a,b},{c,-a}};
br = (A,B) -> A*B - B*A;
f2 = trace(mat(ph,pe,pl) * br(mat(a1,b1,c1), mat(a2,b2,c2)));
<< "(2) Crit of tr(Phi [x1,x2]) on C^9" << endl;
nu2 = behrend0 ideal jacobian matrix{{f2}};
<< "   Behrend function at the origin: " << nu2 << " ;  (-1)^9 (1 - chi(Milnor fibre)) with chi = 0 is -1" << endl;
assert(nu2 == -1);

-- (3) Euler obstructions of the sheaf charts (no Higgs direction)
R3 = kk[y1,y2,y3,y4];
<< "(3) Euler obstruction at the vertex" << endl;
e3 = first euCone ideal(y1*y4 - y2*y3);
<< "   rank 4 quadric cone: " << e3 << endl; assert(e3 == 2);
R4 = kk[a1,b1,c1, a2,b2,c2];
C2 = ideal flatten entries br(mat(a1,b1,c1), mat(a2,b2,c2));
<< "   commuting pairs in sl_2 (charge 2): dim " << dim C2 << ", prime " << isPrime C2 << endl;
e4 = first euCone C2;
<< "   Eu = " << e4 << endl; assert(e4 == 2);
