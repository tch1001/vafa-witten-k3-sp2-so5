-- Local models of the Higgs stack at the torus-fixed repeated-point defects (stabiliser O(2), Higgs field z).
-- Run:  M2 --script fixed_points.m2
load "conelib.m2";
kk = if #scriptCommandLine > 1 then ZZ/(value scriptCommandLine#1) else ZZ/32003;
<< "coefficient field: ZZ/" << char kk << endl;
pr = (name, I) -> (
    << name << endl;
    << "   ambient dim " << numgens ring I << ", scheme dim " << dim I << endl;
    scan(coneData I, d -> << "   cone component: support dim " << d#0 << ", multiplicity " << d#1 << ", support " << toString d#2 << endl);
    );

-- (F0) basic model of a smooth fixed point with k = 2 weight directions: z v = 0
RF0 = kk[v1,v2,z];
pr("(F0) z v = 0, v in C^2", ideal(z*v1, z*v2));

-- (F1) R inside G: Gram matrix Z0 != 0, v = i|_U in Mat(2x2) (weights +1 on (v1,v2), -1 on (v3,v4)), a = det v
--      q1 = q2 = 0, q3 X = q3 Y = 0, q3 det(v) = 0, z v = 0
RF1 = kk[X1,X2,X3,Y1,Y2,Y3,v1,v2,v3,v4,z];
q1 = X2*Y3-X3*Y2; q2 = X3*Y1-X1*Y3; q3 = X1*Y2-X2*Y1;
pr("(F1) R inside G", ideal(q1,q2,q3*X1,q3*X2,q3*X3,q3*Y1,q3*Y2,q3*Y3,q3*(v1*v4-v2*v3),z*v1,z*v2,z*v3,z*v4));

-- (F1') the same without the Higgs field (z = 0 slice), for comparison
RF1p = kk[X1,X2,X3,Y1,Y2,Y3,v1,v2,v3,v4];
q1 = X2*Y3-X3*Y2; q2 = X3*Y1-X1*Y3; q3 = X1*Y2-X2*Y1;
pr("(F1') R inside G, no Higgs field", ideal(q1,q2,q3*X1,q3*X2,q3*X3,q3*Y1,q3*Y2,q3*Y3,q3*(v1*v4-v2*v3)));

-- (F2) vertex R = U: a is a unit, so t = 0 and the sheaf chart is the Quot chart X x Y = 0, m in Hom(G,K) = C^6.
--      torus weights: X2, Y2: -2;  X3, Y3: +2;  X1, Y1: 0;  rows of m: -1, +1.   Higgs: z * (weighted coordinates) = 0
RF2 = kk[X1,X2,X3,Y1,Y2,Y3,m1,m2,m3,m4,m5,m6,z];
q1 = X2*Y3-X3*Y2; q2 = X3*Y1-X1*Y3; q3 = X1*Y2-X2*Y1;
pr("(F2) vertex R = U", ideal(q1,q2,q3,z*X2,z*X3,z*Y2,z*Y3,z*m1,z*m2,z*m3,z*m4,z*m5,z*m6));
