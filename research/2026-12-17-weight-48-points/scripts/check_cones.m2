-- Run:  M2 --script check_cones.m2
load "conelib.m2";
kk = if #scriptCommandLine > 1 then ZZ/(value scriptCommandLine#1) else ZZ/32003;
<< "coefficient field: ZZ/" << char kk << endl;
pr = (name, I) -> (
    << name << endl;
    << "   ambient dim " << numgens ring I << ", scheme dim " << dim I << endl;
    scan(coneData I, d -> << "   cone component: support dim " << d#0 << ", multiplicity " << d#1 << ", support " << toString d#2 << endl);
    );

-- (0) method check: a line with an embedded point, known answer L with mult 1 and the origin with mult 2
R0 = kk[x,y];
pr("(0) toy: ideal (x*y, y^2), expect the line (mult 1) and the origin (mult 2)", ideal(x*y, y^2));

-- (1) reduced Segre cone X x Y = 0 in C^6: expect one component, mult 1
R1 = kk[X1,X2,X3,Y1,Y2,Y3];
q1 = X2*Y3-X3*Y2; q2 = X3*Y1-X1*Y3; q3 = X1*Y2-X2*Y1;
pr("(1) Segre cone X x Y = 0", ideal(q1,q2,q3));

-- (2) model at a repeated-point defect with a = 0, Gram matrix Z0 != 0 (after eliminating t):
--     q1 = q2 = 0, q3 X = q3 Y = 0, q3 a = 0   in C^7
R2 = kk[X1,X2,X3,Y1,Y2,Y3,a];
q1 = X2*Y3-X3*Y2; q2 = X3*Y1-X1*Y3; q3 = X1*Y2-X2*Y1;
pr("(2) a = 0, Z0 != 0 stratum", ideal(q1,q2,q3*X1,q3*X2,q3*X3,q3*Y1,q3*Y2,q3*Y3,q3*a));

-- (3) the full slice at one of the 48 special points (11 variables)
R3 = kk[X1,X2,X3,Y1,Y2,Y3,Z1,Z2,Z3,t,a];
q1 = X2*Y3-X3*Y2; q2 = X3*Y1-X1*Y3; q3 = X1*Y2-X2*Y1;
pr("(3) slice at a special point: tX = tY = 0, XxY = tZ, ta = 0",
   ideal(t*X1,t*X2,t*X3,t*Y1,t*Y2,t*Y3,q1-t*Z1,q2-t*Z2,q3-t*Z3,t*a));

-- (4) method check against the repo's own charge-3 chart (work/k3-main.md, section 4.2):
--     Z = {(u,B) in C^2 x sl_2 : B u = 0}, two components of multiplicity 1, ambient weight 3 at the origin
R4 = kk[u1,u2,b1,b2,b3];
pr("(4) repo charge-3 chart B u = 0, expect two components of multiplicity 1", ideal(b1*u1+b2*u2, b3*u1-b1*u2));
