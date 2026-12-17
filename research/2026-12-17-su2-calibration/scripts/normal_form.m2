-- Exact check of the local normal form of f = tr(Phi mu(x)) at the point
--     x = (e, 0, 0, 0),  Phi = c e      (a nonsplit self-extension with its nilpotent Higgs field),
-- e = [[0,1],[0,0]].  With x_i = [[a_i, b_i],[c_i, -a_i]], Phi = [[ph, pe],[pl, -ph]], b_1 = 1 + bt:
--     f = 2 u ph' - 2 v pl' - 2 pe (a3' c4' - a4' c3')
-- in the coordinates u, v, ph', pl', a3', a4', c3', c4' below; they replace c2, a2, ph, pl, a3, a4, c3, c4
-- by a triangular substitution that is invertible wherever 1 + bt != 0, and the six variables
-- bt, a1, c1, b2, b3, b4 do not appear.
R = QQ[a1,a2,a3,a4, bt,b2,b3,b4, c1,c2,c3,c4, ph,pe,pl];
K = frac R;
mat = (a,b,c) -> matrix{{a,b},{c,-a}};
X = {mat(a1,1+bt,c1), mat(a2,b2,c2), mat(a3,b3,c3), mat(a4,b4,c4)};
P = mat(ph,pe,pl);
br = (A,B) -> A*B - B*A;
mu = br(X#0,X#1) + br(X#2,X#3);
f = trace(P*mu);
u = (1+bt)*c2 - b2*c1 + b3*c4 - b4*c3;
v = (1+bt)*a2 - a1*b2 - a3*b4 + a4*b3;
assert(u == mu_(0,0));
assert(-2*v == mu_(1,0) or -2*v == mu_(0,1));
ph' = ph - pe*a1/(1+bt);  pl' = pl - pe*c1/(1+bt);
a3' = a3 - a1*b3/(1+bt);  a4' = a4 - a1*b4/(1+bt);
c3' = c3 - c1*b3/(1+bt);  c4' = c4 - c1*b4/(1+bt);
g = 2*u*ph' - 2*v*pl' - 2*pe*(a3'*c4' - a4'*c3');
assert(sub(f, K) == g);
<< "normal form identity holds exactly" << endl;
-- the substitution is triangular: clear the denominators of the six new coordinates that have one and take the
-- Jacobian in (c2, a2, ph, pl, a3, a4, c3, c4); det = (1+bt)^2 * (1+bt)^6.
use R;
nums = {lift(u,R), lift(v,R), ph*(1+bt) - pe*a1, pl*(1+bt) - pe*c1, a3*(1+bt) - a1*b3, a4*(1+bt) - a1*b4, c3*(1+bt) - c1*b3, c4*(1+bt) - c1*b4};
scan(6, i -> assert(sub(nums#(i+2), K) == ({ph',pl',a3',a4',c3',c4'}#i)*(1+bt)));
J = matrix apply(nums, w -> apply({c2,a2,ph,pl,a3,a4,c3,c4}, y -> diff(y, w)));
<< "Jacobian determinant of the substitution: (" << toString factor det J << ") / (1+bt)^6" << endl;
assert(det J == (1+bt)^8);
