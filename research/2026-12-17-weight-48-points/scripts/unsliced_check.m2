-- Consistency check of the hand-made slice: the same computation on the unsliced equations.
-- Variables: X, Y traceless 2x2 (the traceless parts of B1, B2), t (Omega = t*w0), i a 2x5 matrix.
-- Framed strict orthogonal sheaves with c2 = 2 (monad maps E -> E-dual):
--     t X = 0,  t Y = 0,  [X,Y] + t (i Gam i^T) w0 = 0
-- gluing into the K3 (so(2) moment map):      t det(i|_U) = 0
-- Weighted homogeneous with deg i = 1, deg X = deg Y = deg t = 2.
-- Run:  M2 --script unsliced_check.m2
kk = ZZ/32003;
R = kk[x1,x2,x3,y1,y2,y3,t,i_(1,1)..i_(2,5), Degrees => {2,2,2,2,2,2,2,1,1,1,1,1,1,1,1,1,1}];
X = matrix{{x1,x2},{x3,-x1}}; Y = matrix{{y1,y2},{y3,-y1}};
w0 = matrix{{0,1},{-1,0}};
Gam = matrix{{0,1,0,0,0},{1,0,0,0,0},{0,0,0,1,0},{0,0,1,0,0},{0,0,0,0,1}};   -- basis e1,e2,g+,g-,g0
im = matrix{{i_(1,1),i_(1,2),i_(1,3),i_(1,4),i_(1,5)},{i_(2,1),i_(2,2),i_(2,3),i_(2,4),i_(2,5)}};
M = (im*Gam*transpose im)*w0;
C = X*Y-Y*X + t*M;
a = det submatrix(im, {0,1});
I = ideal(t*x1,t*x2,t*x3,t*y1,t*y2,t*y3, C_(0,0), C_(0,1), C_(1,0), t*a);
assert(C_(0,0)+C_(1,1) == 0);
g = flatten entries gens I;
m = #g; n = numgens R;
S = kk[gens R, w_1..w_m, u, Degrees => join(flatten degrees R, apply(g, f -> (first degree f)+1), {1})];
gS = apply(g, f -> sub(f,S));
J = ideal apply(m, k -> S_(n+k) - S_(n+m)*gS#k);
T = kk[gens R, w_1..w_m, Degrees => join(flatten degrees R, apply(g, f -> (first degree f)+1))];
time rees = sub(eliminate(S_(n+m), J), T);
NC = rees + sub(I,T);
<< "normal cone dim " << dim NC << " (ambient " << n << ")" << endl;
time mp = minimalPrimes NC;
tops = select(mp, P -> dim P == dim NC);
<< "top-dimensional components of the normal cone: " << #tops << endl;
wv = apply(m, k -> T_(n+k));
-- base point: a special point.  rows r1 = (1,-1/2,0,0,1), r2 = (0,0,1,0,0), X = Y = 0, t = 0
bp = map(kk, R, {0,0,0,0,0,0,0, 1,-1/2,0,0,1, 0,0,1,0,0});
-- a generic repeated-point defect with a = 0 and nonzero Gram matrix: r1 = (1,-1/2,0,0,2), r2 = (0,0,1,1,0)
bp1 = map(kk, R, {0,0,0,0,0,0,0, 1,-1/2,0,0,2, 0,0,1,1,0});
-- a generic repeated-point defect with a != 0
bp2 = map(kk, R, {0,0,0,0,0,0,0, 1,0,0,0,2, 0,1,1,1,0});
scan(tops, P -> (
    others = select(tops, P2 -> P2 != P);
    f = product apply(others, P2 -> (first select(flatten entries gens P2, h -> h % P != 0)));
    Q = saturate(NC, f);
    supp = sub(eliminate(wv, P), R);
    << "  support dim " << dim supp << ", multiplicity " << degree Q / degree P
       << ", through special point: " << (bp(supp) == 0)
       << ", through a=0 point: " << (bp1(supp) == 0)
       << ", through generic point: " << (bp2(supp) == 0) << endl;
    << "     support = " << toString supp << endl;
    ));
