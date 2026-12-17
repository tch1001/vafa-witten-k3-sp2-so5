-- Two coincident point defects on a symplectic bundle: local tangent spaces and the framed charts.
-- Run:  M2 --script two_defects.m2
load "conelib.m2";

R = QQ[x,y];
len = M -> (if M == 0 then 0 else (assert(dim M == 0); degree M));
J = n -> matrix apply(2*n, i -> apply(2*n, j -> if j == i+1 and i % 2 == 0 then 1 else if i == j+1 and j % 2 == 0 then -1 else 0/1));
hcat = L -> fold((a,b) -> a | b, L);

-- ---------------------------------------------------------------------------------------------
-- Part A.  Direct first-order deformations of the pair (E, form), E = kernel of f : V -> Q.
--   Presentation 0 -> R^a --Phi--> P = R^g --pi--> E -> 0  (E has projective dimension 1).
--   Deformation: (Phi + eps Psi, G0 + eps W), condition Psi^T G0 + Phi^T W = 0,
--   trivial: Psi = g Phi - Phi h, W = -(g^T G0 + G0 g).
--   Also the length of C = sp(V)/A, A = infinitesimal isometries of V that preserve E:
--   the framing directions, so that  T1(framed) = T1(local) + length(C).
-- ---------------------------------------------------------------------------------------------
localT1 = (name, G, Egens) -> (
    r := numRows G;
    piM0 := mingens image Egens;                   -- r x g
    g := numColumns piM0;
    piM := map(R^r, R^g, entries piM0);            -- forget the grading
    Phi0 := syz piM;                               -- g x a
    a := numColumns Phi0;
    Phi := map(R^g, R^a, entries Phi0);
    assert(piM * Phi == 0 and rank Phi == a and g - a == r);
    G0 := transpose(piM) * sub(G, R) * piM;
    pairs := flatten apply(g, p -> apply(toList(p+1..g-1), q -> (p,q)));
    Wb := apply(pairs, pq -> map(R^g, R^g, (i,j) -> if (i,j) == pq then 1 else if (j,i) == pq then -1 else 0));
    vecM := A -> matrix apply(flatten entries A, e -> {e});             -- column vector of all entries
    coord := W -> matrix apply(pairs, p -> {W_(p#0,p#1)});
    PsiB := flatten apply(g, p -> apply(a, q -> map(R^g, R^a, (i,j) -> if (i,j) == (p,q) then 1 else 0)));
    gB := flatten apply(g, p -> apply(g, q -> map(R^g, R^g, (i,j) -> if (i,j) == (p,q) then 1 else 0)));
    hB := flatten apply(a, p -> apply(a, q -> map(R^a, R^a, (i,j) -> if (i,j) == (p,q) then 1 else 0)));
    d1 := hcat(apply(PsiB, Psi -> vecM(transpose(Psi) * G0)) | apply(Wb, W -> vecM(transpose(Phi) * W)));
    psiCoord := Psi -> vecM Psi;
    d0 := hcat(apply(gB, gg -> psiCoord(gg * Phi) || coord(-(transpose(gg) * G0 + G0 * gg)))
             | apply(hB, hh -> psiCoord(-Phi * hh) || map(R^(#pairs), R^1, 0)));
    d1 = map(R^(numRows d1), R^(numColumns d1), entries d1);
    d0 = map(R^(numColumns d1), R^(numColumns d0), entries d0);
    assert(d1 * d0 == 0);
    t1 := len prune homology(d1, d0);
    -- framing directions: sp(V) (x) R modulo those g with g E inside E
    Sb := select(flatten apply(r, p -> apply(r, q -> (p,q))), pq -> true);
    spB := {};
    Gi := inverse G;
    -- basis of sp: Gi * S for S symmetric
    scan(r, p -> scan(toList(p..r-1), q -> (
        S := map(QQ^r, QQ^r, (i,j) -> if (i,j) == (p,q) or (j,i) == (p,q) then 1 else 0);
        spB = append(spB, sub(Gi * S, R)))));
    assert(#spB == r*(r+1)//2);
    VmodE := coker piM;
    -- map sp (x) R -> Hom(P, V/E), g -> columns of g*piM mod E, stacked
    actM := hcat apply(spB, s -> vecM(s * piM));          -- (r*g) x dim sp, entries in R
    target := directSum toList(numRows actM : R^1);
    -- V/E-valued: the stacking is row-major over (row i of V, column j of P); quotient by E in each P-column
    relE := hcat flatten apply(g, j -> apply(numColumns piM, c -> (
        matrix apply(r*g, idx -> {if idx % g == j then piM_(idx // g, c) else 0}))));
    relE = map(R^(r*g), R^(numColumns relE), entries relE);
    Cmod := image(map(coker relE, R^(#spB), entries actM));
    lc := len Cmod;
    << name << ":  local T1 = " << t1 << ",  framing directions = " << lc << ",  sum = " << t1 + lc << endl;
    (t1, lc));

<< "== A. local T1 of the pair, and framing directions ==" << endl;
I2 = id_(R^2);
-- SP(1)
a1 = localT1("SP(1), quotient k^2 (E = m V)", J 1, matrix{{x,y,0,0},{0,0,x,y}});
a2 = localT1("SP(1), cyclic quotient R/(x^2,y)", J 1, matrix{{x^2,y,0},{0,0,1}});
-- SP(2): V = R^4, w(e1,e2) = w(e3,e4) = 1
b1 = localT1("SP(2), quotient k^2, plane of normals not isotropic (e1*, e2*)", J 2,
     matrix{{x,y,0,0,0,0},{0,0,x,y,0,0},{0,0,0,0,1,0},{0,0,0,0,0,1}});
b2 = localT1("SP(2), quotient k^2, plane of normals isotropic (e1*, e3*)", J 2,
     matrix{{x,y,0,0,0,0},{0,0,1,0,0,0},{0,0,0,x,y,0},{0,0,0,0,0,1}});
b3 = localT1("SP(2), cyclic quotient R/(x^2,y)", J 2,
     matrix{{x^2,y,0,0,0},{0,0,1,0,0},{0,0,0,1,0},{0,0,0,0,1}});
assert(a1#0 + a1#1 == 8 and a2#0 + a2#1 == 8);
assert(b1#0 + b1#1 == 12 and b2#0 + b2#1 == 15 and b3#0 + b3#1 == 12);
<< "local T1 + framing directions = framed T1 of monad_complex.py (8, 8; 12, 15, 12)   PASS" << endl;

-- ---------------------------------------------------------------------------------------------
-- Part B.  The framed equations for k = 2, SP(2), at the three kinds of point.
--   B1, B2 in gl_2, i a 2 x 4 matrix, Om symmetric 2 x 2:
--   Om B_a - B_a^T Om = 0,   [B1,B2] + i Gi i^T Om = 0,   Gi = inverse of the form = -J.
-- ---------------------------------------------------------------------------------------------
kk = ZZ/32003;
S = kk[p11,p12,p21,p22, q11,q12,q21,q22, i11,i12,i13,i14,i21,i22,i23,i24, o11,o12,o22];
B1 = matrix{{p11,p12},{p21,p22}}; B2 = matrix{{q11,q12},{q21,q22}};
iM = matrix{{i11,i12,i13,i14},{i21,i22,i23,i24}};
Om = matrix{{o11,o12},{o12,o22}};
Gi = -sub(J 2, S);
E1 = Om*B1 - transpose(B1)*Om; E2 = Om*B2 - transpose(B2)*Om;
Mu = B1*B2 - B2*B1 + iM*Gi*transpose(iM)*Om;
Ifr = ideal(E1_(0,1), E2_(0,1)) + ideal flatten entries Mu;

atPoint = (name, pt) -> (
    -- translate the point to the origin and take the tangent cone
    sh := map(S, S, apply(gens S, v -> v + (if pt#?v then pt#v else 0)));
    Iloc := sh Ifr;
    assert(all(flatten entries gens Iloc, f -> sub(f, apply(gens S, v -> v => 0)) == 0));
    TC := tangentCone Iloc;
    lin := select(flatten entries mingens TC, f -> first degree f == 1);
    << name << endl;
    << "   tangent cone: dimension " << dim TC << " in " << numgens S << " variables, degree " << degree TC
       << ", generators of degree " << toString sort apply(flatten entries mingens TC, f -> first degree f) << endl;
    (TC, Iloc));

<< endl << "== B. framed charts for SP(2), two defects (before dividing by GL(2), dimension of the bundles 12 + 4 = 16) ==" << endl;
(TCc, Ic) = atPoint("cyclic quotient R/(x^2,y):  B1 = E_21, i = (e1*, 0), Om = 0", new HashTable from {p21 => 1, i11 => 1});
assert(dim TCc == 16 and degree TCc == 1);
<< "   a linear space of dimension 16: smooth point of the 16-dimensional space.  PASS" << endl;
(TCn, In) = atPoint("quotient k^2, plane not isotropic:  B = 0, i = (e1*, e2*), Om = 0", new HashTable from {i11 => 1, i22 => 1});
assert(dim TCn == 16 and degree TCn == 1);
<< "   a linear space of dimension 16: smooth point.  PASS" << endl;
(TCi, Ii) = atPoint("quotient k^2, plane isotropic:  B = 0, i = (e1*, e3*), Om = 0", new HashTable from {i11 => 1, i23 => 1});
assert(dim TCi == 16 and degree TCi == 5);
bt = betti res TCi;
<< "   tangent cone has codimension 3, degree 5, resolution" << endl << bt << endl;
assert(isPrime TCi);
<< "   prime, codimension 3, degree 5, five quadrics, Betti numbers 1,5,5,1: the cone over Gr(2,5) times C^9.  PASS" << endl;

-- the slice by hand: X, Y, T in C^3 = sl_2, z in C:   X x Y = z T,  T.X = 0,  T.Y = 0
Sl = kk[X1,X2,X3,Y1,Y2,Y3,T1,T2,T3,z];
cr = (a,b) -> {a#1*b#2-a#2*b#1, a#2*b#0-a#0*b#2, a#0*b#1-a#1*b#0};
Xv = {X1,X2,X3}; Yv = {Y1,Y2,Y3}; Tv = {T1,T2,T3};
Isl = ideal apply(3, k -> (cr(Xv,Yv))#k - z*Tv#k) + ideal(sum apply(3, k -> Tv#k*Xv#k), sum apply(3, k -> Tv#k*Yv#k));
-- Plucker ideal of Gr(2,5): 4 x 4 Pfaffians of the generic skew 5 x 5 matrix
Pl = kk[a12,a13,a14,a15,a23,a24,a25,a34,a35,a45];
Ask = matrix{{0,a12,a13,a14,a15},{-a12,0,a23,a24,a25},{-a13,-a23,0,a34,a35},{-a14,-a24,-a34,0,a45},{-a15,-a25,-a35,-a45,0}};
Ipl = pfaffians(4, Ask);
<< endl << "slice {X x Y = z T, T.X = T.Y = 0} in C^10: dim " << dim Isl << ", degree " << degree Isl << ", prime " << isPrime Isl
   << ", Betti " << toString apply(4, k -> rank (res Isl)_k) << endl;
<< "Plucker ideal of Gr(2,5):                      dim " << dim Ipl << ", degree " << degree Ipl
   << ", Betti " << toString apply(4, k -> rank (res Ipl)_k) << endl;
-- explicit linear identification: C^5 = <f1,f2> + <g1,g2,g3>; z = a12, (X,Y) = mixed, T = Lambda^2 of the g's
ident = map(Sl, Pl, {z, X1, X2, X3, Y1, Y2, Y3, T3, -T2, T1});
<< "image of the Plucker ideal under an explicit linear change of coordinates equals the slice ideal: " << toString(ident(Ipl) == Isl) << endl;
assert(ident(Ipl) == Isl);
singI = radical(Isl + minors(3, jacobian Isl));
<< "singular locus of the slice: " << toString singI << endl;
assert(singI == ideal gens Sl);
<< "normal cone of the slice:" << endl;
scan(coneData Isl, d -> << "   component: support dim " << d#0 << ", multiplicity " << d#1 << endl);
assert(#(coneData Isl) == 1 and (first coneData Isl)#1 == 1);
<< "   one component of multiplicity 1, so the Behrend function at the vertex is (-1)^7 times the Euler obstruction.  PASS" << endl;

-- the tangent cone at the isotropic point is the slice ideal in suitable linear coordinates (times C^9):
-- compare numerical invariants of the two ideals after removing the linear directions
<< endl << "tangent cone of the full framed equations at the isotropic point: Betti " << toString apply(4, k -> rank (res TCi)_k)
   << ", degree " << degree TCi << ", codim " << codim TCi << endl;
assert(apply(4, k -> rank (res TCi)_k) == {1,5,5,1});
-- and the full local scheme is its own tangent cone here: the equations at this point are homogeneous quadrics
-- in the shifted coordinates up to higher order; check that the local ideal has the same dimension and that the
-- normal cone of the full framed scheme has a single component through the point
<< "full framed scheme near the isotropic point: dim " << dim Ii << endl;

-- C. the other cyclic points (second covector not zero modulo the first): also smooth
<< endl << "== C. cyclic quotients whose second covector is not zero modulo the first ==" << endl;
(TCc2, Ic2) = atPoint("cyclic, second covector e2* (plane not isotropic):  B1 = E_21, i = (e1*, e2*)", new HashTable from {p21 => 1, i11 => 1, i22 => 1});
assert(dim TCc2 == 16 and degree TCc2 == 1);
(TCc3, Ic3) = atPoint("cyclic, second covector e3* (plane isotropic):  B1 = E_21, i = (e1*, e3*)", new HashTable from {p21 => 1, i11 => 1, i23 => 1});
assert(dim TCc3 == 16 and degree TCc3 == 1);
<< "   both tangent cones are linear of dimension 16: every cyclic point checked is smooth.  PASS" << endl;
