-- Calibration: traceless two-defect germ Y (colours 0,2; cone over Gr(2,5) x C^4, Euler obstruction 2).
-- Localising with a diagonal form would give 1, so the genericity check must flag such forms.
load "model.m2";
T = kk[x_0..x_14];
f = map(T, S2, {T_0, T_1, T_2, -T_0, T_4, T_5, T_6, -T_4, 1_T, T_8, 0_T, T_9, 0_T, T_10, 1_T, T_11, T_12, T_13, T_14});
IY = trim f Ifr2;
<< "Y: dim " << dim IY << ", homogeneous " << isHomogeneous IY << ", gens " << numgens IY << endl;
-- drop unused vars x3, x7
JY = jacobian IY;
nm = {"p00","p01","p10","-","q00","q01","q10","-","i01","i03","i11","i13","o00","o01","o11"};
groups = {{0,4},{1,5},{2,6},{8},{9,10},{11},{12},{13},{14}};
lv = transpose matrix{apply(15, i -> if i == 0 then 1_kk else if i == 4 then 2_kk else 0_kk)};   -- l = p00 + 2 q00
for G in groups do (
    -- generic and special points of the fixed component P(span G) inside Y
    A := kk[apply(#G, j -> u_j)];
    pt := apply(15, i -> if member(i, G) then A_(position(G, g -> g == i)) else 0_A);
    inY := sub(gens IY, matrix{pt});
    Jp := sub(JY, matrix{pt});
    r := rank sub(Jp, apply(gens A, v -> v => random kk));
    Z := saturate(ideal inY + minors(r+1, Jp | sub(lv, A)), minors(r, Jp));
    Z = saturate(Z, ideal gens A);
    << "component " << toString apply(G, i -> nm#i) << ": in Y " << (ideal inY == 0) << ", generic Jacobian rank " << r
       << ", l conormal at some smooth point " << (Z != ideal 1_A) << endl);
