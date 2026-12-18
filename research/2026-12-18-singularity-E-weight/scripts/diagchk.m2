load "x1lib.m2";
-- (1) smooth points of the P^3 of diagonal pairs where l = a1 + b5 vanishes: is l conormal there?
D = kk[d1,d2,e1,e2];
q = {d1,0,0,0,d2,0,0,0, e1,0,0,0,e2,0,0,0, 0_D};
Jq = sub(JX, matrix{q});   -- 17 x 9 over D
for lc in {{1,0,0,1}, {1,3,-2,5}} do (
  lv = transpose matrix{apply(17, i -> if i == 0 then lc#0 else if i == 4 then lc#1 else if i == 8 then lc#2 else if i == 12 then lc#3 else 0)};
  lq = lc#0*d1 + lc#1*d2 + lc#2*e1 + lc#3*e2;
  Z = minors(5, Jq | sub(lv, D)) + ideal lq;
  Z = saturate(Z, minors(4, Jq));
  Z = saturate(Z, ideal(d1,d2,e1,e2));
  << "l = " << toString lc << " (a1,a5,b1,b5): conormal at a smooth diagonal point with l = 0? " << (Z != ideal 1_D) << endl);
-- where is the diagonal plane singular?  (expect the collision lines (0,2),(1,2))
Sg = radical saturate(minors(4, Jq), ideal(d1,d2,e1,e2));
<< "singular diagonal pairs: " << toString decompose Sg << endl;
