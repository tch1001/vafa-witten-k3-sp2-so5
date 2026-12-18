load "x1lib.m2";
names = {"a1","a2","a3","a4","a5","a6","a7","a8","b1","b2","b3","b4","b5","b6","b7","b8","w"};
z17 = toList(17:0_kk);
pt = L -> (p := z17; scan(L, (i,c) -> p = replace(i, c*1_kk, p)); p);
coordIn = q -> (
    M := sub(JX, matrix{q}); r := rank M;
    select(17, v -> rank (M | transpose matrix{apply(17, j -> if j == v then 1_kk else 0_kk)}) == r));
qs = {("a7", pt{(6,1)}), ("a8", pt{(7,1)}), ("b7", pt{(14,1)}), ("b8", pt{(15,1)}), ("w", pt{(16,1)}),
      ("a1pt", pt{(0,1)}), ("a5pt", pt{(4,1)}), ("diagB1 generic", pt{(0,1),(4,3)}), ("diagB1 (0,1,-1)", pt{(4,1)}),
      ("P1 diag(1,1,-2)", pt{(0,1),(4,1)}),
      ("b1pt", pt{(8,1)}), ("diagB2 generic", pt{(8,1),(12,3)}), ("P1' diagB2(1,1,-2)", pt{(8,1),(12,1)}),
      ("diag both generic", pt{(0,1),(4,3),(8,2),(12,7)})};
for x in qs do (
    q := x#1; M := sub(JX, matrix{q});
    << x#0 << ": rank " << rank M << ", coordinate covectors conormal: " << toString apply(coordIn q, v -> names#v) << endl);
