load "x1lib.m2";
rk = pt -> rank sub(JX, matrix{pt});
-- order: a_1..a_8, b_1..b_8, w
z17 = toList(17:0_kk);
P1 = replace(4, 1_kk, replace(0, 1_kk, z17));        -- B1 = diag(1,1,-2)
P2 = replace(4, -2_kk, replace(0, 1_kk, z17));       -- B1 = diag(1,-2,1)
P3 = replace(4, 1_kk, replace(0, -2_kk, z17));       -- B1 = diag(-2,1,1)
G  = replace(4, 3_kk, replace(0, 1_kk, z17));        -- generic diag
print {rk P1, rk P2, rk P3, rk G};
-- check points lie on X1
print apply({P1,P2,P3,G}, p -> sub(gens IX, matrix{p}) == 0);
