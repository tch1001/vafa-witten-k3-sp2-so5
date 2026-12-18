load "x1lib.m2";
-- Jacobian rank of X1 at the torus-fixed coordinate points (one coordinate = 1, rest 0)
vs = gens R;
for v in vs do (
    pt := apply(vs, u -> if u == v then 1_kk else 0_kk);
    inX := all(flatten entries gens IX, f -> sub(f, matrix{pt}) == 0);
    rk := if inX then rank sub(JX, matrix{pt}) else -1;
    << toString v << ": in X1 " << inX << ", Jacobian rank " << rk << " (4 = smooth)" << endl);
-- diagonal points B1 = diag(1,-1,0), diag(1,1,-2), B2 similar
for d in {{1,0},{0,1},{1,1},{1,-1},{1,2}} do (
    pt1 := apply(vs, u -> if u == a_1 then d#0 else if u == a_5 then d#1 else 0);
    pt2 := apply(vs, u -> if u == b_1 then d#0 else if u == b_5 then d#1 else 0);
    << "diag B1 " << toString d << ": rank " << rank sub(JX, matrix{apply(pt1,x->x_kk)}) << ";  diag B2: rank " << rank sub(JX, matrix{apply(pt2,x->x_kk)}) << endl);
