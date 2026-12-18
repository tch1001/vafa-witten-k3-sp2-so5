load "model.m2"; load "mslices.m2";
for nm in {"K4a","K6a","K6b","K8","K3a"} do (
  I := (value("slice"|nm))(); T := ring I;
  dg := degrees T;
  inv := select(#dg, j -> (dg#j)#2 == 0 and (dg#j)#3 == 0);
  Tp := kk[apply(inv, j -> T_j)];
  phi := map(Tp, T, apply(#dg, j -> if member(j, inv) then Tp_(position(inv, x -> x == j)) else 0_Tp));
  J := phi I;
  J0 := sub(jacobian J, apply(gens Tp, v -> v => 0));
  stderr << nm << ": T'-inv vars " << #inv << ", dim " << dim J << ", rank lin " << rank J0 << ", chars " << toString apply(inv, j -> take(dg#j,2)) << endl;
)
