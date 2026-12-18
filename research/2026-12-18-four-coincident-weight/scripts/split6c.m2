nm = scriptCommandLine#1;
load "model.m2"; load "slices4md.m2"; load "glib.m2";
I = (value("slice"|nm|"md"))(); (T, J) = linElim I;
Gm = flatten entries mingens J; degs = apply(Gm, degree);
R = (coefficientRing T)[gens T];  -- standard grading
G = apply(Gm, g -> sub(g, R));
ord2 = f -> sum select(terms f, t -> sum first exponents t == 2);
Q = apply(G, ord2);
stderr << nm << ": " << #Q << " T-eigen gens, multidegrees " << toString degs << endl;
stderr << "  order-2 parts: orders " << toString apply(G, g -> min apply(terms g, t -> sum first exponents t)) << ", codim " << codim ideal Q << ", degree " << degree ideal Q << endl;
cnt = 0;
for S in subsets(#Q, 5) do if member(0, S) then (
   J1 = ideal Q_S; J2 = ideal Q_(toList(set(0..#Q-1) - set S));
   if codim J1 == 3 and codim J2 == 3 then (
     C1 = res J1; C2 = res J2;
     sp1 = rank sub(jacobian matrix{flatten entries C1.dd_2}, apply(gens R, v -> v => 0));
     sp2 = rank sub(jacobian matrix{flatten entries C2.dd_2}, apply(gens R, v -> v => 0));
     sp = rank sub(jacobian matrix{flatten entries C1.dd_2 | flatten entries C2.dd_2}, apply(gens R, v -> v => 0));
     stderr << toString S << " degrees " << degree J1 << "," << degree J2 << " Betti " << toString apply(4, j -> rank C1_j) << toString apply(4, j -> rank C2_j) << " spans " << sp1 << "," << sp2 << " joint " << sp << endl; cnt = cnt + 1));
stderr << "done, " << cnt << " candidate splits" << endl;
