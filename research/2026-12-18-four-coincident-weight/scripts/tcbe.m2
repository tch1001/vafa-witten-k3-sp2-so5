nm = scriptCommandLine#1;
kk = ZZ/32003;
load ("ncgerm_"|nm|".m2");
TC = ideal mingens tangentCone Ig;
R = ring TC;
L = select(flatten entries gens TC, f -> first degree f == 1);
stderr << nm << " tangent cone: gens " << numgens TC << ", linear forms " << #L << ", codim " << codim TC << ", degree " << degree TC << endl;
P = if #L > 0 then minimalPresentation (TC * (R / ideal L)) else TC;
J = ideal mingens P; T2 = ring J;
C = res J; stderr << nm << " TC after linear forms: gens " << numgens J << " Betti " << toString apply(length C + 1, j -> rank C_j) << " codim " << codim J << " in " << numgens T2 << " vars" << endl;
if numgens J == 5 and codim J == 3 then (
ents = flatten entries C.dd_2;
stderr << nm << " BE: matrix " << numrows C.dd_2 << "x" << numcols C.dd_2 << ", linear span of entries " << rank sub(jacobian matrix{ents}, apply(gens T2, v -> v => 0)) << endl;);
