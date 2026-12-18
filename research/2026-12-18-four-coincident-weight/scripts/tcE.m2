load "model.m2"; load "slices4md.m2"; load "glib.m2";
for nm in {"K4a","E3"} do (
I = (value("slice"|nm|"md"))(); (T, J) = linElim I;
J = ideal mingens J;
R1 = (coefficientRing T)[gens T]; J1 = sub(J, vars R1);
TC = tangentCone J1; C = res TC;
stderr << nm << ": embdim " << numgens T << ", mingens orders " << toString sort apply(flatten entries gens J1, g -> min apply(exponents g, e -> sum e)) << ", tangent cone dim " << dim TC << " degree " << degree TC << " Betti " << toString apply(length C+1, j -> rank C_j) << endl;
stderr << "   multidegrees of generators " << toString apply(flatten entries gens J, degree) << endl;
);
