nm = scriptCommandLine#1;
load "model.m2"; load "slices4.m2"; load "glib.m2";
(Tm, Im) = loadGerm nm;
J = ideal mingens Im; C = res J;
<< nm << " Betti " << toString apply(length C + 1, j -> rank C_j) << endl;
if codim J == 3 and rank C_1 == 5 then (
ents = flatten entries C.dd_2;
L = matrix{apply(ents, f -> if f == 0 then 0_Tm else linpart f)};
<< nm << " BE: skew matrix " << numrows C.dd_2 << "x" << numcols C.dd_2 << ", linear-part span " << rank sub(jacobian L, apply(gens Tm, v -> v => 0)) << endl;
);
