nm = scriptCommandLine#1;
kk = ZZ/32003;
load ("ncgerm_"|nm|".m2");
t0 = cpuTime();
TC = ideal mingens tangentCone Ig;
stderr << nm << " tangent cone: gens " << numgens TC << " degrees " << toString flatten degrees TC << ", codim " << codim TC << ", degree " << degree TC << " (" << cpuTime()-t0 << "s)" << endl;
C = res TC; stderr << nm << " TC Betti " << toString apply(length C + 1, j -> rank C_j) << endl;
