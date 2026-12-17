load "eulib.m2";
kk = if #scriptCommandLine > 1 then ZZ/(value scriptCommandLine#1) else ZZ/32003;
<< "coefficient field: ZZ/" << char kk << endl;
pr = (name, I) -> (t0 := cpuTime(); r := euCone I; << name << ": Eu = " << r#0 << ", polar multiplicities " << toString r#1 << "  (" << cpuTime()-t0 << " s)" << endl;);
R = kk[a,b,c]; pr("quadric cone in 3 variables, expect 0", ideal(a*b-c^2));
R = kk[a,b,c,d]; pr("quadric cone in 4 variables, expect 2", ideal(a*b-c*d));
R = kk[a,b,c,d,e]; pr("quadric cone in 5 variables, expect 0", ideal(a*b-c*d+e^2));
R = kk[x_1..x_6]; pr("cone over P1 x P2, expect 2", minors(2, genericMatrix(R,2,3)));
R = kk[x_1..x_9]; pr("3x3 determinant, expect 3", ideal det genericMatrix(R,3,3));
-- Z_T: pairs (N, lambda), N a 3x2 matrix of rank <= 1, lambda^T N = 0
R = kk[n_1..n_6, l_1..l_3]; N = genericMatrix(R,3,2); lam = matrix{{l_1,l_2,l_3}};
pr("Z_T = {rank N <= 1, lambda N = 0}, hand value 3", minors(2,N) + ideal(lam*N));
