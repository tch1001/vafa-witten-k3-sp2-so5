load "eulib.m2";
kk = if #scriptCommandLine > 1 then ZZ/(value scriptCommandLine#1) else ZZ/32003;
<< "coefficient field: ZZ/" << char kk << endl;
pr = (name, I) -> (t0 := cpuTime(); << name << ": ambient " << numgens ring I << ", dim " << dim I << ", prime " << isPrime I << flush; r := euCone I; << ", Eu = " << r#0 << ", polar multiplicities " << toString r#1 << "  (" << cpuTime()-t0 << " s)" << endl;);
-- Z_Lambda: the slice of the chart at a rank-one framing (S' (x) P and the F0 points).
-- variables: X, Y traceless, G symmetric, M = [[m11, m12],[0, m22]] upper triangular
R = kk[x1,x2,x3,y1,y2,y3,g1,g2,g3,m11,m12,m22];
X = matrix{{x1,x2},{x3,-x1}}; Y = matrix{{y1,y2},{y3,-y1}}; G = matrix{{g1,g2},{g2,g3}};
M = matrix{{m11,m12},{0,m22}};
e1 = G*X - transpose(X)*G; e2 = G*Y - transpose(Y)*G; e3 = X*Y - Y*X + (M - transpose M)*G;
ZL = ideal(e1_(0,1), e2_(0,1), e3_(0,0), e3_(0,1), e3_(1,0), trace(M*G));
pr("Z_Lambda (vertex = S' (x) P), hand value 4", ZL);
