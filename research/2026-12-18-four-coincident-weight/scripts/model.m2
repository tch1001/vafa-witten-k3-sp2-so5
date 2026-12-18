-- framed symplectic monad equations, k = 2 and 3, as in research/2026-12-18-defect-weight
kk = ZZ/32003;
S2 = kk[p_(0,0)..p_(1,1), q_(0,0)..q_(1,1), i_(0,0)..i_(1,3), o_(0,0),o_(0,1),o_(1,1)];
Ifr2 = (
  B1 := transpose genericMatrix(S2, p_(0,0), 2, 2);
  B2 := transpose genericMatrix(S2, q_(0,0), 2, 2);
  iM := transpose genericMatrix(S2, i_(0,0), 4, 2);
  Om := genericSymmetricMatrix(S2, o_(0,0), 2);
  Gi := -sub(matrix{{0,1,0,0},{-1,0,0,0},{0,0,0,1},{0,0,-1,0}}, S2);
  E1 := Om*B1 - transpose(B1)*Om; E2 := Om*B2 - transpose(B2)*Om;
  Mu := B1*B2 - B2*B1 + iM*Gi*transpose(iM)*Om;
  ideal(E1_(0,1),E2_(0,1)) + ideal flatten entries Mu);
S3 = kk[p_(0,0)..p_(2,2), q_(0,0)..q_(2,2), i_(0,0)..i_(2,3), o_(0,0),o_(0,1),o_(0,2),o_(1,1),o_(1,2),o_(2,2)];
Ifr3 = (
  B1 := transpose genericMatrix(S3, p_(0,0), 3, 3);
  B2 := transpose genericMatrix(S3, q_(0,0), 3, 3);
  iM := transpose genericMatrix(S3, i_(0,0), 4, 3);
  Om := genericSymmetricMatrix(S3, o_(0,0), 3);
  Gi := -sub(matrix{{0,1,0,0},{-1,0,0,0},{0,0,0,1},{0,0,-1,0}}, S3);
  E1 := Om*B1 - transpose(B1)*Om; E2 := Om*B2 - transpose(B2)*Om;
  Mu := B1*B2 - B2*B1 + iM*Gi*transpose(iM)*Om;
  ideal(E1_(0,1),E1_(0,2),E1_(1,2),E2_(0,1),E2_(0,2),E2_(1,2)) + ideal flatten entries Mu);
S4 = kk[p_(0,0)..p_(3,3), q_(0,0)..q_(3,3), i_(0,0)..i_(3,3), o_(0,0),o_(0,1),o_(0,2),o_(0,3),o_(1,1),o_(1,2),o_(1,3),o_(2,2),o_(2,3),o_(3,3)];
Ifr4 = (
  B1 := transpose genericMatrix(S4, p_(0,0), 4, 4);
  B2 := transpose genericMatrix(S4, q_(0,0), 4, 4);
  iM := transpose genericMatrix(S4, i_(0,0), 4, 4);
  Om := genericSymmetricMatrix(S4, o_(0,0), 4);
  Gi := -sub(matrix{{0,1,0,0},{-1,0,0,0},{0,0,0,1},{0,0,-1,0}}, S4);
  E1 := Om*B1 - transpose(B1)*Om; E2 := Om*B2 - transpose(B2)*Om;
  Mu := B1*B2 - B2*B1 + iM*Gi*transpose(iM)*Om;
  ideal flatten flatten apply(4, a -> apply(toList(a+1..3), b -> {E1_(a,b), E2_(a,b)})) + ideal flatten entries Mu);
