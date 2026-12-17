-- The local model of twisted symplectic rank-4 sheaves near a two-defect point over S_0 (x) P.
-- Framed symplectic sheaves with c_2 = 2 (maps of monads, as in the weight-48-points note, with
-- the symmetric form G in place of the antisymmetric Omega), cut by the so(P) moment map.
--   variables: X, Y traceless 2x2 (the two displacements), G symmetric 2x2, I1, I2 : W -> V (2x2 each)
--   G X = X^T G,  G Y = Y^T G,  [X,Y] + (M - M^T) G = 0,  tr(M G) = 0,   M = I1 eps I2^T
modelRing = kk -> kk[x1,x2,x3,y1,y2,y3,g1,g2,g3,a11,a12,a21,a22,b11,b12,b21,b22];
modelIdeal = R -> (
    use R;
    X := matrix{{x1,x2},{x3,-x1}}; Y := matrix{{y1,y2},{y3,-y1}};
    G := matrix{{g1,g2},{g2,g3}};
    I1 := matrix{{a11,a12},{a21,a22}}; I2 := matrix{{b11,b12},{b21,b22}};
    eps := matrix{{0,1},{-1,0}} ** R;
    M := I1*eps*transpose(I2);
    e1 := G*X - transpose(X)*G; e2 := G*Y - transpose(Y)*G;
    e3 := X*Y - Y*X + (M - transpose M)*G;
    ideal(e1_(0,1), e2_(0,1), e3_(0,0), e3_(0,1), e3_(1,0), trace(M*G))
    );
