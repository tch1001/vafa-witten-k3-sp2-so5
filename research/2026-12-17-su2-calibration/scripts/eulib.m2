-- Local Euler obstruction at the vertex of an affine cone, by polar multiplicities
-- (Le-Teissier):  Eu = sum_k (-1)^k m_k,  m_k = degree of the k-th polar variety.
-- After a random linear change of coordinates the k-th polar variety is the closure, in the
-- smooth locus, of the points where the Jacobian restricted to the first e+k-1 coordinates
-- drops rank (e = codimension).  Homogeneous prime ideals only.
euCone = I -> (
    R := ring I; kk := coefficientRing R; n := numgens R;
    d := dim I; e := n - d;
    A := random(kk^n, kk^n);
    while det A == 0 do A = random(kk^n, kk^n);
    phi := map(R, R, (vars R) * A);
    I1 := phi I;
    Jac := jacobian I1;                              -- rows = variables, columns = generators
    r := numcols Jac;
    -- a random e x e minor combination, to saturate away the singular locus
    h := sum(6, t -> (
        rr := random(kk^e, kk^n) ; cc := random(kk^r, kk^e);
        det(rr * Jac * cc)));
    ms := apply(d, k -> (
        if k == 0 then degree I1 else (
            Jk := Jac^(toList(0..e+k-2));
            cmb := apply(8 + 4*k, t -> det(Jk^(sort take(random toList(0..e+k-2), e)) * random(kk^r, kk^e)));
            Pk := saturate(I1 + ideal cmb, h);
            if dim Pk == d - k then degree Pk else (if dim Pk < d - k then 0 else error "polar variety too big"))));
    (sum(d, k -> (-1)^k * ms#k), ms)
    );
