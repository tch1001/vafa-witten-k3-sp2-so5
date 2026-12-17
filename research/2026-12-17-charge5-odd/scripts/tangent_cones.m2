-- Tangent cones of the local model at representative points (17 Dec 2026).
-- Where the tangent cone is a linear space the point is smooth (weight 1); where it is a
-- nondegenerate quadric cone in 2r variables times a linear space, and the singular locus has
-- the complementary dimension, the weight (Euler obstruction) is 2.
load "model.m2"
kk = ZZ/32003
R = modelRing kk
J = modelIdeal R
tc = (name, P) -> (
    -- P: list of (variable => value); all other coordinates are zero
    vals := new MutableHashTable; scan(gens R, v -> vals#v = 0_kk); scan(P, o -> vals#(o#0) = (o#1)_kk);
    assert(sub(J, apply(gens R, v -> v => vals#v)) == 0);
    sh := map(R, R, apply(gens R, v -> v => v + vals#v));
    T := tangentCone sh J;
    G := flatten entries mingens T;
    lin := select(G, f -> first degree f == 1); non := select(G, f -> first degree f > 1);
    rk := if #non == 1 and first degree non#0 == 2 then rank diff(vars R, transpose diff(vars R, matrix{{non#0}})) else -1;
    print(name | ": dim " | toString dim T | ", degree " | toString degree T | ", linear forms " | toString(#lin)
        | ", other generators of degrees " | toString apply(non, f -> first degree f)
        | (if rk >= 0 then ", quadric of rank " | toString rk else ""));
    );
use R
-- two defects at one point, G = 0
tc("type A, line with c != 0, T != 0 (expect smooth x quadric... weight 2)", {a11=>1, b22=>1, a22=>2, b11=>1})
tc("type A, K = W (x) u, c != 0, T = 0 (weight 3: cubic)", {a11=>1, a22=>1, b11=>1, b22=>1})
tc("type A, Lagrangian L, c = 0, T != 0 (weight 3)", {a11=>1, a22=>1, b11=>1, b22=>-1})
tc("type A, nilpotent type, c = 0, T null (weight 3)", {a12=>1, a21=>1, b11=>1})
tc("type A, S' (x) P, rank-one I (weight 4 by hand)", {a11=>1, b21=>1})
tc("type C, C0: i = v2 (x) rho, rho of rank 2 (weight 1)", {x2=>1, a21=>1, b22=>1})
tc("type C, F1 (weight 1)", {x2=>1, a11=>1, b22=>1, a22=>1})
tc("type C, F0: rank-one I, Phi invertible (weight 2)", {x2=>1, a11=>1, b21=>1})
tc("type C, S_0 + (non-locally-free S_--): i = v2 (x) phi (x) w, phi not isotropic (weight 2)", {x2=>1, a21=>1, b21=>1})
-- one defect on the unstable bundle E_{p,w}, at the same point: G of rank one
tc("defect on E_{p,w} at p, fixed point (G = E11)", {g1=>1, a11=>1, b21=>1})
tc("defect on E_{p,w} at p, general point", {g1=>1, a11=>1, b21=>1, a22=>3, x3=>2, y3=>5})
-- one defect on E_{p,w} at another point q: X with two eigenvalues, G of rank one at the first
tc("defect on E_{p,w} at q != p, general point", {x1=>1, g1=>1, a11=>1, b21=>1, b22=>2, a21=>3, a22=>5, y3=>-1})
tc("defect on E_{p,w} at q != p, c = 0", {x1=>1, g1=>1, a11=>1, b21=>1, a21=>3, a22=>5})
-- two defects at two points, both of rank one (quadric of rank 4 expected), and one of rank one (smooth)
tc("two points, both defects of rank one", {x1=>1, a11=>1, b11=>1, a21=>1, b21=>-1})
tc("two points, one defect of rank one", {x1=>1, a11=>1, b11=>1, a21=>1, b22=>1})
