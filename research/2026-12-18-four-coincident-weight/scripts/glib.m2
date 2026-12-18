linpart = f -> sum select(terms f, t -> sum first exponents t == 1);
-- eliminate variables that occur as c*x + (terms without x) in some generator; no Groebner basis
linElim = I -> (
    R := ring I; G := select(flatten entries gens I, g -> g != 0);
    subs := {};
    done := false;
    while not done do (
        done = true;
        for g in G do (
            if g == 0 then continue;
            cands := select(gens R, v -> (d := diff(v, g); d != 0 and isConstant d and not member(v, apply(subs, s -> s#0))));
            if #cands > 0 then (
                v := first cands; c := diff(v, g); h := g - c*v;
                val := -h * (1/(leadCoefficient c));
                G = apply(G, gg -> sub(gg, v => val));
                subs = apply(subs, s -> (s#0, sub(s#1, v => val)));
                subs = append(subs, (v, val));
                done = false; break;
            );
        );
        G = select(G, g -> g != 0);
    );
    keepv := select(gens R, v -> not member(v, apply(subs, s -> s#0)));
    S := if heft R =!= null then (coefficientRing R)[keepv, Degrees => apply(keepv, v -> degree v), Heft => heft R] else (coefficientRing R)[keepv, Degrees => apply(keepv, v -> degree v)];
    J := ideal apply(G, g -> sub(g, S));
    (S, J));
loadGerm = nm -> (
    fn := "germ_"|nm|".m2";
    if not fileExists fn then (
        I := (value("slice"|nm))();
        (Tm, Im) := linElim I;
        fn << "Tg = kk[" | concatenate between(",", apply(gens Tm, toString)) | ", Degrees => " | toString degrees Tm | "];" << endl
           << "Ig = ideal " | toString flatten entries gens Im | ";" << endl << close;
    );
    load fn; (Tg, Ig));
