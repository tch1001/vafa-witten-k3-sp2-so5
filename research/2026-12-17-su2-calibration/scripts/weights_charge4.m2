-- The charge 4 diagonal chart itself (slow; run separately from weights.m2).
--   part "eu":   Euler obstruction at the vertex of mu^{-1}(0) in sl_2^4 (the sheaf chart; hand value 4)
--   part "cone": Behrend function of Crit tr(Phi mu(x)) on C^15 at the origin from the normal cone (expected -1)
load "conelib.m2"; load "eulib.m2";
kk = ZZ/32003;
mode0 = scriptCommandLine#1;
mat = (a,b,c) -> matrix{{a,b},{c,-a}};
br = (A,B) -> A*B - B*A;
if mode0 == "eu" then (
    R = kk[a_1..a_4, b_1..b_4, c_1..c_4];
    X = apply(4, i -> mat(a_(i+1), b_(i+1), c_(i+1)));
    M = ideal flatten entries (br(X#0,X#1) + br(X#2,X#3));
    M = trim M;
    << "mu^{-1}(0) in sl_2^4: dim " << dim M << ", degree " << degree M << ", generators " << numgens M << endl;
    t0 = cpuTime();
    r = euCone M;
    << "polar multiplicities " << toString r#1 << endl;
    << "Euler obstruction at the vertex: " << r#0 << "   (cpu " << cpuTime() - t0 << ")" << endl;
    );
if mode0 == "cone" then (
    R = kk[a_1..a_4, b_1..b_4, c_1..c_4, ph, pe, pl];
    X = apply(4, i -> mat(a_(i+1), b_(i+1), c_(i+1)));
    f = trace(mat(ph,pe,pl) * (br(X#0,X#1) + br(X#2,X#3)));
    I = ideal jacobian matrix{{f}};
    t0 = cpuTime();
    cd = coneData I;
    use R;
    -- the three supports that occur, and their Euler obstructions at the origin:
    --   S9 = {Phi = 0, mu(x) = 0}                          Eu = 4  (hand value; part "eu" computes it)
    --   S6 = {Phi = 0, x = t (x) xi}, cone over P^3 x P^2  Eu = chi(P^3 x P^2) - chi(hyperplane section) = 12 - 9 = 3
    --   S7 = {all of x_1..x_4, Phi proportional}, cone over P^4 x P^2   Eu = 15 - 12 = 3
    M3 = matrix{{a_1,b_1,c_1},{a_2,b_2,c_2},{a_3,b_3,c_3},{a_4,b_4,c_4}};
    S9 = ideal(ph,pe,pl) + ideal flatten entries (br(X#0,X#1) + br(X#2,X#3));
    S6 = ideal(ph,pe,pl) + minors(2, M3);
    S7 = minors(2, M3 || matrix{{ph,pe,pl}});
    eus = new MutableHashTable;
    nu = 0;
    scan(cd, d -> (
        nm := if d#2 == S9 then "S9" else if d#2 == S6 then "S6" else if d#2 == S7 then "S7" else "unknown";
        eu := if nm == "S9" then 4 else if nm == "unknown" then error "unexpected support" else 3;
        << "   cone component: support dim " << d#0 << ", multiplicity " << d#1 << ", support " << nm << " (degree " << degree d#2 << "), Eu at 0 = " << eu << endl;
        nu = nu + (-1)^(d#0) * d#1 * eu));
    << "Behrend function at the origin: " << nu << " ;  (-1)^15 (1 - chi(Milnor fibre)) with chi = 0 is -1" << endl;
    assert(nu == -1);
    << "cpu " << cpuTime() - t0 << endl;
    );
