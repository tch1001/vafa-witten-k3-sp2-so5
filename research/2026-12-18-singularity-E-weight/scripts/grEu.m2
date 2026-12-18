needsPackage "Schubert2";
G = flagBundle{2,3};  -- Gr(2,5)
T = tangentBundle G;
h = chern(1, OO_G(1));
<< "chi(Gr(2,5)) = " << integral chern T << endl;
<< "Eu of the affine cone = integral c(T)/(1+h) = " << integral (chern T * sum(0..6, j -> (-h)^j)) << endl;
