nm = scriptCommandLine#1;
load "model.m2"; load "slicesnc.m2";
I = (value("slice"|nm))(); R = ring I;
J0 = sub(jacobian I, apply(gens R, v -> v => 0));
stderr << nm << ": vars " << numgens R << ", rank of linear parts " << rank J0 << " -> embedding dim " << numgens R - rank J0 << endl;
load "glib.m2"; (Tm, Im) = linElim I;
stderr << "  after minimalPresentation: vars " << numgens Tm << ", gens " << numgens Im << endl;
"ncgerm_"|nm|".m2" << ("Tg = kk[" | concatenate between(",", apply(gens Tm, toString)) | "];") << endl << ("Ig = ideal " | toString flatten entries gens Im | ";") << endl << close;
