"""Class [2,1,1] (Phi = c e1 w(e1,.)) reduced by its centralizer on one k1 point:
the line of functionals vanishing on e1 splits into the point w(e1,.) = (0,0,0,1) (orbit size 1)
and the rest (orbit size q^2+q, rep (0,1,0,0))."""
import sys, time, json
import numpy as np
from fractions import Fraction as F
from engine import combine2, combine3
from driver import Ctx
from sp2 import sp4_nil
k = int(sys.argv[1]); tau = [int(x) for x in sys.argv[2].split(',')]
for p in [int(x) for x in sys.argv[3:]]:
    G, reps = sp4_nil(p); q = p
    for nm, M, _ in reps:
        if nm not in ('211a', '211b'): continue
        t = time.time(); c = Ctx(p, 4, M)
        D1 = c.data(1)
        assert len(D1) == q*q + q + 1
        R = {'pt': ([0, 0, 0, 1], 1), 'gen': ([0, 1, 0, 0], q*q + q)}
        out = {}
        for key, (a, sz) in R.items():
            assert c.compatible('k1', [a])
            A = c.slot([('k1', [a], 1)])
            if tau == [1, 1, 1]:
                B = c.slot(D1)
                S = F(int(combine3(*A, *B, *B, c.chains, k, 4)), 8)
            elif tau == [2, 1]:
                B = c.slot(c.data(2))
                S = F(int(combine2(*B, *A, c.chains, k, 4)), 8)
            out[key] = (S, sz)
        tot = sum(sz * S for S, sz in out.values())
        print('FIB', k, tau, p, json.dumps({g: [str(S), sz] for g, (S, sz) in out.items()}), 'f211', nm, tot, round(time.time() - t, 1), flush=True)
