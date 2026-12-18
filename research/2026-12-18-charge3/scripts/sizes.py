import sys, time
from sp2 import sp4_nil
from driver import Ctx
for p in [int(x) for x in sys.argv[1:]]:
    G, reps = sp4_nil(p)
    for nm, M, sz in reps:
        t=time.time(); c = Ctx(p, 4, M)
        out = {n: len(c.data(n)) for n in (1, 2, 3)}
        print(p, nm, 'nl', c.Lb.shape[0], 'nL', c.Gb.shape[0], 'data', out, round(time.time()-t,1), flush=True)
