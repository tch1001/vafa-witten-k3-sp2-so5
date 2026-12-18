import sys, time, json
from fractions import Fraction as F
from sp2 import sp4_nil
from su2 import f_full
from red0 import f0
k = int(sys.argv[1]); tau = [int(x) for x in sys.argv[2].split(',')]
for p in [int(x) for x in sys.argv[3:]]:
    G, reps = sp4_nil(p); fs = {}
    for nm, M, sz in reps:
        t = time.time()
        fs[nm] = f0(p, k, tau) if nm == '0' else f_full(p, 4, k, tau, M)
        print('  ', p, nm, fs[nm], round(time.time() - t, 1), flush=True)
    R = sum(F(sz) * fs[nm] for nm, _, sz in reps) / G
    print('RESULT', k, tau, p, json.dumps({a: str(b) for a, b in fs.items()}), 'R', R, flush=True)
