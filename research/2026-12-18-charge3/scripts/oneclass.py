import sys, time
from sp2 import sp4_nil
from su2 import f_full
k = int(sys.argv[1]); tau = [int(x) for x in sys.argv[2].split(',')]; p = int(sys.argv[3]); cls = sys.argv[4:]
G, reps = sp4_nil(p)
for nm, M, sz in reps:
    if nm in cls:
        t = time.time(); print('CLASS', k, tau, p, nm, f_full(p, 4, k, tau, M), round(time.time() - t, 1), flush=True)
