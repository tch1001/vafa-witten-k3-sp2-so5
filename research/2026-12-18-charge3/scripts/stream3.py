"""Low-memory single-point count: f(Phi) for tau=(k), weights summed as data are generated."""
import sys, time
from fractions import Fraction as F
import driver
from engine import weight
from sp2 import sp4_nil
k = int(sys.argv[1]); p = int(sys.argv[2]); cls = sys.argv[3]
G, reps = sp4_nil(p); M = [r[1] for r in reps if r[0] == cls][0]
c = driver.Ctx(p, 4, M)
st = {'tot': 0, 'cnt': 0}
class Acc:
    def append(self, item):
        nm, phi, m = item
        a, b, d = c.dv(nm, phi)
        st['tot'] += m * int(weight(a, b, d, c.chains, k, 4)); st['cnt'] += 1
t = time.time(); c.data(k, Acc())
print('STREAM', k, [k], p, cls, F(st['tot'], 8), 'data', st['cnt'], round(time.time() - t, 1), flush=True)
