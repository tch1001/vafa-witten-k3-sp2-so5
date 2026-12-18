"""Fibre sums of the reduced Phi=0 count, per orbit group, for polynomial fitting in q."""
import sys, time, json
import numpy as np
from fractions import Fraction as F
from engine import combine1, combine2, combine3, module_types
from driver import Ctx
from su2 import nonsq
from red0 import fibre_rows

def groups(p, tau):
    """dict group -> (list of (type, phi)), size polynomial evaluated at p (absolute, includes module mult)"""
    q = p; nu = nonsq(p); P3 = (q**4 - 1) // (q - 1)
    mult = {t[0]: t[4] for t in module_types(4)}
    a = [1, 0, 0, 0]
    pairs = [('b0', [[0, 0, 0, 0]], P3), ('biso', [[0, 1, 0, 0]], P3 * (q*q - 1)),
             ('bnon', [[0, 0, 0, 1], [0, 0, 0, nu]], P3 * q*q * (q - 1) // 2)]
    G = {}
    if tau == [3]:
        G['k3'] = ([('k3', [a, [0, 1, 0, 0], [0, 0, 1, 0]])], P3)
        for nm in ('cyc3', 'm2'):
            for key, bs, sz in pairs:
                G[nm + '-' + key] = ([(nm, [a, b, c]) for b in bs for c in fibre_rows(p, [0])], sz * mult[nm](q))
        for key, c, sz, pc in (('iso', [0, 1, 0, 0], P3 * (q + 1), 1), ('non', [0, 0, 0, 1], P3 * q*q, 3)):
            G['r1-' + key] = ([('r1', [a, b, c]) for b in fibre_rows(p, [0, pc])], sz * mult['r1'](q))
        G['r2-iso'] = ([('r2', [a, [0, 1, 0, 0], c]) for c in fibre_rows(p, [0, 1])], P3 * q * (q*q - 1))
        G['r2-non'] = ([('r2', [a, a2, c]) for a2 in ([0, 0, 0, 1], [0, 0, 0, nu]) for c in fibre_rows(p, [0, 3])], P3 * q**3 * (q - 1) // 2)
    elif tau == [2, 1]:
        G['k2-lag'] = ([('k2', [a, [0, 1, 0, 0]])], (q + 1) * (q*q + 1))
        G['k2-sym'] = ([('k2', [a, [0, 0, 0, 1]])], q*q * (q*q + 1))
        for key, bs, sz in pairs:
            G['cyc2-' + key] = ([('cyc2', [a, b]) for b in bs], sz * (q + 1))
    elif tau == [1, 1, 1]:
        G['eq'] = ([('k1', [a]), ('k1', [a])], P3)
        G['iso'] = ([('k1', [a]), ('k1', [[0, 1, 0, 0]])], P3 * (q*q + q))
        G['non'] = ([('k1', [a]), ('k1', [[0, 0, 0, 1]])], P3 * q**3)
    return G

def fibre_sums(p, k, tau):
    c = Ctx(p, 4, np.zeros((4, 4), dtype=np.int64))
    out = {}
    B = c.slot(c.data(1)) if tau != [3] else None
    for g, (items, sz) in groups(p, tau).items():
        if tau == [3]:
            sl = c.slot([(nm, phi, 1) for nm, phi in items])
            S = F(int(combine1(*sl, c.chains, k, 4)), 8)
        elif tau == [2, 1]:
            sl = c.slot([(nm, phi, 1) for nm, phi in items])
            S = F(int(combine2(*sl, *B, c.chains, k, 4)), 8)
        else:
            A = c.slot([items[0][:2] + (1,)]); Bb = c.slot([items[1][:2] + (1,)])
            S = F(int(combine3(*A, *Bb, *B, c.chains, k, 4)), 8)
        out[g] = (S, sz)
    return out

if __name__ == '__main__':
    k = int(sys.argv[1]); tau = [int(x) for x in sys.argv[2].split(',')]
    for p in [int(x) for x in sys.argv[3:]]:
        t = time.time(); fs = fibre_sums(p, k, tau)
        tot = sum(F(sz) * S for S, sz in fs.values())
        print('FIB', k, tau, p, json.dumps({g: [str(S), sz] for g, (S, sz) in fs.items()}), 'f0', tot, round(time.time() - t, 1), flush=True)
