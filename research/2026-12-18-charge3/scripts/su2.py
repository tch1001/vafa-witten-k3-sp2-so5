import sys
from fractions import Fraction as F
from driver import *

def f_full(p, N, k, tau, Phi):
    c = Ctx(p, N, Phi)
    slots = {}
    for n in set(tau):
        slots[n] = c.slot(c.data(n))
    S = [slots[n] for n in tau]
    if any(s[0].shape[0] == 0 for s in S): return 0
    if len(tau) == 1: r = combine1(*S[0], c.chains, k, N)
    elif len(tau) == 2: r = combine2(*S[0], *S[1], c.chains, k, N)
    else: r = combine3(*S[0], *S[1], *S[2], c.chains, k, N)
    return F(int(r), 8)

def nonsq(p):
    for x in range(2, p):
        if pow(x, (p - 1) // 2, p) == p - 1: return x

def su2_classes(p):
    nu = nonsq(p)
    G = p * (p * p - 1)
    nil = [([[0, 0], [0, 0]], 1), ([[0, 1], [0, 0]], (p * p - 1) // 2), ([[0, nu], [0, 0]], (p * p - 1) // 2)]
    ss = [([[1, 0], [0, p - 1]], (p - 1) // 2 * p * (p + 1)), ([[0, 1], [nu, 0]], (p - 1) // 2 * p * (p - 1))]
    return G, nil, ss

TAUS = {1: [[1]], 2: [[1, 1], [2]], 3: [[1, 1, 1], [2, 1], [3]]}
if __name__ == '__main__':
    k = int(sys.argv[1])
    for p in [int(x) for x in sys.argv[2:]]:
        G, nil, ss = su2_classes(p)
        for tau in TAUS[k]:
            fn = [f_full(p, 2, k, tau, Phi) for Phi, _ in nil]
            fs = [f_full(p, 2, k, tau, Phi) for Phi, _ in ss]
            Rn = sum(F(sz) * f for (Phi, sz), f in zip(nil, fn)) / G
            Rs = sum(F(sz) * f for (Phi, sz), f in zip(ss, fs)) / G
            print(k, p, tau, 'nil f:', [str(x) for x in fn], 'ss f:', [str(x) for x in fs], 'Rnil', Rn, 'Rall', Rn + Rs, flush=True)
