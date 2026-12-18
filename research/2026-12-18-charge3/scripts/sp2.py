import sys, time
import numpy as np
from fractions import Fraction as F
from su2 import f_full, nonsq
from engine import Jmat

def sp4_nil(p):
    """nilpotent class reps of sp4(F_p) (column action, J as in engine), sizes, |Sp4|"""
    J = np.array(Jmat(4)); nu = nonsq(p)
    e = np.eye(4, dtype=np.int64)
    def Phv(v, c):  # x -> c*omega(v,x) v, omega(v,x)=v^T J x
        v = np.array(v); return (c * np.outer(v, v @ J)) % p
    G = p**4 * (p*p - 1) * (p**4 - 1)
    nL = (p + 1) * (p*p + 1)
    A = np.zeros((4, 4), dtype=np.int64); A[2, 3] = -1; A[1, 2] = 1; A[0, 1] = 1  # e4->-e3, e3->e2, e2->e1
    A4 = lambda c: (lambda M: (M.__setitem__((1, 2), c), M % p)[1])(A.copy())
    reps = [('0', np.zeros((4, 4), dtype=np.int64), 1),
            ('211a', Phv(e[0], 1), (p**4 - 1) // 2), ('211b', Phv(e[0], nu), (p**4 - 1) // 2),
            ('22s', (Phv(e[0], 1) + Phv(e[1], -1)) % p, nL * p * (p*p - 1) // 2),
            ('22a', (Phv(e[0], 1) + Phv(e[1], -nu)) % p, nL * p * (p - 1)**2 // 2),
            ('4a', A4(1), G // (2 * p * p)), ('4b', A4(nu), G // (2 * p * p))]
    for nm, M, _ in reps:
        assert ((M.T @ J + J @ M) % p == 0).all(), nm
        assert (np.linalg.matrix_power(M, 4) % p == 0).all(), nm
    assert sum(r[2] for r in reps) == p**8
    return G, reps

if __name__ == '__main__':
    k = int(sys.argv[1]); tau = [int(x) for x in sys.argv[2].split(',')]
    for p in [int(x) for x in sys.argv[3:]]:
        G, reps = sp4_nil(p)
        t = time.time()
        fs = {nm: f_full(p, 4, k, tau, M) for nm, M, _ in reps}
        R = sum(F(sz) * fs[nm] for nm, _, sz in reps) / G
        print(k, tau, p, {a: str(b) for a, b in fs.items()}, 'R', R, round(time.time() - t, 1), flush=True)
