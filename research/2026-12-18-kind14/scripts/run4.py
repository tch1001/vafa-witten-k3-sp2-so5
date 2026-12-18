import sys, time
from cl import *

def direction(X, Y, p):
    for i in range(len(X)):
        for j in range(len(X)):
            if Y[i][j] % p or X[i][j] % p: return (Y[i][j] % p, (-X[i][j]) % p)
    return None

def punctual(cont, mats, p):
    m, lam = mats
    cols = [c for c, n in cont.items() if n]
    if len(cols) == 1: return 1                       # single colour: smooth region
    if len(cols) == 2 and all(cont[c] == 2 for c in cols):
        if frozenset(cols) in NONISO: return 1         # two 2-box colours on a nonisotropic pair: smooth
        (a, b), (c, d) = (direction(*m[cc], p) for cc in cols)
        if (a*d - b*c) % p: return 2                   # distinct directions: kind K3c, Gr(2,5) x smooth
        return None
    if len(cols) == 2 and sorted(cont[c] for c in cols) == [1, 3]:
        c3 = [c for c in cols if cont[c] == 3][0]
        X, Y = m[c3]; inv3 = pow(3, p - 2, p)
        x0 = sum(X[i][i] for i in range(3)) * inv3 % p; y0 = sum(Y[i][i] for i in range(3)) * inv3 % p
        for mu in range(p):
            L = [[(X[i][j] - (x0 if i == j else 0) + mu*(Y[i][j] - (y0 if i == j else 0))) % p for j in range(3)] for i in range(3)]
            if rank(L, p) == 2:                       # curvilinear length 3: analytic change of coordinates of (C^2,0)
                return 1 if frozenset(cols) in NONISO else 2   # makes it the straight column, kind K3a (weight 2) or smooth
        return None                                   # m^2: the base point itself
    return None

def rank(M, p):
    M = [r[:] for r in M]; r = 0
    for c in range(len(M[0])):
        piv = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]; inv = pow(M[r][c], p - 2, p)
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c] * inv % p
                M[i] = [(a - f*b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r

PTS = {
 'S22':  lambda: Point('S22 ((2),(2),(),()) smooth', ((2,),(2,),(),()), (1,2), zero=[(0,'b1')], extra_weights=punctual),
 'K3c':  lambda: Point('K3c ((2),(),(1,1),())', ((2,),(),(1,1),()), (1,1), zero=[(0,'b1'),(2,'b1')], extra_weights=punctual),
 'K3a':  lambda: Point('K3a ((1),(),(3),())', ((1,),(),(3,),()), (1,3), zero=[(2,'b1')], extra_weights=punctual),
 'K6a':  lambda: Point('K6a ((2),(),(2),())', ((2,),(),(2,),()), (1,2), zero=[(0,'b1')], extra_weights=punctual),
 'K6a13':lambda: Point('K6a ((2),(),(2),()) sigma(1,3)', ((2,),(),(2,),()), (1,3), zero=[(0,'b1')], extra_weights=punctual),
 'K6a2': lambda: Point('K6a ((2),(),(2),()) other slice', ((2,),(),(2,),()), (1,2), zero=[(2,'b1')], extra_weights=punctual),
 'K6b':  lambda: Point('K6b ((1),(1),(2),())', ((1,),(1,),(2,),()), (1,1), zero=[(2,'b1')], extra_weights=punctual),
 'K6b12':lambda: Point('K6b ((1),(1),(2),()) sigma(1,2)', ((1,),(1,),(2,),()), (1,2), zero=[(2,'b1')], extra_weights=punctual),
 'K4b':  lambda: Point('K4b ((1),(2),(1),())', ((1,),(2,),(1,),()), (1,1), zero=[(1,'b1')], extra_weights=punctual),
 'K4b12':lambda: Point('K4b ((1),(2),(1),()) sigma(1,2)', ((1,),(2,),(1,),()), (1,2), zero=[(1,'b1')], extra_weights=punctual),
 'K4c':  lambda: Point('K4c ((2),(1),(1),())', ((2,),(1,),(1,),()), (1,1), zero=[(0,'b1')], extra_weights=punctual),
 'K4a':  lambda: Point('K4a ((1),(),(2,1),())', ((1,),(),(2,1),()), (1,1), extra_weights=punctual),
 'S21':  lambda: Point('S21 ((2,1),(1),(),()) smooth', ((2,1),(1,),(),()), (1,1), extra_weights=punctual),
 'S21k3': lambda: Point('S21k3 ((2,1),(),(),()) smooth', ((2,1),(),(),()), (1,1), extra_weights=punctual),
 'K3a0': lambda: Point('K3a ((1),(),(3),()) b1=b2=0', ((1,),(),(3,),()), (1,1), zero=[(2,'b1'),(2,'b2')], extra_weights=punctual),
 'K8':   lambda: Point('K8 ((1),(1),(1),(1))', ((1,),(1,),(1,),(1,)), (1,1), extra_weights=punctual),
}
if __name__ == '__main__':
    name, seed = sys.argv[1], int(sys.argv[2])
    primes = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else [7, 11, 13, 17, 19, 23]
    pt = PTS[name]().setup(seed)
    print(pt.name, 'seed', seed, 'free', pt.free, 'l =', {f'{c}:{v}': a for (c, v), a in pt.lcoef.items()}, flush=True)
    t = time.time(); xs = []; ys = []
    for p in primes:
        v, n = pt.count(p); xs.append(p); ys.append(v)
        print(f'  p={p}: points {n}, weighted sum {v}  ({time.time()-t:.0f}s)', flush=True)
    d = len(pt.free)
    print('dim', d, '; Eu from first d+1 primes:', interp_at_1(xs[:d+1], ys[:d+1]), '; from last d+1:', interp_at_1(xs[-(d+1):], ys[-(d+1):]), flush=True)
