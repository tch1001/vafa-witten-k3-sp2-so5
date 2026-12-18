"""run one point at several primes, each prime split over worker processes; uses P(q) - q^d of degree <= d-1"""
import sys, time
from multiprocessing import Pool
import run4
from cl import interp_at_1
def job(args):
    name, seed, p, r, n = args
    pt = run4.PTS[name]().setup(seed)
    return p, pt.count(p, chunk=(r, n))
if __name__ == '__main__':
    name, seed = sys.argv[1], int(sys.argv[2]); primes = [int(x) for x in sys.argv[3].split(',')]
    nw = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    pt = run4.PTS[name]().setup(seed); d = len(pt.free)
    print(pt.name, 'seed', seed, 'free', pt.free, 'l =', {f'{c}:{v}': a for (c, v), a in pt.lcoef.items()}, flush=True)
    t = time.time(); res = {}
    with Pool(nw) as pool:
        for p, (v, n) in pool.imap_unordered(job, [(name, seed, p, r, nw*2) for p in primes for r in range(nw*2)]):
            a = res.setdefault(p, [0, 0]); a[0] += v; a[1] += n
    xs = sorted(res); ys = [res[p][0] for p in xs]
    for p in xs: print(f'  p={p}: points {res[p][1]} (= p^{d}: {res[p][1] == p**d}), weighted sum {res[p][0]}, minus p^{d}: {res[p][0]-p**d}', flush=True)
    ex = [y - p**d for p, y in zip(xs, ys)]
    print(f'dim {d}; Eu = 1 + (interpolation of excess, degree <= {d-1}) at 1:')
    print('   first', d, 'primes:', 1 + interp_at_1(xs[:d], ex[:d]), '; last', d, 'primes:', 1 + interp_at_1(xs[-d:], ex[-d:]), f'({time.time()-t:.0f}s)', flush=True)
