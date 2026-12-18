import sys, time
from cl import *
pts = [
 Point('Iso2 (2 defects, Gr; known non-generic)', ((1,),(),(1,),()), (1,1)),
 Point('Noniso2 (smooth)', ((1,),(1,),(),()), (1,1)),
 Point('E', ((1,),(1,),(1,),()), (1,1)),
 Point('D (Gr x smooth)', ((2,),(),(1,),()), (1,1), zero=[(0,'b1')]),
 Point('D (1,1) shape', ((1,1),(),(1,),()), (1,1), zero=[(0,'b1')]),
 Point('2+1 noniso (smooth)', ((2,),(1,),(),()), (1,1), zero=[(0,'b1')]),
 Point('single (3) (smooth)', ((3,),(),(),()), (1,3), zero=[(0,'b1')], extra_weights=lambda c, m, p: 1),
]
for pt in pts:
    t = time.time()
    for seed in (1, 2):
        val, chk, d = run(pt, [7, 11, 13, 17, 19, 23][:max(3, 0) + 3], seed=seed, verbose=False)
        print(pt.name, 'seed', seed, 'dim', d, 'Eu =', val, 'check(all primes) =', chk, f'{time.time()-t:.1f}s', flush=True)
