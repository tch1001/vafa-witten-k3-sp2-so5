from fixed_points import colored, data
from monadlib import sp_complex, mat
from collections import defaultdict
res = defaultdict(list)
for cp in colored(4, 4):
    k, B1, B2, i = data(cp, 4)
    T = sp_complex(k, 2, B1, B2, i, mat(k, k))
    if T[1] > 24: res[T].append(cp)
for T, l in sorted(res.items()):
    print(T, len(l))
    for cp in l: print('   ', cp)
