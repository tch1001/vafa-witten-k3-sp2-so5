#!/usr/bin/env python3
"""Real dimension of G-instanton moduli on K3, 4 h k - 4 dim G, per charge, against the recorded counts (Dec 20, 2026).
Below the first charge with non-negative dimension every object is strictly semistable (or reducible), so the count
there is fixed entirely by how such objects are weighted.  Standard library only.  Run: python3 -I gap.py"""
FAILS = []
def check(ok, msg):
    print(('  [ok]   ' if ok else '  [FAIL] ') + msg)
    if not ok: FAILS.append(msg)
G = {'SU(2)': (2, 3), 'SU(4)': (4, 15), 'SP2 = Sp(2)': (3, 10)}   # dual Coxeter number, dimension
COUNTS = {'SU(2)': ['1/4', '0', '30', '3200', '176337'], 'SP2 = Sp(2)': ['5/32', '0', '15/2', '2400', '-']}
for g, (h, d) in G.items():
    dims = [4 * h * k - 4 * d for k in range(5)]
    gap = next(k for k in range(20) if 4 * h * k - 4 * d >= 0)
    print('%-12s dims at charges 0..4: %s; first charge with dim >= 0: %d' % (g, dims, gap))
    if g in COUNTS: print('             recorded zero-flux counts at 0..4:', ', '.join(COUNTS[g]))
check(4 * 2 * 2 - 12 == 4, 'SU(2) charge 2: 4 real dimensions, the Mukai vector (2,0,0) with v^2 = 0 gives a K3: matches')
check(min(k for k in range(20) if 12 * k - 40 >= 0) == 4, 'SP2: charges 0 to 3 lie below the gap, so 5/32, 0, 15/2, 2400 are all strictly semistable weightings')
print('\nfailures: %d' % len(FAILS))
