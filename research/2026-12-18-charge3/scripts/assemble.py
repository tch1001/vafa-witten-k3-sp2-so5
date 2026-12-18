import sympy as sp
q = sp.Symbol('q')
P3 = (q**4 - 1) / (q - 1)
G = q**4 * (q**2 - 1) * (q**4 - 1)
f0 = {'111': P3 * q**3 * q * (q - 1)**2 / 2,
      '21': P3 * q**2 * (q - 1) / 2 * (q + 1) * q**2 * (q - 1),
      '3': P3 * q**2 * (q - 1) / 2 * q * (q + 1) * q**2 * (q - 1) + P3 * q**3 * (q - 1) / 2 * q * (q - 1)}
f211 = {'111': (q**2 + q) * q**3 * (q - 1) / 2,
        '21': (q**2 + q) * q**3 * (q**2 - 1) / 2,
        '3': q**4 * (q**2 + q + 1) * (q**2 - 1) / 2}
su2 = {'111': 1, '21': q + 1, '3': q**2 + q + 1}
chi = {'111': 2024, '21': 552, '3': 24}
X = 0
for t in f0:
    R = sp.factor((f0[t] + 2 * (q**4 - 1) / 2 * f211[t]) / G)
    r0 = sp.factor(f0[t] / G); r1 = sp.factor((q**4 - 1) * f211[t] / G)
    lim = sp.limit(R, q, 1)
    print(t, 'R =', R, '| Phi=0 part', r0, '->', sp.limit(r0, q, 1), '| rank-1 part', r1, '->', sp.limit(r1, q, 1), '| R/SU2', sp.factor(R / su2[t]), '| limit', lim)
    for p in (3, 5, 7, 11, 13): print('     p', p, R.subs(q, p))
    X += chi[t] * lim
print('X3 =', X)
