#!/usr/bin/env python3
"""SO5 flux classes on K3 at charges 4, 5, 6 under Gieseker stability of the underlying sheaf.

Same objects, same weights and same flag formula as the repo's rule (research/2026-12-18-charge6,
F_0 - F_1/2 + 3/8 F_2 over ISOTROPIC equality flags, every Behrend weight 1).  The only change is
which symplectic sheaves are admitted: the underlying rank 4 (twisted) sheaf must be Gieseker
semistable.  Gieseker-ss implies Gomez-Sols-ss (P(E) + P(E^perp) <= P(F) follows from p(E), p(E^perp)
<= p(F)), so the Gieseker objects are a subset of the rule's list and only these families change:

  orthogonal sum X + X' with defects   The slope-0 rank 2 subsheaves are F cap X and F cap X'.
                                       With delta = chi(X) - chi(X') and j = colength of F cap X,
                                       semistable iff 2j >= l + delta and 2j' >= l - delta
                                       (j' the same for X'); torus fixed points have j + j' = l.
                                       Euler number of the semistable locus = number of torus fixed
                                       points with 2j = l + delta = B(config)[(l + delta)/2].
  X (x) W with defects                 Every line l in W is tested, not only the two isotropic ones.
                                       Removed: U = {F : some non-isotropic line has 2 j_l < l}; the
                                       line is unique, U = O(2) x_Stab U_1, and its rule contribution
                                       is Delta = (e(U_1) + e(U_1^r))/2 = sum_{2j<l} B(config)[j].

Self-extensions, L(i,1) bundles and slope-stable rank 4 bundles with defects are unchanged (their only
slope-0 rank 2 subsheaf is the Lagrangian, already tested by the rule).

Charge k classes: rank 2 pieces R2_m have chi(R2_m) = chi(R2_0) - m.
Standard library only.  Reads the charge 6 scripts without changing them.
"""
from fractions import Fraction as Fr
import io, os, sys, contextlib
HERE = os.path.dirname(os.path.abspath(__file__))
C6 = os.path.join(HERE, '..', '..', '2026-12-18-charge6', 'scripts')
sys.path.insert(0, os.path.abspath(C6))
from strata import World, strata, sums, HILB, LEF, config_euler
import defects

NCHECK, FAILS = [0], []
def check(msg, ok):
    NCHECK[0] += 1
    if not ok: FAILS.append(msg)
    print(('ok   ' if ok else 'FAIL ') + msg)

with contextlib.redirect_stdout(io.StringIO()):
    R = defects.compute(verbose=False)
check('defects.py: all of its internal checks pass', not defects.FAILS)
A, B, C, TOT = R['A'], R['B'], R['C'], R['tot']
NO_ORTH = 2 ** 19 - 2 ** 9
CFGS = ([], [1], [1, 1], [2], [1, 1, 1], [2, 1], [3])

# ---------------------------------------------------------------------------------------------
# 1. local counts
# ---------------------------------------------------------------------------------------------
def p2(n):   # pairs of partitions of total size n = torus fixed quotients of R^2 of length n
    part = [1, 1, 2, 3, 5]
    return sum(part[a] * part[n - a] for a in range(n + 1))

print('\n1. local counts')
for cfg in CFGS[1:]:
    # B(config)[j] = torus fixed points of Quot(R^4) with j = colength of F cap (first R^2)
    want = {}
    def rec(i, j, w):
        if i == len(cfg): want[j] = want.get(j, 0) + w; return
        for a in range(cfg[i] + 1): rec(i + 1, j + a, w * p2(a) * p2(cfg[i] - a))
    rec(0, 0, 1)
    check('engine B %-10s = fixed point count by j %s' % (cfg, want), B(cfg) == want)

def delta_X(cfg):
    l = sum(cfg)
    return sum(e for j, e in B(cfg).items() if 2 * j < l) if cfg else 0
def A_G(cfg):
    return A(cfg) - delta_X(cfg)
def orth(cfg, dl):
    """Euler number of the Gieseker-semistable defect locus in X + X', delta = chi(X) - chi(X')."""
    l = sum(cfg)
    if (l + dl) % 2: return 0
    j = (l + dl) // 2
    if not cfg: return 1 if j == 0 else 0
    return B(cfg).get(j, 0)

print('   X (x) W per configuration:  rule A, removed Delta, Gieseker A_G')
for cfg in CFGS:
    print('     %-10s %6s %6s %6s' % (cfg, A(cfg), delta_X(cfg), A_G(cfg)))
print('   orthogonal sum per configuration, delta = 0, 1, 2, 3 (rule: total %s)' % [TOT[n] for n in (1, 2, 3)])
for cfg in CFGS:
    print('     %-10s %s' % (cfg, [orth(cfg, d) for d in range(4)]))

# --- independent check of A and A_G at distinct points, from the definition over F_q.
# One defect at a point = a nonzero u in Hom(X_p (x) W, k) up to scale, a 2x2 matrix.  The image of
# X (x) l is zero iff u has rank 1 with kernel l.  So a configuration of m distinct points is a tuple
# of types: 'R' (rank 2, q^3 - q of them) or a kernel line (q + 1 matrices each).
def direct(m, gieseker):
    def counts(q, split):
        lines = list(range(q + 1))           # split: 0, 1 isotropic (e+, e-); non-split: none rational
        iso = (0, 1) if split else ()
        types = [('R', q ** 3 - q)] + [(L, q + 1) for L in lines]
        N = Fr(0); Fl = Fr(0)
        def rec(i, ker, w):
            nonlocal N, Fl
            if i == m:
                l = m
                jl = lambda L: l - sum(1 for k in ker if k == L)
                tested = lines if gieseker else iso
                if any(2 * jl(L) < l for L in tested): return
                N += w
                Fl += w * sum(1 for L in iso if 2 * jl(L) == l)
                return
            for t, wt in types: rec(i + 1, ker + [t], w * wt)
        rec(0, [], 1)
        return N, Fl
    qs = list(range(2, 2 + 3 * m + 6))
    Np = defects.interp(qs, [counts(q, True)[0] for q in qs], spare=2)
    Fp = defects.interp(qs, [counts(q, True)[1] for q in qs], spare=2)
    Nm = defects.interp(qs, [counts(q, False)[0] for q in qs], spare=2)
    P = defects.padd(Np, defects.pscale(Fp, Fr(-1, 2)))
    assert defects.pev(P, 1) == 0
    return defects.pev(defects.pder(P), 1) / 2 + defects.pev(Nm, 1) / 4

for m in (1, 2, 3):
    cfg = [1] * m
    r, g = direct(m, False), direct(m, True)
    check('direct count over F_q, %d distinct points: rule %s (engine A %s), Gieseker %s (A - Delta = %s)'
          % (m, r, A(cfg), g, A_G(cfg)), r == A(cfg) and g == A_G(cfg))

# ---------------------------------------------------------------------------------------------
# 2. assembly
# ---------------------------------------------------------------------------------------------
def weight(j, l):
    return 1 if 2 * j > l else Fr(1, 2) if 2 * j == l else 0

def stable_symplectic(parity):
    off = 3 if parity == 'odd' else 4
    s = {}
    for k in (4, 5):
        w = World(parity, {})
        n = w.half((2, k - off)); se, ss, _ = sums(w, (2, k - off), skip_top=True)
        s[k] = HILB[n] - se
    w = World(parity, {5 - off: s[5]})
    n = w.half((2, 6 - off)); se, ss, _ = sums(w, (2, 6 - off), skip_top=True)
    s[6] = LEF[n] - ss - NO_ORTH
    return s

def count(parity, k, s, gieseker, verbose=True):
    off = 3 if parity == 'odd' else 4
    w = World(parity, {m: s[m + off] for m in range(1, k - off) if s.get(m + off)})
    rows = [('slope-stable symplectic bundles', '(top stratum)', Fr(s[k]))]
    for T in strata(w, (2, k - off)):
        if T['top']: continue
        lam = T['points']; l = sum(lam)
        assert l <= 3
        cfg = config_euler(24, lam) if lam else 1
        quot = 1
        for a in lam: quot *= TOT[a]
        pieces = T['pieces']
        nobj = sum(len(mu) for _, _, mu in pieces)
        if nobj == 1 and pieces[0][1][0] == 2:
            rows.append(('stable bundle, charge %d, %d defects' % (k - l, l), T['label'], Fr(T['e'] * quot)))
        elif nobj == 2:
            ms = [x[1] for _, x, mu in pieces for _ in mu]
            dl = abs(ms[0] - ms[1])
            if gieseker:
                loc = orth(list(lam), dl)
                rows.append(('orthogonal sum, %d defects, delta %d' % (l, dl), T['label'], Fr(T['e'] * loc)))
            else:
                rows.append(('orthogonal sum, %d defects, delta %d' % (l, dl), T['label'], Fr(T['e'] * quot)))
        else:
            (name, x, mu), = pieces
            assert mu == (2,) and x[0] == 1
            nX = T['e'] // cfg
            ext1 = 2 * w.half(x)
            a = nX * cfg * (A_G(list(lam)) if gieseker else A(list(lam)))
            rows.append(('X (x) W, %d defects' % l, T['label'], a))
            if ext1:
                b = nX * ext1 * cfg * sum(weight(j, l) * e for j, e in B(list(lam)).items())
                rows.append(('self-extensions of X, %d defects' % l, T['label'], b))
            c = Fr(0)
            for part in set(lam):
                rest = list(lam); rest.remove(part)
                marked = cfg * lam.count(part)
                for jp, ep in C[part - 1].items():
                    for jr, er in B(rest).items():
                        c += nX * 2 * marked * ep * er * weight(jp + jr, l)
            if lam: rows.append(('L(i,1) bundles, %d more defects' % (l - 1), T['label'], c))
    total = sum(r[2] for r in rows)
    if verbose:
        for fam, lab, v in rows:
            print('   %-40s %-26s %12s' % (fam, lab, v))
        print('   %-40s %-26s %12s' % ('total', '', total))
    return total, rows

res = {}
for g in (False, True):
    print('\n2%s. %s' % ('b' if g else 'a', 'Gieseker' if g else 'the rule (regression)'))
    for parity in ('odd', 'even'):
        s = stable_symplectic(parity)
        for k in (4, 5, 6):
            print(' %s, charge %d' % (parity, k))
            res[(g, parity, k)] = count(parity, k, s, g)[0]

check('rule regression: 306, 348, 128,256, 129,561, 19,032,160, 19,087,936',
      [res[(False, p, k)] for p in ('even', 'odd') for k in (4, 5, 6)] == [306, 128256, 19032160, 348, 129561, 19087936])

# ---------------------------------------------------------------------------------------------
# 3. odd minus even against duality's kappa/E
# ---------------------------------------------------------------------------------------------
def eta_series(n):    # 1/E = q^{-3/2} prod (1-q^m)^-12 (1-q^{2m})^-12, coefficients from charge 3 on
    s = [Fr(0)] * n; s[0] = Fr(1)
    for m in range(1, n):
        for e, step in ((12, m), (12, 2 * m)):
            if step >= n: continue
            for _ in range(e):
                for i in range(step, n): s[i] += s[i - step]
    return s
kE = [Fr(1, 4) * c for c in eta_series(5)]
print('\n3. odd minus even (charge 3 is 1/4 in every reading: the rigid S0 (x) W)')
print('   charge   rule        Gieseker     duality kappa/E')
for k in (4, 5, 6):
    Dr = res[(False, 'odd', k)] - res[(False, 'even', k)]
    Dg = res[(True, 'odd', k)] - res[(True, 'even', k)]
    print('   %d        %-11s %-12s %s' % (k, Dr, Dg, kE[k - 3]))
    print('            odd %s / even %s under Gieseker' % (res[(True, 'odd', k)], res[(True, 'even', k)]))
check('duality coefficients 1/4, 3, 51/2, 166', kE[:4] == [Fr(1, 4), 3, Fr(51, 2), 166])
check('rule differences 42, 1305, 55776', [res[(False, 'odd', k)] - res[(False, 'even', k)] for k in (4, 5, 6)] == [42, 1305, 55776])

print('\n%d checks, %d failed' % (NCHECK[0], len(FAILS)))
for f in FAILS: print('   FAILED: ' + f)
sys.exit(1 if FAILS else 0)
