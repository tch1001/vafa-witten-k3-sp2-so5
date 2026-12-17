#!/usr/bin/env python3
"""Fit of the shift s to all counts in hand (17 Dec 2026).

Uses bridge.py (exact rational solver for the S-duality bridge of the
16 Dec notes, two independent forms).  Run:  python3 -I shift_fit.py
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from bridge import Model, Fit, fmt_form

BASE = {'e0': 0, 'e1': 0, 'e2': 0, 'e3': 0,
        'o0': 0, 'o1': 0, 'o2': 0, 'o3': Fr(1, 4),
        'X0': Fr(5, 32), 'X1': 0, 'X2': Fr(15, 2)}
X3_RULE, X3_DUAL = 2400, Fr(119, 4)
E4 = 306
ODD = {'396 (4-dim rep, repo weights)': 396,
       '348 (weight 1 on the diagonal)': 348,
       '324 (limits of bundles only)': 324}
SHIFTS = ['4', '17/4', '9/2', '19/4', '5', '21/4', '11/2', '23/4', '6', '25/4', '13/2']
TARGETS = ['X3', 'e4', 'o4', 'X4', 'e5', 'o5', 'X5', 'e6', 'o6']


def s(v):
    return 'free' if v is None else (str(v) if Fr(v).denominator == 1 else '%s (%.2f)' % (v, float(v)))


def table(model, data, targets=TARGETS):
    f = Fit(model, list(data))
    if not f.consistent(data):
        return None
    return f.free, {t: f.value(t, data) for t in targets}


print('=' * 78)
print('1. Parameters, zeros, and the base data alone (charges 0..3, no charge 4)')
print('=' * 78)
models = {}
for sh in SHIFTS:
    m = Model(Fr(sh)); models[sh] = m
    ml = Model(Fr(sh), form='laurent') if Fr(sh).denominator <= 2 else None
    f = Fit(m, list(BASE))
    ok = f.consistent(BASE)
    line = 's=%-5s zeros z=%-5s params=%2d  base data: %s' % (
        sh, Fr(sh) - Fr(9, 2), len(m.params) if hasattr(m, 'params') else f.rank + f.free,
        ('consistent, %d free' % f.free) if ok else 'INCONSISTENT')
    if ml is not None:
        fl = Fit(ml, list(BASE))
        okl = fl.consistent(BASE)
        same = (ok == okl) and (not ok or all(f.value(t, BASE) == fl.value(t, BASE) for t in TARGETS))
        line += '   [Laurent form agrees: %s]' % same
    print(line)
    if ok:
        print('      ' + ', '.join('%s=%s' % (t, s(f.value(t, BASE))) for t in ['X3', 'e4', 'o4', 'e5']))
        d45 = [f.predict('o4-e4'), f.predict('o5-e5')]
        print('      o4-e4=%s  o5-e5=%s' % tuple(s(f.value(t, BASE)) for t in ['o4-e4', 'o5-e5']))

print()
print('=' * 78)
print('2. All counts at once: X3=2400, even(4)=306, odd(4) in three readings')
print('=' * 78)
for sh in SHIFTS[2:]:
    m = models[sh]
    for name, o4 in ODD.items():
        data = dict(BASE); data.update({'X3': X3_RULE, 'e4': E4, 'o4': o4})
        r = table(m, data)
        if r is None:
            f = Fit(m, list(data))
            print('s=%-5s odd=%-32s INCONSISTENT (%d independent relations among the data)' % (sh, name, len(f.constraints())))
        else:
            free, vals = r
            print('s=%-5s odd=%-32s fits, %d free;  ' % (sh, name, free) +
                  ', '.join('%s=%s' % (t, s(vals[t])) for t in ['X4', 'e5', 'o5', 'e6']))

print()
print('=' * 78)
print('3. Relations the data must satisfy at each shift (exact)')
print('=' * 78)
full_labels = list(BASE) + ['X3', 'e4', 'o4']
for sh in SHIFTS[2:9]:
    f = Fit(models[sh], full_labels)
    cons = f.constraints()
    print('s=%-5s %d relation(s), %d free after all 14 data' % (sh, len(cons), f.free))
    for target in ['X3', 'e4', 'o4']:
        rest = [l for l in full_labels if l != target]
        # smallest prefix of data that fixes the target
        for labs in (list(BASE), list(BASE) + ['e4'], list(BASE) + ['X3'], list(BASE) + ['X3', 'e4']):
            if target in labs:
                continue
            w = Fit(models[sh], labs).predict(target)
            if w is not None:
                extra = [l for l in labs if l not in BASE]
                val = sum(Fr(c) * Fr(({**BASE, 'X3': X3_RULE, 'e4': E4})[l]) for l, c in w.items())
                print('      %s = %s   [= %s with base%s]' % (
                    target, fmt_form({k: v for k, v in w.items() if v != 0 and (k not in BASE or BASE[k] != 0)}),
                    s(val), (' + ' + ', '.join(extra)) if extra else ''))
                break

print()
print('=' * 78)
print('4. Leave one input out: does any single change rescue a shift?')
print('   (each line: drop that input, keep the other 13; value it would need)')
print('=' * 78)
for sh in ['9/2', '19/4', '5', '21/4']:
    for name, o4 in ODD.items():
        data = dict(BASE); data.update({'X3': X3_RULE, 'e4': E4, 'o4': o4})
        hits = []
        for drop in data:
            rest = {k: v for k, v in data.items() if k != drop}
            f = Fit(models[sh], list(rest))
            if f.consistent(rest):
                hits.append('%s -> %s' % (drop, s(f.value(drop, rest))))
        print('s=%-5s odd=%-4d: %s' % (sh, o4, '; '.join(hits) if hits else 'no single input rescues it'))
print('   leave two out, s=5 and 21/4 (pairs that make the rest consistent):')
for sh in ['9/2', '5', '21/4']:
    data = dict(BASE); data.update({'X3': X3_RULE, 'e4': E4, 'o4': 324})
    labs = list(data); hits = []
    for i in range(len(labs)):
        for j in range(i + 1, len(labs)):
            rest = {k: v for k, v in data.items() if k not in (labs[i], labs[j])}
            f = Fit(models[sh], list(rest))
            if f.consistent(rest):
                a, b = f.value(labs[i], rest), f.value(labs[j], rest)
                if labs[i] in ('X3', 'e4', 'o4') and labs[j] in ('X3', 'e4', 'o4'):
                    hits.append('{%s,%s} -> %s, %s' % (labs[i], labs[j], s(a), s(b)))
    print('     s=%-5s %s' % (sh, '; '.join(hits) if hits else 'none among the charge 3 and 4 counts'))

print()
print('=' * 78)
print('5. Shift 11/2 in detail')
print('=' * 78)
m = models['11/2']
labs = list(BASE) + ['X3', 'e4']
f = Fit(m, labs)
for t in ['e5', 'e6']:
    w = f.predict(t)
    print('   %s = %s' % (t, fmt_form({k: v for k, v in w.items() if k not in BASE or BASE[k] != 0})))
print('   even(5) does not involve the odd count; with X3=2400, even(4)=306: %s' % s(f.value('e5', {**BASE, 'X3': 2400, 'e4': 306})))
print('   with X3=119/4, even(4)=306: %s' % s(f.value('e5', {**BASE, 'X3': X3_DUAL, 'e4': 306})))
w = f.predict('e5')
for target in (97728, 124224, 128256):
    need_x3 = (target - sum(Fr(c) * Fr({**BASE, 'e4': 306}.get(l, 0)) for l, c in w.items() if l != 'X3')) / w['X3']
    need_e4 = (target - sum(Fr(c) * Fr({**BASE, 'X3': 2400}.get(l, 0)) for l, c in w.items() if l != 'e4')) / w['e4']
    print('   to reach even(5)=%d by one change: X3 -> %s, or even(4) -> %s' % (target, s(need_x3), s(need_e4)))
for name, o4 in ODD.items():
    data = {**BASE, 'X3': 2400, 'e4': 306, 'o4': o4}
    ff = Fit(m, list(data))
    d4 = o4 - 306
    print('   odd=%d: zero of f_o-f_e at t = %d;  X4=%s, o5=%s, X5=%s' % (
        o4, -(4 * d4 - 12), s(ff.value('X4', data)), s(ff.value('o5', data)), s(ff.value('X5', data))))
print('   (t(e_4) = -104 at tau=(1+i)/2, t(e_2) = 152 at tau=i/sqrt2; t real on the boundary of the fundamental domain)')

print()
print('=' * 78)
print('6. What a charge 5 even count N would do')
print('=' * 78)
for sh in ['9/2', '19/4', '5', '21/4', '11/2', '23/4', '6', '25/4', '13/2']:
    m = models[sh]
    out = []
    for desc, data in (('base only', dict(BASE)),
                       ('base + even(4)=306', {**BASE, 'e4': 306}),
                       ('base + X3=2400', {**BASE, 'X3': 2400}),
                       ('all, odd=324', {**BASE, 'X3': 2400, 'e4': 306, 'o4': 324})):
        f = Fit(m, list(data))
        if f.consistent(data):
            out.append('%s: even(5)=%s' % (desc, s(f.value('e5', data))))
            if f.value('e5', data) is not None:
                pass
    print('s=%-5s %s' % (sh, ' | '.join(out) if out else 'no consistent subset'))
for sh in ['6', '25/4', '13/2']:
    for N in (124224, 128256):
        data = {**BASE, 'X3': 2400, 'e4': 306, 'o4': 324, 'e5': N}
        f = Fit(models[sh], list(data))
        print('   s=%-5s with even(5)=%d added: %s, %d free; odd(5)=%s X4=%s' % (
            sh, N, 'fits' if f.consistent(data) else 'INCONSISTENT', f.free,
            s(f.value('o5', data)) if f.consistent(data) else '-', s(f.value('X4', data)) if f.consistent(data) else '-'))

print()
print('=' * 78)
print('7. Two cheap structural variants at shift 9/2 (one overall factor)')
print('=' * 78)
m = models['9/2']
f = Fit(m, list(BASE))
wX3, we4 = f.predict('X3'), f.predict('e4')
# (a) all zero-flux counts rescaled by c: X -> c X
a = sum(Fr(v) * Fr(BASE[k]) for k, v in wX3.items() if k.startswith('X'))
b = sum(Fr(v) * Fr(BASE[k]) for k, v in wX3.items() if not k.startswith('X'))
c_from_X3 = b / (2400 - a)
c_from_e4 = Fr(306) / sum(Fr(v) * Fr(BASE[k]) for k, v in we4.items())
print('   zero-flux counts times c: X3=2400 needs c=%s, even(4)=306 needs c=%s' % (s(c_from_X3), s(c_from_e4)))
# (b) all flux-class counts rescaled by c'
cp_from_X3 = (2400 - a) / b
cp_from_e4 = sum(Fr(v) * Fr(BASE[k]) for k, v in we4.items()) / 306
print("   flux-class counts times c': X3=2400 needs c'=%s, even(4)=306 needs c'=%s" % (s(cp_from_X3), s(cp_from_e4)))
print('   neither variant has one factor that repairs both numbers')

print()
print('=' * 78)
print('8. Odd count in the strict vector rule (weight-48-points.md, 17 Dec)')
print('=' * 78)
STRICT = {'-5838 (charge 4 note, weight -2 at the 48 points)': -5838,
          '-5646 (only the 48 points changed to +2)': -5646,
          '-5304 (all weights of the local model)': -5304}
for name, o4 in STRICT.items():
    for sh in ['9/2', '19/4', '5', '21/4', '11/2', '23/4', '6']:
        data = {**BASE, 'X3': 2400, 'e4': 306, 'o4': o4}
        f = Fit(models[sh], list(data))
        if f.consistent(data):
            print('s=%-5s odd=%-52s fits, %d free; %s' % (sh, name, f.free, ', '.join(
                '%s=%s' % (t, s(f.value(t, data))) for t in ['X4', 'e5', 'o5'])))
        else:
            print('s=%-5s odd=%-52s INCONSISTENT' % (sh, name))
