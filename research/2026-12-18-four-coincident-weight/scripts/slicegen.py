#!/usr/bin/env python3
"""Weighted gauge slice at a torus-fixed framed SP(2) sheaf, written out as Macaulay2 code.

Coordinates (B1, B2, i, Omega) carry torus weights for (s1, s2, t1, t2) once the GL(K) torus is
compensated so that the base point is fixed: B_a(r,c): s_a + h_r - h_c, i(r,c): h_r - tau_c,
Omega(a,b): s1 + s2 - h_a - h_b.  We look for a cocharacter making every slice coordinate positive
and kill 9 (k^2 in general) coordinates transverse to the GL(K) orbit.  The slice is then a positively
graded affine scheme isomorphic to the germ (contracting C^* action).
"""
import itertools, sys
from fixed_points import colored, data
from monadlib import rank, mul, add, tr, flat, Fr, mat

TAU = [(0,0,1,0),(0,0,-1,0),(0,0,0,1),(0,0,0,-1)]
S1, S2 = (1,0,0,0), (0,1,0,0)
def vadd(*vs):
    return tuple(sum(c*v[j] for c, v in vs) for j in range(4))

def box_weights(cp):
    h = []
    for c, p in enumerate(cp):
        for row, length in enumerate(p):
            for col in range(length):
                h.append(vadd((1,TAU[c]),(-col,S1),(-row,S2)))
    return h

def coords(k, h):
    out = []
    for a, s in (('p', S1), ('q', S2)):
        for r in range(k):
            for c in range(k): out.append((f'{a}_({r},{c})', vadd((1,s),(1,h[r]),(-1,h[c]))))
    for r in range(k):
        for c in range(4): out.append((f'i_({r},{c})', vadd((1,h[r]),(-1,TAU[c]))))
    for a in range(k):
        for b in range(a, k): out.append((f'o_({a},{b})', vadd((1,S1),(1,S2),(-1,h[a]),(-1,h[b]))))
    return out

def orbit_vectors(k, B1, B2, i):
    Om = mat(k, k); vs = []
    sym = [(a, b) for a in range(k) for b in range(a, k)]
    for a in range(k):
        for b in range(k):
            g = mat(k, k, lambda p, q: 1 if (p, q) == (a, b) else 0)
            dB1 = add(mul(g,B1),mul(B1,g),-1); dB2 = add(mul(g,B2),mul(B2,g),-1); di = mul(g,i)
            dO = [[-x for x in row] for row in add(mul(tr(g),Om),mul(Om,g))]
            vs.append(flat(dB1)+flat(dB2)+flat(di)+[dO[x][y] for x, y in sym])
    return vs

MULTI=False
def make_slice(cp, name, box=4, hints=()):
    k, B1, B2, i = data(cp, 4)
    h = box_weights(cp)
    cs = coords(k, h)
    base = {}
    for r in range(k):
        for c in range(k):
            if B1[r][c]: base[f'p_({r},{c})'] = 1
            if B2[r][c]: base[f'q_({r},{c})'] = 1
        for c in range(4):
            if i[r][c]: base[f'i_({r},{c})'] = 1
    for v in base: assert dict(cs)[v] == (0,0,0,0), v
    vs = orbit_vectors(k, B1, B2, i)
    assert rank(vs) == k*k
    for c in list(hints) + list(itertools.product(range(-box, box+1), repeat=4)):
        w = [sum(a*b for a, b in zip(x[1], c)) for x in cs]
        N = [j for j in range(len(cs)) if w[j] <= 0]
        if len(N) > k*k or rank([[v[j] for j in N] for v in vs]) < len(N): continue
        K = list(N)
        for j in sorted(range(len(cs)), key=lambda j: w[j]):
            if len(K) == k*k: break
            if j not in K and rank([[v[jj] for jj in K+[j]] for v in vs]) == len(K)+1: K.append(j)
        keep = [j for j in range(len(cs)) if j not in K]
        lines = [f'-- {name}: colours {cp}, cocharacter {c}']
        lines.append(f'slice{name} = () -> (')
        if MULTI:
            lines.append(f'  T := kk[x_0..x_{len(keep)-1}, Degrees => {{{",".join("{"+",".join(map(str,cs[j][1]))+"}" for j in keep)}}}, Heft => {{{",".join(map(str,c))}}}];')
        else:
            lines.append(f'  T := kk[x_0..x_{len(keep)-1}, Degrees => {{{",".join(str(w[j]) for j in keep)}}}];')
        imgs = []
        for j, (v, _) in enumerate(cs):
            b = base.get(v, 0)
            imgs.append(f'{b}_T' if j in K else (f'T_{keep.index(j)} + {b}' if b else f'T_{keep.index(j)}'))
        lines.append('  f := map(T, S' + str(k) + ', {' + ', '.join(imgs) + '});')
        lines.append(f'  f Ifr{k});')
        return '\n'.join(lines), c
    return None, None

if __name__ == '__main__':
    # only the points that need a slice: the smooth ones (T1 = dim) are weight 1 by fixed_points.py
    pts = {
      'Iso2': ((1,),(),(1,),()),          # two defects, normals span an isotropic plane (colours 0, 2)
      'A':    ((3,),(),(),()),            # smooth control
      'D':    ((2,),(),(1,),()),          # three defects, two colours, isotropic
      'E':    ((1,),(1,),(1,),()),        # three defects, three colours
    }
    out = []
    for name, cp in pts.items():
        code, c = make_slice(cp, name, hints=[(1,6,3,0),(1,4,2,1),(2,2,0,1)])
        print(name, cp, 'cocharacter', c)
        assert code is not None
        out.append(code)
    open('slices_all.m2', 'w').write('\n'.join(out) + '\n')
