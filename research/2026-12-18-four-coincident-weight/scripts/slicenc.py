# non-contracting linear slices: kill the base coordinates, then any coordinates completing a transversal to the GL(K) orbit
from slicegen import *
pts = {'K3c': ((2,),(),(1,1),()), 'K4b': ((1,),(2,),(1,),()), 'K4c': ((2,),(1,),(1,),())}
out=[]
for name, cp in pts.items():
    k,B1,B2,i=data(cp,4); h=box_weights(cp); cs=coords(k,h); vs=orbit_vectors(k,B1,B2,i)
    base={}
    for r in range(k):
        for c in range(k):
            if B1[r][c]: base[f'p_({r},{c})']=1
            if B2[r][c]: base[f'q_({r},{c})']=1
        for c in range(4):
            if i[r][c]: base[f'i_({r},{c})']=1
    names=[x[0] for x in cs]
    K=[names.index(v) for v in base]
    assert rank([[v[j] for j in K] for v in vs])==len(K)
    # then prefer coordinates whose character is an orbit character, small |character|
    order=sorted(range(len(cs)), key=lambda j: sum(abs(t) for t in cs[j][1]))
    for j in order:
        if len(K)==k*k: break
        if j not in K and rank([[v[jj] for jj in K+[j]] for v in vs])==len(K)+1: K.append(j)
    assert len(K)==k*k
    keep=[j for j in range(len(cs)) if j not in K]
    imgs=[]
    for j,(v,_) in enumerate(cs):
        b=base.get(v,0)
        imgs.append(f'{b}_T' if j in K else (f'T_{keep.index(j)} + {b}' if b else f'T_{keep.index(j)}'))
    out.append(f'-- {name}: colours {cp}, no contracting cocharacter; characters of kept coords: {[cs[j][1] for j in keep]}\n'
               f'slice{name} = () -> (\n  T := kk[x_0..x_{len(keep)-1}];\n  f := map(T, S4, {{{", ".join(imgs)}}});\n  f Ifr4);')
    print(name, 'kept', len(keep))
open('slicesnc.m2','w').write('\n'.join(out)+'\n')
