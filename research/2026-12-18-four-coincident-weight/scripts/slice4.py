from slicegen import make_slice
pts = {
 'K3a': ((1,),(),(3,),()), 'K3b': ((1,),(),(1,1,1),()),
 'K4a': ((1,),(),(2,1),()), 'K6a': ((2,),(),(2,),()), 'K6b': ((1,),(1,),(2,),()), 'K8':  ((1,),(1,),(1,),(1,)),
}
out=[]
for name, cp in pts.items():
    code, c = make_slice(cp, name, box=6, hints=[(1,6,1,3),(6,1,1,3),(4,4,2,3),(1,2,1,1),(1,2,0,1),(1,1,0,0)])
    print(name, cp, c, flush=True); assert code; out.append(code)
open('slices4.m2','w').write('\n'.join(out)+'\n')
