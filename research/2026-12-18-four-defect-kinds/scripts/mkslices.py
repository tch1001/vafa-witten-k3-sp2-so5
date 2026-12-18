import slicegen
slicegen.MULTI = True
pts = {'K4a':((1,),(),(2,1),()), 'K6a':((2,),(),(2,),()), 'K6b':((1,),(1,),(2,),()), 'K8':((1,),(1,),(1,),(1,)),
       'K3a':((1,),(),(3,),()), 'K4b':((1,),(2,),(1,),()), 'K3c':((2,),(),(1,1),()), 'S4':((4,),(),(),()), 'S22':((2,),(2,),(),())}
hints={'K4a':[(4,4,2,3)],'K6a':[(1,2,1,1)],'K6b':[(1,2,0,1)],'K8':[(1,1,0,0)],'K3a':[(1,6,1,3)]}
out=[]
for n,cp in pts.items():
    code,c = slicegen.make_slice(cp, n, box=3, hints=hints.get(n,[]))
    print(n, c)
    if code is None:
        # no contracting cocharacter: plain slice with any choice
        k,B1,B2,i = slicegen.data(cp,4)
        code,c = slicegen.make_slice(cp, n, box=0, hints=[(0,0,0,0)])
        print('  fallback', c)
    out.append(code) if code else None
open('mslices.m2','w').write('\n'.join(out)+'\n')
