import slicegen
slicegen.MULTI=True
from slicegen import make_slice
pts = {'K3a': ((1,),(),(3,),()), 'K3b': ((1,),(),(1,1,1),()), 'K4a': ((1,),(),(2,1),()), 'K6a': ((2,),(),(2,),()), 'K6b': ((1,),(1,),(2,),()), 'K8':  ((1,),(1,),(1,),(1,)),
       'E3': ((1,),(1,),(1,),()), 'Iso2': ((1,),(),(1,),()), 'D3': ((2,),(),(1,),())}
hints={'K3a':(1,6,1,3),'K3b':(6,1,1,3),'K4a':(4,4,2,3),'K6a':(1,2,1,1),'K6b':(1,2,0,1),'K8':(1,1,0,0)}
out=[]
for name, cp in pts.items():
    code, c = make_slice(cp, name+'md', box=6, hints=[hints.get(name,(1,6,3,0)),(1,6,3,0),(1,4,2,1),(2,2,0,1)])
    print(name, c); out.append(code)
open('slices4md.m2','w').write('\n'.join(out)+'\n')
