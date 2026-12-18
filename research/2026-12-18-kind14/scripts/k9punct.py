import sys, collections
import drv, punct5
from cl import Point
primes=[int(x) for x in sys.argv[1].split(',')]; w12=(int(sys.argv[2]),int(sys.argv[3]))
zero=[(int(z.split(':')[0]),z.split(':')[1]) for z in sys.argv[4].split(',')]
pt=Point('k9alt',((),(1,1),(),(2,1)),w12,zero=zero); pt.setup(int(sys.argv[5]))
drv.EXE='./cl5f'
for p in primes:
    s,n,u=drv.count(pt,p); cols=[c for c,_ in pt.cols]
    sc=collections.Counter(punct5.signature(punct5.parse(l),cols,p) for l in drv.PTL)
    print(p,'punct',u,dict(sc),flush=True)
