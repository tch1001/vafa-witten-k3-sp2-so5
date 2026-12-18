from drv2 import *
from run4 import PTS
from cl import Point
import sys
SPEC={'K8':((3,'x0'),(3,'y0'),(2,'x0'),(2,'y0')), 'K4b':((2,'x0'),(2,'y0'),(0,'x0'),(0,'y0')), 'K6b':((1,'x0'),(1,'y0'),(0,'x0'),(0,'y0')),
      'K4c':((2,'x0'),(2,'y0'),(1,'x0'),(1,'y0'))}
primes=[int(x) for x in sys.argv[3].split(',')]
for name in sys.argv[1].split(','):
    for seed in [int(s) for s in sys.argv[2].split(',')]:
        pt=setup2(PTS[name](),seed,*SPEC[name])
        d,cs,fits,us,pf=run(pt,primes)
        print(name,'seed',seed,'free',d,'corr',cs,'Eu fits',[str(f) for f in fits],'punct',us,[str(x) for x in pf],flush=True)
