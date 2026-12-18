import json,sys
from fractions import Fraction
d={int(k):v for k,v in json.load(open(sys.argv[1])).items()}
S={'S1':['q201 r10 r11 2 0','r01 r01 r10 r11 2 0','r02 r10 r11 2 0'],
   'D1':['q201 r21 2 0','r01 r01 r21 2 0','r02 r21 2 0'],
   'S2':['r01 r10 r12 2 0'],'D2':['r01 r22 2 0'],'S3g':['r10 r13 2 0'],'S3d':['r10 r13 3 0'],
   'Eab':['r11 r12 4 0'],'Eij':['q211 r01 4 0','r01 r11 r11 4 0'],'Pg':['r23 0 1']}
W={'S1':1,'D1':1,'S2':1,'D2':1,'S3g':1,'S3d':2,'Eab':3,'Eij':3,'Pg':0}
ps=sorted(d)
def lagr(xs,ys,x0):
    t=Fraction(0)
    for i,(xi,yi) in enumerate(zip(xs,ys)):
        u=Fraction(yi)
        for j,xj in enumerate(xs):
            if j!=i: u*=Fraction(x0-xj,xi-xj)
        t+=u
    return t
known=set(k for ks in S.values() for k in ks)
for p in ps:
    extra=set(d[p])-known
    if extra: print('unclassified at',p,extra)
for s,ks in S.items():
    c=[sum(d[p].get(k,0) for k in ks) for p in ps]
    print(s,c,'chi fits',[str(lagr(ps[:j],c[:j],1)) for j in range(1,len(ps)+1)])
