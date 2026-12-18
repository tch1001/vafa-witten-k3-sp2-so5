"""Five-defect kinds: canonical representative point specs (attracting cell slices) and how to count them."""
from cl import Point
from run4 import punctual
X=lambda c:(c,'x0'); Y=lambda c:(c,'y0')
K5 = {
 'k1': (16,2, lambda: Point('k1 ((),(1),(),(1,1,1,1))', ((),(1,),(),(1,1,1,1)), (1,1), zero=[(3,'b1'),(3,'b2'),(3,'b3')]), None),
 'k2': (16,3, lambda: Point('k2 ((),(1),(),(3,1)) [transpose of (2,1,1)]', ((),(1,),(),(3,1)), (2,1), zero=[(3,'b2'),(3,'g2')]), None),
 'k3': (8,2,  lambda: Point('k3 ((),(1),(),(2,2))', ((),(1,),(),(2,2)), (1,1)), None),
 # name: (count, model value, Point factory, inner-loop spec (vx,vy,vl,inner) or None for brute force)
 'k4': (16,3, lambda: Point('k4 ((),(1),(1),(3))', ((),(1,),(1,),(3,)), (1,1), zero=[(3,'b1'),(3,'b2')]), (X(2),Y(2),X(1),Y(1))),
 'k5': (8,4,  lambda: Point('k5 ((),(1),(1),(2,1))', ((),(1,),(1,),(2,1)), (1,1)), (X(2),Y(2),X(1),Y(1))),
 'k6': (8,3,  lambda: Point('k6 ((),(1),(2),(2))', ((),(1,),(2,),(2,)), (1,2), zero=[(2,'b1')]), None),
 'k7': (8,3,  lambda: Point('k7 ((),(1),(1,1),(2))', ((),(1,),(1,1),(2,)), (1,1), zero=[(2,'b1'),(3,'b1')]), None),
 'k8': (16,2, lambda: Point('k8 ((),(2),(),(3))', ((),(2,),(),(3,)), (1,2), zero=[(3,'b1'),(3,'b2')]), None),
 'k9': (16,3, lambda: Point('k9 ((),(1,1),(),(2,1))', ((),(1,1),(),(2,1)), (1,1), zero=[(1,'b1')]), None),
 'k10':(16,2, lambda: Point('k10 ((),(1,1),(),(3))', ((),(1,1),(),(3,)), (1,1), zero=[(1,'b1'),(3,'b1'),(3,'b2')]), None),
 'k11':(16,4, lambda: Point('k11 ((),(2),(1),(2))', ((),(2,),(1,),(2,)), (1,2), zero=[(1,'b1')]), None),
 'k12':(16,4, lambda: Point('k12 ((),(1,1),(1),(2))', ((),(1,1),(1,),(2,)), (1,1), zero=[(1,'b1'),(3,'b1')]), None),
 'k13':(8,4,  lambda: Point('k13 ((),(3),(1),(1))', ((),(3,),(1,),(1,)), (1,1), zero=[(1,'b1'),(1,'b2')]), (X(3),Y(3),X(2),Y(2))),
 'k14':(4,None, lambda: Point('k14 ((),(2,1),(1),(1))', ((),(2,1),(1,),(1,)), (1,1)), (X(3),Y(3),X(2),Y(2))),
 'k15':(8,8,  lambda: Point('k15 ((1),(1),(1),(2))', ((1,),(1,),(1,),(2,)), (1,1), zero=[(3,'b1')]), (X(2),Y(2),X(1),Y(1))),
}
