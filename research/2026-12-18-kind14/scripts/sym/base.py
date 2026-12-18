"""Symbolic set-up for kind 14 = ((),(2,1),(1),(1)) with the form of run k14.s1 / types.split3.
Colour 1 (3 boxes) is an ideal I in the Haiman chart U_(2,1) (basis 1,x,y), given by three linear functionals.
Chart coordinates: x^2 = c1+c2 x+c3 y, xy = d1+d2 x+d3 y, y^2 = e1+e2 x+e3 y mod I.
Form: l1(I) = 1 c2 + 6 c3 + 3 d2 + 8 d3 + 1 e2 + 3 e3, plus 4 dx + 4 dy for colour 2 (= d); colour 3 (= e) is fixed
by the centre of mass, sigma + d + e = 0 with sigma = sum of the colour-1 box positions."""
import sympy as sp
x,y=sp.symbols('x y')
LAM={'c2':1,'c3':6,'d2':3,'d3':8,'e2':1,'e3':3}
LD=(4,4)          # form coefficients on colour 2 (dx, dy)
def chart(funcs):
    basis=[sp.Integer(1),x,y]
    M=sp.Matrix([[f(b) for b in basis] for f in funcs]); out={}
    for name,mono in (('c',x**2),('d',x*y),('e',y**2)):
        rhs=sp.Matrix([f(mono) for f in funcs]); sol=M.LUsolve(rhs)
        out[name+'1'],out[name+'2'],out[name+'3']=[sp.simplify(t) for t in sol]
    return out, sp.factor(M.det())
def l1(o): return sp.together(sum(LAM[k]*o[k] for k in LAM))
ev=lambda P:(lambda f: sp.sympify(f).subs({x:P[0],y:P[1]},simultaneous=True))
der=lambda P,w:(lambda f: (w[0]*sp.diff(f,x)+w[1]*sp.diff(f,y)).subs({x:P[0],y:P[1]},simultaneous=True))
u=lambda P: P[0]+P[1]
