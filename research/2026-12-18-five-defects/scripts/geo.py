import sympy as sp
bx,by,s,u=sp.symbols('bx by s u')
L={'c2':1,'c3':6,'d2':3,'d3':8,'e2':1,'e3':3}
def coords(funcs):
    # funcs: list of 3 linear functionals given as functions on polynomials
    x,y=sp.symbols('x y'); basis=[sp.Integer(1),x,y]
    M=sp.Matrix([[f(b) for b in basis] for f in funcs])
    out={}
    for name,mono in (('c',x**2),('d',x*y),('e',y**2)):
        rhs=sp.Matrix([f(mono) for f in funcs]); sol=M.LUsolve(rhs)
        out[name+'1'],out[name+'2'],out[name+'3']=[sp.simplify(t) for t in sol]
    return out,sp.factor(M.det())
x,y=sp.symbols('x y')
ax,ay=-sp.Rational(3,2)*bx,-sp.Rational(3,2)*by
ev=lambda X,Y:(lambda f: sp.sympify(f).subs({x:X,y:Y}))
der=lambda X,Y,S:(lambda f: (sp.diff(f,x)+S*sp.diff(f,y)).subs({x:X,y:Y}))
o,det=coords([ev(ax,ay),ev(bx,by),der(bx,by,s)])
print('det',det)
l=sum(L[k]*o[k] for k in L)+4*bx+4*by
l=sp.factor(sp.together(l)); print('l =',l)
