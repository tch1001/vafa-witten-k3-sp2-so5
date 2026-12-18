import sympy as sp
c1,c2,c3,d1,d2,d3,e1,e2,e3=sp.symbols('c1 c2 c3 d1 d2 d3 e1 e2 e3')
Mx=sp.Matrix([[0,c1,d1],[1,c2,d2],[0,c3,d3]]); My=sp.Matrix([[0,d1,e1],[0,d2,e2],[1,d3,e3]])
C=Mx*My-My*Mx
eqs=[e for e in C if e!=0]
for e in eqs: print(sp.expand(e))
sol=sp.solve(eqs,[c1,d1,e1],dict=True); print(sol)
