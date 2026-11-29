import sympy as sp
u,v,a,b,g,h=sp.symbols('u v a b g h',positive=True)
A1=a*u*v; A2=b*(1-u)*v; A3=g*u*(1-v); A4=h*(1-u)*(1-v); N=A1+A2+A3+A4
T=sp.diff(u*v*sp.log(N),u,2,v,2)
F=-2*(A1*A4-A2*A3)*(A1*A4-3*A2*A3-2*A4*(A2+A3+A4))/(u*v*(1-u)**2*(1-v)**2*N**4)
print("identity:",sp.simplify(T-F)==0)
