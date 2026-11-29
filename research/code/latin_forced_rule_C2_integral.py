import numpy as np, math
from scipy.stats import poisson
X=np.linspace(-45,7,20001); T=np.exp(X); dx=X[1]-X[0]
def C(lam):
    J=int(lam+15*math.sqrt(lam)+60); j=np.arange(J); p=poisson.pmf(j,lam)
    tot=0
    for m in range(1,J):
        if p[m]<1e-16: continue
        psi=(p[None,:]*np.exp(-np.outer(m*T,1/(1+j)))).sum(1)
        f=-np.expm1(-lam*(1-psi))*np.exp(-T)
        tot+=p[m]*(f.sum()-0.5*(f[0]+f[-1]))*dx
    return tot
S=0
edges=[0.99,1,1.4,2,2.8,4,5.6,8,11,16]
x,w=np.polynomial.legendre.leggauss(6)
for a,b in zip(edges,edges[1:]):
    S+=sum(wi*(b-a)/2*C((a+b)/2+(b-a)/2*xi) for xi,wi in zip(x,w))
print("int C2",S)
