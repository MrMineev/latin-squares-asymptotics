import numpy as np, math
from scipy.stats import poisson
from scipy.integrate import quad
def Phi(lam):
    j=np.arange(int(lam+15*math.sqrt(lam)+60)); p=poisson.pmf(j,lam)
    e=-math.expm1(-lam)/lam
    return 2*np.sum(p*np.log1p(j))+math.log(e*e+(1-e)**2/lam)
X=np.linspace(-45,7,20001); T=np.exp(X); dx=X[1]-X[0]
def C(lam):
    J=int(lam+15*math.sqrt(lam)+60); j=np.arange(J); p=poisson.pmf(j,lam)
    tot=0
    for m in range(1,J):
        if p[m]<1e-16: continue
        psi=(p[None,:]*np.exp(-np.outer(m*T,1/(1+j)))).sum(1)
        f=-np.expm1(-lam*(1-psi))*np.exp(-T)      # dt/t = dx
        tot+=p[m]*(f.sum()-0.5*(f[0]+f[-1]))*dx
    return tot
for l in [1,2,4,16]: print(l,C(l))
G=0
edges=[0.99,1,1.4,2,2.8,4,5.6,8,11,16,23,32,45,64]
x,w=np.polynomial.legendre.leggauss(6)
for a,b in zip(edges,edges[1:]):
    g=sum(wi*(b-a)/2*(Phi((a+b)/2+(b-a)/2*xi)-C((a+b)/2+(b-a)/2*xi)) for xi,wi in zip(x,w)); G+=g
    print(a,b,g)
print("G",G)
