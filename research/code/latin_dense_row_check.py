import numpy as np
from scipy.stats import binom
from scipy.integrate import quad
def E(k,s,f):
    j=np.arange(k+1, dtype=float); return float(np.sum(binom.pmf(j,k,s)*f(j)))
def Psi(s,n,d):
    e1=E(d-1,s,lambda j:1/(1+j)); e2=E(d-2,s,lambda j:1/(2+j)); e3=E(d-3,s,lambda j:1/(3+j))
    k=E(d-3,s,lambda j:1/((2+j)**2*(3+j)**2)); k0=E(d-2,s,lambda j:1/((1+j)**2*(2+j)**2))
    Phi=1+e1*(1-e1+s*(n-2*d+1)*e1)+(1-e1)*(1-2*e2+s*(n-2*d+2)*e2)
    a0=s*(e1*(e1-e2)+s*(1-s)*(n-d)*k0); a=s*s*(e2*(e2-e3)+s*(1-s)*(n-d)*k)
    return Phi+(d-1)*a0+(d**3+d*d)/n*a
for n,d in [(400,400),(400,200),(400,40),(2000,1000),(2000,100),(2000,2000)]:
    I=quad(lambda s:np.log(Psi(s,n,d)),0,1,limit=400,points=[1/d,5/d,20/d] if d>20 else None)[0]
    print(n,d, d*(I-np.log(n/d)+(1/d-1/n)*np.log(d)))
