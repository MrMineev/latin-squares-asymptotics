import numpy as np
rng=np.random.default_rng(1)
# (a) concavity of Xi on the simplex: midpoint test
def Xi(x):
    x=np.clip(x,1e-300,1)
    return (-x*np.log(x)+np.where(x<1,(1-x)*np.log1p(-np.minimum(x,1-1e-16)),0)).sum(-1)
worst=0
for N in [2,3,4,7,15]:
    a=rng.dirichlet(np.ones(N)*rng.choice([0.05,0.3,1,5]),200000); b=rng.dirichlet(np.ones(N)*0.2,200000)
    d=Xi((a+b)/2)-(Xi(a)+Xi(b))/2
    worst=min(worst,d.min())
print("min of Xi(mid)-avg (should be >= 0):",worst)
# (b) kernel bounds: |d1122 (uv ln N)| / (w(u)w(v)(1+sig')) over random parameters
def T(u,v,a,b,g,h):
    A1=a*u*v;A2=b*(1-u)*v;A3=g*u*(1-v);A4=h*(1-u)*(1-v);N=A1+A2+A3+A4
    return -2*(A1*A4-A2*A3)*(A1*A4-3*A2*A3-2*A4*(A2+A3+A4))/(u*v*(1-u)**2*(1-v)**2*N**4)
n=3000000
def samp():
    e=10**rng.uniform(-10,0,n); s=rng.random(n)<.5
    return np.where(s,e/2,1-e/2)
w=lambda x:x**-1.5+(1-x)**-1.5
for Lam in [1.0,3.0,30.0]:
    U=samp();V=samp(); lam=rng.uniform(1,Lam,n) if Lam>1 else np.ones(n)
    s=10**rng.uniform(-6,6,n)*(rng.random(n)>.2); sp=10**rng.uniform(-6,6,n)*(rng.random(n)>.2)
    r1=np.abs(T(U,V,1,0,0,1/lam))/(w(U)*w(V))
    r2=np.abs(T(U,V,1+s*sp/lam,sp/lam,s/lam,1/lam))/(w(U)*w(V))
    r3=np.abs(T(U,V,1+s*sp/lam,sp/lam,sp/lam,0))/(w(U)*w(V)*(1+sp))
    print("Lam",Lam,"sup ratios (i),(ii),(iii):",np.nanmax(r1),np.nanmax(r2),np.nanmax(r3), " 64*12*Lam^3 =",768*Lam**3)
