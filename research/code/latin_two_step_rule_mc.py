import numpy as np, math
rng=np.random.default_rng(7)
def sumgroups(vals,counts):
    idx=np.repeat(np.arange(len(counts)),counts); return np.bincount(idx,weights=vals,minlength=len(counts))
def C3(lam,S=1000000,batch=20000):
    # batched so that memory stays small (about batch*lam^2 descendants at a time)
    v=np.concatenate([_C3(lam,min(batch,S-i)) for i in range(0,S,batch)])
    return v.mean(), v.std()/math.sqrt(S)
def _C3(lam,S):
    # marked P-symbol: sum over Po choosers of 1/(1+Po)
    k=rng.poisson(lam,S); a=sumgroups(1/(1+rng.poisson(lam,k.sum())),k)      # 1/l_P
    nc=rng.poisson(lam,S); T=nc.sum()                                         # C-symbols
    pc=rng.poisson(lam,T)                                                     # children of P-column
    kc=rng.poisson(lam,T); sc=sumgroups(1/(1+rng.poisson(lam,kc.sum())),kc)
    with np.errstate(divide='ignore'):
        lC=np.where(pc==0,0.0,1/(1/np.maximum(pc,1)+sc))
    b=sumgroups(lC,nc)
    return np.log1p(a*b)
def C2(lam,S=1000000):
    m=rng.poisson(lam,S); k=rng.poisson(lam,S); z=sumgroups(1/(1+rng.poisson(lam,k.sum())),k)
    v=np.log1p(m*z); return v.mean(), v.std()/math.sqrt(S)
for l in [0.5,1,1.5]: print(l,C2(l),C3(l))
x,w=np.polynomial.legendre.leggauss(6); D=0;var=0;I3=0
edges=[0.99,1.4,2,2.8,4,5.6,8,11,16]
for a,b in zip(edges,edges[1:]):
    for xi,wi in zip(x,w):
        l=(a+b)/2+(b-a)/2*xi; c2,e2=C2(l,600000); c3,e3=C3(l,600000)
        D+=wi*(b-a)/2*(c2-c3); var+=(wi*(b-a)/2)**2*(e2*e2+e3*e3)
print("int_{0.99}^{16} (C2-C3) =",D,"+-",math.sqrt(var))
