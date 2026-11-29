import numpy as np
rng=np.random.default_rng(2)
def psum(pool,lam,n):
    k=rng.poisson(lam,n); idx=np.repeat(np.arange(n),k)
    v=pool[rng.integers(0,len(pool),k.sum())]
    return np.bincount(idx,weights=v,minlength=n)
def fp(lam,R,n=3000000):
    Y=np.ones(n)
    for r in range(R):
        S=psum(Y,lam,n); S2=psum(Y,lam,n); Y=S2/(1+S*S2)
    return Y
def F(lam,Y,n=6000000):
    S=psum(Y,lam,n); S2=psum(Y,lam,n)
    a=Y[rng.integers(0,len(Y),n)]; b=Y[rng.integers(0,len(Y),n)]
    v=np.log1p(S*S2)-lam*np.log1p(a*b)
    return v.mean(), v.std()/n**.5
pools={m:fp(m,40 if m<6 else 80) for m in [2.0,3.0,4.0,5.0,6.0,8.0]}
for lam in [3.0,4.0,6.0]:
    for m in pools: print(lam,m,"%.5f +- %.5f"%F(lam,pools[m]))
