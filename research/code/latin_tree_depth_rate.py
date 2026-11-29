import numpy as np, sys
rng=np.random.default_rng(1)
def psum(pool,lam,n):
    k=rng.poisson(lam,n); idx=np.repeat(np.arange(n),k)
    v=pool[rng.integers(0,len(pool),k.sum())]
    return np.bincount(idx,weights=v,minlength=n)
def run(lam,R=30,n=4000000):
    Y=np.ones(n)  # D messages at boundary
    out=[]
    for r in range(R):
        S=psum(Y,lam,n); S2=psum(Y,lam,n)
        c=np.log1p(S*S2); out.append((c.mean(), c.std()/n**.5))
        Y=S2/(1+S*S2)
    return out
for lam in [1.5,2.0,4.0,16.0]:
    o=run(lam); print(lam)
    for r,(c,e) in enumerate(o): print("  %2d %.6f %.6f"%(r,c,e))
