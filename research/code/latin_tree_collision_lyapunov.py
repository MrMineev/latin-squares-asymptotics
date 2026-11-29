import numpy as np, warnings
warnings.simplefilter('ignore')
rng=np.random.default_rng(5)
def psum(pool,lam,n):
    k=rng.poisson(lam,n); idx=np.repeat(np.arange(n),k)
    v=pool[rng.integers(0,len(pool),k.sum())]
    return np.bincount(idx,weights=v,minlength=n)
def fp(lam,R,n=1000000):
    Y=np.ones(n)
    for r in range(R):
        S=psum(Y,lam,n); S2=psum(Y,lam,n); Y=S2/(1+S*S2)
    return Y
for lam in [1.2,1.5,2.0,3.0,4.0,6.0,8.0,16.0]:
    pool=np.sqrt(lam)*fp(lam,80 if lam<8 else 140)
    S=psum(pool,lam,2000000); s0=(S==0).mean(); pos=S[S>0]
    a=lam*s0; b=lam/4*(1/pos).mean()*(1-s0)
    # best theta for W=1+c/r: b+a/theta<=theta
    th=(b+np.sqrt(b*b+4*a))/2
    print("lam %5.1f P(rho=0)=%.3f s0=%.4f a=%.4f b=%.4f theta=%.4f  max 1/S=%.1f"%(lam,(pool==0).mean(),s0,a,b,th,(1/pos).max()))
