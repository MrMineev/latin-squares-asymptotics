import numpy as np
rng=np.random.default_rng(3)
def psum(pool,lam,n):
    k=rng.poisson(lam,n); idx=np.repeat(np.arange(n),k)
    v=pool[rng.integers(0,len(pool),k.sum())]
    return np.bincount(idx,weights=v,minlength=n)
def fp(lam,R,n=2000000):
    Y=np.ones(n)
    for r in range(R):
        S=psum(Y,lam,n); S2=psum(Y,lam,n); Y=S2/(1+S*S2)
    return Y
import warnings; warnings.simplefilter('ignore')
for lam in [1.5,2.0,4.0,8.0]:
    Y=fp(lam,60 if lam<8 else 120); pool=np.sqrt(lam)*Y   # rho-gauge, D law
    print("lam",lam,"E_D rho",pool.mean())
    n=2000000; K=14
    with np.errstate(divide='ignore'):
        rho=lam/psum(pool,lam,n)          # boundary ~ U law (inf if no children)
    w=np.ones(n); c=np.ones(n); out=[]
    for k in range(1,K+1):
        S=psum(pool,lam,n)
        with np.errstate(invalid='ignore'):
            p=np.where(np.isinf(rho),1.0,rho/(rho+S))
        new=np.where(np.isinf(rho),0.0,lam/(rho+S))
        dead=(w==0)|np.isinf(rho); w=np.where(dead,0.0,w*np.where(dead,1.0,new)); c=np.where(dead,0.0,c*np.where(dead,1.0,new*p)); rho=new
        out.append((k,w.mean(),c.mean()))
    for k,a,b in out: print("  k=%2d norm=%.4f coll=%.5f"%(k,a,b))
