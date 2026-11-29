import numpy as np, warnings
warnings.simplefilter('ignore')
rng=np.random.default_rng(7)
def psum(pool,lam,n):
    k=rng.poisson(lam,n); idx=np.repeat(np.arange(n),k)
    v=pool[rng.integers(0,len(pool),k.sum())]
    return np.bincount(idx,weights=v,minlength=n)
def fp(lam,R,n=1000000):
    Y=np.ones(n)
    for r in range(R):
        S=psum(Y,lam,n); S2=psum(Y,lam,n); Y=S2/(1+S*S2)
    return Y
g=np.exp(np.linspace(np.log(1e-4),np.log(1e4),241))
for lam in [1.1,1.2,1.5,2.0]:
    pool=np.sqrt(lam)*fp(lam,150)
    S=psum(pool,lam,20000); s0=(S==0).mean()
    f=np.ones_like(g); rates=[]
    for it in range(60):
        x=lam/(g[:,None]+S[None,:])            # next rho
        fx=np.interp(np.log(np.clip(x,g[0],g[-1])),np.log(g),f)
        h=(lam*g[:,None]/(g[:,None]+S[None,:])**2*fx).mean(1)
        # normalise by value at r=1
        rates.append(h[120]/f[120]); f=h/h[120]
    i=[40,80,100,120,140,160,200]
    print("lam",lam,"s0 %.3f"%s0,"rate per step (last 4):",np.round(rates[-4:],4),"2-step %.4f"%np.sqrt(rates[-1]*rates[-2]))
    print("   eigfn at r=",np.round(g[i],3),":",np.round(f[i],3))
