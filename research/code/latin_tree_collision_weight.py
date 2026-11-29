import numpy as np, warnings
warnings.simplefilter('ignore')
import os; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"latin_tree_collision_eig.py")).read().split("g=np.exp")[0])
g=np.exp(np.linspace(np.log(1e-5),np.log(1e5),461))
def L(f,S,lam):
    out=np.empty_like(g)
    for a in range(0,len(g),40):
        gg=g[a:a+40,None]; x=lam/(gg+S[None,:])
        fx=f(x)
        out[a:a+40]=(lam*gg/(gg+S[None,:])**2*fx).mean(1)
    return out
for lam in [1.1,1.2,1.5]:
    pool=np.sqrt(lam)*fp(lam,150)
    S=psum(pool,lam,40000)
    best=None
    for c in [0.05,0.1,0.2,0.5,1,2,5]:
      for d in [0,0.05,0.2,1,5]:
        for e in [0.5,1.0]:
            W=lambda r: 1+c/r**e+d*np.minimum(r,1e9)**0   # placeholder d unused when 0
            W=lambda r,c=c,d=d,e=e: 1+c/r**e+d*r/(1+r)
            Wg=W(g); LW=L(W,S,lam)
            W1=lambda x: np.interp(np.log(np.clip(x,g[0],g[-1])),np.log(g),LW)
            L2W=L(W1,S,lam)
            r1=(LW/Wg).max(); r2=np.sqrt((L2W/Wg)[40:-40].max())
            if best is None or min(r1,r2)<best[0]: best=(min(r1,r2),r1,r2,c,d,e)
    print("lam",lam,"best sup LW/W=%.4f  sqrt sup L2W/W=%.4f  c=%g d=%g e=%g"%best[1:])
