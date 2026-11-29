import numpy as np, warnings
warnings.simplefilter('ignore')
rng=np.random.default_rng(11)
# (1) F = E Xi(x) at the fixed point (population dynamics in the ell gauge), lam=2
def psum(pool,lam,n):
    k=rng.poisson(lam,n); idx=np.repeat(np.arange(n),k)
    v=pool[rng.integers(0,len(pool),k.sum())]
    return np.bincount(idx,weights=v,minlength=n),k,idx,v
lam=2.0;n=1000000
ell=np.ones(n)
for r in range(80):
    s,_,_,_=psum(ell,lam,n); s2,_,_,_=psum(ell,lam,n); ell=lam*s2/(lam+s*s2)
s,k,idx,v=psum(ell,lam,n); s2,_,_,_=psum(ell,lam,n)
c=np.log1p(s*s2/lam).mean(); A=np.log1p(ell*ell[rng.permutation(n)]/lam).mean()
lu=np.where(s2>0,lam/np.maximum(s2,1e-300),np.inf)   # partner's ell
tot=lu+s
xp=np.where(np.isinf(lu),1.0,lu/tot)
f=lambda x: -np.where(x>0,x*np.log(np.maximum(x,1e-300)),0)+np.where(x<1,(1-x)*np.log1p(-np.minimum(x,1-1e-16)),0)
Xi=f(xp)
xo=np.where(np.isinf(tot[idx]),0.0,v/tot[idx])
Xi+=np.bincount(idx,weights=f(xo),minlength=n)
print("lam=2: c-lam*A = %.5f   E Xi = %.5f  (se %.5f)"%(c-lam*A,Xi.mean(),Xi.std()/n**.5))
# (2) Lemma mart(c): martingale pairs, kernel 4uu' ln N of type (i),(ii)
w=lambda x:x**-1.5+(1-x)**-1.5
phi=lambda x:-4*(np.sqrt(x)+np.sqrt(1-x))
def T(u,v,a,b,g,h):
    A1=a*u*v;A2=b*(1-u)*v;A3=g*u*(1-v);A4=h*(1-u)*(1-v);N=A1+A2+A3+A4
    return -2*(A1*A4-A2*A3)*(A1*A4-3*A2*A3-2*A4*(A2+A3+A4))/(u*v*(1-u)**2*(1-v)**2*N**4)
for trial in range(6):
    m=400; G=40                      # M1 takes m values, grouped in G groups; M2 = group mean
    M1=rng.beta(rng.choice([0.2,0.5,2]),rng.choice([0.2,0.5,2]),m); grp=rng.integers(0,G,m)
    # small perturbation regime too
    if trial%2: 
        base=rng.beta(0.5,0.5,G)[grp]; M1=np.clip(base+0.02*rng.standard_normal(m)*base*(1-base),1e-9,1-1e-9)
    M2=(np.bincount(grp,weights=M1,minlength=G)/np.maximum(np.bincount(grp,minlength=G),1))[grp]
    a,b,g,h=[(1,0,0,0.5),(1+3*0.7/2,0.7/2,3/2,0.5),(1+3*0.7/2,0.7/2,0.7/2,0)][trial%3]
    def kf(x,y):
        u=1-x[:,None];v=1-y[None,:]
        return 4*u*v*np.log(a*u*v+b*(1-u)*v+g*u*(1-v)+h*(1-u)*(1-v))
    dd=(kf(M1,M1)-kf(M1,M2)-kf(M2,M1)+kf(M2,M2)).mean()
    dV=phi(M1).mean()-phi(M2).mean()
    # sup of |d1122 k|/(w w) on a grid
    gr=np.linspace(1e-4,1-1e-4,400);U,V=np.meshgrid(gr,gr)
    C0=(4*np.abs(T(U,V,a,b,g,h))/(w(U)*w(V))).max()
    print("trial",trial,"E DeltaDelta k = %+.3e   C0*(dV_phi)^2 = %.3e   ratio %.3f"%(dd,C0*dV**2,abs(dd)/(C0*dV**2)))
