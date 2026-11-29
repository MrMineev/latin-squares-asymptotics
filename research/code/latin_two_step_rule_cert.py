"""Rigorous upper bounds (floating point with a priori rounding-error analysis) for the tree
costs of the two-step rule (radius 3) and of rule F, and a lower bound for int Phi_inf.

Principle.  Every probability vector computed here is a pointwise LOWER bound of a true
probability mass function (pmf): it is obtained from non-negative numbers by additions and
multiplications only, and then multiplied by a factor 1-SAFE which exceeds the accumulated
relative rounding error (at most (#operations per entry) * 2^-53), minus 1e-290 for subnormals.
Truncations (Poisson tails, lattice ranges, small groups) only remove mass.  If p_low <= p and
eps = 1 - |p_low|, then for F >= 0, by Hoelder,
    E F <= sum p_low F + eps^(3/4) (E F^4)^(1/4),
and E F^4 is bounded analytically (ln(1+x)^4 <= 5x).  So nothing has to be known about the
removed mass.  Assumes IEEE-754 doubles and exp/log/log1p accurate to a few ulp.

Two-step rule:  C3(lam) = E ln(1+a b),
  a = sum_{i<=P} 1/(1+R_i),  b = sum_{j<=P'} y_j,  y_j = (1/T_j + a'_j)^(-1) (0 if T_j=0),
  a'_j = sum_{i<=P_j} 1/(1+R_ji);  all variables independent Poisson(lam).
ln(1+ab) increases in P,P',T_j,R_ji and decreases in R_i,P_j, hence for lam in [lo,hi]
  C3(lam) <= Cbar3(lo,hi) := E ln(1+ab) with P,P',T_j,R_ji ~ Po(hi), R_i,P_j ~ Po(lo).
Then: 1/(1+R_i) rounded up to the lattice Z/L; a'_j rounded down (its jumps rounded down);
y_j replaced by its conditional mean on geometric groups (Jensen, ln(1+ab) concave in b), the
means rounded up to Z/LB; Jensen on geometric bins for a and b at the end.
Rule F:  C2(lam) = E ln(1+m a), m ~ Po(lam);  C2(lam) <= Cbar2(lo,hi) with m,P' ~ Po(hi), R ~ Po(lo).
"""
import numpy as np, math
L=27720            # lcm(1..12)
LB=4096
def poislow(rate, tiny=1e-32):
    assert 0<=rate<200
    p=[math.exp(-rate)]; n=0
    while True:
        n+=1; q=p[-1]*rate/n
        if (n>rate and q<tiny) or q==0.0: break
        p.append(q)
    assert n<2000
    return np.array(p)*(1-1e-12)
def low(v,safe): return np.maximum(v*(1-safe)-1e-290,0.0)
def compound(N, steps, rates, R, acc):
    """lower bound for the pmf on {0..N-1} (lattice units) of sum_g steps[g]*Po(rates[g]),
    times exp(-R*(1-acc)) (R = total rate, acc = lower bound of the accounted jump mass)."""
    v=np.zeros(N); v[0]=1.0; ops=0
    for m,r in zip(steps,rates):
        if m==0 or r<=0: continue
        w=poislow(r); new=w[0]*v
        for n in range(1,len(w)):
            s=n*m
            if s>=N: break
            new[s:]+=w[n]*v[:N-s]
        ops+=2*len(w); v=new
    assert ops*1.2e-16<5e-11
    miss=max(0.0,1-acc)+1e-15
    return low(v,1e-10)*(1-R*miss*(1+1e-12)-1e-15)
def jumps(count_rate, jump_mean, up):
    q=poislow(jump_mean); k=np.arange(len(q))
    steps=[(-(-L//(1+int(i)))) if up else (L//(1+int(i))) for i in k]
    acc=math.fsum(q)*(1-1e-15)
    x=np.array(steps)/L
    mean=count_rate*float(q@x); sd=math.sqrt(count_rate*float(q@(x*x)))
    return steps,[count_rate*float(t) for t in q],acc,mean,sd
def lattice_sum(count_rate, jump_mean, up, width):
    steps,rates,acc,mean,sd=jumps(count_rate,jump_mean,up)
    N=int((mean+width*sd+2.0)*L)+1
    return compound(N,steps,rates,count_rate,acc)
def jbins(p, unit, ratio=1.01):
    """Jensen bins: upper bounds of the masses and of the conditional means (atom at 0 dropped)."""
    idx=np.arange(1,len(p)); w=p[1:]
    b=np.floor(np.log(idx)/math.log(ratio)).astype(np.int64)
    m=np.bincount(b,weights=w); s=np.bincount(b,weights=w*idx); k=m>0
    return m[k]*(1+1e-9), s[k]/m[k]*unit*(1+1e-9)
def hold(eps,M4): return 2.0*eps**0.75*M4**0.25
def Cbar2(lo,hi,width=8.0):
    pa=lattice_sum(hi,lo,True,width); ma,xa=jbins(pa,1.0/L)
    qm=poislow(hi); m=np.arange(len(qm))
    main=float(qm@np.log1p(np.outer(m,xa))@ma)*(1+1e-9)
    eps=1-float(qm.sum())*float(pa.sum())*(1-1e-10)
    return main+hold(eps,5.0*hi*hi), eps
def Cbar3(lo,hi,width=8.0,gratio=1.05):
    pa=lattice_sum(hi,lo,True,width)                 # a rounded up
    pc=lattice_sum(lo,hi,False,width)                # inner sum rounded down
    ai=np.arange(len(pc))/L
    qT=poislow(hi); G0=4000; ng=8000
    Mg=np.zeros(ng); Sg=np.zeros(ng); lg=math.log(gratio)
    assert len(pc)*1.2e-16<5e-11
    for T in range(1,len(qT)):
        y=1.0/(1.0/T+ai)
        g=np.floor(np.log(y)/lg).astype(np.int64)+G0
        w=qT[T]*pc
        Mg+=np.bincount(g,weights=w,minlength=ng); Sg+=np.bincount(g,weights=w*y,minlength=ng)
    k=Mg>1e-18
    Mlow=low(Mg[k],1e-10); mu=Sg[k]/Mg[k]
    steps=[int(math.floor(x*(1+1e-9)*LB))+1 for x in mu]
    assert all(s/LB<=1.01*x for s,x in zip(steps,mu))
    acc=(math.fsum(Mlow)+float(qT[0]))*(1-1e-15)
    xs=np.array(steps)/LB; mean=hi*float(Mlow@xs); sd=math.sqrt(hi*float(Mlow@(xs*xs)))
    N=int((mean+width*sd+2.0*max(1.0,xs.max()))*LB)+1
    pb=compound(N,steps,[hi*float(t) for t in Mlow],hi,acc)
    ma,xa=jbins(pa,1.0/L); mb,xb=jbins(pb,1.0/LB)
    main=float(ma@np.log1p(np.outer(xa,xb))@mb)*(1+1e-9)
    eps=1-float(pa.sum())*float(pb.sum())*(1-1e-10)
    return main+hold(eps,5.05*hi**3), eps
def Phi_low(a,b):
    """lower bound of Phi_inf = 2 E ln(1+P) + ln(eps^2+(1-eps)^2/lam) on [a,b], a>=0.5"""
    q=poislow(a); beta=float(q@np.log1p(np.arange(len(q))))*(1-1e-12)
    ea=-math.expm1(-a)/a; eb=-math.expm1(-b)/b
    E=(eb*eb+(1-ea)**2/b)*(1-1e-12)
    return 2*beta+math.log(E)-1e-12
if __name__=="__main__":
    import time
    for lam in [1.0,1.5,4.0,16.0]:
        t=time.time(); r=Cbar3(lam,lam); print(lam,r,Cbar3(lam,lam+0.001)[0],time.time()-t)
    for lam in [1.0,16.0,40.0,64.0]:
        t=time.time(); print(lam,Cbar2(lam,lam),Cbar2(lam,lam+0.005)[0],time.time()-t)
