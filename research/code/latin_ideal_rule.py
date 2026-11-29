import numpy as np, math
rng=np.random.default_rng(1)
def run(d,S=400000,G=160):
    # Gauss-Legendre in s on (0,1) split at 3/d,20/d
    tot=0
    for a,b,g in [(0,3/d,60),(3/d,20/d,60),(20/d,1,60)]:
        x,w=np.polynomial.legendre.leggauss(g); s=(x+1)/2*(b-a)+a; w=w*(b-a)/2
        for si,wi in zip(s,w):
            N1=rng.binomial(d-1,si,S); M0=1+rng.binomial(d-1,si,S)
            # sum of N1 iid 1/(2+Bin(d-2,s)): sample via cumulative trick
            tot_n=N1.sum(); vals=1/(2+rng.binomial(d-2,si,tot_n))
            idx=np.repeat(np.arange(S),N1); Zs=np.bincount(idx,weights=vals,minlength=S)+1/M0
            tot+=wi*(np.mean(np.log(M0))+np.mean(np.log(Zs)))
    return d*(tot-math.log(d)+1)
for d in (30,60,120): print(d, run(d))
