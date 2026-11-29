# brute-force check of Lemma B3 and of validity of the combined rule on random d-regular bipartite graphs
import itertools, math, random
import numpy as np
from scipy.stats import binom
def Cd(d,s):
    tot=0
    # exact: E ln(1+B*sum_{i<=B'} 1/(1+R_i)) by enumeration over B, B', and distribution of sum via convolution dict
    pr=[binom.pmf(r,d-2,s) for r in range(d-1)]
    dist={0.0:1.0}; dists=[dist]
    for k in range(1,d):
        nd={}
        for v,p in dists[-1].items():
            for r,q in enumerate(pr):
                key=round(v+1/(1+r),12); nd[key]=nd.get(key,0)+p*q
        dists.append(nd)
    for B in range(d):
        for K in range(d):
            pk=binom.pmf(B,d-1,s)*binom.pmf(K,d-1,s)
            tot+=pk*sum(p*math.log1p(B*v) for v,p in dists[K].items())
    return tot
def randgraph(n,d):
    # union of d disjoint perfect matchings: random Latin-like rows via shifts of a random perm composition
    while True:
        perms=[]; ok=True
        for _ in range(d):
            for _ in range(2000):
                p=list(range(n)); random.shuffle(p)
                if all(p[c]!=q[c] for q in perms for c in range(n)): perms.append(p); break
            else: ok=False; break
        if ok: return perms
random.seed(3); worst=-9
for (n,d) in [(7,3),(8,3),(8,4),(9,4),(10,3)]:
  for trial in range(3):
    perms=randgraph(n,d); sigma=perms[0]; pi={sigma[c]:c for c in range(n)}
    Nc=[set(p[c] for p in perms) for c in range(n)]; Ns=[set(c for c in range(n) if w in Nc[c]) for w in range(n)]
    for u in range(n):
        w0=sigma[u]; W=[w for w in Nc[u] if w!=w0]; A0=Ns[w0]-{u}; P=set(pi[w] for w in W)
        Aw={w:Ns[w]-{u,pi[w]} for w in W}
        c0=len(A0&P); tu=sum(len(Aw[w]&(P|A0)) for w in W)
        others=[c for c in range(n) if c!=u]
        for s in [0.05,0.2,0.4,0.7,0.9]:
            Ef=0
            for bits in itertools.product([0,1],repeat=n-1):
                xi=dict(zip(others,bits)); pr=np.prod([s if b else 1-s for b in bits])
                m=sum(xi[x] for x in A0); Z=sum(xi[pi[w]]/(1+sum(xi[x] for x in Aw[w])) for w in W)
                Ef+=pr*math.log1p(m*Z)
            rhs=Cd(d,s)+math.log(2)*s*s*tu+s*(1+d*s)*c0
            worst=max(worst,Ef-rhs)
print("max LHS-RHS",worst)
