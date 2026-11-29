# Sanity checks for hamiltonian-cycles/lemmas/latin_squares.md (not part of the proof). Needs scipy.
# Checks: analytic bounds on tau_d, A_d, A^0_d; Proposition 2 on small bipartite graphs;
# the final bound against the exact numbers of Latin squares for n <= 11; Lemma 5 for n = 4, 5.
import math, itertools, random
from math import comb, log
from scipy import integrate
def binom_pmf(k,s): return [comb(k,j)*s**j*(1-s)**(k-j) for j in range(k+1)]
def consts(d):
    def parts(s):
        e1=(1-(1-s)**d)/(d*s)
        E=e1*e1+(1-e1)**2/((d-1)*s); b=1/E
        beta=sum(p*log(1+j) for j,p in enumerate(binom_pmf(d-1,s)))
        kap=sum(p/((2+j)**2*(3+j)**2) for j,p in enumerate(binom_pmf(d-3,s)))
        kap0=sum(p/((1+j)**2*(2+j)**2) for j,p in enumerate(binom_pmf(d-2,s)))
        return 2*beta+log(E), b*(1-s)*s*s*kap, b*(1-s)*s*kap0
    q=lambda i: integrate.quad(lambda s: parts(s)[i],1e-12,1,limit=200,points=[1/d] if d>1 else None)[0]
    return q(0),q(1),q(2)
C={}
for d in list(range(3,40))+[60,100,200,400]:
    t,A,A0=consts(d); C[d]=(t,A,A0)
    assert t<=log(d)-1+3.46/d+1e-9,(d,t)
    assert A0<=11/d**2
    Ab=1/(54*d**3)+(1+log(d))/((d-2)*(d-1)*(d+1)); assert A<=Ab+1e-12
print("const bounds ok; K0_num max",max((C[d][0]-log(d)+1)*d for d in C),"K1_num max",max(C[d][2]*d*d for d in C))
# Prop check on bipartite graphs: ln per(G) <= n tau + A E Q + A0 E Q0
def matchings(adj,n):
    res=[]
    def rec(c,used,cur):
        if c==n: res.append(tuple(cur)); return
        for w in adj[c]:
            if not used>>w&1: cur.append(w); rec(c+1,used|1<<w,cur); cur.pop()
    rec(0,0,[]); return res
def check(adj,n,d,name):
    ms=matchings(adj,n); nb=[set() for _ in range(n)]
    for c in range(n):
        for w in adj[c]: nb[w].add(c)
    Q=Q0=0
    for sg in ms:
        pi={w:c for c,w in enumerate(sg)}
        for u in range(n):
            W=[w for w in adj[u] if w!=sg[u]]
            for w1 in W:
                y=pi[w1]
                if y in nb[sg[u]]: Q0+=1
                for w in W:
                    if w!=w1 and y in nb[w]: Q+=1
    Q/=len(ms); Q0/=len(ms)
    t,A,A0=C[d]; bound=n*t+A*Q+A0*Q0
    print(f"{name}: n={n} d={d} ln per={log(len(ms)):.4f} bound={bound:.4f} bregman={n*math.lgamma(d+1)/d:.4f} EQ={Q:.1f} EQ0={Q0:.1f}")
    assert log(len(ms))<=bound+1e-9
def circ(n,S): return [[(c+s)%n for s in S] for c in range(n)]
check(circ(6,[0,1,2]),6,3,"circ6")
check([[w for w in range(3*(c//3),3*(c//3)+3)] for c in range(9)],9,3,"3K33")
check([[w for w in range(4*(c//4),4*(c//4)+4)] for c in range(8)],8,4,"2K44")
check(circ(8,[0,1,2,3]),8,4,"circ8-4")
check(circ(9,[0,1,3,4,6]),9,5,"circ9-5")
check(circ(7,list(range(7))),7,7,"K77")
check(circ(8,list(range(6))),8,6,"circ8-6")
random.seed(1)
for t in range(3):
    n,d=9,4
    # random regular bipartite as union of d disjoint perms via rejection
    while True:
        ps=[random.sample(range(n),n) for _ in range(d)]
        if all(len({p[c] for p in ps})==d for c in range(n)): break
    check([[p[c] for p in ps] for c in range(n)],n,d,f"rand{t}")
# end-to-end bound vs true L_n
Ln={1:1,2:2,3:12,4:576,5:161280,6:812851200,7:61479419904000,8:108776032459082956800,9:5524751496156892842531225600,10:9982437658213039871725064756920320000,11:776966836171770144107444346734230682311065600000}
for n in range(3,12):
    tot=(n/2)*log(2) if n>=2 else 0
    for d in range(3,n+1):
        t,A,A0=C[d]; tot+=n*t+A*(d**3+d*d)+A0*(d*d+n*d)
    breg=sum(n*math.lgamma(d+1)/d for d in range(1,n+1))
    print(n, f"lnL={log(Ln[n]):.3f} new bound={tot:.3f} bregman={breg:.3f}"); assert tot>=log(Ln[n])

# ---- exchangeability check (Lemma 5): exhaustive n=4, sampled n=5 ----
import itertools
def squares(n):
    perms=list(itertools.permutations(range(n))); out=[]
    def rec(rows):
        if len(rows)==n: out.append(tuple(rows)); return
        for p in perms:
            if all(all(p[c]!=r[c] for c in range(n)) for r in rows): rows.append(p); rec(rows); rows.pop()
    rec([]); return out
def QQ0(rows_left,sg,n):
    # G = union of rows_left (includes sg)
    adj=[set(r[c] for r in rows_left) for c in range(n)]
    nb=[set() for _ in range(n)]
    for c in range(n):
        for w in adj[c]: nb[w].add(c)
    pi={w:c for c,w in enumerate(sg)}; Q=Q0=0
    for u in range(n):
        W=[w for w in adj[u] if w!=sg[u]]
        for w1 in W:
            y=pi[w1]
            if y in nb[sg[u]]: Q0+=1
            for w in W:
                if w!=w1 and y in nb[w]: Q+=1
    return Q,Q0
random.seed(0)
for n,samp in ((4,None),(5,6000)):
    S=squares(n); print(n,len(S))
    if samp: S=random.sample(S,samp)
    for i in range(n):
        d=n-i; tq=tq0=0
        for L in S:
            q,q0=QQ0(L[i:],L[i],n); tq+=q; tq0+=q0
        print(f" n={n} d={d} EQ={tq/len(S):.3f} <= {d**3+d*d}   EQ0={tq0/len(S):.3f} <= {d*d+n*d}")
        assert tq/len(S)<=d**3+d*d+1e-9 and tq0/len(S)<=d*d+n*d+1e-9
# Row bound for general graphs (Lemma "row bound for general graphs" of writeup/latin_squares.tex):
# ln pm(G) <= (N/2) tau_d + (1/2) A_d E Q_M + (1/2) A0_d N (d-1), M a uniform perfect matching.
def pms(adj,N):
    res=[]
    def rec(free,cur):
        if not free: res.append(dict(cur)); return
        v=min(free)
        for w in adj[v]:
            if w in free and w!=v:
                cur[v]=w; cur[w]=v; rec(free-{v,w},cur); del cur[v]; del cur[w]
    rec(frozenset(range(N)),{}); return res
def check_general(adj,N,d,name):
    ms=pms(adj,N); Q=0
    for M in ms:
        for u in range(N):
            for w1 in adj[u]:
                y=M[w1]
                if y==u: continue
                Q+=sum(1 for w in adj[u] if w!=w1 and y in adj[w])
    Q/=len(ms); t,A,A0=C[d]; bound=N/2*t+A*Q/2+A0*N*(d-1)/2
    print(f"{name}: N={N} d={d} ln pm={log(len(ms)):.4f} bound={bound:.4f} kahn-lovasz={N*math.lgamma(d+1)/(2*d):.4f}")
    assert log(len(ms))<=bound+1e-9
Kn=lambda N:[set(range(N))-{v} for v in range(N)]
check_general(Kn(6),6,5,"K6"); check_general(Kn(8),8,7,"K8"); check_general(Kn(10),10,9,"K10")
check_general([set(range(4,8)) if v<4 else set(range(4)) for v in range(8)],8,4,"K44")
check_general([set(range(5,10)) if v<5 else set(range(5)) for v in range(10)],10,5,"K55")
check_general([{(v+1)%5+5*(v//5) if v<5 else 5+(v-5+2)%5, (v-1)%5 if v<5 else 5+(v-5-2)%5, (v+5)%10} for v in range(10)],10,3,"Petersen")
check_general([{(v+s)%12 for s in (1,-1,2,-2,6)} for v in range(12)],12,5,"circ12")
for d in (100,200,400):
    print(f"d={d}: d(tau_d-ln d+1)={(C[d][0]-log(d)+1)*d:.4f} (K0*=2.0274)  d^2 A0_d={C[d][2]*d*d:.4f} (K1*=1.3207)")
