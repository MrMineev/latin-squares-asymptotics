# The number of Latin squares: an upper bound with error $e^{O(n\ln n)}$

Let $L_n$ be the number of Latin squares of order $n$ ($n\times n$ arrays with symbols $1,\dots,n$, each
symbol once in every row and column). $\ln$ is the natural logarithm, entropies are in nats, $B_k$ always
denotes a $\mathrm{Bin}(k,s)$ random variable and $\lambda=ds$.

## 0. Result and status

> **Update (sharper constants, a lower bound, and 1-factorizations).** The statements below with
> $c\le16$ are superseded. Full proofs of the following are in
> [`writeup/latin_squares.pdf`](../../writeup/latin_squares.pdf); the rest of this file is the original
> proof with the weaker hand-derived constants and is kept because the paper reuses its Sections 1–3.
>
> 1. **Upper bound.** $\ln L_n\le n^2(\ln n-2)+(\tfrac32+K_0^*)\,n\ln n+O(n)$ with
>    $K_0^*=\ln 2\pi+J<2.029$, so the coefficient is below $3.53$. Two changes: (a) $\tau_d$ and $A^0_d$ are
>    compared with their Poisson limits (Binomial is below Poisson in convex order), which gives the exact
>    limiting constants $K_0^*$ and $K_1^*<1.322$ as explicit integrals; (b) the worst-case term $nd$ in
>    $\mathbb E Q^0$ is $4d\,\mathbb E I/n^2$, where $I$ is the number of intercalates, and
>    $\mathbb E I=(1+o(1))n^2/4$ by Kwan–Sah–Sawhney (arXiv:2106.11932), so the $Q^0$ term contributes only
>    $O(n)$. Without that theorem the coefficient is $\tfrac32+K_0^*+K_1^*<4.86$.
> 1a. **Improved upper bound.** The coefficient is below $2.76$: Theorem "improved upper bound" and Section 8 of
>    [`../writeup/latin_squares.pdf`](../../writeup/latin_squares.pdf) (truncated row bound with alternating cycles, and a dense-row
>    bound with the predictor $N/|U|$).
> 1b. **Forced-move rule.** The coefficient is below $2.32$ (Theorem "forced-move rule", Section 9 of the paper);
>    this step uses one integral evaluated in floating point, not certified.
> 2. **Lower bound.** Gurvits's inequality (Laurent–Schrijver, Amer. Math. Monthly 2010, (6)) gives at least
>    $d^n\frac{d!}{d^d}\big(\frac{d-1}{d}\big)^{(d-1)(n-d)}$ perfect matchings in a $d$-regular bipartite
>    graph, hence $\ln L_n\ge n^2(\ln n-2)+\tfrac32 n\ln n+O(n)$. The classical bound has coefficient $1$.
>    So the coefficient of $n\ln n$ lies in $[\tfrac32,\,3.53]$.
> 3. **1-factorizations of $K_N$.** $\ln F_N\le\frac{N^2}{2}(\ln N-2)+\big(\frac{K_0^*+K_1^*}{2}-\frac34\big)N\ln N+O(N)$,
>    coefficient below $0.93$; the Kahn–Lovász bound has $\frac18N\ln^2N$ instead. The proof applies the row
>    bound to the bipartite double cover, with the permutation obtained from two conditionally independent
>    copies of the next matching. The known lower bound for $F_N$ has error $o(N^2)$, so this sharpens the
>    upper side only.
>
> The numerical bounds on $J$ and $K_1^*$ come from `../../research/code/latin_constants.py` (monotone upper
> Riemann sums in floating point) and are confirmed in interval arithmetic by `../../research/code/latin_constants_iv.py`
> ($K_0^*<2.02874$, $K_1^*<1.32175$, $I(0.99)>0.27192$). None of this has been externally reviewed.

**Known** (van der Waerden bound, proved by Egorychev and Falikman, for the lower bound; Brégman's theorem
for the upper bound):

$$\frac{(n!)^{2n}}{n^{n^2}}\ \le\ L_n\ \le\ \prod_{k=1}^n (k!)^{n/k},$$

that is,

$$n^2(\ln n-2)+n\ln n+O(n)\ \le\ \ln L_n\ \le\ n^2(\ln n-2)+\tfrac14 n\ln^2 n+O(n\ln n).$$

So $L_n$ is known up to a factor $e^{O(n\ln^2 n)}$. This is still described as the state of the art:
Kopfová, Kwan, Montgomery and Petrova (arXiv:2611.24564, November 2026) write that these two theorems
"led to the current state-of-the-art bounds on the number of $n\times n$ Latin squares", namely
$|\mathcal L_n|=(n/e^2)^{n^2}\exp(O(n\log^2 n))$, and call the estimation of this number "a notoriously
difficult problem".

**Theorem 1.** For all $n\ge1$,

$$\ln L_n\ \le\ n^2(\ln n-2)+c\,n\ln n+O(n),\qquad c=K_0+K_1+\tfrac32\le 16 .$$

Consequently $L_n=(n/e^2)^{n^2}e^{O(n\ln n)}$: the gap between the upper and lower bounds drops from
$e^{\Theta(n\ln^2n)}$ to $e^{O(n\ln n)}$, and
$n\ln n+O(n)\le\ln L_n-n^2(\ln n-2)\le 16\,n\ln n+O(n)$.

$K_0\le3.46$ and $K_1\le11$ are bounds on explicit one-dimensional integrals (§4). Numerical quadrature
(a sanity check, not part of the proof) gives $K_0\approx2.01$, $K_1\approx1.30$, i.e. $c\approx4.8$.

| Statement | Status |
|---|---|
| Proposition 2 (row bound for perfect matchings of a regular bipartite graph) | proved here |
| Lemma 5 (4-cycles in the leftover of a random Latin square, by exchangeability of rows) | proved here |
| Theorem 1 | proved here; uses no result from the literature beyond Gibbs' inequality and Stirling's formula |
| The coefficient of $n\ln n$ | **not determined**: between $1$ and $16$ |
| Whether Theorem 1 is new | **not certain.** The 2026 paper quoted above still states the $e^{O(n\log^2n)}$ gap, and I found no paper with a better bound, but the search was short |

**Caveats.** (i) The proof has not been checked by a second reader or refereed.
(ii) The improvement is asymptotic only. With the numerical constants the new bound beats Brégman's product
only when $\frac14\ln n\gtrsim 3.4$, i.e. for $n$ of order $10^6$; with the proved constants, much later. For
$n\le 11$ the new bound is valid but weaker than Brégman's (checked against the exact values of $L_n$).
(iii) `../../research/code/latin_check.py` checks the analytic bounds of §4 for $d\le400$, Proposition 2 on ten small
bipartite graphs, Lemma 5 for $n=4,5$, and Theorem 1's explicit form against $L_3,\dots,L_{11}$. These are
consistency checks, not proofs.

**Idea.** Brégman's bound $(d!)^{n/d}$ for a $d$-regular bipartite graph exceeds $(d/e)^n$ by
$(2\pi d)^{n/2d}$, and the product over $d$ of this excess is $e^{\frac14n\ln^2n}$. The excess is attained
only by disjoint unions of $K_{d,d}$, which are full of 4-cycles. In Radhakrishnan's entropy proof of
Brégman's theorem the next image is guessed uniformly among the available symbols. Guess instead symbol $w$
with probability proportional to $1/M_w$, where $M_w$ is the number of unrevealed columns that could still
take $w$. This gives "Brégman minus a defect", and the defect cancels the excess up to a term counting
4-cycles through a matching edge (Proposition 2). In a uniformly random Latin square the rows are
exchangeable, so the expected number of such 4-cycles in the leftover graph is at most what a random regular
bipartite graph would have, for every Latin square (Lemma 5).

## 1. Entropy set-up

A Latin square is a tuple $X=(\sigma_1,\dots,\sigma_n)$ of bijections $\sigma_i:C\to S$ from the set $C$ of
columns to the set $S$ of symbols ($|C|=|S|=n$) with $\sigma_i(c)\ne\sigma_j(c)$ for $i\ne j$. Let $X$ be
uniform. Then

$$\ln L_n=H(X)=\sum_{i=1}^nH(\sigma_i\mid\sigma_1,\dots,\sigma_{i-1}).\tag{1.1}$$

Let $G_i$ be the bipartite graph on $C\cup S$ in which $c\sim w$ iff $w\notin\{\sigma_1(c),\dots,\sigma_{i-1}(c)\}$.
It is determined by the past, it is $d$-regular with $d=n-i+1$ (a symbol $w$ has been used once in each
earlier row, in distinct columns), and $\sigma_i$ is a perfect matching of $G_i$. Moreover
$G_i=\sigma_i\cup\dots\cup\sigma_n$ as edge sets.

## 2. The row bound

Fix a $d$-regular bipartite graph $G$ on $C\cup S$, $|C|=|S|=n$, $d\ge3$, and a perfect matching
$\sigma:C\to S$ of $G$; put $\pi=\sigma^{-1}$. $N(\cdot)$ denotes neighbourhoods in $G$. Define

- $Q(G,\sigma)$ = number of triples $(u,w',w)$, $u\in C$, $w',w\in N(u)\setminus\{\sigma(u)\}$, $w\ne w'$, with $\pi(w')\sim w$;
- $Q^0(G,\sigma)$ = number of pairs $(u,w')$, $u\in C$, $w'\in N(u)\setminus\{\sigma(u)\}$, with $\pi(w')\sim\sigma(u)$.

Both count 4-cycles $u\,w'\,y\,w$ of $G$ with $y=\pi(w')$, in which one (for $Q$) or two (for $Q^0$, where
$w=\sigma(u)$) edges belong to $\sigma$. For $s\in(0,1)$ put

$$e_1=\mathbb E\frac1{1+B_{d-1}}=\frac{1-(1-s)^d}{ds},\qquad e_2=\mathbb E\frac1{2+B_{d-2}},\qquad
\mathcal E(s)=e_1^2+e_2(1-e_1),\qquad b(s)=\frac1{\mathcal E(s)},$$

$$\beta(s)=\mathbb E\ln(1+B_{d-1}),\qquad\kappa(s)=\mathbb E\frac1{(2+B_{d-3})^2(3+B_{d-3})^2},\qquad
\kappa_0(s)=\mathbb E\frac1{(1+B_{d-2})^2(2+B_{d-2})^2},$$

$$\tau_d=\int_0^1\big(2\beta+\ln\mathcal E\big)\,ds,\qquad A_d=\int_0^1b\,(1-s)\,s^2\kappa\,ds,\qquad
A_d^0=\int_0^1b\,(1-s)\,s\,\kappa_0\,ds .$$

**Proposition 2 (row bound).** Let $(P,G,\sigma)$ be jointly distributed, $G$ a function of $P$, where $G$ is
a $d$-regular bipartite graph on $C\cup S$ ($d\ge3$) and $\sigma$ a perfect matching of $G$. Then

$$H(\sigma\mid P)\ \le\ n\,\tau_d+A_d\,\mathbb E\,Q(G,\sigma)+A_d^0\,\mathbb E\,Q^0(G,\sigma).$$

Since $\int_0^1\beta\,ds=\frac1d\sum_{j=0}^{d-1}\ln(1+j)=\frac{\ln d!}{d}$ (because
$\int_0^1\Pr[B_{d-1}=j]\,ds=\frac1d$ for every $j$), we have
$n\tau_d=2\ln(d!)^{n/d}+n\int_0^1\ln\mathcal E$: twice Brégman's exponent minus a correction.

### Proof

**Step 1: chain rule with a non-uniform guess.** Let $(t_c)_{c\in C}$ be i.i.d. uniform on $[0,1]$,
independent of everything else. Revealing $\sigma(c)$ in increasing order of $t_c$,

$$H(\sigma\mid P)=H(\sigma\mid P,t)=\sum_{u\in C}H\big(\sigma(u)\mid P,t,(\sigma(c))_{t_c<t_u}\big).$$

For a random variable $Y$ and information $I$, $H(Y\mid I)\le\mathbb E[-\ln q(Y\mid I)]$ for every conditional
probability mass function $q(\cdot\mid I)$ (Gibbs' inequality). Fix $u$ and let
$U=\{c:t_c\ge t_u\}\ni u$ (unrevealed columns), $R=C\setminus U$,

$$A=N(u)\setminus\sigma(R),\qquad M_w=|N(w)\cap U|,\qquad Z=\sum_{w\in A}\frac1{M_w},\qquad
q(w)=\frac{1/M_w}{Z}\quad(w\in A).$$

$A$, $M_w$, $Z$ are functions of $(G,t,\sigma|_R)$; $\sigma(u)\in A$; and $M_w\ge1$ for $w\in A$ because
$u\in N(w)\cap U$. Hence

$$H(\sigma\mid P)\ \le\ \mathbb E\sum_{u\in C}\big(\ln M_{\sigma(u)}+\ln Z\big).\tag{2.1}$$

Now fix $(G,\sigma)$ and $u$ and condition on $t_u=1-s$. Then $\xi_x=\mathbf 1[x\in U]$, $x\in C\setminus\{u\}$,
are i.i.d. Bernoulli$(s)$, and $s$ is uniform on $[0,1]$. Write $w_0=\sigma(u)$ and
$W=N(u)\setminus\{w_0\}$, $|W|=d-1$. For $w\in W$: $\pi(w)\ne u$, $\pi(w)\in N(w)$, and
$w\in A\iff\xi_{\pi(w)}=1$. So, with $N:=|A|$,

$$M_w=1+\sum_{x\in N(w)\setminus\{u\}}\xi_x\ \ (w\in N(u)),\qquad N=1+\sum_{w\in W}\xi_{\pi(w)},\qquad
Z=\frac1{M_{w_0}}+\sum_{w\in W}\frac{\xi_{\pi(w)}}{M_w}.$$

Each of $M_{w_0}$, $N$ is $1$ plus a sum of $d-1$ distinct $\xi$'s, so $M_{w_0}\overset d=N\overset d=1+B_{d-1}$,
$\ \mathbb E\ln M_{w_0}=\mathbb E\ln N=\beta(s)$ and $\mathbb E\frac1{M_{w_0}}=\mathbb E\frac1N=e_1$.

**Step 2: $\mathbb EZ=1$, hence $(d-1)s\,e_2=1-e_1$.** For $w\in W$, $M_w-1$ is a sum of $d-1$ exchangeable
variables, one of which is $\xi_{\pi(w)}$, so
$\mathbb E[\xi_{\pi(w)}/M_w]=\frac1{d-1}\mathbb E[(M_w-1)/M_w]=\frac{1-e_1}{d-1}$. Also
$\mathbb E[\xi_{\pi(w)}/M_w]=s\,e_2$, since given $\xi_{\pi(w)}=1$, $M_w\overset d=2+B_{d-2}$. Summing over
$w\in W$: $\mathbb EZ=e_1+(1-e_1)=1$, and

$$\mathcal E(s)=e_1^2+\frac{(1-e_1)^2}{(d-1)s}.\tag{2.2}$$

(With the uniform guess one gets $\mathbb E\ln N=\beta$, which integrates to Brégman's bound. By Jensen and
$\mathbb EZ=1$, $\mathbb E\ln Z\le0$, so (2.1) is never worse.)

**Step 3: a predictor for $Z$.** For $z,y>0$: $\ln z\le\ln y+z/y-1$. Take $y=N/b$ with $b=b(s)$:

$$\mathbb E\ln Z\ \le\ \mathbb E\ln N-\ln b+b\,\mathbb E\Big[\frac ZN\Big]-1=\beta+\ln\mathcal E+b\,\mathbb E\Big[\frac ZN\Big]-1.\tag{2.3}$$

**Step 4: a covariance lemma.**

> **Lemma 3.** Let $(\xi_i)$ be i.i.d. Bernoulli$(s)$, $I_1,I_2$ index sets with $|I_1|=|I_2|=k$,
> $|I_1\cap I_2|=c$, $S_j=\sum_{i\in I_j}\xi_i$, and $f_1,f_2:\{0,\dots,k\}\to\mathbb R$. With
> $\Delta f(j)=f(j+1)-f(j)$,
> $$\Big|\mathbb E f_1(S_1)f_2(S_2)-\mathbb Ef_1(B_k)\,\mathbb Ef_2(B_k)\Big|\ \le\ c\,s(1-s)\sqrt{\mathbb E\,\Delta f_1(B_{k-1})^2\;\mathbb E\,\Delta f_2(B_{k-1})^2}.$$

*Proof.* Let $I_1\cap I_2=\{1,\dots,c\}$, let $\xi_i'$ be independent copies, and let $S_2^{(j)}$ be $S_2$
with $\xi_1,\dots,\xi_j$ replaced by $\xi'_1,\dots,\xi'_j$. Then $S_2^{(0)}=S_2$, and $S_2^{(c)}$ is
independent of $S_1$ with the law of $B_k$, so the left side is
$\big|\sum_{j=1}^c\mathbb E\big[f_1(S_1)\big(f_2(S_2^{(j-1)})-f_2(S_2^{(j)})\big)\big]\big|$. Fix $j$ and write
$S_1=S_1'+\xi_j$, $S_2^{(j-1)}=T+\xi_j$, $S_2^{(j)}=T+\xi'_j$, where $(S_1',T)$ is independent of
$(\xi_j,\xi'_j)$ and $S_1'\overset d=T\overset d=B_{k-1}$. Then
$f_2(S_2^{(j-1)})-f_2(S_2^{(j)})=(\xi_j-\xi_j')\Delta f_2(T)$ and $f_1(S_1)=f_1(S_1')+\xi_j\Delta f_1(S_1')$. Since
$\mathbb E[\xi_j-\xi_j']=0$ and $\mathbb E[(\xi_j-\xi'_j)\xi_j]=s-s^2$,

$$\mathbb E\big[f_1(S_1)\big(f_2(S_2^{(j-1)})-f_2(S_2^{(j)})\big)\big]=s(1-s)\,\mathbb E\big[\Delta f_1(S_1')\,\Delta f_2(T)\big].$$

Apply the Cauchy–Schwarz inequality to each of the $c$ terms. $\blacksquare$

**Step 5: bounding $b\,\mathbb E[Z/N]$.**

*Term $w_0$.* $N-1=\sum_{x\in\pi(W)}\xi_x$ and $M_{w_0}-1=\sum_{x\in N(w_0)\setminus\{u\}}\xi_x$ are sums of $d-1$
variables sharing exactly $c_0:=|\{w'\in W:\pi(w')\sim w_0\}|$ of them. Lemma 3 with $k=d-1$,
$f_1=f_2=1/(1+\cdot)$, $\Delta f(j)=-\frac1{(1+j)(2+j)}$:

$$\mathbb E\frac1{N\,M_{w_0}}\ \le\ e_1^2+c_0\,s(1-s)\,\kappa_0 .$$

*Term $w\in W$.* $\mathbb E\frac{\xi_{\pi(w)}}{N M_w}=s\,\mathbb E\big[\frac1{NM_w}\mid\xi_{\pi(w)}=1\big]$. Given
$\xi_{\pi(w)}=1$: $N=2+\sum_{x\in\pi(W\setminus\{w\})}\xi_x$ and $M_w=2+\sum_{x\in N(w)\setminus\{u,\pi(w)\}}\xi_x$, sums
of $d-2$ variables sharing exactly $c_w:=|\{w'\in W\setminus\{w\}:\pi(w')\sim w\}|$ of them. Lemma 3 with
$k=d-2$, $f_1=f_2=1/(2+\cdot)$, $\Delta f(j)=-\frac1{(2+j)(3+j)}$:

$$\mathbb E\frac{\xi_{\pi(w)}}{N M_w}\ \le\ s\,e_2^2+c_w\,s^2(1-s)\,\kappa .$$

Summing, with $(d-1)s\,e_2^2=e_2(1-e_1)$ (Step 2) and $Q_u:=\sum_{w\in W}c_w$:

$$b\,\mathbb E\Big[\frac ZN\Big]\ \le\ b\,\mathcal E+b(1-s)\big(c_0s\kappa_0+Q_us^2\kappa\big)=1+b(1-s)\big(c_0s\kappa_0+Q_us^2\kappa\big).$$

**Step 6.** By (2.3), $\mathbb E[\ln M_{w_0}+\ln Z]\le2\beta+\ln\mathcal E+b(1-s)(c_0s\kappa_0+Q_us^2\kappa)$. Integrate
over $s\in(0,1)$, sum over $u$ (note $\sum_uQ_u=Q(G,\sigma)$ and $\sum_uc_0(u)=Q^0(G,\sigma)$), and take the
expectation over $(G,\sigma)$ in (2.1). $\blacksquare$

## 3. The 4-cycle counts of the leftover of a random Latin square

**Lemma 5.** In the setting of §1, for the row $i$ with $d=n-i+1$:

$$\mathbb E\,Q(G_i,\sigma_i)\ \le\ d^3+d^2,\qquad\mathbb E\,Q^0(G_i,\sigma_i)\ \le\ d^2+nd .$$

*Proof.* The law of $X$ is invariant under permuting the $n$ rows. So, conditionally on the unordered set
$\mathcal D$ of the $n$ rows (pairwise edge-disjoint perfect matchings partitioning $K_{n,n}$), $\sigma_i$ is
a uniform element $M^*$ of $\mathcal D$ and $G_i$ is the union of $M^*$ and a uniform $(d-1)$-subset of
$\mathcal D\setminus\{M^*\}$. Fix $\mathcal D$. For $M\in\mathcal D$ and a set of edges lying in exactly $j$
distinct matchings other than $M$,

$$\Pr\big[M^*=M\text{ and all those edges lie in }G_i\big]=\frac1n\prod_{l<j}\frac{d-1-l}{n-1-l}\ \le\ \frac1n\Big(\frac dn\Big)^j.\tag{3.1}$$

*$Q$.* A triple counted by $Q$ is an edge $(y,w')$ of $\sigma$ together with a column $u\ne y$ and a symbol
$w\ne w'$ such that $e_1=uw'$, $e_3=yw$, $e_4=uw$ lie in $G$ and $w\ne\sigma(u)$. None of $e_1,e_3,e_4$ lies in
$\sigma$ ($e_1$ and $e_3$ meet the edge $yw'$ of $\sigma$ in one vertex; $e_4\notin\sigma$ as $w\ne\sigma(u)$).
Fix $M\in\mathcal D$ and an edge $(y,w')$ of $M$: $n^2$ choices in all. Since $e_4$ meets both $e_1$ and
$e_3$, it lies in a different matching from each. So either the three edges lie in three distinct matchings
($j=3$; at most $n^2$ pairs $(u,w)$), or $e_1,e_3$ lie in a common matching $M'\ne M$ and $e_4$ in another
($j=2$; then $w=M'(y)$ is determined by $u$: at most $n$ pairs). By (3.1),

$$\mathbb E\,Q\ \le\ n^2\Big[n^2\cdot\frac1n\Big(\frac dn\Big)^3+n\cdot\frac1n\Big(\frac dn\Big)^2\Big]=d^3+d^2 .$$

*$Q^0$.* A pair counted by $Q^0$ is an ordered pair of distinct edges $(u,w_0)$, $(y,w')$ of $\sigma$ with
$f_1=uw'$ and $f_2=yw_0$ in $G$; neither lies in $\sigma$. Fix $M$ and $u$ ($n^2$ choices); there are at
most $n$ choices of $y$, and $j\in\{1,2\}$. By (3.1),

$$\mathbb E\,Q^0\ \le\ n^2\Big[n\cdot\frac1n\Big(\frac dn\Big)^2+n\cdot\frac1n\cdot\frac dn\Big]=d^2+nd .\qquad\blacksquare$$

*Remark.* The term $nd$ is a worst case over $\mathcal D$ ($f_1,f_2$ in a common row, which happens for all
pairs in the Cayley table of $\mathbb Z_2^k$). The leading terms $d^3$, $d^2$ are what a random $d$-regular
bipartite graph has.

## 4. The constants

**Binomial inverse moments.** For $B=B_k$ and an integer $r\ge1$,
$\mathbb E\prod_{i=1}^r\frac1{B+i}=\frac{\Pr[B_{k+r}\ge r]}{(k+1)\cdots(k+r)\,s^r}\le\frac1{(k+1)\cdots(k+r)\,s^r}$
(shift the summation index by $r$). Since $(j+2)(j+3)\ge(j+1)(j+4)$ and $(j+3)(j+4)\le6(j+1)(j+2)$ for
$j\ge0$:

$$\kappa\le\min\Big(\frac1{36},\ \frac1{(d-2)(d-1)d(d+1)s^4}\Big),\qquad
\kappa_0\le\min\Big(\frac14,\ \frac6{(d-1)d(d+1)(d+2)s^4}\Big).$$

By (2.2) and $\min_x\big[x^2+(1-x)^2/a\big]=\frac1{1+a}$: $\ b(s)\le1+(d-1)s\le\min(2,1+ds)$ for $s\le1/d$, and
$b(s)\le1+ds$ always.

**$K_0$: $\ \tau_d\le\ln d-1+K_0/d$ with $K_0\le3.46$, for $d\ge3$.** Stirling:
$\frac{2\ln d!}d\le2\ln d-2+\frac{\ln(2\pi d)}d+\frac1{6d^2}$. For $\int\ln\mathcal E$ use (2.2).

- $s\le1/d$: from $1-ds\le(1-s)^d\le1-ds+\binom d2s^2$ we get $1-\frac{(d-1)s}2\le e_1\le1$, so
  $\mathcal E\le1+\frac{(d-1)s}4$ and $\int_0^{1/d}\ln\mathcal E\le\frac1{8d}$.
- $s\ge1/d$: let $\varepsilon=\frac{1-e^{-\lambda}}\lambda$. Since $(1-s)^d\le e^{-\lambda}$, $\varepsilon\le e_1\le\frac1\lambda$, so
  $$\lambda\mathcal E\le\frac d{d-1}(1-\varepsilon)^2+\frac1\lambda\le\frac d{d-1}\Big[1-\frac1\lambda+\frac{2e^{-\lambda}}\lambda+\frac1{\lambda^2}\Big],\qquad
  \ln\mathcal E\le-\ln\lambda+\ln\frac d{d-1}-\frac1\lambda+\frac{2e^{-\lambda}}\lambda+\frac1{\lambda^2}.$$
  Integrating over $s\in[1/d,1]$: $\int-\ln\lambda=-\ln d+1-\frac1d$; $\int\ln\frac d{d-1}\le\frac1d$;
  $\int-\frac1\lambda=-\frac{\ln d}d$; $\int\frac{2e^{-\lambda}}\lambda\le\frac{2E_1(1)}d\le\frac{0.44}d$;
  $\int\lambda^{-2}\le\frac1d$.

Total: $\int_0^1\ln\mathcal E\le-\ln d+1-\frac{\ln d}d+\frac{1.565}d$, and

$$\tau_d\ \le\ \ln d-1+\frac{\ln2\pi+1.565}d+\frac1{6d^2}\ \le\ \ln d-1+\frac{3.46}d\qquad(d\ge3).$$

The term $+\frac{\ln d}d$ from $2\ln d!/d$ cancels against $-\frac{\ln d}d$ from $\ln\mathcal E$. This is the
removal of the $\ln^2$ term.

**$A_d$ and $A_d^0$.** Split at $s=1/d$:

$$A_d\le\int_0^{1/d}\frac{2s^2}{36}\,ds+\int_{1/d}^1\frac{1+ds}{(d-2)(d-1)d(d+1)s^2}\,ds\le\frac1{54d^3}+\frac{1+\ln d}{(d-2)(d-1)(d+1)},$$

so $A_d\,(d^3+d^2)\le\ln d+O(1)$ uniformly in $d\ge3$;

$$A_d^0\le\int_0^{1/d}\frac{2s}4\,ds+\int_{1/d}^1\frac{6(1+ds)}{(d-1)d(d+1)(d+2)s^3}\,ds\le\frac1{4d^2}+\frac{9d}{(d-1)(d+1)(d+2)}\le\frac{11}{d^2}=:\frac{K_1}{d^2}\qquad(d\ge3).$$

## 5. Proof of Theorem 1

By (1.1), Proposition 2 and Lemma 5 for the rows with $d\ge3$, and the trivial bounds
$H(\sigma_{n-1}\mid\text{past})\le\frac n2\ln2$ (a 2-regular bipartite graph on $2n$ vertices has at most
$2^{n/2}$ perfect matchings) and $H(\sigma_n\mid\text{past})=0$:

$$\ln L_n\ \le\ \frac n2\ln2+\sum_{d=3}^n\Big[n(\ln d-1)+\frac{K_0n}d+A_d(d^3+d^2)+A_d^0(d^2+nd)\Big].$$

- $\sum_{d=3}^nn(\ln d-1)=n\ln n!-n^2+O(n)=n^2(\ln n-2)+\frac12n\ln n+O(n)$.
- $\sum_{d\le n}\frac{K_0n}d\le K_0\,n\ln n+O(n)$.
- $\sum_{d=3}^nA_d(d^3+d^2)\le\ln n!+O(n)=n\ln n+O(n)$.
- $\sum_{d=3}^nA_d^0(d^2+nd)\le\sum_d\big(K_1+\frac{K_1n}d\big)\le K_1\,n\ln n+O(n)$.

Hence $\ln L_n\le n^2(\ln n-2)+\big(K_0+K_1+\frac32\big)n\ln n+O(n)$. $\blacksquare$

## 6. Where the constant is lost, and what is open

The lower bound has coefficient $1$ of $n\ln n$; Theorem 1 gives at most $16$ (numerically about $4.8$).

1. **$K_0n/d$ per row.** From the inequality $\ln z\le\ln y+z/y-1$ with a predictor depending on $N$ only,
   from boundary effects at $\lambda=O(1)$, and from $\ln2\pi$ in Stirling.
2. **$+\ln d$ per row** from the 4-cycle term with $\mathbb EQ\approx d^3$. Cauchy–Schwarz in Lemma 3 is
   essentially tight, so this is intrinsic to the scheme.
3. **$K_1n/d$ per row** from the worst-case term $nd$ in $\mathbb EQ^0$ (intercalates). For a typical Latin
   square it should be $O(d^2)$.

Open: the exact coefficient of $n\ln n$ in $\ln L_n$ (between $1$ and $16$), and any improvement of the
lower bound. The same argument is used for Hamiltonian decompositions in [`upper_bound.md`](upper_bound.md).

## References

- L. M. Brègman, *Certain properties of nonnegative matrices and their permanents*, Dokl. Akad. Nauk SSSR 211 (1973).
- G. P. Egorychev, *The solution of van der Waerden's problem for permanents*, Adv. Math. 42 (1981); D. I. Falikman, Mat. Zametki 29 (1981).
- J. Radhakrishnan, *An entropy proof of Bregman's theorem*, J. Combin. Theory Ser. A 77 (1997).
- J. H. van Lint, R. M. Wilson, *A Course in Combinatorics*, Chapter 17 (the classical bounds on $L_n$).
- L. Kopfová, M. Kwan, R. Montgomery, K. Petrova, *Asymptotic probabilities in random Latin squares*, arXiv:2611.24564 (2026), §1.4.1 (state of the art quoted in §0).
