# A sharper upper bound for $H(K_n)$: the $n\ln^2 n$ term is not there

Notation as in `lemmas/README.md`: $n=2m+1\ge 5$ odd, $H(K_n)$ = number of Hamiltonian decompositions of the labelled $K_n$.
$B_k$ always denotes a $\mathrm{Bin}(k,s)$ variable, $\lambda = ds$, entropies are in nats.

## 0. Result and status

**Theorem 1.** There is an absolute constant $c$ such that for all odd $n$

$$\ln H(K_n)\;\le\;\frac{n^2}{2}(\ln n-2)\;+\;c\,n\ln n\;+\;O(n),\qquad c=\frac{K_0+K_1}{2}\le 7.3 .$$

$K_0,K_1$ are suprema of explicit one-dimensional integrals (§5, §6). Proved: $K_0\le 3.46$, $K_1\le 11$.
Numerical quadrature of the same integrals (a sanity check, **not** part of the proof) gives $K_0\approx 2.03$, $K_1\approx 1.32$, i.e. $c\approx 1.7$.

So the term $\frac n8\ln^2 n$ of Lemma 3 (Brégman chain) is removed. This answers Open question 2 of `conjectures/README.md`.

**Not proved.** The conjectured coefficient $-\tfrac34$ (we get a positive constant); any lower bound. §8 says exactly where the constant is lost.

**Why the Brégman chain loses $\frac n8\ln^2n$, and the idea that fixes it.** Brégman's bound $(d!)^{n/d}$ for a $d$-regular graph exceeds $(d/e)^n$ by $(2\pi d)^{n/2d}$; summed over $d=2,4,\dots$ this is $\frac n8\ln^2 n$. That factor is attained only by graphs that look like disjoint $K_{d,d}$'s, i.e. graphs full of 4-cycles. Two observations:

1. In Radhakrishnan's entropy proof one bounds the entropy of the next image $\sigma(u)$ by $\ln(\text{number of available images})$, i.e. by the cross-entropy against the *uniform* guess. Guessing instead $w$ with probability $\propto 1/M_w$, where $M_w$ is the number of still unmatched vertices competing for $w$, gives "Brégman minus a defect", and the defect cancels the whole $(2\pi d)^{n/2d}$ unless the graph has many 4-cycles of a specific kind (Proposition 2).
2. The leftover graph of a decomposition is a union of $d/2$ colours; since colours are exchangeable, the *expected* number of those 4-cycles is at most what a random $d$-regular graph has, for **every** decomposition (Lemma 7). No information on the typical decomposition is needed.

## 1. Entropy set-up

An *ordered oriented decomposition* is $X=(\sigma_1,\dots,\sigma_m)$, cyclic permutations of $V$, whose underlying cycles $C_1,\dots,C_m$ partition $E(K_n)$. There are $2^m m!\,H(K_n)$ of them. Let $X$ be uniform. Then

$$\ln\big(2^m m!\,H(K_n)\big)=H(X)=\sum_{c=1}^m H(\sigma_c\mid\sigma_1,\dots,\sigma_{c-1}).\tag{1.1}$$

Put $G_c=K_n-C_1-\dots-C_{c-1}$, a $d$-regular graph with $d=2k$, $k=m-c+1$, determined by the past, and $\sigma_c(v)\sim_{G_c} v$ for all $v$. For $c=m$: $G_m=C_m$, so $H(\sigma_m\mid\text{past})\le\ln 2$.

## 2. The row bound

Fix a $d$-regular graph $G$ on $V$, $|V|=n$, $d\ge3$, and a permutation $\sigma$ of $V$ with $\sigma(v)\sim v$ for all $v$. Define

- $Q(G,\sigma)$ = number of triples $(u,w',w)$ with $w',w\in N(u)\setminus\{\sigma(u)\}$, $w\ne w'$, $\sigma^{-1}(w')\sim w$;
- $Q^0(G,\sigma)$ = number of pairs $(u,w')$ with $w'\in N(u)\setminus\{\sigma(u)\}$, $\sigma^{-1}(w')\sim\sigma(u)$.

Both count 4-cycles $u\,w'\,y\,w$ of $G$ with $y=\sigma^{-1}(w')$ (one, resp. two, edges of the cycle are $\sigma$-arcs). For $s\in(0,1)$ put

$$e_1=\mathbb E\frac1{1+B_{d-1}}=\frac{1-(1-s)^d}{ds},\quad e_2=\mathbb E\frac1{2+B_{d-2}},\quad \mathcal E(s)=e_1^2+e_2(1-e_1),\quad b(s)=\frac1{\mathcal E(s)},$$

$$\beta(s)=\mathbb E\ln(1+B_{d-1}),\quad \kappa(s)=\mathbb E\frac1{(2+B_{d-3})^2(3+B_{d-3})^2},\quad \kappa_0(s)=\mathbb E\frac1{(1+B_{d-2})^2(2+B_{d-2})^2},$$

$$\tau_d=\int_0^1\big(2\beta+\ln\mathcal E\big)ds,\qquad A_d=\int_0^1 b\,(1-s)s^2\kappa\,ds,\qquad A^0_d=\int_0^1 b\,(1-s)s\,\kappa_0\,ds .$$

**Proposition 2 (row bound).** Let $(P,G,\sigma)$ be jointly distributed, $G$ a function of $P$, with $G$ $d$-regular ($d\ge 3$) and $\sigma$ a permutation with $\sigma(v)\sim_G v$. Then

$$H(\sigma\mid P)\;\le\;n\,\tau_d+A_d\,\mathbb E\,Q(G,\sigma)+A^0_d\,\mathbb E\,Q^0(G,\sigma).$$

Since $\int_0^1\beta\,ds=\frac1d\sum_{j=0}^{d-1}\ln(1+j)=\frac{\ln d!}{d}$, we have $n\tau_d=2\ln (d!)^{n/d}+n\int_0^1\ln\mathcal E$: twice Brégman's exponent minus a correction.

### Proof

**Step 1: chain rule with an arbitrary guess.** Let $(\tau_v)_{v\in V}$ be i.i.d. uniform on $[0,1]$, independent of everything. Revealing $\sigma(v)$ in increasing order of $\tau_v$,

$$H(\sigma\mid P)=H(\sigma\mid P,\tau)=\sum_{u}H\big(\sigma(u)\mid P,\tau,(\sigma(v))_{\tau_v<\tau_u}\big).$$

For a random variable $Y$ and information $I$, $H(Y\mid I)\le\mathbb E[-\ln q(Y\mid I)]$ for every conditional probability mass function $q(\cdot\mid I)$ (Gibbs' inequality). We choose $q$ as follows. Let $U=\{v:\tau_v\ge\tau_u\}\ni u$ (unrevealed vertices), $R=V\setminus U$,

$$A=\{w\in N(u): w\notin\sigma(R)\},\qquad M_w=|N(w)\cap U|,\qquad Z=\sum_{w\in A}\frac1{M_w},\qquad q(w)=\frac{1/M_w}{Z}\ \ (w\in A).$$

$A$, $M_w$, $Z$ are functions of $(G,\tau,\sigma|_R)$; $\sigma(u)\in A$; $M_w\ge1$ on $A$ because $u\in N(w)\cap U$. Hence

$$H(\sigma\mid P)\le\mathbb E\sum_u\big(\ln M_{\sigma(u)}+\ln Z\big).\tag{2.1}$$

Now fix $(G,\sigma)$ and $u$, and condition on $\tau_u=1-s$. Then $\xi_x=\mathbf 1[x\in U]$, $x\ne u$, are i.i.d. Bernoulli$(s)$, and $s$ is uniform on $[0,1]$. Write $w_0=\sigma(u)$, $W=N(u)\setminus\{w_0\}$, $\pi=\sigma^{-1}$. For $w\in W$: $\pi(w)\ne u$, $\pi(w)\in N(w)$, and $w\in A\iff\xi_{\pi(w)}=1$. So

$$M_{w}=1+\sum_{x\in N(w)\setminus\{u\}}\xi_x,\qquad N:=|A|=1+\sum_{w\in W}\xi_{\pi(w)},\qquad Z=\frac1{M_{w_0}}+\sum_{w\in W}\frac{\xi_{\pi(w)}}{M_w}.$$

$M_{w_0}\overset d=N\overset d=1+B_{d-1}$, so $\mathbb E\ln M_{w_0}=\mathbb E\ln N=\beta(s)$ and $\mathbb E\,1/M_{w_0}=\mathbb E\,1/N=e_1$.

**Step 2: $\mathbb E Z=1$, hence $(d-1)s\,e_2=1-e_1$.** For $w\in W$, $M_w=1+\sum_{x\in N(w)\setminus\{u\}}\xi_x$ is symmetric in the $d-1$ variables, one of which is $\xi_{\pi(w)}$, so $\mathbb E[\xi_{\pi(w)}/M_w]=\frac1{d-1}\mathbb E\big[(M_w-1)/M_w\big]=\frac{1-e_1}{d-1}$. Also $\mathbb E[\xi_{\pi(w)}/M_w]=s\,e_2$ (given $\xi_{\pi(w)}=1$, $M_w\overset d=2+B_{d-2}$). Summing, $\mathbb EZ=e_1+(1-e_1)=1$. In particular

$$\mathcal E(s)=e_1^2+\frac{(1-e_1)^2}{(d-1)s}.\tag{2.2}$$

(With the uniform guess one gets $\mathbb E\ln N=\beta$, i.e. Brégman. By Jensen and $\mathbb EZ=1$, (2.1) is never worse.)

**Step 3: a predictor for $Z$.** For $z,y>0$: $\ln z\le\ln y+z/y-1$. Take $y=Y:=N/b$ with $b=b(s)$:

$$\mathbb E\ln Z\le\mathbb E\ln N-\ln b+b\,\mathbb E\Big[\frac ZN\Big]-1=\beta+\ln\mathcal E+b\,\mathbb E\Big[\frac ZN\Big]-1.\tag{2.3}$$

**Step 4: a covariance lemma.**

> **Lemma 3.** Let $(\xi_i)$ be i.i.d. Bernoulli$(s)$, $I_1,I_2$ index sets with $|I_1|=|I_2|=k$, $|I_1\cap I_2|=c$, $S_j=\sum_{i\in I_j}\xi_i$, and $f_1,f_2:\{0,\dots,k\}\to\mathbb R$. With $\Delta f(j)=f(j+1)-f(j)$,
> $$\Big|\mathbb E f_1(S_1)f_2(S_2)-\mathbb Ef_1(B_k)\,\mathbb Ef_2(B_k)\Big|\le c\,s(1-s)\sqrt{\mathbb E\,\Delta f_1(B_{k-1})^2\;\mathbb E\,\Delta f_2(B_{k-1})^2}.$$

*Proof.* Let $I_1\cap I_2=\{1,\dots,c\}$, $\xi'_i$ independent copies, and $S_2^{(j)}$ be $S_2$ with $\xi_1,\dots,\xi_j$ replaced by $\xi'_1,\dots,\xi'_j$. $S_2^{(0)}=S_2$, and $S_2^{(c)}$ is independent of $S_1$ with law $B_k$. Fix $j$; write $S_1=S_1'+\xi_j$, $S_2^{(j-1)}=T+\xi_j$, $S_2^{(j)}=T+\xi'_j$, where $(S_1',T)$ is independent of $(\xi_j,\xi_j')$ and $S_1',T\overset d=B_{k-1}$. Then $f_2(S_2^{(j-1)})-f_2(S_2^{(j)})=(\xi_j-\xi'_j)\Delta f_2(T)$ and $f_1(S_1)=f_1(S_1')+\xi_j\Delta f_1(S_1')$, so
$$\mathbb E\big[f_1(S_1)\big(f_2(S_2^{(j-1)})-f_2(S_2^{(j)})\big)\big]=\mathbb E[(\xi_j-\xi_j')\xi_j]\;\mathbb E[\Delta f_1(S_1')\Delta f_2(T)]=s(1-s)\,\mathbb E[\Delta f_1(S_1')\Delta f_2(T)].$$
Sum over $j=1,\dots,c$ and apply Cauchy–Schwarz to each term. $\blacksquare$

**Step 5: bounding $b\,\mathbb E[Z/N]$.**

*Term $w_0$.* $N=1+\sum_{x\in\pi(W)}\xi_x$ and $M_{w_0}=1+\sum_{x\in N(w_0)\setminus\{u\}}\xi_x$: two sums of $d-1$ variables sharing $c_0:=|\{w'\in W:\pi(w')\sim w_0\}|$ of them. Lemma 3 with $f_1=f_2=1/(1+\cdot)$, $\Delta f(j)=-\frac1{(1+j)(2+j)}$:
$$\mathbb E\frac{1}{N M_{w_0}}\le e_1^2+c_0\,s(1-s)\kappa_0 .$$

*Term $w\in W$.* $\mathbb E\frac{\xi_{\pi(w)}}{NM_w}=s\,\mathbb E\big[\frac1{NM_w}\,\big|\,\xi_{\pi(w)}=1\big]$. Given $\xi_{\pi(w)}=1$: $N=2+\sum_{x\in\pi(W\setminus\{w\})}\xi_x$, $M_w=2+\sum_{x\in N(w)\setminus\{u,\pi(w)\}}\xi_x$, two sums of $d-2$ variables sharing $c_w:=|\{w'\in W\setminus\{w\}:\pi(w')\sim w\}|$ of them. Lemma 3 with $f_1=f_2=1/(2+\cdot)$:
$$\mathbb E\frac{\xi_{\pi(w)}}{NM_w}\le s\,e_2^2+c_w\,s^2(1-s)\kappa .$$

Summing, with $(d-1)s\,e_2^2=e_2(1-e_1)$ and $\sum_{w\in W}c_w=:Q_u$, $\ \sum_uQ_u=Q$, $\sum_u c_0(u)=Q^0$:
$$b\,\mathbb E\Big[\frac ZN\Big]\le b\big(e_1^2+e_2(1-e_1)\big)+b(1-s)\big(c_0s\kappa_0+Q_us^2\kappa\big)=1+b(1-s)\big(c_0s\kappa_0+Q_us^2\kappa\big).$$

**Step 6.** By (2.3), $\mathbb E[\ln M_{w_0}+\ln Z]\le 2\beta+\ln\mathcal E+b(1-s)(c_0s\kappa_0+Q_us^2\kappa)$. Integrate over $s$, sum over $u$, take the expectation over $(G,\sigma)$ in (2.1). $\blacksquare$

## 3. The 4-cycle counts of a random leftover

**Lemma 7.** In the setting of §1, for the row $c$ with $d=2k\ge4$:
$$\mathbb E\,Q(G_c,\sigma_c)\le d^3+4d^2+10nd,\qquad \mathbb E\,Q^0(G_c,\sigma_c)\le 2d^2+3d+nd .$$

*Proof.* The law of $X$ is invariant under permuting the $m$ colours. So, conditionally on the unordered set $\mathcal D$ of the $m$ oriented cycles, $\sigma_c$ is a uniform element $C^*$ of $\mathcal D$, and $G_c$ is the union of $C^*$ and a uniform $(k-1)$-subset $\mathcal S$ of $\mathcal D\setminus\{C^*\}$. Fix $\mathcal D$. For a cycle $C\in\mathcal D$ and edges whose cycles include exactly $j$ distinct cycles other than $C$,
$$\Pr\big[C^*=C,\ \text{all those edges in }G_c\big]=\frac1m\prod_{i<j}\frac{k-1-i}{m-1-i}\le\frac1m\Big(\frac km\Big)^j .\tag{3.1}$$

*$Q$.* A triple counted by $Q$ is an arc $(y,w')$ of $\sigma$ plus an ordered pair $(u,w)$ of distinct vertices outside $\{y,w'\}$ such that $e_1=uw'$, $e_3=yw$, $e_4=uw$ lie in $G$. Fix $C\in\mathcal D$ and an arc $(y,w')$ of $C$ ($nm$ choices in all).
- $j=0$ is impossible: then $e_1,e_3,e_4$ and $yw'$ form a 4-cycle inside the Hamiltonian cycle $C$, and $n\ge5$.
- $j\le2$ forces one of: $e_1\in C$ (then $u$ is determined: $\le n$ pairs); $e_3\in C$ ($\le n$); $e_4\in C$ ($\le 2n$); $e_1,e_3$ in a common cycle ($w$ is one of two neighbours of $y$: $\le 2n$); $e_1,e_4$ in a common cycle ($\le n$); $e_3,e_4$ in a common cycle ($\le n$). So at most $8n$ pairs, each with probability $\le\frac1m\cdot\frac km$.
- $j=3$: at most $n^2$ pairs, each with probability $\le\frac1m(\frac km)^3$.

Hence $\mathbb EQ\le nm\big[\frac{n^2}{m}\frac{k^3}{m^3}+\frac{8n}{m}\frac km\big]=d^3\big(\tfrac n{n-1}\big)^3+8nd\,\tfrac{n}{n-1}\le d^3+4d^2+10nd$, using $n\ge5$, $d\le n-1$.

*$Q^0$.* A pair counted by $Q^0$ is an ordered pair of distinct arcs $(u,w_0),(y,w')$ of $\sigma$ with $f_1=uw'$, $f_2=yw_0$ in $G$. Fix $C$ and $u$. $j=0$ would give $w'=\sigma^{-1}(u)$, $y=\sigma(w_0)$, hence $\sigma^4(u)=u$: impossible. $j=1$: either one of $f_1,f_2$ is in $C$ (at most 2 choices of $y$), or both lie in a common $C'\ne C$ (for each of the $m-1$ cycles $C'$, $\sigma(y)$ is one of two $C'$-neighbours of $u$: at most $2(m-1)$ choices). $j=2$: at most $n$ choices. So
$\mathbb EQ^0\le nm\cdot\frac1m\big[n\frac{k^2}{m^2}+2m\frac km\big]=d^2\frac{n^2}{(n-1)^2}+nd\le 2d^2+3d+nd$. $\blacksquare$

*Remark.* The $nd$ terms are worst-case over $\mathcal D$; the leading terms $d^3$ and $d^2$ are what a random $d$-regular graph has.

## 4. Elementary bounds on binomial inverse moments

For $B=B_k$ and integers $r\ge1$: $\ \mathbb E\prod_{i=1}^r\frac1{B+i}=\frac{\Pr[B_{k+r}\ge r]}{(k+1)\cdots(k+r)s^r}\le\frac1{(k+1)\cdots(k+r)s^r}$ (shift the summation index by $r$).

- $\frac1{(2+j)^2(3+j)^2}\le\prod_{i=1}^4\frac1{j+i}$, so $\kappa\le\min\big(\tfrac1{36},\ \frac{1}{(d-2)(d-1)d(d+1)s^4}\big)$.
- $\frac1{(1+j)^2(2+j)^2}\le 6\prod_{i=1}^4\frac1{j+i}$, so $\kappa_0\le\min\big(\tfrac14,\ \frac{6}{(d-1)d(d+1)(d+2)s^4}\big)$.
- By (2.2) and $\min_x\big[x^2+(1-x)^2/a\big]=\frac1{1+a}$: $\ b(s)\le1+(d-1)s\le1+ds$.

## 5. The constant $K_0$: $\ \tau_d\le\ln d-1+K_0/d$ with $K_0\le3.46$

Stirling: $\frac{2\ln d!}{d}\le2\ln d-2+\frac{\ln(2\pi d)}{d}+\frac1{6d^2}$. For $\int\ln\mathcal E$ use (2.2).

*$s\le1/d$.* $1-ds\le(1-s)^d\le1-ds+\binom d2s^2$ gives $1-\frac{(d-1)s}{2}\le e_1\le1$, so $\mathcal E\le1+\frac{(d-1)s}4$ and $\int_0^{1/d}\ln\mathcal E\le\frac1{8d}$.

*$s\ge1/d$.* Let $\varepsilon=\frac{1-e^{-\lambda}}{\lambda}$. Since $(1-s)^d\le e^{-\lambda}$: $\varepsilon\le e_1\le\frac1\lambda$, so
$$\lambda\mathcal E\le\frac d{d-1}(1-\varepsilon)^2+\frac1\lambda\le\frac d{d-1}\Big[1-\frac1\lambda+\frac{2e^{-\lambda}}{\lambda}+\frac1{\lambda^2}\Big],\qquad
\ln\mathcal E\le-\ln\lambda+\ln\frac d{d-1}-\frac1\lambda+\frac{2e^{-\lambda}}\lambda+\frac1{\lambda^2}.$$
Integrating over $s\in[1/d,1]$ ($\lambda=ds$): $\int-\ln\lambda=-\ln d+1-\frac1d$; $\ \int\ln\frac d{d-1}\le\frac1d$; $\ \int-\frac1\lambda=-\frac{\ln d}d$; $\ \int\frac{2e^{-\lambda}}{\lambda}\le\frac{2E_1(1)}d\le\frac{0.44}d$; $\ \int\lambda^{-2}\le\frac1d$.

Total: $\int_0^1\ln\mathcal E\le-\ln d+1-\frac{\ln d}{d}+\frac{1.565}{d}$, and

$$\tau_d\le\ln d-1+\frac{\ln2\pi+1.565}{d}+\frac1{6d^2}\le\ln d-1+\frac{3.46}{d}\qquad(d\ge3).$$

Note the cancellation: $+\frac{\ln d}{d}$ from $2\ln d!/d$ against $-\frac{\ln d}d$ from $\ln\mathcal E$. This is the removal of the $\ln^2$ term.

## 6. The constants in $A_d$, $A_d^0$

Split at $s=1/d$ and use §4.

$$A_d\le\int_0^{1/d}\frac{2s^2}{36}ds+\int_{1/d}^1\frac{(1+ds)}{(d-2)(d-1)d(d+1)s^2}ds\le\frac1{54d^3}+\frac{1+\ln d}{(d-2)(d-1)(d+1)}\le\frac{(1+\ln d)(1+6/d)+1}{d^3}\quad(d\ge4).$$

$$A_d^0\le\int_0^{1/d}\frac{2s}{4}ds+\int_{1/d}^1\frac{6(1+ds)}{(d-1)d(d+1)(d+2)s^3}ds\le\frac1{4d^2}+\frac{9d}{(d-1)(d+1)(d+2)}\le\frac{11}{d^2}=:\frac{K_1}{d^2}.$$

## 7. Proof of Theorem 1

By (1.1), Proposition 2 for the rows $d=2k$, $2\le k\le m$, the bound $\ln 2$ for the last row, Lemma 7 and §5–6:

$$\ln\big(2^mm!\,H\big)\le\ln2+\sum_{k=2}^m\Big[n(\ln2k-1)+\frac{K_0n}{2k}+A_{2k}\big(d^3+4d^2+10nd\big)+A^0_{2k}\big(2d^2+3d+nd\big)\Big].$$

- $A_d(d^3+4d^2+10nd)\le\ln d+O(1)+O\big(\frac{n\ln d}{d^2}\big)$, and $\sum_d\frac{n\ln d}{d^2}=O(n)$; so these terms sum to $\sum_k\ln 2k+O(n)\le\ln(2^mm!)+O(n)$.
- $A_d^0(2d^2+3d+nd)\le O(1)+\frac{K_1n}{d}$.
- $\sum_{k\le m}\frac{(K_0+K_1)n}{2k}\le\frac{K_0+K_1}{2}\,n\ln n+O(n)$.
- $\sum_{k=1}^m n(\ln2k-1)=n\ln(2^mm!)-nm$.

Hence $\ln H\le n\ln(2^mm!)-nm+\frac{K_0+K_1}{2}n\ln n+O(n)$ (the $-\ln(2^mm!)$ on the left cancels the 4-cycle sum). With $\ln(2^mm!)=m\ln(2m)-m+\frac12\ln m+O(1)$, $2m=n-1$:

$$n\ln(2^mm!)-nm=\frac{n(n-1)}2\ln(n-1)-n(n-1)+\frac n2\ln n+O(n)=\frac{n^2}2(\ln n-2)+O(n).$$

So $\ln H(K_n)\le\frac{n^2}{2}(\ln n-2)+\frac{K_0+K_1}{2}n\ln n+O(n)$. $\blacksquare$

## 8. Where the argument stops

Conjecture B needs coefficient $-\frac34$; Theorem 1 gives $+\frac{K_0+K_1}2$. Per row of degree $d$ the conjectured truth is $n(\ln d-1)-\frac12\ln n+O(1)$, the bound is $n(\ln d-1)+\frac{(K_0+K_1)n}{d}+\ln d+O(1)$. The three losses:

1. **$K_0n/d$ per row** ($\approx 2.03\,n/d$ numerically). Comes from the inequality $\ln z\le\ln y+z/y-1$ with a predictor $Y$ depending on $N$ only, from $N,M\ge1$ effects at $\lambda=O(1)$, and from $\ln(2\pi)$ in Stirling. A better guess $q$ (e.g. excluding the 2-cycle image, which gains $\frac n{2d}$) lowers it, but any constant $>0$ here costs $\Theta(n\ln n)$.
2. **$+\ln d$ per row from the 4-cycle term**, against $-\frac12\ln n$ in the truth. Cauchy–Schwarz in Lemma 3 is essentially tight, so this is intrinsic to the scheme: an entropy bound over all permutations supported on $G$ cannot see that $\sigma$ is a single cycle (a factor $\approx 1/n$) nor the $\sqrt n$-type factors.
3. **$K_1n/d$ per row from $Q^0$**: the worst-case term $nd$ in Lemma 7 (pairs of "parallel" edges in a common cycle, which do occur in symmetric decompositions such as Walecki's). For a typical decomposition it should be $O(d^2)$, but nothing is known about typical decompositions.

Unproved statements used: none. Numerical values quoted as "numerically" are quadrature of the explicit integrals $\tau_d,A_d,A_d^0$ for $d\le1000$ and are not used in the proof. Proposition 2 was also checked by brute force on small regular graphs (Petersen, $K_4,K_6,K_7$, $K_{3,3}$, $K_{4,4}$, $2K_4$, two circulants): the bound holds in each.

*Remark.* Nothing in §2–3 uses Hamiltonicity beyond "no short cycles of $\sigma$". The analogous bound for Latin squares,
$\ln L_n\le n^2(\ln n-2)+O(n\ln n)$, is now proved in full in [`latin_squares.md`](latin_squares.md).
