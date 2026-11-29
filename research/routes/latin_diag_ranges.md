# Latin squares: the dense rows, and what the ranges of $d$ contribute to the coefficient of $n\ln n$

Notation. $L_n$ = number of Latin squares of order $n$; $X=(\sigma_1,\dots,\sigma_n)$ a uniform random Latin
square with rows $\sigma_i:C\to S$ (columns to symbols); $G_i=\sigma_i\cup\dots\cup\sigma_n$, a $d$-regular bipartite
graph, $d=n-i+1$, $k=n-d$; $p_d=\Pr[X_{11},\dots,X_{nn}\le d]$, so $\mathbb E\,\mathrm{pm}(G_i)=n!\,p_d$.
`[P]` = `writeup/latin_squares.tex`; `[A]` = Theorem A of `research/routes/latin_route_other.md`; `[B]` =
`research/routes/latin_route_bethe.md`. $B_k$ denotes a $\mathrm{Bin}(k,s)$ variable. $K_0^*<2.029$ and
$I(\theta)$ ($I(0.99)>0.2719$, $I(1)>0.2771$) are the constants of `[P]` and `[A]`.

## 0. Result

**The diagonal statement $p_d\le(d/n)^ne^{(1/2+o(1))n/d}$ is NOT proved, in any range of $d$ that matters, and the
coefficient $3/2$ is NOT proved.** What is proved here:

* **Theorem 1 (dense rows; elementary, valid for all $4\le d\le n$, no asymptotics, no Kwan–Sah–Sawhney).**
  $$H(\sigma_i\mid\sigma_1,\dots,\sigma_{i-1})\ \le\ n(\ln d-1)+\ln d-\tfrac12\ln n+29\,\frac nd .$$
  `[P]` and `[A]` have $\ln d$ in place of $\ln d-\frac12\ln n$. For $d\ge\varepsilon n$ the bound is
  $n(\ln d-1)+\frac12\ln n+O_\varepsilon(1)$, which is the conjectured truth up to the $O_\varepsilon(1)$.
* **Theorem 2 (coefficient).** For all fixed $\theta,\varepsilon\in(0,1)$,
  $\ln L_n\le n^2(\ln n-2)+\big(1+K_0^*-I(\theta)+\tfrac\varepsilon2\big)n\ln n+O_{\theta,\varepsilon}(n)$. With
  $\theta=0.99,\ \varepsilon=0.005$: **coefficient $<2.76$** (previously $3.26$), and
  $\limsup\frac{\ln L_n-n^2(\ln n-2)}{n\ln n}\le1+K_0^*-I(1)<2.752$. This uses `[A]` for the rows $d<\varepsilon n$ (and
  inherits its caveats: unrefereed, uses `[KSS]`, constants evaluated in floating point). Using only `[P]`
  for those rows the coefficient is $1+K_0^*+\frac\varepsilon2<3.03$.
* **Accounting (Section 4).** After Theorem 1 the dense rows cost exactly what they should ($\frac12$). The
  whole remaining gap $2.752-1.5=1.252$ is the constant in front of $n/d$ on the rows
  $n^{o(1)}\le d\le n^{1-o(1)}$ ($K_0^*-I(1)\approx1.752$ instead of $\frac12$).
* **Section 6**: what is known about $p_d$ itself; an exact identity for the comparison with uniform Latin
  rectangles (the square/rectangle ratio is a covariance, and is $\ge1$ in all computed cases); why the
  comparison route cannot give anything in its present form; updated conditional statement:
  the diagonal statement for $d\ge n^a$ gives coefficient $\frac32+1.252\,a$ (was $\frac32+1.53\,a$).

Theorem 1 bounds $H(\sigma_i\mid\sigma_{<i})$ directly. It bounds neither $\mathbb E\ln\mathrm{pm}(G_i)$ nor
$\ln\mathbb E\,\mathrm{pm}(G_i)=\ln(n!p_d)$ (Section 6.1); it says nothing about $p_d$.

The folder's statement that the loss "$\ln d$ versus $\frac12\ln d$ belongs to the guessing rule, not to the
estimates" (`research/latin_coefficient.md`) is not correct: the rule $q\propto1/M_w$ of `[P]` is kept
unchanged here, and only the estimate of $\mathbb E\ln Z$ is changed (a predictor $N/|U|$ instead of $N/b$).

## 1. The row bound

Setting of `[P]`, Proposition "row bound". $G$ is a $d$-regular bipartite graph on $C\cup S$, $|C|=|S|=n$,
$\sigma$ a perfect matching of $G$, $\pi=\sigma^{-1}$, $x\sim w$ means adjacency. For $u\in C$ let $w_0=\sigma(u)$,
$W=N(u)\setminus\{w_0\}$ and
$$c_0(u)=\#\{w'\in W:\pi(w')\sim w_0\},\qquad c_w(u)=\#\{w'\in W\setminus\{w\}:\pi(w')\sim w\}\ (w\in W),$$
$$Q^0(G,\sigma)=\sum_uc_0(u),\qquad Q(G,\sigma)=\sum_u\sum_{w\in W}c_w(u)$$
(the same $Q,Q^0$ as in `[P]`). For $s\in(0,1)$ and $d\ge4$:
$$e_r=\mathbb E\frac1{r+B_{d-r}}\ (r=1,2,3),\qquad\kappa=\mathbb E\frac1{(2+B_{d-3})^2(3+B_{d-3})^2},\qquad\kappa_0=\mathbb E\frac1{(1+B_{d-2})^2(2+B_{d-2})^2},$$
$$\Phi(s)=1+e_1\big[1-e_1+s(n-2d+1)e_1\big]+(1-e_1)\big[1-2e_2+s(n-2d+2)e_2\big],$$
$$a_0(s)=s\big[e_1(e_1-e_2)+s(1-s)(n-d)\kappa_0\big],\qquad a(s)=s^2\big[e_2(e_2-e_3)+s(1-s)(n-d)\kappa\big].$$

**Proposition 1 (row bound with the predictor $N/|U|$).** Let $(P,G,\sigma)$ be jointly distributed, $G$ a function
of $P$, $G$ a $d$-regular bipartite graph on $n+n$ vertices, $4\le d\le n$, $\sigma$ a perfect matching of $G$. Then
$$H(\sigma\mid P)\ \le\ \frac{2n}d\ln d!-\ln n!+n\int_0^1\ln\Big(\Phi(s)+a_0(s)\frac{\mathbb E\,Q^0(G,\sigma)}n+a(s)\frac{\mathbb E\,Q(G,\sigma)}n\Big)ds .$$

For $G=K_{n,n}$ the first inequality in the proof ((1.3) below, before the covariance bounds) is an equality:
it gives $\ln n!$.

**Theorem 1.** For a uniform random Latin square and $4\le d\le n$, $d=n-i+1$:
$$H(\sigma_i\mid\sigma_1,\dots,\sigma_{i-1})\le n(\ln d-1)+\ln d-\tfrac12\ln n+29\,\frac nd .$$

### 1.1 Three lemmas

**Lemma 2 (identities for binomial inverse moments).** (i) $(d-1)s\,e_2=1-e_1$ and $(d-2)s\,e_3=1-2e_2$;
$e_1=\frac{1-(1-s)^d}{ds}$.
(ii) $0\le e_1-e_2\le\frac{1-s}{(d-1)d\,s^2}$ and $0\le e_2-e_3\le\frac{1-s}{(d-2)(d-1)s^2}$.
(iii) $\kappa\le\min\big(\frac1{36},\frac1{(d-2)(d-1)d(d+1)s^4}\big)$, $\kappa_0\le\min\big(\frac14,\frac6{(d-1)d(d+1)(d+2)s^4}\big)$, and
$\kappa_3:=\mathbb E\frac1{(3+B_{d-4})^2(4+B_{d-4})^2}\le\kappa\le\kappa_0$.

*Proof.* (i) $\mathbb E[B_kg(B_k)]=ks\,\mathbb E\,g(1+B_{k-1})$; apply it to $g(j)=\frac1{1+j}$, $k=d-1$ (left side
$=1-e_1$) and to $g(j)=\frac1{2+j}$, $k=d-2$ (left side $=1-2e_2$). The formula for $e_1$ is the binomial theorem.
(ii) Write $B_{d-1}=B_{d-2}+\xi$ with $\xi$ an independent Bernoulli$(s)$: $\frac1{1+B+\xi}-\frac1{2+B}=\frac{1-\xi}{(1+B)(2+B)}$, so
$e_1-e_2=(1-s)\,\mathbb E\frac1{(1+B_{d-2})(2+B_{d-2})}=(1-s)\frac{\Pr[B_d\ge2]}{(d-1)d\,s^2}$ (shift the summation index by $2$).
In the same way $e_2-e_3=(1-s)\,\mathbb E\frac1{(2+B_{d-3})(3+B_{d-3})}\le(1-s)\,\mathbb E\frac1{(1+B_{d-3})(2+B_{d-3})}\le\frac{1-s}{(d-2)(d-1)s^2}$.
(iii) The two bounds are `[P]`, eq. (kappa) (from $(j+2)(j+3)\ge(j+1)(j+4)$, $(j+3)(j+4)\le6(j+1)(j+2)$ and
$\mathbb E\prod_{i\le4}\frac1{B_k+i}\le\frac1{(k+1)\cdots(k+4)s^4}$). Monotonicity: with $f(j)=\frac1{(2+j)^2(3+j)^2}$ decreasing and
$B_{d-3}=B_{d-4}+\xi\le B_{d-4}+1$, $\kappa=\mathbb Ef(B_{d-3})\ge\mathbb Ef(B_{d-4}+1)=\kappa_3$; the same argument with
$g(j)=\frac1{(1+j)^2(2+j)^2}$ gives $\kappa_0=\mathbb Eg(B_{d-2})\ge\mathbb Eg(B_{d-3}+1)=\kappa$. $\square$

**Lemma 3 (covariance, unequal lengths).** Let $(\xi_i)$ be i.i.d. Bernoulli$(s)$, $I_1,I_2$ index sets with
$|I_j|=k_j$, $|I_1\cap I_2|=c$, $S_j=\sum_{i\in I_j}\xi_i$, $f_j:\{0,..,k_j\}\to\mathbb R$, $\Delta f(j)=f(j+1)-f(j)$. Then
$$\big|\mathbb Ef_1(S_1)f_2(S_2)-\mathbb Ef_1(B_{k_1})\,\mathbb Ef_2(B_{k_2})\big|\le c\,s(1-s)\sqrt{\mathbb E\,\Delta f_1(B_{k_1-1})^2\ \mathbb E\,\Delta f_2(B_{k_2-1})^2}.$$

*Proof.* Word for word the proof of `[P]`, Lemma "covariance" (there $k_1=k_2$). Let $I_1\cap I_2=\{1..c\}$, $\xi'_i$
independent copies, $S_2^{(j)}$ = $S_2$ with $\xi_1..\xi_j$ replaced by $\xi_1'..\xi'_j$. $S_2^{(c)}$ is independent of $S_1$
and is a $B_{k_2}$, so the left side is $|\sum_{j=1}^c\mathbb E[f_1(S_1)(f_2(S_2^{(j-1)})-f_2(S_2^{(j)}))]|$. For fixed $j$,
$S_1=S_1'+\xi_j$, $S_2^{(j-1)}=T+\xi_j$, $S_2^{(j)}=T+\xi'_j$ with $(S_1',T)$ independent of $(\xi_j,\xi_j')$, $S_1'\sim B_{k_1-1}$,
$T\sim B_{k_2-1}$. Then $f_2(T+\xi_j)-f_2(T+\xi_j')=(\xi_j-\xi_j')\Delta f_2(T)$, $f_1(S_1)=f_1(S_1')+\xi_j\Delta f_1(S_1')$,
$\mathbb E[\xi_j-\xi_j']=0$, $\mathbb E[(\xi_j-\xi'_j)\xi_j]=s(1-s)$: the $j$-th term is $s(1-s)\mathbb E[\Delta f_1(S_1')\Delta f_2(T)]$;
Cauchy–Schwarz. $\square$

**Lemma 4 (`[P]`, Lemma "exchangeability").** For a uniform random Latin square and $3\le d\le n$:
$\mathbb E\,Q(G_i,\sigma_i)\le d^3+d^2$; and $Q^0(G,\sigma)\le n(d-1)$ always.

*Proof (reproduced).* $Q^0\le n(d-1)$: it counts pairs $(u,w')$, $w'\in W$. For $Q$: given the unordered set
$\mathcal D$ of rows, $\sigma_i$ is a uniform element $M^*$ of $\mathcal D$ and $G_i$ is $M^*$ plus a uniform
$(d-1)$-subset of the other rows, so a set of edges lying in exactly $j$ rows other than $M$ is in $G_i$, and
$M^*=M$, with probability $\frac1n\frac{(d-1)_j}{(n-1)_j}\le\frac1n(\frac dn)^j$. A triple counted by $Q$ is an edge $(y,w')$ of
$\sigma$ ($y=\pi(w')$), a column $u\ne y$ and a symbol $w\ne w'$, $w\ne\sigma(u)$, with $e_1=uw'$, $e_3=yw$, $e_4=uw$ in $G$.
None of the three is in $\sigma$; $e_4$ meets $e_1$ and $e_3$, so it is in a different row from each. Fix
$M\in\mathcal D$ and $(y,w')\in M$ ($n^2$ choices). Either the three edges lie in three rows ($\le n^2$ pairs
$(u,w)$), or $e_1,e_3$ lie in one row $M'$ and $e_4$ in another (then $w=M'(y)$ is determined by $u$: $\le n$
pairs). So $\mathbb E\,Q\le n^2[n^2\frac1n(\frac dn)^3+n\frac1n(\frac dn)^2]=d^3+d^2$. $\square$

### 1.2 Proof of Proposition 1

*Step 1 (the rule of `[P]`, unchanged).* Let $(t_c)_{c\in C}$ be i.i.d. uniform on $[0,1]$, independent of
$(P,G,\sigma)$; reveal $\sigma(c)$ in increasing order of $t_c$. For $u\in C$ let $U=\{c:t_c\ge t_u\}$, $R=C\setminus U$,
$$A=N(u)\setminus\sigma(R),\quad M_w=|N(w)\cap U|,\quad N=|A|,\quad T=|U|,\quad Z=\sum_{w\in A}\frac1{M_w},\quad q(w)=\frac{1/M_w}Z\ (w\in A).$$
$q$ is a probability distribution on $A$, a function of $(G,t,\sigma|_R)$, and $\sigma(u)\in A$, $M_w\ge1$ on $A$. By the
chain rule and Gibbs' inequality ($H(Y\mid\mathcal F)\le\mathbb E[-\ln q(Y)]$ for any $\mathcal F$-measurable
distribution $q$),
$$H(\sigma\mid P)=\sum_uH\big(\sigma(u)\mid P,t,\sigma|_R\big)\le\mathbb E\sum_u\big(\ln M_{\sigma(u)}+\ln Z_u\big).\tag{1.1}$$
Fix $(G,\sigma)$ and $u$ and condition on $t_u=1-s$; $s$ is uniform on $(0,1)$ and
$\xi_x=\mathbf 1[x\in U]$, $x\ne u$, are i.i.d. Bernoulli$(s)$. With $\xi_u:=1$:
$$M_w=1+\!\!\sum_{x\in N(w)\setminus u}\!\!\xi_x\ (w\in N(u)),\quad N=1+\sum_{w\in W}\xi_{\pi(w)},\quad T=1+\sum_{x\ne u}\xi_x,\quad w\in A\iff\xi_{\pi(w)}=1 .$$
$M_{w_0}-1$ and $N-1$ are sums of $d-1$ distinct $\xi_x$, $T-1$ of $n-1$: with $\beta_k(s):=\mathbb E\ln(1+B_{k-1})$,
$\mathbb E\ln M_{w_0}=\mathbb E\ln N=\beta_d(s)$, $\mathbb E\ln T=\beta_n(s)$, and $\int_0^1\beta_k\,ds=\frac{\ln k!}k$ (because
$\int_0^1\Pr[B_{k-1}=j]ds=\frac1k$).

*Step 2 (new predictor).* Write $\ln Z=\ln N-\ln T+\ln\frac{ZT}N$. For fixed $s$, by Jensen's inequality for the
average over $(G,\sigma)$, over $u$ uniform in $C$ and over $\xi$,
$$\frac1n\sum_u\mathbb E\ln Z_u\le\beta_d(s)-\beta_n(s)+\ln\Xi(s),\qquad\Xi(s):=\frac1n\sum_u\mathbb E\Big[\frac{Z_uT_u}{N_u}\Big].\tag{1.2}$$
Integrating over $s$, (1.1) becomes
$$H(\sigma\mid P)\le\frac{2n}d\ln d!-\ln n!+n\int_0^1\ln\Xi(s)\,ds.\tag{1.3}$$
(For $K_{n,n}$: $M_w=T=N$ for all $w\in A$, so $Z=1$, $\Xi=1$ and (1.3) reads $H\le\ln n!$.)

*Step 3 (an identity).* For $w\in N(u)$ let $T'_w=\sum_{x\notin N(w)}\xi_x$; then $T=M_w+T'_w$ and $T'_w$ is independent of
$M_w$. Hence $ZT=\sum_{w\in A}\frac{M_w+T'_w}{M_w}=N+\sum_{w\in A}\frac{T'_w}{M_w}$ and
$$\frac{ZT}N=1+\frac{T'_{w_0}}{N\,M_{w_0}}+\sum_{w\in W}\xi_{\pi(w)}\frac{T'_w}{N\,M_w}.\tag{1.4}$$

*Step 4 (the terms $w\in W$).* $\mathbb E[\xi_{\pi(w)}\frac{T'_w}{NM_w}]=s\,\mathbb E[\frac{T'_w}{NM_w}\mid\xi_{\pi(w)}=1]$. Given $\xi_{\pi(w)}=1$,
$$N=2+\!\!\sum_{x\in\pi(W\setminus w)}\!\!\xi_x,\qquad M_w=2+\!\!\sum_{x\in N(w)\setminus\{u,\pi(w)\}}\!\!\xi_x,\qquad T'_w=\sum_{x\in C\setminus N(w)}\xi_x ,$$
all three in terms of the variables $\xi_x$, $x\ne u,\pi(w)$, which are still i.i.d. The index sets of $N$ and $M_w$
have $d-2$ elements each and share $c=c_w$ of them. The index set of $T'_w$ ($n-d$ elements) is disjoint from that
of $M_w$; it consists of ${\rm II}:=\pi(W\setminus w)\setminus N(w)$ ($d-2-c$ elements, in the index set of $N$) and of
${\rm IV}$ ($n-2d+2+c$ elements, outside both). So
$$\mathbb E\Big[\frac{T'_w}{NM_w}\Big]=s\,(n-2d+2+c)\,\mathbb E\frac1{NM_w}+\sum_{x\in{\rm II}}s\,\mathbb E\Big[\frac1{NM_w}\,\Big|\,\xi_x=1\Big].$$
Lemma 3 with $k_1=k_2=d-2$, $f_1=f_2=\frac1{2+\cdot}$: $\mathbb E\frac1{NM_w}\le e_2^2+c\,s(1-s)\kappa$. Given $\xi_x=1$ ($x\in{\rm II}$),
$N=3+$ (a sum of $d-3$ variables sharing $c$ with $M_w$); Lemma 3 with $k_1=d-3$, $f_1=\frac1{3+\cdot}$, $k_2=d-2$,
$f_2=\frac1{2+\cdot}$ and Lemma 2(iii): $\mathbb E[\frac1{NM_w}\mid\xi_x=1]\le e_3e_2+c\,s(1-s)\sqrt{\kappa_3\kappa}\le e_3e_2+c\,s(1-s)\kappa$.
Both prefactors are $\ge0$. Using $(d-2)s\,e_3=1-2e_2$,
$$\mathbb E\Big[\frac{T'_w}{NM_w}\Big|\xi_{\pi(w)}=1\Big]\le e_2\big[s(n-2d+2)e_2+1-2e_2\big]+c_w\,s\big[e_2(e_2-e_3)+s(1-s)(n-d)\kappa\big].$$

*Step 5 (the term $w_0$).* $N=1+\sum_{x\in\pi(W)}\xi_x$ and $M_{w_0}=1+\sum_{x\in N(w_0)\setminus u}\xi_x$: $d-1$ variables each, sharing
$c_0$; $T'_{w_0}$ has $d-1-c_0$ variables in the index set of $N$ and $n-2d+1+c_0$ outside. Lemma 3 with
$f_1=f_2=\frac1{1+\cdot}$ ($k=d-1$), and with $k_1=d-2$, $f_1=\frac1{2+\cdot}$, $k_2=d-1$, $f_2=\frac1{1+\cdot}$, and $\sqrt{\kappa\kappa_0}\le\kappa_0$,
$(d-1)s\,e_2=1-e_1$:
$$\mathbb E\Big[\frac{T'_{w_0}}{NM_{w_0}}\Big]\le e_1\big[s(n-2d+1)e_1+1-e_1\big]+c_0\,s\big[e_1(e_1-e_2)+s(1-s)(n-d)\kappa_0\big].$$

*Step 6.* Summing (1.4) over $w$ (again $(d-1)s\,e_2=1-e_1$): $\mathbb E_\xi[\frac{Z_uT_u}{N_u}]\le\Phi(s)+c_0(u)\,a_0(s)+\big(\sum_{w\in W}c_w(u)\big)a(s)$,
with $a_0,a\ge0$ by Lemma 2(ii). Average over $u$ and $(G,\sigma)$ and insert in (1.3). $\square$

### 1.3 Proof of Theorem 1

By Proposition 1 with $P=(\sigma_1..\sigma_{i-1})$ and Lemma 4,
$H(\sigma_i\mid\sigma_{<i})\le\frac{2n}d\ln d!-\ln n!+n\int_0^1\ln\Psi\,ds$, $\Psi:=\Phi+(d-1)a_0+\frac{d^3+d^2}n\,a$.
Put $m=ds$, $\rho=n/d\ge1$, $\delta=d/n$.

**Lemma 5.** For $4\le d\le n$: (a) $\Psi(s)\le\rho\,(3+m)^3$ for all $s\in(0,1)$; (b) if $m\ge2$,
$\Psi(s)\le\rho\big[1-\frac{1-\delta}m+\frac{11}{m^2}+\frac{11}d\big]$.

*Proof.* (a) $e_1\le1$, $e_2\le\frac12$, $e_1-e_2\le1$, $e_2(e_2-e_3)\le\frac14$, $\kappa\le\frac1{36}$, $\kappa_0\le\frac14$, $sn=m\rho$:
$\Phi\le1+\frac14+sn+1+\frac{sn}2\le3+2m\rho$; $(d-1)a_0\le m(1+\frac{sn}4)$; $\frac{d^3+d^2}n a\le\frac{2d^3s^2}n(\frac14+\frac{sn}{36})=\frac{m^2}{2\rho}+\frac{m^3}{18}$.
The sum is $\le\rho(3+3m+m^2+m^3)\le\rho(3+m)^3$.

(b) Let $\mathcal E=e_1^2+(1-e_1)e_2$. Using $s(d-1)(1-e_1)e_2=(1-e_1)^2$ and $n-2d+1=(n-d)-(d-1)$,
$n-2d+2=(n-d)-(d-2)$, a direct expansion gives
$$\Phi=1+2e_1-2e_1^2-(2-s)(1-e_1)e_2-(d-1)s\,e_1^2+s(n-d)\,\mathcal E .$$
Bounds, all for $m\ge2$, from $\frac{1-e^{-m}}m\le e_1\le\frac1m\le\frac12$, $e_2=\frac{(1-e_1)}{(d-1)s}$ and $2e^{-m}\le\frac1m$:
$2e_1-2e_1^2\le\frac2m$; $(1-e_1)e_2\ge\frac{(1-1/m)^2}m\ge\frac1m-\frac2{m^2}$, so $(2-s)(1-e_1)e_2\ge\frac2m-\frac1d-\frac4{m^2}$;
$(d-1)s\,e_1^2\ge\frac{m-s}{m^2}(1-2e^{-m})\ge\frac1m-\frac1{md}-\frac1{m^2}$;
$\mathcal E\le\frac1{m^2}+\frac1m\frac d{d-1}\big[(1-\frac1m)^2+\frac{2e^{-m}}m\big]\le\frac1m\big[1-\frac1m+\frac2{m^2}+\frac1{d-1}\big]$
(the bracket $(1-\frac1m)^2+\frac{2e^{-m}}m$ is $\le1$). With $s(n-d)=m(\rho-1)$:
$$\Phi\le(\rho-1)\Big[1-\frac1m+\frac2{m^2}+\frac1{d-1}\Big]+1-\frac1m+\frac5{m^2}+\frac1d+\frac1{md}\le\rho\Big[1-\frac1m+\frac5{m^2}+\frac3d\Big].$$
By Lemma 2(ii),(iii) and $e_1\le\frac1m$: $(d-1)a_0\le\frac1{m^2}+\frac{6(n-d)}{d(d+1)(d+2)s^2}\le\frac{6\rho}{m^2}$. By Lemma 2 and $e_2\le\frac1{(d-1)s}$:
$$\frac{d^3+d^2}n\,a\le\frac{(1-s)}s\cdot\frac d{n(d-1)(d-2)}\Big[\frac{d(d+1)}{d-1}+n-d\Big]\le\frac{1-s}m\Big(1+\frac3n\Big)\frac{d^2}{(d-1)(d-2)}\le\frac1m+\frac8d,$$
since $\frac{d(d+1)}{d-1}-d\le3$, $\frac{d^2}{(d-1)(d-2)}\le1+\frac7d$, $(1+\frac3d)(1+\frac7d)\le1+\frac{16}d$ for $d\ge4$, and $m\ge2$. Add the three
bounds and use $\frac1m=\rho\frac\delta m$, $\frac8d\le\frac{8\rho}d$. $\square$

*End of the proof.* By Lemma 5 and $\ln(1+x)\le x$:
$\int_0^{2/d}\ln\Psi\le\frac2d(\ln\rho+3\ln5)$ and
$\int_{2/d}^1\ln\Psi\le(1-\frac2d)\ln\rho-\frac{1-\delta}d\ln\frac d2+\frac{11}{2d}+\frac{11}d$. Hence
$$\int_0^1\ln\Psi\,ds\le\ln\frac nd-\Big(\frac1d-\frac1n\Big)\ln d+\frac{27}d .\tag{1.5}$$
With $\ln d!\le d\ln d-d+\frac12\ln(2\pi d)+\frac1{12d}$ and $\ln n!\ge n\ln n-n+\frac12\ln(2\pi n)$:
$$\frac{2n}d\ln d!-\ln n!+n\ln\frac nd-\Big(\frac nd-1\Big)\ln d+\frac{27n}d\le n(\ln d-1)+\ln d-\tfrac12\ln(2\pi n)+\frac nd\Big(\ln2\pi+27+\frac1{6d}\Big).\qquad\square$$

*Where the gain is.* With $v=\frac{1-s}{sd}$: the truth for the rule $q\propto1/M_w$ on a dense "random-like" graph is
$\mathbb E\ln Z\approx-\frac12\mathrm{Var}Z\approx-\frac{1-\delta}2v$, because $Z\approx N/\overline M$ and the average $\overline M$ of the $M_w$
follows $\delta|U|$, which is correlated with $N$. `[P]`'s predictor $N/b$ gives $-\frac v2+\delta v$ (the $4$-cycle term
is paid in full); the predictor $N/|U|$ gives $-\frac v2+\frac\delta2v$, since $-\mathbb E\ln|U|$ returns $\frac\delta2v$. Integrated over $s$ and
multiplied by $n$, $\delta v$ is $\ln d$ and $\frac\delta2v$ is $\frac12\ln d$.

## 2. Theorem 2: the coefficient

**Theorem 2.** For fixed $\theta,\varepsilon\in(0,1)$:
$\ln L_n\le n^2(\ln n-2)+\big(1+K_0^*-I(\theta)+\frac\varepsilon2\big)n\ln n+O_{\theta,\varepsilon}(n)$.

*Proof.* $\ln L_n=\sum_iH(\sigma_i\mid\sigma_{<i})$. Rows with $d\ge\varepsilon n$ (and $n\ge4/\varepsilon$): Theorem 1; since $\ln d\le\ln n$,
$\sum_{d\ge\varepsilon n}(\ln d-\frac12\ln n)\le\frac{1-\varepsilon}2n\ln n+\ln n$ and $\sum_{d\ge\varepsilon n}\frac{29n}d\le29n(1+\ln\frac1\varepsilon)$.
Rows with $d_0(\theta)\le d<\varepsilon n$: the row bound proved in `[A]`, §2.4, for large $n$,
$H(\sigma_i\mid\sigma_{<i})\le n(\ln d-1)+(K_0^*-I(\theta))\frac nd+\ln d+O_\theta(1+\frac n{d^2})$; the sum of the last three terms is
$\le(K_0^*-I(\theta))\,n\ln n+\varepsilon n\ln n+O_\theta(n)$. Rows with $d<d_0(\theta)$: $n(\ln d-1)+O_\theta(n)$ each (`[P]`), $O_\theta(1)$ rows.
Finally $\sum_{d\le n}n(\ln d-1)=n^2(\ln n-2)+\frac12n\ln n+O(n)$. Total coefficient:
$\frac12+(K_0^*-I(\theta))+\varepsilon+\frac{1-\varepsilon}2$. $\square$

Numbers: $K_0^*<2.029$, $I(0.99)>0.2719$: $1+2.029-0.2719+0.0025=2.7596<2.76$. Letting $\varepsilon\to0$, $\theta\to1$:
$\limsup\le1+K_0^*-I(1)<2.752$. (Both constants are the folder's floating-point evaluations.) With the row
bound of `[P]`, Theorem 1 of `[P]` for $d<\varepsilon n$ instead of `[A]`: $1+K_0^*+\frac\varepsilon2<3.03$; without `[KSS]`:
$1+K_0^*+K_1^*+\frac\varepsilon2<4.36$ (Theorem 1 itself does not use `[KSS]`).

**Remark (not proved).** Inserting the predictor $N/|U|$ into the full analysis of `[P]`/`[A]` should give, for
all $d$, $n(\ln d-1)+(K_0^*-I(\theta))\frac nd+\ln d-\frac12\ln n+O(1+n/d^2)$, which would remove the $\varepsilon$; this was not carried out,
it does not change the $\limsup$. The same predictor should halve the corresponding term for
$1$-factorizations of $K_N$ (`[P]`, Theorem "1-factorizations"); not checked.

## 3. A weaker remark that needs nothing new

Brégman alone gives $H(\sigma_i\mid\sigma_{<i})\le\frac nd\ln d!=n(\ln d-1)+\frac n{2d}\ln(2\pi d)+O(\frac n{d^2})$, i.e. $\frac n{2d}\ln n$ on dense
rows, which is smaller than the $\ln d$ of `[P]`/`[A]` when $d>n/2$. Taking the minimum row by row already lowers
$3.26$ by $\int_{1/2}^1(1-\frac1{2x})dx=\frac{1-\ln2}2=0.153$. Theorem 1 supersedes this ($0.5$ instead of $0.153$).

## 4. Which range of $d$ contributes what

Per row, beyond $n(\ln d-1)$ (whose sum gives $n^2(\ln n-2)+\frac12n\ln n$):

| rows | conjectured truth | proved before | proved now | contribution to the coefficient: truth / before / now |
|---|---|---|---|---|
| $d\ge\varepsilon n$ (dense) | $\frac12\ln n+O_\varepsilon(1)$ | $\ln d+O_\varepsilon(1)$ (`[P]`); $\frac n{2d}\ln n$ (Brégman) | $\ln d-\frac12\ln n+\frac{29n}d$ (Thm 1) | $\frac12$ / $1$ / $\frac12$ |
| $n^{o(1)}\le d\le n^{1-o(1)}$ | $\frac n{2d}$ | $(K_0^*-I(\theta))\frac nd$, $K_0^*-I(1)\approx1.752$ (`[A]`) | same | $\frac12$ / $1.752$ / $1.752$ |
| $d\le n^{o(1)}$ | $O(n/d)$ | $O(n/d)$ | same | $0$ / $0$ / $0$ |

Sums: truth $\frac12+\frac12+\frac12=\frac32$; before $\frac12+1+1.752=3.252$; now $\frac12+\frac12+1.752=2.752$.
More precisely, a bound $\alpha\frac nd$ valid on $n^{a_1}\le d\le n^{a_2}$ contributes $(a_2-a_1)\alpha$, and the
$\ln$-term only matters on $d=\Theta(n)$. Consequences:

* The dense range is closed as far as the coefficient is concerned. No statement about $p_d$ or about rows with
  $k=n-d=o(n)$ can lower the coefficient: those rows contribute $o(n\ln n)$ in every bound (Section 6.2).
* All of the remaining excess $1.252$ is on the rows $n^{o(1)}\le d\le n^{1-o(1)}$, where it is the constant of $n/d$.
  In the language of `[A]`, §5: the losses at scale $\lambda=ds=O(1)$ ($K_0^*-1-I(1)\approx0.75$) and at scale $\lambda\sim d$
  ($\frac12$); the third loss of that list (the $4$-cycle term, $\frac12$) is what Theorem 1 removes.
* **Conditional statement, updated** (`[B]`, Prop. 6.1 with Theorem 1 and `[A]`): if for some $0<a<1$ and all
  $n^a\le d\le n$, $\ln(n!p_d)\le n(\ln d-1)+\alpha\frac nd+\beta\ln n+\gamma_{n,d}$ with $\sum_d\gamma_{n,d}=o(n\ln n)$, then the coefficient is at most
  $\frac12+a\,(K_0^*-I(1))+(1-a)\alpha+\min(\beta,\frac12)+o(1)$ (on each dense row use the better of the hypothesis and
  Theorem 1; the two differ only in the $\ln$-term there). For $(\alpha,\beta)=(\frac12,\frac12)$: $\frac32+1.252\,a$. The $\beta$ of the
  hypothesis is now irrelevant: only $\alpha$ on $d\le n^{1-o(1)}$ matters.

## 5. Exact and numerical checks (scripts `chk.py`, `latin56.py`, `asym.py`, `grid.py`, `rk.py`; all small)

1. **Chain of Proposition 1 on fixed graphs**, $\sigma$ uniform over the perfect matchings (so $H=\ln\mathrm{pm}$), all
   expectations over $\xi$ by full enumeration, $s$-integral by 120-point Gauss–Legendre. Columns:
   $\ln\mathrm{pm}$ $\le$ (1.1) $\le$ (1.3) $\le$ Proposition 1; and Brégman for comparison.

   | graph | $n,d$ | $\ln\mathrm{pm}$ | (1.1) | (1.3) | Prop. 1 | Brégman |
   |---|---|---|---|---|---|---|
   | $K_{5,5}$ | 5,5 | 4.7875 | 4.7875 | 4.7875 | 4.7875 | 4.7875 |
   | $K_{5,5}-$PM | 5,4 | 3.7842 | 3.8761 | 3.9111 | 3.9373 | 3.9726 |
   | $K_{6,6}-$PM | 6,5 | 5.5797 | 5.6551 | 5.6858 | 5.7182 | 5.7450 |
   | circulant $\mathbb Z_6$, $\{0,1,2,3\}$ | 6,4 | 4.3820 | 4.5924 | 4.6745 | 4.7112 | 4.7671 |
   | circulant $\mathbb Z_6$, $\{0,1,3,4\}$ | 6,4 | 4.3820 | 4.6054 | 4.6915 | 4.7312 | 4.7671 |
   | circulant $\mathbb Z_7$, $\{0,1,2,4\}$ | 7,4 | 4.9698 | 5.2974 | 5.4210 | 5.4604 | 5.5616 |
   | circulant $\mathbb Z_7$, $\{0,1,2,3,5\}$ | 7,5 | 6.3613 | 6.5336 | 6.6037 | 6.6537 | 6.7025 |
   | $2K_{4,4}$ | 8,4 | 6.3561 | 6.3561 | 6.7050 | 6.7480 | 6.3561 |

   Also checked pointwise in $s$: $\Xi(s)\le\Phi+a_0\mathbb EQ^0/n+a\,\mathbb EQ/n$ (Steps 4–6), in all nine cases (incl. $K_{4,4}$).
   ($2K_{4,4}$ shows that the bound is not uniformly better than Brégman: there $Q$ is twice the random-like value.)
2. **All Latin squares of order 5 and 6** (uniform square = uniform reduced square with uniformly permuted rows
   and columns; 56 and 9408 reduced squares). $\mathbb E\ln\mathrm{pm}(G_i)$ $\le$ Proposition 1 with the exact $\mathbb EQ,\mathbb EQ^0$ $\le$ Proposition 1
   with the bounds of Lemma 4:

   | $n,d$ | $\mathbb EQ$ ($\le d^3+d^2$) | $\mathbb EQ^0$ ($\le n(d-1)$) | $\mathbb E\ln\mathrm{pm}$ | Prop. 1, exact moments | Prop. 1, Lemma 4 | Brégman |
   |---|---|---|---|---|---|---|
   | 5,4 | 19.286 (80) | 10.714 (15) | 3.7842 | 3.9332 | 4.2309 | 3.9726 |
   | 5,5 | 60 (150) | 20 (20) | 4.7875 | 4.7875 | 4.9773 | 4.7875 |
   | 6,4 | 16.898 (80) | 10.653 (18) | 4.3861 | 4.7197 | 5.1040 | 4.7671 |
   | 6,5 | 52.898 (150) | 19.102 (24) | 5.5797 | 5.7195 | 6.0081 | 5.7450 |
   | 6,6 | 120 (252) | 30 (30) | 6.5793 | 6.5793 | 6.7741 | 6.5793 |

   (Lemma 4 is wasteful for such small $n$; it is sharp to first order for large $n$. The theory only
   guarantees $H(\sigma_i\mid\sigma_{<i})\le$ Prop. 1; the table shows that here even $\mathbb E\ln\mathrm{pm}(G_i)\ge H$ is below it.)
3. **Lemma 5 and (1.5)**, floating point. Lemma 5(a),(b) on a grid of $(n,d,s)$, $n\le3000$: no violation, largest
   ratio $\Psi/\text{bound (b)}=0.996$. Lemma 2 and the rewritten form of $\Phi$: checked. The quantity
   $d\cdot\big(\int_0^1\ln\Psi-\ln\frac nd+(\frac1d-\frac1n)\ln d\big)$ ((1.5) says $\le27$) lies in $[0,1.5]$ for $n=200,1000,4000$,
   $d/n\in[0.02,1]$. The row bound of Theorem 1 before simplification, minus $n(\ln d-1)+\frac12\ln n$:

   | $d/n$ | 1 | 0.75 | 0.5 | 0.25 | 0.1 |
   |---|---|---|---|---|---|
   | $n=1000$ | 0.94 | 2.02 | 4.15 | 10.45 | 28.8 |
   | $n=4000$ | 0.92 | 2.02 | 4.18 | 10.59 | 29.7 |

   Bounded in $n$ for fixed $d/n$, as Theorem 1 states (for `[P]` the same difference grows like $\frac12\ln n$).

## 6. The diagonal probability $p_d$ itself

### 6.1 What is proved about $p_d$

Let $\tilde p_d:=\exp(\mathbb E\ln\mathrm{pm}(G_i))/n!\le p_d$ (Jensen). The chain of `[B]`, (1.1) is
$L_n\le\prod_dn!\,\tilde p_d\le\prod_dn!\,p_d$. With $B_d(n)=d^n(\frac{d-1}d)^{(d-1)n}$:

* (Schrijver/Gurvits and Brégman, deterministic) $\frac{B_d(n)}{n!}\le\tilde p_d\le p_d\le\frac{(d!)^{n/d}}{n!}$, i.e.
  $(\frac dn)^n\frac{e^{n/(2d)+O(n/d^2)}}{\sqrt{2\pi n}}\le p_d\le(\frac dn)^n\frac{(2\pi d)^{n/(2d)}e^{O(n/d^2)}}{\sqrt{2\pi n}}$.
* Nothing better is proved for $p_d$ (annealed). For $d=\delta n$ the two sides differ by the factor $n^{1/(2\delta)}$, and the
  heuristic value $(\frac dn)^ne^{n/(2d)-1/2}$ lies $n^{1/2}$ above the lower and $n^{(1-\delta)/(2\delta)}$ below the upper bound.
* Theorem 1 does **not** bound $\mathbb E\ln\mathrm{pm}(G_i)$ either: it bounds $H(\sigma_i\mid\sigma_{<i})$, which is $\le\mathbb E\ln\mathrm{pm}(G_i)$. (Its proof
  uses that $\sigma_i$ is exchangeable with the other rows; for a uniform perfect matching of $G_i$ in place of
  $\sigma_i$ the quantity $\mathbb EQ$ is not controlled.) So even the quenched form $\tilde p_d\le(\frac dn)^ne^{O(n/d)}$ is open.

### 6.2 Rows with $k=n-d=o(n)$: the statement is true in summed form and worthless

For $d\ge n-K$, Brégman gives $\ln\frac{p_d}{(d/n)^n}\le\frac k{2d}\ln n+O(\frac nd)$, and
$\sum_{k\le K}\big(\frac k{2d}\ln n+O(1)\big)=O(\frac{K^2}n\ln n+K)$, which is $o(n\ln n)$ for every $K=o(n)$. So the diagonal
statement "with errors summing to $o(n\ln n)$" holds on $k=o(n)$ trivially, and it contributes $o(n\ln n)$ to
$\ln L_n$ whatever constant is proved there. The coefficient is decided on $k\ge\varepsilon n$, where neither the
Godsil–McKay/Li asymptotics (valid for $k=o(n)$) nor any rectangle-comparison applies.

### 6.3 Comparison with the uniform Latin rectangle: an exact identity

Let $R$ be a uniform $k\times n$ Latin rectangle, $N(R)$ the number of completions to a Latin square,
$E(R)=\mathrm{pm}(\overline R)$ the number of ways to add one row ($\overline R$ = the $d$-regular complement). Then
$\mathbb EE(R)=L_{k+1,n}/L_{k,n}$, the first $k$ rows of a uniform Latin square have the law of $R$ biased by $N(R)$, and by
`[B]`, Prop. 5.1(1),
$$n!\,p_d=\frac{\mathbb E[N(R)E(R)]}{\mathbb EN(R)}=\frac{L_{k+1,n}}{L_{k,n}}\cdot r_k,\qquad r_k=1+\frac{\mathrm{Cov}(N(R),E(R))}{\mathbb EN(R)\,\mathbb EE(R)} .$$
So "$p_d$ versus the rectangle value" is exactly the correlation between the number of one-row extensions and the
number of completions. Exact values (all squares of order 5, 6; $L_{k,n}$ by direct enumeration,
$L_{k,6}=720,\,190800,\,15321600,\,283046400,\,812851200$ for $k=1..5$):

| $n=6$: $k$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| $n!p_d$ | 720 | 265 | 80.3265 | 18.6735 | 3.4286 | 1 |
| $L_{k+1,n}/L_{k,n}$ | 720 | 265 | 80.3019 | 18.4737 | 2.8718 | 1 |
| $r_k$ | 1 | 1 | 1.00031 | 1.01081 | 1.19388 | 1 |
| $n!(\frac dn)^ne^{n/(2d)-1/2}$ | 720 | 266.49 | 81.16 | 18.55 | 2.68 | 0.19 |

For $n=5$: $n!p_d=120,\,44,\,12.6429,\,2.7143,\,1$; $r_k=1,\,1,\,1.00776,\,1.11480,\,1$. In all cases $r_k\ge1$ (extensions and
completions are positively correlated), so the rectangle value is, on this evidence, a *lower* bound for
$p_d$; the route needs the upper bound $r_k\le e^{o(n/d)}$.

*Why it gives nothing at present.* The only available control of $r_k$ is $r_k\le\max N/\mathbb EN\le\max N/\min N$, and the
best deterministic bounds (Brégman above, Gurvits below, row by row) give
$\max N/\min N\le\exp(\sum_{j\le d}\frac n{2j}\ln\frac{2\pi j}e+O(n))=e^{\frac n4\ln^2d+O(n\ln d)}$; this is weaker than applying Brégman to
$E(R)$ directly (6.1). The entropy bounds of `[P]`, `[A]` and Theorem 1 are averages over the square and say
nothing about $N(R)$ for individual $R$, nor about $\mathbb E[N\mid E\text{ large}]$. To use the rectangle one needs a
second-moment statement $\mathbb E[NE]\le(1+o(1))\mathbb EN\,\mathbb EE$, i.e. again joint behaviour of two different rows of the square
(the appended row and a row of the completion) — the obstacle named in the task.

### 6.4 A formula for dense complements, and the precision it would need (no result)

For a $k$-regular bipartite $R$ with matching numbers $r_j$, $\mathrm{pm}(\overline R)=\sum_j(-1)^jr_j(n-j)!=\int_0^\infty e^{-x}\rho_R(x)dx$,
$\rho_R(x)=\sum_j(-1)^jr_jx^{n-j}=\prod_{i\le n}(x-t_i)$ with $t_i\in[0,4(k-1)]$ (Heilmann–Lieb, Comm. Math. Phys. 25 (1972):
the matching polynomial of a graph of maximum degree $k$ has only real roots, of modulus $\le2\sqrt{k-1}$),
$\sum t_i=nk$, $\sum t_i^2=nk(2k-1)$, and in general $\sum_it_i^j$ = half the number of closed tree-like walks of length
$2j$ (Godsil). For $x>4k$, $\ln\rho_R(x)=n\ln x-\sum_{j\ge1}\frac{\sum_it_i^j}{j\,x^j}$ and every truncation is an upper bound. The first
two moments give the factor $e^{-k-k(k-1)/(2n)}$, correct to second order. But for $k=cn$ each term $j$ is of
order $n$, so a bound within $n^{o(1)}$ needs all moments $j\le O(\ln n)$ with relative error $O(\frac{\ln n}n)$, for the
size-biased rectangle; first moments of cycle counts (exchangeability) give them only in expectation, and the
functional is convex in the moments, so Jensen goes the wrong way. Not pursued.

## 7. Open, and the obstacles

1. **The diagonal statement**, in the only range that matters: $n^{o(1)}\le d\le n^{1-o(1)}$, with $\alpha<K_0^*-I(1)\approx1.752$ in
   $\ln(n!p_d)\le n(\ln d-1)+\alpha\frac nd+o(\frac nd)$ (any such $\alpha$ on $n^{a_1}\le d\le n^{a_2}$ lowers $2.752$ by $(a_2-a_1)(1.752-\alpha)$).
   Nothing here touches it. On these rows $d/n\to0$, the leftover graph is locally tree-like, the correlation
   exploited in Theorem 1 ($\overline M\approx\delta|U|$) disappears ($\delta\to0$), and the loss sits at the scale where a column has
   $O(1)$ available symbols.
2. **Dense annealed/quenched statements**: $p_d\le C_\varepsilon(\frac dn)^n$, or $\mathbb E\ln\mathrm{pm}(G_i)\le n(\ln d-1)+\frac12\ln n+O_\varepsilon(1)$, for $d\ge\varepsilon n$.
   Neither follows from Theorem 1 (6.1). They are not needed for the coefficient.
3. $r_k\ge1$ (6.3) for all $k,n$? And is $r_k=1+o(1)$ for $k=o(n)$?
4. The Remark after Theorem 2 (one row bound with both improvements, removing $\varepsilon$).

**Status of the statements in this file.** Proved in full here: Lemmas 2, 3, 5, Proposition 1, Theorem 1 (given
Lemma 4, reproduced from `[P]`), the identity of 6.3, Sections 3, 6.1, 6.2. Theorem 2 is proved given the row
bound of `[A]` (which uses `[KSS]`: Kwan–Sah–Sawhney, arXiv:2106.11932, $\mathbb EI(X)\le n^2/2$ for large $n$) and the
floating-point values of $K_0^*$, $I(\theta)$. Not proved: everything in Section 7, the Remark after Theorem 2, and the
heuristic paragraph "Where the gain is". Nothing in this file has been checked by anyone else.
