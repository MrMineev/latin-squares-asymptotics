# Route "Bethe permanent": upper bounds for $\ln L_n$ — what is proved and what is not

**Bottom line.** This route does **not** prove the coefficient $3/2$, and it does **not** prove any
coefficient below $3.53$. The rigorous upper bound stays
$\ln L_n\le n^2(\ln n-2)+3.53\,n\ln n+O(n)$ (Theorem 1 of `writeup/latin_squares.tex`, called [LS] below).
What this file contains:

* **Proved** (Sections 2–5): four exact statements — a no-go for structure-free Bethe bounds, the
  double-cover identity $\mathrm{pm}(G)^2=\mathbb E_H\,\mathrm{pm}(H)\cdot R(G)$ and its iteration, an
  exact two-row entropy identity for Latin squares, and the reduction
  $\ln L_n\le\sum_{k=0}^{n-1}\ln\big(n!\,D_k\big)$, where $D_k$ is the probability that the first $k$
  rows of a uniform Latin square are all derangements.
* **Proved, conditional** (Section 6): how a bound on $D_k$ in a range $d=n-k\ge n^{a}$ translates
  into a coefficient. The hypothesis is not proved.
* **Not proved** (Section 7): the hypothesis itself; the precise obstacles are listed.
* Heuristics are confined to Section 8 and are labelled.

Notation: $G$ is a $d$-regular bipartite graph on $C\cup S$, $|C|=|S|=n$; $\mathrm{pm}(G)$ is its
number of perfect matchings; $\ln$ is natural; $(x)_m=x(x-1)\cdots(x-m+1)$. $X=(\sigma_1,\dots,\sigma_n)$
is a uniform Latin square (rows $\sigma_i:C\to S$), $G_i=\sigma_i\cup\dots\cup\sigma_n$ is the leftover
graph before row $i$, $d=n-i+1$, $k=i-1=n-d$.

---

## 1. The target, and the quantities involved

Chain rule and "entropy $\le$ log of support size" give (as in [LS, eq. (3)])
$$\ln L_n=\sum_{i=1}^nH(\sigma_i\mid\sigma_1..\sigma_{i-1})\ \le\ \sum_{i=1}^n\mathbb E\ln\mathrm{pm}(G_i)\ \le\ \sum_{i=1}^n\ln\mathbb E\,\mathrm{pm}(G_i).\tag{1.1}$$

**Bethe value.** $B_d(n):=d^{\,n}\big(\tfrac{d-1}{d}\big)^{(d-1)n}$. This is $\exp$ of the Bethe entropy
$-\sum_e\beta_e\ln\beta_e+\sum_e(1-\beta_e)\ln(1-\beta_e)$ at the uniform point $\beta_e=1/d$, and
$\ln B_d(n)=n(\ln d-1)+\frac n{2d}+O(n/d^2)$. (It equals the Bethe permanent of the biadjacency matrix,
because the Bethe free energy of the permanent is convex [Vontobel, IEEE Trans. Inf. Theory 59 (2013)
1866–1901, arXiv:1107.4196] and the uniform point is stationary; nothing below depends on this
identification.)

**Known inequalities, exact statements.**

* (G) Gurvits, arXiv:1106.2844; form of Laurent–Schrijver, Amer. Math. Monthly 117 (2010), (6), as
  used in [LS, Prop. 3]: $\mathrm{pm}(G)\ge d^{\,n}\frac{d!}{d^d}\big(\frac{d-1}{d}\big)^{(d-1)(n-d)}\ (\ge B_d(n))$.
* (AR) Anari–Rezaei, arXiv:1811.02933 (FOCS 2019): for every nonnegative $n\times n$ matrix $A$,
  $\operatorname{per}A\le\sqrt2^{\,n}\operatorname{per}_B A$, and $\sqrt2^{\,n}$ is tight.
* (Br) Brégman: $\mathrm{pm}(G)\le(d!)^{n/d}$.

**Target T.** To get the coefficient $3/2$ it suffices to show, for the leftover graphs,
$$\mathbb E\ln \mathrm{pm}(G_i)\ \le\ \ln B_d(n)+\tfrac12\ln n+\epsilon_{n,d},\qquad \sum_{d=1}^n\epsilon_{n,d}=o(n\ln n)\ \ (\text{or }O(n)).\tag{T}$$
Indeed $\sum_d\ln B_d(n)=n^2(\ln n-2)+n\ln n+O(n)$ and $\sum_d\frac12\ln n=\frac12n\ln n$.

---

## 2. Proved: a Bethe upper bound must use the structure of $G_i$

**Proposition 2.1.** Let $d\mid n$ and let $G$ be the disjoint union of $n/d$ copies of $K_{d,d}$. Then
$$\ln\frac{\mathrm{pm}(G)}{B_d(n)}=\frac nd\Big(\tfrac12\ln(2\pi d)-\tfrac12+O(1/d)\Big).$$
Consequently no inequality $\mathrm{pm}(G)\le B_d(n)\,e^{c\,n/d+O(\ln n)}$ with a constant $c$ holds for all
$d$-regular bipartite graphs: whenever $d\mid n$, a correction valid for all $d$-regular graphs is at
least $\frac n{2d}\ln d\,(1+o(1))$ in the exponent, which is Brégman's excess (the term that sums to
$\frac14n\ln^2n$ over $d\le n$).

*Proof.* $\mathrm{pm}(G)=(d!)^{n/d}$ and $\ln d!=d\ln d-d+\frac12\ln(2\pi d)+O(1/d)$. Also
$-d(d-1)\ln(1-\frac1d)=(d-1)\big(1+\frac1{2d}+O(d^{-2})\big)=d-\frac12+O(1/d)$. So
$\frac nd\big[\ln d!-d\ln d-d(d-1)\ln(1-\frac1d)\big]=\frac nd\big[\frac12\ln(2\pi d)-\frac12+O(1/d)\big]$.
$\square$

**Remark 2.2 (the published Bethe upper bounds do not help).**
(a) (AR) gives the per-row correction $\frac n2\ln2$, which sums to $\frac{\ln 2}{2}n^2$: worse than Brégman.
(b) The loop-calculus formula of Watanabe–Chertkov (J. Phys. A 43 (2010) 242002, arXiv:0911.1419),
$\operatorname{per}A=Z_{BP}\cdot\operatorname{per}\big(\beta\circ(1-\beta)\big)\prod_{ij}(1-\beta_{ij})^{-1}$ at a
stationary point $\beta$, is a tautology at $\beta=A/d$: there $Z_{BP}=B_d(n)$,
$\operatorname{per}(\beta\circ(1-\beta))=\big(\frac{d-1}{d^2}\big)^n\mathrm{pm}(G)$ and
$\prod_{e}(1-\beta_e)^{-1}=\big(\frac d{d-1}\big)^{nd}$, and the product of the three factors is
$\mathrm{pm}(G)$ identically. So for regular graphs it carries no information.
(c) The degree-$M$ cover formula (Vontobel, loc. cit.) is discussed in Section 7(iii): its limit
$M\to\infty$ only returns "Bethe entropy of the true marginals $\le\ln\operatorname{per}_B$".

So the only way forward on this route is a correction term expressed through cycle statistics of $G$,
to be averaged over the random Latin square. Sections 3–5 give the exact identities available.

---

## 3. Proved: the double-cover identity

A *2-lift* of $G$ is given by $s:E(G)\to\{0,1\}$: $H_s$ has vertex set $V(G)\times\{0,1\}$ and edges
$(u,a)(v,a+s(uv))$, $a\in\{0,1\}$ (addition mod 2). $H_s$ is bipartite, $d$-regular, with $2n$ vertices
on each side. $\mathbb E_H$ is the average over uniform $s$. For perfect matchings $\sigma,\sigma'$ of $G$
let $c(\sigma,\sigma')$ be the number of cycles (of length $\ge4$) of $\sigma\cup\sigma'$, i.e. the number
of cycles of length $\ge2$ of the permutation $\sigma'^{-1}\sigma$.

**Proposition 3.1.** For every bipartite graph $G$ with $\mathrm{pm}(G)>0$,
$$\mathbb E_H\,\mathrm{pm}(H)=\sum_{\sigma,\sigma'}2^{-c(\sigma,\sigma')},\qquad\text{so}\qquad
\mathrm{pm}(G)^2=\mathbb E_H\,\mathrm{pm}(H)\cdot R(G),\quad R(G):=\frac1{\mathbb E\,2^{-c(\sigma,\sigma')}}\ \ge1,$$
where in $R(G)$ the matchings $\sigma,\sigma'$ are independent and uniform. In particular
$$\ln \mathrm{pm}(G)=\tfrac12\ln\mathbb E_H\mathrm{pm}(H)+\tfrac12\ln R(G)\ \le\ \tfrac12\ln\mathbb E_H\mathrm{pm}(H)+\tfrac{\ln2}{2}\,\mathbb E\,c(\sigma,\sigma').\tag{3.1}$$

*Proof.* Let $\mathcal F(G)$ be the set of $m:E(G)\to\{0,1,2\}$ with $\sum_{e\ni v}m_e=2$ for all $v$. The
support of such an $m$ is a disjoint union of edges with $m_e=2$ and of cycles with $m_e=1$, covering
all vertices; let $c(m)$ be the number of cycles. A perfect matching $M$ of $H_s$ projects to
$m(M)\in\mathcal F(G)$ ($m_e$ = number of lifts of $e$ in $M$). Fix $m$ and count the $M$ with $m(M)=m$;
the count is a product over the components of the support of $m$.
*Double edge:* both lifts are used; $1$ way.
*Cycle $\Gamma$ of length $2\ell$:* we need a perfect matching of the preimage of $V(\Gamma)$ made of
lifts of edges of $\Gamma$, with exactly one lift of each edge. If $\sum_{e\in\Gamma}s(e)$ is even, the
preimage of $\Gamma$ is two disjoint $2\ell$-cycles; a perfect matching takes one of the two alternating
classes in each copy, and "exactly one lift of each edge" holds iff the two copies take opposite
classes: $2$ ways. If the sum is odd, the preimage is one $4\ell$-cycle, on which the two lifts of an
edge are antipodal, at distance $2\ell$ (even) along the cycle, hence in the same alternating class;
each of its two perfect matchings contains both lifts or none: $0$ ways.
The parities for the different cycles of $m$ are independent uniform bits, so the expected number of
$M$ with $m(M)=m$ is $\prod_\Gamma(2\cdot\frac12)=1$, and $\mathbb E_H\mathrm{pm}(H)=|\mathcal F(G)|$. Finally
$(\sigma,\sigma')\mapsto\mathbf 1_\sigma+\mathbf 1_{\sigma'}$ maps ordered pairs onto $\mathcal F(G)$ with
fibres of size $2^{c(m)}$, so $|\mathcal F(G)|=\sum_{\sigma,\sigma'}2^{-c(\sigma,\sigma')}$. The inequality in
(3.1) is Jensen. $\square$

(The identity is the $M=2$ case of the cover count; cf. Ng–Vontobel, arXiv:2205.15186. Checked by
brute force over all $2$-lifts for $K_{3,3}$, $C_6$, $K_{4,4}$ minus a perfect matching, and one
irregular graph: $(\mathrm{pm},\mathbb E_H\mathrm{pm}(H))=(6,21),(2,3),(9,42),(3,6)$, equal to
$\sum2^{-c}$ in each case.)

**Corollary 3.2 (iteration).** Let $G=G^{(0)},G^{(1)},\dots$ be a tower of independent uniform 2-lifts,
and let $\rho_j:=\max R(H)$ over all graphs $H$ that can occur as $G^{(j)}$. Then for every $t\ge1$
$$\mathbb E\,\mathrm{pm}(G^{(t)})\ \le\ \mathrm{pm}(G)^{2^t}\ \le\ \mathbb E\,\mathrm{pm}(G^{(t)})\cdot\prod_{j=0}^{t-1}\rho_j^{\,2^{t-1-j}}.$$

*Proof.* Induction on $t$; $t=1$ is Proposition 3.1 with $1\le R\le\rho_0$. For the right inequality,
$\mathrm{pm}(G)^{2^t}=R(G)^{2^{t-1}}\big(\mathbb E_H\mathrm{pm}(H)\big)^{2^{t-1}}\le\rho_0^{2^{t-1}}\mathbb E_H\big[\mathrm{pm}(H)^{2^{t-1}}\big]$
(Jensen, $x\mapsto x^{2^{t-1}}$ convex), and apply the induction hypothesis to each $H$, whose tower
graphs are tower graphs of $G$ one level higher. For the left inequality use $R\ge1$ and induction:
$\mathbb E\,\mathrm{pm}(G^{(t)})=\mathbb E_H\mathbb E[\mathrm{pm}(H^{(t-1)})\mid H]\le\mathbb E_H\big[\mathrm{pm}(H)^{2^{t-1}}\big]\le\mathrm{pm}(G)^{2^t}$, because
$\mathrm{pm}(H)\le\mathrm{pm}(G)^2$ for every 2-lift $H$ of a bipartite $G$ (Csikvári, J. Eur. Math. Soc. 19
(2017) 1811–1844, arXiv:1406.0766, Lemma on 2-lifts: $m_k(H)\le m_k(G\cup G)$ for all $k$). $\square$

**Proposition 3.3 ($K_{n,n}$, exact).** $\displaystyle\frac1{R(K_{n,n})}=[z^n]\,\frac{e^{z/2}}{\sqrt{1-z}}=\sum_{j=0}^n\frac{1}{2^jj!}\binom{2(n-j)}{n-j}4^{-(n-j)}=\frac{e^{1/2}}{\sqrt{\pi n}}(1+o(1))$, hence
$\tfrac12\ln R(K_{n,n})=\tfrac14\ln(\pi n)-\tfrac14+o(1)$.

*Proof.* $\sigma'^{-1}\sigma$ is a uniform permutation $\pi$, and $c$ is its number of cycles of length
$\ge2$. By the exponential formula $\sum_n\mathbb E[2^{-c(\pi)}]z^n=\exp\big(z+\frac12\sum_{j\ge2}z^j/j\big)=e^{z/2}(1-z)^{-1/2}$.
The coefficient of $z^m$ in $(1-z)^{-1/2}$ is $\binom{2m}{m}4^{-m}=(\pi m)^{-1/2}(1+O(1/m))\le1$, and
$\sum_j\frac1{2^jj!}=e^{1/2}$; dominated convergence gives the asymptotics. (Checked against direct
enumeration for $n\le7$.) $\square$

**What (3.1) and Corollary 3.2 would need to become a proof of (T):** (i) an upper bound for
$\mathbb E\,\mathrm{pm}(G^{(t)})^{2^{-t}}$ by $B_d(n)e^{o(n/d)}$ for some $t$; (ii) bounds
$\ln\rho_j\le(\frac12+o(1))\ln(2^jn)$, or the same on average. Neither is proved; see Section 7.

---

## 4. Proved: an exact two-row identity in a uniform Latin square

**Proposition 4.1.** Let $X$ be a uniform Latin square, $i<j$ two rows, $F$ the map
$c\mapsto\{\sigma_i(c),\sigma_j(c)\}$ (the $2$-factor $\sigma_i\cup\sigma_j$), and $c_{ij}$ the number of cycles
of the permutation $\sigma_j^{-1}\sigma_i$. Conditionally on $F$ and on all other rows,
$(\sigma_i,\sigma_j)$ is uniform on a set of size $2^{c_{ij}}$. Hence, for $\mathcal P$ any set of rows other
than $i,j$,
$$H(\sigma_i,\sigma_j\mid\mathcal P)=H(F\mid\mathcal P)+\ln2\cdot\mathbb E\,c_{12}.$$

*Proof.* Given $F$, join the two symbols of each column by an edge; this is a $2$-regular multigraph
on $S$, whose components correspond to the cycles of $\sigma_j^{-1}\sigma_i$ (a derangement, so all have
length $\ge2$). The pairs $(\sigma_i,\sigma_j)$ of bijections with the given $F$ correspond to choosing,
on each component, one of its two orientations. Every choice gives a Latin square with the same other
rows, because the set of symbols in each column is unchanged. So the conditional law is uniform on
$2^{c_{ij}}$ pairs, for every value of the other rows, hence also given only $\mathcal P$ and $F$. By row
exchangeability $\mathbb E c_{ij}=\mathbb E c_{12}$. $\square$

For even $n$, pairing the rows gives the exact formula
$\ln L_n=\frac n2\ln2\cdot\mathbb E\,c_{12}+\sum_{j=1}^{n/2}H(F_j\mid\sigma_1..\sigma_{2j-2})$, where
$F_j=\sigma_{2j-1}\cup\sigma_{2j}$.
This is the entropy form of Proposition 3.1 in which the two matchings are two rows of the *same*
square (so exchangeability applies) instead of two independent uniform matchings. It does not by
itself bound anything: an upper bound for the number of $2$-factors of $G$ is needed, which is the
same problem again.

---

## 5. Proved: reduction to derangement rows

Identify $C=S=\{1,\dots,n\}$. Call row $j$ of $X$ a *derangement row* if $X(j,c)\ne c$ for all $c$. Let
$$D_k:=\Pr[\text{rows }1,\dots,k\text{ of }X\text{ are derangement rows}],\qquad Z:=\#\{\text{derangement rows of }X\}.$$

**Proposition 5.1.** For $0\le k\le n-1$, $d=n-k$:

1. $\mathbb E\,\mathrm{pm}(G_{k+1})=n!\,D_k$.
2. $D_k=\mathbb E\binom Zk\big/\binom nk=\mathbb E\,\dfrac{(d)_m}{(n)_m}$, where $m=n-Z$ is the number of
   rows $j$ containing at least one cell with $X(j,c)=c$.
3. $\displaystyle\ln L_n\ \le\ \sum_{i=1}^n\mathbb E\ln\mathrm{pm}(G_i)\ \le\ \sum_{k=0}^{n-1}\ln\big(n!\,D_k\big)$.
4. If the row index $r(c)$ of the cell of column $c$ containing symbol $c$ were replaced by i.i.d.
   uniform variables, the formula in 2 would give exactly $(d/n)^n$. Also $D_0=1$,
   $D_1=\#\{\text{derangements of }[n]\}/n!$, $D_{n-1}=1/n!$.

*Proof.* 1. $\mathrm{pm}(G_{k+1}(X))$ is the number of $\tau\in S_n$ with $\tau(c)\ne X(j,c)$ for all
$j\le k$ and all $c$. For fixed $\tau$, $X\mapsto\tau^{-1}\circ X$ (relabelling symbols) is a bijection of
the set of Latin squares, and $\tau$ avoids rows $1..k$ of $X$ iff the identity avoids rows $1..k$ of
$\tau^{-1}\circ X$. Summing over $X$ and $\tau$: $\sum_X\mathrm{pm}(G_{k+1}(X))=n!\cdot\#\{X:\text{rows }1..k\text{ are derangement rows}\}$.
2. The law of $X$ is invariant under permuting rows, so $D_k=\Pr[\text{all rows in }K\text{ are derangement rows}]$
for a uniform $k$-set $K$ independent of $X$; given $X$ this is $\binom Zk/\binom nk$, and
$\binom{n-m}{k}/\binom nk=\frac{(n-m)!\,(n-k)!}{(n-m-k)!\,n!}=(d)_m/(n)_m$.
3. (1.1) and item 1.
4. For i.i.d. uniform $r(c)$, $\Pr[r(c)\notin K\ \forall c]=(d/n)^n$ and the computation in 2 is the
same. $D_1$: row $1$ is a uniform permutation. $D_{n-1}$: rows $1..n-1$ are derangement rows iff row
$n$ is the identity. $\square$

**Numerical check (exact enumeration, all Latin squares of order $n\le6$).**

| $n$ | $\ln L_n$ | $\sum_i\mathbb E\ln\mathrm{pm}(G_i)$ | $\sum_k\ln(n!D_k)$ | Gurvits product [LS, Prop. 3] |
|---|---|---|---|---|
| 4 | 6.3561 | 6.4150 | 6.4739 | 5.9506 |
| 5 | 11.9909 | 12.0487 | 12.1073 | 11.5491 |
| 6 | 20.5161 | 20.6081 | 20.7043 | 19.6561 |

For $n=6$: $n!D_k=720,\ 265,\ 80.33,\ 18.67,\ 3.43,\ 1$ for $k=0..5$, and
$D_k\big/\big((d/n)^ne^{n/(2d)-1/2}\big)=1,\ 0.994,\ 0.990,\ 1.007,\ 1.28,\ 5.3$. So the reduction loses
little for small $n$, and $D_k$ is close to $(d/n)^ne^{n/(2d)-1/2}$ except for $d\le2$.

**The route's open problem, in closed form.**

> **Problem D.** Show that for $1\le d\le n$, $k=n-d$,
> $$D_k\ \le\ \Big(\frac dn\Big)^n\exp\Big(\frac n{2d}+\epsilon'_{n,d}\Big),\qquad\sum_{d\le n}\epsilon'_{n,d}=o(n\ln n).$$

By Proposition 5.1(3) and Stirling ($\ln n!+n\ln\frac dn=n(\ln d-1)+\frac12\ln(2\pi n)+O(1/n)$), Problem D implies
(T) (even with $\ln\mathbb E$ in place of $\mathbb E\ln$) and hence $\ln L_n\le n^2(\ln n-2)+(\frac32+o(1))n\ln n$. By Proposition 5.1(2),(4), Problem D is a
statement about the lower tail of one statistic of a random Latin square: the number $m$ of rows met
by the $n$ cells $\{(r,c):X(r,c)=c\}$, compared with the number of distinct values of $n$ i.i.d.
uniform variables, at the large-deviation scale $m\le d$.

---

## 6. Proved, conditional: what a partial solution of Problem D gives

**Proposition 6.1.** Let $0<a<1$, $\alpha,\beta\ge0$. Assume that for all large $n$ and all
$n^a\le d\le n$,
$$\ln\big(n!\,D_{n-d}\big)\ \le\ n(\ln d-1)+\alpha\frac nd+\beta\ln n+\gamma_{n,d},\qquad\sum_d\gamma_{n,d}=o(n\ln n).\tag{H}$$
Then $\ln L_n\le n^2(\ln n-2)+\big(\tfrac12+aK_0^*+(1-a)\alpha+\beta+o(1)\big)n\ln n$, with $K_0^*<2.029$ as in [LS].

*Proof.* For rows with $3\le d<n^a$ use the row bound from the proof of [LS, Theorem 1]:
$H(\sigma_i\mid\text{past})\le n(\ln d-1)+K_0^*\frac nd+\ln d+O(1+\frac n{d^2})$; for $d\le2$ the bound
$\frac n2\ln 2$. For $d\ge n^a$ use $H(\sigma_i\mid\text{past})\le\ln(n!D_{n-d})$ and (H). Then
$\sum_{d\le n}n(\ln d-1)=n^2(\ln n-2)+\frac12n\ln n+O(n)$; $\sum_{d<n^a}K_0^*\frac nd=aK_0^*n\ln n+O(n)$;
$\sum_{d<n^a}\ln d=O(n^a\ln n)$; $\sum_{d\ge n^a}\alpha\frac nd=(1-a)\alpha\,n\ln n+O(n)$;
$\sum_{d\ge n^a}\beta\ln n\le\beta n\ln n$. $\square$

Examples. $(\alpha,\beta)=(\frac12,\frac12)$ for all $a>0$ (Problem D) gives $\frac32$. $(\frac12,\frac12)$
for one $a<1$ gives $\frac32+1.53a<3.03$. In the dense range only ($d\ge\varepsilon n$ for each fixed
$\varepsilon>0$, where $n/d=O(1)$), the hypothesis reads
$\mathbb E\,\mathrm{pm}(G_i)\le C_\varepsilon\,n^{\beta}(d/e)^n$, and the same computation (with
$\sum_{d<\varepsilon n}\ln d\le\varepsilon n\ln n$, then $\varepsilon\to0$) gives $\frac12+K_0^*+\beta<2.53+\beta$: any
$\beta<1$ there would already improve $3.53$. (Brégman gives $\beta=\frac1{2\varepsilon}$ at
$d=\varepsilon n$; [LS] gives $\beta=1$; the truth is expected to be $\beta=\frac12$.)

---

## 7. Not proved: the obstacles, precisely

**(i) Worst case is false, so averaging over the Latin square is essential (Prop. 2.1).** Every
published upper bound on $\operatorname{per}/\operatorname{per}_B$ is worst-case, and the worst case for
regular graphs is $K_{d,d}$-unions; none can be used.

**(ii) The double-cover identity needs cycle statistics of two *independent uniform* matchings.**
(3.1) reduces $\ln\mathrm{pm}(G)$ to $\mathbb E\,c(\sigma,\sigma')$ (or $\mathbb E2^{-c}$) for $\sigma,\sigma'$
independent uniform perfect matchings of $G_i$, for cycles of *all* lengths up to $n$, and then again
for the lifted graphs. Exchangeability of the rows of $X$ controls expected counts of short cycles of
$G_i$ with a bounded number of edges in *rows of $X$* ([LS, Lemma 5]); it says nothing about a uniform
matching of $G_i$, which is not a row, and nothing about long cycles. The same-square version
(Proposition 4.1) has the right exchangeable objects but trades the problem for counting $2$-factors.
Also, bounding $\mathbb E_H\mathrm{pm}(H)$ by any inequality that is linear in the number of vertices
(Brégman, or the row bound of [LS]) returns exactly the same $n/d$-coefficient as before: the gain
from lifting exists only for a girth-sensitive upper bound, and none with error $e^{o(n/d)}$ uniformly
in $d$ is known (the convergence results for large-girth regular graphs, e.g.
Abért–Csikvári–Frenkel–Kun, Trans. AMS 368 (2016), are for fixed $d$ without a rate).

**(iii) Degree-$M$ covers with $M\to\infty$ are tautological.** With $m=\sum_{t\le M}\mathbf 1_{\sigma_t}$
for i.i.d. uniform matchings, $N(m)$ the number of ordered $M$-tuples of perfect matchings with sum
$m$, and $C_M(m)=\prod_v\binom{M}{(m_e)_{e\ni v}}\big/\prod_e\binom M{m_e}$ the expected number of perfect
matchings of a uniform $M$-cover projecting to $m$ (each vertex distributes its $M$ copies among its
edges; an edge is consistent with probability $1/\binom M{m_e}$), one has exactly
$\mathrm{pm}(G)^M=\mathbb E\,\mathrm{pm}(M\text{-cover})\big/\mathbb E[C_M(m)/N(m)]$. As $M\to\infty$ with $G$
fixed, $\frac1M\ln N(m)\to\ln\mathrm{pm}(G)$ and $\frac1M\ln C_M(m)\to$ the Bethe entropy at the true edge
marginals, so the identity degenerates to "Bethe entropy at the true marginals $\le\ln\operatorname{per}_B$".
All non-trivial content sits at bounded $M$, i.e. in (ii).

**(iv) Problem D is a large-deviation statement.** $D_k\approx(d/n)^n$ is exponentially small, and it
must be controlled within a factor $e^{o(n/d)}$. The known tools for random Latin squares
(Kwan–Sah–Sawhney, arXiv:2106.11932, and containment bounds of the form $(O(1)/n)^{t}$ for $t$
prescribed entries, as in Kwan–Sah–Sawhney–Simkin, arXiv:2202.05088) lose a factor $C^n$ here, which is $e^{O(n)}$ per row and far too much. The exact
asymptotics of Latin rectangles (Godsil–McKay; see `research/latin_coefficient.md`) would give
$D_k$ only if the first $k$ rows of $X$ were a uniform Latin rectangle, which they are not (they are
weighted by the number of completions), and only for $k=o(n)$, a range of rows that contributes $o(n\ln n)$
in total anyway.

**(v) The expansion around $J$ is not sign-definite.** For $A=\frac dnJ+E$ one has exactly
$\operatorname{per}A=\sum_{j}(d/n)^{n-j}(n-j)!\,S_j(E)$, $S_j$ the sum of all $j\times j$ subpermanents of
$E$, with $S_0=1$, $S_1=0$, $S_2=\frac12\sum E_{ij}^2=\frac12nd(1-\frac dn)$ (zero row and column sums).
The terms $j\le2$ give $n!(d/n)^n\big(1+\frac{n-d}{2d}\cdot\frac n{n-1}\big)$, the first-order form of
$e^{n/(2d)-1/2}$. The $S_j$, $j\ge3$, are signed sums over $j$-edge configurations (starting with
$4$-cycles at $j=4$); bounding them needs spectral or all-order cycle information on $G_i$, which
exchangeability does not provide beyond $4$-cycles.

---

## 8. Heuristics (not proofs)

* **Why the double-cover tower is the right shape.** If, on every level, $\sigma'^{-1}\sigma$ behaved like
  a uniform permutation as far as $\mathbb E2^{-c}$ is concerned (Prop. 3.3 with $n$ replaced by $2^jn$),
  then $\sum_{j\ge0}2^{-(j+1)}\ln R(G^{(j)})=\frac12\ln(2\pi n)-\frac12+o(1)$, and adding
  $\ln B_n(n)=n\ln n-n+\frac12+o(1)$ reproduces Stirling's formula for $K_{n,n}$ including the constant.
  For general $d$ the same reasoning predicts $\ln\mathrm{pm}(G_i)\approx\ln B_d(n)+\frac12\ln(2\pi n)-\frac12$,
  which is exactly $\ln\big(n!(d/n)^ne^{n/(2d)-1/2}\big)$ up to $O(n/d^2)$, consistent with the table in
  Section 5 and with the Latin-rectangle extrapolation. So the per-row log term should be
  $\frac12\ln n$, not $\frac12\ln d$ (the difference sums to $O(n)$).
* **Why Jensen in (3.1) is affordable but not free.** With $c$ distributed like the cycle count of a
  uniform permutation, $\frac{\ln2}2\mathbb Ec\approx0.35\ln n$ per level instead of $\frac14\ln n$; summed
  over levels this would give the coefficient $\approx1.69$ instead of $1.5$. So even the crude form
  $\mathbb E\,c=O(\ln n)$ on all levels, plus obstacle (ii)'s Bethe limit, would beat $3.53$.

---

## 9. Status summary

| statement | status |
|---|---|
| coefficient $3/2$, or any coefficient $<3.53$ | **not proved** |
| Prop. 2.1 (worst-case Bethe bounds cannot beat Brégman) | proved |
| Prop. 3.1, Cor. 3.2, Prop. 3.3 (double-cover identity, tower, $K_{n,n}$) | proved; 3.2 uses Csikvári's 2-lift lemma |
| Prop. 4.1 (two-row identity) | proved |
| Prop. 5.1 ($\ln L_n\le\sum_k\ln(n!D_k)$, $D_k=\mathbb E(d)_m/(n)_m$) | proved; checked exactly for $n\le6$ |
| Prop. 6.1 (Problem D on $d\ge n^a$ $\Rightarrow$ coefficient $\frac12+aK_0^*+(1-a)\alpha+\beta$) | proved, conditional on (H) and on [LS, Thm 1] |
| Problem D / hypothesis (H) | open |

References not verified against the source text (quoted from memory, only arXiv
identifiers and titles were checked): the exact form of Csikvári's 2-lift lemma, the convexity of the
Bethe free energy in Vontobel's paper, the Abért–Csikvári–Frenkel–Kun reference, and the form of the
containment bound attributed to Kwan–Sah–Sawhney–Simkin (the last two appear only in the discussion
of obstacles). Csikvári's lemma
is used only for the left inequality of Corollary 3.2, which is not needed for any upper bound.
