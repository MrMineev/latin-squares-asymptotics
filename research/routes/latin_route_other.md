# Latin squares, upper bound: route "other counting scheme"

Notation and references. $L_n$ = number of Latin squares of order $n$; `[P]` = `writeup/latin_squares.tex`
in this folder (its Proposition "row bound", Lemmas "exchangeability", "comparison with the Poisson
limit", "K0", "A", and the constants $K_0^*=\ln 2\pi+J<2.029$, $\varepsilon,\mathcal E_\infty,\beta,\mathcal E,\kappa,\kappa_0,b,A_d,A_d^0,\tau_d,Q,Q^0$).
`[KSS]` = Kwan, Sah, Sawhney, *Large deviations in random Latin squares*, Bull. LMS 54 (2022), arXiv:2106.11932,
used exactly as in `[P]`: $\mathbb E\,I(X)\le n^2/2$ for large $n$ ($I$ = number of intercalates).

## 0. Result in one paragraph

**The coefficient $3/2$ is NOT proved.** What is proved:

* **Theorem A.** For every fixed $\theta\in(0,1)$,
  $\ln L_n\le n^2(\ln n-2)+\big(\tfrac32+K_0^*-I(\theta)\big)\,n\ln n+O_\theta(n)$, where
  $I(\theta)=\int_0^\theta\big(2\beta_\infty(\lambda)+\ln\mathcal E_\infty(\lambda)\big)d\lambda$,
  $\beta_\infty(\lambda)=\mathbb E\ln(1+\mathrm{Po}(\lambda))$. Numerically $I(0.99)>0.2719$, $I(1)\approx0.2772$, so the
  coefficient is $<3.26$ (previously $3.53$). Hence $\limsup(\ln L_n-n^2(\ln n-2))/(n\ln n)\le\frac32+K_0^*-I(1)\approx3.25$.
* **Proposition B (exact annealed identity).** $L_n\le\prod_{d=1}^n n!\,p_d$, where $p_d$ is the probability that
  all $n$ diagonal entries of a uniform random Latin square are $\le d$. The coefficient $3/2$ would follow from
  $p_d\le(d/n)^n e^{(1/2+o(1))n/d}$ in the range $n^{o(1)}\le d\le n^{1-o(1)}$ (and $e^{O(n/d)}$ elsewhere). Not proved.
* **Proposition C (reduction to rectangles).** $L_n\le L_{n-d_0,n}\prod_{j\le d_0}(j!)^{n/j}$; so an upper bound of
  Godsil–McKay/Li shape for $L_{k,n}$ up to $k=n-e^{o(\sqrt{\ln n})}$, with error $e^{o(n\ln n)}$, gives $3/2+o(1)$. Not available.
* Section 5 (heuristic, clearly marked): where the remaining $3.25-1.5$ is lost and what exactly blocks each part.

Status: not refereed. Theorem A rests on `[P]` (Steps 2–5 of its row bound and its
Lemmas) and on a floating-point lower Riemann sum for $I(\theta)$.

## 1. Choice of route

* **(a) random order over all $n^2$ cells — rejected.** The second-order term is decided when a cell has $O(1)$
  admissible symbols, i.e. when a fraction $t\sim n^{-1/2}$ of cells is unrevealed. That phase contains $n^{3/2}$
  cells each carrying $\Theta(1)$ entropy, so the $n\ln n$ term needs relative precision $n^{-1/2}\ln n$ on a sparse
  3-dimensional matching problem. Row by row, the critical phase carries $\Theta(n/d)$ per row and constant
  relative precision already gives $O(n\ln n)$ (heuristic assessment).
* **(b) rectangles — reduces cleanly (Prop. C) but the needed input does not exist**: for $k$ close to $n$ uniform
  $k\times n$ rectangles are as hard as Latin squares, and no switching is known.
* **(c) perfect matchings versus short cycles, with exchangeability — chosen**, in the following form: reveal the row in
  random order only while the unrevealed part is "supercritical"; bound the rest by counting *alternating cycles*.
  Reason: every tool available for a random Latin square is a first-moment bound for configurations whose edges
  lie in distinct rows (exchangeability), and alternating-cycle counts are exactly of that type. This gives
  Theorem A. It also yields the annealed identity of Prop. B, which removes graphs altogether.

## 2. Theorem A

### 2.1 Truncated row bound

Setting of `[P]`, Prop. "row bound": $(P,G,\sigma)$ jointly distributed, $G$ a function of $P$, $G$ a $d$-regular
bipartite graph on $C\cup S$, $|C|=|S|=n$, $d\ge3$, $\sigma$ a perfect matching of $G$. A *$\sigma$-alternating cycle with $\ell$
columns* is a cycle of $G$ of length $2\ell$ ($\ell\ge2$) whose edges alternate between $\sigma$ and $G\setminus\sigma$; let $a_\ell(G,\sigma)$ be
their number.

**Lemma 1.** If $H$ is a graph with a perfect matching $\sigma$ and $c$ $\sigma$-alternating cycles, then $\mathrm{pm}(H)\le2^{c}$.

*Proof.* For a perfect matching $\tau$, $\sigma\triangle\tau$ is a set of vertex-disjoint $\sigma$-alternating cycles, and $\tau\mapsto\sigma\triangle\tau$ is
injective. There are at most $2^c$ sets of alternating cycles. $\square$

**Proposition 2 (truncated row bound).** For every $s_0\in[0,1)$,
$$H(\sigma\mid P)\le n\int_{s_0}^1(2\beta+\ln\mathcal E)\,ds+A_d\,\mathbb E\,Q+A_d^0\,\mathbb E\,Q^0+\ln2\sum_{\ell\ge2}s_0^{\ell}\,\mathbb E\,a_\ell(G,\sigma).$$

*Proof.* Let $(t_c)_{c\in C}$ be i.i.d. uniform on $[0,1]$, independent of $(P,\sigma)$; $U_0=\{c:t_c\ge1-s_0\}$, $R_0=C\setminus U_0$.
For fixed $t$, apply the chain rule to the columns of $R_0$ in increasing order of $t_c$, and keep the columns of
$U_0$ as one block:
$$H(\sigma\mid P)=H(\sigma\mid P,t)=\mathbb E\sum_{u:\,t_u<1-s_0}H\big(\sigma(u)\mid P,t,(\sigma(c))_{t_c<t_u}\big)+H\big(\sigma|_{U_0}\mid P,t,\sigma|_{R_0}\big).$$
*First part.* By Gibbs' inequality with the guess $q(w)\propto1/M_w$ of `[P]`, each term is at most $\mathbb E[\ln M_{\sigma(u)}+\ln Z]$.
Steps 2–5 of the proof of the row bound in `[P]` show, for fixed $(G,\sigma,u)$ and conditionally on $t_u=1-s$,
$$\mathbb E[\ln M_{\sigma(u)}+\ln Z]\le2\beta(s)+\ln\mathcal E(s)+b(s)(1-s)\big(c_0(u)s\kappa_0(s)+Q_us^2\kappa(s)\big),$$
with $\sum_uQ_u=Q$, $\sum_uc_0(u)=Q^0$. This is a statement for each $s$ separately; integrate it over $s\in(s_0,1)$
only. The integrands of $A_d,A_d^0$ are non-negative, so their integrals over $(s_0,1)$ are at most $A_d,A_d^0$.

*Second part.* Given $(P,t,\sigma|_{R_0})$, the graph $H=G[U_0\cup(S\setminus\sigma(R_0))]$ is known and $\sigma|_{U_0}$ is a perfect matching
of $H$, so the conditional entropy is at most $\mathbb E\ln\mathrm{pm}(H)\le\ln2\cdot\mathbb E\,c(H)$ by Lemma 1, where $c(H)$ is the number of
$\sigma|_{U_0}$-alternating cycles of $H$. Since $S\setminus\sigma(R_0)=\sigma(U_0)$, these are exactly the $\sigma$-alternating cycles of $G$ all of whose
columns lie in $U_0$; a cycle with $\ell$ columns has this property with probability $s_0^\ell$, independently of $(G,\sigma)$. $\square$

(For $s_0=0$ this is the row bound of `[P]`.)

### 2.2 Alternating cycles in the leftover graph of a random Latin square

$X=(\sigma_1,\dots,\sigma_n)$ uniform, $G_i=\sigma_i\cup\dots\cup\sigma_n$, $d=n-i+1$. $S(\cdot,\cdot)$ = Stirling numbers of the second kind,
$(x)_m$ = falling factorial. For an alternating cycle, call the *row* of an edge the $\sigma_r$ containing it. A cycle is of
**type 1** if some row contains exactly one of its $\ell$ non-$\sigma_i$ edges, and of **type 2** otherwise.

**Lemma 3.** For $2\le d\le n$ and $\ell\ge2$:
$$\mathbb E\,a^{(1)}_\ell(G_i,\sigma_i)\le d(d-1)^{\ell-1},\qquad
\mathbb E\,a^{(2)}_\ell(G_i,\sigma_i)\le\frac n\ell\sum_{1\le m\le\ell/2}S(\ell-1,m)\,(d-1)_m\le\frac{n(d-1)^{\ell-1}}{\ell},$$
and, for large $n$, $\mathbb E\,a^{(2)}_2(G_i,\sigma_i)\le d$ by `[KSS]`.

*Proof.* As in `[P]` (exchangeability): given the unordered set $\mathcal D$ of rows, $\sigma_i$ is a uniform element $M^*$ and $G_i=M^*\cup$ a
uniform $(d-1)$-subset of the others; edges lying in exactly $m$ rows other than $M$ are all in $G_i$, and $M^*=M$, with
probability $\frac1n\frac{(d-1)_m}{(n-1)_m}$. Fix $\mathcal D$ and $M\in\mathcal D$. An $M$-alternating cycle of $K_{n,n}$ with $\ell$ columns is given by a sequence
$(u_1,\dots,u_\ell)$ of distinct columns, with non-$M$ edges $f_j=(u_{j+1},M(u_j))$, indices mod $\ell$; each cycle corresponds to exactly $\ell$
sequences (its rotations). Let $\rho_j\ne M$ be the row of $f_j$. Then $u_{j+1}=\rho_j^{-1}(M(u_j))$, so the sequence is determined by
$(u_1;\rho_1,\dots,\rho_{\ell-1})$.

*Type 1.* Rotate so that $\rho_\ell$ occurs once. Then $\rho_1,\dots,\rho_{\ell-1}$ is a word with exactly $m-1$ distinct letters, $m$ = number of
distinct rows; there are $S(\ell-1,m-1)(n-1)_{m-1}$ such words and $n$ choices of $u_1$. Summing over the $n$ choices of $M$,
$$\mathbb E\,a_\ell^{(1)}\le\sum_m n\,S(\ell-1,m-1)(n-1)_{m-1}\frac{(d-1)_m}{(n-1)_m}=\sum_mS(\ell-1,m-1)(d-1)_{m-1}\frac{n(d-m)}{n-m}\le d\sum_kS(\ell-1,k)(d-1)_k=d(d-1)^{\ell-1},$$
using $\frac{d-m}{n-m}\le\frac dn$ and $\sum_kS(L,k)(x)_k=x^L$.

*Type 2.* Every row occurs at least twice, so $m\le\ell/2$ and $\rho_\ell\in\{\rho_1,\dots,\rho_{\ell-1}\}$: the word $\rho_1\dots\rho_{\ell-1}$ has exactly $m$
distinct letters ($S(\ell-1,m)(n-1)_m$ words). All $\ell$ rotations are of this kind, so the number of cycles is at most
$\frac1\ell n\,S(\ell-1,m)(n-1)_m$; multiply by $\frac{(d-1)_m}{(n-1)_m}$. For $\ell=2$, a type 2 cycle is an intercalate on the rows $M,\rho_1$; each
intercalate arises for 2 choices of $M$, so $\mathbb E[a_2^{(2)}\mid\mathcal D]\le2I\cdot\frac1n\frac{d-1}{n-1}\le2Id/n^2$. $\square$

*Check.* Both bounds were verified by exhaustive enumeration for all Latin squares of order 4, 5 and a sample of order 6, all $d$, all $\ell$.

**Corollary 4.** Fix $\theta\in(0,1)$ and let $s_0=\theta/d$. There is $d_0(\theta)$ such that for $d_0\le d\le n$ and large $n$
$$\sum_{\ell\ge2}s_0^\ell\,\mathbb E\,a_\ell(G_i,\sigma_i)\le\frac{\theta^2}{1-\theta}+O_\theta\Big(1+\frac n{d^2}\Big).$$

*Proof.* Type 1: $\sum_\ell\theta^\ell d^{-\ell}d(d-1)^{\ell-1}\le\theta^2/(1-\theta)$. Type 2, $\ell=2$: $\theta^2/d$. Type 2, $\ell>L_0:=\lceil\ln d/\ln(1/\theta)\rceil$: by the last
bound of Lemma 3, $\sum_{\ell>L_0}\frac n\ell\theta^\ell/d\le\frac{n\theta^{L_0}}{d(1-\theta)}\le\frac n{d^2(1-\theta)}$. Type 2, $3\le\ell\le L_0$: $S(\ell-1,m)\le m^{\ell-1}$ and
$(d-1)_m\le d^{\lfloor\ell/2\rfloor}$ give $\mathbb E a_\ell^{(2)}\le n\ell^{\ell}d^{\lfloor\ell/2\rfloor}$, hence a contribution $\le n(\theta\ell)^\ell d^{-\lceil\ell/2\rceil}$. For $\ell=3,4$ this is $O(n/d^2)$;
for $5\le\ell\le L_0$ it is at most $nL_0^\ell d^{-\lceil\ell/2\rceil}$, and the sum over $\ell\ge5$ is $O(nL_0^5/d^3)=O_\theta(n/d^2)$ once $L_0^2\le d/4$. $\square$

### 2.3 The truncated integral

**Lemma 5.** For $d\ge4$ and $\theta\le1$: $\int_0^{\theta/d}(2\beta+\ln\mathcal E)\,ds\ \ge\ \frac{I(\theta)}d-\frac{3\theta^2}{d^2}$.

*Proof.* Let $f(j)=\ln(1+j)$, concave. For concave $f$, integer $a\ge0$, $\xi\sim$ Bernoulli$(s)$: $\mathbb Ef(a+\xi)=f(a)+s\Delta f(a)\ge\mathbb Ef(a+\mathrm{Po}(s))$,
because $f(a+k)\le f(a)+k\Delta f(a)$. Replacing the $d-1$ summands one by one, $\beta(s)\ge\mathbb Ef(\mathrm{Po}((d-1)s))$. Further
$\frac d{d\mu}\mathbb Ef(\mathrm{Po}(\mu))=\mathbb E\Delta f(\mathrm{Po}(\mu))\in[0,\ln2]$, so $\beta(s)\ge\beta_\infty(ds)-s\ln2$. By the proof of `[P]`, Lemma "comparison" (ii)–(iii) and (i),
$\mathcal E(s)\ge\mathcal E_\infty(\lambda)-(e_1-\varepsilon)\ge\mathcal E_\infty(\lambda)-s$ for $s\le\frac12$, and $\mathcal E_\infty\ge\frac1{1+\lambda}\ge\frac12$ for $\lambda\le1$; so $\ln\mathcal E\ge\ln\mathcal E_\infty-4s$ for $s\le\frac14$.
Hence $2\beta+\ln\mathcal E\ge(2\beta_\infty+\ln\mathcal E_\infty)(ds)-6s$ on $[0,\theta/d]$; integrate. $\square$

*Value of $I$.* $\beta_\infty$ is increasing and $\mathcal E_\infty$ is decreasing (both terms of $\frac{d}{d\lambda}\mathcal E_\infty=2\varepsilon'(\varepsilon-\frac{1-\varepsilon}\lambda)-\frac{(1-\varepsilon)^2}{\lambda^2}$ are $\le0$, since
$\varepsilon\ge\frac1{1+\lambda}$). The lower Riemann sum with $2\beta_\infty$ at the left and $\ln\mathcal E_\infty$ at the right end of each of $20000$ cells
gives $I(0.5)>0.0738$, $I(0.9)>0.2271$, $I(0.99)>0.2719$, $I(1)>0.2771$ (floating point, not interval arithmetic).

### 2.4 Proof of Theorem A

Rows with $d<\max(d_0(\theta),4)$: use the bounds of `[P]` (each is $n(\ln d-1)+O_\theta(n)$; there are $O_\theta(1)$ such rows).
Rows with $d\ge d_0$: Proposition 2 with $s_0=\theta/d$, then `[P]` Lemma "exchangeability" with `[KSS]`
($\mathbb EQ\le d^3+d^2$, $\mathbb EQ^0\le d^2+2d$), Corollary 4, Lemma 5 and `[P]` Lemmas "K0", "A":
$$H(\sigma_i\mid\sigma_{<i})\le n(\ln d-1)+\frac{(K_0^*-I(\theta))\,n}{d}+\ln d+O_\theta\Big(1+\frac n{d^2}\Big).$$
Summing over $d$ exactly as in `[P]`: $\sum n(\ln d-1)=n^2(\ln n-2)+\frac12n\ln n+O(n)$, $\sum\ln d=n\ln n+O(n)$,
so the coefficient is $\frac12+1+K_0^*-I(\theta)$. $\square$

*Sanity check of Proposition 2* (with $\sigma$ uniform, where $H(\sigma)=\ln\mathrm{pm}(G)$): verified numerically for $K_{3,3},K_{4,4},K_{5,5},2K_{3,3}$
and four circulants, for $\theta\in\{0,0.5,0.9,1.5\}$; e.g. the circulant $C_7(0,1,3)$: $\ln\mathrm{pm}=3.178$, bounds $3.985,3.888,3.747,3.719$.

*Without `[KSS]`* use $a_2^{(2)}\le n(d-1)/2$ (Lemma 3): this adds $\frac{\ln2}2\theta^2\,n/d$ per row, on top of the $K_1^*$ of `[P]`.

## 3. Proposition B: the annealed bound is a statement about the diagonal

**Proposition B.** Let $p_d=\Pr[X_{11},\dots,X_{nn}\in\{1,\dots,d\}]$ for a uniform random Latin square $X$. Then
$$\mathbb E\,\mathrm{pm}(G_i)=n!\,p_d\quad(d=n-i+1),\qquad\text{hence}\qquad L_n\le\prod_{d=1}^nn!\,p_d .$$
Equivalently $p_d$ is the probability that the permutation matrices of the symbols $d+1,\dots,n$ all avoid the
diagonal, or $p_d=\mathbb E[(d)_m/(n)_m]$ with $m$ the number of distinct symbols on the diagonal.

*Proof.* $H(\sigma_i\mid\sigma_{<i})\le\mathbb E\ln\mathrm{pm}(G_i)\le\ln\mathbb E\,\mathrm{pm}(G_i)$. By row exchangeability $G_i$ has the law of $G_D=\bigcup_{r\in D}\sigma_r$,
$D=\{1,\dots,d\}$. A bijection $\tau:C\to S$ is a perfect matching of $G_D$ iff for every column $c$ the row $r$ with $X_{r,c}=\tau(c)$ lies in $D$.
Let $Y$ be the conjugate square, $Y_{s,c}=r\iff X_{r,c}=s$; it is again uniform. The condition is $Y_{\tau(c),c}\in D$ for all $c$.
Permuting the rows of $Y$ by $\tau$ preserves uniformity, so the probability equals $\Pr[Y_{c,c}\in D\ \forall c]=p_d$ for
each of the $n!$ bijections $\tau$. $\square$

*Check* (exhaustive, via reduced squares): $\sum_d\ln(n!p_d)$ versus $\ln L_n$: $n=4$: $6.474$ / $6.356$; $n=5$: $12.107$ / $11.991$;
$n=6$: $20.704$ / $20.516$ (the Gurvits lower bound of `[P]` at $n=6$ is $19.66$). Equality for $n\le3$.

**What would be needed.** $\sum_d\ln\big(n!(d/n)^n\big)=n^2(\ln n-2)+n\ln n+O(n)$, so the coefficient $3/2$ follows from
$$\sum_{d=1}^n\ln\big(p_d\,(n/d)^n\big)\le(\tfrac12+o(1))\,n\ln n,\quad\text{e.g. from}\quad p_d\le(d/n)^ne^{(1/2+o(1))n/d}.\tag{$*$}$$
($p_d\ge(d/n)^n$-type behaviour of i.i.d. diagonals would give coefficient $1<3/2$, so the diagonal is necessarily
more clumped than i.i.d.) The formal extrapolation of the Godsil–McKay/Li formula predicts
$p_d\approx(d/n)^ne^{n/(2d)-1/2}$. Exact values: $p_n=1$, $p_1=1/n!$, $p_{n-1}=\Pr[\text{derangement}]$. ($*$) is **not proved**; see §5.

Symmetry gives only the following exact relation. Let $A_m$ be the event that the first $m$ diagonal cells have symbols
in $D$, and $r_m=\Pr[X_{12}\in D\mid A_m]$, $b_m=\Pr[X_{m+1,m+1}\in D\mid A_m]$. Counting cells with symbol in $D$ in a row inside and a row
outside the block, and using invariance under simultaneous permutations of the first $m$ rows/columns and
separate permutations of the others and transposition,
$$b_m\,(n-m)^2=d\,(n-2m)+m+m(m-1)\,r_m .$$
(*Proof:* the conditional probabilities are constant on the four classes of cells — block diagonal ($1$), block off-diagonal ($r$),
block-row/outside-column and its transpose ($a$), outside/outside ($b$); row sums give $1+(m-1)r+(n-m)a=d$ and
$ma+(n-m)b=d$; eliminate $a$.) One more relation is missing. Heuristically $r_m\approx(1-\frac2d)b_m$. An inequality $r_m\le c\,b_m$ gives $b_m[(n-m)^2-c\,m(m-1)]\le d(n-2m)+m$, which bounds $b_m$ correctly to first order (for $c=1$: $b_m\le\frac dn(1+\frac m{nd}(1+o(1)))$ when $m=o(n)$) but degenerates near $m=n/2$, where both sides change sign; so even with such an inequality the range $m\ge n/2$ needs a further idea. Even $r_m\le b_m$ is not proved.

## 4. Proposition C: rectangles

**Proposition C.** For $1\le d_0\le n$: $L_n\le L_{n-d_0,n}\prod_{j=1}^{d_0}(j!)^{n/j}$ (Brégman for the last $d_0$ rows). Since
$\sum_{j\le d_0}\frac nj\ln j!=n\ln d_0!-nd_0+\frac n4\ln^2d_0+O(n\ln d_0)$, if for some $d_0=e^{o(\sqrt{\ln n})}$
$$L_{n-d_0,n}\le(n!)^{k}\Big(\frac{(n)_k}{n^k}\Big)^n\Big(1-\frac kn\Big)^{-n/2}e^{o(n\ln n)}\qquad(k=n-d_0),$$
then $\ln L_n\le n^2(\ln n-2)+(\frac32+o(1))n\ln n$. (*Computation:* the logarithm of the right side plus the Brégman term is
$2n\ln n!-n^2\ln n+\frac n2\ln n-d_0(\ln n!-n\ln n+n)+O(n\ln^2d_0)+o(n\ln n)$.) The asymptotic formula is proved only for
$k=o(n)$ (Godsil–McKay; Li, arXiv:2608.01671 as quoted in `research/latin_coefficient.md`), so this is a reduction, not a result.

## 5. Where the constant is lost, and the obstacles (HEURISTIC unless stated)

Write the cost per column at "availability" $\lambda=ds$ as a density in $\lambda$. The per-row excess over $n(\ln d-1)$ in `[P]` is
$K_0^*\,n/d+\ln d$ against the target $\frac12n/d+\frac12\ln d$. The excess $K_0^*-\frac12\approx1.53$ plus $0.5$ splits into three parts.

1. **Scale $\lambda=O(1)$: loss $K_0^*-1\approx1.03$.** Identity (computed, checked numerically):
   $\int_0^\infty\big(2\beta_\infty+\ln\mathcal E_\infty-\ln^+\lambda\big)d\lambda=\ln2\pi+J-1$. Conjecturally the true entropy density of the planted
   sparse model is exactly $\ln^+\lambda$: for $\lambda<1$ the alternating branching process (mean offspring $\lambda$) is subcritical and the
   residual matching is forced — this is the proved part, Theorem A, which recovers $\int_0^1=0.277$ of the $1.03$
   (pieces: $(1,2)$: $0.333$, $(2,4)$: $0.221$, $(4,8)$: $0.106$, $(8,\infty)$: $0.08$). For $\lambda>1$, the first moment of the number of
   families of disjoint alternating cycles inside a random set $U$ of *fixed* size $n\lambda/d$ is $\exp\{\frac nd(\lambda\ln\lambda-\lambda+1)+O(n/d^2)\}$
   if all rows involved are distinct, i.e. density exactly $\ln\lambda$.
   **Obstacle.** Lemma 1 is linear in the cycles and suffices only for $\lambda<1$. For $\lambda>1$ one needs the exponential moment,
   and then families containing many type 2 cycles get weight $n^{\#\text{type 2}}d^{-(\text{repeats})}$ from the worst-case count of
   Lemma 3. This weight is real for Cayley tables of $\mathbb Z_2^k$. One needs: for a random Latin square, with probability
   $1-o(1/\ln^2n)$, for every bounded word pattern with all letters repeated, the total number of fixed points of the
   words $\prod_j\sigma_i^{-1}\sigma_{\rho_j}$ is $O(n^{m})$ rather than $n^{m+1}$ ($m$ distinct letters). Only the case of intercalates is known (`[KSS]`).
   If this were available for $\lambda\le\Lambda$, the coefficient would become $\frac52+O(1/\Lambda)$.
2. **Scale $\lambda\sim d$: loss $\frac12$.** For fixed $s$, $2\beta+\ln\mathcal E=\ln(ds)+O(d^{-2})$, while the conjectured truth is
   $\ln(ds)-(1-s)(\frac1d-\frac1n)$; $\int_0^1(1-s)ds=\frac12$. This is a second-order effect in $1/d$, uniformly spread over $s\in(0,1)$; the rule
   $q\propto1/M_w$ is first order and misses it. It needs a depth-2 rule (hence 6-cycles) or the annealed bound at all scales.
3. **4-cycle term: loss $\frac12$** ($\ln d$ instead of $\frac12\ln d$), spread log-uniformly over $s\in(1/d,1)$, as in `[P]`.

Parts 2 and 3 disappear in the annealed bound of Prop. B, whose only unknown is ($*$). **The common obstacle**: every
version (($*$), $r_m\le b_m$, exponential moments of cycle families, rectangles) asks for the joint behaviour of
*two or more rows/symbols on prescribed cells under a conditioning of probability $e^{-\Theta(n\ln(n/d))}$*. Row
exchangeability gives first moments for cells in distinct rows only; for repeated rows it gives nothing better than
the worst case, and no switching or correlation inequality for Latin squares is known. Route via the matching
measure (polynomial majorants of $\ln x$ against tree-like walk counts) was examined and rejected: precision $o(1/d)$
per vertex needs majorants of degree $\gg d$, i.e. cycles of length $\gg d$.

## 6. Open

* Prove ($*$); a first step is the correlation inequality $r_m\le b_m$ of §3 (it handles $m=o(n)$ only).
* Prove the typical-square property of §5.1 (fixed points of short words in the rows); it gives $\frac52+o(1)$ with this method.
* Decide whether $\sum_d\ln(n!p_d)-\ln L_n=O(n)$ (the data $0.118,0.116,0.188$ for $n=4,5,6$ are compatible with it).
