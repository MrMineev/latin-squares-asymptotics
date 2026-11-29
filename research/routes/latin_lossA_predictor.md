# Loss A and the predictor: the rule $q\propto1/M_w$ evaluated exactly; upper coefficient $<2.50$

Notation. $L_n$ = number of Latin squares of order $n$. `[P]` = `writeup/latin_squares.tex` (the paper);
`[A]` = `research/routes/latin_route_other.md`; `[R]` = `research/routes/latin_diag_ranges.md`;
`[BP]` = `research/routes/latin_route_bp.md`; `[KSS]` = Kwan–Sah–Sawhney, *Large deviations in random Latin
squares*, Bull. LMS 54 (2022), arXiv:2106.11932, used only through $\mathbb E\,I(X)\le n^2/2$ for large $n$
(`[P]`, Theorem "KSS" and the line after it). Everything is in nats.

This file is self-contained modulo the statements of `[P]` listed in Section 1, which are used as proved there.
Nothing here has been checked by anyone else.

## 0. Result

**Question asked.** Is "Loss A" (a term $-(1-s)/d$ in the cost density at scale $\lambda=ds\sim d$, total
$\frac12\cdot\frac nd$ per row) a loss of the estimate $\ln z\le\ln y+z/y-1$ of `[P]`, Step 3, which a better
predictor $y$ could recover, or a loss of the rule $q\propto 1/M_w$?

**Answers.**

1. **(Proved, Proposition 2.)** It is not a loss of the estimate. In a $d$-regular graph with no $4$-cycle
   through the column $u$ the cost of the rule at time $s$ is an explicit function $\rho_d(s)$ (Lemma 1),
   and the bound of `[P]` exceeds it by $g_d(s)$ with
   $$0\le g_d(s)\le\frac{50(1-s)}{d^2s^3}\qquad(ds\ge2).$$
   So at fixed $s$ the estimate of `[P]` is exact up to $O(d^{-2})$, and no predictor can gain a term of order
   $1/d$ there. Numerically $g_d(s)\approx\frac{1-s}{2(ds)^2}$ and $\rho_d(s)=\ln(ds)+O(d^{-2})$.
2. **(Heuristic + numerical, Section 2.4.)** It is not a loss of the rule either: the premise is wrong. In the
   tree-like model the true density at fixed $s$ is $\ln(ds)+O((ds)^{-2})$, not $\ln(ds)-(1-s)/d$. The two
   heuristic statements of `[A]`, §5 ("truth $=\ln(ds)-(1-s)(\frac1d-\frac1n)$ at scale $\lambda\sim d$" and
   "truth $=\ln^+\lambda$ at scale $\lambda=O(1)$") add up to the right total, but the first is too small by
   $\frac12\cdot\frac1d$ in total and the second too large by the same amount: the whole deficit sits at $\lambda=O(1)$. The terms of order $(1-s)/n$ are real but irrelevant for
   the constant of $n/d$.
3. **(Proved, Theorem 9; this is the new result.)** At scale $\lambda=O(1)$ the estimate of `[P]` *does* lose:
   $g_\infty(\lambda)=\lim g_d(\lambda/d)>0$, $\int_0^\infty g_\infty\approx0.326$. This loss is recovered
   **exactly** on any window $\theta<\lambda\le\Lambda$ by replacing the predictor by the exact evaluation of
   $\mathbb E\ln Z$ ("predictor $y=Z$") and paying for the $4$-cycles through $u$ with a second-difference
   (decoupling) lemma instead of the covariance lemma. With
   $$G(\theta,\Lambda)=\int_\theta^\Lambda g_\infty(\lambda)\,d\lambda,\qquad G(0.99,128)\approx0.26504,$$
   for all fixed $\theta\in(0,1)$, $\Lambda\ge1$:
   $$\boxed{\ \ln L_n\ \le\ n^2(\ln n-2)+\big(1+K_0^*-I(\theta)-G(\theta,\Lambda)\big)\,n\ln n+O_{\theta,\Lambda}(n\ln\ln n)\ }$$
   and $1+K_0^*-I(0.99)-G(0.99,128)<1+2.029-0.2719-0.2649=2.4922<\mathbf{2.50}$ (was $2.76$). As
   $\theta\to1,\Lambda\to\infty$ the coefficient tends to about $2.482$. The rule $q\propto1/M_w$ is unchanged.
   Caveat on the number: $G$ is a two-dimensional numerical integral evaluated in floating point by
   Gauss–Legendre/Simpson quadrature with convergence checks (Section 3.6); unlike $J$ and $I(\theta)$ in `[P]`
   it is not bracketed by monotone Riemann sums. The inequality with the symbol $G(\theta,\Lambda)$ is proved;
   the decimal value $0.2650$ is computed.
4. **(Remark after Theorem 2 of `[R]`.)** Partly done: the parameter $\eta$ (called $\varepsilon$ in `[R]`) is
   removed at the price of the error term $O(n\ln\ln n)$ instead of $O(n)$ (Theorem 9), and a single row bound
   valid for all $d$ is given in integral form (Proposition 10). Its closed form with error $O(1+n/d^{3/2})$ is
   **not** proved; the missing lemma is stated in Section 4, with numerical evidence that the natural closed
   form is $\min(\ln d,\frac12\ln n)$ for the logarithmic term, not $\ln d-\frac12\ln n$.

**What remains (Section 6).** The constant of $n/d$ is now $K_0^*-I(1)-G(1,\infty)\approx1.482$ against the
conjectured $\frac12$. The difference $\approx0.98$ is, to the best of my understanding, entirely the loss of
the rule $q\propto1/M_w$ at $\lambda=O(1)$; within the rule nothing more can be gained on $\lambda>1$
(the evaluation is exact in the tree limit). It cannot be attacked by a predictor.

## 1. Setting, and what is used from `[P]`

$G$ is a $d$-regular bipartite graph on columns $C$ and symbols $S$, $|C|=|S|=n$, $d\ge3$; $\sigma:C\to S$ a
perfect matching of $G$, $\pi=\sigma^{-1}$; $N(\cdot)$ neighbourhoods; $x\sim w$ adjacency. $(t_c)_{c\in C}$
i.i.d. uniform on $[0,1]$; columns are revealed in increasing order of $t$. For a column $u$ with $t_u=1-s$:
$\xi_x=\mathbf 1[t_x\ge t_u]$, $x\ne u$, are i.i.d. Bernoulli$(s)$; $w_0=\sigma(u)$, $W=N(u)\setminus\{w_0\}$,
$$M_w=1+\sum_{x\in N(w)\setminus\{u\}}\xi_x\ (w\in N(u)),\qquad A=\{w_0\}\cup\{w\in W:\xi_{\pi(w)}=1\},\qquad
N=|A|,\qquad Z=\sum_{w\in A}\frac1{M_w}.$$
The rule guesses $\sigma(u)=w$ with probability $q(w)=\frac{1/M_w}{Z}$, $w\in A$. $B_k$ denotes a
$\mathrm{Bin}(k,s)$ variable, $P_\lambda$ a Poisson variable, $\lambda=ds$, and
$$e_1=\mathbb E\tfrac1{1+B_{d-1}}=\tfrac{1-(1-s)^d}{ds},\quad e_2=\mathbb E\tfrac1{2+B_{d-2}},\quad
\mathcal E=e_1^2+e_2(1-e_1),\quad b=1/\mathcal E,\quad\beta=\mathbb E\ln(1+B_{d-1}),$$
$$\kappa=\mathbb E\tfrac1{(2+B_{d-3})^2(3+B_{d-3})^2},\qquad\kappa_0=\mathbb E\tfrac1{(1+B_{d-2})^2(2+B_{d-2})^2},$$
$$\varepsilon(\lambda)=\tfrac{1-e^{-\lambda}}\lambda,\quad\mathcal E_\infty=\varepsilon^2+\tfrac{(1-\varepsilon)^2}\lambda,\quad
\beta_\infty=\mathbb E\ln(1+P_\lambda),\quad I(\theta)=\int_0^\theta(2\beta_\infty+\ln\mathcal E_\infty)\,d\lambda .$$
$Q(G,\sigma)=\sum_uQ_u$, $Q^0(G,\sigma)=\sum_uc_0(u)$ with
$Q_u=\#\{(w',w):w',w\in W,\ w\ne w',\ \pi(w')\sim w\}$, $c_0(u)=\#\{w'\in W:\pi(w')\sim w_0\}$.
$a_\ell(G,\sigma)$ = number of $\sigma$-alternating cycles with $\ell$ columns.

Used from `[P]` (all proved there; (P7) rests on `[KSS]`):

* **(P1)** Gibbs: with $(P,G,\sigma)$ jointly distributed, $G$ a function of $P$,
  $H(\sigma\mid P)\le\mathbb E\sum_u(\ln M_{\sigma(u)}+\ln Z)$, and the truncated form (Proposition "truncated
  row bound", first two displays of its proof): for $s_0\in[0,1)$,
  $$H(\sigma\mid P)\le\mathbb E\sum_{u:\,t_u<1-s_0}\big(\ln M_{\sigma(u)}+\ln Z\big)+\ln2\sum_{\ell\ge2}s_0^\ell\,\mathbb E\,a_\ell(G,\sigma).$$
* **(P2)** $\mathbb E_\xi\ln M_{w_0}=\beta(s)$; $(d-1)s\,e_2=1-e_1$; $e_1\ge e_2$,
  $e_1-e_2\le\frac{1-s}{(d-1)d\,s^2}$ (Lemma "binid").
* **(P3)** Steps 3–5 of the proof of the row bound: for fixed $(G,\sigma,u)$ and $s$,
  $\mathbb E_\xi[\ln M_{w_0}+\ln Z]\le2\beta+\ln\mathcal E+b(1-s)\big(c_0(u)\,s\,\kappa_0+Q_u\,s^2\kappa\big)$.
* **(P4)** Covariance lemma with $I_1=I_2$: $\operatorname{Var}f(B_k)\le k\,s(1-s)\,\mathbb E\,\Delta f(B_{k-1})^2$;
  and $\kappa\le\frac1{(d-2)(d-1)d(d+1)s^4}$, $\kappa_0\le\frac6{(d-1)d(d+1)(d+2)s^4}$.
* **(P5)** Lemma "K0": $\tau_d:=\int_0^1(2\beta+\ln\mathcal E)ds\le\ln d-1+\frac{K_0^*}d+O(d^{-2})$,
  $K_0^*=\ln2\pi+J<2.029$. Lemma "A": $A_d(d^3+d^2)+A_d^0(d^2+2d)\le\ln d+O(1)$, where
  $A_d=\int_0^1b(1-s)s^2\kappa$, $A_d^0=\int_0^1b(1-s)s\kappa_0$.
* **(P6)** Proof of Lemma "I": $\beta(s)\ge\beta_\infty(ds)-s\ln2$; and for $s\le\frac12$,
  $\mathcal E(s)\ge\mathcal E_\infty(ds)-s$; $\mathcal E_\infty(\lambda)\ge\frac1{1+\lambda}$. Numerically $I(0.99)>0.2719$.
* **(P7)** Exchangeability (Lemma "exchangeability", its display (eq:prob)): for a uniform random Latin square,
  conditionally on the unordered set $\mathcal D$ of rows, for $M\in\mathcal D$ and a set of edges lying in
  exactly $j$ distinct rows other than $M$:
  $\Pr[\sigma_i=M\text{ and these edges lie in }G_i]\le\frac1n(\frac dn)^j$. Consequences:
  $\mathbb EQ(G_i,\sigma_i)\le d^3+d^2$, and for large $n$ ($\mathbb EI(X)\le n^2/2$) $\mathbb EQ^0(G_i,\sigma_i)\le d^2+2d$.
* **(P8)** Corollary "alt": for fixed $\theta\in(0,1)$, $d\ge d_0(\theta)$, $n$ large:
  $\sum_{\ell\ge2}(\theta/d)^\ell\,\mathbb Ea_\ell(G_i,\sigma_i)\le\frac{\theta^2}{1-\theta}+1+O_\theta(n/d^2)$.
* **(P9)** Proposition "dense row bound": for $4\le d\le n$,
  $H(\sigma_i\mid\sigma_{<i})\le n(\ln d-1)+\ln d-\frac12\ln n+29\frac nd$.

## 2. Diagnosis: where is Loss A?

### 2.1 The tree law and the exact cost of the rule

**Tree variables.** For $d\ge2$, $s\in(0,1)$ let $B_0\sim\mathrm{Bin}(d-1,s)$, and for $i=1,\dots,d-1$ let
$\chi_i\sim$ Bernoulli$(s)$, $B_i\sim\mathrm{Bin}(d-2,s)$, all independent. Put
$$Z_T=\frac1{1+B_0}+\sum_{i=1}^{d-1}\frac{\chi_i}{2+B_i},\qquad L_d(s)=\mathbb E\ln Z_T,\qquad
\rho_d(s)=\beta(s)+L_d(s)=\mathbb E\ln\Big(1+(1+B_0)\sum_i\frac{\chi_i}{2+B_i}\Big)\ \ge0 .$$
Poisson limit: $P_0,P_1,\dots\sim\mathrm{Po}(\lambda)$, $K\sim\mathrm{Po}(\lambda)$ independent,
$$\rho_\infty(\lambda)=\mathbb E\ln\Big(1+(1+P_0)\sum_{i=1}^K\frac1{2+P_i}\Big),\qquad
g_\infty(\lambda)=2\beta_\infty(\lambda)+\ln\mathcal E_\infty(\lambda)-\rho_\infty(\lambda).$$

**Lemma 1 (exact cost).** Let $(G,\sigma,u)$ be such that no $4$-cycle of $G$ passes through $u$ (for instance
$G$ of girth $\ge6$). Then, conditionally on $t_u=1-s$, $(M_{w_0},Z)$ has the law of $(1+B_0,Z_T)$ and
$\mathbb E_\xi[\ln M_{w_0}+\ln Z]=\rho_d(s)$.

*Proof.* The sets $N(w)\setminus\{u\}$, $w\in N(u)$, are pairwise disjoint (a common element $x$ gives the
$4$-cycle $u\,w\,x\,w'$), and $\pi(w)\in N(w)\setminus\{u\}$ for $w\in W$. So $M_{w_0}-1$, and the pairs
$(\xi_{\pi(w)},\,M_w-1-\xi_{\pi(w)})$, $w\in W$, are independent, with laws $\mathrm{Bin}(d-1,s)$ and
Bernoulli$(s)\otimes\mathrm{Bin}(d-2,s)$. (It is also the case $T_u=T^0_u=Q_u=c_0(u)=0$ of Lemma 3.) $\square$

**Formula (Frullani).** For $z>0$, $\ln z=\int_0^\infty(e^{-t}-e^{-tz})\frac{dt}t$, and
$\int_0^\infty|e^{-t}-e^{-tz}|\frac{dt}t=|\ln z|$, so by Fubini ($\mathbb E|\ln Z_T|<\infty$ since
$\frac1d\le Z_T\le d$) and independence,
$$L_d(s)=\int_0^\infty\Big(e^{-t}-\varphi_0(t)\big(1-s+s\,\varphi_1(t)\big)^{d-1}\Big)\frac{dt}t,\qquad
\varphi_0=\mathbb E\,e^{-t/(1+B_{d-1})},\ \varphi_1=\mathbb E\,e^{-t/(2+B_{d-2})},$$
$$\rho_\infty(\lambda)=\beta_\infty(\lambda)+\int_0^\infty\Big(e^{-t}-\varphi_0^\infty(t)\,e^{-\lambda(1-\varphi^\infty_1(t))}\Big)\frac{dt}t,\qquad
\varphi_0^\infty=\mathbb E\,e^{-t/(1+P_\lambda)},\ \varphi_1^\infty=\mathbb E\,e^{-t/(2+P_\lambda)}$$
(for the Poisson case $\mathbb E|\ln Z|\le\mathbb E[P_0+K]<\infty$, see Lemma 5). These are one-dimensional
sums inside a one-dimensional integral; all numbers below come from them.

### 2.2 The estimate of `[P]` is exact at fixed $s$ up to $O(d^{-2})$

Let $g_d(s)=\beta(s)+\ln\mathcal E(s)-L_d(s)=\big(2\beta+\ln\mathcal E\big)-\rho_d$: bound of `[P]` (without cycle terms)
minus the exact cost of the rule in the tree law.

**Proposition 2 (bulk tightness).** For $d\ge3$ and $s\in(0,1)$: $g_d(s)\ge0$; and if $ds\ge2$,
$$g_d(s)\le\frac{2(1-s)}{(ds)^2}+\frac{48(1-s)}{d^2s^3}\le\frac{50(1-s)}{d^2s^3}.$$
Hence for every $s_*\in[2/d,1)$: $\ \int_{s_*}^1g_d\,ds\le\dfrac{25}{d^2s_*^2}$, i.e. the part of the
$n/d$-constant lost by the estimate on $s\ge s_*$ is at most $\dfrac{25}{d\,s_*^2}\to0$.

*Proof.* In the tree law let $N=1+\sum_i\chi_i$ (so $N\sim1+B_{d-1}$, $\mathbb E\ln N=\beta$, $\mathbb E\frac1N=e_1$).

*Lower bound.* $\ln z\le\ln y+z/y-1$ with $y=N/b$ gives $L_d\le\beta+\ln\mathcal E+b\,\mathbb E[Z_T/N]-1$. Here
$\mathbb E\frac1{N(1+B_0)}=e_1^2$ by independence, and
$\mathbb E\frac{\chi_i}{N(2+B_i)}=s\,\mathbb E[\frac1N\mid\chi_i=1]\,e_2=s\,e_2^2$. So
$\mathbb E[Z_T/N]=e_1^2+(d-1)s\,e_2^2=e_1^2+e_2(1-e_1)=\mathcal E$ by (P2), and $g_d\ge0$. (This is Step 3–4 of
`[P]` with no cycle terms.)

*Upper bound.* $\ln z\ge\ln y+1-y/z$ with the same $y$ gives $L_d\ge\beta+\ln\mathcal E+1-\mathcal E\,\mathbb E[N/Z_T]$, so
$$g_d\le\mathcal E\,\mathbb E[N/Z_T]-1 .\tag{2.1}$$
Condition on $\chi=(\chi_i)$. Then $Z_T$ is a sum of $N$ independent variables: $Y_0=\frac1{1+B_0}$ and
$Y_i=\frac1{2+B_i}$ for the $N-1$ indices with $\chi_i=1$. Let $m=\mathbb E[Z_T\mid\chi]=e_1+(N-1)e_2$ and
$V=\operatorname{Var}(Z_T\mid\chi)=v_0+(N-1)v_1$, $v_0=\operatorname{Var}Y_0$, $v_1=\operatorname{Var}Y_1$. For $z,m>0$,
$$\frac1z=\frac1m-\frac{z-m}{m^2}+\frac{(z-m)^2}{m^2z}$$
(multiply out). Since $1+B_0\le d$ and $2+B_i\le d$, $Z_T\ge N/d$. Hence
$\mathbb E[\frac1{Z_T}\mid\chi]\le\frac1m+\frac{dV}{Nm^2}$. Now $m\ge Ne_2$ (as $e_1\ge e_2$), so $\frac Nm\le\frac1{e_2}$,
and $V\le Nv$ with $v=\max(v_0,v_1)$, so $\frac{dV}{m^2}\le\frac{dv}{Ne_2^2}$. Taking expectations,
$$\mathbb E\Big[\frac N{Z_T}\Big]\le\frac1{e_2}+\frac{d\,v\,e_1}{e_2^2}.\tag{2.2}$$
Estimates, for $\lambda=ds\ge2$, $d\ge3$: $e_1\le\frac1\lambda$; $e_2=\frac{1-e_1}{(d-1)s}\in[\frac1{2(d-1)s},\frac1{(d-1)s}]$,
in particular $e_2\ge\frac1{2\lambda}$; $\mathcal E\le e_1^2+e_2\le\frac1\lambda(\frac1\lambda+\frac d{d-1})\le\frac2\lambda$;
$\frac{\mathcal E}{e_2}=1+\frac{e_1(e_1-e_2)}{e_2}\le1+\frac1\lambda\cdot\frac{1-s}{(d-1)ds^2}\cdot2(d-1)s=1+\frac{2(1-s)}{\lambda^2}$
by (P2); and by (P4)
$$v_1\le(d-2)s(1-s)\kappa\le\frac{1-s}{(d-1)d(d+1)s^3},\qquad v_0\le(d-1)s(1-s)\kappa_0\le\frac{6(1-s)}{d(d+1)(d+2)s^3},$$
so $v\le\frac{6(1-s)}{\lambda^3}$. Insert in (2.1), (2.2):
$g_d\le\frac{2(1-s)}{\lambda^2}+\frac2\lambda\cdot d\cdot\frac{6(1-s)}{\lambda^3}\cdot\frac1\lambda\cdot4\lambda^2
=\frac{2(1-s)}{\lambda^2}+\frac{48(1-s)}{d^2s^3}$. Integrate $s^{-3}$ for the last claim. $\square$

So: **at the scale $\lambda\sim d$ the inequality $\ln z\le\ln y+z/y-1$ with $y=N/b$ loses $O(d^{-2})$ per
column, i.e. $O(n/d^2)$ per row. Loss A, if it exists, is not a loss of the estimate, and no predictor can
recover it.** By Lemma 1 this is a statement about every graph without $4$-cycles through $u$; for the Latin
leftover graph the cycle terms of `[P]` are of order $\frac{1-s}{sn}$ per column, which is $O(\ln d)$ per row
and does not touch the constant of $n/d$ on rows $d\le n^{1-o(1)}$.

### 2.3 Numbers (exact formulas of 2.1, floating point)

Fixed $s$, growing $d$ (columns: $d^2(\rho_d-\ln ds)$, $d^2(2\beta+\ln\mathcal E-\ln ds)$, and their difference
$d^2g_d$ against $\frac{1-s}{2s^2}$):

| $s$ | $d$ | $d^2(\rho_d-\ln ds)$ | $d^2(2\beta+\ln\mathcal E-\ln ds)$ | $d^2g_d$ | $\frac{1-s}{2s^2}$ |
|---|---|---|---|---|---|
| 0.25 | 100 | 1.384 | 7.361 | 5.977 | 6 |
| 0.25 | 400 | 1.090 | 7.088 | 5.999 | 6 |
| 0.5 | 100 | 0.024 | 1.024 | 0.9993 | 1 |
| 0.5 | 400 | 0.006 | 1.006 | 1.0000 | 1 |
| 0.75 | 100 | $-0.035$ | 0.188 | 0.2222 | 0.2222 |
| 0.75 | 400 | $-0.036$ | 0.186 | 0.2222 | 0.2222 |

So both the bound of `[P]` and the exact cost of the rule are $\ln(ds)+O_s(d^{-2})$, and
$g_d(s)=\frac{1-s}{2(ds)^2}(1+o(1))$ (computed, not proved; Proposition 2 proves the order).
The statement of `[A]` "$2\beta+\ln\mathcal E=\ln(ds)+O(d^{-2})$ for fixed $s$" is confirmed
(formally: $2\beta=2\ln ds+\frac{1-s}{ds}+O(d^{-2})$, $\ln\mathcal E=-\ln ds+\frac1d-\frac1{ds}+O(d^{-2})$).

Scale $\lambda=O(1)$ (Poisson limit):

| $\lambda$ | 0.25 | 0.5 | 1 | 2 | 4 | 8 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|---|---|
| $\rho_\infty$ | 0.1067 | 0.2192 | 0.4431 | 0.8410 | 1.4164 | 2.0842 | 2.7735 | 3.4659 | 4.1589 |
| $2\beta_\infty+\ln\mathcal E_\infty$ (`[P]`) | 0.1503 | 0.2853 | 0.5212 | 0.9005 | 1.4421 | 2.0917 | 2.7754 | 3.4664 | 4.1590 |
| $g_\infty$ | 0.0435 | 0.0662 | 0.0780 | 0.0595 | 0.0257 | 0.00745 | 0.00193 | 0.00049 | 0.00012 |
| $\lambda^2g_\infty$ | 0.003 | 0.017 | 0.078 | 0.238 | 0.410 | 0.477 | 0.494 | 0.499 | 0.4996 |

$\int_0^1g_\infty\approx0.0574$, $\int_1^{128}g_\infty\approx0.26426$, tail $\approx\frac1{2\cdot128}$, so
$\int_0^\infty g_\infty\approx0.326$. The exact constant of the rule in the tree model is therefore
$K_{\rm rule}=K_0^*-\int_0^\infty g_\infty\approx2.0269-0.326\approx1.70$, in agreement with the Monte Carlo
values $1.62,1.66,1.68$ for $d=30,60,120$ of `research/code/latin_ideal_rule.py` (finite-$d$ corrections).

### 2.4 Is Loss A a loss of the rule? (heuristic; nothing in this subsection is proved)

**Claim (heuristic).** In the tree-like model the true conditional entropy density at fixed $s$ is
$\ln(ds)+O((ds)^{-2})$, the same as the cost of the rule. There is no term $-(1-s)/d$.

*Argument 1 (the rule is the first Sinkhorn iterate).* Let $H$ be the residual graph on $U\cup\sigma(U)$. In
the Bethe approximation the edge marginals of a uniform perfect matching of $H$ are $x_{cw}=a_cb_w$ with
$a_c=1/\sum_{w\sim c}b_w$, $b_w=1/\sum_{c\sim w}a_c$. Starting from $a\equiv1$: $b_w=1/M_w$,
$a_u=1/\sum_{w\in A}1/M_w=1/Z$, so $a_ub_w=q(w)$: the rule of `[P]` is exactly one Sinkhorn sweep. The next
sweep replaces $b_w$ by $\big(\sum_{x\sim w}a_x\big)^{-1}$, where the $a_x\approx ds/N_x$ have relative
fluctuation $\sqrt{(1-s)/ds}$ and, in a tree, are independent over the $\approx ds$ columns $x\sim w$. So the
corrected weight of $w$ is $\frac1{M_w}(1+\epsilon_w)$ with $\epsilon_w$ of standard deviation
$\approx\sqrt{1-s}/(ds)$, and the Kullback–Leibler divergence between the corrected law and $q$ is
$\approx\frac12\operatorname{Var}\epsilon=\frac{1-s}{2(ds)^2}$. A term $(1-s)/d$ would need weights that differ
from $1/M_w$ by a relative amount of order $d^{-1/2}$; no finite number of sweeps produces that.

*Argument 2 (Bethe value of the residual graph).* $\ln\mathrm{pm}(H)\approx\max\{\sum_e-x_e\ln x_e+(1-x_e)\ln(1-x_e)\}$.
With $x_e\approx1/(ds)$ the second part is $-|U|+\frac12\sum_ex_e^2\approx-|U|+\frac{|U|}{2ds}$, and the first is
$\min_{a,b}\{\sum_{c\sim w}a_cb_w-|U|-\sum\ln a_c-\sum\ln b_w\}$, which by the choice $b_w=1/M_w$ (a first-order
error in $b$ gives a second-order error in the minimum) is $\sum_{c\in U}\ln Z_c+\sum_w\ln M_w$ up to
$O(|U|/(ds)^2)$. Its expectation per column is $\rho_d(s)=\ln(ds)+O(d^{-2})$. So
$$\tfrac1n\,\mathbb E\ln\mathrm{pm}(H)\approx s\ln(ds)-s+\tfrac1{2d}\qquad(s\gg1/d),$$
whose derivative in $s$, the true density, is $\ln(ds)$. At $s=1$ this is the Bethe value
$\ln d-1+\frac1{2d}$. The formula of `[A]` corresponds to $s\ln(ds)-s+\frac1d(1-s+\frac{s^2}2)$, which agrees
at $s=1$ and is larger by $\frac{(1-s)^2}{2d}$ for $s<1$.

*Numerical test (tree model, Monte Carlo with common random numbers; R1 = rule of `[P]`, R2 = $1/(M_w-1)$
with forcing, R4 = depth-4 cavity rule of `[BP]`, (1.2)).* Cost at fixed $s$:

| $d,s$ | $\ln ds$ | R1 | R2 $-$ R1 | R4 $-$ R1 | $-(1-s)/d$ (`[A]`) | $-\frac{1-s}{2(ds)^2}$ |
|---|---|---|---|---|---|---|
| 40, 0.5 | 2.99573 | 2.99511 | $-0.00005\pm0.00004$ | $-0.00088\pm0.00020$ | $-0.0125$ | $-0.0006$ |
| 40, 0.25 | 2.30259 | 2.30580 | $-0.00039\pm0.00016$ | $-0.0062\pm0.0005$ | $-0.0188$ | $-0.0038$ |
| 80, 0.5 | 3.68888 | 3.68917 | $+0.00001\pm0.00002$ | $-0.00015\pm0.00015$ | $-0.0063$ | $-0.00016$ |

The gain of a deeper rule at fixed $s$ scales like $(ds)^{-2}$, not like $1/d$ (from $d=40$ to $d=80$ at
$s=\frac12$ it drops by a factor $\approx5$, while $(1-s)/d$ halves). Depth 4 is only an upper bound for the
truth, so this is evidence, not proof.

*Consequence for the accounting of `[A]`, §5 and `[R]`, §4.* The sum rule
$\int_0^\infty(\rho_{\rm true}-\ln\lambda)\,d\lambda+(\text{bulk})=\frac12$ holds with bulk $=0$, so
$\int_0^\infty(\rho_{\rm true}-\ln\lambda)d\lambda=\frac12$, whereas $\rho=\ln^+\lambda$ gives $1$. So the true
density at $\lambda=O(1)$ is *not* $\ln^+\lambda$; it lies below it by a total of $\frac12$
(this is consistent with $\ln\lambda$ being a first-moment, i.e. annealed, value for $\lambda>1$, and with
`[BP]`, §6: the conditional entropy rises continuously from $0$ after the threshold). Revised table of the
constant of $n/d$ (beyond $n(\ln d-1)$), tree-like rows:

| part | value | status |
|---|---|---|
| bound of `[P]`: $K_0^*$ | 2.027 | proved (`[P]`) |
| truncation at $\lambda<1$: $-I(1)$ | $-0.277$ | proved (`[A]`, `[P]` §8) |
| estimate $\ln z\le\ln y+z/y-1$ on $\lambda>1$: $-G(1,\infty)$ | $-0.268$ | **proved here** (Theorem 9) |
| rule $q\propto1/M_w$ on $\lambda>1$, all at $\lambda=O(1)$ | $\approx+0.98$ above the truth $\frac12$ | open; not a predictor issue |
| scale $\lambda\sim d$ ("Loss A") | $0$ for the estimate (Prop. 2), $0$ for the rule (heuristic) | — |

So the split "Loss A $\approx0.5$ at $\lambda\sim d$, Loss B $\approx0.75$ at $\lambda=O(1)$" should read: estimate
$0.268$ at $\lambda=O(1)$ (now removed), rule $\approx0.98$ at $\lambda=O(1)$, nothing at $\lambda\sim d$.

## 3. The new bound: exact evaluation of the rule on $\theta<\lambda\le\Lambda$

Idea. The loss of Step 3 of `[P]` is the fluctuation of $Z$ given $N$, which is $O(1)$ when $\lambda=O(1)$.
The best predictor is $y=Z$ itself, i.e. one must compute $\mathbb E\ln Z$. In the tree law this is
$L_d(s)$. In a graph with $4$-cycles through $u$, $Z$ is the same function of *fewer* independent variables;
identifying two variables changes $\mathbb E\ln Z$ by $s(1-s)$ times a mixed second difference, which
vanishes unless both symbols involved are available. This costs $s^2$ or $s^3$ per $4$-cycle, which is
affordable as long as $s\le\Lambda/d$.

### 3.1 Decoupling lemma

For $(G,\sigma,u)$ let, with $w_0=\sigma(u)$, $W=N(u)\setminus\{w_0\}$:
$$T_u=\#\big\{(x,\{w,w'\}):x\in C\setminus\{u\},\ \sigma(x)\notin N(u),\ w\ne w'\in W,\ x\sim w,\ x\sim w'\big\},$$
$$T^0_u=\#\big\{(x,w):x\in C\setminus\{u\},\ \sigma(x)\notin N(u),\ w\in W,\ x\sim w_0,\ x\sim w\big\},$$
and $Q_u$, $c_0(u)$ as in Section 1. ($T_u+T^0_u+Q_u+c_0(u)$ is the number of $4$-cycles through $u$.)

**Lemma 3 (decoupling).** For every $d$-regular bipartite $G$ ($d\ge2$), perfect matching $\sigma$, column $u$
and $s\in(0,1)$,
$$\big|\mathbb E_\xi\ln Z-L_d(s)\big|\le2\ln2\cdot s(1-s)\Big[s^2\,T_u+s\,T^0_u+s\,Q_u+c_0(u)\Big].$$

*Proof.* A *slot* is a pair $(w,x)$ with $w\in N(u)$, $x\in N(w)\setminus\{u\}$; there are $d(d-1)$ slots. For
$\eta\in\{0,1\}^{\rm slots}$ put
$$F(\eta)=\ln\Big[\frac1{1+\sum_x\eta_{w_0,x}}+\sum_{w\in W}\frac{\eta_{w,\pi(w)}}{1+\sum_x\eta_{w,x}}\Big]$$
(the slot $(w,\pi(w))$ exists because $\pi(w)\in N(w)\setminus\{u\}$ for $w\in W$). Then $\ln Z=F(\eta)$ for
$\eta_{w,x}=\xi_x$, and if all $\eta_{w,x}$ are i.i.d. Bernoulli$(s)$ then $F(\eta)$ has the law of $\ln Z_T$,
so $\mathbb EF=L_d(s)$. Say that $w$ is *available* (in $\eta$) if $w=w_0$ or $\eta_{w,\pi(w)}=1$.

For a column $x\ne u$ let $S_x=\{w\in N(u):x\sim w\}=(w_1,\dots,w_m)$, ordered so that $w_1=\sigma(x)$ if
$\sigma(x)\in N(u)$ (then $\sigma(x)\in S_x$, and $\sigma(x)\ne w_0$ because $x\ne u$). We pass from the real
configuration to the independent one by a sequence of steps: for each $x$ with $m\ge2$, and for
$j=2,\dots,m$ in turn, the slot $(w_j,x)$ is *detached*, i.e. given a fresh independent Bernoulli$(s)$
variable. Before a step, the slots $(w_1,x)$ and $(w_k,x)$, $k\ge j$, carry one common variable; after it the
slot $(w_j,x)$ carries its own. Write $a$ for the common variable of the *group*
$\{(w_1,x)\}\cup\{(w_k,x):k>j\}$, $b$ for the value of the slot $(w_j,x)$, and $\zeta$ for all other
variables; $a,b,\zeta$ are independent. Before the step $b=a$, after it $b$ is independent of $a$. With
$F_{ab}=F(a,b,\zeta)$,
$$\mathbb E\,F(a,a,\zeta)-\mathbb E\,F(a,b,\zeta)=s(1-s)\,\mathbb E_\zeta\big[F_{11}-F_{10}-F_{01}+F_{00}\big]$$
(expand both sides: $sF_{11}+(1-s)F_{00}-s^2F_{11}-s(1-s)(F_{10}+F_{01})-(1-s)^2F_{00}$).

*(i) Dependence on $b$.* Since $j\ge2$, $x\ne\pi(w_j)$: the slot $(w_j,x)$ only enters the denominator
$1+\sum_{x'}\eta_{w_j,x'}$, and the availability of $w_j$ is a function of $\zeta$ (if $w_j\in W$ it is the
slot $(w_j,\pi(w_j))$, which belongs to another column). If $w_j$ is not available, $F$ does not depend on
$b$. If it is, changing $b$ from $0$ to $1$ multiplies one summand of the bracket by a factor in
$[\frac12,1]$ and leaves the others unchanged, so $|F_{a1}-F_{a0}|\le\ln2$ for $a=0,1$. Hence
$$|F_{11}-F_{10}-F_{01}+F_{00}|\le2\ln2\cdot\mathbf 1[w_j\text{ available}].$$

*(ii) Case I: $\sigma(x)\notin N(u)$.* Then no slot of the group is of the form $(w,\pi(w))$, so the group
variable $a$ only enters denominators of the group symbols $w_1,w_k$ ($k>j$), whose availability is a function
of $\zeta$. If none of them is available, $F$ does not depend on $a$ and the mixed difference is $0$. So
$$|F_{11}-F_{10}-F_{01}+F_{00}|\le2\ln2\sum_{w\in\{w_1\}\cup\{w_k:k>j\}}\mathbf 1[w_j\text{ and }w\text{ available}].$$
For two distinct symbols of $W$ the availability indicators are the slots $(w,\pi(w))$, $(w',\pi(w'))$ of two
different columns, hence independent Bernoulli$(s)$ at every stage: probability $s^2$. If one of the two is
$w_0$ the probability is $s$. Over the steps $j=2,\dots,m$ the pairs $(w_j,w)$ run through every unordered
pair of $S_x$ exactly once. Summing over the columns $x$ of Case I gives $s^2T_u+sT_u^0$ pairs-with-weights.

*(iii) Case II: $\sigma(x)=w_1\in N(u)$.* Use (i) only: $2\ln2\cdot\Pr[w_j\text{ available}]$, which is
$2\ln2\cdot s$ if $w_j\in W$ and $2\ln2$ if $w_j=w_0$. The pairs $(x,w_j)$, $j\ge2$, with $w_j\in W$ are the
pairs $(w',w)=(\sigma(x),w_j)$ counted by $Q_u$; those with $w_j=w_0$ are counted by $c_0(u)$.

Add the absolute values of the changes over all steps. $\square$

*Check.* Exact enumeration over $\xi$ for $K_{4,4}$, $K_{5,5}$ minus a perfect matching, the circulants
$\mathbb Z_6\{0,1,2\}$, $\mathbb Z_7\{0,1,3\}$, $\mathbb Z_7\{0,1,2,4\}$, $\mathbb Z_8\{0,1,3\}$,
$\mathbb Z_8\{0,1,2,5\}$, $\mathbb Z_9\{0,1,3\}$ and $2K_{3,3}$, every translation matching $\sigma$,
$s\in\{0.1,0.3,0.5,0.8\}$: the ratio $|\mathbb E\ln Z-L_d|/\text{bound}$ is at most $0.19$; for the three
graphs of girth $6$ the difference is $0$ to machine precision (Lemma 1). Example: $K_{4,4}$, $s=\frac12$:
$\mathbb E\ln Z=0$, $L_4=-0.0880$, bound $2.079$.

### 3.2 The counts $T$, $T^0$ in the leftover graph of a random Latin square

**Lemma 4.** Let $X$ be a uniform random Latin square, $G_i,\sigma_i$, $d=n-i+1$ as in `[P]`, and
$T=\sum_uT_u$, $T^0=\sum_uT^0_u$. Then
$$\mathbb E\,T(G_i,\sigma_i)\le\frac{d^4}2+d^3+\frac{2d^2}{n^2}\mathbb E\,I(X),\qquad\mathbb E\,T^0(G_i,\sigma_i)\le d^3+d^2 .$$
For large $n$ the first bound is at most $\frac{d^4}2+d^3+d^2$ (`[KSS]`).

*Proof.* Fix the unordered set $\mathcal D$ of rows and $M\in\mathcal D$, and use (P7).

$T$: a configuration is $(u,x,\{w,w'\})$ with $x\ne u$, $w\ne w'$, $w,w'\ne M(u)$, $M(x)\notin\{w,w'\}$ (this
follows from $\sigma(x)\notin N(u)\ni w,w'$), and the four edges $uw,uw',xw,xw'$ in $G$. None of them is in
$M$. Two edges with a common vertex lie in different rows, so the only possible coincidences of rows are
$\mathrm{row}(uw)=\mathrm{row}(xw')$ and $\mathrm{row}(uw')=\mathrm{row}(xw)$. Four distinct rows ($j=4$): at
most $n\cdot n\cdot\binom n2\le\frac{n^4}2$ configurations. Exactly one coincidence ($j=3$): name the symbols
so that $\mathrm{row}(uw)=\mathrm{row}(xw')=\rho$; then $x=\rho^{-1}(w')$ is determined by $(u,w,w')$: at most
$n^3$ configurations. Both coincidences ($j=2$): the rows $\rho,\rho'$ and the columns $u,x$ form an
intercalate; each intercalate gives $2$ configurations (the choice of $u$): at most $2I$. Summing over the
$n$ choices of $M$ with the probabilities $\frac1n(\frac dn)^j$:
$\mathbb E[T\mid\mathcal D]\le\frac{n^4}2(\frac dn)^4+n^3(\frac dn)^3+2I(\frac dn)^2$.

$T^0$: a configuration is $(u,x,w)$, $x\ne u$, $w\ne M(u)$, $M(x)\ne w$, with $uw$, $xM(u)$, $xw$ in $G$; none
is in $M$. $\mathrm{row}(xw)$ differs from the rows of the other two edges. Three distinct rows: at most $n^3$
configurations. $\mathrm{row}(uw)=\mathrm{row}(xM(u))=\rho$: $x=\rho^{-1}(M(u))$ is determined by $(u,w)$: at
most $n^2$. So $\mathbb E[T^0\mid\mathcal D]\le n^3(\frac dn)^3+n^2(\frac dn)^2$. $\square$

*Check.* All reduced Latin squares of order $4$ and $5$ (which, with a uniform permutation of rows and
columns, give the uniform square; the counts are invariant under column permutations), every $d$, every choice
of $M$ and of the $(d-1)$-subset: both bounds hold for each square separately. E.g. $n=5,d=4$:
$\mathbb ET=6.43\le196.6$, $\mathbb ET^0=8.57\le80$ (the bounds are of random-graph order and wasteful for small $n$).

### 3.3 Poisson comparison

**Lemma 5.** For $d\ge3$, $s\in(0,1)$, $\lambda=ds$:
$\ |\rho_d(s)-\rho_\infty(\lambda)|\le4\lambda(\lambda+2)^{3/2}d^{-1/2}$. Hence for $0\le\theta<\Lambda\le d$,
$$\Big|\int_{\theta/d}^{\Lambda/d}\rho_d(s)\,ds-\frac1d\int_\theta^\Lambda\rho_\infty(\lambda)\,d\lambda\Big|\le\frac{2\Lambda^2(\Lambda+2)^{3/2}}{d^{3/2}}.$$

*Proof.* $\rho_d(s)=\mathbb E\psi(B_0;B_1,\dots,B_{K'})$ and $\rho_\infty(\lambda)=\mathbb E\psi(P_0;P_1,\dots,P_K)$,
where $\psi(m_0;m_1,\dots,m_k)=\ln(1+(1+m_0)\sum_{i\le k}\frac1{2+m_i})$, $K'\sim\mathrm{Bin}(d-1,s)$,
$B_0\sim\mathrm{Bin}(d-1,s)$, $B_i\sim\mathrm{Bin}(d-2,s)$ ($i\ge1$), $K,P_i\sim\mathrm{Po}(\lambda)$, independent.
A Bernoulli$(s)$ and a $\mathrm{Po}(s)$ variable have total variation distance $s(1-e^{-s})\le s^2$; total
variation is subadditive for sums of independent variables, and $\mathrm{Po}(\mu)$, $\mathrm{Po}(\mu')$ are at
distance $\le|\mu-\mu'|$. So $d_{TV}(\mathrm{Bin}(d-1,s),\mathrm{Po}(\lambda))\le ds^2+s=\frac{\lambda^2+\lambda}d$
and $d_{TV}(\mathrm{Bin}(d-2,s),\mathrm{Po}(\lambda))\le\frac{\lambda^2+2\lambda}d$. Couple $(B_0,P_0)$, $(K',K)$ and
$(B_i,P_i)$, $i\ge1$, maximally and independently. The event $F$ that $B_0\ne P_0$ or $K'\ne K$ or
$B_i\ne P_i$ for some $i\le K$ has probability at most
$\frac{2(\lambda^2+\lambda)+\lambda(\lambda^2+2\lambda)}d=\frac{\lambda^3+4\lambda^2+2\lambda}d$, and off $F$ the two values of
$\psi$ coincide. Further $0\le\psi\le\ln(1+m_0)+\ln(1+k)\le m_0+k$, and
$\mathbb E(B_0+K')^2\le4(\lambda+\lambda^2)$, $\mathbb E(P_0+K)^2\le4(\lambda+\lambda^2)$. By Cauchy–Schwarz
$|\rho_d-\rho_\infty|\le\sqrt{\Pr F}\cdot4\sqrt{\lambda+\lambda^2}\le4\lambda\sqrt{(\lambda^2+4\lambda+2)(\lambda+1)/d}\le4\lambda(\lambda+2)^{3/2}d^{-1/2}$.
Integrate over $\lambda\le\Lambda$. $\square$

**Lemma 6.** If $\Lambda\ge1$ and $d\ge2\Lambda(1+\Lambda)$, then
$\ \int_0^{\Lambda/d}(2\beta+\ln\mathcal E)\,ds\ge\frac1d\int_0^\Lambda(2\beta_\infty+\ln\mathcal E_\infty)\,d\lambda-\frac{\Lambda^2(\Lambda+2)}{d^2}$.

*Proof.* By (P6), for $s\le\Lambda/d\le\frac12$: $\beta(s)\ge\beta_\infty(ds)-s\ln2$ and
$\mathcal E(s)\ge\mathcal E_\infty(ds)\,(1-s(1+\Lambda))$ with $s(1+\Lambda)\le\frac12$; and $\ln(1-x)\ge-2\ln2\cdot x$ on
$[0,\frac12]$. So $2\beta+\ln\mathcal E\ge(2\beta_\infty+\ln\mathcal E_\infty)(ds)-2\ln2\,(2+\Lambda)s$; integrate
($\ln2\le1$). $\square$

### 3.4 Row bounds

**Proposition 7 (general graphs).** Let $(P,G,\sigma)$ be jointly distributed, $G$ a function of $P$, $G$ a
$d$-regular bipartite graph on $n+n$ vertices, $d\ge3$, $\sigma$ a perfect matching of $G$. For
$0\le s_0\le s_1\le1$,
$$\begin{aligned}H(\sigma\mid P)\le{}&n\int_{s_0}^{s_1}\rho_d\,ds+n\int_{s_1}^1(2\beta+\ln\mathcal E)\,ds
+\int_{s_1}^1b(1-s)\big(s^2\kappa\,\mathbb EQ+s\kappa_0\,\mathbb EQ^0\big)ds\\
&+2\ln2\Big[\gamma_3\,\mathbb ET+\gamma_2\,(\mathbb ET^0+\mathbb EQ)+\gamma_1\,\mathbb EQ^0\Big]
+\ln2\sum_{\ell\ge2}s_0^\ell\,\mathbb Ea_\ell(G,\sigma),\end{aligned}$$
where $\gamma_k=\int_{s_0}^{s_1}s^k(1-s)\,ds\le\frac{s_1^{k+1}}{k+1}$.

*Proof.* (P1) with $s_0$. For a column $u$ with $t_u=1-s$, $s\in(s_0,s_1]$: $\mathbb E_\xi\ln M_{w_0}=\beta(s)$ (P2)
and $\mathbb E_\xi\ln Z\le L_d(s)+2\ln2\,s(1-s)[s^2T_u+sT^0_u+sQ_u+c_0(u)]$ (Lemma 3); for $s\in(s_1,1)$ use (P3).
Integrate over $s$ ($t_u$ is uniform), sum over $u$, take the expectation over $(G,\sigma)$. $\square$

For $s_0=s_1$ this is the truncated row bound of `[P]`; for $s_1=1$ and a graph of girth $\ge6$ it is the exact
cost of the rule.

**Proposition 8 (Latin squares, sparse rows).** Fix $\theta\in(0,1)$ and $\Lambda\ge1$. There is
$d_1(\theta,\Lambda)$ such that for $d_1\le d\le n$ and all large $n$,
$$H(\sigma_i\mid\sigma_1,\dots,\sigma_{i-1})\le n(\ln d-1)+\big(K_0^*-I(\theta)-G(\theta,\Lambda)\big)\frac nd+\ln d
+O_{\theta,\Lambda}\Big(1+\frac n{d^{3/2}}\Big),$$
$$G(\theta,\Lambda)=\int_\theta^\Lambda g_\infty(\lambda)\,d\lambda=\int_\theta^\Lambda\big(2\beta_\infty+\ln\mathcal E_\infty-\rho_\infty\big)\,d\lambda .$$

*Proof.* Proposition 7 with $P=(\sigma_1,\dots,\sigma_{i-1})$, $s_0=\theta/d$, $s_1=\Lambda/d$,
$d\ge\max(d_0(\theta),2\Lambda(1+\Lambda))$.

*Main terms.* By (P5) and Lemma 6,
$n\int_{s_1}^1(2\beta+\ln\mathcal E)=n\tau_d-n\int_0^{s_1}\le n(\ln d-1)+\frac nd\big[K_0^*-\int_0^\Lambda(2\beta_\infty+\ln\mathcal E_\infty)\big]+O_\Lambda(\frac n{d^2})$.
By Lemma 5, $n\int_{s_0}^{s_1}\rho_d\le\frac nd\int_\theta^\Lambda\rho_\infty+2\Lambda^2(\Lambda+2)^{3/2}\frac n{d^{3/2}}$. The sum of the two
brackets is $K_0^*-\int_0^\theta(2\beta_\infty+\ln\mathcal E_\infty)-\int_\theta^\Lambda(2\beta_\infty+\ln\mathcal E_\infty-\rho_\infty)=K_0^*-I(\theta)-G(\theta,\Lambda)$.

*Cycle terms.* The integrands of $A_d$, $A_d^0$ are non-negative, so by (P5), (P7) the third term is at most
$A_d(d^3+d^2)+A_d^0(d^2+2d)\le\ln d+O(1)$. By Lemma 4 and (P7), for large $n$ and $d\ge4$,
$$2\ln2\Big[\frac{\Lambda^4}{4d^4}\Big(\frac{d^4}2+d^3+d^2\Big)+\frac{\Lambda^3}{3d^3}\big(2d^3+2d^2\big)+\frac{\Lambda^2}{2d^2}\big(d^2+2d\big)\Big]
\le2\ln2\Big[\frac{\Lambda^4}4+\Lambda^3+\Lambda^2\Big].$$
*Truncation.* (P8): at most $\ln2\,(\frac{\theta^2}{1-\theta}+1)+O_\theta(n/d^2)$. $\square$

**Theorem 9 (coefficient).** For all fixed $\theta\in(0,1)$ and $\Lambda\ge1$,
$$\ln L_n\le n^2(\ln n-2)+\big(1+K_0^*-I(\theta)-G(\theta,\Lambda)\big)\,n\ln n+O_{\theta,\Lambda}(n\ln\ln n).$$
With a second parameter $\eta\in(0,1)$ the same holds with coefficient
$1+K_0^*-I(\theta)-G(\theta,\Lambda)+\frac\eta2$ and error $O_{\theta,\Lambda,\eta}(n)$.

*Proof.* $\ln L_n=\sum_iH(\sigma_i\mid\sigma_{<i})$ and $\sum_{d\le n}n(\ln d-1)=n^2(\ln n-2)+\frac12n\ln n+O(n)$.
Let $K=K_0^*-I(\theta)-G(\theta,\Lambda)$; numerically $K\approx1.49>0$.

Rows with $d\ge n/\ln n$: (P9). $\sum(\ln d-\frac12\ln n)\le\frac12n\ln n$ and
$\sum_{n/\ln n\le d\le n}\frac{29n}d\le29n(\ln\ln n+1)$.
Rows with $d_1\le d<n/\ln n$: Proposition 8. $\sum K\frac nd\le Kn(\ln n+1)$; $\sum\ln d\le\frac n{\ln n}\ln n=n$;
$\sum O(1+nd^{-3/2})=O(n)$.
Rows with $d<d_1$: Brégman, $\frac nd\ln d!=n(\ln d-1)+O_{\theta,\Lambda}(n)$ each, $O_{\theta,\Lambda}(1)$ rows.
Total coefficient: $\frac12+\frac12+K$. For the second statement split at $d=\eta n$ instead, exactly as in the
proof of Theorem "improved" of `[P]`. $\square$

### 3.5 Remarks on the proof

* Lemma 3 is a first-order bound in the number of $4$-cycles with crude constants ($|{\rm mixed\ difference}|\le2\ln2$).
  This is why $\Lambda$ must stay bounded: the error is $O(\Lambda^4)$ per row. It does not matter, because
  $g_\infty(\lambda)\sim\frac1{2\lambda^2}$ and the tail $\int_\Lambda^\infty g_\infty\approx\frac1{2\Lambda}$ is small.
  A version with decay in $\lambda$ (mixed difference $O(\lambda^{-4})$) would allow $\Lambda=\infty$ and gain
  $\frac1{2\Lambda}$ more; not done.
* `[KSS]` enters exactly as in `[P]`: through $\mathbb EQ^0\le d^2+2d$, through (P8), and through the last term
  of Lemma 4. Without it the term $\gamma_1\mathbb EQ^0\le\frac{\Lambda^2}{2d^2}n(d-1)$ would be of order $n/d$.
* The numbers $d_0(\theta)$, $d_1(\theta,\Lambda)$ and the $O$-constants are not made explicit; like `[P]`, the
  theorem is asymptotic.
* I did not examine the analogous statement for $1$-factorizations of $K_N$.

### 3.6 The value of $G$

$G(\theta,\Lambda)$ was computed from the formulas of Section 2.1: the $t$-integral by Simpson's rule in
$x=\ln t\in[-40,12]$ ($5201$ nodes; refinement to $[-45,14]$ with $23601$ nodes changes $\rho_\infty$ by less
than $10^{-11}$), Poisson sums truncated at $\lambda+12\sqrt{\lambda+1}+40$, the $\lambda$-integral by
Gauss–Legendre on $22$ panels with $8$ and with $16$ nodes (agreement to $10^{-6}$). Cross-checks:
the finite-$d$ formula against exact enumeration of the tree law for $d=3,4,5$ (agreement $10^{-14}$);
$\rho_\infty(1)=0.44310$, $\rho_\infty(3)=1.16037$ against Monte Carlo with $2\cdot10^6$ samples
($0.44340\pm0.00031$, $1.16111\pm0.00040$); $I(0.99)=0.27196$, $I(1)=0.27715$ by the same code against
$>0.2719$, $>0.2771$ of `[P]`.

| $\Lambda$ | 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|
| $G(0.99,\Lambda)$ | 0.20742 | 0.23781 | 0.25333 | 0.26113 | 0.26504 |
| $G(1,\Lambda)$ | 0.20664 | 0.23703 | 0.25255 | 0.26035 | 0.26426 |

Coefficient of Theorem 9: with the bounds of `[P]` ($K_0^*<2.029$, $I(0.99)>0.2719$) and
$G(0.99,128)>0.2649$: $1+2.029-0.2719-0.2649=2.4922$. With plain quadrature values
($K_0^*=2.02695$, $I(0.99)=0.27196$, $G=0.26504$): $2.4900$. Limit $\theta\to1$, $\Lambda\to\infty$:
$1+2.02695-0.27715-0.2682\approx2.482$.

This is floating-point quadrature, not interval arithmetic and not a monotone Riemann bound. A certified
lower bound for $G$ needs an enclosure of $\rho_\infty$ on a grid plus a Lipschitz bound in $\lambda$; the margin
to $2.50$ is $0.008$ in the coefficient, i.e. a relative error of $3\%$ in $G$ would still be harmless.

## 4. The Remark after Theorem 2 of `[R]`: one row bound for all $d$

**What is proved.** (a) Theorem 9: $\eta$ is removed, with error $O(n\ln\ln n)$. (b) An integral form:

**Proposition 10.** In the setting of Proposition 8 (uniform Latin square, row with $d$ rows left, $4\le d\le n$,
$n$ large), let $D_1(s)=2\beta+\ln\mathcal E+\frac{b(1-s)}n\big(s^2\kappa(d^3+d^2)+s\kappa_0(d^2+2d)\big)$ and
$D_2(s)=2\beta(s)-\beta_n(s)+\ln\Psi(s)$, where $\beta_n=\mathbb E\ln(1+B_{n-1})$ and $\Psi$ is the function of
Step E of the proof of Proposition "dense row bound" of `[P]`. Then for $0\le s_0\le s_1\le1$
$$H(\sigma_i\mid\sigma_{<i})\le n\int_{s_0}^{s_1}\rho_d\,ds+2\ln2\,[\dots]+n\int_{s_1}^1\min\big(D_1(s),D_2(s)\big)\,ds+\ln2\sum_\ell s_0^\ell\,\mathbb Ea_\ell,$$
with the bracket of Proposition 7.

*Proof.* For each $s$, both $D_1(s)$ and $D_2(s)$ are upper bounds for the average over $u$ and over
$(G_i,\sigma_i)$ of $\mathbb E_\xi[\ln M_{w_0}+\ln Z]$ at $t_u=1-s$: $D_1$ by (P3), (P7); $D_2$ by Steps A–E of the
proof of Proposition "dense row bound" of `[P]`, which are pointwise in $s$ (Jensen's inequality is applied to
the average over $(G,\sigma)$, $u$ and $\xi$ at fixed $s$; $\mathbb E\ln N=\beta(s)$, $\mathbb E\ln T=\beta_n(s)$).
So is their minimum. $\square$

**What is not proved.** A closed form
$n(\ln d-1)+K\frac nd+(\text{logarithmic term})+O(1+n/d^{3/2})$ valid for all $d$, which would give the error
$O(n)$ in Theorem 9 without $\eta$. Step F of `[P]` bounds $\Psi\le\frac nd[1-\frac{1-\delta}m+\frac{11}{m^2}+\frac{11}d]$
($m=ds$, $\delta=d/n$); the term $\frac{11}d$ alone costs $11\frac nd$ per row, so Step F is too crude for the
constant of $n/d$. **Missing lemma:** for $s\ge\Lambda/d$,
$$D_2(s)\le2\beta+\ln\mathcal E+\frac{1-s}{2sn}(1+o(1))+\frac{C(1-s)}{(ds)^2},$$
with no term of order $1/d$. Numerical evidence (exact evaluation of $\Psi$, $\beta_n$; columns: $\frac{sn}{1-s}(D_1-2\beta-\ln\mathcal E)$ and the same for $D_2$):

| $n,d$ | $s=10/d$ | $s=0.05$ | $s=0.2$ | $s=0.5$ | $s=0.8$ |
|---|---|---|---|---|---|
| $10^4,100$ | 1.26 / 19.1 | 1.36 / 54.5 | 1.13 / 6.91 | 1.06 / 2.69 | 1.05 / 1.82 |
| $10^5,100$ | 1.26 / 185.7 | 1.36 / 545 | 1.13 / 63.7 | 1.06 / 21.8 | 1.05 / 13.3 |
| $10^5,1000$ | 1.24 / 20.1 | 1.04 / 2.75 | 1.01 / 1.02 | 1.01 / 0.707 | 1.00 / 0.630 |
| $10^4,1000$ | 1.24 / 2.45 | 1.04 / 0.753 | 1.01 / 0.561 | 1.01 / 0.526 | 1.00 / 0.517 |
| $10^4,5000$ | 1.24 / 0.766 | 1.01 / 0.510 | 1.00 / 0.503 | 1.00 / 0.502 | 1.00 / 0.501 |

This fits $D_1-(2\beta+\ln\mathcal E)\approx\frac{1-s}{sn}$ and
$D_2-(2\beta+\ln\mathcal E)\approx\frac{1-s}{2sn}+\frac{c(s)(1-s)}{(ds)^2}$ with $c(s)$ between $1$ and $3$ in the
table: the dense predictor halves the $4$-cycle term but pays a term of order $(1-s)/(ds)^2$, so it is better
only for $s\gtrsim n/d^2$. Consequently (heuristically)
$n\int_{\Lambda/d}^1\min(D_1,D_2)-n\int_{\Lambda/d}^1(2\beta+\ln\mathcal E)\approx\min(\ln d,\frac12\ln n)+O(1)$: for
$d\le\sqrt n$ the predictor $N/|U|$ gives nothing, and the conjectural closed form is
$$n(\ln d-1)+K\frac nd+\min\big(\ln d,\tfrac12\ln n\big)+O(1+n/d^{3/2}),$$
not "$\ln d-\frac12\ln n$" as in the Remark of `[R]` (the negative logarithmic term of Proposition "dense row
bound" for $d<\sqrt n$ is paid for by its constant $29$). For the coefficient of $n\ln n$ the two forms are
equivalent, since the logarithmic term matters only for $d\ge n^{1-o(1)}$. Not proved.

## 5. Checks performed

1. **Lemma 1 / formulas of 2.1.** Frullani formula for $L_d$ against exact enumeration of the tree law
   ($d=3,4,5$, several $s$): equal to $10^{-14}$. Lemma 1 on $\mathbb Z_7\{0,1,3\}$ (Heawood),
   $\mathbb Z_8\{0,1,3\}$, $\mathbb Z_9\{0,1,3\}$ (girth 6): $\mathbb E_\xi\ln Z=L_3(s)$ exactly.
2. **Proposition 2.** $0\le g_d\le50(1-s)/(d^2s^3)$ on the table of 2.3 (e.g. $d=100$, $s=0.5$:
   $g_d=1.0\cdot10^{-4}$, bound $2\cdot10^{-2}$).
3. **Lemma 3.** Section 3.1 (nine graphs, all translation matchings, four values of $s$; worst ratio $0.19$).
4. **Lemma 4.** Section 3.2 (all Latin squares of order $4,5$ through the reduced ones).
5. **Proposition 7 with $\sigma$ uniform, so that $H=\ln\mathrm{pm}$.** All perfect matchings enumerated,
   exact $\mathbb ET,\mathbb ET^0,\mathbb EQ,\mathbb EQ^0,\mathbb Ea_\ell$; $(s_0,s_1)\in\{(0,1),(0,0.5),(0.15,0.6),(0.3,1),(0.25,0.25)\}$:

   | graph | $n,d$ | $\ln\mathrm{pm}$ | $(0,1)$ | $(0,0.5)$ | $(0.15,0.6)$ | $(0.3,1)$ | $(0.25,0.25)$ |
   |---|---|---|---|---|---|---|---|
   | $K_{4,4}$ | 4,4 | 3.178 | 8.469 | 5.381 | 6.018 | 7.940 | 3.544 |
   | $K_{5,5}$ | 5,5 | 4.787 | 16.02 | 9.173 | 10.64 | 15.23 | 5.459 |
   | $K_{5,5}-$PM | 5,4 | 3.784 | 9.799 | 6.178 | 6.903 | 9.232 | 4.212 |
   | $K_{6,6}-$PM | 6,5 | 5.580 | 19.06 | 10.50 | 12.29 | 18.21 | 6.314 |
   | $\mathbb Z_6\{0,1,2\}$ | 6,3 | 2.996 | 5.246 | 4.282 | 4.428 | 4.892 | 3.568 |
   | $\mathbb Z_7\{0,1,3\}$ | 7,3 | 3.178 | 3.759 | 3.827 | 3.747 | 3.605 | 3.799 |
   | $\mathbb Z_7\{0,1,2,4\}$ | 7,4 | 4.970 | 10.62 | 7.329 | 7.948 | 10.06 | 5.570 |
   | $\mathbb Z_8\{0,1,3\}$ | 8,3 | 3.497 | 4.296 | 4.374 | 4.278 | 4.090 | 4.323 |
   | $\mathbb Z_8\{0,1,2,5\}$ | 8,4 | 5.561 | 11.12 | 7.987 | 8.558 | 10.54 | 6.277 |
   | $\mathbb Z_9\{0,1,3\}$ | 9,3 | 3.807 | 4.833 | 4.920 | 4.809 | 4.575 | 4.848 |
   | $\mathbb Z_9\{0,1,2,5\}$ | 9,4 | 6.105 | 11.32 | 8.507 | 8.994 | 10.74 | 6.940 |
   | $2K_{3,3}$ | 6,3 | 3.584 | 7.381 | 5.367 | 5.751 | 6.861 | 3.961 |
   | $2K_{4,4}$ | 8,4 | 6.356 | 16.94 | 10.76 | 12.04 | 15.88 | 7.088 |

   No violation. On dense small graphs the decoupling error with $s_1=1$ is large (the lemma is meant for
   $s_1=\Lambda/d$); on the graphs of girth $6$ the columns $(0,1)$ and $(0.3,1)$ beat the bound of `[P]`
   (last column, which is `[P]`'s truncated bound with $s_0=0.25$), as they should.
6. **Poisson limit and $G$.** Section 3.6.
7. **Heuristic 2.4.** Monte Carlo table there.

Scripts (short Python/numpy, a few seconds to a few minutes each; not committed): `g.py` (formulas of 2.1),
`G2.py` ($G$, $I$), `validate.py`, `test_decouple.py`, `test_exch.py`, `test_chain.py`, `depth4.py`,
`unified.py`. The core of `g.py`:

```python
X=np.linspace(-40,12,5201); T=np.exp(X); DX=X[1]-X[0]
def ElnZ(lap):                      # lap = E exp(-t Z) on the grid; Simpson for int (e^-t - lap) dx
    f=np.exp(-T)-lap; w=np.ones_like(X); w[1:-1:2]=4; w[2:-1:2]=2; return (w*f).sum()*DX/3
def rho_inf(lam):
    J=np.arange(int(lam+12*math.sqrt(lam+1)+40)); p=poisson.pmf(J,lam)
    phi0=(p*np.exp(-T[:,None]/(1+J))).sum(1); phi1=(p*np.exp(-T[:,None]/(2+J))).sum(1)
    return (p*np.log(1+J)).sum()+ElnZ(phi0*np.exp(-lam*(1-phi1)))
def rho_d(d,s):
    J=np.arange(d); p0=binom.pmf(J,d-1,s); J2=np.arange(d-1); p1=binom.pmf(J2,d-2,s)
    phi0=(p0*np.exp(-T[:,None]/(1+J))).sum(1); phi1=(p1*np.exp(-T[:,None]/(2+J2))).sum(1)
    return (p0*np.log(1+J)).sum()+ElnZ(phi0*(1-s+s*phi1)**(d-1))
```

## 6. What remains open, and why

1. **The rule at $\lambda=O(1)$: about $0.98$ of the $n/d$-constant.** After Theorem 9 the constant is
   $K_0^*-I(1)-G(1,\infty)\approx1.482$; the conjectured truth is $\frac12$. On $\lambda>1$ the evaluation of the
   rule is now exact in the tree limit, so within $q\propto1/M_w$ nothing is left to gain there; on $\lambda<1$
   the truncation already gives cost $\approx0$. The remainder is the Kullback–Leibler divergence between the
   true conditional law and $q$ at $\lambda=O(1)$, where a column has $O(1)$ available symbols and the first
   Sinkhorn sweep is not accurate (forced symbols, $M_w-1$ versus $M_w$, the fluctuations of the $N_x$).
   Any progress needs a different rule: `[BP]` reports tree constants about $1.35,0.8,0.63,0.57$ for the
   cavity rules of depth $2,4,6,8$. The decoupling Lemma 3 is the kind of perturbation lemma asked for in
   `[BP]`, §8.2(a) — "cost on a neighbourhood with cycles minus cost on the tree $\le$ explicit weight" — and
   its proof does not use the form of the rule beyond two properties: (i) changing one indicator changes the
   cost by a bounded amount, (ii) the cost does not depend on a variable attached to an unavailable symbol.
   For the depth-2 rule $1/(M_w-1)$ with forcing, (i) would have to be re-examined (when some $M'_w$ changes
   between $0$ and $1$ a symbol becomes forced and the cost jumps); for depth $k$ the relevant configurations are all cycles of length $\le2k$ through
   $u$ with their intersection pattern with $\sigma$, for which exchangeability gives random-graph first
   moments only when the rows used are distinct (as in Lemma "altcount" of `[P]`). I did not attempt this:
   it is outside the assigned line (rule unchanged).
2. **Loss A.** Proposition 2 settles the estimate. That the true density at fixed $s$ is
   $\ln(ds)+O((ds)^{-2})$ (Section 2.4) is not proved; a proof would need the convergence of the residual
   matching measure to the Bethe/cavity description (`[BP]`, §7). It is not needed for any upper bound.
3. **Certified value of $G$** (Section 3.6).
4. **Closed form of the unified row bound** (Section 4, missing lemma), which would turn $O(n\ln\ln n)$ into
   $O(n)$ without $\eta$.
5. **$\Lambda=\infty$** in Lemma 3 (decay of the mixed difference), worth $\frac1{2\Lambda}$.

## 7. Adversarial re-reading: points checked, and caveats

* *Lemma 3, independence.* At every stage two slots of different columns carry independent variables; the
  availability of $w\in W$ is the slot $(w,\pi(w))$; in Case I no group slot is an availability slot because
  $\sigma(x)\notin N(u)$; in Case II the availability slot of $\sigma(x)$ is kept in the group and is never the
  detached slot ($j\ge2$). The factor $[\frac12,1]$: the denominator of an available $w$ changes from $r$ to
  $r+1$ with $r\ge1$. Verified numerically (Section 3.1).
* *Lemma 3, counting.* Case I pairs: $\binom{|S_x\setminus\{w_0\}|}2$ pairs in $W$ (weight $s^2$) and
  $|S_x\setminus\{w_0\}|$ pairs with $w_0$ if $w_0\in S_x$ (weight $s$): these are $T_u$, $T^0_u$. Case II:
  $(\sigma(x),w_j)$ with $w_j\in W$ is a triple of $Q$ (the definition of `[P]`: $w',w\in N(u)\setminus\{\sigma(u)\}$,
  $w\ne w'$, $\pi(w')\sim w$), with $w_j=w_0$ a pair of $Q^0$.
* *Lemma 4.* The only use of $\sigma(x)\notin N(u)$ is $M(x)\notin\{w,w'\}$ (resp. $\ne w$), which makes all edges
  avoid $M$ so that (P7) applies with $j$ = number of distinct rows.
* *Proposition 2.* $Z_T\ge N/d$ uses $2+B_i\le d$ ($B_i\le d-2$). The step $N/m\le1/e_2$ uses $e_1\ge e_2$. The
  bound is not uniform as $s\to0$ (it is $50d/\lambda^3$ in terms of $\lambda$), as it must not be: $g_\infty>0$.
* *Proposition 7.* The three ranges of $s$ use bounds that hold for each $s$ separately and for fixed
  $(G,\sigma,u)$; the block of the last columns is handled as in `[P]`. For $s\in(s_0,s_1]$ nothing of Steps
  3–4 of `[P]` is used.
* *Lemma 5.* Only $d^{-1/2}$ is proved (Cauchy–Schwarz); it is summable over the rows after multiplication by
  $n/d$. The true rate is presumably $1/d$.
* *Theorem 9.* Uses (P9) for all $d\ge n/\ln n$ (valid for $4\le d\le n$) and Proposition 8 for $d<n/\ln n$,
  uniformly in $d\ge d_1$ for large $n$ (the uniformity is that of (P7), (P8): `[KSS]` gives
  $\mathbb EI\le n^2/2$ for $n\ge n_0$, independent of $d$).
* *Not re-derived here:* the statements (P1)–(P9) of `[P]`. I re-read their proofs while using them and found no
  error, but that is not an independent check. In particular Theorem 9 inherits the status of `[P]`:
  unrefereed, asymptotic, dependent on `[KSS]`, constants in floating point.
* *Sign conventions in 2.4* are heuristic; the only rigorous content of Section 2 is Lemma 1 and
  Proposition 2.

## 8. Ten-line summary

1. Proved: in graphs with no 4-cycle through $u$ the cost of the rule $q\propto1/M_w$ is an explicit $\rho_d(s)$, and `[P]`'s bound exceeds it by $g_d(s)\in[0,50(1-s)/(d^2s^3)]$.
2. Hence at scale $\lambda\sim d$ the estimate $\ln z\le\ln y+z/y-1$ loses nothing of order $1/d$: Loss A is not a loss of the estimate; no predictor can recover it.
3. Heuristic + Monte Carlo: it is not a loss of the rule either; the true density at fixed $s$ is $\ln(ds)+O((ds)^{-2})$, and the premise "$-(1-s)/d$" (with "$\ln^+\lambda$") misplaces a deficit of $\frac12$ that sits at $\lambda=O(1)$.
4. The estimate does lose at $\lambda=O(1)$: $g_\infty(\lambda)>0$, $\int_1^\infty g_\infty\approx0.268$.
5. New decoupling lemma: $|\mathbb E\ln Z-L_d(s)|\le2\ln2\,s(1-s)[s^2T_u+sT_u^0+sQ_u+c_0(u)]$ (4-cycles through $u$), with $\mathbb ET\le d^4/2+d^3+d^2$, $\mathbb ET^0\le d^3+d^2$ by row exchangeability (+`[KSS]`).
6. New row bound: $H(\sigma_i\mid\sigma_{<i})\le n(\ln d-1)+(K_0^*-I(\theta)-G(\theta,\Lambda))\frac nd+\ln d+O(1+n/d^{3/2})$, $G(\theta,\Lambda)=\int_\theta^\Lambda g_\infty$.
7. **Coefficient proved: $1+K_0^*-I(\theta)-G(\theta,\Lambda)$; for $\theta=0.99$, $\Lambda=128$ this is $<2.4922<2.50$ (was $2.76$)**; limit $\approx2.482$. Error term $O(n\ln\ln n)$, or $O(n)$ with $+\eta/2$.
8. Caveats: $G(0.99,128)\approx0.26504$ is floating-point quadrature (cross-checked, not interval-certified); result inherits `[P]`'s status (unrefereed, asymptotic, uses `[KSS]`).
9. Remark of `[R]`: $\eta$ removed (with $O(n\ln\ln n)$); unified bound proved in integral form only; closed form needs a sharp Step F (stated), and numerics suggest the log term $\min(\ln d,\frac12\ln n)$.
10. Open: the remaining $\approx0.98$ of the $n/d$-constant is the rule itself at $\lambda=O(1)$; it needs a deeper (cavity) rule, for which Lemma 3 is the template of the required cycle-perturbation lemma.
