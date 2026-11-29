# The limit of the tree constants $\kappa_r$: comparison with models where the answer is known

Notation of `research/routes/latin_beyond_ruleF.md` ([B]) and `writeup/latin_squares.tex` ([P]). Theorem T is taken as given.
$\mathcal T_\lambda$ is the Poisson tree of [B] Definition 3.1 (root column $o$, marked child, types P-symbol, C-symbol, chooser column,
P-column); $c_r(\lambda)=C^{(r)}_\infty(\lambda)$ is the cost of the radius-$r$ cavity rule; $p_\lambda(k)=e^{-\lambda}\lambda^k/k!$.

## 0. Summary

**Proved (complete proofs below, Sections 1–5).**

1. **Normalisation (Prop. 1.1).** $\rho(\Lambda):=K_0^*-I(\Lambda)+\Lambda\ln\Lambda-\Lambda=O(1/\Lambda)$. Hence for every local rule
   $$\kappa_\psi(\theta,\Lambda)=\int_\theta^\Lambda C^\psi_\infty(\lambda)\,d\lambda-(\Lambda\ln\Lambda-\Lambda)+\rho(\Lambda).$$
2. **The cavity rule is the Bayes posterior at every radius, even and odd (Prop. 2.1).** So $c_r(\lambda)=H(\text{mark}\mid\mathcal T_\lambda^{(r)})$
   is the minimum of $C^\psi_\infty(\lambda)$ over all rules of radius $r$, $c_r\downarrow c_*(\lambda):=H(\text{mark}\mid\mathcal T_\lambda)$, and
   $$\inf_\psi\kappa_\psi(\theta,\Lambda)=\lim_r\kappa_r(\theta,\Lambda)=\kappa_*(\theta,\Lambda):=K_0^*-I(\Lambda)+\int_\theta^\Lambda c_*(\lambda)\,d\lambda .$$
3. **Range $\lambda\le1$ (Prop. 3.1).** $c_r(\lambda)\le2\lambda^{\lceil r/2\rceil}$ for $\lambda\le1$, and $c_*(\lambda)=0$ for $\lambda\le1$ (the planted
   matching is the only perfect matching of $\mathcal T_\lambda$). So $\kappa_*(\theta,\Lambda)$ does not depend on $\theta\in(0,1]$: a fixed $\theta<1$
   suffices, nothing is lost by the truncation, and the rule need not be used down to $\lambda\to0$.
4. **What has to be shown.** With 1–3, $\inf_{\psi,\theta,\Lambda}\kappa_\psi=\inf_\Lambda\big[1+\rho(\Lambda)+\int_1^\Lambda(c_*(\lambda)-\ln\lambda)\,d\lambda\big]$, and
   $\inf\kappa=\frac12$ is equivalent to $\liminf_\Lambda\int_1^\Lambda(c_*-\ln\lambda)\,d\lambda=-\frac12$; "$\ge$" is known (Theorem T + lower bound).
5. **Dictionary (Section 4).** $\mathcal T_\lambda$ is the local limit of the *planted matching model* (a perfect matching plus bipartite
   Erdős–Rényi edges of mean degree $\lambda$), which is the Erdős–Rényi graph size-biased by its number of perfect matchings, and
   $\int_0^\Lambda c_*=\Lambda\cdot$(percolative entropy of the planted measure on $\mathcal T_\Lambda$). Exact finite identities (Prop. 4.2) and the
   comparison with $d$-regular graphs of large girth / random regular graphs (Prop. 5.1): there
   $B_d\le\frac1n\ln\mathrm{pm}\le\Phi_d$, the truth is $B_d$ (Schrijver, Abért–Csikvári–Frenkel–Kun), and the comparison yields
   exactly $\kappa\ge\frac12$ again, not the upper bound.

**Not proved: $\inf_\psi\kappa_\psi=\frac12$.** Precise obstacle (Section 6): one needs the reverse inequality "sequential (percolative)
entropy $\le$ Bethe value", i.e. the identity
$$\int_0^\Lambda c_*(\lambda)\,d\lambda=\Lambda\,c_*(\Lambda)-\Lambda^2A(\Lambda),\qquad A(\lambda)=\mathbb E\ln(1+\ell_Cm_C)\tag{BI}$$
($\ell_C,m_C$ independent fixed-point messages). Every rigorous tool available (Gibbs' inequality for local rules, Schrijver/Gurvits,
Austin–Podder, ACFK) gives Bethe $\le$ truth $\le$ percolative; the missing direction is a correlation-decay statement for
perfect matchings, for which strong spatial mixing is false and no published theorem applies.

**Numerical (population dynamics, not certified; Section 7).** (BI) holds within $5\cdot10^{-4}$ for $\Lambda\le4$ (within noise up to
$16$); $\kappa_*(1,\Lambda)\approx0.85,0.64,0.57$ for $\Lambda=3.9,8.5,15.5$, compatible with $\kappa_*(1,\Lambda)=\frac12+\frac{1.05}{\Lambda}(1+o(1))$.
So the evidence is that the limit is exactly $\frac12$ (no positive defect), reached only as $\Lambda\to\infty$ and $r\to\infty$.

## 1. Normalisation

**Proposition 1.1.** $I(\Lambda)=\Lambda\ln\Lambda-\Lambda+K_0^*+O(1/\Lambda)$ as $\Lambda\to\infty$.

*Proof.* $I(\Lambda)=\int_0^\Lambda(2\beta_\infty+\ln\mathcal E_\infty)$, $\beta_\infty(\lambda)=\mathbb E\ln(1+P_\lambda)$.
(a) $\frac d{d\lambda}\Pr[P_\lambda\ge j+1]=p_\lambda(j)$, so $\int_0^\Lambda\beta_\infty=\sum_j\ln(1+j)\Pr[P_\Lambda\ge j+1]=\mathbb E\ln(P_\Lambda!)$.
(b) For $k\ge1$, $\ln k!=k\ln k-k+\frac12\ln(2\pi k)+r_k$, $0<r_k<\frac1{12k}$. By $\mathbb E[Pg(P)]=\Lambda\mathbb Eg(P+1)$,
$\mathbb E[P\ln P]=\Lambda\,\mathbb E\ln(1+P)$ and $\mathbb E[P^{-1};P\ge1]\le2\,\mathbb E\frac1{1+P}\le2/\Lambda$.
(c) Let $Y=(1+P)/\Lambda$. For $y\ge\frac12$, $|\ln y-(y-1)+\frac12(y-1)^2-\frac13(y-1)^3|\le4(y-1)^4$ (Taylor, $|\ln^{(4)}|\le96$ on $[\frac12,\infty)$);
$\Pr[Y<\frac12]\le e^{-\Lambda/8}$ and there $|\ln Y|\le\ln\Lambda$, the polynomial terms are $O(1)$. The central moments of $P$ of orders
$2,3,4$ are $\Lambda,\Lambda,3\Lambda^2+\Lambda$, so $\mathbb E(Y-1)=\frac1\Lambda$, $\mathbb E(Y-1)^2=\frac1\Lambda+O(\Lambda^{-2})$,
$\mathbb E(Y-1)^3,\mathbb E(Y-1)^4=O(\Lambda^{-2})$. Hence $\mathbb E\ln(1+P)=\ln\Lambda+\frac1{2\Lambda}+O(\Lambda^{-2})$; the same argument
gives $\mathbb E[\ln P;P\ge1]=\ln\Lambda+O(1/\Lambda)$. So $2\,\mathbb E\ln(P_\Lambda!)=2\Lambda\ln\Lambda-2\Lambda+1+\ln(2\pi\Lambda)+O(1/\Lambda)$.
(d) With $\varphi=\ln(\lambda\mathcal E_\infty)+\frac1\lambda$ and the definition of $J$ ([P] (2.1)):
$\int_0^\Lambda\ln\mathcal E_\infty=J-\int_\Lambda^\infty\varphi-\int_1^\Lambda(\ln\lambda+\frac1\lambda)d\lambda=J-(\Lambda\ln\Lambda-\Lambda+1)-\ln\Lambda+O(1/\Lambda)$
by $|\varphi|\le2\lambda^{-2}$ ([P] (5.4)). Add (c) and (d); $K_0^*=\ln2\pi+J$. $\square$

Numerical check (quadrature): $\rho(\Lambda)=0.196,0.090,0.043,0.021,0.0105$ for $\Lambda=4,8,16,32,64$ ($\approx0.68/\Lambda$).

## 2. The cavity rule is the posterior at every radius

Order the children of every vertex of $\mathcal T_\lambda$ uniformly at random. The type marks are equivalent to a perfect matching
$M$ of $\mathcal T_\lambda$: $o$–marked child, chooser column–its P-symbol child, C-symbol–its P-column child. Call a vertex *up* if it
is matched to its parent, *chooser* otherwise (the root is a chooser). $\mathcal T^{(r)}$ is the tree cut at depth $r$ (unmarked),
$M^{(r)}$ the edges of $M$ inside. An *admissible* matching of a tree $t$ of depth $\le r$ is a matching covering every vertex of depth $<r$.

**Proposition 2.1.** For every $r\ge2$ and every finite ordered tree $t$, the conditional law of $M^{(r)}$ given $\mathcal T^{(r)}=t$ is
$\nu_t(\mu)\propto\lambda^{-|\mu|}$ on admissible matchings $\mu$ of $t$, and $\Pr[\text{mark}=w\mid\mathcal T^{(r)}=t]$ is the guess of
the radius-$r$ cavity rule of [B] Section 5 (boundary value $1$), for even and for odd $r$.

*Proof.* A vertex of depth $<r$ with $k$ children has, by Definition 3.1, probability $p_\lambda(k)$ of this if it is up (all children
are choosers), and $p_\lambda(k-1)\cdot\frac1k=p_\lambda(k)/\lambda$ of this together with the position of its partner if it is a
chooser. Offspring are independent, so $\Pr[\mathcal T^{(r)}=t,M^{(r)}=\mu]=\prod_{v:\,\mathrm{depth}<r}p_\lambda(k_v)\cdot\lambda^{-\#\{\text{choosers of depth}<r\}}$,
and the choosers of depth $<r$ are in bijection with the edges of $\mu$. This proves the first claim. For $v\in t$ let $Z^{\uparrow}_v$
($Z^{\downarrow}_v$) be the sum of $\lambda^{-|\mu|}$ over admissible matchings of the subtree of $v$ in which $v$ is not covered
(is covered by a child); at depth $r$ both are $1$. Then $Z^\uparrow_v=\prod_wZ^\downarrow_w$,
$Z^\downarrow_v=\sum_w\lambda^{-1}Z^\uparrow_w\prod_{w'\ne w}Z^\downarrow_{w'}$ (products over children; if some $Z^\downarrow_w=0$ the
formulas still hold), so $R_v=Z^\uparrow_v/Z^\downarrow_v\in[0,\infty]$ satisfies $R_v=\lambda/\sum_wR_w$, $R=1$ at depth $r$, and
$\nu_t(\sigma(o)=w)=R_w/\sum_{w'}R_{w'}$. The map $x\mapsto1/\sum x$ is homogeneous of degree $-1$ on $[0,\infty]$, so
$y_v:=\lambda^{-1/2}R_v$ solves $y_v=1/\sum_wy_w$ with boundary value $\lambda^{-1/2}$, and replacing the boundary value by $1$
multiplies all $y$ at depth $j$ by $\lambda^{\pm1/2}$, the sign depending on the parity of $r-j$ only. All children of the root are
multiplied by the same factor. $\square$

**Corollary 2.2.** (a) $c_r(\lambda)=H(\text{mark}\mid\mathcal T^{(r)}_\lambda)\le\mathbb E\ln(1+P_\lambda)$, and $C^\psi_\infty(\lambda)\ge c_r(\lambda)$
for every rule $\psi$ of radius $r$ (Gibbs' inequality, conditionally on $\mathcal T^{(r)}$).
(b) $c_r(\lambda)$ is non-increasing in $r$ and $c_r(\lambda)\downarrow c_*(\lambda):=H(\text{mark}\mid\mathcal T_\lambda)$ (the posterior
vector converges a.s. by Lévy's theorem; its entropy is continuous and bounded by $\ln N$, $N$ the number of children of the root,
$\mathbb E\ln N<\infty$; dominated convergence).
(c) For all $0<\theta<1<\Lambda$: $\inf_\psi\kappa_\psi(\theta,\Lambda)=\lim_r\kappa_r(\theta,\Lambda)=\kappa_*(\theta,\Lambda)$ (monotone
convergence under the integral; the infimum is over local rules of any fixed radius, also rules depending on $\lambda$ piecewise).
In particular **every** family of local rules has the same limit question as the cavity family.

This extends [B] Remark 5.2 ($r=2$) and the statement "for even $r$" of [B] Section 5 to all $r$ in the Poisson tree itself.

## 3. The range $\lambda\le1$

**Proposition 3.1.** For $\lambda\le1$ and $r\ge2$: $c_r(\lambda)\le2\lambda^{\lceil r/2\rceil}$. For $\lambda\le1$: $c_*(\lambda)=0$.

*Proof.* Let $\mu'$ be an admissible matching of $\mathcal T^{(r)}$ with $\mu'(o)=w_1\ne$ mark. $w_1$ is a C-symbol, covered by $M$
through its P-column child $c_1$; if $c_1$ has depth $<r$ it is covered by $\mu'$, not by $w_1$, hence by a child $w_2$, a
C-symbol; and so on. So there is a path $o,w_1,c_1,w_2,c_2,\dots$ reaching depth $r$ in which every $w_i$ is a C-symbol child
of its predecessor and $c_i$ the P-column child of $w_i$; it contains a C-symbol at depth $2j-1$, $j=\lceil r/2\rceil$. Let $E_r$ be
the event that such a path exists. The C-children of the root number $N-1\sim$ Poisson$(\lambda)$ and each P-column has
Poisson$(\lambda)$ C-children, so given $N$, $\Pr[E_r\mid N]\le(N-1)\lambda^{j-1}$. Outside $E_r$ the posterior is a point mass, and
the entropy of the posterior is at most $\ln N\le N-1$. So $c_r\le\mathbb E[(N-1)^2]\lambda^{j-1}=(\lambda+\lambda^2)\lambda^{j-1}\le2\lambda^j$.
For $\lambda=1$ the paths form a critical Galton–Watson process, which dies out: $\Pr[E_r]\to0$ and $c_r\le\mathbb E[\ln N;E_r]\to0$. $\square$

**Consequences.** $\int_0^1c_r\le\frac2{\lceil r/2\rceil+1}$; $\kappa_*(\theta,\Lambda)=K_0^*-I(\Lambda)+\int_1^\Lambda c_*$ for all $\theta\in(0,1]$;
$0\le\kappa_r(\theta,\Lambda)-\kappa_r(1,\Lambda)\le\frac2{\lceil r/2\rceil+1}$. (Table of [B]: $c_{12}(0.5)=10^{-4}\le2^{-5}$; $c_r(1)\to0$ slowly.)
By Proposition 1.1,
$$\kappa_*(\theta,\Lambda)=1+\rho(\Lambda)+\int_1^\Lambda\big(c_*(\lambda)-\ln\lambda\big)d\lambda .\tag{3.1}$$
*What $c_*$ has to satisfy:* $c_*=0$ on $[0,1]$ (proved) and $\liminf_\Lambda\int_1^\Lambda(c_*-\ln\lambda)=-\frac12$ (open; $\ge-\frac12$ holds for every
$\Lambda$ up to $\rho(\Lambda)$ by Theorem T and the lower bound). Since $\rho>0$ numerically and $c_*<\ln\lambda$ numerically for $\lambda>1$, the value $\frac12$ can only be a limit
$\Lambda\to\infty$, never attained.

## 4. Dictionary: the planted matching model

**4.1 Residual structure.** Give the non-root columns of $\mathcal T_\Lambda$ i.i.d. uniform labels and reveal $\sigma(c)$ for the columns
with label $>x$. Each non-partner neighbour of a kept vertex is kept with probability $x$ independently of the types, so the
component of $o$ in the residual tree is $\mathcal T_{x\Lambda}$ and the rest hangs off it independently of the matching inside.
Hence $c_*(x\Lambda)=H(\sigma(o)\mid\mathcal T_\Lambda,\ \sigma\text{ on labels}>x)$ and
$$K(\Lambda):=\int_0^\Lambda c_*(\lambda)\,d\lambda=\Lambda\int_0^1H(\sigma(o)\mid\mathcal T_\Lambda,\sigma|_{\text{labels}>x})\,dx,$$
$\Lambda$ times the *percolative entropy* (Austin–Podder) of the planted measure on $\mathcal T_\Lambda$.

**4.2 Finite model.** $G_{m,p}$: columns and symbols $[m]$, a uniform perfect matching $M$, and every other pair an edge
independently with probability $p$. Then $\Pr[G]=\frac{\mathrm{pm}(G)}{m!}p^{e(G)-m}(1-p)^{m^2-e(G)}=Q_p(G)\,\mathrm{pm}(G)/\mathbb E_{Q_p}\mathrm{pm}$,
$Q_p$ the bipartite Erdős–Rényi law: the planted model is $Q_p$ size-biased by $\mathrm{pm}$, the posterior of $M$ is uniform on the
perfect matchings of $G$, and $H_m(p):=H(M\mid G_{m,p})=\mathbb E\ln\mathrm{pm}(G_{m,p})$. Its local limit at $p=\lambda/m$, seen from a
column, is $\mathcal T_\lambda$. For an edge $e$ of $G$ let $x_e=\Pr[e\in M\mid G]$.

**Proposition 4.2 (exact).** (a) $H_m(p)-H_{m-1}(p)=\frac1m\,\mathbb E\sum_{e\in G}-x_e\ln x_e$.
(b) $p\,\partial_pH_m(p)=\mathbb E\sum_{e\in G}-(1-x_e)\ln(1-x_e)$.
(c) $H_m(p)\le m\,\frac1\Lambda\!\int_0^\Lambda c_r(\lambda)d\lambda+o(m)$ for $p=\Lambda/m$ and every fixed $r$.

*Proof.* (a) Reveal $\sigma(u)$ for one column: $H_m=H(\sigma(u)\mid G)+H(M\mid G,\sigma(u))$; given $\sigma(u)$, the graph on the other
columns and symbols is $G_{m-1,p}$ and the edges at $u,\sigma(u)$ are independent of the rest of $M$. $H(\sigma(u)\mid G)=\mathbb E[-\ln x_{u\sigma(u)}]$,
and since $\Pr[e\in M\mid G]=x_e$, summing over $u$ gives $\mathbb E\sum_e-x_e\ln x_e$.
(b) Given $M$, the $m^2-m$ other pairs are independent; by the Margulis–Russo formula
$\partial_pH_m=\sum_{e\notin M}\mathbb E[\ln\mathrm{pm}(G\cup e)-\ln\mathrm{pm}(G\setminus e)]$, and $\mathrm{pm}(G\setminus e)/\mathrm{pm}(G\cup e)=1-x_e(G\cup e)$.
Multiplying by $p$ turns the sum into the expectation of $\sum_{e\in G\setminus M}-\ln(1-x_e)$, which equals $\mathbb E\sum_{e\in G}-(1-x_e)\ln(1-x_e)$.
(c) Chain rule over a uniformly random order and (a): $H_m=\sum_{j\le m}H(\sigma(u)\mid G_{j,p})$; guess $\sigma(u)$ in $G_{j,p}$
by the radius-$r$ cavity rule mixed with the uniform rule as in [B] Definition 1.1; the depth-$r$ neighbourhood of $u$ converges in law
to $\mathcal T^{(r)}_{jp}$, costs are uniformly integrable (bounded by $\ln(\deg u/\epsilon)$); let $\epsilon\to0$. $\square$

*Remark (Bethe formula with true marginals).* (a) and (b) give exactly
$\mathbb E\sum_{e\in G}\big[-x_e\ln x_e+(1-x_e)\ln(1-x_e)\big]=m(H_m-H_{m-1})-p\,\partial_pH_m$. If $H_m(\Lambda/m)=m\varphi(\Lambda)+o(m)$ with the two
derivatives converging (not proved), the right side is $m\varphi(\Lambda)+o(m)$: in the planted model the entropy is the Bethe functional
of the true marginals. What is missing is that the true marginals are the tree marginals.

## 5. The comparison model: regular graphs of large girth and random regular graphs

Let $T_d$, $\mu$, $\tau_d^{(r)}$, $\Phi_d=\lim_r\tau_d^{(r)}$, $B_d=\ln\frac{(d-1)^{d-1}}{d^{d-2}}$ be as in `latin_route_bp.md` Sections 2–3.

**Proposition 5.1.** Let $G$ be a $d$-regular bipartite graph with $n+n$ vertices and girth $\ge2r+6$, $\sigma$ a uniform perfect matching.
(a) $\ln\mathrm{pm}(G)=n\int_0^1h_G(s)\,ds$ with $h_G(s)=\frac1n\sum_uH(\sigma(u)\mid U,\sigma|_{C\setminus U})$ (true posterior), and
$h_G(s)\le c_{d,r}(s)$, the tree cost of the radius-$r$ cavity rule; so
$$B_d\ \le\ \tfrac1n\ln\mathrm{pm}(G)\ \le\ \tau^{(r)}_d .$$
(b) For graphs $G_k$ with girth $\to\infty$ (and in probability for uniform random $d$-regular bipartite graphs),
$\frac1n\ln\mathrm{pm}(G_k)\to B_d$; hence $\Phi_d-B_d=\lim_k\int_0^1(c_{d,*}(s)-h_{G_k}(s))\,ds\ge0$, $c_{d,*}=\lim_rc_{d,r}$.
(c) For every local rule $\psi$ and $\Lambda>1$: $\kappa_\psi(0,\Lambda)\ge\lim_dd(B_d-\ln d+1)=\frac12$.

*Proof.* (a) Chain rule, Gibbs' inequality and `latin_route_bp.md` Proposition 3.1(c); Schrijver's theorem (J. Combin. Theory B 72
(1998) 122–135: a $d$-regular bipartite multigraph on $n+n$ vertices has at least $((d-1)^{d-1}/d^{d-2})^n$ perfect matchings).
(b) Abért–Csikvári–Frenkel–Kun, Trans. AMS 368 (2016) 4197–4218 (arXiv:1405.3271): for every sequence of $d$-regular bipartite graphs
Benjamini–Schramm convergent to $T_d$ the normalised logarithm of the number of perfect matchings converges to the exponent of
Schrijver's bound; girth $\to\infty$ implies this convergence, and random $d$-regular bipartite graphs satisfy it. Then use (a) and
$c_{d,r}\downarrow c_{d,*}$. (c) On a graph of girth $\ge2r+6$ use $\psi$ for $s<\Lambda/d$ and the rule $1/M_w$ of [P] for $s\ge\Lambda/d$. No bad
event of [B] Lemma 1.2 occurs and $Q=Q^0=0$, so by [P] Proposition 3.1 (row bound), Lemma 5.2 ($d\tau_d\le d\ln d-d+K_0^*+O(1/d)$), [P] Lemma "Fpois"(b) and
[B] Lemma 3.2 (with $\epsilon\to0$ after $d\to\infty$), $\frac1n\ln\mathrm{pm}(G)\le\ln d-1+\frac1d\kappa_\psi(0,\Lambda)+o(1/d)$; by Schrijver the left side is $\ge B_d$. Graphs of girth $\ge2r+6$ exist for all $d$ (Erdős–Sachs). $\square$

**What the comparison gives and what it does not.** In this model the truth is known exactly ($B_d$, i.e. constant $\frac12$ at order
$n/d$), and the per-row excess of the sequential rule is the same $\kappa_\psi$ as for Latin squares. But the rule gives an *upper*
bound for a quantity whose value is the *lower* end: the comparison reproduces $\kappa_\psi\ge\frac12$ (without Latin squares) and identifies the gap,
$$\lim_r\tau_d^{(r)}-B_d=\lim_k\int_0^1\big(c_{d,*}(s)-h_{G_k}(s)\big)ds ,$$
the integrated *non-locality of the true posterior*: $\Phi_d=B_d$ iff for a.e. $s$ the true conditional entropy of $\sigma(u)$ in the residual
graph converges to the tree value. Moreover $\Phi_d=B_d$ for each fixed $d$ would not by itself give $\lim_r\kappa_r=\frac12$: one needs
$d(\Phi_d-B_d)\to0$, i.e. an interchange of $r\to\infty$ and $d\to\infty$; the Poisson formulation (BI) avoids this.

**Checked literature (what the theorems give here).**
* Bordenave–Lelarge–Salez, *Matchings on infinite graphs*, PTRF 157 (2013) 183–208: monomer–dimer measures at finite activity on
  unimodular trees, uniqueness and locality of marginals at every finite activity, and the zero-temperature limit for the
  *matching number*. It does not give the entropy of perfect matchings (activity $=\infty$), where the recursion loses its contraction.
* ACFK (above): $\ln\mathrm{pm}/n$ is **not** continuous under local convergence already for $d$-regular bipartite graphs; it is for
  limits equal to $T_d$. The residual graphs ($s<1$) are not regular, so the theorem applies only at $s=1$.
* Gurvits (arXiv:1106.2844), Lelarge (arXiv:1507.04739): $\mathrm{per}\ge$ Bethe permanent for all non-negative matrices, tight for
  random lifts. A lower bound for the truth: with local marginals it gives Bethe $\le$ truth, the same direction as Schrijver.
* Austin–Podder, J. Stat. Phys. 170 (2018) (arXiv:1705.03589): if Gibbs measures $\mu_n$ on graphs converging to $T_d$ converge locally to
  $\mu$ then $\limsup|V_n|^{-1}H(\mu_n)\le H_{\rm perc}(\mu)$, with equality under strong spatial mixing. $\Phi_d$ is $H_{\rm perc}$ of $\mu$.
  Perfect matchings have no strong spatial mixing: on a finite tree the boundary condition determines the matching, so the
  root marginal given the planted matching outside any ball is a point mass.
* Ding–Wu–Xu–Yang (arXiv:2103.09383): in the sparse planted matching model almost perfect recovery is possible iff (unweighted
  case) $\lambda\le1$; consistent with Proposition 3.1; no formula for $H(M\mid G)$ for $\lambda>1$.

So the chain is: Bethe (local marginals) $\le$ truth $\le$ percolative entropy of local rules, with equality of the two ends known only
at $s=1$ in the regular model. Every published tool bounds in this direction.

## 6. The identity that is equivalent to the conjecture, and the obstacle

Let $(\ell_P,\ell_C,m_C,m_P)$ be the messages of $\mathcal T_\lambda$ at depth $\infty$: $R_v$ of Proposition 2.1 normalised as the likelihood
ratio $\Pr[\text{subtree}\mid v\text{ up}]/\Pr[\text{subtree}\mid v\text{ chooser}]$, which exists by martingale convergence and solves the
recursion of [B] Section 5 in $[0,\infty]$. Then $c_*=\mathbb E\ln(1+\sum^{\rm Po}\ell_C/\ell_P)$. Let $A(\lambda)=\mathbb E\ln(1+\ell_Cm_C)$,
$\ell_C,m_C$ independent.

**Lemma 6.1 (exact, every $r\le\infty$).** Let $x_w$ be the posterior probabilities of the children of the root given $\mathcal T^{(r)}$. Then
$$\mathbb E\sum_w\big[-x_w\ln x_w+(1-x_w)\ln(1-x_w)\big]=c_r(\lambda)-\lambda A_r(\lambda),\qquad A_r=\mathbb E\ln\Big(1+\frac{\ell'}{\ell_P+\sum^{\rm Po}\ell_C}\Big),$$
$\ell'$ an independent copy of $\ell_C$ (all at depth $r$).

*Proof.* The mark is $w$ with conditional probability $x_w$: $\mathbb E\sum_wx_wF(x_w)=\mathbb EF(x_{\rm mark})$, with $F=-\ln$. The unmarked
children form a Poisson process of i.i.d. subtrees; by the Mecke formula $\mathbb E\sum_{w\ne{\rm mark}}G(x_w)=\lambda\,\mathbb EG(x')$, where
$x'=\ell'/(\ell'+\ell_P+\sum^{\rm Po}\ell_C)$ is the posterior weight of an added child; and $\mathbb E\sum_w(1-x_w)G(x_w)=\mathbb E\sum_{w\ne\rm mark}G(x_w)$. $\square$

The left side is the Bethe entropy per column (star entropies of a column and of a symbol minus edge entropies, the two stars
having equal expectation by the column–symbol symmetry of the planted model). So the Bethe value of the planted measure on
$\mathcal T_\Lambda$ is $c_*(\Lambda)-\Lambda A(\Lambda)$, and "percolative entropy $=$ Bethe value" reads
$$K(\Lambda)=\int_0^\Lambda c_*=\Lambda c_*(\Lambda)-\Lambda^2A(\Lambda)\quad\text{for all }\Lambda.\tag{BI}$$

**Proposition 6.2 (conditional).** If (BI) holds, then $\kappa_*(\theta,\Lambda)=\Lambda\big(c_*(\Lambda)-\ln\Lambda+1\big)-\Lambda^2A(\Lambda)+\rho(\Lambda)$: the constant becomes a
*local* quantity at one value of $\Lambda$, and $\inf\kappa=\frac12$ iff $\liminf_\Lambda[\Lambda(c_*-\ln\Lambda+1)-\Lambda^2A]=\frac12$, a statement about
$\Lambda\to\infty$ where $x_w\approx(1/M_w)/\sum(1/M)$. (Immediate from Propositions 1.1, 3.1.)

*Heuristic for the value $\frac12$ (not a proof):* $\Lambda A\approx\mathbb E\sum_{w}(-(1-x_w)\ln(1-x_w))\approx1-\frac1{2\Lambda}$ and $c_*=\ln\Lambda+o(1/\Lambda)$ give $\frac12$.

**Formal derivation of (BI) (heuristic).** Write $\varphi_B(\lambda)=\mathbb E\ln(\ell_P+\sum^{\rm Po}\ell_C)+\mathbb E\ln(m_P+\sum^{\rm Po}m_C)-\mathbb E\ln(1+\ell_Pm_P)-\lambda\,\mathbb E\ln(1+\ell_Cm_C)$
($=c_*-\lambda A$ by the recursion). As a functional of the four laws it is stationary at the fixed point (each law enters each
term through expressions whose first variations cancel), and the explicit $\lambda$-derivative is $A+A-A$ (one more Poisson point
in each of the two vertex terms, minus the edge term). So $\varphi_B'=A$ and $(\Lambda\varphi_B)'=c_*$, which is (BI) since both sides vanish
for $\Lambda\le1$.

**Obstacle (precise).** The step "first variations cancel, hence the total derivative is the explicit one" needs the fixed-point
laws to move by $o(|\lambda'-\lambda|^{1/2})$ in a norm controlling the logarithmic test functions. In the coupling
$\mathcal T_\lambda\subset\mathcal T_{\lambda'}$ the change of the root message is a sum over *all* vertices of the tree of the effect of an
added branch, i.e. a susceptibility $\sum_v\mathrm{infl}(v\to o)$, with $\lambda^k$ vertices at depth $k$. Its finiteness is a
quantitative correlation-decay statement for the planted matching measure on the supercritical tree, with vertices of residual
degree 2 transmitting perfectly. Equivalently (Section 5): locality of the true posterior in the planted model. I found no proof and
no applicable theorem: contraction arguments (BLS) fail at infinite activity, strong spatial mixing (Austin–Podder) is false,
interpolation/pinning proofs of Bethe formulas for planted models need soft constraints. Concavity of the Bethe entropy of
matchings (Vontobel; Lelarge) suggests an envelope argument (derivative of a maximum needs no regularity of the maximiser), but I
could not construct admissible test marginals on $\mathcal T_{\lambda'}$ from those of $\mathcal T_\lambda$. A proof of "$K\le$ Bethe" for $\Lambda$ in
an unbounded set, even with an error $o(1)$, would finish the problem together with the local expansion of Proposition 6.2.

**If (BI) fails** the defect $\delta=\lim_\Lambda(K(\Lambda)-\Lambda c_*+\Lambda^2A)\ge0$ would be the excess; numerically it is $0$ (next section).

## 7. Numerical experiments (not certified)

Population dynamics for the recursion of [B] Section 5 (`pd.py`: populations $4\cdot10^5$ per type, both parities, values averaged over
the last quarter of the radii; radius up to $600$ for $\lambda<1.3$, $300$ for $\lambda<1.6$, $120$ for $\lambda<2.5$, $60$ for $\lambda<4$, $30$ above; 69 values of
$\lambda\in[1,16]$; trapezoid rule). Check against [B]: $c_r(2)=0.779,0.669,0.617,0.565,0.543,0.530$ for $r=2,3,4,6,8,12$.

| $\Lambda$ | $c_*$ | $A$ | $K=\int_1^\Lambda c_*$ | $\Lambda c_*-\Lambda^2A$ | $K-\Lambda\ln\Lambda+\Lambda$ | $\kappa_*=$ col. 6 $+\rho$ |
|---|---|---|---|---|---|---|
| 1.35 | 0.1321 | 0.0881 | 0.0177 | 0.0176 | 0.9625 | |
| 1.95 | | | 0.2074 | 0.2070 | 0.8551 | |
| 2.875 | | | 0.8917 | 0.8899 | 0.7306 | |
| 3.875 | | | 2.0270 | 2.0273 | 0.6531 | 0.86 |
| 5.75 | | | 4.8943 | 4.9004 | 0.5864 | 0.72 |
| 8.5 | 2.1325 | 0.1091 | 10.2409 | 10.2424 | 0.5503 | 0.64 |
| 12.5 | 2.5230 | 0.0764 | 19.6025 | 19.6072 | 0.5309 | 0.59 |
| 15.5 | 2.7387 | 0.0622 | 27.5066 | 27.4979 | 0.5236 | 0.57 |

Columns 4 and 5 are the two sides of (BI): agreement within $5\cdot10^{-4}$ up to $\Lambda=4$ and within the noise of column 5
($\approx\Lambda^2\cdot3\cdot10^{-5}$) beyond. Column 6 decreases like $\frac12+0.37/\Lambda$; with $\rho\approx0.68/\Lambda$,
$\kappa_*(1,\Lambda)\approx\frac12+1.05/\Lambda$ ($0.566$ at $\Lambda=16$, matching the $0.56$ of [B] for $r=13$). A defect $\delta>0.01$ is excluded at the level of
this Monte Carlo; nothing here is a proof.

## 8. Adversarial re-reading

* Prop. 2.1: the factor $\frac1k$ for the position of the partner is what makes $p_\lambda(k-1)/k=p_\lambda(k)/\lambda$; depth-$r$ vertices
  carry no factor (their offspring is unseen), which is the boundary value $1$ for both of their states. Checked against $r=2$
  ([B] Remark 5.2: weight $\lambda/M'_w$) and by the numerical agreement of `pd.py` with [B] for odd and even $r$. The infinities
  ($R=\infty$ at a childless vertex of depth $<r$) are consistent with homogeneity.
* Prop. 3.1 uses only that an alternative matching forces one descending alternating path; the bound is crude but valid
  ($c_2(0.5)=0.118\le1$, $c_{12}(0.5)\le0.031$).
* Prop. 4.2(b): the Margulis–Russo sum is over pairs not in $M$, conditional on $M$; (c) is the easy direction only.
* Prop. 5.1(c) relies on [P] and [B] as cited and is not new (it is `latin_route_bp.md` Theorem 3.2 in the scaling $\lambda=ds$).
* Not proved, and not claimed: (BI); $\inf\kappa=\frac12$; existence of $\lim_\Lambda\kappa_*$; $c_*>0$ for $\lambda>1$; any explicit rate for
  $c_r\to c_*$ when $\lambda>1$; a closed formula for $c_*$ (only the characterisation as the entropy of the planted posterior).
