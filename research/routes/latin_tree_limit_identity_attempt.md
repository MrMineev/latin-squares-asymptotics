# The Bethe identity (BI): an attempt, and where exactly it stops

**Update:** the paper (`writeup/latin_squares.pdf`, Section 11) now contains a claimed proof of the inequality
"$\le$" in (BI), by a different argument (martingale in $\lambda$ plus concavity of the Bethe entropy at jumps); Gaps A and D below
are closed there and Gaps B, C are bypassed. It has not been independently checked. The text below is the earlier record.

Status at the time of writing: **no proof of (BI).** This note records an attempt; §6 is the current best reduction. It gives an equivalent
form of the missing step, a reason why the step is not a formality, and the shape a proof would have to take.
Everything marked *sketch* has not been written out or audited. Notation as in `latin_tree_limit_comparison.md` ([C]).

## 1. One recursion

Write a vertex of $\mathcal T_\lambda$ as type U (matched to its parent; children: Po($\lambda$) of type D) or type D
(matched to a child; children: one of type U and Po($\lambda$) of type D). With $m_v=Z_U(v)/Z_D(v)$ the recursion is
$m_v=1/\sum_{w\ \text{child of}\ v}m_w$ (boundary value 1). Let $X$, $Y$ be the laws of $m$ at a U-, D-vertex and
$S=\sum^{\mathrm{Po}(\lambda)}Y_i$. Then $X=1/S$, $Y=S'/(1+SS')$, and
$$c_*(\lambda)=\mathbb E\ln(1+SS'),\qquad A(\lambda)=\mathbb E\ln(1+YY')$$
(independent copies). (BI) is $\frac{d}{d\lambda}\big(c_*-\lambda A\big)=A$, equivalently $\lambda c_*'=(\lambda^2A)'$.

## 2. Equivalent form: a chain rule for one added edge

Take two independent D-rooted trees $T_u,T_v$ and add the edge $e=uv$. For a finite graph $G$ and a non-edge $e$,
with uniformly random labels on the columns and $\sigma_{>c}$ the matching on columns with larger label than $c$,
$$\ln\frac{\mathrm{pm}(G+e)}{\mathrm{pm}(G)}=\sum_c\Delta_c,\qquad
\Delta_c=\mathbb E\,\mathrm{KL}\big(\mathcal L(\sigma(c)\mid G,\sigma_{>c})\,\big\|\,\mathcal L(\sigma(c)\mid G+e,\sigma_{>c})\big)\ \ge0 .$$
(Chain rule in $G$ and in $G+e$ with the same order; the matching is uniform on $\mathrm{pm}(G)$, and the difference
of a cross-entropy and an entropy is a KL divergence.) On the depth-$R$ truncation with free boundary this is exact,
the left side tends to $\ln(1+m_um_v)$, expectation $A$, and each term tends to its infinite-tree value. Hence by Fatou
$$D(\Lambda):=\mathbb E\sum_c\Delta_c^{\infty}\ \le\ A(\Lambda).$$
*Sketch:* by the mass-transport principle $\Lambda^2D(\Lambda)=\int_0^\Lambda\mu\,S(\mu)\,d\mu$, where $S(\mu)$ is the sum over
all vertices of $\mathcal T_\mu$ of the effect on the root's cost of a branch added there; the same Fatou argument gives
$S\le c_*'$ (as measures), so
$$\int_0^\Lambda c_*\ \le\ \Lambda c_*(\Lambda)-\Lambda^2D(\Lambda).$$
So the direction of (BI) that the Latin square bound needs follows from the single statement
$$D(\Lambda)=A(\Lambda)\qquad\text{(no mass escapes to infinity in the chain rule for one added edge).}\tag{NE}$$
Equivalently: with $B=\mathbf 1[e\in M]$ under the uniform measure on matchings of $T_u+e+T_v$, the information about
$B$ is revealed by individual columns at finite distance, and none of it "collectively at infinity".

## 3. Why (NE) is not a formality

**It is false for some trees.** If $T_u$ is a ray, then $m_u=1$ at every depth, so the left side is positive, but every
single column of the ray has a column with larger label beyond it, which already determines $B$: all
$\Delta_c^\infty=0$. The whole mass escapes. So a proof must use the branching of $\mathcal T_\lambda$; no argument valid for
all unimodular trees can work. (For matchings the root state is a function of the configuration at any level, so
tail triviality fails as well; this is the failure of strong spatial mixing noted in [C].)

**The linear response is only conditionally convergent.** $\partial\ln m_v/\partial\ln m_w=-p_w$, $p_w=m_w/\sum m$. So the effect on
$\ln m_{\rm root}$ of a perturbation at depth $k$ is $(-1)^k\pi_v$ times the perturbation, where $\pi$ is a probability flow
(the law of the alternating ray along which two matchings differ) with total mass 1 on every level. The absolute
susceptibility is therefore infinite (order 1 per level), and the derivative in $\lambda$ of the message law is an
alternating series $\sum_k(-1)^k\beta_k$. Its convergence needs $\beta_k$ to converge fast enough, i.e. mixing of the
environment seen along the ray. Second-order terms are governed by the collision sum $\mathbb E\sum_v\pi_v^2$ of two
independent rays, which should be finite for $\lambda>1$ but degenerates as $\lambda\downarrow1$.

## 4. What a proof would consist of (not done)

1. Describe the environment seen from the ray as a Markov chain (the tilt by $m$ turns a D-tree into a U-tree, so the
   chain has an explicit kernel in terms of $X,Y$).
2. Prove that two independent rays separate: $\mathbb E\sum_v\pi_v^2<\infty$, with a bound integrable in $\lambda$ near 1 after
   multiplication by the probability that the edge is used (which is exponentially small there).
3. Deduce uniform summability in $R$ of the terms $\Delta_c^R$ and hence (NE).

This is the same step that the coding-theory literature on the area theorem (Méasson–Montanari–Richardson–Urbanke,
generalised EXIT curves) leaves as a smoothness hypothesis on the family of density-evolution fixed points outside
the erasure channel, where the fixed points are one-dimensional. I know of no general theorem that supplies it.

## 5. A second reduction: (BI) from a rate of convergence in depth (conditional, not audited)

**Stationarity is exact and algebraic.** For a probability law $\nu$ on $[0,\infty)$ put
$$F(\lambda,\nu)=\mathbb E\ln(1+SS')-\lambda\,\mathbb E\ln(1+YY'),$$
with $Y,Y'\sim\nu$ independent and $S,S'$ independent Poisson($\lambda$) sums of independent copies of $\nu$. Then
$c_*-\lambda A=F(\lambda,\nu_\lambda)$. For a signed $\delta$ of mass $0$,
$$DF(\lambda,\nu)[\delta]=2\lambda\int\delta(dy)\,\big(h_{T\nu}(y)-h_\nu(y)\big),\qquad h_\mu(y)=\mathbb E_\mu\ln(1+yY),$$
where $T\nu$ is the law of $S'/(1+SS')$ (use $\ln(1+(S+y)S')-\ln(1+SS')=\ln(1+yS'/(1+SS'))$). So $DF(\lambda,\nu_\lambda)=0$
identically, in every direction, with no regularity needed. The explicit derivative is
$\partial_\lambda F(\lambda,\nu_\lambda)=2A-A=A$. Hence (BI) is exactly the statement that the second-order remainder
is negligible:
$$\sum_i\big(F(\lambda_i,\nu_{\lambda_{i+1}})-F(\lambda_i,\nu_{\lambda_i})\big)\to0\quad\text{along partitions of }[0,\Lambda]\text{ with mesh}\to0 .$$
Each term is $\int_0^1(1-t)g''(t)\,dt$ with $g''$ a sum of bilinear forms $\iint\delta\,\delta\,K$ in
$\delta=\nu_{\lambda_{i+1}}-\nu_{\lambda_i}$ with smooth kernels (second differences of $\ln(1+SS')$ and $\ln(1+yy')$).

**Sufficient condition.** If for smooth bounded test functions $f$ the map $\lambda\mapsto\mathbb Ef(Y_\lambda)$ is Hölder of
some exponent $\alpha>\frac12$ on compact subsets of $(1,\Lambda]$, uniformly over $\|f\|_{C^k}\le1$ (plus moment bounds
and a crude bound near $\lambda=1$), then the remainder is $O(\sum|\Delta\lambda|^{2\alpha})\to0$ and (BI) holds. This is
much weaker than differentiability of the fixed-point family.

**From a rate in depth.** Let $\nu^R_\lambda$ be the law with boundary at depth $R$. It is a finite Poisson functional, and
$\frac d{d\lambda}\mathbb Ef=\mathbb E\sum_v D_vf$ (add one branch at $v$). Since $m_{\rm root}$ is a Möbius function of $m_v$,
$|D_v\ln m_{\rm root}|\le\pi_v\,m_v\,y$ ($y$ the message of the new branch, $\pi$ the flow of §3). If
$\mathbb E\sum_{|v|=k}\pi_vm_v\le C$ (*not proved*; a moment bound along the ray), then
$|\mathbb Ef(Y^R_{\lambda'})-\mathbb Ef(Y^R_\lambda)|\le CR|\lambda'-\lambda|$, and with a rate
$|\mathbb Ef(Y^R_\lambda)-\mathbb Ef(Y_\lambda)|\le\rho(R)$ one gets Hölder exponent $\alpha<1$ if $\rho$ is geometric, and
$\alpha>\frac12$ as soon as $\rho(R)=O(R^{-1-\epsilon})$. So:

> (BI) follows from a convergence rate $O(R^{-1-\epsilon})$, locally uniform in $\lambda>1$, of the depth-$R$ message law
> to its limit (tested against smooth functions), together with the moment bound above.

**Numerics (Monte Carlo, `code/latin_tree_depth_rate.py`).** At fixed $\lambda$ the convergence looks geometric: the
depth-$R$ value of $\mathbb E\ln(1+SS')$ settles within noise ($3\cdot10^{-4}$) after about 10 steps for
$\lambda=1.5,2,4$; for $\lambda=16$ it oscillates with amplitude ratio about $0.73$ per two steps. The rate worsens as
$\lambda$ grows, which is consistent with the slow decay of the integrated constants $\kappa_r$.

**No variational principle.** `code/latin_tree_bethe_stationarity.py` evaluates $F(\lambda,\nu_\mu)$: it is flat at
$\mu=\lambda$ but $\nu_\lambda$ is neither a minimiser nor a maximiser along the family (e.g. $\lambda=6$:
$0.902,0.846,0.864,0.883,0.889,0.873$ for $\mu=2,3,4,5,6,8$, errors below $10^{-3}$). So the needed inequality cannot
come from an envelope argument with continuity alone; a quantitative modulus is required.

**What is still missing.** A proof of the rate. In log-messages the recursion is non-expanding but not contracting
in any norm I tried ($\sum_v\pi_v=1$ on every level, and for ordered boundary conditions there is no cancellation), and
extreme boundary values give a 2-cycle, so the contraction must come from the randomness of the tree.

**Where the contraction can and cannot come from (heuristic).** The recursion $m_v=1/\sum m_w$ is homogeneous of
degree $-1$, so multiplying all messages at depth $k$ by $t^{(-1)^k}$ is an exact symmetry: a perturbation whose sign
alternates with the depth never decays. This is the precise form of the failure of strong spatial mixing. In the
matched-pair form $Y=1/(1/S+S')$ one has $d\ln Y=q\,d\ln S-(1-q)\,d\ln S'$ with $q=1/(1+SS')$: the alternating ray
advances by two levels with probability $q$ and by one level with probability $1-q$, so its parity mixes. A
perturbation with the *same* sign on a whole generation of matched pairs (which is what moving the boundary from
generation $R$ to $R+1$ produces) is then multiplied by about $2\,\mathbb Eq-1$ per generation; the value
$1-2\,\mathbb Eq\approx0.855$ would match the observed ratio at $\lambda=16$. With
$\Delta_u^2\le\sum_w\pi_{w|u}\Delta_w^2-q(1-q)(a+b)^2$ ($a,b$ the weighted means of $\Delta$ on the two branches) the
energy seen along the ray is monotone, and the gain is a fixed fraction of it unless $a\approx-b$, the alternating
mode. A proof of the rate would have to show that the boundary data stay away from that mode along the recursion;
I do not have an induction hypothesis that is preserved.

## 6. A better reduction: (BI) from continuity, via a martingale in $\lambda$ (proof sketch, not audited)

This supersedes the rate condition of §5: no rate in depth is needed, only that $c_*$ has no jump.

**Coupling.** From $(\mathcal T_{\lambda'},\sigma)$ delete every non-matching edge independently with probability
$1-\lambda/\lambda'$ and keep the component of the root: the result is $(\mathcal T_\lambda,\sigma)$. Conversely
$\mathcal T_{\lambda'}$ is $\mathcal T_\lambda$ plus independent planted branches (Po$(\lambda'-\lambda)$ at each vertex), whose law
given $(\mathcal T_\lambda,\sigma)$ does not depend on $\sigma$. So with $\mathcal G_\lambda=\sigma(\mathcal T_\mu,\ \mu\ge\lambda)$ (with the
embeddings), $\mathcal G_\lambda$ grows as $\lambda$ decreases and $\mathcal T_\lambda$ is sufficient for $\sigma|_{\mathcal T_\lambda}$:
$$M_\lambda:=\mathbb P(\text{root is of type U}\mid\mathcal T_\lambda)=\mathbb P(\,\cdot\mid\mathcal G_\lambda)\quad\text{is a reverse martingale in }\lambda$$
(under the mixture $\frac12(P_U+P_D)$; the same holds for the root's posterior and at every truncation depth $R$).
Hence $c_*$ is increasing, $V(\lambda)=\mathbb EM_\lambda^2$ is decreasing, and for smooth $f$
$$\mathbb Ef(M_\lambda)-\mathbb Ef(M_{\lambda'})=O\big(\mathbb E(M_\lambda-M_{\lambda'})^2\big)=O\big(V(\lambda)-V(\lambda')\big),$$
because the first-order term $\mathbb E[f'(M_{\lambda'})(M_\lambda-M_{\lambda'})]$ vanishes. The law $\nu_\lambda$ of $Y$ is a
function of the law of $M_\lambda$: $dP_U/dP_D=\sqrt\lambda\,m$ (Nishimori; from $P_D(T)/P_U(T)=\lambda^{-1}\sum_c P_U(T_c)/P_D(T_c)$),
so $Y=\lambda^{-1/2}M/(1-M)$ and $P_D=2(1-M)\,d(\text{mixture})$.

**Consequence.** For a kernel $k$ and two independent copies, the mixed second difference satisfies
$|\iint\delta\,\delta\,k|\le\frac14\|\partial_{1122}k\|_\infty\,(\Delta V)^2$ (each single increment is killed by the
martingale property). With §5 (stationarity is exact) the remainder over a partition is
$O\big(\sum_i(\Delta V_i+\Delta\lambda_i)^2\big)\le O(\max_i(\Delta V_i+\Delta\lambda_i))\to0$ **iff $V$ is continuous**. Right-continuity is
automatic ($\mathcal T_\lambda=\bigcap_{\mu>\lambda}\mathcal T_\mu$ locally). So:

> **(BI) holds on $[a,b]\subset(1,\infty)$ if $c_*$ (equivalently $V$) is left-continuous there**, i.e. if the planted
> model has no first-order transition in $\lambda$. *Not checked:* the kernels in the $M$-coordinate have second
> derivatives of size $1/(M(1-M))$, so $M^2$ must be replaced by an entropy-type convex function (Bregman
> divergences instead of squares); I expect this to be routine but have not written it.

A jump is not excluded by soft arguments: the root state is measurable with respect to the tail of $\sigma$, and for
LDPC ensembles the analogous least fixed point does jump. If $c_*$ jumped, (BI) would fail by the jump terms.

**Continuity from an $L^2$ susceptibility.** At depth $R$ everything is smooth and
$-V_R'(\lambda)=Q_R(\lambda):=\mathbb E\sum_{|v|<R}\mathbb E_y\big(M^R(T+\text{branch at }v)-M^R(T)\big)^2$. If $Q_R\le C$ uniformly
in $R$, locally uniformly in $\lambda$, then $V=\lim V_R$ is Lipschitz, hence continuous, hence (BI). By the Möbius
bound of §5, $(\Delta_vM)^2\le\min(1,(\pi_vm_vy)^2)$, so $Q_R$ is a weighted collision sum of two independent
alternating rays, $\sum_k\mathbb E\sum_{|v|=k}\pi_v^2(\cdots)$. In contrast with the $L^1$ sum of §3 (order one per
level), this one can converge.

**The collision sum as a one-dimensional problem.** With $\rho=\sqrt\lambda\,m$ and $Q$ the spine measure (every spine
vertex has the next spine vertex and Po($\lambda$) independent D-trees as children, with sums $S_1,S_2,\dots$
i.i.d.), $P_U(T)\,\pi_v(T)=Q(T,v)\prod_{j<k}\rho_j$, where $\rho_j=\lambda/(\rho_{j+1}+S_{j+1})$ are the messages along the
spine and $p_j=\rho_{j+1}/(\rho_{j+1}+S_{j+1})$ the step probabilities. Therefore
$$\mathbb E_U\sum_{|v|=k}\pi_v^2=\mathbb E_Q\prod_{j<k}\rho_jp_j,\qquad p_j\le\frac{\lambda}{\lambda+S_{j+1}S_{j+2}},$$
a Feynman–Kac functional of a random continued fraction with i.i.d. entries. What is needed is that it decays
geometrically in $k$ (with the weights $m_v^2y^2$, truncated). *Not proved:* the tilt $\prod\rho_j$ favours small
$S_j$, exactly where $p_j=1$, so a Lyapunov function for this chain is required.

**Numerics (`code/latin_tree_collision.py`, Monte Carlo).** The normalisation $\mathbb E_Q\prod_{j<k}\rho_j$ is
constant in $k$ for $k\le14$ (a check of the tilt formula; it equals the non-singular mass $\mathbb E_D\rho$:
$0.58,0.80,0.98,1.00$ for $\lambda=1.5,2,4,8$). The collision sum decays geometrically at every $\lambda$ tried,
by a factor of about $0.80,0.65,0.38,0.18$ per level for $\lambda=1.5,2,4,8$ and $0.077$ for $\lambda=16$. So the
$L^2$ susceptibility appears finite for all $\lambda>1$, degenerating only as $\lambda\downarrow1$.

**Status.** Chain of implications, none audited by anyone else: geometric decay of the collision functional
$\Rightarrow$ $Q_R\le C$ $\Rightarrow$ $V$ Lipschitz $\Rightarrow$ (BI) $\Rightarrow$ (with [C] and the transfer theorem)
coefficient $\frac32+o(1)$. Open: the decay itself (a Lyapunov estimate for a one-dimensional chain), the
entropy-weighted version of the martingale bound, the moment weights $m_v^2y^2$, and uniformity near $\lambda=1$.

## 7. The collision estimate for large $\lambda$ (sketch)

Write $r=\rho_{j+1}$ and $(Lf)(r)=\mathbb E_S\big[\frac{\lambda r}{(r+S)^2}f\big(\frac{\lambda}{r+S}\big)\big]$, so that
$\mathbb E_Q\prod_{j<k}\rho_jp_j=\mathbb E(L^k1)(\rho_k)$. With $s_0=\mathbb P(S=0)$ and $r/(r+S)^2\le1/(4S)$,
$$L1\le\frac ar+b,\qquad L\Big(\frac1r\Big)=\mathbb E\frac r{r+S}\le1,\qquad a=\lambda s_0,\quad b=\frac\lambda4\,\mathbb E\big[S^{-1};S>0\big].$$
Hence $W=1+c/r$ with $c=a/\theta$ satisfies $LW\le\theta W$ as soon as $b+a/\theta\le\theta$, and then
$L^k1\le\theta^kW$. In the $\rho$-gauge $S\approx\lambda$, so $b\approx\frac14$ and $a$ is exponentially small for large
$\lambda$: the collision sum decays geometrically for $\lambda\ge\lambda_0$ (some $\theta$ near $\frac14$; the observed
factor at $\lambda=16$ is $0.077$). *Not done:* a bound on $\mathbb E[S^{-1};S>0]$ uniform in the truncation depth, the value
of $\lambda_0$, and the range $1<\lambda<\lambda_0$, where $a+b>1$ and a two-step Lyapunov function or a different
weight is needed.

**Constants (Monte Carlo, `code/latin_tree_collision_lyapunov.py`).** $\theta=\frac12\big(b+\sqrt{b^2+4a}\big)$ is the best
rate for $W=1+c/r$:

| $\lambda$ | 1.2 | 1.5 | 2 | 3 | 4 | 6 | 8 | 16 |
|---|---|---|---|---|---|---|---|---|
| $a=\lambda s_0$ | 0.822 | 0.627 | 0.407 | 0.178 | 0.080 | 0.016 | 0.003 | 0.000 |
| $b$ | 0.219 | 0.373 | 0.450 | 0.440 | 0.398 | 0.336 | 0.304 | 0.270 |
| $\theta$ | 1.023 | 1.000 | 0.901 | 0.696 | 0.544 | 0.377 | 0.313 | 0.270 |

So the one-step weight $W=1+c/r$ suffices (numerically) for $\lambda\gtrsim1.6$ and fails for $1<\lambda\lesssim1.5$, where
the true decay factor is still below one ($0.80$ at $\lambda=1.5$). Open: that range. The loss is in $L1\le a/r+b$,
which treats $S=0$ (the next spine vertex is an only child, $p=1$) at full weight; a two-step bound should use
that after such a step $\rho_j=\lambda/r$ is determined and the following step is contracted.

**Two-step attempt (fails as it stands).** Using $L(1/r)\le1$ and the explicit $S=0$ branch,
$L^21\le a+b^2+ab/r$ and $L^2(1/r)\le a/r+b$, so $W=1+c/r$ needs $a+b^2+cb\le\theta^2$ and $a(b+c)\le\theta^2c$.
Eliminating $c$ gives $\theta^2=a+b\theta_1$ with $\theta_1$ the one-step rate, i.e. $\theta=\theta_1$ exactly: iterating
the same two inequalities gains nothing ($1.000$ at $\lambda=1.5$, $1.023$ at $\lambda=1.2$). The bound $r/(r+S)^2\le1/(4S)$ and
$L(1/r)\le1$ are too crude near $\lambda=1$, where $s_0\to1$: there the spine is mostly a path of only children and the
decay comes from the rare branchings, so the weight has to be the exact eigenfunction of the $S=0$ part
($f(r)\mapsto s_0\frac\lambda rf(\lambda/r)$, which has period two) rather than $1+c/r$. Next thing to try:
$W(r)=u(r)+u(\lambda/r)\lambda s_0/r$-type weights, or bounding $\mathbb E_R\prod p_j$ directly by counting branchings.

## 8. Small $\lambda$: the right weight is $r^{-1/2}$ (numerical, with the mechanism identified)

**Mechanism.** $s_0=\mathbb P(S=0)=\mathbb P(\rho=0)$ solves $s_0=e^{-\lambda(1-s_0)}$ (extinction of the D-children), so
$a=\lambda s_0<1$ for every $\lambda>1$ (the dual parameter of a supercritical Poisson tree). The $S=0$ part of $L$ is
$f\mapsto s_0\frac\lambda rf(\lambda/r)$; it has period two, and $r^{-1/2}$ is an exact eigenfunction with eigenvalue
$\sqrt\lambda\,s_0=\sqrt{a\,s_0}<1$. This is the decay along a path of only children: two such steps multiply the
collision weight by $\rho_j\rho_{j+1}s_0^2=\lambda s_0^2$. So only-child stretches are *not* an obstruction; the
weight $1/r$ of §7 was simply the wrong one for them.

**Numerics (Monte Carlo law of $S$, operator evaluated on a grid; not proofs).**
- `code/latin_tree_collision_eig.py`: power iteration for $L$. Spectral radius $\approx0.955,\,0.913,\,0.799,\,0.668$
  for $\lambda=1.1,\,1.2,\,1.5,\,2$, with a visible period-two component. Matches the simulated decay of §6
  ($0.80$, $0.65$ at $\lambda=1.5,2$).
- `code/latin_tree_collision_weight.py`: for $W(r)=1+5\,r^{-1/2}$, $\sup_r L^2W/W\approx0.954^2,\,0.910^2,\,0.815^2$ for
  $\lambda=1.1,\,1.2,\,1.5$ on $r\in[10^{-4},10^4]$ (and the limits $r\to0,\infty$ are fine analytically: the ratio
  tends to $\lambda s_0^2$ and to a constant below one respectively — the second not checked carefully). The one-step
  ratio $\sup LW/W$ is unbounded, so a two-step inequality is necessary.

**What a proof still needs.** $L^2W\le\theta^2W$ involves the law of $S$ beyond $s_0$ (at least $\mathbb E[S^{-1/2};S>0]$,
$\mathbb E[S^{-1};S>0]$ and the mass of $S$ near $0^+$), which is known only through the fixed-point equation. So for
$1<\lambda<\lambda_0$ one needs either a priori bounds on $\nu_\lambda$ strong enough for the inequality (plausible near
$\lambda=1$ by expansion in $\lambda-1$, and for large $\lambda$ by §7), or a computer-assisted enclosure of $\nu_\lambda$ on a
compact $\lambda$-range. Neither is done. Uniformity as $\lambda\downarrow1$ fails ($\theta\to1$); the required
integrability there is a separate estimate.

## 9. Audit of §6: what holds up, what does not (second pass by the same author)

**9.1 Setting (checked).** Fix $\Lambda$, give the non-matching edges of $\mathcal T_\Lambda$ i.i.d. uniform labels and let
$\mathcal T_\lambda$ be the root component after deleting labels $>\lambda/\Lambda$. Given $(\mathcal T_\lambda,\sigma|_{\mathcal T_\lambda})$,
every vertex of either type carries Po$(\Lambda-\lambda)$ deleted branches, each an independent D-tree with labels: their
law does not depend on $\sigma$. So $\mathcal T_\lambda$ is sufficient in $\mathcal G_\lambda=\sigma(\mathcal T_\mu,\mu\in[\lambda,\Lambda])$ for
$\sigma|_{\mathcal T_\lambda}$, $M_{\lambda'}=\mathbb E[M_\lambda\mid\mathcal G_{\lambda'}]$ for $\lambda<\lambda'$, and
$c_*(\lambda)=H(\sigma(o)\mid\mathcal G_\lambda)$ is non-decreasing. The same holds for the depth-$R$ truncations.
Likelihood ratio: $P_D(T)/P_U(T)=\lambda^{-1}\sum_cP_U(T_c)/P_D(T_c)$ (checked from the offspring laws), so $\ell=P_U/P_D$
solves $\ell_v=\lambda/\sum_c\ell_c$ and $M=\ell/(1+\ell)$.

**9.2 Telescoping (checked).** $G(\lambda):=F(\lambda,\nu_\lambda)=c_*-\lambda A$.
$G(\lambda_{i+1})-G(\lambda_i)=\int_{\lambda_i}^{\lambda_{i+1}}\partial_\lambda F(\lambda,\nu_{\lambda_{i+1}})d\lambda+\big[F(\lambda_i,\nu_{\lambda_{i+1}})-F(\lambda_i,\nu_{\lambda_i})\big]$,
$\partial_\lambda F(\lambda,\nu_\lambda)=2A-A=A$ (Mecke and $T\nu_\lambda=\nu_\lambda$). The bracket is
$\int_0^1(1-t)g''(t)dt$ with $g''(t)=\iint\delta\,\delta\,K_t$, $K_t(y,y')=2\lambda^2\mathbb E_t[\ln(1+(S+y+y')S')]+2\lambda^2\mathbb E_t[\ln(1+(S+y)(S'+y'))]-2\lambda\ln(1+yy')$
(Mecke twice; $\delta$ has mass zero; first variation vanishes at $t=0$ by §5). $G(1)=0$: for $\lambda\le1$ a D-tree is
finite, a finite tree cannot have both a perfect matching and a matching missing only the root, so $Y=0$, $A=0$,
and $c_*=0$ by [C] Prop. 3.1. If the remainder vanishes, $c_*-\lambda A=\int_0^\lambda A=:\mathcal A$, so
$c_*=(\lambda\mathcal A)'$ a.e. and $\int_0^\Lambda c_*=\Lambda\mathcal A(\Lambda)=\Lambda c_*(\Lambda)-\Lambda^2A(\Lambda)$: this is (BI).

**9.3 The bilinear bound (checked for kernels with bounded fourth mixed derivative).** For independent copies and
$k(m,m')$: with $\psi(m')=k(M_1,m')-k(M_2,m')-\partial_1k(M_2,m')\Delta M$, the mixed second difference is
$\psi(M_1')-\psi(M_2')+[\partial_1k(M_2,M_1')-\partial_1k(M_2,M_2')]\Delta M$; the last term has mean zero, and
$\mathbb E[\psi(M_1')-\psi(M_2')]\le\frac12\|\psi''\|\,\mathbb E\Delta M'^2\le\frac14\|\partial_{1122}k\|\,\Delta M^2\,\mathbb E\Delta M'^2$. The explicit
dependence of $Y=\lambda^{-1/2}M/(1-M)$ and of the density $2(1-M)$ on $\lambda$ contributes $O(\Delta\lambda)$ per factor.
So the remainder is $O(\sum_i(\Delta V_i+\Delta\lambda_i)^2)$.

*Gap A (expected routine, not written).* In the $M$-coordinate $k=4(1-m)(1-m')K(y,y')$ has
$\partial_m^2k\sim1/(1-m)$ as $m\to1$. One needs $|\partial_{1122}k|\le C\,\Phi''(m)\Phi''(m')$ with $\Phi$ the negative binary
entropy and Bregman divergences instead of squares; then $V$ is replaced by $\mathbb E\Phi(M_\lambda)$, also monotone and
bounded. I checked only the leading behaviour for $K=\ln(1+yy')$ (the singular part is linear in each variable
separately, so it drops out of $\partial_{1122}$).

**9.4 Consequences of 9.1–9.3.** (i) No estimate near $\lambda=1$ is needed beyond continuity: the constants are bounded
on $[1,\Lambda]$ and right-continuity at $1$ is automatic. This removes the "integrability near $\lambda=1$" item of §4/§8.
(ii) (BI) on $[0,\Lambda]$ is implied by: $\lambda\mapsto\mathbb E\Phi(M_\lambda)$ has no jump on $(1,\Lambda]$. Since a monotone
function has countably many jumps, the only way (BI) can fail in this framework is a genuine first-order
transition of the planted model.

**9.5 Continuity from the collision sum: a real gap.** By Mecke,
$Q_R=\lambda^{-1}\mathbb E\sum_{w}\big(M(T)-M(T\setminus\text{branch}_w)\big)^2$, the sum over all non-matching edges $(v,w)$ of
$T$ (depth $<R$). Let $\rho_v$ be the message at $v$. $\ell_{\rm root}$ is a Möbius function of $\rho_v$ with non-negative
coefficients, and $\pi_v(s)/s$ is *decreasing* in $s=\rho_v$. Removing $w$ raises $\rho_v$ from $\lambda/S_v$ to
$\lambda/(S_v-y_w)$, hence
$$|\Delta\ln\ell_{\rm root}|\le\pi_v(T)\,\frac{y_w}{S_v-y_w}.$$
(§5/§6 stated this with $m_vy$, which is the bound in the other tree; the correct statement needs $\pi$ in the tree
*with* the branch and the factor $y_w/(S_v-y_w)$.)

*Gap B.* If $w$ is the only child of $v$ ($S_v=y_w$; $v$ is of type U), then $\rho_v\to\infty$ and the bound is void. The
effect is then that of pinning $v$, and $|\Delta\ln\ell_{\rm root}|=\int_{\rho_v}^\infty\pi_v(s)\,ds/s$, which exceeds $\pi_v$ by a
factor of order $(1+b/a\rho_v)(1+d/c\rho_v)$ in the Möbius coefficients. So $Q_R$ is not simply a collision sum with a
bounded terminal weight; the terminal weights grow like negative powers of $\rho$ at the last one or two spine
vertices. The Lyapunov weight $W=1+c\,r^{-1/2}$ of §8 absorbs terminal weights up to $r^{-1/2}$, and
$L(1/r)\le1$ absorbs $1/r$ after one step, but I have not derived the actual terminal weight, so **the implication
"collision decay $\Rightarrow Q_R\le C$" is unproved**, and this case occurs with probability of order one for small
$\lambda$.

*Gap C.* The collision decay itself for $1<\lambda<\lambda_0$ (§8, numerical only) and the constants of §7 for
$\lambda\ge\lambda_0$ (need $\mathbb E[S^{-1};S>0]$ uniformly in the truncation depth $R$).

**9.6 The step (BI) $\Rightarrow\frac32$: a further gap.** [C] Prop. 6.2 (conditional on (BI), immediate from [C] Props. 1.1,
3.1) gives $\kappa_*(\theta,\Lambda)=\Lambda(c_*(\Lambda)-\ln\Lambda+1)-\Lambda^2A(\Lambda)+\rho(\Lambda)$. The coefficient is $\frac32$ only if
moreover
$$\liminf_{\Lambda\to\infty}\big[\Lambda(c_*(\Lambda)-\ln\Lambda+1)-\Lambda^2A(\Lambda)\big]=\tfrac12 ,$$
for which [C] gives a heuristic only ($\Lambda A\approx1-\frac1{2\Lambda}$, $c_*=\ln\Lambda+o(1/\Lambda)$) and Monte Carlo values
($0.52$ at $\Lambda=15.5$). *Gap D:* this large-$\Lambda$ expansion of the fixed point, to precision $o(1/\Lambda)$ in $c_*$ and
$o(\Lambda^{-2})$ in $A$, is unproved. ("$\ge\frac12$" is known.) It is a statement about the regime where messages
concentrate, so it should be the most tractable of the gaps, but nobody has written it. I checked [C] Props. 2.1,
3.1 and Lemma 6.1, and Prop. 1.1 in structure only.

**Summary of the chain.**

| Step | Status |
|---|---|
| Coupling, martingale, sufficiency (9.1) | checked |
| Stationarity and telescoping (§5, 9.2) | checked |
| Bilinear remainder $\Rightarrow$ (BI) if no jump (9.3) | checked up to Gap A |
| No jump $\Leftarrow$ $Q_R\le C$ | checked (Lipschitz limit of $V_R$) |
| $Q_R\le C\Leftarrow$ collision decay | **Gap B** |
| Collision decay | large $\lambda$: sketch (§7); small $\lambda$: numerical (§8) — **Gap C** |
| (BI) $\Rightarrow$ coefficient $\frac32$ | needs a large-$\Lambda$ expansion, heuristic only — **Gap D** |
