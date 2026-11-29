# Beyond rule F: every local guessing rule transfers from the tree to Latin squares at scale $\lambda=O(1)$

Notation and results of `writeup/latin_squares.tex` (called [P]) are used: $G$ a $d$-regular bipartite graph on
columns $C$ and symbols $S$, $|C|=|S|=n$; $\sigma$ a perfect matching, $\pi=\sigma^{-1}$; reveal times $t_c$ i.i.d. uniform;
for the column $u$ with $t_u=1-s$: $U$ = unrevealed columns ($u\in U$), $\xi_x=\mathbf 1[x\in U]$ i.i.d. Bernoulli$(s)$ for $x\ne u$,
$A=N(u)\setminus\sigma(C\setminus U)$ the available symbols, $H=G[U\cup\sigma(U)]$ the residual graph, $\lambda=ds$;
$\Phi_d=2\beta+\ln\mathcal E$, $K_0^*<2.029$, $I(\theta)$, $Q,Q^0$, $a_\ell$, $I(X)$ = number of intercalates, `[KSS]` = Kwan–Sah–Sawhney
($\mathbb E I(X)\le n^2/2$ for large $n$). Rule F and $C_d,C_\infty$ are those of [P] Section 9.

## 0. Summary

**Proved (Sections 1–4, complete proofs; they rest on [P] Sections 3–9 and `[KSS]`, none of which has been refereed).**

* **Theorem T (transfer).** Let $r\ge2$ and let $\psi$ be any *local rule of radius $r$* (a rule that computes the guess for
  $\sigma(u)$ from the residual graph $H$ unfolded around $u$ to depth $r$; Definition 1.1). Let $C^\psi_\infty(\lambda)$ be its expected
  cost in the Poisson tree model (Definition 3.1). Then for all fixed $0<\theta<1<\Lambda$ and $\epsilon>0$
  $$\ln L_n\le n^2(\ln n-2)+\big(1+\kappa_\psi(\theta,\Lambda)+\epsilon\big)\,n\ln n+O(n),\qquad
  \kappa_\psi(\theta,\Lambda)=K_0^*-I(\Lambda)+\int_\theta^\Lambda C^\psi_\infty(\lambda)\,d\lambda .$$
  ($I(\Lambda)=\int_0^\Lambda\Phi_\infty$; for rule F this is the constant $K_0^*-I(\theta)-G(\theta,\Lambda)\approx1.314$ of [P].)
* The proof does **not** need any sign or concavity structure of the rule. Short cycles of all types near $u$ are paid for by first
  moments: on the range $s\le\Lambda/d$ the total payment is $O_{r,\Lambda}(\sqrt{n/d}+n/d^{3/2})$ per row, for **every** $d$
  (Lemmas 2.1–2.3). The estimate "a 4-cycle through $u$ costs $s^3d^4/n$ per column, i.e. $O(\Lambda^3d)$ per row, affordable only
  for $d\le n^{1/2}$" forgets the factor $ds=\Lambda/d$ from the integration over $s$: the payment is $O(\Lambda^4)$ per row.
* **Consequence.** The coefficient of $n\ln n$ is at most $1+\inf_\psi\kappa_\psi$, the infimum over all local rules, i.e. it is
  now a question about a Galton–Watson tree only. (With the lower bound $\frac32$ of [P], Theorem T shows $\kappa_\psi\ge\frac12$ for every local rule.)

**Numerical values of the constant (population dynamics in the Poisson tree model; Monte Carlo, NOT certified).** For the
radius-$r$ cavity rule (Section 5), $\theta=0.99$, the rule used on $\lambda\in(0.99,16)$ and rule F on $(16,64)$:

| radius $r$ | 2 (rule F) | 3 (two-step rule) | 4 | 6 | 8 | 12 | 13 |
|---|---|---|---|---|---|---|---|
| $\kappa$ ($n/d$ constant on sparse rows) | 1.314 | 0.92 | 0.77 | 0.65 | 0.60 | 0.57 | 0.56 |
| coefficient $1+\kappa$ | 2.32 | 1.92 | 1.77 | 1.65 | 1.60 | 1.57 | 1.56 |

Estimated numerical error $\pm0.02$ (statistical error of each cost value $\le5\cdot10^{-4}$, trapezoid rule on 19 nodes).

**Which coefficient is proved.** Rigorously: $1+\kappa_\psi$ for every local rule $\psi$, with $\kappa_\psi$ an explicit integral of an
explicit tree expectation. Its *value* for $r\ge3$ is known only by Monte Carlo: $1.92$ for the two-step rule ($r=3$), $1.56$ for
$r=13$. So: **coefficient $<1.95$ (radius 3) and $<1.60$ (radius 13), conditional only on the numerical evaluation of these tree
constants** (margins $0.03$–$0.04$, larger than the estimated error, but not interval arithmetic). Unconditionally below $2.32$
nothing new is certified. The lower bound is $\frac32$; the numbers decrease towards $\approx1.5$ with $r$.

**Not proved.** (i) $\lim_r\kappa_r=\frac12$ (equivalent to "sequential entropy = Bethe value" for the Poisson tree; it would give
the coefficient exactly $\frac32$). (ii) A certified enclosure of any $\kappa_r$, $r\ge3$.

**Other outcomes.** (b) Within radius 2 nothing beats rule F in the tree model (Remark 5.2). (c) The depth-$k$ numerics of
`latin_lossB.md` §7 are confirmed (Section 5). The earlier target "Loss A at scale $\lambda\sim d$" does not exist (Section 6),
in agreement with `latin_lossA_predictor.md`.

## 1. Local rules, the cover, and the coupling

**Unfolding.** Let $\tilde G$ be the universal cover of $G$ at $u$: its vertices are the non-backtracking walks in $G$ starting at
$u$, a walk being adjacent to its one-step extensions; $\phi$ maps a walk to its end vertex. $\tilde G$ is the $d$-regular tree,
$\phi$ is a bijection on every neighbourhood, so $\tilde\sigma=\phi^{-1}(\sigma)$ is a perfect matching of $\tilde G$. The root is
$o$ ($\phi(o)=u$). A vertex is a *column vertex* or a *symbol vertex* according to its image. For a configuration
$\eta\in\{0,1\}^{\text{column vertices}\setminus o}$ ("unrevealed" $=1$), a symbol vertex is *available* if its
$\tilde\sigma$-partner is $o$ or has $\eta=1$.

**Exploration $\mathrm{Expl}_r(\eta)$** (a deterministic adaptive procedure; depth = distance from $o$). Start with $R=\{o\}$.
Process the column vertices of $R$ in a fixed (say depth-first) order. For a column vertex $\tau\in R$ at depth $<r$ and each child
symbol $v$ of $\tau$: if the partner of $v$ is $\tau$, $v$ is available; otherwise the partner is a child $\tau'$ of $v$, *consult*
$\eta_{\tau'}$, and $v$ is available iff $\eta_{\tau'}=1$. For each available $v$ at depth $<r$: consult all children of $v$ not yet
consulted; those with $\eta=1$ are put into $R$. The *outcome* is the rooted tree $\mathcal T$ spanned by $o$, $R$ and the available
symbols found, with the mark "partner of $o$" on one child of the root.

*Facts.* (a) A column vertex $\tau$ is consulted iff every column vertex $\ne o$ strictly between $o$ and $\tau$ has $\eta=1$ and
every symbol vertex $v$ on the path from $o$ to $\tau$ is available, except that for the last one this is not required when $\tau$
is its partner. Let $\mathrm{Req}(\tau)$ be the set of column vertices whose value $1$ this requires: the column ancestors of
$\tau$ other than $o$, and the partner-children of the symbol ancestors of $\tau$ (other than $\tau$ itself). (b) Without the mark,
$\mathcal T$ is the unfolding to depth $r$ at $u$ of the residual graph $H$ when $\eta=\xi\circ\phi$ (with $\xi_u=1$): a symbol
is in $H$ iff its partner is unrevealed. So the unmarked $\mathcal T$ is a function of the revealed information
$(G,U,\sigma|_{C\setminus U})$; only the mark depends on $\sigma(u)$.

**Definition 1.1.** A *local rule of radius $r$* is a map $\psi$ assigning to every finite rooted tree $\mathcal T$ (unmarked) a
probability distribution on the children of its root. In $G$ it guesses $\sigma(u)=w\in A$ with probability
$\psi(\mathcal T)(\tilde w)$, where $\mathcal T$ is the unmarked outcome for $\eta=\xi\circ\phi$ and $\tilde w$ the child of $o$
over $w$ (the children of the root are exactly the lifts of $A$). Its cost is $\Psi=-\ln\psi(\mathcal T)(\text{marked child})\in[0,\infty]$,
a function of the marked outcome. For $\epsilon\in(0,1)$ the *$\epsilon$-mixed rule* is
$q=(1-\epsilon)\psi+\epsilon\,\mathrm{Unif}(A)$, with cost
$$-\ln q(\sigma(u))\le\Psi_\epsilon:=\min\Big(\Psi+\ln\tfrac1{1-\epsilon},\ \ln\tfrac{|A|}\epsilon\Big).$$
$q$ is a probability distribution on $A\ni\sigma(u)$ determined by revealed data, so it may be used in Gibbs' inequality ([P] (4.1)).

**Tree model.** $\eta'$ i.i.d. Bernoulli$(s)$ on the column vertices of the $d$-regular tree with a perfect matching and a root
column (all such triples are isomorphic, `latin_route_bp.md` Lemma 2.1). $C^{\psi,\epsilon}_d(s)=\mathbb E\,\Psi_\epsilon(\mathrm{Expl}_r(\eta'))$.

**Lemma 1.2 (coupling).** Fix $(G,\sigma,u)$, $s$, and let $\eta=\xi\circ\phi$. There are i.i.d. Bernoulli$(s)$ variables
$(\eta'_\tau)$ on the same probability space and an event $\mathrm{bad}$ such that $\mathrm{Expl}_r(\eta)=\mathrm{Expl}_r(\eta')$
(as marked trees) outside $\mathrm{bad}$, and
$$\Pr[\mathrm{bad}]\le\sum_{\tau:\ \phi(\tau)=u,\ \tau\ne o}s^{|\mathrm{Req}(\tau)|}+2\sum_{\tau'\ne\tau:\ \phi(\tau')=\phi(\tau)}s^{|\mathrm{Req}(\tau)\cup\mathrm{Req}(\tau')\cup\{\tau\}|},$$
the sums being over consulted-type column vertices, i.e. at depth $\le r+1$ (depth $r+1$ occurs for odd $r$: the partner of a symbol at depth $r$), ordered pairs in the second. Consequently
$$\mathbb E_\xi\big[-\ln q(\sigma(u))\big]\le C^{\psi,\epsilon}_d(s)+\mathbb E\Big[\ln\tfrac{|A|}\epsilon\,\mathbf 1_{\mathrm{bad}}\Big].$$

*Proof.* Run $\mathrm{Expl}_r$ and answer its consultations one at a time. Let $(\zeta_j)$ be fresh i.i.d. Bernoulli$(s)$ variables.
When the $j$-th consulted vertex $\tau_j$ has an image $x=\phi(\tau_j)\ne u$ that is not the image of an earlier consulted vertex,
answer $\eta'_{\tau_j}=\xi_x$; otherwise ($\tau_j$ is a *repeat*) answer $\eta'_{\tau_j}=\zeta_j$. Unconsulted vertices get fresh
variables. $\tau_j$ is a function of the earlier answers, and these are functions of the $\xi_y$ at other columns $y$ and of fresh
variables; so each answer is Bernoulli$(s)$ and independent of the earlier ones: $\eta'$ is i.i.d. Let
$\mathrm{bad}=\{\exists j:\tau_j\text{ a repeat and }(\phi(\tau_j)=u\text{ or }\xi_{\phi(\tau_j)}=1\text{ or }\zeta_j=1)\}$. Outside
$\mathrm{bad}$, by induction on $j$ the exploration of $\eta$ consults the same vertices and gets the same answers (at a repeat
both answers are $0$), so the outcomes coincide; the mark is the same vertex. For the probability: if $\tau$ is a consulted repeat
with image $x\ne u$, let $\tau'$ be the first consulted vertex with image $x$; then $\eta'_{\tau'}=\xi_x$, both $\tau,\tau'$ are
consulted in the exploration of $\eta'$, and ($\eta'_{\tau'}=1$ or $\eta'_\tau=1$). By Fact (a), under the i.i.d. law
$\Pr[\tau,\tau'\text{ consulted},\eta'_\tau=1]=s^{|\mathrm{Req}(\tau)\cup\mathrm{Req}(\tau')\cup\{\tau\}|}$, and the same with
$\tau,\tau'$ exchanged; a repeat with image $u$ contributes $\Pr[\tau\text{ consulted}]=s^{|\mathrm{Req}(\tau)|}$. The last claim:
outside $\mathrm{bad}$ the cost is at most $\Psi_\epsilon(\mathrm{Expl}_r(\eta'))$, on $\mathrm{bad}$ at most $\ln(|A|/\epsilon)$,
and $\Psi_\epsilon\ge0$. $\square$

## 2. Paying for the repeats

**Patterns.** A *pattern* is a pair $(k,E)$: $k\ge2$, $E$ a set of ordered pairs $(a,b)$, $a\ne b\in\{0,\dots,k-1\}$, such that the
graph on $\{0,\dots,k-1\}$ with these edges is connected and $|E|\ge k$. A *copy* of the pattern in $(G,\sigma)$ is a $k$-tuple of
distinct columns $(c_0,\dots,c_{k-1})$ such that $(c_a,\sigma(c_b))$ is an edge of $G$ for all $(a,b)\in E$ (these are not
$\sigma$-edges). $N_{k,E}(G,\sigma)$ is the number of copies.

**Lemma 2.1 (repeats give patterns).** For every $(G,\sigma)$, $s$ and $r$:
$$\sum_{u\in C}\Pr\nolimits_u[\mathrm{bad}]\le c_r\sum_{(k,E)\in\mathcal P_r}2\,s^{k-1}N_{k,E}(G,\sigma),$$
where $\mathcal P_r$ is a finite set of patterns with $k\le2r+3$ and $c_r$ a constant, both depending on $r$ only.

*Proof.* Consider a term of Lemma 1.2 given by $\tau'\ne\tau$ with $\phi(\tau)=\phi(\tau')=x$ (for the first sum take $\tau'=o$,
$x=u$). $\tau,\tau'$ are two distinct non-backtracking walks $W,W'$ from $u$ to $x$ of length $\le r+1$. Let $V$ be the set of columns
consisting of $u$, the columns on $W\cup W'$, and $\pi(v)$ for every symbol $v$ on $W\cup W'$; let $k=|V|$. Every symbol $v$ on
$W\cup W'$ is $\sigma(c)$ for some $c\in V$. Let $F$ be the set of edges of $G$ traversed by $W$ or $W'$ that are not in $\sigma$;
each is $(c,\sigma(c'))$ with $c\ne c'\in V$. The graph with vertex set $V\cup\sigma(V)$ and edge set $F\cup\{(c,\sigma(c)):c\in V\}$
is connected (it contains the walks, and every other vertex is joined to them by a $\sigma$-edge), has $2k$ vertices, and contains
a cycle, because two distinct non-backtracking walks with the same end points cannot both lie in a tree. Hence $k+|F|\ge2k$.
Numbering $V$ with $u\mapsto0$ gives a pattern $(k,E)$, $|E|=|F|\ge k$, and a copy of it with $c_0=u$. Every column of
$V\setminus\{u\}$ other than $x$ is the image of a vertex of $\mathrm{Req}(\tau)\cup\mathrm{Req}(\tau')$: a column on a walk
strictly between $u$ and $x$ is a column ancestor; for a symbol $v$ on a walk between consecutive columns $c,c'$, $\pi(v)$ is
$c$, or $c'$, or the partner-child of the lift of $v$, which is in $\mathrm{Req}$ unless it is the end vertex itself. So the exponent
in Lemma 1.2 is at least $k-1$ ($x$ is accounted for by $\tau$, or $x=u$). Finally the pair $(\tau,\tau')$ is determined by $u$, the
copy and the two walks inside the pattern; there are at most $c_r$ pairs of walks of length $\le r+1$ in a pattern, and
$k\le2r+3$, $|E|\le2r+2$. $\square$

**Lemma 2.2 (pattern counts by exchangeability).** Let $X$ be a uniformly random Latin square, $G_i,\sigma_i$, $d=n-i+1$ as in
[P] Section 3, and $(k,E)$ a pattern. Then
$$\mathbb E\,N_{k,E}(G_i,\sigma_i)\le\mathrm{Bell}(|E|)\Big(d^k+n\,d^{k-2}+\frac{4d^{k-1}}{n^2}\mathbb E\,I(X)\Big),$$
which is at most $\mathrm{Bell}(|E|)\,(3d^k+n\,d^{k-2})$ for large $n$ by `[KSS]`.

*Proof.* As in [P] Lemma "exchangeability": given the unordered set $\mathcal D$ of rows, $\sigma_i$ is a uniform $M^*\in\mathcal D$ and
a set of edges lying in exactly $m$ rows other than $M$ is in $G_i$, with $M^*=M$, with probability
$\frac1n\frac{(d-1)_m}{(n-1)_m}\le\frac1n(d/n)^m$. Fix $\mathcal D$, $M$. For a copy in $(K_{n,n},M)$ let its *row pattern* be the
partition of $E$ into classes of edges lying in the same row; fix a partition $\varpi$ with $m$ classes.

*(i) $m\ge k$.* There are at most $n^k$ copies; contribution $\le n\cdot n^k\cdot\frac1n(d/n)^m\le d^k$.

*(ii) $m\le k-1$ and some class can be deleted leaving the pattern connected.* Take a spanning tree avoiding that class. A copy is
determined by $c_0$ and the rows of the at most $m-1$ classes met by the tree: if $c_a$ is known and the tree edge $(a,b)$ has row
$\rho$ then $c_b=M^{-1}(\rho(c_a))$; if the edge is $(b,a)$ then $c_b=\rho^{-1}(M(c_a))$. So there are at most $n^m$ copies;
contribution $\le n\cdot n^m\cdot\frac1n(d/n)^m=d^m\le d^k$.

*(iii) $m\le k-2$, otherwise.* The same argument with any spanning tree gives $\le n^{m+1}$ copies; contribution $\le n\,d^m\le n\,d^{k-2}$.

*(iv) $m=k-1$ and every class is a cut.* Let $T$ be a spanning tree. It meets all $k-1$ classes and has $k-1$ edges, so it has
exactly one edge in each class. As $|E|\ge k$ there is an edge $f\notin T$. For every tree edge $g$ on the cycle of $T+f$,
$T-g+f$ is a spanning tree, which must meet the class of $g$; hence $f$ lies in the class of $g$. Distinct tree edges are in
distinct classes, so the cycle is $\{f,g\}$: $f=(a,b)$, $g=(b,a)$, and the edges $(c_a,M(c_b))$, $(c_b,M(c_a))$ lie in one row
$\rho$. Then the rows $M,\rho$ and the columns $c_a,c_b$ form an intercalate. Given $M$ there are $2I_M$ choices of
$(\rho,c_a,c_b)$, where $I_M$ is the number of intercalates meeting the row $M$, $\sum_MI_M=2I$; the rest of the copy is determined
by the rows of the other $k-2$ tree edges. Contribution $\le\sum_M2I_Mn^{k-2}\cdot\frac1n(d/n)^{k-1}=4I\,d^{k-1}/n^2$.

There are at most $\mathrm{Bell}(|E|)$ partitions. $\square$

**Lemma 2.3 (total payment).** For fixed $r,\Lambda,\epsilon$ there is $c$ such that for a uniformly random Latin square, all large
$n$ and all $d\le n$, with $(G,\sigma)=(G_i,\sigma_i)$,
$$\mathbb E\sum_{u\in C}\int_0^{\Lambda/d}\mathbb E_\xi\Big[\ln\tfrac{|A|}\epsilon\,\mathbf 1_{\mathrm{bad}}\Big]ds\ \le\ c\Big(\sqrt{n/d}+n\,d^{-3/2}\Big).$$

*Proof.* By Lemmas 2.1, 2.2 and $\int_0^{\Lambda/d}2s^{k-1}ds=2\Lambda^k/(kd^k)$,
$\mathbb E\sum_u\int_0^{\Lambda/d}\Pr_u[\mathrm{bad}]\,ds\le c'(1+n/d^2)$. Also $|A|=1+\sum_{w\in N(u)\setminus\sigma(u)}\xi_{\pi(w)}$ is
$1+\mathrm{Bin}(d-1,s)$, so $\mathbb E\ln^2(|A|/\epsilon)\le2\ln^2\frac1\epsilon+2(\lambda+\lambda^2)$ and
$\sum_u\int_0^{\Lambda/d}\mathbb E\ln^2(|A|/\epsilon)\,ds\le c''n/d$. Apply the Cauchy–Schwarz inequality on the product of the
probability space, $u$ and $s$: the left side is at most $\sqrt{c''(n/d)\,c'(1+n/d^2)}$. $\square$

## 3. The tree constants

**Residual tree.** In the tree model the outcome of $\mathrm{Expl}_r(\eta')$ is a multitype Galton–Watson tree. Types of the
vertices kept: a *P-symbol* (its partner is its parent; the root's partner is one) has $\mathrm{Bin}(d-1,s)$ children, all
*chooser columns*; an available *C-symbol* (partner is a child) has one *P-column* child and $\mathrm{Bin}(d-2,s)$ chooser columns;
a chooser column has one P-symbol child and $\mathrm{Bin}(d-2,s)$ C-symbols; a P-column has $\mathrm{Bin}(d-1,s)$ C-symbols; the root
has its partner (marked) and $\mathrm{Bin}(d-1,s)$ C-symbols; all independent, cut at depth $r$.

**Definition 3.1.** The *Poisson tree* $\mathcal T_\lambda$ is the same with every binomial replaced by Poisson$(\lambda)$.
$C^\psi_\infty(\lambda)=\mathbb E\,\Psi(\mathcal T_\lambda)$ and $C^{\psi,\epsilon}_\infty(\lambda)=\mathbb E\,\Psi_\epsilon(\mathcal T_\lambda)
\le C^\psi_\infty(\lambda)+\ln\frac1{1-\epsilon}$.

**Lemma 3.2.** For fixed $r,\Lambda,\epsilon$ there is $c$ with $|C^{\psi,\epsilon}_d(s)-C^{\psi,\epsilon}_\infty(ds)|\le c\sqrt s$ for $d\ge3$, $s\le\Lambda/d$.

*Proof.* As in [P] Lemma "Fpois": $\mathrm{Bin}(k,s)$, $k\in\{d-1,d-2\}$, and Poisson$(ds)$ can be coupled to differ with
probability $\le s(\lambda+2)$. Build both trees with coupled offspring numbers. The Poisson tree has expected size at most
$c_1=c_1(r,\Lambda)$, so the trees differ with probability $\le c_1(\Lambda+2)s$. $0\le\Psi_\epsilon\le\ln\frac1\epsilon+\ln|A|$ with
$|A|-1$ binomial or Poisson of mean $\le\Lambda$, so $\Psi_\epsilon$ has second moment $\le c_2$ in both models; Cauchy–Schwarz. $\square$

## 4. Proof of Theorem T

**Proposition 4.1 (row bound).** Fix $\psi$ of radius $r$, $0<\theta<1<\Lambda$, $\epsilon\in(0,1)$. For $d_0\le d\le n$ and large $n$,
$$H(\sigma_i\mid\sigma_1,\dots,\sigma_{i-1})\le n(\ln d-1)+\Big(K_0^*-I(\Lambda)+\int_\theta^\Lambda C^\psi_\infty\,d\lambda+\Lambda\ln\tfrac1{1-\epsilon}\Big)\frac nd+\ln d
+O\Big(1+\sqrt{n/d}+\frac n{d^{3/2}}\Big).$$

*Proof.* As in [P] Propositions "truncated row bound"/"rowF", with $s_0=\theta/d$, $s_1=\Lambda/d$: the columns with $s<s_0$ form a
block, bounded by alternating cycles, $\ln2\sum_\ell s_0^\ell\mathbb Ea_\ell\le\ln2(\frac{\theta^2}{1-\theta}+1)+O(n/d^2)$ ([P] Corollary "alt");
a column with $s\ge s_1$ is guessed by the rule $1/M_w$, at cost $\Phi_d(s)$ plus corrections whose total is $\le A_d\mathbb EQ+A^0_d\mathbb EQ^0\le\ln d+O(1)$;
a column with $s_0\le s<s_1$ is guessed by the $\epsilon$-mixed rule $q$. By Lemma 1.2, Lemma 2.3 and Lemma 3.2 the columns of the
middle range cost at most
$$n\int_{s_0}^{s_1}C^{\psi,\epsilon}_d\,ds+c\big(\sqrt{n/d}+nd^{-3/2}\big)\le\frac nd\int_\theta^\Lambda C^{\psi,\epsilon}_\infty\,d\lambda+c'\big(\sqrt{n/d}+nd^{-3/2}\big).$$
Finally $n\int_{s_1}^1\Phi_d=n\int_{s_0}^1\Phi_d-n\int_{s_0}^{s_1}\Phi_d$; the first term is at most $n(\ln d-1)+(K_0^*-I(\theta))\frac nd+O(n/d^2)$
(proof of [P] Proposition "rowA"), and the second is at least $\frac nd\int_\theta^\Lambda\Phi_\infty-O(n/d^2)$ by
[P] Lemma "Fpois"(b) ($\Phi_d(s)\ge\Phi_\infty(ds)-(4+2\Lambda)s$ for $s\le\Lambda/d$, $d\ge2\Lambda(1+\Lambda)$). $\square$

*Proof of Theorem T.* Exactly [P] Section 8.5: rows $d\ge\eta n$ by the dense row bound; rows $d_0\le d<\eta n$ by Proposition 4.1
($\sum_d\ln d\le\eta n\ln n$, $\sum_d(\sqrt{n/d}+nd^{-3/2})=O(n)$); $O(1)$ rows by Brégman. The coefficient is
$1+\kappa_\psi+\Lambda\ln\frac1{1-\epsilon}+\frac\eta2$; choose $\epsilon,\eta$ small. $\square$

*Remarks.* (1) The rule may depend on $s$: e.g. $\psi$ on $(\theta,\Lambda_1)$ and rule F on $(\Lambda_1,\Lambda)$. (2) For rule F,
Theorem T reproduces [P] Theorem "forced" without the splitting lemma, with a worse error term ($\sqrt{n/d}$ instead of $O(1)$).
(3) `[KSS]` is used only through $\mathbb EI=O(n^2)$; without it Lemma 2.2(iv) gives $n\,d^{k-1}$ and an extra $O_\Lambda(n/d)$ per row.

## 5. The cavity family: numerical values (not certified)

**Rule.** On a rooted tree, messages are computed from the leaves: a column vertex sends $m=1/\sum\ell$ (sum over its children),
a symbol vertex sends $\ell=1/\sum m$, with $1/0=\infty$, $1/\infty=0$; a column at depth $r$ sends $1$ ($r$ even), a symbol at
depth $r$ sends $1$ ($r$ odd). The radius-$r$ cavity rule guesses the child $w$ of the root with probability
$\ell_w/\sum\ell$ (a child with $\ell=\infty$ is forced). $r=2$ is rule F; $r=3$ is the two-step rule (the weight of $w$ is
$1/\sum_{c}1/N_c$, $N_c$ = number of other available symbols of the competing column $c$). For even $r$ it is the posterior of the tree measure
(`latin_route_bp.md` Proposition 2.3). In $\mathcal T_\lambda$ the messages of the four types satisfy, with $\sum^{\mathrm{Po}}$ a
sum of a Poisson$(\lambda)$ number of independent copies,
$$\ell_P=\frac1{\sum^{\mathrm{Po}}m_C},\quad\ell_C=\frac1{m_P+\sum^{\mathrm{Po}}m_C},\quad m_C=\frac1{\ell_P+\sum^{\mathrm{Po}}\ell_C},\quad m_P=\frac1{\sum^{\mathrm{Po}}\ell_C},\qquad
C^{(r)}_\infty(\lambda)=\mathbb E\ln\Big(1+\frac{\sum^{\mathrm{Po}}\ell_C}{\ell_P}\Big).$$
This is the recursion $a\leftarrow\sum b$, $b\leftarrow1/(1/a+\sum b)$ of `latin_lossB.md` §7.

**Values** (population dynamics, populations $4\cdot10^5$, $2\cdot10^6$ root samples, s.e. $\le5\cdot10^{-4}$; `ppd.py`):

| $\lambda$ | $\ln^+\lambda$ | $r=2$ | 3 | 4 | 6 | 8 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 0 | 0.1178 | 0.0469 | 0.0210 | 0.0045 | 0.0011 | 0.0001 | 0.0000 |
| 1 | 0 | 0.3374 | 0.2161 | 0.1552 | 0.0904 | 0.0591 | 0.0313 | 0.0277 |
| 1.5 | 0.4055 | 0.5665 | 0.4403 | 0.3776 | 0.3058 | 0.2704 | 0.2406 | 0.2369 |
| 2 | 0.6931 | 0.7770 | 0.6680 | 0.6156 | 0.5613 | 0.5416 | 0.5332 | 0.5304 |
| 3 | 1.0986 | 1.1280 | 1.0584 | 1.0292 | 1.0090 | 1.0072 | 1.0051 | 1.0045 |
| 4 | 1.3863 | 1.4001 | 1.3556 | 1.3430 | 1.3345 | 1.3334 | 1.3326 | 1.3336 |
| 6 | 1.7918 | 1.7971 | 1.7791 | 1.7754 | 1.7729 | 1.7724 | 1.7714 | 1.7741 |
| 8 | 2.0794 | 2.0821 | 2.0716 | 2.0710 | 2.0709 | 2.0706 | 2.0710 | 2.0704 |

The column $r=2$ agrees within $0.001$ with the quadrature values of $C_\infty$ in [P] ($0.3377$, $0.7779$, $1.4008$). **Item (c):** the values
$0.04,0.25,0.53,1.004,1.333,1.773,2.070$ at $\lambda=1,1.5,2,3,4,6,8$ quoted from `latin_lossB.md` are confirmed as the large-$r$
limits (at $\lambda=1$, critical, the cost still decreases: $0.028$ at $r=13$; for $\lambda<1$ it tends to $0$). The limit is below
$\ln^+\lambda$ for $\lambda>1$.

**Constants.** Gain over rule F, $\int_{0.99}^{16}(C^{(2)}_\infty-C^{(r)}_\infty)d\lambda$ (trapezoid, 19 nodes): $0.399,0.545,0.666,0.717,0.747,0.750$
for $r=3,4,6,8,12,13$; subtracting from $1.314$ gives the table of Section 0. $\int_1^{16}(C^{(r)}_\infty-\ln\lambda)d\lambda=-0.109,-0.255,-0.375,-0.425,-0.456,-0.459$; the value $-\frac12$
(up to the tail beyond 16 and $\int_0^1C^{(r)}_\infty\to0$) would give $\kappa=\frac12$.

**Remark 5.2 (item (b): nothing better at radius 2).** *Proved:* in $\mathcal T_\lambda$ cut at depth 2, rule F is the conditional
law of the mark given the unmarked tree. Indeed, given that the root has $N$ children the mark is uniform among them; the marked
child has Poisson$(\lambda)$ children and every other child $1+$Poisson$(\lambda)$ children, independently. With $p$ the Poisson
weights and $M'_w$ the number of children of $w$, the likelihood of "the mark is $w$" is
$p(M'_w)\prod_{w'\ne w}p(M'_{w'}-1)\propto p(M'_w)/p(M'_w-1)=\lambda/M'_w$ (and a child with $M'_w=0$ is the mark). By Gibbs'
inequality every rule of radius 2 has $C^\psi_\infty(\lambda)\ge C_\infty(\lambda)$ for each $\lambda$: weights $g(M_w-1)$ or
$g(M_w,|A|)$ cannot give a smaller constant than rule F through Theorem T (nor through [P] Section 9, whose main term is the same). An improvement needs a larger radius, and by Theorem T a larger radius is all that is needed. *Not re-proved here:* the
analogous statement for even $r>2$ (`latin_route_bp.md` Proposition 2.3 proves it for the $d$-regular tree measure).

## 6. The earlier target (Loss A at scale $\lambda\sim d$): it does not exist

Found before the update, independently of the other notes, and still applicable.

* For fixed $s$ the rule $1/M_w$ costs $\ln(ds)+O(d^{-2})$ in the tree model, with no Jensen loss at order $1/d$
  ($\mathbb E\ln M_{w_0}=\ln\lambda+\frac{1-s}{2\lambda}$, $\mathbb E\ln Z=-\frac{1-s}{2\lambda}$, up to $O(\lambda^{-2})$).
* The exact posterior of every depth gains only $O(1/(d\lambda))$ there: one more cavity step changes the weight $1/M_w$ by a
  relative $O(1/\lambda)$ (an average of about $\lambda$ independent relative fluctuations of size $\lambda^{-1/2}$). Population dynamics for
  the $d$-regular tree (`pd2.py`, radius 4 to 10, two seeds): $d\,(\text{cost}-\ln(ds))\approx-0.07,-0.017$ for $d=20$, $s=0.5,0.75$ and
  $\approx-0.025,-0.008$ for $d=40$ (s.e. $0.003$–$0.007$), against the predicted $-(1-s)=-0.5,-0.25$. A paired simulation of radius 4 against
  radius 2 on the same trees (`paired.py`, $d=40$) gives $d\,\Delta=-0.027\pm0.009$ ($s=0.5$), $-0.002\pm0.004$ ($s=0.75$).
* So the density is $\ln(ds)$ at scale $\lambda\sim d$ and the term $\frac n{2d}$ is a constant of integration from $\lambda=O(1)$:
  $\int_1^\infty(h_\infty-\ln\lambda)d\lambda=-\frac12$ for the true tree density $h_\infty$, which is therefore below $\ln^+\lambda$; this is what Section 5 shows.

## 7. Checks

* **Lemma 1.2** (`couple.py`): radius $2,3,4$ cavity rules on $K_{5,5}$ minus a perfect matching, the circulants $\mathbb Z_9\{0,1,3,4\}$,
  $\mathbb Z_{13}\{0,1,4,6\}$, $\mathbb Z_{13}\{0,1,3\}$ and the Heawood graph, $s\in\{0.15,0.4\}$, random $\sigma,u$, 4000 samples
  each (30 runs): in every sample without a bad repeat the two guesses coincide (0 violations); the tree cost $\mathbb E\Psi(\eta')$
  agrees between graphs of equal degree within sampling error (e.g. $d=4,r=3,s=0.15$: $0.0436,0.0425,0.0423$); the inequality
  $\mathbb E\,\text{cost}_G\le\mathbb E\Psi(\eta')+\ln\frac1{1-\epsilon}+\mathbb E[\ln\frac{|A|}\epsilon\mathbf 1_{\mathrm{bad}}]$ (a consequence of Lemma 1.2) holds in all runs. For $r=2$, $P(\mathrm{bad})=0$ on the three graphs without 4-cycles, as it
  must; for $r=3$ it is positive on the Heawood graph (6-cycles, through the depth-4 partners). The bound on $\Pr[\mathrm{bad}]$ by the sum over pairs was not tested separately.
* **Lemma 2.2** (`countcheck.py`): exact $\mathbb EN_{k,E}(G_i,\sigma_i)$ over all Latin squares of order 4 and 5 (via reduced
  squares) and 60 random reduced squares of order 6, all $d\ge2$, seven patterns (2-cycle, triangle, 2-cycle with pendant edge,
  transitive triangle, 4-cycle, 2-cycle with path, a pattern with $k=3,|E|=4$): the bound holds in all cases (it is far from tight
  for such $n$; e.g. $n=6,d=4$, triangle: $25.97\le519$).
* **Rule F by the splitting argument** (found independently before the update, `stepcheck.py`, `rowcheck2.py`): on the small
  graphs tested ($d=3,4$: complete bipartite graphs minus matchings, unions, circulants, Heawood) each splitting step had the
  predicted sign and the end point was $C_d(s)$; no violation of [P] Lemma "cost of rule F" was found.
* **Numerics**: radius-2 population dynamics against the quadrature of [P] (Section 5).
* Not checked on small cases: Theorem T itself (it is an asymptotic statement), Lemma 3.2.

Adversarial re-reading, points verified: the rule uses only the unmarked outcome (revealed data); $\eta'$ is i.i.d. because each
answer uses a variable not used before; the exponent of $s$ counts distinct columns of the image because distinct columns have
distinct lifts in $\mathrm{Req}$; in Lemma 2.2(iv) parallel edges of a pattern are $(a,b),(b,a)$, which is an intercalate; the
integration over $s\in(0,\Lambda/d)$ supplies the factor $d^{-k}$ that makes every pattern count $O(1+n/d^2)$.

## 8. Open

1. Prove $\lim_r\int_1^\infty(C^{(r)}_\infty-\ln\lambda)\,d\lambda=-\frac12$ and $\int_0^1C^{(r)}_\infty\to0$, i.e. that the sequential
   entropy of the Poisson tree model equals its Bethe value. With Theorem T this gives the coefficient $\frac32$ exactly.
2. Certified enclosures of $\kappa_r$ for some $r\ge3$ (a deterministic evaluation of a nested Poisson expectation; for $r=3$ the
   Laplace-transform method of [P] Section 9.3 extends with one more level).
3. The whole chain ([P] and this note) is unrefereed.
