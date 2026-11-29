# Latin squares, route "belief propagation": what the cavity guessing rule can and cannot give

**Status in one paragraph.** No new coefficient is proved. The rigorous upper bound stays
$\ln L_n\le n^2(\ln n-2)+3.53\,n\ln n+O(n)$. What is proved here (Sections 2–5): the depth-$k$ cavity
rule is an exact conditional law of an explicit measure on the tree; its cycle-free cost
$\tau_d^{(k)}$ is non-increasing in $k$; **no local rule at all can have cycle-free cost below the
Bethe value** $B_d=\ln d-1+\frac1{2d}+O(d^{-2})$, so $\tfrac12$ is the best constant any such rule
can reach and it coincides with the Gurvits lower bound; and a Brégman-type bound for $C_4$-free
regular bipartite graphs. What is only numerical (Section 6): $\tau_d^{(k)}\to B_d$ as $k\to\infty$,
i.e. the full cavity rule does reach $\tfrac12$ in the cycle-free model, but slowly in $k$. What is
open (Sections 7–8): a proof of that limit, and above all the cycle control, which for the
leftover graph of a Latin square is a first-order effect, not an error term.

Sections 6–8 were written under a time limit; the proofs in Sections 2–5 were re-read once, not
refereed.

---

## 1. Setting

Entropy set-up as in `writeup/latin_squares.tex`: $G$ is a $d$-regular bipartite graph on columns
$C$ and symbols $S$, $|C|=|S|=n$, $\sigma$ a perfect matching, $(t_c)_{c\in C}$ i.i.d. uniform on
$[0,1]$; column $u$ is guessed at time $t_u$, when $R=\{c:t_c<t_u\}$ is revealed and
$U=C\setminus R$ is not. For any rule $q$ (a probability distribution on $N(u)$ computed from
$G$, $t$, $\sigma|_R$),

$$H(\sigma\mid P)\ \le\ \mathbb E\sum_{u\in C}-\ln q_u(\sigma(u))\qquad\text{(chain rule + Gibbs).}\tag{1.1}$$

Conditionally on $t_u=1-s$ the other columns are unrevealed independently with probability $s$.
The **residual graph** $H$ is the induced graph on $U\cup\sigma(U)$.

**Cavity rule.** On $H$, for a symbol $w$ and a column $c$ adjacent in $H$,

$$r_{w\to c}=\frac1{\sum_{c'\in N_H(w)\setminus c}\rho_{c'\to w}},\qquad
\rho_{c'\to w}=\frac1{\sum_{w''\in N_H(c')\setminus w}r_{w''\to c'}},\qquad q_u(w)\propto r_{w\to u},\tag{1.2}$$

with $1/0=\infty$, $1/\infty=0$. The depth-$2j$ rule iterates (1.2) on the ball of radius $2j$
around $u$ (unfolded to a tree), starting from $\rho=1$ at the unrevealed columns at distance $2j$.

**Tree model.** $T_d$ is the infinite $d$-regular tree, bipartite into columns and symbols, with
a perfect matching $\sigma$, a root column $u$, and reveal times as above. $B_m(v)$ is the ball
of radius $m$. A *local rule of radius $\varrho$* is a rule in which $q_u$ depends only on the
isomorphism class of $B_\varrho(u)$ with its marks (which columns are revealed, and $\sigma(c)$
for revealed $c$), equivariantly. Bethe value:

$$B_d=\ln\frac{(d-1)^{d-1}}{d^{d-2}}=\ln d+(d-1)\ln\Big(1-\frac1d\Big)=\ln d-1+\frac1{2d}+O(d^{-2}).$$

---

## 2. The tree measure $\mu$ and the meaning of the truncated recursion (proved)

**Definition.** $\mu$ is the law of the random perfect matching of $T_d$ built from the root
column $u$: $u$ chooses its partner uniformly among its $d$ neighbours; then, level by level,
every vertex not matched to its parent (a *chooser*) chooses its partner uniformly among its
$d-1$ children.

**Lemma 2.1 (transitivity).** For two perfect matchings $\sigma,\sigma'$ of $T_d$ and columns
$u,u'$ there is an automorphism of $T_d$ mapping $(\sigma,u)$ to $(\sigma',u')$; the same holds
for balls $B_m(u),B_m(u')$ with matchings in which every vertex at distance $<m$ is matched.

*Proof.* Map $u\mapsto u'$ and $\sigma(u)\mapsto\sigma'(u')$, the other $d-1$ neighbours
bijectively. Inductively, a vertex $v$ already mapped to $v'$ is matched to its parent iff $v'$
is (the parent edge was mapped as a matching/non-matching edge accordingly); if not, map the
partner child to the partner child and the remaining $d-2$ children bijectively; if yes, map the
$d-1$ children bijectively. $\square$

**Lemma 2.2 (uniformity, invariance).** For every $m\ge1$ the restriction of $\mu$ to $B_m(u)$ is
uniform on the set $\Omega_m$ of matchings of $B_m(u)$ that cover every vertex at distance $<m$.
Consequently $\mu$ is invariant under all automorphisms of $T_d$.

*Proof.* A configuration in $\Omega_m$ has probability $\frac1d(d-1)^{-(c_1+\dots+c_{m-1})}$,
where $c_j$ is the number of choosers at level $j$. Level $j$ has $N_j=d(d-1)^{j-1}$ vertices;
those matched to their parent are in bijection with the choosers of level $j-1$, so
$c_j=N_j-c_{j-1}$, $c_0=1$: the $c_j$ do not depend on the configuration. For another root $u'$
and $B_m(u')\subset B_{m'}(u)$, each element of $\Omega_m(u')$ has the same number of extensions
to $\Omega_{m'}(u)$: extend outwards from $B_m(u')$; the vertices that still have to choose at each
step are again counted by a recursion not depending on the configuration (the number of
boundary vertices of $B_m(u')$ matched inwards is $c_{m-1}$). So the restriction of $\mu$ to
every ball around every vertex is uniform on admissible configurations, a description that does
not mention the root. $\square$

**Proposition 2.3 (truncated cavity rule = conditional law under $\mu$).** Let $\sigma\sim\mu$,
independent of $t$; fix $t_u=1-s$. Let $\mathcal F_{2j}$ be the information: for every column
$c\ne u$ at distance $\le 2j$ from $u$, whether $c$ is revealed, and $\sigma(c)$ if it is. Then
$\mu(\sigma(u)=w\mid\mathcal F_{2j})$ equals $q_u(w)$ of the depth-$2j$ rule (1.2) with
$\rho=1$ at unrevealed columns at distance $2j$.

*Proof.* Root the tree at $u$. For a symbol $w$ with parent column, let $Y_w$ be the part of
$\mathcal F_{2j}$ inside the subtree of $w$, and $\ell_w=\Pr[Y_w\mid w\text{ matched to parent}]/
\Pr[Y_w\mid w\text{ chooser}]$; for a column $c\neq u$ define $m_c$ in the same way, $Y_c$
including the status of $c$ itself. By construction of $\mu$ and independence of the reveal
coins, the subtrees of the children of a vertex are conditionally independent given the state of
that vertex. If $w$ is matched to its parent, all its children $c_1,\dots,c_{d-1}$ are choosers;
if $w$ is a chooser, a uniform child is matched to it and the others are choosers. Hence

$$\ell_w=\frac{\prod_i\Pr[Y_{c_i}\mid\text{chooser}]}{\frac1{d-1}\sum_i\Pr[Y_{c_i}\mid\text{matched up}]\prod_{i'\ne i}\Pr[Y_{c_{i'}}\mid\text{chooser}]}
=\frac{d-1}{\sum_i m_{c_i}},$$

and in the same way $m_c=(d-1)/\sum_i\ell_{w_i}$ for an unrevealed column $c$ at distance $<2j$.
(Conventions $1/0=\infty,1/\infty=0$; at most one child can have ratio $\infty$, and then the
value is $0$.) A revealed column has $m_c=\infty$ if $\sigma(c)$ is its parent and $m_c=0$
otherwise. An unrevealed column at distance $2j$ has $m_c=1$ (its only observation, "not
revealed", has probability $s$ in both cases). At the root, the prior is uniform, so
$\mu(\sigma(u)=w_i\mid\mathcal F_{2j})\propto\ell_{w_i}$. Finally compare with (1.2): revealed
columns with $m=0$ and symbols with $\ell=0$ (partner revealed) are exactly the vertices missing
from $H$, a revealed column with $m=\infty$ is the revealed partner of its parent symbol, which is
then also missing from $H$; the factors $d-1$ cancel in the normalisation because (1.2) is
homogeneous. $\square$

**Example ($j=1$).** $\ell_w=0$ if $\pi(w)\ne u$ is revealed, otherwise
$\ell_w=(d-1)/M'_w$ with $M'_w=|N(w)\cap U\setminus\{u\}|$. So the depth-2 rule is
$q(w)\propto1/M'_w=1/(M_w-1)$ on available symbols, and a symbol with $M'_w=0$ is taken with
probability $1$ (it is forced: its partner is unrevealed and adjacent, so it is $u$). The rule
$1/M_w$ of the paper is this rule without the forcing and with $M_w$ in place of $M_w-1$.

---

## 3. The cycle-free cost (proved)

For a local rule $q$ and a perfect matching $\sigma$ of $T_d$ let
$\tau_d(q)=\mathbb E_t[-\ln q_u(\sigma(u))]$ (with $t_u$ uniform as well). By Lemma 2.1 and
equivariance this does not depend on $(\sigma,u)$. Write $\tau_d^{(2j)}$ for the depth-$2j$
cavity rule.

**Proposition 3.1.** (a) $\tau_d^{(2j)}=\int_0^1H_\mu\big(\sigma(u)\mid\mathcal F_{2j}\big)\,ds$,
the conditional entropy under $\sigma\sim\mu$, $t_u=1-s$.
(b) $\tau_d^{(2j)}$ is non-increasing in $j$ and
$\tau_d^{(2j)}\downarrow\Phi_d:=\int_0^1H_\mu(\sigma(u)\mid\mathcal F_\infty)\,ds$.
(c) If $G$ has girth $\ge 2\varrho+4$ and $q$ is a local rule of radius $\varrho$, then for every
perfect matching $\sigma$ of $G$ the right side of (1.1) equals $n\,\tau_d(q)$.

*Proof.* (a) $\tau_d(q)$ is the same for all $\sigma$, so it equals its average over
$\sigma\sim\mu$; the observation $\mathcal F_{2j}$ is a finite object and every value of it
compatible with $\sigma$ has positive $\mu$-probability, so $q_u(\sigma(u))>0$; by Proposition 2.3
the average of $-\ln q_u(\sigma(u))$ is the conditional entropy. (b) $\mathcal F_{2j}$ increases
with $j$; conditional entropy of a variable with $d$ values decreases under more conditioning
and converges along an increasing sequence of $\sigma$-fields (martingale convergence, bounded
convergence), then integrate in $s$. (c) The ball $B_{\varrho+1}(u)$ in $G$ is a tree, and with
$\sigma$ it is isomorphic to the corresponding ball of $(T_d,\sigma)$ by Lemma 2.1; the law of
the marks under $t$ is the same. $\square$

**Theorem 3.2 (no local rule beats the Bethe value).** For every $d\ge2$ and every local rule
$q$, $\tau_d(q)\ge B_d$. In particular $\tau_d^{(2j)}\ge\Phi_d\ge B_d$ and

$$d\big(\tau_d(q)-\ln d+1\big)\ \ge\ d\big(B_d-\ln d+1\big)=\tfrac12+O(1/d).$$

*Proof.* There are $d$-regular graphs of arbitrarily large girth (P. Erdős, H. Sachs, *Reguläre
Graphen gegebener Taillenweite mit minimaler Knotenzahl*, Wiss. Z. Univ. Halle 12 (1963),
251–257); the bipartite double cover is $d$-regular, bipartite, and its girth is not smaller. Take
such $G$ with girth $\ge2\varrho+4$ and $n$ vertices on each side, and $\sigma$ a uniform
perfect matching. By (1.1) and Proposition 3.1(c), $\ln\operatorname{per}(G)=H(\sigma)\le
n\tau_d(q)$. By Schrijver's theorem (A. Schrijver, *Counting 1-factors in regular bipartite
graphs*, J. Combin. Theory Ser. B 72 (1998), 122–135: a $d$-regular bipartite graph with $2n$
vertices has at least $((d-1)^{d-1}/d^{d-2})^n$ perfect matchings), $\ln\operatorname{per}(G)\ge
nB_d$. $\square$

So the constant $\frac12$ of the lower bound is exactly the barrier for the tree part of any
entropy argument with a local guessing rule; the question is only whether the cavity rule
attains it.

---

## 4. A rigorous by-product: $C_4$-free graphs (proved)

**Proposition 4.1.** Let $G$ be a $d$-regular bipartite graph, $d\ge2$, without $4$-cycles, with
$n$ vertices on each side. Then
$$\ln\operatorname{per}(G)\ \le\ n\,\tau'_d,\qquad
\tau'_d=\int_0^1\mathbb E\ln\big(1+e(s)\,B\,B'\big)\,ds,\quad e(s)=\frac{1-(1-s)^{d-1}}{(d-1)s},$$
with $B,B'$ independent $\mathrm{Bin}(d-1,s)$. (More generally $H(\sigma\mid P)\le n\tau_d'$ in the
setting of Proposition 5 of the paper when $G$ is $C_4$-free.)

*Proof.* Use the depth-2 rule in (1.1). Fix $(G,\sigma)$, $u$, $t_u=1-s$; $w_0=\sigma(u)$,
$W=N(u)\setminus w_0$, $\xi_x=\mathbf 1[x\in U]$. Let $M'_0=\sum_{x\in N(w_0)\setminus u}\xi_x$,
$N'=\sum_{w\in W}\xi_{\pi(w)}$ and, for $w\in W$, $M'_w=\xi_{\pi(w)}+\sum_{x\in
N(w)\setminus\{u,\pi(w)\}}\xi_x$. If $M'_0=0$ the rule outputs $w_0$ with probability 1 (a symbol
with $M'=0$ is forced, hence equals $\sigma(u)$): cost $0$. Otherwise all available symbols have
$M'\ge1$ and the cost is $\ln M'_0+\ln\big(\frac1{M'_0}+\sum_{w\in W}\xi_{\pi(w)}/M'_w\big)$.
Since $G$ has no $4$-cycle, the sets $N(w_0)\setminus u$, $\pi(W)$ and $N(w)\setminus\{u,\pi(w)\}$
($w\in W$) are pairwise disjoint (a common element of two neighbourhoods, or $\pi(w')\sim w$,
would close a $4$-cycle through $u$). So, given $M'_0$ and $(\xi_{\pi(w)})_{w\in W}$, the
variables $M'_w$ of the available $w\in W$ are independent and distributed as
$1+\mathrm{Bin}(d-2,s)$, with $\mathbb E[1/M'_w]=e(s)$. By Jensen's inequality for $\ln$,
the conditional expected cost is at most $\ln M'_0+\ln(1/M'_0+N'e)=\ln(1+eM'_0N')$, which is also
correct ($=0$) when $M'_0=0$. $M'_0,N'$ are independent $\mathrm{Bin}(d-1,s)$. $\square$

Checks: $\tau'_3=0.4834$; Heawood graph ($d=3,n=7$, $24$ perfect matchings): $\ln24/7=0.4540$;
exact depth-2 tree cost $0.4774$; Bethe $0.2877$; Brégman $\ln 6/3=0.597$. Numerically
$d(\tau'_d-\ln d+1)=1.38,\,1.47,\,1.53,\,1.57,\,1.59$ for $d=10,20,40,80,160$ (quadrature).
This is not usable for Latin squares as it stands: their leftover graphs are full of $4$-cycles.

---

## 5. What exactly is proved about the constant

Let $c_k(d)=d(\tau_d^{(k)}-\ln d+1)$. Proved: $c_{2j}(d)$ is non-increasing in $j$;
$c_{2j}(d)\ge d(B_d-\ln d+1)=\frac12+O(1/d)$ for all $j$; hence
$\liminf_d c_{2j}(d)\ge\frac12$ for every $j$ and for every other local rule. Not proved: that
$\lim_j c_{2j}(d)$ equals $d(B_d-\ln d+1)$; existence of $\lim_d c_{2j}(d)$.

---

## 6. Numerical findings (not proofs)

Population dynamics for the recursion of Proposition 2.3 with the two types "matched to
parent"/"chooser" (populations $2\cdot10^4$–$10^5$, midpoint rule in $s$; statistical error about
$\pm0.01$ in $c_k$, for $d=3$ about $\pm0.002$), cross-checked for $d=3$, $k\le20$ by direct
Monte Carlo on sampled trees.

| $d$ | $c_2$ | $c_4$ | $c_6$ | $c_8$ | $c_{12}$ | Bethe $d(B_d-\ln d+1)$ |
|---|---|---|---|---|---|---|
| 3 | 1.137 | 0.846 | 0.734 | 0.673 | 0.623 | 0.567 |
| 10 | 1.28 | 0.78 | 0.64 | 0.59 | 0.54 | 0.518 |
| 20 | 1.34 | 0.76 | 0.64 | 0.57 | 0.54 | 0.509 |
| 40 | 1.38 | 0.82 | 0.63 | 0.56 | – | 0.504 |

$d=3$, deeper: $c_{20}=0.587$, $c_{40}=0.571$, $c_{80}=0.568$, $c_{160}=0.566$ against $0.567$.
The conditional entropy $h(s)$ vanishes for $s<1/(2d-3)$ (the residual component of $u$ is a
finite tree, which has a unique perfect matching) and rises continuously after the threshold.

Reading: (i) the corrected depth-2 rule $1/(M_w-1)$ has constant about $1.3$–$1.4$ (the paper's
$1/M_w$ rule: about $1.7$ in the same model); (ii) depth 4 about $0.8$, depth 6 about $0.63$,
depth 8 about $0.56$–$0.59$; (iii) the full recursion is consistent with the Bethe value, i.e.
with constant $\frac12$ as $d\to\infty$; (iv) convergence in $k$ is slow (for $d=3$ the excess
roughly quarters when $k$ doubles), so a fixed depth never gives exactly $\frac12$.

---

## 7. Open: $\Phi_d=B_d$ (heuristic discussion, not proved)

**Conjecture.** $\Phi_d=B_d$ for all $d\ge2$. (True for $d=2$: both sides are $0$.)

Why it is not automatic: on a tree, sequential entropy and the Bethe formula can differ (for
the measure "all spins equal" the Bethe formula is negative and the sequential entropy is $0$).
Heuristic defect formula: let $G(s)$ be the Bethe expression (vertex-star entropies minus edge
entropies, per column) for the posterior of $\mu$ given $\mathcal F_\infty$; $G(1)=B_d$,
$G(0)=0$. Summing the change of the local terms over a ball $B_m(c)$ when one more column $c$ is
revealed gives exactly $-h(s)$ plus $\frac12\sum_{e\,:\,\mathrm{dist}(e,c)=m}I(x_e;\sigma(c)\mid
\mathcal F_\infty)$, so formally
$$\Phi_d-B_d=\tfrac12\int_0^1\lim_{m\to\infty}\sum_{\mathrm{dist}(e,c)=m}I\big(x_e;\sigma(c)\mid\mathcal F_\infty\big)\,ds .$$
The conjecture is thus a Kesten–Stigum type statement: the total influence of one column on the
edges at distance $m$ in the residual tree tends to $0$. Without observations it holds (the edge
chain has second eigenvalue $-1/(d-1)$, and $(d-1)^m(d-1)^{-2m}\to0$); with observations the
residual tree has vertices of residual degree $2$ that transmit information perfectly, and a
proof needs a contraction estimate in a random environment. An alternative route would be local
convergence of uniform perfect matchings of the residual graph of large-girth graphs to the
$\mu$-posterior; I know no published theorem giving this (Abért–Csikvári–Frenkel–Kun,
*Matchings in Benjamini–Schramm convergent graph sequences*, Trans. AMS 368 (2016), prove
convergence of $\ln\operatorname{per}/n$ for regular bipartite graphs of growing girth, which is
the case $s=1$ only).

---

## 8. Obstacles to a rigorous $\frac32$ for Latin squares

1. **Depth.** $\frac12$ needs $k\to\infty$ (Section 6), and the limit itself is unproved
   (Section 7). A fixed depth gives a constant strictly above $\frac12$, and its rigorous
   evaluation needs an enclosure of a distributional fixed-point computation; only depth 2 has a
   closed form (Proposition 4.1, with a Jensen loss: about $1.6$ instead of about $1.4$).

2. **Cycles are first order, not an error term.** In the leftover graph $G_i$ with $d=\Theta(n)$,
   the expected number of $2\ell$-cycles through $u$ surviving in the residual graph at
   $\lambda=ds$ is of order $\lambda^{2\ell-1}d/n$ (heuristic count), so the depth-$k$
   neighbourhood of $u$ in $H$ fails to be a tree with probability $\Theta_\lambda(d/n)$. After
   integrating $ds=d\lambda/d$ and summing over $n$ columns this is $\Theta(1)\cdot\int
   f(\lambda)\,d\lambda$ per row, and the paper shows that for $4$-cycles the integral is of order
   $\ln d$: the same order as the term $\frac12\ln d$ one is trying to pin down. So the cost of
   the cavity rule on $G_i$ must be computed to first order in the density of **all** short
   cycles (lengths $4,6,\dots,2k$, each with $0,1,2,\dots$ edges of $\sigma$), with the exact
   constant, not bounded.
   - What exchangeability gives: as in Lemma `lem:exch` of the paper, an upper bound of the
     random-graph order for the expected number of copies of any fixed configuration in $G_i$.
     This suffices for the paper's rule because there the cycle correction is an explicit
     non-negative multiple of the counts $Q,Q^0$ (covariance lemma). For the depth-$k$ rule the
     correction is not a polynomial in the indicators, it is not sign-definite, and a covariance
     lemma for functions of the whole random subtree is missing. One would need (a) a
     perturbation lemma "cost on a unicyclic neighbourhood $-$ cost on the tree $\le$ explicit
     weight", for each cycle type, and (b) a bound for neighbourhoods with two or more cycles,
     whose expected number is $O((d/n)^2)$ per column and should be negligible given (a).
   - What Kwan–Sah–Sawhney (arXiv:2106.11932) gives, as used in the paper (Theorem `thm:KSS`
     there): the number of intercalates is $O(n^2)$ outside an event of very small probability.
     It controls one cycle type (two $\sigma$-edges, length 4). Analogous large-deviation
     statements for longer cycle types with several edges in one row would be needed only if the
     corresponding weights are not integrable; I did not determine this.

3. **$\ln d$ versus $\frac12\ln d$.** For $K_{n,n}$: $\operatorname{per}=n!$, Bethe value
   $n^n(1-\frac1n)^{n(n-1)}$, ratio $\sqrt{2\pi n/e}\,(1+o(1))$ (exact computation). So the
   $\frac12\ln d$ per row is the logarithm of permanent/Bethe permanent and is produced by cycles
   of all lengths (heuristically a $2\ell$-cycle class contributes about $\frac1{2\ell}$, summed
   up to $\ell\approx d$), not by $4$-cycles. Consequences: (i) a tree-calibrated rule applied
   to $G_i$ is miscalibrated by exactly this amount, and bounding the miscalibration by second
   moments doubles it, as in the paper; (ii) a rule of bounded depth sees only cycles of bounded
   length and cannot recover $\frac12\ln d$ with the right constant; one needs either depth
   growing with $d$ together with cycle statistics of $G_i$ up to that length, or a direct
   inequality $\operatorname{per}(G)\le\operatorname{per}_{\rm Bethe}(G)\cdot\sqrt{C d}\cdot
   e^{o(n/d)}$ for the graphs $G_i$. The general inequality
   $\operatorname{per}\le\sqrt2^{\,n}\operatorname{per}_{\rm Bethe}$ (Anari–Rezaei,
   arXiv:1811.02933) is far too weak, and unions of $K_{d,d}$ show that some cycle hypothesis is
   necessary.

4. **Summary of the coefficient budget.** $\frac32=\frac12$ (Stirling, from $\sum n\ln d$)
   $+\frac12$ (tree constant) $+\frac12$ (cycle term). With the full cavity rule and items 1–2
   solved but item 3 treated as in the paper (cycle term $\ln d$) one would get $2$; with the
   depth-2 rule and a paper-style analysis roughly $\frac12+1.6+(\ge1)$, which is not clearly
   below $3.53$ once the extra overlap terms of the new predictor are counted. None of this is
   proved.

## 9. Adversarial checks done

- Proposition 2.3 for $j=1$ reduces to $1/(M_w-1)$ with forcing (derived independently).
- Theorem 3.2 against numerics: all computed $\tau_d^{(k)}$ lie above $B_d$; $d=2$: both $0$.
- Proposition 4.1: $7\tau_3'=3.384\ge\ln24=3.178$ (Heawood); $\tau'_d\ge\tau^{(2)}_d$ in all
  computed cases, as the Jensen step requires.
- Not checked: any statement about $L_n$ itself (nothing new is claimed about $L_n$).
