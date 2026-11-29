# Lower bounds for the number $H(K_n)$ of Hamiltonian decompositions of $K_n$

> **Update.** The sharp bound listed below as not proved, and Statement (ML), are now proved in
> [`sharp_lower_bound.md`](sharp_lower_bound.md) (second proof: [`sharp_lower_bound_alt.md`](sharp_lower_bound_alt.md)).
> This file is kept for Theorem A (explicit for all $n \ge e^{11}$), Theorem B and the black boxes B1–B4.

Throughout, $n=2m+1$ is odd, $K_n$ is the labelled complete graph, and $H(K_n)$ is the number of
**unordered** partitions of $E(K_n)$ into $m$ Hamiltonian cycles. An *ordered* decomposition is an
$m$-tuple $(C_1,\dots,C_m)$; there are exactly $m!\,H(K_n)$ of them. $\ln$ is the natural logarithm.

## 0. Status at a glance

| Statement | Status |
|---|---|
| **Theorem A** (§2): $m!\,H(K_n)\ge L(k)^{\binom q2}$ for $n=(q+1)k+1+2a$ | **proved here** (uses black boxes B1–B3) |
| **Corollary A** (§3): $H(K_n)\ge\big(\tfrac{n}{e^{4.5}\ln n}\big)^{n^2/2}$ for every odd $n\ge e^{11}$ | **proved here** |
| **Theorem B** (§4): $H(K_n)\ge \Psi_L(n)\big/\big(m!\,m^{tn}\binom nt\big)$, reduction to 2-factorizations with long cycles | **proved here** (uses B1) |
| **Corollary B** (§4): sharp bound $\iff$ Statement (ML) on long-cycle 2-factorizations | **proved here** (equivalence only) |
| **Proposition C** (§5): cycle-weighted count of 2-factorizations is $\ge((1-o(1))n/e^2)^{n^2/2}$ | **proved here** (uses B2, B4) |
| $H(K_n)\ge((1-o(1))\,n/e^2)^{n^2/2}$ (target (1)) | **NOT proved.** Open in the literature as far as I could find. |
| Statement (ML) (§4) | **NOT proved** — the single missing ingredient |

So the outcome is goal (2) (an explicit, fully proved bound; the gap to the Brégman upper bound
$((1+o(1))n/e^2)^{n^2/2}$ is a factor $(C\ln n)^{n^2/2}$ instead of the unspecified $n^{o(n^2)}$ of
Glebov–Luria–Sudakov), plus goal (3) (a reduction of the sharp bound to one precisely stated lemma).

## 1. Black boxes (quoted with hypotheses)

**B1 (Hilton 1984).** A. J. W. Hilton, *Hamiltonian decompositions of complete graphs*, J. Combin.
Theory Ser. B 36 (1984) 125–134. I quote the statement as given (with a short proof by amalgamation and
detachment) in Bahmanian–Rodger, *What are graph amalgamations?*, arXiv:1710.03844, Theorem 2.2,
restricted to the odd case:

> A $k$-edge-coloured $K_r$ can be embedded into a Hamiltonian decomposition of $K_{r+s}$ if and only
> if $r+s-1$ is even, $k=(r+s-1)/2$, and each colour class of $K_r$ is a collection of at most $s$
> disjoint paths, where isolated vertices in each colour class are counted as paths of length $0$.

Here a $k$-edge-colouring assigns to **every** edge of $K_r$ one of $k$ colours (no properness
assumed), a colour class is the spanning subgraph of $K_r$ formed by the edges of that colour, and
"embedded" means: there is a Hamiltonian decomposition $(C_1,\dots,C_k)$ of $K_{r+s}\supseteq K_r$ such
that every edge of colour $j$ lies in $C_j$. (Bahmanian–Rodger remark that the result "is essentially
proved in [Hilton], but stated in less general terms"; I did not have access to the 1984 paper itself,
so B1 rests on the Bahmanian–Rodger statement and proof.)

In the terminology used below: a *linear forest* on a vertex set $R$ is a spanning subgraph all of
whose components are paths (including single vertices); it has $|R|-(\text{number of edges})$ components.
B1 says: *a partition of $E(K_R)$, $|R|=r=n-s$, into $m=(n-1)/2$ labelled linear forests each having
at most $s$ components extends to an ordered Hamiltonian decomposition $(C_1,\dots,C_m)$ of $K_n$ with
$C_j\cap E(K_R)$ equal to the $j$-th forest* (equality because the forests partition $E(K_R)$).

**B2 (Egorychev; Falikman 1981 — van der Waerden's conjecture).** If $A$ is a $k\times k$ doubly
stochastic matrix (non-negative entries, all row and column sums $1$), then
$\operatorname{per}A\ge k!/k^k$.

**B3 (Walecki, see Lucas 1892).** For every odd $N\ge3$, $K_N$ has a Hamiltonian decomposition.
Consequently, for every even $q\ge2$, $K_q$ has a decomposition into $q/2$ Hamiltonian paths
(delete a vertex from a Hamiltonian decomposition of $K_{q+1}$).

**B4 (McKay 1990).** B. D. McKay, *The asymptotic numbers of regular tournaments, Eulerian digraphs
and Eulerian oriented graphs*, Combinatorica 10 (1990) 367–377: the number $RT(n)$ of labelled regular
tournaments on $n$ vertices ($n$ odd) satisfies, for every $\epsilon>0$,
$$RT(n)=\Big(\frac{2^{n+1}}{\pi n}\Big)^{(n-1)/2} n^{1/2}e^{-1/2}\big(1+O(n^{-1/2+\epsilon})\big).$$
(Used only in Proposition C.)

## 2. Theorem A: an exact inequality from Latin squares

Let $L(k)$ be the number of ordered $k$-tuples $(M_1,\dots,M_k)$ of perfect matchings partitioning
$E(K_{k,k})$ (equivalently, the number of Latin squares of order $k$).

**Lemma 1.** $L(k)\ge (k!)^{2k}/k^{k^2}\ge (k/e^2)^{k^2}$.

*Proof.* Choose $M_1,\dots,M_k$ one at a time. After $i$ matchings are removed, the remaining graph is
$(k-i)$-regular bipartite with biadjacency matrix $B_i$, and $B_i/(k-i)$ is doubly stochastic. The
number of choices for $M_{i+1}$ is $\operatorname{per}B_i=(k-i)^k\operatorname{per}(B_i/(k-i))\ge
(k-i)^k\,k!/k^k$ by B2. Multiplying over $i=0,\dots,k-1$ gives
$L(k)\ge (k!)^k\,(k!/k^k)^k$. Finally $k!\ge (k/e)^k$ (because $e^k=\sum_j k^j/j!\ge k^k/k!$), so
$(k!)^{2k}/k^{k^2}\ge (k/e)^{2k^2}k^{-k^2}=(k/e^2)^{k^2}$. $\qquad\blacksquare$

**Lemma 2.** Let $k\ge2$ be even and $a\ge0$. Then $E(K_k)$ can be partitioned into $k/2+a$ linear
forests, each with at most $2a+1$ components.

*Proof.* Let $N=k+2a+1$ (odd, $\ge3$). By B3, $K_N$ has a Hamiltonian decomposition
$D_1,\dots,D_{(N-1)/2}$, and $(N-1)/2=k/2+a$. Fix $k$ of the $N$ vertices and restrict each $D_b$ to
them. Deleting $p=2a+1\ge1$ vertices from a cycle leaves a disjoint union of at most $p$ paths
(the arcs between consecutive deleted vertices, some possibly empty). The restrictions partition the
edges among the $k$ kept vertices. $\qquad\blacksquare$

**Theorem A.** Let $n=2m+1$ be odd, and let $q\ge2$, $k\ge2$ be even integers and $a$ an integer with
$$n=(q+1)k+1+2a,\qquad 0\le a,\qquad q(2a+1)\le k+1+2a .$$
Then
$$m!\;H(K_n)\ \ge\ L(k)^{\binom q2}\ \ge\ \Big(\frac{(k!)^{2k}}{k^{k^2}}\Big)^{\binom q2}\ \ge\ \Big(\frac{k}{e^2}\Big)^{k^2\binom q2}.$$

*Proof.* Put $r=qk$ and $s=n-r=k+1+2a$; then $m=(n-1)/2=\tfrac{qk}{2}+\tfrac k2+a$. Let
$R\subset V(K_n)$, $|R|=r$, be partitioned into *layers* $V_1,\dots,V_q$ of size $k$.
By B3 fix Hamiltonian paths $P_1,\dots,P_{q/2}$ partitioning $E(K_q)$, where $K_q$ has vertex set
$[q]$ (the layer indices). Fix, by Lemma 2, a partition of $E(K_k)$ into linear forests
$I_1,\dots,I_{k/2+a}$ with at most $2a+1$ components each, and fix bijections $[k]\to V_i$.

*Data.* For every pair $e=\{i,i'\}\subset[q]$ choose an ordered decomposition
$(M^e_1,\dots,M^e_k)$ of the complete bipartite graph between $V_i$ and $V_{i'}$ into perfect
matchings. There are $L(k)^{\binom q2}$ choices of the data.

*Colour classes.* From the data define $m$ labelled spanning subgraphs of $K_R$:

* *outer classes* $O_{c,j}$, $c\in[q/2]$, $j\in[k]$: $O_{c,j}=\bigcup_{e\in E(P_c)}M^e_j$;
* *inner classes* $J_b$, $b\in[k/2+a]$: $J_b$ is the union over $i\in[q]$ of the copy of $I_b$ on $V_i$.

The number of classes is $\tfrac q2 k+\tfrac k2+a=m$.

*They partition $E(K_R)$.* An edge inside a layer $V_i$ lies in exactly one $J_b$. An edge between
$V_i$ and $V_{i'}$, $e=\{i,i'\}$, lies in exactly one $M^e_j$, and $e$ lies in exactly one path
$P_c$; so the edge lies in exactly one class, namely $O_{c,j}$.

*Each class is a linear forest with at most $s$ components.*
For $O_{c,j}$: let $P_c$ visit the layers in the order $i_1,i_2,\dots,i_q$. For $1\le\tau<q$ the
matching $M^{\{i_\tau,i_{\tau+1}\}}_j$ is a bijection $\varphi_\tau:V_{i_\tau}\to V_{i_{\tau+1}}$. For
$x\in V_{i_1}$ let $\pi_x$ be the path $x,\ \varphi_1(x),\ \varphi_2\varphi_1(x),\dots$ with $q$
vertices. Since the $\varphi_\tau$ are bijections, the $k$ paths $\pi_x$ are pairwise vertex-disjoint
and cover $R$, and every edge of $O_{c,j}$ lies on one of them. Hence $O_{c,j}$ is a linear forest with
exactly $k\le s$ components. For $J_b$: it is a vertex-disjoint union of $q$ linear forests with at most
$2a+1$ components each, so it is a linear forest with at most $q(2a+1)\le k+1+2a=s$ components, by
hypothesis.

*Extension and injectivity.* By B1 (with $r+s=n$ and $k_{\rm B1}=m$), each such labelled partition
extends to an ordered Hamiltonian decomposition $(C_1,\dots,C_m)$ of $K_n$ (labels identified with
$[m]$ by a fixed bijection) whose restriction to $E(K_R)$ is the given labelled partition. Choose one
extension for each choice of data. Different data give different labelled partitions (the class
$O_{c,j}$ restricted to the edges between $V_i$ and $V_{i'}$, $\{i,i'\}\in E(P_c)$, is $M^{\{i,i'\}}_j$),
hence different ordered Hamiltonian decompositions, because the ordered decomposition determines its
restriction to $E(K_R)$. Therefore $m!\,H(K_n)\ge L(k)^{\binom q2}$; the remaining inequalities are
Lemma 1. $\qquad\blacksquare$

*Remarks.* (i) The parameters exist for every odd $n$ and every even $q$: take
$k=2\lfloor (n-1)/(2(q+1))\rfloor$ and $2a=n-1-(q+1)k\in[0,2q]$; the last hypothesis then holds as
soon as $k\ge 2q^2+q$. (ii) Sanity check: $q=k=2$, $a=0$, $n=7$, $r=4$, $s=3$, $m=3$: two outer classes
(perfect matchings between the two layers, 2 components) and one inner class (the edges inside the
layers, 2 components).

## 3. Corollary A: an explicit bound

**Corollary A.** For every odd $n\ge e^{11}$ (in particular every odd $n\ge 59875$),
$$\ln H(K_n)\ \ge\ \frac{n^2}{2}\big(\ln n-\ln\ln n-4.5\big),\qquad\text{i.e.}\qquad
H(K_n)\ \ge\ \Big(\frac{n}{e^{4.5}\,\ln n}\Big)^{n^2/2}.$$
In the Glebov–Luria–Sudakov form $H(K_n)\ge n^{(1-\eta_n)n^2/2}$ this gives the explicit
$\eta_n=(\ln\ln n+4.5)/\ln n$.

*Proof.* Write $x=\ln n\ge 11$. Put $q=2\lceil x\rceil$, so $2x\le q\le 2x+2$, and
$k=2\lfloor (n-1)/(2(q+1))\rfloor$, $2a=n-1-(q+1)k$, so $0\le a\le q$ and

$$n-1-2q\ \le\ (q+1)k\ \le\ n-1. \tag{1}$$

*Hypotheses of Theorem A.* Since $a\le q$, it suffices that $k\ge 2q^2+q$, and by (1) it suffices that
$n-1-2q\ge (q+1)(2q^2+q)$, which follows from $e^x\ge (2x+3)\big(2(2x+2)^2+2x+2\big)+4x+5=:g(x)$.
At $x=11$: $g(11)=25\cdot1176+49=29449<59874<e^{11}$; and for $x\ge11$,
$g'(x)=2(8x^2+18x+10)+(2x+3)(16x+18)+4\le 48x^2+120x+78\le e^{x}$ (at $x=11$ the middle expression is
$7206$, and its derivative $96x+120\le e^x$ for $x\ge 11$ likewise). So $e^x\ge g(x)$ for all $x\ge11$.

*Estimate.* By Theorem A, $\ln H(K_n)\ge \binom q2k^2(\ln k-2)-\ln m!$. Using (1),
$$\binom q2k^2=\frac{q(q-1)}{2(q+1)^2}\big((q+1)k\big)^2\ \ge\ \frac12\Big(1-\frac{3}{q+1}\Big)(n-1-2q)^2
\ \ge\ \frac{n^2}{2}\Big(1-\frac3{q+1}\Big)\Big(1-\frac{4q+2}{n}\Big),$$
because $\frac{q(q-1)}{(q+1)^2}=1-\frac{3q+1}{(q+1)^2}\ge1-\frac3{q+1}$ and $(1-y)^2\ge1-2y$. Also
$$\ln k\ \ge\ \ln\frac{n-1-2q}{q+1}=\ln n-\ln(q+1)-\delta,\qquad
\delta:=-\ln\Big(1-\frac{2q+1}{n}\Big)\le\frac{2(2q+1)}{n},$$
using $-\ln(1-y)\le 2y$ for $0\le y\le\frac12$. Put $u=\frac3{q+1}+\frac{4q+2}{n}$ and
$Y=\ln n-\ln(q+1)-2-\delta$; then $0<Y\le\ln n$, $0\le u<1$, so $(1-u)Y\ge Y-u\ln n$ and
$$\frac{\ln H(K_n)}{n^2/2}\ \ge\ \ln n-\ln(q+1)-2-\delta-\frac{3\ln n}{q+1}-\frac{(4q+2)\ln n}{n}-\frac{2\ln m!}{n^2}.$$
Now bound each loss for $x=\ln n\ge11$:

* $\dfrac{3\ln n}{q+1}<\dfrac{3x}{2x}=1.5$;
* $\ln(q+1)\le\ln(2x+3)=\ln x+\ln(2+3/x)\le\ln\ln n+\ln 2.28\le \ln\ln n+0.83$;
* $\dfrac{(4q+2)\ln n}{n}\le\dfrac{(8x+10)x}{e^x}\le\dfrac{98\cdot 11}{59874}<0.02$ (the function $(8x+10)x e^{-x}$ is decreasing for $x\ge 3$);
* $\delta\le\dfrac{2(4x+5)}{e^x}<0.01$;
* $\dfrac{2\ln m!}{n^2}\le\dfrac{2m\ln m}{n^2}\le\dfrac{\ln n}{n}<0.01$.

The total loss beyond $\ln\ln n$ is less than $2+1.5+0.83+0.02+0.01+0.01=4.37<4.5$. $\qquad\blacksquare$

*Remarks.* (a) Taking $q\approx3\ln n$ instead improves the constant to $3+\ln3+o(1)\approx4.1$.
(b) A numerical evaluation of the exact bound of Theorem A with the above parameter choice (all odd
$n\in[59875,2\cdot10^5]$ and $2\cdot10^4$ random odd $n\le 2\cdot10^9$) gives
$\ln H(K_n)\ge\frac{n^2}2(\ln n-\ln\ln n-3.77)$ on that sample; this is a sanity check, not part of the proof.
(c) *Why this method stops at $\ln\ln n$.* The construction makes every colour class a union of
"monotone" paths with respect to an order of the layers, which makes acyclicity automatic and reduces
the count to permanents. In any such scheme the bipartite graph in which one chooses a perfect matching
has degree at most $s=n-r$ (the last vertex that still needs a successor has at most $s$ later
vertices), while B1 pays $\approx sn\ln n$ for the uncounted edges, forcing $s=O(n/\ln n)$ and hence a
loss of $\ln(n/s)\ge\ln\ln n-O(1)$ per edge. This remark is a heuristic explanation, not a theorem.

## 4. Theorem B: reduction of the sharp bound to 2-factorizations with long cycles

A *2-factor* of $K_n$ is a spanning 2-regular subgraph. An *ordered 2-factorization* is an $m$-tuple
$(F_1,\dots,F_m)$ of 2-factors partitioning $E(K_n)$. For $L\ge3$ let $\Psi_L(n)$ be the number of
ordered 2-factorizations of $K_n$ in which **every cycle of every $F_j$ has length at least $L$**. For
$T\subseteq V(K_n)$ let $\Phi_T(n)$ be the number of ordered 2-factorizations in which every cycle of
every $F_j$ contains a vertex of $T$; by symmetry it depends only on $t=|T|$, write $\Phi_t(n)$.
Note $\Psi_n(n)=m!\,H(K_n)$.

**Theorem B.** Let $n=2m+1\ge 5$ be odd.

1. For every $1\le t\le n-1$: $\quad m!\,H(K_n)\ \ge\ \Phi_t(n)\,/\,m^{tn}$.
2. For every $3\le L\le n$ and every integer $t$ with $2n\ln n/L\le t\le n-1$:
$\quad\Phi_t(n)\ge\Psi_L(n)/\binom nt$, hence
$$H(K_n)\ \ge\ \frac{\Psi_L(n)}{m!\;m^{tn}\binom nt}.$$

*Proof.* (1) Fix $T$ with $|T|=t$, let $R=V\setminus T$, $r=n-t\ge1$. Let $(F_1,\dots,F_m)$ be counted
by $\Phi_T(n)$. A cycle of $F_j$ containing $p\ge1$ vertices of $T$ leaves, after deleting these
vertices, at most $p$ vertex-disjoint paths (possibly none). Hence $F_j[R]$ is a linear forest on $R$
with at most $|T|=t$ components (isolated vertices included, as they are among these paths), and
$(F_1[R],\dots,F_m[R])$ is a partition of $E(K_R)$ into $m$ labelled linear forests. By B1 (with
$s=t$) it extends to an ordered Hamiltonian decomposition of $K_n$ with the same restriction to
$E(K_R)$; choose one extension per restriction. The map (restriction) $\mapsto$ (ordered Hamiltonian
decomposition) is injective. The map $(F_j)\mapsto(F_j[R])$ has fibres of size at most $m^{tn}$:
the tuple $(F_j)$ is determined by its restriction together with the colours in $[m]$ of the edges
meeting $T$, and there are $t(n-t)+\binom t2\le tn$ such edges. Hence
$m!\,H(K_n)\ge\Phi_T(n)/m^{tn}$.

(2) Let $(F_j)$ be counted by $\Psi_L(n)$ and let $T$ be a uniformly random $t$-subset of $V$. A fixed
cycle with $\ell\ge L$ vertices is missed by $T$ with probability
$\binom{n-\ell}{t}/\binom nt\le(1-\ell/n)^t\le e^{-tL/n}\le n^{-2}$. The total number of cycles in
$F_1,\dots,F_m$ is at most $mn/L<n^2$. So the expected number of cycles missed by $T$ is less than $1$,
and some $t$-set $T$ meets every cycle. Thus
$\Psi_L(n)\le\sum_{|T|=t}\Phi_T(n)=\binom nt\Phi_t(n)$. Combine with (1). $\qquad\blacksquare$

**Statement (ML) ("missing lemma") — UNPROVED.** *There is a function $L=L(n)$ with
$L(n)/\ln^2n\to\infty$ such that*
$$\Psi_{L(n)}(n)\ \ge\ \Big((1-o(1))\frac{n}{e^2}\Big)^{n^2/2}\qquad(n\to\infty,\ n\text{ odd}).$$

**Corollary B.** (ML) holds if and only if
$H(K_n)\ge\big((1-o(1))\,n/e^2\big)^{n^2/2}$.

*Proof.* "If": take $L(n)=n$; $\Psi_n(n)=m!\,H(K_n)\ge H(K_n)$. "Only if": apply Theorem B(2) with
$t=\lceil 2n\ln n/L\rceil$ (which is $\le n-1$ for large $n$). Then
$\ln\big(m!\,m^{tn}\binom nt\big)\le n\ln n+tn\ln n+t\ln n\le n\ln n+(n+1)\ln n\,\big(2n\ln n/L+1\big)
=o(n^2)$ because $\ln^2n/L\to0$. A factor $e^{-o(n^2)}$ is absorbed in the $(1-o(1))$ inside the
base. $\qquad\blacksquare$

**What Corollary B achieves, and what it does not.** It does *not* prove the sharp bound. It shows that
the Hamiltonicity requirement can be weakened, at no cost at the $e^{o(n^2)}$ scale, from "every
2-factor is a single cycle of length $n$" to "every cycle has length $\gg\ln^2 n$"; equivalently
(part 1) to "some fixed set of $o(n/\ln n)$ vertices meets all cycles". In particular the final
*completion* step of Glebov–Luria–Sudakov (a Hamiltonian decomposition of the leftover via the
Kühn–Osthus robust-expander theorem, which forces the leftover to have linear degree $\varepsilon n$ and
costs a factor $n^{\Theta(\varepsilon n^2)}$) is no longer needed in that form: B1 performs the
completion on the $o(n^2/\ln n)$ edges at $T$.

**Heuristic evidence for (ML) (not a proof).** For a uniformly random permutation of $[n]$ the
probability that every cycle meets a fixed $t$-set is exactly $t/n$, and the probability of having no
cycle shorter than $L$ is of order $1/L$. If the 2-factors arising in a step-by-step permanent count
behaved like this, the restriction would cost only $(t/n)^{m}$ or $L^{-m}$, i.e. $e^{-O(n\ln n)}$.

### Proof sketch of (ML) and inventory of lemmas

A proof of (ML) along the lines of Glebov–Luria–Sudakov / Ferber–Jain–Sudakov would peel 2-factors with
long cycles from $K_n$ one at a time. Each lemma below is marked.

| # | Lemma needed | Status |
|---|---|---|
| S1 | Reduction of the sharp bound to (ML) | **Proved here** (Theorem B, Corollary B; uses Hilton B1) |
| S2 | A $d$-regular graph on $n$ vertices has at least $(d/e)^n$ "permutation factors" (B2), and at most $(d!)^{n/d}$ (Brégman) | **Literature** (Egorychev–Falikman; Brégman 1973) |
| S3 | For $d=\alpha n$, $\alpha>0$ **constant**: the number of $(\le2)$-factors with at most $\sqrt{n\ln n}$ cycles is $\big((1+o(1))d/e\big)^n$ | **Literature**: Ferber–Krivelevich–Sudakov, arXiv:1212.4667, Corollary 2.8 (quoted: "$G$ is a graph on $n$ vertices, $G$ is $\alpha n$-regular [$\alpha>0$ a constant]. Then the number of $(\le2)$-factors of $G$ with at most $s^*:=\sqrt{n\ln n}$ cycles is $(1+o(1))^n(\alpha n/e)^n$") |
| S4 | Turning a few-cycle $(\le2)$-factor into a Hamilton cycle (a fortiori into a 2-factor with long cycles) by changing $O(\sqrt{n\ln n}\,)$-ish many edges, using a pseudorandom reservoir, in the **dense** regime $d\ge\varepsilon n$ | **Literature**: Glebov–Luria–Sudakov, arXiv:1512.07655, Lemma 2.3 and its proof (constant $\varepsilon$; error terms not explicit) |
| S5 | Versions of S3–S4 with $\alpha=\alpha(n)\to0$, uniformly for all degrees $d\ge d_0(n)$ where $d_0=o(n/\ln n)$, with a per-step loss $e^{o(n)}$ uniformly, and keeping the leftover graph regular and pseudorandom throughout the peeling | **MISSING.** Not in the literature in this form; the FKS proof of S3 is written for constant $\alpha$, and S4 uses density. |
| S6 | Existence of a decomposition of the final sparse leftover (regular of degree $d_0=o(n/\ln n)$, pseudorandom) into 2-factors all of whose cycles have length $\ge L$ (or all meeting $T$) | **MISSING.** This is the "sparse analogue" obstacle; Glebov–Luria–Sudakov state in their concluding remarks that proving the sharp bound by their method needs a Hamiltonian decomposition result for a sparse analogue of robust expanders. Via Theorem B only the weaker long-cycle version is needed, but I have no proof of it. |
| S7 | Kühn–Osthus: for every $\alpha>0$ there is $\tau>0$ such that for every $\nu>0$ there is $n_0$ such that every $r$-regular robust $(\nu,\tau)$-expander on $n\ge n_0$ vertices with $r\ge\alpha n$ even has a Hamiltonian decomposition (as quoted in GLS, Theorem 1.4, from arXiv:1202.6219) | **Literature**, but requires $r\ge\alpha n$ with constant $\alpha$ and non-explicit $n_0$; it therefore cannot replace S6, and is the reason the $o(1)$ in the GLS bound is not explicit. |

Ferber–Jain–Sudakov (arXiv:1803.10360) obtain the sharp count for 1-factorizations because the analogue
of S5–S6 for perfect matchings is available (1-factorizations of sparse pseudorandom regular bipartite
graphs). I did not find, and could not prove, the corresponding statements for 2-factors with long
cycles. I also found no later paper proving $H(K_n)\ge((1-o(1))n/e^2)^{n^2/2}$.

## 5. Proposition C: the unrestricted (cycle-weighted) count is already sharp

For a 2-factor $F$ let $c(F)$ be its number of cycles.

**Proposition C.** For odd $n=2m+1$,
$$W(n):=\sum_{(F_1,\dots,F_m)}2^{\,c(F_1)+\dots+c(F_m)}\ \ge\ RT(n)\,(m!)^n\Big(\frac{n!}{n^n}\Big)^m
\ \ge\ \Big((1-o(1))\frac n{e^2}\Big)^{n^2/2},$$
the sum being over all ordered 2-factorizations of $K_n$. Consequently the number of ordered
2-factorizations of $K_n$ is at least $2^{-n^2/6}\,W(n)\ge\big((1-o(1))\,n/(2^{1/3}e^2)\big)^{n^2/2}$.

*Proof.* $W(n)$ counts pairs (ordered 2-factorization, orientation of each of its cycles as a directed
cycle). Such a pair is the same thing as an $m$-tuple $(\sigma_1,\dots,\sigma_m)$ of permutations of
$V$ whose arc sets $\{(v,\sigma_j(v))\}$ are pairwise disjoint and together contain exactly one of
$(u,v),(v,u)$ for all $u\ne v$ (no fixed points or 2-cycles can occur, so every cycle of $\sigma_j$ has
length $\ge3$ and its underlying graph is a 2-factor). The union of the arcs is then a tournament with
all out- and in-degrees $m$. So $W(n)=\sum_{\mathcal T}\operatorname{dec}(\mathcal T)$ over regular
tournaments $\mathcal T$, where $\operatorname{dec}(\mathcal T)$ is the number of ordered
decompositions of the arc set of $\mathcal T$ into $m$ permutations. Removing $i$ permutations from
$\mathcal T$ leaves a digraph whose adjacency matrix is $0/1$ with all row and column sums $m-i$, so by
B2 the next permutation can be chosen in at least $(m-i)^n\,n!/n^n$ ways. Hence
$\operatorname{dec}(\mathcal T)\ge (m!)^n(n!/n^n)^m$ and the inequality follows. For the asymptotics:
$\ln\big((m!)^n(n!/n^n)^m\big)\ge nm(\ln m-1)-mn=\frac{n^2}{2}(\ln n-\ln2-2)-O(n\ln n)$ and, by B4,
$\ln RT(n)=\frac{n^2}{2}\ln2-O(n\ln n)$. The matching upper bound $W(n)\le((1+o(1))n/e^2)^{n^2/2}$ is not
needed. For the last sentence, $\sum_jc(F_j)\le mn/3\le n^2/6$. $\qquad\blacksquare$

*Meaning.* Counting 2-factorizations with weight $2^{\#\text{cycles}}$ already reaches the conjectured
$n/e^2$ base; (ML) asks that this mass is not concentrated on 2-factorizations with many short cycles.
(If all cycles have length $\ge L$ the weight is at most $2^{n^2/(2L)}=e^{o(n^2)}$.) Proposition C is
**not** a lower bound for $H(K_n)$.

## 6. What is and is not established

* **Proved:** Theorem A, Corollary A ($H(K_n)\ge (n/(e^{4.5}\ln n))^{n^2/2}$ for odd $n\ge e^{11}$),
  Theorem B, Corollary B, Proposition C — each modulo the quoted black boxes B1–B4 only.
* **Not proved:** $H(K_n)\ge((1-o(1))n/e^2)^{n^2/2}$; Statement (ML); lemmas S5, S6.
* **Caveat on B1:** quoted from Bahmanian–Rodger's survey (statement and proof there), not checked
  against Hilton's original text. Theorem A, Corollary A and Theorem B depend on it.
* With the entropy upper bound from [`upper_bound.md`](upper_bound.md), the present state is
  $$\frac{n^2}{2}\big(\ln n-\ln\ln n-4.5\big)\ \le\ \ln H(K_n)\ \le\ \frac{n^2}{2}(\ln n-2)+O(n\ln n)\qquad(n\ge e^{11}\text{ odd}).$$
