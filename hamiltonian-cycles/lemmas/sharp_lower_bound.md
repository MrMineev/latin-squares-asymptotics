# The sharp lower bound $H(K_N)\ge((1-o(1))N/e^2)^{N^2/2}$: direct proof, literature, and the Ferber–Jain–Sudakov transfer

Notation as in `lemmas/lower_bound.md`: $H(K_N)$ is the number of unordered Hamiltonian decompositions of the
labelled $K_N$, $N$ odd; B1–B4 are the black boxes quoted there (Hilton; Egorychev–Falikman; Walecki; McKay).

## 0. Status

| Statement | Status |
|---|---|
| **Theorem 1**: $\ln H(K_N)\ge \frac{N^2}{2}(\ln N-2)-O(N^{2-1/14}\ln N)$ for odd $N$; hence $H(K_N)\ge((1-o(1))N/e^2)^{N^2/2}$ (target (1)) | **proof given here in full (§2–§6); new, NOT independently reviewed** |
| Black boxes used | B1 (Hilton), B2 (Egorychev–Falikman), B3 (Walecki), B4 (McKay), Brégman's theorem, Azuma–Hoeffding, Chernoff |
| Literature search (§1) | no paper found that proves the sharp count for Hamilton decompositions (search result, not a proof of absence) |
| Transfer of the Ferber–Jain–Sudakov theorem itself (§7) | **not carried out**; not needed for Theorem 1 |

**Deviation from the assigned route.** While analysing what a transfer of Ferber–Jain–Sudakov would need
(a completion step for a sparse leftover), I found that Hilton's theorem B1 already *is* such a completion
step, provided the leftover is absorbed into a few extra colour classes. This gives a direct proof which
uses neither 1-factorizations nor pseudorandomness. §2–§6 are that proof; §1 and §7 are the Route D report.

**Caveats (read these).** (i) The proof depends on B1 exactly as quoted in `lower_bound.md` from
Bahmanian–Rodger (arXiv:1710.03844, Thm 2.2); the quotation was later re-checked against the arXiv
text of that survey, which says the result "is essentially proved in" Hilton's 1984 paper; the 1984
paper itself was not consulted. (ii) The result contradicts the folklore
that a sparse Kühn–Osthus theorem is needed, so it should be checked by a second reader; the two places
I would check first are Lemma 3 (bookkeeping of components) and the fibre bound in §6. (iii) A script
(`sim.py`, not part of the proof) ran the whole construction of §5 for $n=601$ and verified that all
classes are linear forests with at most $s_H$ components and that every edge of $K_R$ is coloured once.

## 1. Literature (Route D, part 1)

Searches: arXiv/Scholar-style web searches for sharp counts of Hamilton decompositions, citations of
arXiv:1512.07655, 1609.09550, 1803.10360, and sparse pseudorandom Hamilton decompositions.

| Source | Statement (as far as I could read it) | Relevance |
|---|---|---|
| Glebov–Luria–Sudakov, arXiv:1512.07655 (Israel J. Math. 222 (2017)) | abstract: for $r$-regular $\Gamma$ on $n$ vertices, $r=cn$ even, fixed $c>1/2$: $H(\Gamma)=r^{(1+o(1))nr/2}$; in particular $H(K_n)=n^{(1+o(1))n^2/2}$ | the coarse count |
| Ferber–Long–Sudakov, arXiv:1609.09550 | abstract: $r$-regular oriented graphs, $r=cn$, $c>3/8$: number of Hamilton decompositions is $n^{(1-o(1))cn^2}$ | coarse count, oriented |
| Ferber–Jain–Sudakov, arXiv:1803.10360 | abstract: for $d\ge n/2+\varepsilon n$, $n$ even, every $d$-regular graph has $\ge((1+o(1))d/e^2)^{nd/2}$ 1-factorizations. Thm 1.2 (beginning, the rest was truncated in my fetch): "There exists a universal constant $C>0$ such that for all sufficiently large even integers $n$ and all $d\ge(1/2+n^{-1/C})n$, every $d$-regular graph $G$ on $n$ vertices has at least …" | sharp count for 1-factors only |
| same, "Proof outline" (verbatim) | "First, we find an $r$-regular subgraph $H\subseteq G$, where $r=d^{1-\tau}$, such that any $\Delta$-regular graph $R\supset H$ with $\Delta=(1+o(1))r$ contains a 1-factorization … Next, we show that the graph $G'$ which is obtained by deleting all the edges of $H$ from $G$ contains the 'correct' number of 'almost' 1-factorizations." | structure: absorber $H$ + counting almost-factorizations |
| Draganić–Kim–Lee–Munhá Correia–Pavez-Signé–Sudakov, arXiv:2507.22807 | abstract: for every $\varepsilon>0$ there is $C$ such that every $(n,d,\lambda)$-graph with $d/\lambda\ge C$ contains $\ge(1-\varepsilon)\frac d2$ edge-disjoint Hamilton cycles and can be covered by $\le(1+\varepsilon)\frac d2$ Hamilton cycles | sparse *approximate* decompositions; no exact decomposition, no counting |
| Glock–Munhá Correia–Sudakov, *Hamilton cycles in pseudorandom graphs*, Adv. Math. 458 (2024) | abstract: $(n,d,\lambda)$-graphs with $\lambda\le d/C$ are Hamiltonian when $d\ge n^{\alpha}$; in general when $\lambda\le d/(C\log^{1/3}n)$ | existence of one cycle only |

I found **no** paper proving $H(K_n)\ge((1-o(1))n/e^2)^{n^2/2}$, nor an exact Hamilton decomposition theorem
for sparse pseudorandom regular graphs that could serve as the completion step of Glebov–Luria–Sudakov.
I did not manage to check Kim–Wormald (random regular graphs, contiguity) or Ferber–Kronenberg–Long;
they are not used below.

## 2. Theorem and plan

**Theorem 1.** There is an absolute constant $C$ such that for every sufficiently large odd $N$
$$\ln H(K_N)\ \ge\ \frac{N^2}{2}(\ln N-2)\;-\;C\,N^{2-1/14}\ln N .$$
In particular $H(K_N)\ge\big((1-o(1))N/e^2\big)^{N^2/2}$. (The exponent $1/14$ is not optimised.)

**Plan.** Take an auxiliary odd $n$ slightly smaller than $N$, $n=2m+1$.

1. (§3) Count sequences $(\mathcal T,\sigma_1,\dots,\sigma_k)$: a regular tournament on $V$, $|V|=n$, and
   arc-disjoint permutations peeled from it until out-degree $d_0$ is left, **each with at most $s$
   cycles**. Van der Waerden gives the count; a Brégman argument shows that at every step at least half
   of the permutations have at most $s$ cycles, for *every* regular digraph of degree $d\ge e^4n^2/s^2$.
   No pseudorandomness is used.
2. (§4) Choose a set $T$, $|T|=t_1$, meeting all long cycles and containing all vertices that lie on too
   many short cycles. Put $R=V\setminus T$.
3. (§5, Completion Lemma) Recolour: $x$ new colours receive a random copy of $x$ Walecki cycles with
   holes. This (a) takes about $2x$ edges from each peeled class, (b) breaks all remaining cycles, and
   (c) leaves isolated vertices in the new classes into which the sparse leftover and the cycle-breaking
   edges are absorbed. The result is a colouring of $K_R$ with $K=m-d_0+x$ colours, all classes linear
   forests with at most $s_H=t_1+2x-2d_0$ components.
4. (§6) B1 extends it to a Hamiltonian decomposition of $K_{N}$, $N=|R|+s_H=n+2(x-d_0)$; the map
   from sequences to decompositions has fibres of size $e^{o(n^2)}$.

Why this avoids the obstacle S5/S6 of `lower_bound.md`: the number of colours in B1 is rigid, but the
order $N$ of the target graph is not. Adding $x$ colours changes $N$ by $2(x-d_0)=o(N/\ln N)$, which is
free at the $e^{o(N^2)}$ scale, and the new colours give room to absorb an *arbitrary* sparse leftover.

## 3. Counting permutations with few cycles

A *factor* of a digraph $D$ on $V$ is a permutation $\sigma$ of $V$ with $(v,\sigma(v))\in D$ for all $v$.

**Brégman's theorem** (Brégman 1973; proof by Schrijver 1978). If $A$ is a $0/1$ square matrix with row
sums $r_1,\dots,r_p$ then $\operatorname{per}A\le\prod_i(r_i!)^{1/r_i}$ (a zero row gives $0$).

**Lemma 1.** Let $D$ be a loopless digraph on $n$ vertices with all in- and out-degrees equal to $d$, and
let $2\le s\le n/\ln n$, $n\ge 8$. If $d\ge e^4n^2/s^2$, then at least half of the factors of $D$ have
fewer than $s$ cycles; hence $D$ has at least $\tfrac12 d^n\,n!/n^n$ factors with fewer than $s$ cycles.

*Proof.* Let $A$ be the adjacency matrix. By B2, $D$ has $\operatorname{per}A\ge d^n n!/n^n\ge(d/e)^n$
factors. Let $\sigma$ be a factor with at least $s$ cycles. Choose $s$ of its cycles and one vertex on
each; let $X$ be the set of these vertices and $P=\sigma^{-1}(X)$, so $|X|=|P|=s$. Then
$\sigma'=\sigma|_{V\setminus P}$ is a bijection $V\setminus P\to V\setminus X$ along arcs of $D$.
*Claim: $(X,P,\sigma')$ determines $\sigma$.* Let $x\in X$ and $p=\sigma^{-1}(x)$. If $p'\in P$ lies on
the cycle of $x$, then $\sigma(p')\in X$ lies on that cycle, so $\sigma(p')=x$ and $p'=p$. Also $x\notin P$
(otherwise $\sigma(x)=x$, a loop). Hence, starting from $x$ and iterating $\sigma'$, the first vertex
at which $\sigma'$ is undefined is $p$; this recovers $\sigma(p)=x$ for all $p\in P$. So the number of
factors with at least $s$ cycles is at most
$$\sum_{X,P}\operatorname{per}A[V\setminus P,\,V\setminus X]\ \le\ \binom ns^2(d!)^{(n-s)/d},$$
by Brégman, since the rows of the submatrix have sums $\le d$ and $r\mapsto(r!)^{1/r}$ is non-decreasing.
Using $\binom ns\le(en/s)^s$, $d!\le e\sqrt d\,(d/e)^d$ and $\operatorname{per}A\ge (d/e)^n$, the proportion
of factors with at least $s$ cycles is at most
$$\Big(\frac{en}{s}\Big)^{2s}\Big(\frac de\Big)^{-s}(e\sqrt d)^{n/d}=\Big(\frac{e^3n^2}{s^2d}\Big)^{s}\exp\Big(\frac nd\big(1+\tfrac12\ln d\big)\Big)
\le e^{-s}\exp\Big(\frac{s^2\ln n}{e^4n}\Big)\le e^{-s/2}\le\frac12 ,$$
because $d\ge e^4n^2/s^2$, $1+\frac12\ln d\le\ln n$ (as $d\le n$, $\ln n\ge2$), $s\le n/\ln n$ and
$s\ge2$. $\qquad\blacksquare$

**Sequences.** Fix $n=2m+1$ and integers $s,d_0$ with $2\le s\le n/\ln n$ and $e^4n^2/s^2\le d_0\le m-1$;
put $k=m-d_0$. Let $\mathcal S$ be the set of tuples $(\mathcal T,\sigma_1,\dots,\sigma_k)$ where
$\mathcal T$ is a regular tournament on $V$ and $\sigma_1,\dots,\sigma_k$ are pairwise arc-disjoint
factors of $\mathcal T$, each with fewer than $s$ cycles. After removing $i$ factors the digraph is
$(m-i)$-regular, so Lemma 1 applies at every step and
$$|\mathcal S|\ \ge\ RT(n)\prod_{d=d_0+1}^{m}\frac12\,d^n\frac{n!}{n^n}. \tag{3.1}$$
For $(\mathcal T,\sigma_1,\dots,\sigma_k)\in\mathcal S$: the underlying graph $F_j$ of $\sigma_j$ is a
2-factor of $K_n$ (cycles of length $\ge3$, as $\mathcal T$ has no loops or 2-cycles), the $F_j$ are
edge-disjoint, each has fewer than $s$ cycles, and $J=K_n-\bigcup_jF_j$ is $2d_0$-regular.

## 4. The set $T$

**Lemma 2.** Let $F_1,\dots,F_k$ ($k\le m$) be 2-factors of $K_n$, each with at most $s$ cycles, and let
$t_1$ be even, $2\le t_1\le n$. Put $\ell_0=\lceil 4n\ln n/t_1\rceil$ and
$\lambda=\lceil 2ms\ell_0/t_1\rceil$. Then there is $T\subseteq V$, $|T|=t_1$, such that every vertex
$v\notin T$ lies on at most $\lambda$ of the cycles of $F_1,\dots,F_k$ that are disjoint from $T$.

*Proof.* Call a cycle *short* if it has fewer than $\ell_0$ vertices. Let $H$ be the set of vertices
lying on more than $\lambda$ short cycles. The number of (vertex, short cycle through it) pairs is less
than $ks\ell_0$, so $|H|<ks\ell_0/\lambda\le t_1/2$. Let $T_2$ be a uniformly random $(t_1/2)$-subset of
$V$. A fixed cycle with $\ell\ge\ell_0$ vertices is disjoint from $T_2$ with probability
$\le(1-\ell/n)^{t_1/2}\le e^{-t_1\ell_0/(2n)}\le n^{-2}$, and there are at most $kn/\ell_0<n^2$ such
cycles; so some $T_2$ meets all of them. Take $T\supseteq H\cup T_2$ with $|T|=t_1$. A cycle disjoint
from $T$ is short, and a vertex outside $H$ lies on at most $\lambda$ short cycles. $\qquad\blacksquare$

## 5. The Completion Lemma

**Concentration for random bijections.** Let $\pi$ be a uniformly random bijection $[r]\to R$, $|R|=r$,
and $h$ a real function of $\pi$ with $|h(\pi)-h(\tau\circ\pi)|\le c$ for every transposition $\tau$ of
$R$. Then $\Pr[h\ge\mathbb Eh+\delta]\le\exp(-\delta^2/(2rc^2))$.
*Proof.* Let $X_i=\mathbb E[h\mid\pi(1),\dots,\pi(i)]$. Given $\pi(1),\dots,\pi(i-1)$ and two possible
values $a,b$ of $\pi(i)$, the map $\pi\mapsto(a\,b)\circ\pi$ is a bijection between the bijections with
$\pi(i)=a$ and those with $\pi(i)=b$ (same prefix), and changes $h$ by at most $c$. So the conditional
expectations for different values of $\pi(i)$ differ by at most $c$, whence $|X_i-X_{i-1}|\le c$; apply
the Azuma–Hoeffding inequality to $X_0,\dots,X_r$. $\qquad\blacksquare$

**Lemma 3 (Completion).** Let $r$ be odd, $R$ a set of $r$ vertices, and $k,x,d_0,t_1,s,\lambda,\iota$
non-negative integers. Suppose $G_1,\dots,G_k$ are edge-disjoint spanning subgraphs of $K_R$ such that

* (a) each $G_j$ is a vertex-disjoint union of at most $t_1$ paths (single vertices allowed) and at most $s$ cycles;
* (b) every vertex lies on at most $\lambda$ cycles of $G_1,\dots,G_k$ in total;
* (c) $J_R:=K_R-\bigcup_jG_j$ has maximum degree at most $2d_0$;

and that, with $q=\iota(\iota-1)/(r(r-1))$,

* (H1) $k<r$, $\ d_0\le x\le (r-1)/2$, $\ 1\le\iota\le r-2$, $\ 2\iota\le t_1+2x-2d_0$;
* (H2) $2x\iota/(r-1)\ \ge\ 2d_0+s+6\sqrt{r\ln r}$;
* (H3) $xq\ge16\ln r$ and $xq/2\ \ge\ 2(2d_0+\lambda)$.

Then $E(K_R)$ has a colouring $\chi$ with colours $1,\dots,k+x$ in which every colour class is a linear
forest with at most $s_H:=t_1+2x-2d_0$ components, and $\chi^{-1}(j)\subseteq E(G_j)$ for $j\le k$.

*Proof.* **Template.** By B3 fix edge-disjoint Hamilton cycles $C_1,\dots,C_x$ of the complete graph on
$[r]$. Choose independent uniformly random $\iota$-subsets $I_1,\dots,I_x$ of $[r]$. A fixed pair
$\{a,b\}$ lies in $I_i$ with probability $q$, so the number of $i$ with $\{a,b\}\subseteq I_i$ is
$\mathrm{Bin}(x,q)$, which is $\le xq/2$ with probability $\le e^{-xq/8}\le r^{-2}$ (Chernoff). There
are fewer than $r^2/2$ pairs, so we can fix $I_1,\dots,I_x$ such that

$$\text{every pair }\{a,b\}\subseteq[r]\text{ lies in more than }xq/2\text{ of the sets }I_i. \tag{5.1}$$

Let $N^0_i=C_i-I_i$ (delete the vertices of $I_i$) together with the vertices of $I_i$ as isolated
vertices. Deleting $\iota\ge1$ vertices from a cycle leaves at most $\iota$ paths and removes at least
$\iota+1$ edges, so $N^0_i$ is a spanning linear forest with at most $2\iota$ components and at most
$r-\iota-1$ edges. Let $G_0=\bigcup_iN^0_i$; $e(G_0)\le x(r-\iota-1)$.

**Random placement.** Let $\pi:[r]\to R$ be a uniformly random bijection, $G^*=\pi(G_0)$,
$N_i=\pi(N^0_i)$, and $h_j(\pi)=|E(G_j)\cap E(G^*)|$. Each edge of $G_0$ is mapped to a uniformly random
pair, so, using $e(G_j)\le r$,
$$\mathbb Eh_j=\frac{e(G_j)\,e(G_0)}{\binom r2}\le\frac{2x(r-\iota-1)}{r-1}=2x-\frac{2x\iota}{r-1}.$$
If $\tau$ transposes $u,w\in R$, then $\tau\pi(G_0)$ and $\pi(G_0)$ differ only in edges at $u$ or $w$,
and $G_j$ has at most 4 such edges; so $c=4$ and
$\Pr[h_j\ge\mathbb Eh_j+6\sqrt{r\ln r}]\le\exp(-36r\ln r/(32r))=r^{-9/8}<1/k$. Fix $\pi$ such that for
all $j\le k$, by (H2),
$$|E(G_j)\cap E(G^*)|\ <\ 2x-\frac{2x\iota}{r-1}+6\sqrt{r\ln r}\ \le\ 2x-2d_0-s. \tag{5.2}$$

**Colouring.** (1) Every edge of $G^*$ gets colour $k+i$, where $N_i$ is the forest containing it.
(2) For each $j$ and each cycle of $G_j$ with no edge in $G^*$, pick one of its edges, a *breaker*; let
$B$ be the set of breakers. (3) Every edge of $G_j$ that is neither in $G^*$ nor a breaker gets colour
$j$. (4) The remaining edges are $E_x:=B\cup(E(J_R)\setminus E(G^*))$; they are absorbed one at a time:
an edge $uv\in E_x$ gets a colour $k+i$ such that $u,v\in\pi(I_i)$ and no previously absorbed edge of
colour $k+i$ contains $u$ or $v$.

*Step (4) never fails.* A vertex $v$ lies in at most $\lambda$ breakers (one per cycle through $v$, by
(b)) and at most $2d_0$ edges of $J_R$, so $E_x$ has maximum degree $\Delta\le2d_0+\lambda$. When $uv$ is
processed, more than $xq/2$ indices $i$ have $u,v\in\pi(I_i)$ by (5.1), and at most $2(\Delta-1)$ of them
are blocked by earlier edges at $u$ or $v$; by (H3) an index remains.

*Every edge is coloured exactly once*: $E(K_R)$ is the disjoint union of the $E(G_j)$ and $E(J_R)$, and
the $N_i$ are edge-disjoint.

*Classes $j\le k$.* The class is $G_j$ minus the set $D_j$ of its edges in $G^*$ and its breakers; every
cycle of $G_j$ loses at least one edge, so the class is a linear forest. Deleting an edge from a path
adds one component; a cycle that loses $a\ge1$ edges becomes $a$ paths. Hence the number of components
is (number of paths of $G_j$) $+|D_j|\le t_1+(2x-2d_0-s)+s=s_H$, by (a) and (5.2).

*Classes $k+i$.* The class is $N_i$ plus absorbed edges. The absorbed edges of colour $k+i$ form a
matching on $\pi(I_i)$, whose vertices are isolated in $N_i$; so the class is a linear forest, with at
most $2\iota\le s_H$ components by (H1). $\qquad\blacksquare$

## 6. Proof of Theorem 1

**Proposition 4.** Let $n=2m+1$ and let $s,d_0,t_1,x,\iota$ be integers such that, with $r=n-t_1$,
$k=m-d_0$, $\ell_0,\lambda$ as in Lemma 2 and $q$ as in Lemma 3:
$\ln n\ge 2$; $2\le s\le n/\ln n$; $e^4n^2/s^2\le d_0\le m-1$; $t_1$ even, $2\le t_1\le n/2$; and (H1)–(H3)
hold. Put $N=n+2(x-d_0)$ and $K=m-d_0+x=(N-1)/2$. Then
$$K!\;H(K_N)\ \ge\ \frac{|\mathcal S|}{2^n\cdot 2^{d_0n}\cdot\big(2^{s}\,n^{2(2t_1+2x)}\big)^{m}} .\tag{6.1}$$

*Proof.* Let $(\mathcal T,\sigma_1,\dots,\sigma_k)\in\mathcal S$ with 2-factors $F_j$ and leftover $J$ (§3).
Choose $T$ by Lemma 2, $R=V\setminus T$, and put $G_j=F_j[R]$, $J_R=J[R]$. A cycle of $F_j$ meeting $T$
in $p\ge1$ vertices leaves at most $p$ paths, so $G_j$ consists of at most $t_1$ paths and the cycles of
$F_j$ disjoint from $T$ (fewer than $s$); (b) holds by Lemma 2 and (c) because $J$ is $2d_0$-regular.
$r$ is odd and $k\le m<n/2\le r$. Lemma 3 gives a colouring $\chi$ of $K_R$ with $K$ colours whose
classes are linear forests with at most $s_H=t_1+2x-2d_0$ components. Since $K=(r+s_H-1)/2$, B1 extends
$\chi$ to an ordered Hamiltonian decomposition of $K_{r+s_H}=K_N$ (on a fixed vertex set $R\cup S$,
$|S|=s_H$) whose restriction to $E(K_R)$ is $\chi$. Fix one choice of $(T,\chi)$ and of the extension
for every element of $\mathcal S$.

*Fibres.* There are at most $2^n$ sets $T$. For fixed $T$, an ordered Hamiltonian decomposition of
$K_{R\cup S}$ determines $\chi$. Given $(T,\chi)$: $\chi^{-1}(j)\subseteq E(F_j)$ and
$|\chi^{-1}(j)|\ge r-s_H$, so $F_j$ is determined by its other $n-|\chi^{-1}(j)|\le t_1+s_H\le 2t_1+2x$
edges (at most $n^{2(2t_1+2x)}$ choices); $\sigma_j$ is determined by $F_j$ and an orientation of each of
its fewer than $s$ cycles; $\mathcal T$ is determined by the $\sigma_j$ and an orientation of the
$d_0n$ edges of $J$. This gives the denominator of (6.1); the vertex sets $R\cup S$ for different $T$ are
identified by fixed bijections. $\qquad\blacksquare$

**Estimate.** By (3.1), $n!/n^n\ge e^{-n}$, $\ln m!\ge m\ln m-m$, $\ln d_0!\le d_0\ln d_0$ and B4
($\ln RT(n)\ge\frac{n^2}2\ln2-n\ln n$ for large $n$):
$$\ln|\mathcal S|\ \ge\ \tfrac{n^2}{2}\ln 2+nm\ln m-2nm-nd_0\ln n-O(n\ln n)\ \ge\ \tfrac{n^2}{2}(\ln n-2)-nd_0\ln n-O(n\ln n),$$
since $nm\ln m\ge\frac{n^2}2(\ln n-\ln 2)-n\ln n$ and $2nm\le n^2$. The logarithm of the denominator of
(6.1) is $O\big(n(d_0+s)+n(t_1+x)\ln n\big)$, and $\ln K!\le N\ln N$. With $f(y)=\frac{y^2}2(\ln y-2)$,
$f'(y)\le y\ln y$, so $f(n)\ge f(N)-2(x-d_0)N\ln N$. Altogether, for an absolute constant $C$,
$$\ln H(K_N)\ \ge\ \frac{N^2}{2}(\ln N-2)-C\,N\,(t_1+x+d_0+s)\ln N. \tag{6.2}$$

**Choice of parameters.** Let $N$ be odd and large, and put
$$s=\Big\lceil\frac{N^{9/14}}{\ln^2N}\Big\rceil,\quad d_0=\Big\lceil\frac{e^4N^2}{s^2}\Big\rceil\le 2e^4N^{10/14}\ln^4N,\quad
x=\iota=\lceil N^{13/14}\rceil,\quad t_1=2\iota,\quad n=N-2(x-d_0).$$
Then $n$ is odd, $N/2\le n\le N$, $r=n-t_1$ is odd, and for large $N$:

* $s\le n/\ln n$; $d_0\ge e^4n^2/s^2$ (as $n\le N$); $d_0\le m-1$; $t_1\le n/2$.
* (H1): $d_0\le x\le(r-1)/2$, $\iota\le r-2$, $2\iota=t_1\le t_1+2x-2d_0$, $k<r$.
* (H2): $2x\iota/(r-1)\ge 2N^{26/14}/N=2N^{12/14}$, while $2d_0+s+6\sqrt{r\ln r}=O(N^{10/14}\ln^4N)$.
* (H3): $q\ge(\iota-1)^2/r^2\ge0.9\,N^{-2/14}$, so $xq/2\ge0.45\,N^{11/14}$ (and $xq\ge16\ln r$).
  $\ell_0\le 4n\ln n/t_1+1\le 3N^{1/14}\ln N$ and
  $\lambda\le\frac{2ms\ell_0}{t_1}+1\le\frac{N\cdot(2N^{9/14}/\ln^2N)\cdot 3N^{1/14}\ln N}{2N^{13/14}}+1\le\frac{4N^{11/14}}{\ln N}$,
  so $2(2d_0+\lambda)\le 9N^{11/14}/\ln N\le0.45N^{11/14}$.

By (6.2), $\ln H(K_N)\ge\frac{N^2}2(\ln N-2)-O(N^{27/14}\ln N)$. This proves Theorem 1. $\qquad\blacksquare$

**Remarks.** (1) Together with `upper_bound.md`:
$\ln H(K_N)=\frac{N^2}{2}(\ln N-2)+O(N^{2-1/14}\ln N)$, i.e. $H(K_N)=((1+o(1))N/e^2)^{N^2/2}$.
(2) The loss comes from recolouring the $\approx N(t_1+x)$ edges touched by $T$ and the template; the
method cannot give an error below $N\ln N$ and says nothing about the constant $\kappa$.
(3) The argument uses only: B1, the permanent bounds, and that $K_n$ is a union of regular tournaments.
The same proof should give $((1-o(1))r/e^2)^{rn/2}$-type bounds only for $K_n$, because B1 is specific to
complete graphs.

## 7. Does the Ferber–Jain–Sudakov theorem transfer? (Route D, part 2)

* **What their proof needs.** By their own outline (quoted in §1): an absorber subgraph $H$ such that
  every regular $R\supseteq H$ of nearly the same degree has a 1-factorization, plus a count of almost
  1-factorizations of $G-H$. The absorber works because regular *bipartite* graphs always have
  1-factorizations (König); there is no such free statement for Hamilton cycles or long-cycle 2-factors.
* **Pairing matchings.** A 1-factorization $(M_1,\dots,M_{2m})$ of a $2m$-regular graph gives 2-factors
  $M_{2i-1}\cup M_{2i}$ with even cycles. To use Theorem B one needs all these cycles to meet $T$. I have
  **no proof** that an $e^{-o(n^2)}$ proportion of 1-factorizations can be paired in this way, and their
  theorem as a black box gives no control of the cycle structure of $M_{2i-1}\cup M_{2i}$. Also $K_n$,
  $n$ odd, has no perfect matchings, so one would work on $K_R$ with $|R|$ even and a different edge
  count per class. I did not pursue this further once the direct argument of §2–§6 worked; so this
  transfer is **neither proved nor refuted**.
* **What does transfer.** The *shape* of their proof: count freely while the graph is dense, then finish
  with an existence-only step that tolerates an arbitrary sparse remainder. In §5 the role of König's
  theorem is played by Hilton's theorem B1, and the role of the absorber $H$ by the $x$ template classes
  with isolated vertices.

## 8. What is proved and what is not

* **Proved here (modulo the quoted black boxes):** Lemma 1, Lemma 2, Lemma 3, Proposition 4, Theorem 1.
* **Not proved / not checked:** B1 against Hilton's original paper; the full statement of
  Ferber–Jain–Sudakov Thm 1.2; any transfer of their theorem; anything about lower-order terms.
* **Not independently reviewed.** Theorem 1 claims a statement that `lower_bound.md` and the literature
  list as open; treat it as a proof to be verified, not as an established result.
