# Second proof of the sharp lower bound for $H(K_n)$: global short-cycle count and recolouring repair

Notation as in `lemmas/lower_bound.md`: $n=2m+1$ odd, $V=V(K_n)$, $H(K_n)$ = number of (unordered)
Hamiltonian decompositions of the labelled $K_n$, $\ln$ natural. Black boxes B1 (Hilton), B2
(Egorychev–Falikman), B4 (McKay) are exactly as quoted in `lemmas/lower_bound.md` §1. Two more are used:

* **B5 (Brégman 1973, Minc's conjecture).** If $A$ is a square $0/1$ matrix with row sums $r_1,\dots,r_N\ge 1$,
  then $\operatorname{per}A\le\prod_i (r_i!)^{1/r_i}$. (If some row sum is $0$, $\operatorname{per}A=0$.)
* **B6 (Erdős–Lovász 1975, symmetric local lemma).** Let $A_1,\dots,A_N$ be events with $\Pr[A_i]\le P$,
  each $A_i$ mutually independent of all but at most $D$ of the others. If $eP(D+1)\le 1$ then
  $\Pr[\text{no }A_i\text{ occurs}]>0$.
* Chernoff: for $X\sim\mathrm{Bin}(N,x)$, $\Pr[X\le Nx/2]\le e^{-Nx/8}$ and $\Pr[X\ge 2Nx]\le e^{-Nx/3}$.

## 0. Result and status

> **Theorem C.** There are absolute constants $C,n_0$ such that for every odd $n\ge n_0$
> $$\ln H(K_n)\ \ge\ \frac{n^2}{2}(\ln n-2)\;-\;C\,n^{19/10}(\ln n)^{8/5}.$$
> In particular $H(K_n)\ge\big((1-o(1))\,n/e^2\big)^{n^2/2}$ (target (1)), and with the upper bound of
> `lemmas/upper_bound.md`, $\ln H(K_n)=\frac{n^2}{2}(\ln n-2)+O\big(n^{19/10}\ln^{8/5}n\big)$.

| Statement | Status |
|---|---|
| Lemma 1 (§1): a permutation contained in a $d$-regular oriented graph rarely has many short cycles, measured against Brégman's bound | **proved here** (uses B5) |
| Proposition 2 (§2): at least half of the weighted count $W(n)$ of Proposition C comes from tuples with fewer than $K\approx 6n^{8/5}\ln^{7/5}n$ cycles of length $\le L\approx 3n^{1/10}\ln^{2/5}n$ | **proved here** (uses B2, B4, B5) |
| Proposition 3 (§3): every ordered 2-factorization of $K_n$ with fewer than $K$ short cycles can be recoloured on at most $2K$ edges of some $K_R$, $\lvert V\setminus R\rvert\le t=O(n^{9/10}\ln^{3/5}n)$, into a Hilton-admissible colouring | **proved here** (uses B6, Chernoff) |
| Theorem C (§4) | **proved here**, modulo B1, B2, B4, B5, B6 only |
| Explicit $C$, $n_0$ | **not computed** ($C=6100$ works for all large $n$; $n_0$ not made explicit) |

**Caveats (read these).** (i) This is a claimed proof of a statement that is open in the literature as far
as the folder's search goes; it has **not been externally reviewed**.
(ii) It depends on B1 in the Bahmanian–Rodger formulation (arXiv:1710.03844, Theorem 2.2; I re-read the
statement there). As a sanity check only, B1 was verified by brute force for $n=7$ and all $r\in\{3,4,5,6\}$:
the set of restrictions to $K_r$ of the $5760$ ordered Hamiltonian decompositions of $K_7$ equals the set of
admissible colourings ($24$, $306$, $2520$, $5760$ of them). (iii) The steps I consider most delicate are
flagged with ⚠ below.

**Relation to the assigned route.** This is Route C: (a) an upper bound, with the tournament summed over,
on decompositions with many short cycles (§1–2); (b) the slack in Hilton's condition is used to destroy the
remaining cycles by recolouring single edges, with bounded multiplicity (§3). No averaging/second moment over
$T$ and no switching inside the class of decompositions is needed: after recolouring the object is no longer
a 2-factorization, only a Hilton-admissible colouring, which is all B1 needs.

**Why the previous obstacle disappears.** S5/S6 in `lower_bound.md` asked for *structure of the sparse
leftover*. Here nothing is asked of any leftover: Lemma 1 is applied only at $\approx n^{3/5}$ steps of large
degree, chosen by pigeonhole, and the repair of §3 works for an *arbitrary* 2-factorization with few short
cycles.

## 1. Lemma 1: many short cycles are rare, relative to Brégman

A *$d$-regular oriented graph* $D$ on $V$, $|V|=n$: every vertex has in- and out-degree $d$, no loops, and
at most one of $(u,v),(v,u)$ is an arc. A permutation $\sigma$ of $V$ is *contained in* $D$ if
$(v,\sigma(v))$ is an arc for all $v$. For $L\ge 3$ let $c_L(\sigma)$ be the number of cycles of $\sigma$ of
length $\le L$ (all cycles have length $\ge 3$).

**Lemma 1.** Let $L\ge 3$, let $D$ be a $d$-regular oriented graph on $n$ vertices with
$d\ge 2L(2+\ln d)$, and let $1\le k'\le k$ be integers with $k'\le d/L^2$. Then
$$\#\{\sigma\subseteq D:\ c_L(\sigma)\ge k\}\ \le\ (d!)^{n/d}\Big(\frac{e^2\,n\ln L}{d\,k}\Big)^{k'}.$$

*Proof.* Put $a_r=\frac{\ln r!}{r}$. For $j\ge2$,
$a_j-a_{j-1}=\frac{(j-1)\ln j!-j\ln(j-1)!}{j(j-1)}=\frac{\ln j-a_{j-1}}{j}$. From
$(j-1)!\le e\sqrt{j-1}\,\big(\tfrac{j-1}{e}\big)^{j-1}$ we get
$a_{j-1}\le\ln(j-1)-1+\frac{1+\frac12\ln(j-1)}{j-1}$. The function $x\mapsto(1+\frac12\ln x)/x$ is decreasing
on $[1,\infty)$, so for $j-1\ge d/2$: $\ln j-a_{j-1}\ge 1-\varepsilon$ with
$\varepsilon:=\frac{2+\ln d}{d}\le\frac1{2L}$. Hence for all integers $d/2\le r\le d$
$$a_d-a_r=\sum_{j=r+1}^{d}\frac{\ln j-a_{j-1}}{j}\ \ge\ (1-\varepsilon)\frac{d-r}{d}.\tag{1.1}$$

Let $\mathcal S$ be a set of $k'$ pairwise vertex-disjoint directed cycles of $D$, each of length $\le L$, and
$S=V(\mathcal S)$, $s=|S|\le k'L\le d/L\le d/3$. The permutations $\sigma\subseteq D$ having every member of
$\mathcal S$ as a cycle correspond to the permutations of $V\setminus S$ contained in $D[V\setminus S]$; their
number is $\operatorname{per}A'$, $A'$ the adjacency matrix of $D[V\setminus S]$. Its row sums are
$r_v=d-|N^+(v)\cap S|\ge d-s\ge d/2$, and
$$\sum_{v\notin S}(d-r_v)=\#\{\text{arcs from }V\setminus S\text{ to }S\}=ds-\#\{\text{arcs inside }S\}\ \ge\ ds-\tbinom s2,$$
because $D$ is oriented. By B5 and (1.1),
$$\ln\operatorname{per}A'\le\sum_{v\notin S}a_{r_v}\le(n-s)a_d-\frac{1-\varepsilon}{d}\Big(ds-\frac{s^2}2\Big)
\le n\,a_d-s(a_d+1)+s\Big(\varepsilon+\frac{s}{2d}\Big).$$
Now $a_d+1\ge\ln d$ (as $d!\ge(d/e)^d$), $\varepsilon\le\frac1{2L}$, $\frac s{2d}\le\frac1{2L}$ and $s\le k'L$, so
$$\operatorname{per}A'\ \le\ (d!)^{n/d}\,d^{-s}\,e^{k'}.\tag{1.2}$$
The number of directed cycles of length $\ell$ in $D$ is at most $n d^{\ell-1}/\ell$ (start vertex, then
$\ell-1$ out-arcs; each cycle is obtained $\ell$ times). So
$\sum_{C:\,|C|\le L}d^{-|C|}\le\frac nd\sum_{\ell=3}^L\frac1\ell\le\frac{n\ln L}{d}$ and
$$\sum_{\mathcal S}d^{-|V(\mathcal S)|}\le\frac1{k'!}\Big(\frac{n\ln L}{d}\Big)^{k'} .$$
A permutation with $c_L(\sigma)\ge k$ contains at least $\binom k{k'}$ sets $\mathcal S$. Therefore, with
$\binom k{k'}\ge(k/k')^{k'}$ and $k'!\ge(k'/e)^{k'}$,
$$\#\{\sigma: c_L(\sigma)\ge k\}\le\frac{1}{\binom k{k'}}\sum_{\mathcal S}\operatorname{per}A'_{\mathcal S}
\le(d!)^{n/d}\,\frac{e^{k'}}{\binom{k}{k'}k'!}\Big(\frac{n\ln L}{d}\Big)^{k'}\le(d!)^{n/d}\Big(\frac{e^2n\ln L}{dk}\Big)^{k'}.\qquad\blacksquare$$

*Remarks.* The gain over the naive estimate is the term $-(1-\varepsilon)(ds-\binom s2)/d$: removing $S$
lowers the remaining row sums, and this exactly cancels the factor $e^{s}$ between $(d/e)^{-s}$ and $d^{-s}$.
It requires $s\ll d$, which is why $k'\le d/L^2$ and why the lemma says nothing for small $d$ (where it is
false: a disjoint union of small regular tournaments). (1.1) was also checked numerically for all
$4\le d\le4000$.

## 2. Proposition 2: most of $W(n)$ has few short cycles

As in Proposition C, $W(n)$ is the number of $m$-tuples $(\sigma_1,\dots,\sigma_m)$ of permutations of $V$
whose arc sets are pairwise disjoint and whose union is a (regular) tournament, and
$$W(n)\ \ge\ RT(n)\,(m!)^n\,(n!/n^n)^m,\qquad \ln W(n)\ge\frac{n^2}{2}(\ln n-2)-O(n\ln n).\tag{2.1}$$

**Proposition 2.** Let $L\ge3$ and let $\kappa$ be an integer with
$$2L\sqrt n\,(1+\ln n)\ \le\ \kappa\ \le\ n/3,\qquad \kappa\ge 2L^2,\qquad \kappa\ge 4L(2+\ln n).\tag{2.2}$$
Put $K=\kappa n$. Then the number of tuples counted by $W(n)$ with $\sum_i c_L(\sigma_i)\ge K$ is at most
$W(n)/2$ (for $n\ge 5$).

*Proof.* For a tuple put $D_i=\mathcal T-\sigma_1-\dots-\sigma_{i-1}$, a $d_i$-regular oriented graph with
$d_i=m-i+1$, containing $\sigma_i$. Call step $i$ *bad* if $c_L(\sigma_i)\ge\kappa$. If
$\sum_ic_L(\sigma_i)\ge K$ then, since the non-bad steps contribute less than $m\kappa<K/2$ and each step at
most $n/3$, there are more than $\frac{3K}{2n}=\frac32\kappa$ bad steps; fewer than $\kappa/2$ of them have
$d_i<\kappa/2$ (the $d_i$ are distinct). So there is a set $B\subseteq[m]$, $|B|=\kappa$, of bad steps with
$d_i\ge\kappa/2$.

Fix $B$. Choosing $\mathcal T$, then $\sigma_1\subseteq D_1$, $\sigma_2\subseteq D_2,\dots$, the number of
tuples in which all steps of $B$ are bad is at most
$RT(n)\prod_{i\notin B}\max_D\operatorname{per}(D)\prod_{i\in B}\max_D\#\{\sigma\subseteq D:c_L(\sigma)\ge\kappa\}$,
the maxima over $d_i$-regular oriented graphs. For $i\notin B$ use B5: $\operatorname{per}(D)\le(d_i!)^{n/d_i}$.
For $i\in B$ use Lemma 1 with $d=d_i\ge\kappa/2$, $k=\kappa$, $k'=\lfloor\kappa/(2L^2)\rfloor$: the hypotheses
hold: $d\ge\kappa/2\ge 2L(2+\ln n)\ge2L(2+\ln d)$; $1\le k'\le d/L^2$ (by $\kappa\ge2L^2$ and $d\ge\kappa/2$); $k'\le k$. And
$\frac{e^2n\ln L}{d\kappa}\le\frac{2e^2n\ln L}{\kappa^2}\le\frac{e^2\ln L}{2L^2(1+\ln n)^2}\le e^{-1}$. So each
bad step contributes at most $(d_i!)^{n/d_i}e^{-k'}$, and summing over the at most $2^m$ sets $B$:
$$\#\{\text{tuples with }\textstyle\sum_ic_L\ge K\}\ \le\ 2^m\,RT(n)\prod_{d=1}^m(d!)^{n/d}\cdot
\exp\Big(-\kappa\Big\lfloor\frac{\kappa}{2L^2}\Big\rfloor\Big).$$
Compare with (2.1). Using $d!\le e\sqrt d\,(d/e)^d$ and $n!\ge(n/e)^n$,
$$\frac{\prod_{d\le m}(d!)^{n/d}}{(m!)^n(n!/n^n)^m}=\prod_{d=1}^m\Big[\frac{(d!)^{1/d}}{d\,(n!/n^n)^{1/n}}\Big]^n
\le\prod_{d=1}^m\big(e\sqrt d\big)^{n/d}\le\exp\Big(n\big(1+\tfrac12\ln m\big)(1+\ln m)\Big)\le e^{\,n(1+\ln n)^2}.$$
Finally $\kappa\lfloor\kappa/(2L^2)\rfloor\ge\frac{\kappa^2}{2L^2}-\kappa\ge2n(1+\ln n)^2-\kappa$, and
$m\ln2+\kappa+\ln2\le n(1+\ln n)^2$. Hence the count is at most $W(n)/2$. $\qquad\blacksquare$

*Remark.* The comparison uses only that the Brégman chain and the van der Waerden chain differ by
$e^{O(n\ln^2n)}$, while Lemma 1 gains $e^{-\Omega(\kappa/L^2)}$ at each of $\kappa$ steps. Nothing is claimed
about a single step or about steps of small degree.

## 3. Proposition 3: repairing a 2-factorization with few short cycles

An ordered 2-factorization $\mathcal F=(F_1,\dots,F_m)$ of $K_n$ is the same as a colouring
$\chi_0:E(K_n)\to[m]$ with all classes 2-factors. For $T\subseteq V$, $R=V\setminus T$, a colouring $\chi$ of
$E(K_R)$ by $[m]$ is *admissible* if every class is a linear forest on $R$ with at most $|T|$ components
(isolated vertices count). By B1 an admissible colouring is the restriction of some ordered Hamiltonian
decomposition of $K_n$.

**Proposition 3.** Let $p\in(0,1)$, $L\ge3$, $K\ge1$ and put
$$h=\Big\lceil\frac{(m-1)p^2}{6}\Big\rceil,\quad\theta=\Big\lfloor\frac h{25}\Big\rfloor,\quad
e_0=\Big\lceil\frac{np^2}{6}\Big\rceil,\quad\sigma=\Big\lfloor\frac{np^2}{20}\Big\rfloor,\quad
q=\Big\lfloor\frac{2K}{3\sigma}+\theta\Big\rfloor .$$
Assume
$$\theta\ge1,\quad\sigma\ge1,\quad e_0\ge\sigma+q+1,\quad pL\ge3\ln n,\quad (m-1)p^2\ge 72\ln n+72,\quad pn\ge 9.\tag{3.1}$$
Let $\mathcal F$ be an ordered 2-factorization of $K_n$ with fewer than $K$ cycles of length $\le L$ in
total. Then there are $T\subseteq V$ with $|T|\le 2pn+KL/\theta$ and an admissible colouring $\chi$ of
$K_R$, $R=V\setminus T$, such that $\chi$ and $\chi_0|_{E(K_R)}$ differ on at most $2K$ edges.

### 3.1 Choice of $T$

Let $T_0$ contain each vertex independently with probability $p$. Consider the events

* **(E1)** $|T_0|\le 2pn$. Fails with probability $\le e^{-pn/3}\le e^{-3}$.
* **(E2)** every cycle of every $F_j$ of length $>L$ meets $T_0$. A fixed such cycle is missed with
  probability $\le(1-p)^{L}\le e^{-pL}\le n^{-3}$; there are at most $mn/L<n^2$ of them. Fails with
  probability $<1/n$.
* **(E3)** for every $j$, the number $e_j(T_0)$ of edges of $F_j$ inside $T_0$ is at least $e_0$. $F_j$ contains a
  matching with $N\ge n/3$ edges (a cycle of length $\ell\ge 3$ contains $\lfloor\ell/2\rfloor\ge\ell/3$
  disjoint edges); the events "both ends in $T_0$" are independent with probability $p^2$ for the edges of a
  matching. So $e_j(T_0)\ge\mathrm{Bin}(N,p^2)$, which is $\le Np^2/2$ with probability $\le e^{-np^2/24}\le n^{-3}$.
  Fails with probability $<1/n^2$.
* **(E4)** every pair $u\ne v$ has at least $h$ *certified* colours (defined now). Let $j=\chi_0(uv)$ and
  $a\ne j$. Define a *certificate* $\{x_a,y_a\}$: if $u,v$ lie on different cycles of $F_a$, let $x_a$ be an
  $F_a$-neighbour of $u$ and $y_a$ an $F_a$-neighbour of $v$. If they lie on the same cycle $Z$, they are not
  adjacent on $Z$ (as $uv\notin F_a$), so $Z-\{u,v\}$ consists of two non-empty arcs $A_1,A_2$; let $x_a$ be
  the neighbour of $u$ in $A_1$ and $y_a$ the neighbour of $v$ in $A_2$. In both cases
  $x_a\ne y_a$, $x_a,y_a\notin\{u,v\}$. The colour $a$ is *certified* (for $uv$) if $x_a,y_a\in T_0$.
  A vertex $x$ lies in at most two certificates (as $x_a$ only for $a=\chi_0(ux)$, as $y_a$ only for
  $a=\chi_0(vx)$), so each certificate meets at most two others, and there are $N'\ge(m-1)/3$ pairwise
  disjoint certificates. Their indicators are independent with probability $p^2$, so the number of certified
  colours is $<N'p^2/2$ with probability $\le e^{-(m-1)p^2/24}\le n^{-3}e^{-3}$; a count $\ge N'p^2/2\ge(m-1)p^2/6$ is $\ge h$.
  Fails for some pair with probability $<1/n$.

By (3.1) the failure probabilities sum to less than $1$ (for $n\ge 5$). Fix $T_0$ satisfying (E1)–(E4).

**Property of certificates.** *If $T'\supseteq T_0$, $u,v\notin T'$ and $a$ is certified for $uv$, then in
$F_a[V\setminus T']$ both $u$ and $v$ have degree $\le1$ and they lie in different components.* Indeed each
has an $F_a$-neighbour in $T'$; if they are on different cycles they are in different components; if on the
same cycle $Z$, both arcs between them contain a vertex of $T'$.

By (E2) every cycle missing $T_0$ has length $\le L$, so there are fewer than $K$ of them and, with $k(u)$
the number of them through $u$, $\sum_uk(u)<KL$. Let $\mathrm{Hi}=\{u\notin T_0:k(u)>\theta\}$,
$|\mathrm{Hi}|<KL/\theta$, and
$$T=T_0\cup\mathrm{Hi},\qquad t=|T|\le 2pn+KL/\theta,\qquad R=V\setminus T,\quad r=n-t.$$
Let $\mathcal C_j$ be the set of cycles of $F_j$ inside $R$, $c_j=|\mathcal C_j|$, $\mathcal C=\bigcup_j\mathcal C_j$.
Then: $|\mathcal C|<K$; every vertex of $R$ lies on at most $\theta$ cycles of $\mathcal C$; cycles of
$\mathcal C_j$ are vertex-disjoint; $e_j:=e_j(T)\ge e_0$; and $F_j[R]$ consists of the cycles $\mathcal C_j$
and of paths (the pieces of the cycles meeting $T$), with exactly
$$|E(F_j[R])|=n-(2t-e_j)=r-t+e_j \tag{3.2}$$
edges ($F_j$ has $e_j$ edges inside $T$ and $2t-2e_j$ between $T$ and $R$).

### 3.2 Phase 1: chaining the cycles of each class (edges $X$, $S$, $\Lambda$)

Process the classes $j=1,\dots,m$ in order, maintaining a set $S$ of *stolen* edges (initially empty), with
$S_a=S\cap F_a$. A class $a$ is *saturated* when $|S_a|=\sigma$. An edge $f=vw$ of $K_R$, $a=\chi_0(f)$, is
*available* if (i) $a$ is not saturated, (ii) $f$ lies on no cycle of $\mathcal C$, (iii) $f\notin S$.

*Processing class $j$.* If $c_j\le q$, put $\Lambda_j=\emptyset$ and let $X_j$ consist of one arbitrary edge
from each cycle of $\mathcal C_j$. Otherwise build a chain: pick $C_1\in\mathcal C_j$ and an edge $u_1v_1$ of
it. Having $C_1,\dots,C_i$ with *entry* $u_i$ and *exit* $v_i$ adjacent on $C_i$: if more than $q$ cycles of
$\mathcal C_j$ are unchained, choose an available edge $v_iw$ with $w$ on an unchained cycle; call that cycle
$C_{i+1}$, $u_{i+1}=w$, $v_{i+1}$ a neighbour of $w$ on $C_{i+1}$; add $v_iu_{i+1}$ to $S$ and to
$\Lambda_j$. Stop when at most $q$ cycles are unchained. $X_j$ consists of the edges $u_iv_i$ of the chained
cycles and one arbitrary edge of each unchained cycle.

*The choice is always possible.* ⚠ At most $|S|/\sigma<K/\sigma$ classes are saturated, each with $\le2$
edges at $v_i$; at most $2\theta$ edges at $v_i$ lie on cycles of $\mathcal C$; every edge of $S$ at $v_i$ was
added when $v_i$ was the entry or the exit of a cycle of $\mathcal C$ through $v_i$ in the chain of its
class, one edge per such cycle, so there are at most $\theta$ of them. So fewer than
$2K/\sigma+3\theta$ edges at $v_i$ are unavailable, while more than $q$ unchained cycles have at least
$3(q+1)>2K/\sigma+3\theta$ vertices (as $q+1>\frac{2K}{3\sigma}+\theta$). All edges from $v_i$ to them are edges of
$K_R$ not in $F_j$ (different cycles of $F_j$), so $\chi_0(v_iw)\ne j$.

*Result of Phase 1.* $|\Lambda_j|\ge c_j-q-1$ in all cases, $|X_j|=c_j$, $|S_a|\le\sigma$ for all $a$,
$S=\bigsqcup_j\Lambda_j$, $|S|<K$, $X:=\bigsqcup_jX_j$ has $|X|<K$, $X\cap S=\emptyset$ by (ii), every
vertex is in at most $\theta$ edges of $X$ (they lie on distinct cycles of $\mathcal C$ through it). Put
$$F_j^{(1)}=F_j[R]-X_j-S_j+\Lambda_j .$$
*$F^{(1)}_j$ is a linear forest.* The edges of $S_j$ lie on paths of $F_j[R]$ (by (ii)), so removing them
leaves paths. Removing $u_iv_i$ from $C_i$ leaves a path from $u_i$ to $v_i$ spanning $V(C_i)$; the links
$v_iu_{i+1}$ join these into one path $u_1\dots v_1u_2\dots v_2\dots$; each unchained cycle minus an edge is
a path. All these are vertex-disjoint from each other and from the paths of $F_j[R]$. Moreover the links of
$\Lambda_j$ only touch vertices of cycles of $\mathcal C_j$.

### 3.3 Phase 2: re-homing the edges of $X$

For $e=uv\in X_j$ let $\mathrm{Hm}(e)$ be a set of exactly $h$ colours certified for $uv$ (they are $\ne j$).
For $a\in\mathrm{Hm}(e)$, by the property of certificates (with $T'=T$), $u,v$ have degree $\le1$ and lie in
different components of $F_a[R]$; they are not on cycles of $\mathcal C_a$, so no link of $\Lambda_a$ touches
them and their components in $F_a[R]$ are paths; $F^{(1)}_a$ restricted to the vertices of the paths of
$F_a[R]$ is a subgraph of $F_a[R]$. Hence:

> (H) for $a\in\mathrm{Hm}(e)$, $u$ and $v$ have degree $\le1$ in $F_a^{(1)}$ and lie in different components
> of $F^{(1)}_a$.

Say $e,e'\in X$ are *$a$-adjacent* if $a\in\mathrm{Hm}(e)\cap\mathrm{Hm}(e')$ and some component of
$F^{(1)}_a$ contains an end of $e$ and an end of $e'$.

**Claim.** There is $\varphi:X\to[m]$ with $\varphi(e)\in\mathrm{Hm}(e)$ and no $a$-adjacent pair
$e\ne e'$ with $\varphi(e)=\varphi(e')=a$.

*Proof.* Choose $\varphi(e)\in\mathrm{Hm}(e)$ independently and uniformly. For an $a$-adjacent pair let
$B(e,e',a)$ be the event $\varphi(e)=\varphi(e')=a$; $\Pr=h^{-2}$. Fix $e=uv$ and $a\in\mathrm{Hm}(e)$. If
$e'$ is $a$-adjacent to $e$, an end of $e'$ lies in the component of $u$ or of $v$ in $F^{(1)}_a$ and, by (H)
for $e'$, has degree $\le1$ there; a path has at most two such vertices, so there are at most $4$ candidates
for that end, each in at most $\theta$ edges of $X$. So $e$ is in at most $4\theta h$ events, and
$B(e,e',a)$ is mutually independent of all events involving neither $e$ nor $e'$, i.e. of all but at most
$8\theta h$ others. Since $h\ge25\theta$ and $\theta\ge1$: $e\,h^{-2}(8\theta h+1)\le 9e\theta/h<1$. Apply
B6. $\blacksquare$

Define the final colouring $\chi$ of $E(K_R)$: $\chi(f)=j$ for $f\in\Lambda_j$; $\chi(e)=\varphi(e)$ for
$e\in X$; $\chi=\chi_0$ otherwise. Its classes are $F'_a=F_a^{(1)}+\varphi^{-1}(a)$, and $\chi\ne\chi_0$ only
on $X\cup S$, fewer than $2K$ edges.

*$F'_a$ is a linear forest.* ⚠ By the Claim, the edges of $\varphi^{-1}(a)$ have their $2|\varphi^{-1}(a)|$
ends in pairwise distinct components of the linear forest $F^{(1)}_a$ (distinct for one edge by (H), for two
edges by the Claim), at vertices of degree $\le 1$. Adding them creates no vertex of degree $3$ and no
cycle: each new edge joins two paths at end vertices (or isolated vertices), and no path is used twice.

*$F'_a$ has at most $t$ components.* A linear forest on $R$ with $E$ edges has $r-E$ components. By (3.2),
$$r-|E(F'_a)|=(t-e_a)+|X_a|+|S_a|-|\Lambda_a|-|\varphi^{-1}(a)|\le t-e_0+c_a+\sigma-(c_a-q-1)\le t$$
by (3.1). So $\chi$ is admissible. $\qquad\blacksquare$ (Proposition 3)

*Where the slack comes from.* Hilton's condition leaves a slack of $e_a(T)\approx p^2n$ components in every
class (edges of $F_a$ inside $T$). Breaking a cycle costs one unit, a link refunds it, and a stolen edge
costs the donor one unit; a donor gives at most $\sigma<e_0$ edges. Classes with very many short cycles are
therefore no worse than the others. Vertices lying on too many short cycles are put into $T$.

## 4. Proof of Theorem C

**Parameters.** $p=n^{-1/10}(\ln n)^{3/5}$, $L=\lceil 3\ln n/p\rceil$,
$\kappa=\lceil 2L\sqrt n(1+\ln n)\rceil$, $K=\kappa n$, and $h,\theta,e_0,\sigma,q$ as in Proposition 3. As
$n\to\infty$:
$$np^2=n^{4/5}\ln^{6/5}n,\quad L\sim3n^{1/10}\ln^{2/5}n,\quad K\sim6n^{8/5}\ln^{7/5}n,\quad
\theta\sim\frac{np^2}{300},\quad\sigma\sim\frac{np^2}{20},\quad\frac K\sigma\sim120\,n^{4/5}\ln^{1/5}n=o(np^2).$$
So for $n\ge n_0$: (2.2) holds ($\kappa\approx 6n^{3/5}\ln^{7/5}n$, $L^2\approx 9n^{1/5}\ln^{4/5}n$); (3.1)
holds, since $\sigma+q+1\le np^2\big(\frac1{20}+\frac1{300}+o(1)\big)<\frac{np^2}{6}\le e_0$; and
$$t\le 2pn+\frac{KL}{\theta}\le(2+5400+o(1))\,n^{9/10}\ln^{3/5}n\le 6000\,n^{9/10}\ln^{3/5}n .$$

**Step 1.** By Proposition 2, at least $W(n)/2$ tuples have fewer than $K$ cycles of length $\le L$ in total.
Such a tuple also has at most $mn/L$ longer cycles, so its underlying ordered 2-factorization (forget the
orientations) arises from at most $2^{K+mn/L}$ tuples. Hence the set $\mathcal G$ of ordered 2-factorizations
of $K_n$ with fewer than $K$ cycles of length $\le L$ satisfies $|\mathcal G|\ge W(n)\,2^{-1-K-n^2/(2L)}$.

**Step 2.** For each $\mathcal F\in\mathcal G$ fix $(T,\chi)$ as in Proposition 3, and by B1 (with $s=|T|$,
$r=n-s$, $k=m$) fix an ordered Hamiltonian decomposition $\Xi(\mathcal F)$ of $K_n$ whose restriction to
$E(K_R)$ is $\chi$.

**Step 3 (multiplicity).** ⚠ Given $\Xi(\mathcal F)$ and $R$ (at most $2^n$ possibilities), $\chi$ is
determined. Given $R,\chi$: $\chi_0|_{E(K_R)}$ differs from $\chi$ on a set of fewer than $2K$ edges, so it
is one of at most $\big(1+\binom n2 m\big)^{2K}\le n^{6K}$ colourings; and $\mathcal F$ is determined by
$\chi_0|_{E(K_R)}$ and the colours of the at most $tn$ edges meeting $T$. So every ordered Hamiltonian
decomposition has at most $2^n\,n^{6K}\,m^{tn}$ preimages under $\Xi$, and
$$m!\,H(K_n)\ \ge\ \frac{|\mathcal G|}{2^n\,n^{6K}\,m^{tn}}\ \ge\ \frac{W(n)}{2^{\,1+n+K+n^2/(2L)}\;n^{\,6K+tn}} .$$

**Step 4.** Take logarithms and use (2.1):
$$\ln H(K_n)\ge\frac{n^2}{2}(\ln n-2)-O(n\ln n)-\Big(1+n+K+\frac{n^2}{2L}\Big)\ln2-(6K+tn)\ln n .$$
The dominant loss is $tn\ln n\le 6000\,n^{19/10}\ln^{8/5}n$; the others are
$O(n^{8/5}\ln^{12/5}n)$ and $O(n^{19/10}\ln^{-2/5}n)$. $\qquad\blacksquare$

## 5. Audit: what is used, what could be wrong, what is not done

* **Black boxes:** B1 (Hilton, in the Bahmanian–Rodger form), B2 and B4 (only through (2.1), i.e.
  Proposition C), B5, B6, Chernoff. Nothing else from the literature; in particular no Kühn–Osthus, no
  pseudorandomness, no Hamiltonicity of any intermediate object.
* **Points a referee should check first (⚠):**
  1. Lemma 1, inequality (1.2): the sign and size of the row-sum deficit $ds-\binom s2$ and the slope
     estimate (1.1). This is the only place where "oriented" is used.
  2. Proposition 2: the pigeonhole giving $\kappa$ bad steps of degree $\ge\kappa/2$, and that the
     step-by-step maximum is legitimate when only the steps in $B$ are restricted.
  3. §3.2: the count of unavailable edges at an exit vertex.
  4. §3.3: statement (H) and that distinct components suffice for a linear forest.
  5. Step 3: that $\mathcal F$ is recoverable from $(\Xi(\mathcal F),R,X\cup S,\chi_0|_{X\cup S},\chi_0|_{\text{edges at }T})$.
* **Not done:** explicit $n_0$ and optimal $C$; the exponent $19/10$ is what the present parameters give
  (balance of $pn^2\ln n$ against $K L n\ln n/\theta$ with $K\approx n^{3/2}L\ln n$), not a natural barrier.
  Improving Proposition 2 to $K=n^{1+o(1)}$ (the typical order should be $n\ln\ln n$) would give an error
  $n^{7/4+o(1)}$ by the same repair (balance $pn^2$ against $n/p^3$). The conjectured second-order term $-\tfrac34n\ln n$ is far out of reach
  of this method, because B1 is used with $|T|\gg\sqrt n$.
* **No numerical verification of Theorem C is possible** at accessible $n$ (the parameters are asymptotic).
  Sanity checks performed: B1 by brute force for $n=7$; inequality (1.1) for $d\le4000$.
