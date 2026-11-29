# The constant in $H(K_n)\sim\kappa\,F(n)$

Notation as in the rest of the folder: $n=2m+1$ odd, $N=n-1$,
$G(d)=(d-1)\big(\tfrac{d-2}{d}\big)^{(d-2)/2}$, $h(n,d)=\tfrac{(n-1)!}{2}\big(\tfrac{e\,G(d)}{n-1}\big)^n$,
$F(n)=\tfrac1{m!}\prod_{k=1}^m h(n,2k)$, and $D_k$ = number of ordered $k$-tuples of pairwise
edge-disjoint Hamiltonian cycles of $K_n$, so $H(K_n)=D_m/m!$. Write
$a_d = D_k/D_{k-1}$ with $d=n+1-2k$: the average number of Hamiltonian cycles in the $d$-regular
leftover of a uniform random packing (Lemma 2). $R(n,d)$ is the number of labelled $d$-regular
graphs on $n$ vertices.

## 0. Result

**Proposed formula.**

$$\boxed{\;H(K_n)\;\sim\;\frac{e^{-1/3}}{\sqrt2}\,F(n)
 \;=\;\frac{\big((n-1)!\big)^{(3n-1)/2}\,e^{\,n(n-1)/2-1/3}}{\sqrt2\,(n-1)!!\,(n-1)^{\,n(n-1)}}\;},
\qquad \kappa=\frac{e^{-1/3}}{\sqrt2}=0.50666\ldots$$

Equivalently the constant term of $\ln H(K_n)$ in Conjecture C is
$c=-\tfrac{17}{24}-\tfrac34\ln 2\pi$.

The constant is a product of two factors with different origins:

$$\kappa=\underbrace{\frac{e^{-1/4}}{\sqrt2}}_{0.5507:\ \text{last step}}\cdot\underbrace{e^{-1/12}}_{0.9200:\ \text{all other steps}} .$$

| Piece | Statement | Status |
|---|---|---|
| Theorem 1 | $D_m = D_j\,D_{m-j}\,\Theta_j/R(n,2j)$, with $\Theta_j$ an explicit correlation ratio | proved (double counting) |
| Theorem 2 | $F$ telescopes to the McKay–Wormald formula: $\prod_{k\le j}h(n,n+1-2k)\big/\prod_{k\le j}h(n,2k)=\binom{n-1}{2j}^n\big(\lambda^\lambda(1-\lambda)^{1-\lambda}\big)^{\binom n2}$ exactly | proved (algebra) |
| Corollary 3 | $H/F=\rho_j\,\rho_{m-j}\,\Theta_j\cdot\tfrac{1+o(1)}{\sqrt2e^{1/4}}$ for every $j$ | proved, using the regular-graph enumeration theorem |
| Corollary 4 | $H(K_n)=\tfrac1{m!}D_{m-1}\,p_n\,\Theta_1$, $p_n=\tfrac{(n-1)!/2}{R(n,2)}\sim\tfrac{e^{-1/4}}{\sqrt2}h(n,2)$ | proved |
| Hypothesis $\Theta$ | $\Theta_1\to1$ | heuristic; numerically $\lvert\ln\Theta_1\rvert\le0.003$ for $11\le n\le 17$ |
| Hypothesis U | $a_d=h(n,d)\big(1-\tfrac1{6n}+o(\tfrac1n)\big)$ uniformly for $4\le d\le n-1$ | exact for $d=n-1$; exact formula + numerics for $d=n-3$; Monte Carlo for the rest |
| $\kappa=e^{-1/3}/\sqrt2$ | follows from Corollary 4 + Hypotheses $\Theta$ and U | conjecture |

Match with data: the two factors are measured separately in §5 and agree with
$-\tfrac14-\tfrac12\ln2=-0.5966$ (measured $-0.596\pm0.001$) and with $-\tfrac1{12}-\tfrac{0.14}{n}$
(the product $n(\ln\rho_{m-1}+\tfrac1{12})$ is constant, $-0.14$, for $11\le n\le 17$). The total is
$\ln(H/F)\approx-0.680-0.14/n$, which is why $H/F\approx0.503$ at $n\approx20$ and not yet $0.507$.
The value $\kappa=\tfrac12$ (Conjecture D) is not supported: it would need the dense factor to
converge to $e^{-0.0966}$, and the measured value has already passed it ($-0.0916$ at $n=17$).

## 1. Two exact identities

### Theorem 1 (complement factorisation)

For a $2j$-regular graph $G$ on $[n]$ let $\alpha(G)$ be the number of ordered Hamiltonian
decompositions of $G$ ($j$ cycles) and $\beta(G)$ the number of ordered Hamiltonian
decompositions of the complement $\overline G$ ($m-j$ cycles). Let $\mathbb E$ be the average
over the uniform distribution on the $R(n,2j)$ labelled $2j$-regular graphs. Then for
$1\le j\le m-1$

$$D_m=\frac{D_j\,D_{m-j}}{R(n,2j)}\;\Theta_j,\qquad
\Theta_j:=\frac{\mathbb E[\alpha\beta]}{\mathbb E[\alpha]\,\mathbb E[\beta]} .$$

**Proof.** Send an ordered decomposition $(C_1,\dots,C_m)$ to $G=C_{m-j+1}\cup\dots\cup C_m$
together with the decompositions $(C_1,\dots,C_{m-j})$ of $\overline G$ and $(C_{m-j+1},\dots,C_m)$ of
$G$. This is a bijection, so $\sum_G\alpha(G)\beta(G)=D_m$. Also $\sum_G\alpha(G)=D_j$ and
$\sum_G\beta(G)=D_{m-j}$, because an ordered tuple of edge-disjoint cycles is an ordered
decomposition of its union. Divide by $R(n,2j)$. $\blacksquare$

$\Theta_j=1$ exactly when "number of decompositions of $G$" and "number of decompositions of
$\overline G$" are uncorrelated over uniform regular $G$.

### Theorem 2 ($F$ is the Hamiltonian refinement of the McKay–Wormald formula)

Put $\Psi(j)=\prod_{k=1}^{j}h(n,n+1-2k)$ (the $j$ densest steps) and
$\Phi(j)=\prod_{k=1}^{j}h(n,2k)$ (the $j$ sparsest steps). With $d=2j$ and $\lambda=d/(n-1)$,

$$\frac{\Psi(j)}{\Phi(j)}=\binom{n-1}{d}^{\!n}\Big(\lambda^{\lambda}(1-\lambda)^{1-\lambda}\Big)^{\binom n2}\qquad\text{exactly.}$$

**Proof.** $h(n,d)=c_n\,G(d)^n$ with $c_n$ independent of $d$, and by the telescoping in Lemma 4,
$\prod_{k\le j}G(2k)=g(2j)$ with $g(d):=d!/d^{d/2}$. Hence $\prod_{k\le j}G(n+1-2k)=g(N)/g(N-d)$ and

$$\frac{\Psi(j)}{\Phi(j)}=\Big(\frac{g(N)}{g(d)\,g(N-d)}\Big)^{n}
=\Big(\binom Nd\,\frac{d^{d/2}(N-d)^{(N-d)/2}}{N^{N/2}}\Big)^{n}
=\binom Nd^{\!n}\Big(\lambda^\lambda(1-\lambda)^{1-\lambda}\Big)^{nN/2}.\ \blacksquare$$

The right side is the McKay–Wormald expression. The enumeration theorem for regular graphs
(McKay–Wormald 1990 for dense, 1991 for $d=o(\sqrt n)$, Liebenau–Wormald 2017 for the gap) says

$$R(n,d)=\big(\sqrt2\,e^{1/4}+o(1)\big)\binom{n-1}{d}^{\!n}\Big(\lambda^{\lambda}(1-\lambda)^{1-\lambda}\Big)^{\binom n2}
\qquad\text{uniformly in }1\le d\le n-2 .$$

So $R(n,2j)=(\sqrt2e^{1/4}+o(1))\,\Psi(j)/\Phi(j)$: the per-step guess $h$ reproduces the number
of regular graphs of every degree, up to the universal constant $\sqrt2e^{1/4}$. That constant is
where $\kappa$ comes from.

### Corollary 3

Let $\rho_k:=D_k/\Psi(k)$, the accumulated error of the heuristic after the $k$ densest steps.
Then $\rho_m=D_m/\Psi(m)=H(K_n)/F(n)$, and since $\Psi(m)=\Psi(m-j)\Phi(j)$, Theorems 1 and 2 give

$$\frac{H(K_n)}{F(n)}=\rho_j\;\rho_{m-j}\;\Theta_j\;\frac{1+o(1)}{\sqrt2\,e^{1/4}}\qquad(1\le j\le m-1).$$

Dividing the identities for $j$ and $j-1$ gives a reflection formula between the sparse step of
degree $2j$ and the dense step of degree $n+1-2j$:

$$a_{2j}=\frac{R(n,2j-2)}{R(n,2j)}\;a_{\,n+1-2j}\;\frac{\Theta_j}{\Theta_{j-1}} .$$

### Corollary 4 (the last step)

For $j=1$: $\alpha(G)=1$ if the 2-regular graph $G$ is a Hamiltonian cycle and $0$ otherwise,
$D_1=\tfrac{(n-1)!}{2}$, and

$$H(K_n)=\frac{D_{m-1}}{m!}\;p_n\;\Theta_1,\qquad
p_n=\frac{(n-1)!/2}{R(n,2)},\qquad
\Theta_1=\frac{\Pr[\text{leftover 2-factor of a uniform }(m-1)\text{-packing is Hamiltonian}]}{\Pr[\text{uniform 2-regular graph is Hamiltonian}]} .$$

## 2. The factor $e^{-1/4}/\sqrt2$: the last step is a probability, not a count

The last step of the product in Lemma 2 is $a_2=\Pr[\text{leftover 2-factor is a Hamiltonian cycle}]$.
The heuristic used $h(n,2)$ for it, i.e. the fixed-degree formula
$e\sqrt{\pi/2n}\,G(d)^n$ at $d=2$. That formula is valid for $d\ge3$ only. At $d=2$ the truth for a
uniform 2-regular graph is different:

**Lemma.** $p_n\sim \dfrac{e^{3/4}\sqrt\pi}{2\sqrt n}$, $\ h(n,2)\sim e\sqrt{\dfrac{\pi}{2n}}$, hence
$\dfrac{p_n}{h(n,2)}\to\dfrac{e^{-1/4}}{\sqrt2}=0.5507$.

**Proof.** 2-regular graphs are sets of cycles of length $\ge3$, with exponential generating
function $\exp\big(\sum_{i\ge3}\tfrac{x^i}{2i}\big)=e^{-x/2-x^2/4}(1-x)^{-1/2}$. Singularity analysis at
$x=1$ gives $R(n,2)\sim e^{-3/4}\,n!/\sqrt{\pi n}$, so $p_n=\tfrac{n!}{2n}\big/R(n,2)\sim\tfrac{e^{3/4}\sqrt{\pi}}{2\sqrt n}$.
Stirling gives $h(n,2)=\tfrac{(n-1)!}{2}\big(\tfrac{e}{n-1}\big)^n\sim e\sqrt{\pi/2n}$. $\blacksquare$

(Reason for the mismatch: for $d\ge3$ the factor $e$ comes from conditioning the pairing model
on being simple, and the $\sqrt{\pi/2n}$ from $M((d-2)n)/M(dn)$. At $d=2$ a 2-regular multigraph
that contains a Hamiltonian cycle is that cycle, so neither computation applies; the count of
2-regular graphs has its own constant $e^{-3/4}/\sqrt{\pi n}$ from the $(1-x)^{-1/2}$ singularity.)

This is the same constant as in Theorem 2, as it must be: Theorem 2 at $j=1$ reads
$R(n,2)\sim\sqrt2e^{1/4}\,h(n,n-1)/h(n,2)$ and $h(n,n-1)\sim\tfrac{(n-1)!}{2}$.

So, rigorously, $H(K_n)/F(n)=\rho_{m-1}\cdot\Theta_1\cdot\dfrac{e^{-1/4}}{\sqrt2}\,(1+o(1))$. What is left is
(i) $\Theta_1$: is the leftover 2-factor of a random packing Hamiltonian as often as a uniform
2-factor; (ii) $\rho_{m-1}$: the accumulated error of $h$ over the steps of degree $d\ge4$.

## 3. Hypothesis $\Theta$: $\Theta_1\to1$

*Heuristic.* A 2-factor $L$ appears as leftover with probability proportional to $\beta(L)$, the
number of decompositions of $K_n-L$. Hypothesis $\Theta$ says $\beta(L)$ is asymptotically
uncorrelated with "$L$ is one cycle". Local evidence: in a uniform decomposition, the colours
of the edges at a vertex are a uniform arrangement of $m$ colours, two edges each. Following a
closed walk of length $i$ in $K_n$ ($\approx n^i/2i$ of them), the next edge has the same colour as
the previous one with probability $\approx1/n$. So the expected number of $i$-cycles inside one
given colour class, if that class were not forced to be Hamiltonian, is $\tfrac1{2i}$, the same as
in a uniform 2-regular graph, for every fixed $i$. So conditioning on being a colour class of a decomposition does not tilt
the short-cycle statistics, which are the statistics that control Hamiltonicity counts in the
small-subgraph-conditioning method (Robinson–Wormald, Janson). This is a plausibility argument
only: for $j=1$ cycles of length comparable to $n$ also matter.

*Numerics* (§5): $\ln\Theta_1=-0.003,-0.002,-0.001,-0.001$ for $n=11,13,15,17$, and
$\ln\Theta_2$ about twice that. Both are consistent with $O(1/n^2)$ or $O(1/n)$ decay to $0$.

## 4. Hypothesis U: every step of degree $d\ge4$ loses $1/(6n)$

**Step 1 (exact).** $a_{n-1}=\tfrac{(n-1)!}{2}$ and, with $d=n-1$,
$\ln\frac{e\,G(d)}{d}=\tfrac1{6d^2}+\tfrac1{3d^3}+\tfrac{11}{20d^4}+\dots$, so

$$\ln\frac{a_{n-1}}{h(n,n-1)}=-n\ln\frac{e\,G(n-1)}{n-1}=-\frac1{6n}-\frac{2}{3n^2}+O(n^{-3}).$$

**Step 2 (exact formula).** $a_{n-3}$ is the number of Hamiltonian cycles of $K_n$ edge-disjoint
from a fixed one. Inclusion–exclusion over the set $S$ of shared edges ($s$ edges forming $p$
paths; there are $\tfrac np\binom{s-1}{p-1}\binom{n-s-1}{p-1}$ such $S$, and $2^{p-1}(n-s-1)!$ cycles
through each) gives

$$\frac{a_{n-3}}{(n-1)!/2}=1+\sum_{s=1}^{n-1}(-1)^s\sum_{p\ge1}\frac np\binom{s-1}{p-1}\binom{n-s-1}{p-1}\,\frac{2^{p}\,(n-s-1)!}{(n-1)!}+\frac{2(-1)^n}{(n-1)!}
= e^{-2}\Big(1-\frac4n+O(n^{-2})\Big).$$

The expansion was read off from the exact formula ($n(e^2P-1)=-3.9824,-3.9957,-3.9989,-3.99974,-3.99993$
at $n=21,41,81,161,321$); it is not proved here. On the other side
$\big(\tfrac{eG(n-3)}{n-1}\big)^n=e^{-2}\big(1-\tfrac4n+\tfrac1{6n}+O(n^{-2})\big)$. Hence

$$\ln\frac{a_{n-3}}{h(n,n-3)}=-\frac1{6n}+O(n^{-2}).$$

**All fixed $k$.** Write $P_k=D_k/(\tfrac{(n-1)!}2)^k$, the probability that $k$ independent
uniform Hamiltonian cycles are pairwise disjoint. The numbers of common edges $I_{ab}$ of
different pairs are pairwise independent (given $C_b$, $I_{ab}$ and $I_{bc}$ are independent and
their laws do not depend on $C_b$), so the cluster expansion starts at triangles:
$\ln P_k=\binom k2\ln P_2+\binom k3\tau_3+\dots$ with $\tau_3=O(1/n)$. Matching the coefficient of
$k^2/n$ in the step $\ln(P_k/P_{k-1})$ with $n\ln\lambda$ (which carries the proved exponential
order) forces $\tau_3=-\tfrac4n+O(n^{-2})$, and then with $\ln P_2=-2-\tfrac4n$ the step is
$-2(k-1)-\tfrac{2k(k-1)}{n}+O(n^{-2})$, i.e. again $\ln\frac{a_d}{h(n,d)}=-\tfrac1{6n}$ for every fixed $k$
(assuming the 4-cluster term is $O(n^{-2})$). This paragraph is a consistency argument, not a proof; the measured third and later steps agree with it (§5).

**Sparse end.** By the reflection formula of Corollary 3 and smoothness of the $1/n$ term in the
enumeration theorem, $\ln\frac{a_{2j}}{h(n,2j)}=\ln\frac{a_{n+1-2j}}{h(n,n+1-2j)}+\ln\frac{\Theta_j}{\Theta_{j-1}}+O(n^{-2})$:
the loss at degree $2j$ equals the loss at degree $n+1-2j$ whenever $\Theta_j/\Theta_{j-1}=1+o(1/n)$.
So $-\tfrac1{6n}$ holds at both ends of the degree range.

**Hypothesis U.** $\ln\dfrac{a_d}{h(n,d)}=-\dfrac{1}{6n}\,(1+o(1))$ uniformly in $4\le d\le n-1$. Equivalently,

$$a_d\approx\frac{(n-1)!}{2}\Big(\frac{G(d)}{G(n-1)}\Big)^{n}:$$

the number of Hamiltonian cycles of the leftover is $G(d)^n$ times a prefactor that does not
depend on $d$, and the prefactor is fixed by $K_n$ itself. (The pairing model has the same
feature: there $\mathbb E\,\mathrm{hc}=\tfrac{(n-1)!}{2}\big(\tfrac{eG(d)}{n}\big)^n\big(1+O(\tfrac1{nd^2})\big)$ by Lemma 6 and Stirling, a
$d$-independent prefactor to relative error $o(1/n)$.)

Summing over the $m-1$ steps with $d\ge4$: $\ln\rho_{m-1}\to-\tfrac{m-1}{6n}\to-\tfrac1{12}$.

What is *not* derived: the $1/n$ coefficient for $d=\lambda n$ with $0<\lambda<1$. It depends on all
orders of the cluster expansion. The measured per-step losses (§5) are flat in $d$ and their
sum extrapolates to $-\tfrac1{12}$.

## 5. Numerical check of each factor

Same sequential sampler as `research/code/hamdec.cpp`, but recording the prefix products: the
mean of the product of the first $k-1$ counts is an unbiased estimate of $D_k/D_1$ for every $k$.
(The table in `research/numerics.md` shows means of logarithms, which are biased; that is where
the "$e^{-0.64}$ for the last two steps" came from. The unbiased split is $-0.596$ for the last
step and an ordinary $-0.2/n$ for the step $d=4$.)

| $n$ | samples | $\ln\rho_{m-1}$ (dense steps $d\ge4$) | $n\,(\ln\rho_{m-1}+\tfrac1{12})$ | last step $\ln\frac{a_2}{h(n,2)}$ | $\ln\Theta_1$ | $\ln\Theta_2$ | $\ln\frac{H}{F}$ | s.e. |
|---|---|---|---|---|---|---|---|---|
| 9 | 200000 | $-0.0965$ | $-0.118$ | $-0.5875$ | $+0.0070$ | $+0.0042$ | $-0.6840$ | 0.0004 |
| 11 | 400000 | $-0.0961$ | $-0.140$ | $-0.5975$ | $-0.0029$ | $-0.0067$ | $-0.6935$ | 0.0003 |
| 13 | 400000 | $-0.0941$ | $-0.140$ | $-0.5963$ | $-0.0017$ | $-0.0045$ | $-0.6904$ | 0.0003 |
| 15 | 200000 | $-0.0923$ | $-0.135$ | $-0.5956$ | $-0.0009$ | $-0.0028$ | $-0.6879$ | 0.0005 |
| 17 | 100000 | $-0.0916$ | $-0.141$ | $-0.5960$ | $-0.0012$ | $-0.0028$ | $-0.6876$ | 0.0007 |

Standard errors are those of $\ln(H/F)$; $n=9,11$ agree with the exact values ($-0.6840$, $-0.6934$).
$\Theta_2$ uses the exact $R(n,4)$.

Per-step losses $-n\ln\frac{a_d}{h(n,d)}$ for $d=n-1,n-3,\dots,4$ (Hypothesis U predicts
$\tfrac16=0.167$ in the limit; the first entry is exactly $\tfrac16+\tfrac2{3n}+\dots$):

| $n$ | $d=n-1,\dots,4$ |
|---|---|
| 11 | 0.250, 0.269, 0.279, 0.259 |
| 13 | 0.233, 0.244, 0.253, 0.256, 0.238 |
| 15 | 0.222, 0.229, 0.235, 0.239, 0.239, 0.220 |
| 17 | 0.214, 0.219, 0.224, 0.227, 0.231, 0.231, 0.211 |

The losses are flat in $d$ and decrease with $n$ like $\tfrac16+\tfrac{c}{n}$, $c\approx0.7$–$1$.

**Comparison of constants with all data** ($\ln(H/F)$; exact for $n\le11$, Monte Carlo of
`research/numerics.md` for $n\ge13$):

| $n$ | 5 | 7 | 9 | 11 | 13 | 15 | 17 | 19 | 21 | 23 |
|---|---|---|---|---|---|---|---|---|---|---|
| observed $H/F$ | 0.5224 | 0.4491 | 0.5046 | 0.4999 | 0.5010 | 0.5037 | 0.5028 | 0.5029 | 0.5024 | 0.5033 |
| $\kappa\,e^{-0.14/n}$, $\kappa=e^{-1/3}/\sqrt2$ | 0.493 | 0.497 | 0.4988 | 0.5003 | 0.5012 | 0.5020 | 0.5025 | 0.5029 | 0.5033 | 0.5036 |

The $-0.14/n$ is fitted (one parameter, from the first table), the limit is not. For $n\ge11$ the
prediction is within $0.002$ of the observed ratio at every $n$. $n\le9$ is too small for a one-term correction. A constant $\kappa=\tfrac12$ fits $11\le n\le 23$ about as well
on the totals alone; what separates the two is the split: the last-step factor is pinned at
$-0.5966$ by Corollary 4, and the dense factor $\ln\rho_{m-1}=-0.0961,-0.0941,-0.0923,-0.0916$ is
moving up through $-0.0966$ (needed for $\tfrac12$) towards $-\tfrac1{12}=-0.0833$.

## 6. What would make this a theorem

1. $\Theta_1\to1$: the leftover 2-factor of a uniform near-complete packing is Hamiltonian with
   probability $(1+o(1))\,p_n$. This is a statement about one colour class of a random
   decomposition and is the analogue of what is open for Latin squares and 1-factorizations.
2. Hypothesis U, i.e. $D_{m-1}$ to within a factor $1+o(1)$. Even the exponential order of each
   $a_d$ is known only to $e^{o(n)}$ (Glebov–Luria–Sudakov, Ferber–Long–Sudakov), so this is far
   out of reach; for comparison, in the 1-factorization and Latin-square problems the analogous
   constant is also not known.
3. Provable now and worth writing out: the $-\tfrac4n$ term of $P_2$ (Step 2) and the triangle
   cumulant $\tau_3$, which would make Hypothesis U a theorem for every fixed $k$.

## References

- B. D. McKay, N. C. Wormald, *Asymptotic enumeration by degree sequence of graphs of high degree*, European J. Combin. 11 (1990); *…with degrees $o(n^{1/2})$*, Combinatorica 11 (1991).
- A. Liebenau, N. Wormald, *Asymptotic enumeration of graphs by degree sequence, and the degree sequence of a random graph*, arXiv:1702.08373.
- R. W. Robinson, N. C. Wormald, *Almost all regular graphs are Hamiltonian*, Random Structures Algorithms 5 (1994); S. Janson, *Random regular graphs: asymptotic distributions and contiguity*, Combin. Probab. Comput. 4 (1995).
- R. Glebov, Z. Luria, B. Sudakov, *The number of Hamiltonian decompositions of regular graphs*, arXiv:1512.07655.
