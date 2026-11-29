# Lemmas (statements with written proofs)

> **Status: unverified.** The proofs in this folder have not been formalized, checked by a second
> reader or refereed.

Notation: $n = 2m+1$ is odd, $N = n-1 = 2m$, $H(K_n)$ is the number of Hamiltonian
decompositions of the labelled complete graph $K_n$ (unordered sets of $m$ edge-disjoint
Hamiltonian cycles), $\mathrm{hc}(G)$ is the number of Hamiltonian cycles of $G$.

Everything in this file has a written proof. Heuristic steps and open statements live in
[`../conjectures`](../conjectures/README.md).

---

## Lemma 1 (fixing one cycle)

Let $C$ be a fixed Hamiltonian cycle of $K_n$ and $N_n$ the number of Hamiltonian
decompositions of $K_n - E(C)$. Then

$$H(K_n) = (n-2)!\,N_n .$$

In particular $(n-2)! \mid H(K_n)$.

**Proof.** Count pairs $(C', \mathcal D)$ with $\mathcal D$ a decomposition and $C' \in \mathcal D$.
Each decomposition has $m$ cycles, so there are $m\,H(K_n)$ pairs. $S_n$ acts transitively on
the $(n-1)!/2$ Hamiltonian cycles, so each cycle lies in exactly $N_n$ decompositions and there are
$\tfrac{(n-1)!}{2} N_n$ pairs. Hence $H(K_n) = \tfrac{(n-1)!}{2m} N_n = (n-2)!\,N_n$. $\blacksquare$

Values: $N_3, N_5, \dots, N_{11} = 1,\ 1,\ 8,\ 7944,\ 2\,495\,858\,432$.

## Lemma 2 (packing-ratio identity)

Let $D_k$ be the number of ordered $k$-tuples of pairwise edge-disjoint Hamiltonian cycles of
$K_n$ ($D_0 = 1$). Then

$$H(K_n) = \frac{D_m}{m!} = \frac{1}{m!}\prod_{k=1}^{m} \frac{D_k}{D_{k-1}},\qquad
\frac{D_k}{D_{k-1}} = \mathbb E\big[\mathrm{hc}\big(K_n - C_1 - \dots - C_{k-1}\big)\big],$$

the expectation being over a uniformly random ordered $(k-1)$-tuple of edge-disjoint Hamiltonian
cycles.

**Proof.** $m$ edge-disjoint Hamiltonian cycles use $mn = \binom n2$ edges, so $D_m = m!\,H(K_n)$.
Each $k$-tuple extends a unique $(k-1)$-tuple by one Hamiltonian cycle of the complement. $\blacksquare$

So any estimate of $H(K_n)$ is an estimate of the average number of Hamiltonian cycles in the
$(n-2k+1)$-regular graphs left over by random packings.

## Lemma 3 (explicit Brégman upper bound, with its second-order term)

$$H(K_n) \le B(n) := \frac{1}{m!}\prod_{k=1}^{m} \frac{\big((2k)!\big)^{n/(2k)}}{2},$$

and

$$\ln B(n) = \frac{n^2}{2}(\ln n - 2) + \frac{n}{8}\ln^2 n + \Big(\frac{\ln 2\pi}{4} - \frac12\Big) n\ln n + O(n).$$

**Proof.** Let $G$ be $r$-regular with adjacency matrix $A$. Each Hamiltonian cycle gives two
cyclic permutations $\sigma$ with $A_{i\sigma(i)} = 1$ for all $i$, so
$\mathrm{hc}(G) \le \tfrac12 \operatorname{per}(A) \le \tfrac12 (r!)^{n/r}$ by Brégman's theorem.
Removing a Hamiltonian cycle from an $r$-regular graph leaves an $(r-2)$-regular graph, so by
Lemma 2, $D_m \le \prod_{k=1}^m \tfrac12((2k)!)^{n/(2k)}$ (degrees $r = 2k$).

For the expansion use $\ln r! = r\ln r - r + \tfrac12\ln(2\pi r) + O(1/r)$:

$$\frac nr \ln r! = n\ln r - n + \frac{n}{2r}\ln(2\pi r) + O(n/r^2).$$

Summing over $r = 2k$, $k \le m$:
- $n\sum_k \ln(2k) = n\ln(2^m m!) = nm\ln N - nm + \tfrac n2 \ln(\pi N) + O(1)$;
- $\sum_k \tfrac{n}{4k}\ln(4\pi k) = \tfrac n8 \ln^2 m + \tfrac n4 \ln(4\pi)\ln m + O(n)$, since
  $\sum_{k\le m} \tfrac{\ln k}{k} = \tfrac12\ln^2 m + O(1)$;
- $-\ln m! - m\ln 2 = -\tfrac n2 \ln n + O(n)$.

With $nm = \tfrac{n(n-1)}2$, $\ln N = \ln n + O(1/n)$ and $\ln m = \ln n - \ln 2 + O(1/n)$ the terms
collect to the stated formula. (Checked numerically up to $n = 10^5$: the $O(n)$ remainder is
$\approx 1.575\,n$.) $\blacksquare$

This is Proposition 1.1 of Glebov–Luria–Sudakov with the error term made explicit: their
$((1+o(1))\,n/e^2)^{n^2/2}$ hides a factor $e^{\Theta(n\ln^2 n)}$.

A sharper bound, $\ln H(K_n) \le \tfrac{n^2}{2}(\ln n - 2) + O(n\ln n)$, is proved in
[`upper_bound.md`](upper_bound.md) by an entropy argument that replaces Brégman.

## Lemma 4 (closed form and expansion of the candidate $F$)

Put $G(d) = (d-1)\big(\tfrac{d-2}{d}\big)^{(d-2)/2}$ (with $G(2) = 1$) and

$$h(n,d) := \frac{(n-1)!}{2}\Big(\frac{e\,G(d)}{n-1}\Big)^{n},\qquad
F(n) := \frac{1}{m!}\prod_{k=1}^{m} h(n,2k).$$

Then

$$F(n) = \frac{\big((n-1)!\big)^{(3n-1)/2}\; e^{\,n(n-1)/2}}{(n-1)!!\;(n-1)^{\,n(n-1)}},\qquad (n-1)!! = 2^m m!,$$

and, as $n \to \infty$,

$$\ln F(n) = \frac{n^2}{2}(\ln n - 2) - \frac34 n\ln n + \Big(\frac32 + \frac34\ln 2\pi\Big) n + \frac14\ln n
 - \frac38 - \frac34\ln 2\pi + \frac12\ln 2 + O(1/n).$$

**Proof.** The product telescopes:

$$\prod_{k=1}^m G(2k) = \prod_{k=1}^m (2k-1)\cdot\prod_{k=1}^m \frac{(k-1)^{k-1}}{k^{k-1}}
 = (2m-1)!!\cdot\frac{(m-1)!}{m^{m-1}} = \frac{(2m)!}{2^m m!}\cdot\frac{m!}{m^m} = \frac{N!}{N^m}.$$

Therefore

$$F(n) = \frac{1}{m!}\Big(\frac{N!\,e^n}{2N^n}\Big)^m\Big(\frac{N!}{N^m}\Big)^n
 = \frac{(N!)^{m+n}\,e^{mn}}{m!\,2^m\,N^{2mn}},$$

which is the closed form because $m + n = \tfrac{3n-1}{2}$ and $2mn = n(n-1)$. In terms of $N$,
Stirling's formula gives

$$\ln F = \frac{N^2}{2}\ln N - N^2 + \frac N4 \ln N + \frac{3\ln 2\pi}{4} N + \frac12\ln 2 + \frac18 + O(1/N),$$

and substituting $N = n-1$ gives the expansion in $n$. (Checked numerically up to $n = 10^4$.) $\blacksquare$

## Corollary 5 (the candidate is compatible with the rigorous upper bound)

$$\ln B(n) - \ln F(n) = \frac n8\ln^2 n + \Big(\frac{\ln 2\pi}{4} + \frac14\Big) n\ln n + O(n) \to \infty .$$

So $H(K_n) \sim \kappa F(n)$ would not contradict Lemma 3, and it would show that the
Brégman chain overcounts by $e^{\Theta(n\ln^2 n)}$.

## Lemma 6 (why $h(n,d)$ is the right per-step guess at both ends)

1. *Sparse end.* In the pairing (configuration) model of $d$-regular multigraphs on $n$ vertices the
   expected number of Hamiltonian cycles is exactly
   $\tfrac{(n-1)!}{2}\,(d(d-1))^n\,\tfrac{M((d-2)n)}{M(dn)}$ with $M(2j) = \tfrac{(2j)!}{2^j j!}$, and
   this equals $\sqrt{\pi/2n}\;G(d)^n\,(1+O(1/n))$ for fixed $d$.
   Also $h(n,d) = e\sqrt{\pi/2n}\;G(d)^n\,(1+O(1/n))$.
2. *Dense end.* $h(n,n-1) = \tfrac{(n-1)!}{2}\,(1 + O(1/n))$, the exact number of Hamiltonian cycles of
   $K_n$, and for $d = \lambda (n-1)$ with $\lambda$ fixed,
   $h(n,d) = \tfrac{(n-1)!}{2}\lambda^n\,(1+O(1/n))$.

**Proof.** (1) A Hamiltonian cycle chooses an ordered pair of points at every vertex,
$(d(d-1))^n$ ways, and the other $(d-2)n$ points are matched arbitrarily. With
$M(2j) = \sqrt2\,(2j/e)^j(1+O(1/j))$ and $\tfrac{(n-1)!}{2} = \sqrt{\pi/2n}\,(n/e)^n(1+O(1/n))$ the product
is $\sqrt{\pi/2n}\,\big[(d-1)\,d\,(d-2)^{(d-2)/2} d^{-d/2}\big]^n = \sqrt{\pi/2n}\,G(d)^n$. For $h$, use
$\tfrac{(n-1)!}{2}\big(\tfrac{e}{n-1}\big)^n = e\sqrt{\pi/2n}\,(1+O(1/n))$.

(2) $\ln\big(e\,G(d)/d\big) = 1 + \ln(1-\tfrac1d) + \tfrac{d-2}{2}\ln(1-\tfrac2d) = \tfrac{1}{6d^2} + O(d^{-3})$,
so $\big(e\,G(d)/(n-1)\big)^n = \lambda^n \exp\big(\tfrac{n}{6d^2} + O(n/d^3)\big)$, and $n/d^2 = O(1/n)$ when
$d = \Theta(n)$. $\blacksquare$

The extra factor $e$ in (1) is the standard correction from conditioning the pairing model on
being a simple graph (see [`../research/heuristic.md`](../research/heuristic.md)); (2) agrees with
McKay's theorem that a dense random $d$-regular graph has
$\tfrac{(n-1)!}{2}\lambda^n(1+o(1))$ Hamiltonian cycles in expectation.
