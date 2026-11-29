# Heuristic derivation of the candidate formula

Goal: guess $H(K_n)$ to within a constant factor. Everything here is heuristic; the exact
algebra is proved in [`../lemmas`](../lemmas/README.md).

## Step 1: reduce to counting Hamiltonian cycles in leftovers

By Lemma 2,

$$H(K_n) = \frac{1}{m!}\prod_{k=1}^{m} \mathbb E\,\mathrm{hc}(G_{k-1}),$$

where $G_{k-1} = K_n - C_1 - \dots - C_{k-1}$ is the leftover of a uniform random ordered packing of
$k-1$ Hamiltonian cycles. $G_{k-1}$ is $d$-regular with $d = n + 1 - 2k$, so $d$ runs over
$n-1, n-3, \dots, 2$.

## Step 2: pretend the leftover is a uniform random $d$-regular graph

For a uniform random $d$-regular graph on $n$ vertices the expected number of Hamiltonian
cycles is known in two regimes:

- fixed $d \ge 3$: $\ e\sqrt{\pi/2n}\;G(d)^n$, with $G(d) = (d-1)\big(\tfrac{d-2}{d}\big)^{(d-2)/2}$;
- $d = \lambda(n-1)$: $\ \tfrac{(n-1)!}{2}\lambda^n$.

The single expression

$$h(n,d) = \frac{(n-1)!}{2}\Big(\frac{e\,G(d)}{n-1}\Big)^n$$

matches both to relative error $O(1/n)$ (Lemma 6), and equals $\tfrac{(n-1)!}{2}(1 + O(1/n))$ at
$d = n-1$. We use it for every $d$.

Where the pieces come from: in the pairing model a Hamiltonian cycle uses 2 of the $d$ points at
each vertex and the rest is a random pairing, giving $\sqrt{\pi/2n}\,G(d)^n$. Conditioning on a
simple graph multiplies the expectation by $e$: forbidding loops and double edges is less
restrictive once $n$ of the pairs are known to form a cycle. For large $d$,
$e\,G(d)/d = 1 + \tfrac{1}{6d^2} + \dots$, so $G(d)$ is just a refined version of "each of the $n$ edges
is present with probability $d/(n-1)$".

## Step 3: multiply

$$F(n) = \frac{1}{m!}\prod_{k=1}^m h(n,2k) = \frac{\big((n-1)!\big)^{(3n-1)/2}\,e^{\,n(n-1)/2}}{(n-1)!!\,(n-1)^{\,n(n-1)}}$$

because $\prod_k G(2k)$ telescopes to $(n-1)!/(n-1)^m$ (Lemma 4).

## Step 4: read off the expansion

$$\ln F(n) = \frac{n^2}{2}(\ln n - 2) - \frac34 n\ln n + \Big(\frac32 + \frac34\ln 2\pi\Big)n + \frac14\ln n + O(1).$$

Where each term comes from:

| Term | Origin |
|---|---|
| $\tfrac{n^2}{2}\ln n$ | $m$ cycles, each with $\approx n\ln n$ of entropy |
| $-n^2$ | $-\tfrac{n^2}{2}$ from $(n-1)! \approx (n/e)^n$, and $-\tfrac{n^2}{2}$ from $\prod_d (d/n)^n$ (edge-disjointness) |
| $-\tfrac34 n\ln n$ | $-1$: the exponent is $\tfrac{n(n-1)}{2}$, not $\tfrac{n^2}{2}$; $+\tfrac14$: the $\sqrt{2\pi n}$ factor of $(n-1)!$ in each of $m$ steps; $-\tfrac12$: the $1/m!$; $+\tfrac12$: the $\sqrt{2\pi n}$ factor in $\prod_d G(d)^n = ((n-1)!/(n-1)^m)^n$ |
| $\tfrac14\ln n$, constant | Stirling corrections |

## What can go wrong

1. *The leftover is not uniform random regular.* For most of the range this should cost
   $1 + O(1/n)$ per step, hence $e^{O(1)}$ in total. That is Conjecture E.
2. *The sparse end.* For $d = O(1)$ the number of Hamiltonian cycles is not concentrated, and the
   last leftover must itself be a Hamiltonian cycle. These steps contribute a constant factor
   that the heuristic does not predict. Numerically the total correction is
   $\kappa \approx 0.50$.
3. *Uniformity in $d$.* $h(n,d)$ is proved to match random regular graphs only for fixed $d$ and for
   $d = \Theta(n)$. An error of $e^{o(1)}$ per step in the middle range could still add up to
   $e^{o(n)}$.

So the safe reading is: the $-\tfrac34 n\ln n$ term is robust (it comes from Stirling factors and
$1/m!$, not from fine structure), the linear coefficient is very likely right, and the constant
$\kappa$ is empirical.

## Comparison with the naive "independent cycles" guess

Taking $m$ independent uniform Hamiltonian cycles and asking that each edge is covered once gives
$L(n) = \tfrac{1}{m!}\big(\tfrac{(n-1)!}{2}\big)^m \big(\tfrac{m!}{m^m}\big)^n$. It has the same
$\tfrac{n^2}{2}(\ln n - 2)$ leading term but $\ln H - \ln L$ grows linearly in $n$
(about $0.35\,n$), so it misses the linear term. $F$ does not.
