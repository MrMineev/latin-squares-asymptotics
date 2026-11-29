# Conjectures (open statements)

Notation as in [`../lemmas`](../lemmas/README.md): $n = 2m+1$ odd, $N = n-1$,

$$F(n) = \frac{\big((n-1)!\big)^{(3n-1)/2}\, e^{\,n(n-1)/2}}{(n-1)!!\,(n-1)^{\,n(n-1)}} .$$

Nothing in this file is proved. Each conjecture lists the evidence for it and what a proof
would need. They are ordered from weakest to strongest; each implies the previous one.

---

## Conjecture A (the $e^{-2}$ base; from the literature)

$$H(K_n) = \Big((1+o(1))\,\frac{n}{e^2}\Big)^{n^2/2}.$$

*Status.* **Now proved in this folder** (subject to outside review), so this is no longer a
conjecture. The upper bound is Proposition 1.1 of Glebov–Luria–Sudakov (Lemma 3 here). The lower
bound, which was open (the known bound was $n^{(1-o(1))n^2/2}$, and the sharp form was posed as the
natural target by Ferber–Long–Sudakov, arXiv:1609.09550), is proved in
[`lemmas/sharp_lower_bound.md`](../lemmas/sharp_lower_bound.md) with error $O(n^{2-1/14}\ln n)$ in the
exponent, and by a different argument in
[`lemmas/sharp_lower_bound_alt.md`](../lemmas/sharp_lower_bound_alt.md). Both proofs use Hilton's
1984 embedding theorem as a black box.

## Conjecture B (second-order term)

$$\ln H(K_n) = \frac{n^2}{2}(\ln n - 2) - \frac34\, n\ln n + O(n).$$

*Why it is not implied by anything known.* The Brégman bound (Lemma 3) has second-order term
$+\tfrac n8 \ln^2 n$. The entropy bound of [`lemmas/upper_bound.md`](../lemmas/upper_bound.md)
brings this down to $+c\,n\ln n$ with $c \le 7.3$, the right order but not the coefficient
$-\tfrac34$. The proved lower bound has error $O(n^{2-1/14}\ln n)$, far above $n\ln n$.

*Evidence.* Put $R(n) = \ln H(K_n) - \tfrac{n^2}{2}(\ln n - 2) + \tfrac34 n\ln n$. Then
$\tfrac12\big(R(n+2) - R(n)\big) = 2.97,\ 2.90,\ 2.90,\ 2.90,\ 2.89$ for $n = 7, 9, \dots, 15$ (and $2.89$ up to $n = 21$), against the
predicted slope $\tfrac32 + \tfrac34\ln 2\pi + \tfrac1{4n} \approx 2.90$. With coefficient $-\tfrac12$ or $-1$
instead of $-\tfrac34$ these differences would drift by $\pm\tfrac14\ln n$. See
[`../research/numerics.md`](../research/numerics.md).

## Conjecture C (asymptotic formula up to a constant)

There is a constant $\kappa > 0$ with

$$H(K_n) = (\kappa + o(1))\,F(n),$$

equivalently

$$\ln H(K_n) = \frac{n^2}{2}(\ln n - 2) - \frac34 n\ln n + \Big(\frac32 + \frac34\ln 2\pi\Big)n + \frac14\ln n + c + o(1),
\qquad c = \ln\kappa - \frac38 - \frac34\ln 2\pi + \frac12\ln 2 .$$

*Evidence.* $H(K_n)/F(n) = 0.5046,\ 0.4999$ for $n = 9, 11$ (exact) and
$0.501,\ 0.504,\ 0.503,\ 0.503,\ 0.502,\ 0.503$ for $n = 13, \dots, 23$ (Monte Carlo, relative standard
error $0.15\%$ to $0.6\%$); see [`../research/numerics.md`](../research/numerics.md).

*Weaker fallback.* If the ratio drifts slowly, the robust form is
$H(K_n) = F(n)\,e^{O(1)}$, or even $F(n)\,e^{o(n)}$, which still contains Conjecture B and the
linear term.

## Conjecture D (the constant)

$$\kappa = \frac{e^{-1/3}}{\sqrt2} = 0.5067\ldots, \qquad\text{i.e.}\qquad
H(K_n) \sim \frac{\big((n-1)!\big)^{(3n-1)/2}\, e^{\,n(n-1)/2-1/3}}{\sqrt2\,(n-1)!!\,(n-1)^{\,n(n-1)}} .$$

*Status.* Derived in [`research/constant.md`](../research/constant.md), partly rigorously.

- Proved: $H/F = \rho_{m-1}\,\Theta_1\,\tfrac{e^{-1/4}}{\sqrt2}(1+o(1))$, where $\rho_{m-1}$ is the
  accumulated error of the heuristic over the steps of degree $d \ge 4$ and $\Theta_1$ compares the
  probability that the last leftover 2-factor is Hamiltonian with the same probability for a uniform
  2-regular graph. The factor $e^{-1/4}/\sqrt2 = 0.5507$ is the McKay–Wormald constant for the number
  of regular graphs.
- Heuristic: $\Theta_1 \to 1$, and each of the $\approx n/2$ steps with $d \ge 4$ loses a factor
  $e^{-1/(6n)}$ (exact at the first step), so $\rho_{m-1} \to e^{-1/12}$.

*Evidence.* With one fitted correction, $\kappa\,e^{-0.14/n}$ is within $0.002$ of $H/F$ for
$11 \le n \le 23$. The earlier guess $\kappa = \tfrac12$ fits the totals about as well for
$n \le 23$, so the data alone do not separate the two values; the measured split into the two factors
favours $e^{-1/3}/\sqrt2$.

## Conjecture E (mechanism: leftovers look random regular)

Let $C_1, \dots, C_k$ be a uniformly random ordered $k$-tuple of edge-disjoint Hamiltonian cycles of
$K_n$ and $d = n - 1 - 2k$. Then uniformly in $k$ with $d \ge d_0$,

$$\mathbb E\,\mathrm{hc}\big(K_n - C_1 - \dots - C_k\big) = (1 + \varepsilon_{n,d})\,
\frac{(n-1)!}{2}\Big(\frac{e\,G(d)}{n-1}\Big)^n, \qquad G(d) = (d-1)\Big(\frac{d-2}{d}\Big)^{\frac{d-2}{2}},$$

with $\sum_{d \ge d_0} |\varepsilon_{n,d}| = O(1)$, and the product of the remaining $d_0/2$ sparse steps
is within a constant factor of $\prod_{d < d_0} h(n,d)$.

By Lemma 2 and Lemma 4, E implies $H(K_n) = F(n)\,e^{O(1)}$.

*Evidence.* The Monte Carlo runs record the mean of $\ln \mathrm{hc}$ at each step. For $d \ge 6$ it
is within $0.02$ of $\ln h(n,d)$, with deviation about $-0.2/n$. The last two steps together
(number of ordered splittings of the 4-regular leftover into two Hamiltonian cycles, against
$h(n,4)\,h(n,2)$) deviate by $-0.64$, stable in $n$. Details and caveats (the sampler is not uniform
over packings) are in [`../research/numerics.md`](../research/numerics.md).

*What a proof needs.* (i) The expected number of Hamiltonian cycles in a uniformly random
$d$-regular graph to relative error $O(1/n)$ for every $d$ (known for fixed $d$ and for
$d \ge cn$, not uniformly in between); (ii) a comparison of "complement of a random Hamiltonian
packing" with the uniform $d$-regular graph that is accurate to $e^{O(1/n)}$ per step. The
absorption/nibble methods behind the known results lose $e^{o(n^2)}$ in total, so they cannot
reach even the second-order term.

---

## Open questions

1. Prove the lower bound in Conjecture A. **Done**, see [`lemmas/sharp_lower_bound.md`](../lemmas/sharp_lower_bound.md).
   Open: bring its error term $O(n^{2-1/14}\ln n)$ down to $O(n\ln n)$.
2. Is $\ln H(K_n) \le \tfrac{n^2}{2}(\ln n - 2) + O(n\ln n)$? That is, remove the $\tfrac n8\ln^2 n$ from
   the upper bound. **Answered: yes**, see [`lemmas/upper_bound.md`](../lemmas/upper_bound.md).
   What remains is the coefficient of $n\ln n$: proved $\le 7.3$, conjectured $-\tfrac34$.
3. Prove $\Theta_1 \to 1$ and the per-step loss $e^{-1/(6n)}$ of [`research/constant.md`](../research/constant.md),
   which together give $\kappa = e^{-1/3}/\sqrt2$.
4. The same questions for perfect 1-factorizations and for Hamiltonian decompositions of
   $K_{n,n}$ and of $K_{2m} - I$.
