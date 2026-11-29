# Literature: what is known about $H(K_n)$

$H(K_n)$ = number of Hamiltonian decompositions of the labelled $K_n$, $n$ odd.

## Existence

- **Walecki (1890s, in Lucas' *Récréations mathématiques*).** $K_n$ has a Hamiltonian decomposition
  for every odd $n$. So $H(K_n) \ge 1$.
- **Kühn–Osthus (2013), "Hamilton decompositions of regular expanders".** Every dense regular robust
  expander has a Hamiltonian decomposition. This is the existence tool behind the counting results.

## Counting

| Source | Statement | Type |
|---|---|---|
| Glebov–Luria–Sudakov, [arXiv:1512.07655](https://arxiv.org/abs/1512.07655), Thm 1.2 | $H(\Gamma) = r^{(1+o(1))nr/2}$ for $r$-regular $\Gamma$, $r \ge cn$, $c > 1/2$; so $H(K_n) = n^{(1+o(1))n^2/2}$ | theorem |
| same paper, Prop. 1.1 | $H(\Gamma) \le \big((1+o(1))\,r/e^2\big)^{nr/2}$ (Brégman) | theorem, upper bound only |
| Ferber–Long–Sudakov, [arXiv:1609.09550](https://arxiv.org/abs/1609.09550) | Same coarse count for oriented graphs; states $\big((1+o(1))\,r/e^2\big)^{rn/2}$ as the expected truth and says a proof needs stronger tools | theorem + stated target |
| Ferber–Jain–Sudakov, [arXiv:1803.10360](https://arxiv.org/abs/1803.10360) | Number of **1-factorizations** of a $d$-regular graph, $d \ge n/2 + \varepsilon n$, is $\big((1+o(1))\,d/e^2\big)^{nd/2}$ | theorem (analogue, not Hamiltonian cycles) |
| OEIS [A175554](https://oeis.org/A175554) | $H(K_n) = 1, 6, 960, 40037760, 905697107804160$ for $n = 3, \dots, 11$ | exact values |

OEIS A175554 also cites Mutoh, "On Kotzig's Perfect Set Problem of Hamiltonian Cycle Decompositions
of the Complete Graph" (2026). A MathOverflow thread, "Hamilton cycle decompositions of the complete
graph", records the values up to $n = 9$ and the labelled/unlabelled distinction.

## Where the gap is

Write $\ln H(K_n) = \tfrac{n^2}{2}\ln n - c_n n^2$.

- Upper bound: $c_n \ge 1 - o(1)$.
- Lower bound: only $c_n = o(\ln n)$.

So the base $n/e^2$ is proved from above and conjectured from below. We found no paper after 2018
that closes this for Hamiltonian decompositions, and none that discusses terms beyond the $n^2$
order. (This is a search result, not a proof of absence.)

## Tools used in this folder

- **Brégman's theorem** (Minc's conjecture): $\operatorname{per}(A) \le \prod_i (r_i!)^{1/r_i}$ for a
  0/1 matrix with row sums $r_i$.
- **Random regular graphs, fixed degree.** Robinson–Wormald (1992, 1994) and Janson (1995): for fixed
  $d \ge 3$ the expected number of Hamiltonian cycles in a uniform random $d$-regular graph is
  $\sim e\sqrt{\pi/2n}\,\big((d-1)(\tfrac{d-2}{d})^{(d-2)/2}\big)^n$.
- **Random regular graphs, dense.** McKay's enumeration of dense regular graphs with prescribed
  subgraphs gives $\sim \tfrac{(n-1)!}{2}\lambda^n$ expected Hamiltonian cycles at density $\lambda$.
- **Entropy upper bounds** (Linial–Luria for Steiner triple systems and high-dimensional
  permutations; Kahn–Lovász for perfect matchings): the likely route to removing the
  $\tfrac n8\ln^2 n$ excess from the upper bound.

## Why the sharp lower bound was considered open (checked 2026-11-26)

The statement in question is $H(K_n) \ge ((1-o(1))\,n/e^2)^{n^2/2}$, proved in
[`../lemmas/sharp_lower_bound.md`](../lemmas/sharp_lower_bound.md). Sources that pose it or bear on it,
with quotations taken from the arXiv PDFs:

| Source | What it says |
|---|---|
| Glebov–Luria–Sudakov, arXiv:1512.07655, "Concluding remarks and open questions" | "A substantial gap remains between the upper bound of Proposition 1.1 and the main result that we prove. We tend to believe that the upper bound of the proposition is close to the truth, i.e., $H(\Gamma) = \big((1+o(1))\frac{r}{e^2}\big)^{rn/2}$ for an $n$-vertex $r$-regular graph $\Gamma$ with $r = cn$, $c > 1/2$. To prove such an estimate using our methods, one needs a Hamiltonian decomposition result for a sparse analogue of robust expanders." |
| Ferber–Long–Sudakov, arXiv:1609.09550, concluding remarks | "We believe that such oriented graphs should in fact have $\big((1+o(1))\frac{r}{e^2}\big)^{rn}$ Hamilton decompositions. This would agree with the more precise upper bound obtained from the Minc conjecture in the Introduction. To prove this seems to require a version of Theorem 14 which can be applied to oriented graphs with sublinear density." Also poses Conjecture 3 on the oriented case. |
| Sudakov, *Robustness of graph properties* (survey), arXiv:1610.00117 | Presents the count of Hamiltonian decompositions as a topic of interest: "it is interesting to count the number of decompositions"; derives the upper bound $((1+o(1))r/e^2)^{nr/2}$ and says that for dense graphs the estimates "have the right order of magnitude", citing the two papers above. |
| Ferber–Jain–Sudakov, arXiv:1803.10360 | Proves the sharp count for 1-factorizations and notes that for Hamiltonian-type problems "only weaker non-trivial lower bounds of the form $n^{(1-o(1))dn/2}$ are proven implicitly" in the two papers above. |
| H. Lee, *Kahn–Lovász-type inequalities for graph factors*, arXiv:2608.20303 (2026) | Lists "Hamilton decompositions of a graph" among the applications of Brégman-type bounds, citing the two papers above; no lower bound. |

Search for a later solution:

- Semantic Scholar citation lists of arXiv:1512.07655 (12 citing papers) and arXiv:1609.09550
  (14 citing papers): none proves a sharp count of Hamiltonian decompositions. The combinatorial ones
  are the papers in the table, plus work on pancyclicity, Hamiltonicity of expanders, path
  decompositions of tournaments and Hamilton decompositions of tripartite tournaments (existence only).
- arXiv full-text queries for "Hamilton decompositions"/"Hamiltonian decompositions" with
  "counting"/"number of": nothing beyond the two original papers.
- Sparse results found (arXiv:2507.22807, approximate decompositions of $(n,d,\lambda)$-graphs;
  Glock–Munhá Correia–Sudakov, Hamilton cycles in pseudorandom graphs) give existence, not counting.

Limits of this check: citation indexes are incomplete, and a result could exist in a paper that does
not cite these, or as an unpublished or very recent preprint. So "open" means: posed explicitly in
2015 and 2016 by the authors of the best known bounds, restated in 2018, and no solution found by
this search.

## Latin squares: state of the art (checked 2026-11-26)

For the by-product in [`../lemmas/latin_squares.md`](../lemmas/latin_squares.md). The classical bounds are
$(n!)^{2n}/n^{n^2} \le L_n \le \prod_k (k!)^{n/k}$ (van der Waerden bound and Brégman's theorem; see van
Lint–Wilson, *A Course in Combinatorics*, Ch. 17), which differ by $e^{\Theta(n\ln^2 n)}$.

- Kopfová–Kwan–Montgomery–Petrova, *Asymptotic probabilities in random Latin squares*, arXiv:2611.24564
  (v2, 19 Nov 2026), §1.4.1: "it is a notoriously difficult problem to obtain good estimates on the number
  of $n\times n$ Latin squares"; the Egorychev–Falikman and Brègman theorems "led to the current
  state-of-the-art bounds", $|\mathcal L_n| = (n/e^2)^{n^2}\exp(O(n\log^2 n))$; "we know the number of
  Latin squares up to a factor of $\exp(O(n\log^2 n))$".
- Other recent papers on random Latin squares (arXiv:2311.04152, arXiv:2606.18174, arXiv:1607.04981) use
  the same $\exp(O(n\log^2 n))$ comparison factor.
- arXiv searches for the number of Latin squares with "asymptotic", "entropy", "upper bound" returned no
  paper with a smaller gap.

Limits: a short search; an improvement could exist in a paper these do not cite.
