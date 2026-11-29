# Counting Hamiltonian decompositions of $`K_n`$

> **Status: unverified claims.** Nothing in this folder is formalized, and none of the proofs has
> been checked by a second reader or refereed. Read "proved here" below as "a written proof is given
> here". This applies in particular to the claimed solution of the open problem,
> $`H(K_n)=((1+o(1))\,n/e^2)^{n^2/2}`$.

Author: Daniel Alex Mineev. The proofs were produced by Devin, an AI system built by Cognition AI,
directed by the author, who did not verify them line by line.

**Question.** For odd $`n`$, let $`H(K_n)`$ be the number of ways to partition the edges of the
labelled complete graph $`K_n`$ into Hamiltonian cycles. Glebov, Luria and Sudakov
([arXiv:1512.07655](https://arxiv.org/abs/1512.07655)) proved

```math
H(K_n) = n^{(1+o(1))\,n^2/2}.
```

Find the precise formula, or sharper estimates.

This folder is the original project. The work on Latin squares that grew out of it is in the
[top level of the repository](../README.md).

## Summary of what is here

Notation: $`n = 2m+1`$, and

```math
F(n) = \frac{\big((n-1)!\big)^{(3n-1)/2}\; e^{\,n(n-1)/2}}{(n-1)!!\;(n-1)^{\,n(n-1)}} .
```

| Statement | Status |
|---|---|
| $`H(K_n) = n^{(1+o(1))n^2/2}`$ | theorem (Glebov–Luria–Sudakov) |
| $`H(K_n) \le \frac{1}{m!}\prod_{k=1}^m \tfrac12\big((2k)!\big)^{n/(2k)}`$, and the right side is $`\exp\big[\tfrac{n^2}{2}(\ln n - 2) + \tfrac n8\ln^2 n + O(n\ln n)\big]`$ | **proved here** (explicit form of their Brégman bound) |
| $`\ln H(K_n) \le \tfrac{n^2}{2}(\ln n - 2) + c\,n\ln n + O(n)`$ with an absolute constant $`c \le 7.3`$: the $`\tfrac n8\ln^2 n`$ term is removed | **proved here** by an entropy argument, see [`lemmas/upper_bound.md`](lemmas/upper_bound.md); not yet externally reviewed |
| $`H(K_n) \ge \big(n/(e^{4.5}\ln n)\big)^{n^2/2}`$ for odd $`n \ge e^{11}`$: an explicit $`o(1)`$ in the Glebov–Luria–Sudakov lower bound | **proved here** from Latin squares and Hilton's embedding theorem, see [`lemmas/lower_bound.md`](lemmas/lower_bound.md) |
| The sharp lower bound $`((1-o(1))n/e^2)^{n^2/2}`$ is equivalent to the same bound for 2-factorizations of $`K_n`$ with all cycles longer than some $`L \gg \ln^2 n`$ | **proved here** (equivalence only) |
| Latin squares (by-product): $`\tfrac32 n\ln n + O(n) \le \ln L_n - n^2(\ln n - 2) \le 3.53\,n\ln n + O(n)`$ (and $`<2.76\,n\ln n`$ with interval-certified constants, $`<2.32\,n\ln n`$ with one floating-point integral, $`<1.953\,n\ln n`$ by a floating-point computation with a priori error bounds that is not interval arithmetic: companion note `../writeup/latin_constants.pdf`), so $`L_n = (n/e^2)^{n^2}e^{O(n\ln n)}`$; the classical bounds leave a factor $`e^{\Theta(n\ln^2 n)}`$ | **proved here**: upper bound by the same entropy argument plus an intercalate bound proved in the paper, lower bound from Gurvits's inequality; see [`writeup/latin_squares.pdf`](../writeup/latin_squares.pdf) and [`lemmas/latin_squares.md`](lemmas/latin_squares.md); asymptotic only, not yet externally reviewed |
| 1-factorizations of $`K_N`$ (by-product): $`\ln F_N \le \frac{N^2}{2}(\ln N - 2) + 0.93\,N\ln N + O(N)`$; Kahn–Lovász gives $`\frac18 N\ln^2 N`$ in place of $`0.93\,N\ln N`$ | **proved here**, companion note [`../writeup/latin_constants.pdf`](../writeup/latin_constants.pdf), Section C5; not yet externally reviewed |
| $`H(K_n) = (n-2)!\cdot N_n`$, with $`N_n`$ the count for $`K_n`$ minus one Hamiltonian cycle | **proved here** |
| $`H(K_5), \dots, H(K_{11}) = 6,\ 960,\ 40037760,\ 905697107804160`$ | **recomputed here**, agrees with OEIS A175554 |
| $`\ln F(n) = \tfrac{n^2}{2}(\ln n - 2) - \tfrac34 n\ln n + (\tfrac32 + \tfrac34\ln 2\pi)\,n + \tfrac14\ln n + O(1)`$ | **proved here** (algebra + Stirling) |
| $`H(K_n) = \big((1+o(1))\,n/e^2\big)^{n^2/2}`$; more precisely $`\ln H(K_n) = \tfrac{n^2}{2}(\ln n - 2) + O(n^{2-1/14}\ln n)`$ | **proved here** (the lower bound was open in the literature). Two independent proofs: [`lemmas/sharp_lower_bound.md`](lemmas/sharp_lower_bound.md) and [`lemmas/sharp_lower_bound_alt.md`](lemmas/sharp_lower_bound_alt.md). Both rely on Hilton's embedding theorem; not yet externally reviewed |
| $`H/F = \rho_{m-1}\,\Theta_1\,\tfrac{e^{-1/4}}{\sqrt2}(1+o(1))`$: the constant splits into the McKay–Wormald regular-graph constant and two correction factors | **proved here**, see [`research/constant.md`](research/constant.md) |
| $`\kappa = e^{-1/3}/\sqrt2 = 0.5067`$ | **conjecture, new here**: needs $`\Theta_1 \to 1`$ and a loss of $`e^{-1/(6n)}`$ per step, both heuristic |
| $`H(K_n) \sim \kappa\,F(n)`$ with $`\kappa \approx 0.50`$ | **conjecture, new here**; exact for $`n \le 11`$ and Monte Carlo for $`13 \le n \le 23`$ give $`H/F \in [0.500, 0.505]`$ for $`n \ge 9`$ |

So the first-order asymptotics $`H(K_n) = ((1+o(1))n/e^2)^{n^2/2}`$ are claimed here (the proofs are unverified), with an upper bound of error $`O(n\ln n)`$ and a lower bound of error
$`O(n^{2-1/14}\ln n)`$ in the exponent. A formula precise to a constant factor is still a conjecture:
the closed-form candidate $`\kappa F(n)`$ matches all available data to within 1%.

## Layout

| Path | Contents |
|---|---|
| [`writeup/sharp_lower_bound.pdf`](writeup/sharp_lower_bound.pdf) | Paper stating the open problem and its solution: $`H(K_n) = ((1+o(1))n/e^2)^{n^2/2}`$, with full proof (`sharp_lower_bound.tex`) |
| [`writeup/`](writeup/) | `main.tex`, `main.pdf`: overview write-up of all results, numerics and conjectures |
| [`lemmas/`](lemmas/README.md) | Proved statements with full proofs |
| [`lemmas/upper_bound.md`](lemmas/upper_bound.md) | Entropy proof of the upper bound with error $`O(n\ln n)`$ |
| [`lemmas/sharp_lower_bound.md`](lemmas/sharp_lower_bound.md) | Proof of the sharp lower bound $`((1-o(1))n/e^2)^{n^2/2}`$: few-cycle permutation factors, a completion lemma, Hilton's theorem |
| [`lemmas/sharp_lower_bound_alt.md`](lemmas/sharp_lower_bound_alt.md) | Second, independent proof of the sharp lower bound: global short-cycle count and recolouring repair |
| [`lemmas/latin_squares.md`](lemmas/latin_squares.md) | Upper bound on the number of Latin squares with error $`e^{O(n\ln n)}`$ (self-contained proof) |
| [`lemmas/lower_bound.md`](lemmas/lower_bound.md) | Explicit lower bound, and reduction of the sharp lower bound to one missing lemma |
| [`conjectures/`](conjectures/README.md) | Open statements, with evidence and what a proof would need |
| [`research/literature.md`](research/literature.md) | What is known, with sources |
| [`research/constant.md`](research/constant.md) | Derivation of the constant $`\kappa`$: what is proved and what is heuristic |
| [`research/heuristic.md`](research/heuristic.md) | How the candidate $`F(n)`$ is derived |
| [`research/numerics.md`](research/numerics.md) | Exact values, Monte Carlo estimates, comparison tables |
| [`research/code/`](research/code/) | `hamdec.cpp` (exact counter and Monte Carlo), `formulas.py`, `analyze.py` |
| [`research/data/`](research/data/) | Raw Monte Carlo output |

## Reproducing

```
cd research/code
g++ -O2 -march=native -fopenmp -o hamdec hamdec.cpp
./hamdec exact 11            # a few minutes on 8 cores
./hamdec mc 17 20000 1       # n, samples, seed
python3 analyze.py           # tables from ../data/mc_raw.txt
```

## References

- R. Glebov, Z. Luria, B. Sudakov, *The number of Hamiltonian decompositions of regular graphs*, arXiv:1512.07655.
- A. Ferber, E. Long, B. Sudakov, *Counting Hamilton decompositions of oriented graphs*, arXiv:1609.09550.
- A. Ferber, V. Jain, B. Sudakov, *Number of 1-factorizations of regular high-degree graphs*, arXiv:1803.10360.
- OEIS [A175554](https://oeis.org/A175554).
