# The number of Latin squares and Latin rectangles

This repository contains two theorems on counting Latin squares and Latin rectangles, both
checked in Lean 4. Let $`L(k,n)`$ be the number of $`k\times n`$ Latin rectangles, and
$`L_n = L(n,n)`$ the number of Latin squares of order $`n`$.

**Theorem 1 (Latin squares).**

```math
\ln L_n = n^2(\ln n - 2) + \Big(\frac{3}{2} + o(1)\Big)\, n \ln n .
```

The classical bounds (Brègman's theorem and the van der Waerden bound) give
$`\ln L_n = n^2(\ln n - 2) + O(n \ln^2 n)`$, so the theorem determines the next term.

**Theorem 2 (Latin rectangles).** For every number of rows $`k = k(n) < n`$,

```math
\ln L(k,n) = \ln\left[(n!)^k \Big(\frac{(n)_k}{n^k}\Big)^{n} \Big(1-\frac{k}{n}\Big)^{-n/2} e^{-k/2}\right] + o(n \ln n),
```

where $`(n)_k = n(n-1)\cdots(n-k+1)`$. For all $`k<n`$ the difference is at most
$`\frac{303}{2}\,n\ln n + 198\,n`$ in absolute value. Away from squares the error is smaller:
for all $`k\le n-3`$,

```math
\Big|\ln L(k,n) - \ln\left[(n!)^k \Big(\frac{(n)_k}{n^k}\Big)^{n} \Big(1-\frac{k}{n}\Big)^{-n/2} e^{-k/2}\right]\Big| \le 137\, n \ln\frac{n}{n-k},
```

which is $`O(n)`$ for $`k\le(1-\eta)n`$ and at most $`274\,k`$ for $`k\le n/2`$.

The expression in brackets is the formula of Godsil and McKay. It is known to be asymptotically
exact, $`L(k,n)\sim[\dots]`$, for $`k=o(n^{6/7})`$ (Godsil, McKay 1990) and for $`k=o(n)`$
(Li 2026). Theorem 2 is much weaker than these where they apply, but it holds for every $`k<n`$:
for $`k`$ proportional to $`n`$ it gives $`L(k,n)`$ up to a factor $`e^{O(n)}`$, where the
classical bounds leave the coefficient of $`n\ln n`$ in $`\ln L(k,n)`$ open. It does not solve Erdős Problem 725, which asks for $`L(k,n)`$
up to a factor $`1+o(1)`$.

Both theorems are stated in [`lean/MainResults.lean`](lean/MainResults.lean) using only Mathlib
and the count `Erdos725.L` from Google DeepMind's
[formal-conjectures](https://github.com/google-deepmind/formal-conjectures); see
[The Lean proof](#the-lean-proof) for how to check them.

## Authorship

Author: Daniel Alex Mineev. The proofs in the papers and the Lean formalization were produced by
Devin, an AI system built by Cognition AI, directed by the author. The author did not verify the
written proofs line by line. The exception is the overview, which was written by the author with AI
assistance; the author has worked through its proof of the $`O(n\ln n)`$ gap, and nothing beyond it. Theorems 1 and 2 are certified by the Lean proof, which depends only on
the definition of `Erdos725.L` and the three standard axioms.

## Status

| Result | Paper | Lean |
|---|---|---|
| **Theorem 1**: $`\ln L_n = n^2(\ln n-2) + (\frac32+o(1))\,n\ln n`$ | proved | **proved**: `MainResults.latinSquare_asymptotic` |
| **Theorem 2**: $`\ln L(k,n)=\ln \mathrm{GM}(k,n)+o(n\ln n)`$ for $`k<n`$, with $`\mathrm{GM}`$ the Godsil–McKay formula | proved, separate paper | **proved**: `MainResults.latinRectangle_asymptotic` |
| Theorem 2 with constants: $`\lvert\ln L(k,n)-\ln \mathrm{GM}(k,n)\rvert \le \frac{303}{2}n\ln n+198\,n`$ for all $`k<n`$ | proved, separate paper | **proved**: `MainResults.latinRectangle_explicit` |
| Theorem 2, sharper: $`\lvert\ln L(k,n)-\ln \mathrm{GM}(k,n)\rvert \le 137\,n\ln\frac{n}{n-k}`$ for $`k\le n-3`$; at most $`274\,k`$ for $`k\le n/2`$ | proved, separate paper | **proved**: `MainResults.latinRectangle_sharp`, `MainResults.latinRectangle_linear` |
| Closed form for $`k\le(1-\eta)n`$: $`\ln L(k,n)=\ln\big((n!)^k(\tfrac{n!}{(n-k)!})^{2n}\tfrac{((n-k)n)!}{(n^2)!}\big)-\tfrac k2+\tfrac k{3n}`$ up to $`450\lambda^6e^{8\lambda}(1+\ln n)/(n-1)`$, $`\lambda=\tfrac n{n-k}`$; also $`\lvert\ln L(k,n)-\ln \mathrm{GM}(k,n)\rvert\le 9\lambda^4e^{4\lambda}`$ | proved by switching, separate paper | **proved**: `MainResults.latinRectangle_closedForm`, `MainResults.latinRectangle_dense`, `MainResults.latinRectangle_rowRatio` |
| $`n^2(\ln n-2)+\frac32 n\ln n - n \le \ln L_n \le n^2(\ln n-2)+153\,n\ln n+193\,n`$ for all $`n\ge 1`$ | proved | **proved**: `log_L_two_sided` |
| Latin squares of order $`n`$ contain at most $`496\,n^2(1+\ln n)^2 L_n`$ intercalates in total | proved | **proved**: `intercalate_log_bound` |
| Error term $`O\big(n(\ln n)^{11/12}(\ln\ln n)^{1/12}\big)`$ instead of $`o(n\ln n)`$ | **unverified claim**, separate note | not formalized |
| Explicit coefficients for particular guessing rules; a bound for 1-factorizations | proved in a separate note | not formalized |

The Lean proofs use no `sorry` and no hypothesis, and depend only on the three standard axioms.
The written proofs have not been refereed. Results that are not in Lean have not been checked by
a second reader; the explicit error term in particular is an unverified claim.

## Proof overview

This is a summary of [`writeup/latin_overview.pdf`](writeup/latin_overview.pdf), the place to start
reading. Choose a Latin square uniformly at random and reveal it row by row; each row is a perfect
matching $`\sigma_i`$ of the bipartite graph of still-available (column, symbol) pairs, which is
regular of degree $`d = n-i+1`$. With $`H_d`$ the conditional entropy of that row,

```math
\ln L_n = \sum_{d=1}^{n} H_d , \qquad \sum_{d=1}^{n} n(\ln d - 1) = n^2(\ln n - 2) + \tfrac12\, n\ln n + O(n).
```

**Lower bound.** Gurvits's permanent inequality, applied row by row, gives
$`\ln L_n \ge n^2(\ln n-2) + \frac32 n\ln n - n`$.

**Upper bound with error $`O(n\ln n)`$.** Reveal the columns of a row in random order and guess
each symbol with probability inversely proportional to the number of unrevealed columns that
could still take it. This gives $`H_d \le n(\ln d-1) + \kappa\,\frac nd + \ln d + \dots`$ for a
constant $`\kappa`$, once the 4-cycles of the leftover graph are counted. The overview proves this in
full.

**The coefficient $`\frac32`$.** Four theorems improve the two lossy terms:

| | Theorem | Effect |
|---|---|---|
| A | Dense rows: for $`d \ge \eta n`$ another predictor gives $`H_d \le n(\ln d-1) + \ln d - \frac12\ln n + 29\frac nd`$ | $`\ln d`$ becomes $`\ln d - \frac12 \ln n`$ |
| B | Intercalates: a random Latin square has on average at most $`496\,n^2(1+\ln n)^2`$ of them | makes C unconditional |
| C | Transfer: a guessing rule that looks at a bounded neighbourhood costs on the Latin square what it costs on a Poisson Galton–Watson tree | $`\kappa`$ becomes a tree constant $`\kappa_\psi`$ |
| D | Tree limit: the best such rules have $`\kappa_\psi \to \frac12`$ (a Bethe-type inequality on the tree) | $`\kappa`$ becomes $`\frac12 + o(1)`$ |

Summing over the rows, the three halves are $`\frac12`$ from Stirling's formula in the main term,
$`\frac12`$ from the tree constant (B, C, D) and $`\frac12`$ from the dense rows (A).

**Explicit error term (unverified claim).** Theorems C and D are replaced by versions with explicit
dependence on the radius $`r`$ of the rule: D holds with error $`O(r^{-1/12})`$, and C allows $`r`$ to
grow with the row. Summing gives the error $`O\big(n(\ln n)^{11/12}(\ln\ln n)^{1/12}\big)`$.

## Papers

| PDF | Pages | Contents |
|---|---|---|
| [`writeup/latin_overview.pdf`](writeup/latin_overview.pdf) | 11 | **Overview (start here).** A full, self-contained proof of the $`O(n\ln n)`$ gap, then the key theorems behind the $`\frac32+o(1)`$ result and the explicit error term, and how they combine. Proofs of those theorems are in the next two papers. |
| [`writeup/latin_squares.pdf`](writeup/latin_squares.pdf) | 31 | **Main paper.** Full proof of the theorem above: an entropy upper bound with error $`O(n\ln n)`$, the reduction of the coefficient to a problem on a Galton–Watson tree, the solution of that problem, the lower bound from Gurvits's inequality, and the intercalate bound. A remark lists the Lean theorem for each statement. |
| [`writeup/latin_rate.pdf`](writeup/latin_rate.pdf) | 8 | **Explicit error term.** Replaces $`o(n\ln n)`$ by $`O(n(\ln n)^{11/12}(\ln\ln n)^{1/12})`$. **Unverified claim**: not formalized, not checked by a second reader. |
| [`writeup/latin_rectangles.pdf`](writeup/latin_rectangles.pdf) | 8 | **Latin rectangles.** The Godsil–McKay formula gives the number $`L(k,n)`$ of $`k\times n`$ Latin rectangles up to a factor $`e^{o(n\ln n)}`$ for every $`k<n`$, and up to $`e^{137\,n\ln\frac{n}{n-k}}`$ for $`k\le n-3`$ (so $`e^{O(n)}`$ for $`k\le(1-\eta)n`$); comparison with the known results on Erdős Problem 725, which this does not solve. Formalized in Lean. |
| [`writeup/latin_switching.pdf`](writeup/latin_switching.pdf) | 10 | **Latin rectangles with $`k\le(1-\eta)n`$ rows.** An asymptotic formula for $`L(k,n)`$ with relative error $`O_\eta(\ln n/n)`$, by switching two columns along a chain of rows. Elementary; no permanent bound. Not valid for $`n-k=o(n/\ln n)`$ or for squares. |
| [`writeup/latin_constants.pdf`](writeup/latin_constants.pdf) | 7 | **Companion note.** What the main proof does not use: explicit coefficients ($`2.76`$, $`2.32`$, $`1.953`$) from particular rules, Monte Carlo values, and $`\ln F_N \le \frac{N^2}{2}(\ln N-2)+0.93\,N\ln N+O(N)`$ for the number $`F_N`$ of 1-factorizations of $`K_N`$. Not formalized. |

The two notes refer to numbered statements of the main paper. To rebuild them, compile
`latin_squares.tex` first (`pdflatex` twice), then the note.

The overview has Asymptote figures: run `pdflatex latin_overview`, then `asy latin_overview-*.asy`,
then `pdflatex latin_overview` twice.

## The Lean proof

The project is in [`lean/`](lean/). The file [`lean/MainResults.lean`](lean/MainResults.lean)
states both theorems with no definition of this project: only Mathlib and `Erdos725.L`, where
`Erdos725.L k n` is the number of $`k\times n`$ Latin rectangles in
[formal-conjectures](https://github.com/google-deepmind/formal-conjectures).

```lean
theorem latinSquare_asymptotic :
    (fun n : ℕ ↦ Real.log (Erdos725.L n n : ℝ)
        - ((n : ℝ) ^ 2 * (Real.log n - 2) + 3 / 2 * (n : ℝ) * Real.log n))
      =o[atTop] fun n : ℕ ↦ (n : ℝ) * Real.log n

theorem latinRectangle_asymptotic (k : ℕ → ℕ) (hk : ∀ n, 1 ≤ n → k n < n) :
    (fun n : ℕ ↦ Real.log (Erdos725.L (k n) n : ℝ)
        - Real.log
            ((n.factorial : ℝ) ^ k n
              * ((n.descFactorial (k n) : ℝ) / (n : ℝ) ^ k n) ^ n
              * (1 - (k n : ℝ) / n) ^ (-(n : ℝ) / 2)
              * Real.exp (-(k n : ℝ) / 2)))
      =o[atTop] fun n : ℕ ↦ (n : ℝ) * Real.log n
```

`f =o[atTop] g` is Mathlib's $`f(n)=o(g(n))`$ as $`n\to\infty`$, and `n.descFactorial k` is
$`(n)_k`$. The same file has `latinRectangle_explicit`, the bound $`\frac{303}{2}n\ln n+198\,n`$
for all $`k<n`$, and `latinRectangle_sharp`, `latinRectangle_linear`, the bounds
$`137\,n\ln\frac{n}{n-k}`$ and $`274\,k`$.

### Build and verify

Install [elan](https://github.com/leanprover/elan); it fetches the Lean version named in
`lean/lean-toolchain`. Then:

```sh
cd lean
lake exe cache get                 # download prebuilt Mathlib
lake build                         # checks every proof and prints the axioms of the main theorems
grep -rn "sorry" LatinAsymptotics LatinAsymptotics.lean MainResults.lean    # must print nothing
```

`lake build` must end with

```
info: MainResults.lean:77:0: 'MainResults.latinSquare_asymptotic' depends on axioms: [propext, Classical.choice, Quot.sound]
info: MainResults.lean:78:0: 'MainResults.latinRectangle_asymptotic' depends on axioms: [propext, Classical.choice, Quot.sound]
info: MainResults.lean:79:0: 'MainResults.latinRectangle_explicit' depends on axioms: [propext, Classical.choice, Quot.sound]
info: MainResults.lean:80:0: 'MainResults.latinRectangle_sharp' depends on axioms: [propext, Classical.choice, Quot.sound]
info: MainResults.lean:81:0: 'MainResults.latinRectangle_linear' depends on axioms: [propext, Classical.choice, Quot.sound]
Build completed successfully (9149 jobs).
```

These three axioms are the standard ones of Lean and Mathlib. A proof with a gap would list
`sorryAx` here.

To trust the two theorems you then need to read only:

- the statements in [`lean/MainResults.lean`](lean/MainResults.lean) (shown above);
- `Erdos725.L` in formal-conjectures (`FormalConjectures/ErdosProblems/725.lean`).

`lake env lean Check.lean` prints the axioms of the intermediate theorems as well.

[`lean/README.md`](lean/README.md) lists the files and what each proves.

## Layout

| Path | Contents |
|---|---|
| [`writeup/`](writeup/) | The overview and the three papers (PDF and LaTeX source) |
| [`lean/`](lean/) | Lean 4 project; [`lean/PLAN.md`](lean/PLAN.md) is the working log of the formalization |
| [`research/`](research/) | Working notes ([`routes/`](research/routes/), [`latin_coefficient.md`](research/latin_coefficient.md)) and numerical scripts ([`code/`](research/code/)). These are unpolished and partly superseded by the papers. |
| [`hamiltonian-cycles/`](hamiltonian-cycles/) | The original project, see below |

## Origin: Hamiltonian decompositions

The project started as an investigation of the number $`H(K_n)`$ of decompositions of the
complete graph $`K_n`$ into Hamiltonian cycles. The Latin-square theorem grew out of the entropy
method developed for it. Those results (among them
$`H(K_n) = \big((1+o(1))\,n/e^2\big)^{n^2/2}`$, an upper bound with error $`e^{O(n\ln n)}`$, exact
values and a conjectured formula) are in the subfolder
[`hamiltonian-cycles/`](hamiltonian-cycles/README.md). They are **unverified claims**: none of them is
formalized or has been checked by a second reader.

## License

[Apache 2.0](LICENSE).
