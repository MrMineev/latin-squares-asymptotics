# Numerics

All logarithms are natural. $F$, $B$ (Brégman bound) and $L$ (independent-cycles guess) are defined in
[`../lemmas`](../lemmas/README.md) and [`heuristic.md`](heuristic.md). Tables are produced by
`code/analyze.py` from `data/mc_raw.txt`.

## Method

**Exact ($n \le 11$).** By Lemma 1, $H(K_n) = (n-2)!\,N_n$ where $N_n$ counts decompositions of $K_n$
minus the cycle $0,1,\dots,n-1$. `hamdec exact n` enumerates them: pick the lowest edge at
vertex 0, enumerate all Hamiltonian cycles through it, delete, recurse. Every decomposition is
found exactly once because exactly one of its cycles contains that edge.

| $n$ | $N_n$ | $H(K_n) = (n-2)!\,N_n$ |
|---|---|---|
| 5 | 1 | 6 |
| 7 | 8 | 960 |
| 9 | 7 944 | 40 037 760 |
| 11 | 2 495 858 432 | 905 697 107 804 160 |

These agree with OEIS A175554, including the value of $N_{11}$ quoted there.

**Monte Carlo ($n \ge 13$).** `hamdec mc n samples seed` runs Knuth's estimator for the size of
a search tree. Start from $K_n$ minus a fixed cycle. At each step count the Hamiltonian cycles of
the current graph exactly (subset DP over paths from a root vertex), choose one uniformly, and
delete it. When the graph is 4-regular, count its ordered splittings into two Hamiltonian
cycles exactly. The product of all counts is an unbiased estimator of the number of ordered
decompositions; divide by $(m-1)!$ and multiply by $(n-2)!$.

- The estimator is unbiased for every $n$; the quoted standard error is the sample standard
  error of the mean, relative. The weights are well behaved (relative s.e. $0.15$–$0.6\%$).
- Validation: the same code at $n = 9, 11$ (20000 samples) gives $\ln H = 17.5047,\ 34.4419$ against the
  exact $17.5053,\ 34.4397$, i.e. $0.5$ and $1.5$ standard errors off.
- The DP uses single-precision floats (relative error $\sim 10^{-6}$).

## Main table

| n | ln H(K_n) | rel. s.e. | source | ln Bregman - ln H | ln H - ln L | ln(H/F) | H/F |
|---|---|---|---|---|---|---|---|
| 5 | 1.7918 | 0.0000 | exact | 1.834 | 0.981 | -0.6493 | 0.5224 |
| 7 | 6.8669 | 0.0000 | exact | 4.925 | 1.529 | -0.8005 | 0.4491 |
| 9 | 17.5053 | 0.0000 | exact | 8.613 | 2.342 | -0.6841 | 0.5046 |
| 11 | 34.4397 | 0.0000 | exact | 13.117 | 3.028 | -0.6933 | 0.4999 |
| 13 | 58.6823 | 0.0015 | MC, 20000 samples | 18.190 | 3.724 | -0.6912 | 0.5010 |
| 15 | 90.9418 | 0.0016 | MC, 20000 samples | 23.760 | 4.424 | -0.6859 | 0.5037 |
| 17 | 131.8151 | 0.0017 | MC, 20000 samples | 29.781 | 5.116 | -0.6875 | 0.5028 |
| 19 | 181.8378 | 0.0018 | MC, 20000 samples | 36.196 | 5.810 | -0.6873 | 0.5029 |
| 21 | 241.4723 | 0.0028 | MC, 8000 samples | 42.973 | 6.502 | -0.6884 | 0.5024 |
| 23 | 311.1392 | 0.0057 | MC, 2000 samples | 50.079 | 7.198 | -0.6865 | 0.5033 |

Columns: $\ln B - \ln H$ is the slack in the rigorous upper bound; $\ln H - \ln L$ grows
linearly, so the naive guess misses the linear term; $H/F$ is flat.

## Checks of the conjectured expansion

Slope test for the $-\tfrac34 n\ln n$ and linear terms:

```
(R(n+2)-R(n))/2 with R = ln H - n^2/2 (ln n - 2) + 3/4 n ln n; predicted 3/2 + 3/4 ln 2pi + 1/(4n):
  n= 5: 2.849   predicted 2.920
  n= 7: 2.970   predicted 2.910
  n= 9: 2.900   predicted 2.903
  n=11: 2.901   predicted 2.899
  n=13: 2.900   predicted 2.896
  n=15: 2.894   predicted 2.894
  n=17: 2.893   predicted 2.892
  n=19: 2.891   predicted 2.891
  n=21: 2.891   predicted 2.890
```

Per-step comparison with $h(n,d)$ (mean of $\ln$ count over the Monte Carlo runs):

```
per-step mean ln hc - ln h(n,d); the entry d=4 is ln(#ordered splittings into 2 HCs) - ln h(n,4) - ln h(n,2):
  n=13: d=10:-0.019 d=8:-0.019 d=6:-0.020 d=4:-0.638
  n=15: d=12:-0.015 d=10:-0.016 d=8:-0.016 d=6:-0.017 d=4:-0.633
  n=17: d=14:-0.013 d=12:-0.013 d=10:-0.013 d=8:-0.014 d=6:-0.015 d=4:-0.635
  n=19: d=16:-0.011 d=14:-0.011 d=12:-0.011 d=10:-0.012 d=8:-0.012 d=6:-0.013 d=4:-0.637
  n=21: d=18:-0.010 d=16:-0.010 d=14:-0.010 d=12:-0.010 d=10:-0.010 d=8:-0.011 d=6:-0.013 d=4:-0.637
  n=23: d=20:-0.009 d=18:-0.009 d=16:-0.009 d=14:-0.009 d=12:-0.009 d=10:-0.009 d=8:-0.010 d=6:-0.010 d=4:-0.637
```

Caveats for the per-step table: the runs sample packings with probability proportional to
$1/\prod(\text{counts})$, not uniformly, and the table shows the mean of the logarithm, not the
logarithm of the mean. So it is a diagnostic for Conjecture E, not a measurement of
$D_k/D_{k-1}$. What it shows: dense and middle steps follow $h(n,d)$ to about $0.2/n$; the final
two steps carry a fixed factor $\approx e^{-0.64}$.

*Correction.* These per-step figures are means of logarithms, which are biased. The unbiased split
in [`constant.md`](constant.md) gives $-0.596$ for the last step and an ordinary $\approx -0.2/n$ for $d = 4$.

## The constant

$H/F$ for $n \ge 9$ lies in $[0.4999, 0.5046]$. A weighted fit $\ln(H/F) = a + b/n$ over $n \ge 9$ gives
$a = -0.688 \pm 0.003$, $b = 0.00 \pm 0.04$, i.e. $\kappa = e^a \approx 0.502$. We report
$\kappa = 0.50 \pm 0.01$, the wider margin allowing for corrections the fit does not model.

Is $\kappa = \tfrac12$ exactly? The Monte Carlo values at $n = 13$–$23$ average $0.503$ with
combined statistical error about $0.001$, so $\tfrac12$ would need a correction of relative size
$\approx 0.1/n$ that has not yet decayed. The data cannot rule that out.

## Raw values

| $n$ | $\log_{10} H(K_n)$ |
|---|---|
| 13 | 25.48541 |
| 15 | 39.49551 |
| 17 | 57.24656 |
| 19 | 78.97117 |
| 21 | 104.87007 |
| 23 | 135.12604 |
