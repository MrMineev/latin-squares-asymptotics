# The coefficient of $n\ln n$ in $\ln L_n$: is it $3/2$?

Write $\ln L_n=n^2(\ln n-2)+c\,n\ln n+O(n)$ (existence of $c$ is itself unproved). Proved in
[`writeup/latin_squares.pdf`](../writeup/latin_squares.pdf): $\tfrac32\le c\le 3.53$ (in the $\liminf$/$\limsup$ sense);
improved to $c<3.26$ in [`routes/latin_route_other.md`](routes/latin_route_other.md), Theorem A, and to $c<2.76$ in
[`routes/latin_diag_ranges.md`](routes/latin_diag_ranges.md), Theorem 2.
Everything below is evidence or heuristic, not proof.

## Evidence that $c=3/2$

1. **Latin rectangles.** Godsil–McKay (for $k=o(n^{6/7})$), extended to all $k=o(n)$ by E. Li
   (arXiv:2608.01671): $L_{k,n}\sim(n!)^k\big((n)_k/n^k\big)^n(1-k/n)^{-n/2}e^{-k/2}$.
   Extrapolating formally to $k=n-1$ gives
   $\ln L_n\approx 2n\ln n!-n^2\ln n+\tfrac12n\ln n=n^2(\ln n-2)+\tfrac32n\ln n+O(n)$.
   The formula is not proved for $k$ of order $n$, so this is only a consistency check.
2. **Exact values.** $(\ln L_n-n^2(\ln n-2)-\tfrac32n\ln n)/n$ equals
   1.94, 1.98, 2.00, 2.01, 2.03, 2.04, 2.05 for $n=5,\dots,11$: nearly constant, with a slow upward
   drift that ten data points cannot distinguish from an $O(n)$ term settling down.

## Why the present entropy method cannot reach $3/2$

Per row with $d$ rows left, beyond $n(\ln d-1)$, the lower bound gives $\frac n{2d}+\frac12\ln d$
and the upper bound gives $K_0^*\frac nd+\ln d$, $K_0^*\approx2.03$.

* **$K_0^*$ versus $\tfrac12$.** $K_0^*$ contains a Jensen step ($\mathbb E\ln Z\le\ln\mathbb EZ$). Evaluating
  the inverse-availability rule exactly in the tree (product) model, with no Jensen step and no
  $4$-cycle correction, gives $d(\tau-\ln d+1)\approx1.62,\ 1.66,\ 1.68$ for $d=30,60,120$
  (`research/code/latin_ideal_rule.py`, Monte Carlo). So the rule itself loses about $1.7$ instead of
  $0.5$: it is a first-order approximation to the true conditional law, and the constant is decided
  in the regime where a column has $O(1)$ symbols left, where all orders matter.
* **$\ln d$ versus $\tfrac12\ln d$.** Already for $K_{n,n}$ ($d=n$), where the truth is
  $\ln n!=n(\ln n-1)+\tfrac12\ln n+O(1)$, the row bound gives $\ln n$: the $4$-cycle term is a
  second-moment bound and overcounts by a factor $2$.

Both losses belong to the guessing rule, not to the estimates. Proving $c=3/2$ therefore needs a
different argument, for example a guessing rule based on the full belief-propagation (cavity)
recursion together with control of longer cycles in the leftover graph, or an upper bound on the
permanent in terms of the Bethe permanent with error $e^{O(n/d^{1+\epsilon})}$ for these graphs.

## Three parallel attempts at $3/2$ (files in [`routes/`](routes/))

| Route | Rigorous outcome |
|---|---|
| [`latin_route_other.md`](routes/latin_route_other.md) | **Upper coefficient $<3.26$** (Theorem A): reveal a row in random order only until a fraction $\theta/d$ of the columns is left, $\theta<1$, and bound the rest by $2^{\#\text{alternating cycles}}$; the expected number of alternating cycles follows from exchangeability (and Kwan–Sah–Sawhney for intercalates). Gain $I(\theta)\to0.277$. |
| [`latin_route_bethe.md`](routes/latin_route_bethe.md) | No improvement. No Bethe-type upper bound valid for all regular graphs can beat Brégman (disjoint $K_{d,d}$). |
| [`latin_route_bp.md`](routes/latin_route_bp.md) | No improvement. In the cycle-free model the depth-$k$ cavity rule has $n/d$-constant about $1.35,\ 0.8,\ 0.63,\ 0.57$ for $k=2,4,6,8$ (numerical), and no local rule can beat $\tfrac12$ (proved). Cycles in the leftover graph are a first-order effect, so the rule cannot be made rigorous with upper bounds on cycle counts only. |

**Common reduction (found independently by two routes, proved).** Let $p_d$ be the probability that all diagonal
entries of a uniform Latin square are $\le d$. Then $\mathbb E\,\mathrm{pm}(G_i)=n!\,p_d$ and
$$L_n\le\prod_{d=1}^n n!\,p_d .$$
For $n=4,5,6$ the right side exceeds $\ln L_n$ by $0.12,\ 0.12,\ 0.19$. The coefficient $3/2$ would follow from
$$p_d\le (d/n)^n\,e^{(1/2+o(1))\,n/d},$$
which is open. This is now the cleanest formulation of the problem: a large-deviation statement about the
diagonal of a random Latin square.


## Second round: attempts at the diagonal statement

| file | outcome |
|---|---|
| [`latin_diag_ranges.md`](routes/latin_diag_ranges.md) | **Upper coefficient $<2.76$** (Theorem 2). New row bound $H(\sigma_i\mid\sigma_{<i})\le n(\ln d-1)+\ln d-\frac12\ln n+29n/d$ (Theorem 1): same guessing rule, but the normalisation is predicted by $N/|U|$ instead of $N/b$, which removes the $\frac12\ln n$ overshoot on dense rows. The statement above that this loss belongs to the guessing rule was wrong. The remaining excess $1.252$ is entirely the constant of $n/d$ on rows $n^{o(1)}\le d\le n^{1-o(1)}$. Inequality (1.5) re-checked numerically by `code/latin_dense_row_check.py`. Nothing is proved about $p_d$. |
| [`latin_diag_counting.md`](routes/latin_diag_counting.md) | Diagonal statement not proved. Reformulation: $3/2$ follows from Conjecture Q, $p_d\le q_d$ ($q_d$ = the same quantity for $d$ independent uniform permutations, for which the wanted bound is proved). Q verified exactly for $n\le7$. Side remark (Brégman on rows $d>n/2$) gives $3.104$, superseded by $2.76$. |
| [`latin_diag_sequential.md`](routes/latin_diag_sequential.md) | No coefficient. Exposing the diagonal cell by cell: symmetry gives exactly two linear relations among the conditional probabilities $a_m,b_m,r_m$; the natural inequalities (I1) $b_m\ge d/n$ and (I2) $r_m\le\frac{d-1}{n-1}$ hold for all Latin squares of order $\le7$ but (I2) is far too weak (off by $e^{\Omega(n\ln^2n)}$). Conditional: $\delta_m=d/n-a_m\le C(n-d)(n-m)/n^3$ gives coefficient $1+C/2$. |

**State after both rounds:** $\tfrac32\le c<2.76$. Open reformulations: the diagonal statement; Conjecture Q ($p_d\le q_d$); the bound on $\delta_m$. The whole remaining excess is the constant of $n/d$ on rows $n^{o(1)}\le d\le n^{1-o(1)}$ ($1.752$ proved, $\frac12$ conjectured).

## Third round: the constant of $n/d$ on sparse rows

| file | outcome |
|---|---|
| [`latin_lossB.md`](routes/latin_lossB.md) | **Upper coefficient $<2.32$** (Theorem B: $1+K_0^*-I(\theta)-G(\theta,\Lambda)+\eta/2$, $G(0.99,64)\approx0.4435$). For $\lambda=ds\in(\theta,\Lambda)$ the guess uses weights $1/(M_w-1)$ instead of $1/M_w$, so a symbol with no other unrevealed column is forced. $4$-cycles without $\sigma$-edges need no bound (concavity, Lemma B2). The proof was re-read step by step; Lemma B3 was re-tested by brute force on random regular bipartite graphs (`code/latin_forced_rule_lemma_check.py`) and $G(0.99,64)=0.443506$ was recomputed independently (`code/latin_forced_rule_G.py`). $G$ is a floating-point value, not interval-certified. Written out in the paper, Section 9. |
| [`latin_lossA_predictor.md`](routes/latin_lossA_predictor.md) | Upper coefficient $<2.50$ by a different argument (exact cost of the rule $1/M_w$ on graphs without $4$-cycles through $u$, plus a decoupling lemma), superseded by the line above; error term $O(n\ln\ln n)$. Proved: at scale $\lambda\sim d$ the paper's estimate loses only $O(d^{-2})$, so no predictor gains there. Heuristic: the whole remaining excess sits at $\lambda=O(1)$. Not checked beyond its summary. |

| [`latin_beyond_ruleF.md`](routes/latin_beyond_ruleF.md) | **Transfer theorem (Theorem T):** for every local guessing rule $\psi$ of fixed radius, used on $\lambda\in(\theta,\Lambda)$, the coefficient is at most $1+K_0^*-I(\Lambda)+\int_\theta^\Lambda C^\psi_\infty\,d\lambda+\epsilon$, where $C^\psi_\infty$ is the rule's expected cost on an explicit Poisson Galton--Watson tree. Short cycles of all kinds are paid by first moments (universal-cover coupling, pattern counts by exchangeability, intercalates by Kwan--Sah--Sawhney). The proof (Lemmas 1.2, 2.1--2.3, Proposition 4.1) was re-read step by step. Tree constants, Monte Carlo only: coefficient $\approx1.92$ for the radius-3 (two-step) rule, $1.77,1.65,1.60,1.56$ for radius $4,6,8,13$. The radius-3 value was recomputed independently (`code/latin_two_step_rule_mc.py`: $\int_{0.99}^{16}(C^{(2)}_\infty-C^{(3)}_\infty)=0.3975\pm0.0025$, so $\kappa_3\approx0.917$). Open: certified enclosures of these constants; $\lim_r\kappa_r=\frac12$, which would give exactly $\frac32$. Written out in the paper, Section 10. |

**Radius-3 constant, one-sided bound.** `code/latin_two_step_rule_cert.py` bounds $C^{(3)}_\infty$ from above on each cell $[\lambda_0,\lambda_1]$ (monotone coupling of the Poisson means, one-sided lattice rounding, Jensen on bins, direct convolutions, omitted mass paid by Hölder): $\int_{0.99}^{16}C^{(3)}_\infty\le29.26534$, $\int_{16}^{64}C_\infty\le173.84337$, $\int_{0.99}^{64}\Phi_\infty\ge203.91266$, so $c<1.953$. Floating point with a priori error bounds, not interval arithmetic. An earlier FFT script (removed) had cyclic wrap-around and its value $29.2773$ was not a valid bound.

**State:** $\tfrac32\le c<2.76$ with interval-certified constants; $c<2.32$ with one floating-point integral; $c<1.953$ (radius 3) by a one-sided floating-point computation with a priori error bounds (`code/latin_two_step_rule_cert.py`); $c<1.60$ (radius 13) conditional on Monte Carlo values of tree constants. The conjecture $c=\frac32$ is reduced to a statement about a Poisson Galton--Watson tree. Constant of $n/d$ on sparse rows: $1.314$ proved, $\frac12$ conjectured.

**Tree limit.** [`routes/latin_tree_limit_comparison.md`](routes/latin_tree_limit_comparison.md) (not audited line by line): the cavity rules are the posteriors at every radius, their costs decrease to $c_*$, and $c=\frac32$ is equivalent to one identity (BI) on the Poisson tree. [`routes/latin_tree_limit_identity_attempt.md`](routes/latin_tree_limit_identity_attempt.md): no proof; stationarity of the Bethe functional is exact, so (BI) follows from a rate of convergence in depth of the message law (numerically geometric at fixed $\lambda$), which is unproved.


**Coefficient $\tfrac32$ (claimed proof, not independently checked).** `writeup/latin_squares.pdf`, Section 11,
Theorem "threehalves": $\ln L_n=n^2(\ln n-2)+(\tfrac32+o(1))n\ln n$. Chain: transfer theorem $\to$ cavity rules are Bayes
optimal with limiting cost $c_*$ $\to$ large-$\Lambda$ expansion (messages concentrate) $\to$ Bethe functional stationary at
the fixed point $\to$ the posterior of the root is a martingale in $\lambda$, which makes the second-order remainder
$O((\Delta V_\phi)^2)$ $\to$ at a possible jump the Bethe functional moves in the favourable direction, by concavity of
$\sum_j[-x_j\ln x_j+(1-x_j)\ln(1-x_j)]$ on the simplex and Jensen $\to$ $\int_0^\Lambda c_*\le\Lambda c_*(\Lambda)-\Lambda^2A(\Lambda)$.
No computed constant is used. Numerical sanity checks (not part of the proof): `code/latin_tree_kernel_identity.py`,
`code/latin_tree_check_concavity_kernels.py`, `code/latin_tree_check_bethe_form.py`. **Status: written and checked by
one author; treat as unverified until read independently.** The routes via collision sums
(`routes/latin_tree_limit_identity_attempt.md` §§6–9) are superseded and were not completed.
