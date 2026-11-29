# Loss B: a forced-move guessing rule at scale λ = O(1), and the coefficient 2.32

Context: `writeup/latin_squares.tex` (below "the paper").
Notation of the paper, Sections 4–8, is used throughout: G is a d‑regular bipartite graph on C ∪ S, |C| = |S| = n, d ≥ 3;
σ a perfect matching, π = σ⁻¹; Q, Q⁰, β, 𝓔, b, κ, κ₀, A_d, A_d⁰, τ_d, a_ℓ, K₀*, I(θ) as in the paper; B_k ~ Bin(k, s); P_λ ~ Poisson(λ); λ = ds;
Φ_d(s) = 2β(s) + ln 𝓔(s), Φ_∞(λ) = 2 E ln(1+P_λ) + ln 𝓔_∞(λ).

## 0. Result

**Definition.** For λ > 0 let m, K ~ Poisson(λ) and R₁, R₂, … ~ Poisson(λ), all independent, and

    C_∞(λ) = E ln( 1 + m · Σ_{i=1}^{K} 1/(1+R_i) ),      G(θ, Λ) = ∫_θ^Λ ( Φ_∞(λ) − C_∞(λ) ) dλ.

**Theorem B.** For all fixed θ, η ∈ (0,1) and Λ > 1,

    ln L_n ≤ n²(ln n − 2) + ( 1 + K₀* − I(θ) − G(θ, Λ) + η/2 ) · n ln n + O_{θ,η,Λ}(n).

Numerically (Section 5) G(0.99, 64) = 0.44351 (and G(0.99,16) = 0.41914), so with θ = 0.99, η = 0.005, Λ = 64 and the paper's
K₀* < 2.029, I(0.99) > 0.2719:

    coefficient  <  1 + 2.029 − 0.2719 − 0.4435 + 0.0025  =  2.3161  <  2.32.

Status. Every step of the proof is complete, or cites a statement of the paper (which in turn uses Kwan–Sah–Sawhney,
arXiv:2106.11932, only through the paper's Lemma "exchangeability" and (eq. Q0): E Q⁰(G_i,σ_i) ≤ d² + 2d for large n).
The number 2.32 depends on a floating‑point evaluation of the one‑dimensional integral G(0.99, 64) of an explicit function
(two quadratures and a Monte Carlo check agree; margin 0.0039). This is the same kind of dependence as for I(0.99) and J in
the paper, except that I have no monotone enclosure (certified Riemann sums) for C_∞; that certification is not done.

The per‑row statement (Proposition B4): for d₀(θ,Λ) ≤ d ≤ n and large n,

    H(σ_i | σ_{<i}) ≤ n(ln d − 1) + ( K₀* − I(θ) − G(θ,Λ) ) n/d + ln d + O_{θ,Λ}(1 + n/d^{3/2}).

The constant in front of n/d drops from K₀* − I(0.99) ≈ 1.757 to ≈ 1.314 (conjectured truth: 1/2).

What is **not** proved: the truncation threshold itself is not moved (θ < 1 is still needed for the alternating‑cycle term).
The gain comes from option (ii)/(iii) of the plan: a better rule on λ ∈ (θ, Λ).

## 1. The forced‑move rule

Set‑up of Step 1 of the paper's proof of Proposition "row bound": i.i.d. uniform times (t_c), columns revealed in increasing
order of t_c; when u is revealed, U = {c : t_c ≥ t_u} (unrevealed, u ∈ U), A = N(u) ∖ σ(C∖U) (available symbols),
M_w = |N(w) ∩ U|. Put s = 1 − t_u and M'_w = M_w − 1 = |N(w) ∩ U ∖ {u}|.

Facts: σ(u) ∈ A. If w ∈ A, w ≠ σ(u), then π(w) ∈ U ∖ {u} and π(w) ∼ w, so M'_w ≥ 1. Hence at most one w ∈ A has M'_w = 0,
and if there is one it is σ(u) (the symbol is *forced*: no other unrevealed column can take it).

**Rule F.** If some w ∈ A has M'_w = 0, guess it with probability 1. Otherwise q(w) = (1/M'_w) / Σ_{w'∈A} 1/M'_{w'}, w ∈ A.

q is a function of (G, t, revealed values). The **combined rule**, for fixed 0 ≤ s₀ < s₁ ≤ 1: use rule F when s < s₁, and
the paper's rule q ∝ 1/M_w when s ≥ s₁ (s is known: it is a function of t).

Fix (G, σ, u), condition on t_u = 1 − s; ξ_x = 1[x ∈ U], x ∈ C∖{u}, are i.i.d. Bernoulli(s). Write w₀ = σ(u), W = N(u)∖{w₀},
A₀ = N(w₀)∖{u} (|A₀| = d−1), P = π(W) (|P| = d−1, u ∉ P), and for w ∈ W: A_w = N(w)∖{u, π(w)} (|A_w| = d−2),

    m = Σ_{x∈A₀} ξ_x,    ξ_w := ξ_{π(w)},    R_w = Σ_{x∈A_w} ξ_x,    Z' = Σ_{w∈W} ξ_w / (1 + R_w).

Then M'_{w₀} = m and, for w ∈ W ∩ A (i.e. ξ_w = 1), M'_w = 1 + R_w. So under rule F

    ln 1/q(σ(u)) = f := ln(1 + m Z')                                   (1.1)

(for m = 0 both sides are 0; for m ≥ 1, q(w₀) = (1/m)/(1/m + Z')).

**Definition.** C_d(s) = E ln(1 + B · Σ_{i=1}^{B'} 1/(1+R_i)), with B, B' ~ Bin(d−1, s), R_i ~ Bin(d−2, s), all independent.

Overlap counts for (G, σ, u):
c₀ = |A₀ ∩ P| = #{w' ∈ W : π(w') ∼ w₀} (the c₀ of the paper), and t_u = Σ_{w∈W} |A_w ∩ (P ∪ A₀)|.

**Lemma B1 (counting).** Σ_u c₀(u) = Q⁰(G,σ) and Σ_u t_u ≤ 2 Q(G,σ).

*Proof.* The first is the definition of Q⁰. |A_w ∩ P| = #{w' ∈ W∖{w} : π(w') ∼ w} = c_w of the paper and Σ_u Σ_w c_w = Q.
|A_w ∩ A₀| counts x ∈ N(w) ∩ N(w₀), x ∉ {u, π(w)}. Map (u, w, x) ↦ (x, w', w) with w' = σ(u): then w', w ∈ N(x), w' ≠ σ(x)
since x ≠ u, w ≠ σ(x) since x ≠ π(w), w ≠ w', and π(w') = u ∼ w. So (x, w', w) is a triple counted by Q, and the map is injective
(u = π(w')). Hence Σ_u Σ_w |A_w ∩ A₀| ≤ Q. ∎

**Lemma B2 (splitting a shared variable; free direction).** Let φ : [0,∞) → ℝ be concave, c ≥ 0, a₁,…,a_k : {0,1} → [0,∞)
non‑increasing, ξ, ξ₁,…,ξ_k i.i.d. Bernoulli(s). Then E φ(c + Σ_j a_j(ξ)) ≤ E φ(c + Σ_j a_j(ξ_j)).

*Proof.* k = 2 first. Let p_{ij} = φ(c + a₁(i) + a₂(j)), b = c + a₁(1) + a₂(1), δ_j = a_j(0) − a_j(1) ≥ 0. Concavity gives
φ(b) + φ(b+δ₁+δ₂) ≤ φ(b+δ₁) + φ(b+δ₂), i.e. p₁₁ + p₀₀ ≤ p₀₁ + p₁₀. Now
E φ(ξ₁,ξ₂) − E φ(ξ,ξ) = [s² p₁₁ + (1−s)² p₀₀ + s(1−s)(p₁₀+p₀₁)] − [s p₁₁ + (1−s) p₀₀] = s(1−s)(p₁₀ + p₀₁ − p₁₁ − p₀₀) ≥ 0.
General k: apply the case k = 2 to a₁ and ã = a₂+…+a_k (non‑increasing, ≥ 0); then condition on ξ₁, absorb a₁(ξ₁) into c,
and induct. ∎

**Lemma B3 (cost of rule F in an arbitrary graph).** For every (G, σ, u) and s ∈ (0,1), with λ = ds,

    E f ≤ C_d(s) + ln2 · s² · t_u + s(1+λ) · c₀.

*Proof.* Three successive replacements of variables by independent copies.

*Step 1 (A_w ∩ (P ∪ A₀); cost).* For each pair (w, x) with w ∈ W, x ∈ A_w ∩ (P ∪ A₀) (there are t_u pairs) replace, one pair
at a time, the summand ξ_x of R_w by a fresh independent Bernoulli(s) variable ξ_x^{(w)}. For one replacement, f can increase
only if ξ_w = 1, ξ_x = 1, ξ_x^{(w)} = 0 (R_w decreases by 1), and then, with g = 1/(1+R), g' = 1/(2+R) and a ≥ 1 collecting
the other terms, the increase is ln[(a + m g)/(a + m g')] ≤ ln(g/g') ≤ ln 2. Since x ≠ π(w), the three variables are independent,
so the expected increase is at most ln2 · s · s(1−s) ≤ ln2 · s². After Step 1,
E f ≤ E f₁ + ln2 · s² t_u, f₁ = ln(1 + m Σ_w ξ_w/(1+R'_w)), where each R'_w is the sum of ξ_x, x ∈ A_w ∖ (P ∪ A₀), and of
fresh variables used once each.

*Step 2 (A_w ∩ A_{w'}; free).* A variable ξ_x with x ∉ P ∪ A₀ occurs only inside the R'_w, possibly for several w. Condition
on all other variables; then f₁ = φ(c + Σ_{w: x∈A_w} a_w(ξ_x)) with φ(z) = ln(1 + m z) concave on [0,∞) and
a_w(ξ) = ξ_w/(1 + rest_w + ξ) ≥ 0 non‑increasing. By Lemma B2, giving every occurrence its own independent copy does not
decrease the expectation. Doing this for every such x: E f₁ ≤ E f₂, f₂ = ln(1 + m Σ_w ξ_w/(1+R''_w)), where the R''_w are
i.i.d. Bin(d−2, s) and independent of (ξ_x)_{x∈P∪A₀}, hence of (m, (ξ_w)_w).

*Step 3 (A₀ ∩ P; cost).* For each of the c₀ elements x ∈ A₀ ∩ P replace the summand ξ_x of m by a fresh copy ξ'_x. With
Z = Σ_w ξ_w/(1+R''_w) ≤ K := Σ_w ξ_w, f₂ increases only if ξ_x = 1, ξ'_x = 0, and then by
ln(1+(m'+1)Z) − ln(1+m'Z) ≤ ln(1+Z) ≤ K. E[K 1(ξ_x=1, ξ'_x=0)] = s(1−s)(1 + (d−2)s) ≤ s(1+λ). After Step 3, m is
Bin(d−1,s), independent of (ξ_w)_w (i.i.d. Bernoulli(s), K ~ Bin(d−1,s)) and of the R''_w: the expectation is exactly C_d(s). ∎

Remarks. (a) If G has no 4‑cycle through u containing a σ‑edge then t_u = c₀ = 0 and E f ≤ C_d(s), with equality if moreover
no two A_w intersect (e.g. girth ≥ 6: the Heawood graph, Section 6). (b) On K_{n,n} rule F is exact: its cost over s ∈ (0,1) is ln n!
(Section 6); the paper's rule is not exact there. (c) Step 2 is where a naive coupling fails: 4‑cycles u w x w' with no σ‑edge
are not controlled by Q (there are about d⁴/n of them per column), and the lemma needs no bound on them only because the
inequality goes the right way.

## 2. Row bound with the combined rule

**Proposition B (row bound, general graphs).** In the setting of the paper's Proposition "row bound", for 0 ≤ s₀ < s₁ ≤ 1,

    H(σ | P) ≤ n ∫_{s₀}^{s₁} C_d(s) ds + n ∫_{s₁}^{1} Φ_d(s) ds + A_d E Q + A_d⁰ E Q⁰
               + (2 ln2 /3) s₁³ E Q + ( s₁²/2 + d s₁³/3 ) E Q⁰ + ln2 Σ_{ℓ≥2} s₀^ℓ E a_ℓ(G,σ).

*Proof.* Exactly the proof of the paper's Proposition "truncated row bound": chain rule over the columns with t_u < 1 − s₀ in
increasing order of t_u, the block U₀ = {t_c ≥ 1 − s₀} last; the block costs at most ln2 · Σ s₀^ℓ E a_ℓ (paper, Lemma
pm ≤ 2^c and the computation there). For a column u with s = 1 − t_u > s₀, Gibbs' inequality bounds its term by
E ln 1/q(σ(u)) for any distribution q that is a function of the conditioning (P, t, revealed values); use the combined rule.
For s ≥ s₁ the paper's Steps 2–5 give, pointwise in s, the bound Φ_d(s) + b(1−s)(c₀ s κ₀ + Q_u s² κ); the correction is
non‑negative, so its integral over (s₁,1), summed over u, is at most A_d Q + A_d⁰ Q⁰. For s₀ < s < s₁ use (1.1) and Lemma B3;
sum over u with Lemma B1 and integrate: ∫_{s₀}^{s₁} 2 ln2 · s² ds ≤ (2 ln2/3) s₁³ and ∫_{s₀}^{s₁} s(1+ds) ds ≤ s₁²/2 + d s₁³/3. ∎

## 3. Comparison with the Poisson limit

**Lemma B5.** For d ≥ 3, s ∈ (0,1), λ = ds: |C_d(s) − C_∞(λ)| ≤ 2(λ+λ²)(2+λ) √s.

*Proof.* (i) A Bernoulli(s) variable (law p) and a Poisson(s) variable (law q) can be coupled to differ with probability equal to
their total variation distance Σ_j (p_j − q_j)⁺ = p₁ − q₁ = s(1 − e^{−s}) ≤ s² (indeed p₀ − q₀ = 1 − s − e^{−s} ≤ 0 and p_j = 0 for j ≥ 2). Summing k independent pairs couples
Bin(k,s) and Poisson(ks) with failure probability ≤ k s². Adding an independent Poisson((d−k)s) couples Poisson(ks) with
Poisson(ds), failure probability ≤ (d−k)s. So for k ∈ {d−1, d−2}, Bin(k,s) and Poisson(λ) are coupled with failure probability
≤ ds² + 2s = s(λ+2).
(ii) Take independent coupled pairs (m, m̃), (K, K̃), (R_i, R̃_i)_{i≥1}, and h = ln(1 + m Σ_{i≤K} 1/(1+R_i)), h̃ likewise.
Let D = {m ≠ m̃} ∪ {K ≠ K̃} ∪ {∃ i ≤ K : R_i ≠ R̃_i}; P(D) ≤ 2s(λ+2) + E[K] s(λ+2) ≤ (2+λ)² s, and h = h̃ off D.
0 ≤ h ≤ ln(1+mK) ≤ mK, E(mK)² = (E m²)² ≤ (λ+λ²)², same for h̃. By Cauchy–Schwarz
|E h − E h̃| ≤ E[(h + h̃) 1_D] ≤ (‖h‖₂ + ‖h̃‖₂) √P(D) ≤ 2(λ+λ²)(2+λ)√s. ∎

**Lemma B6.** For Λ ≥ 1, d ≥ 2Λ(1+Λ) and s ≤ Λ/d: Φ_d(s) ≥ Φ_∞(ds) − (4 + 2Λ) s.

*Proof.* From the proof of the paper's Lemma (truncated integral): β(s) ≥ β_∞(ds) − s ln 2 for all s, and
𝓔(s) ≥ 𝓔_∞(λ) − s for s ≤ 1/2. Since 𝓔_∞ ≥ 1/(1+λ), 𝓔 ≥ 𝓔_∞(1 − s(1+Λ)), and s(1+Λ) ≤ 1/2, so
ln 𝓔 ≥ ln 𝓔_∞ − 2(1+Λ)s. Total: 2 ln2 + 2 + 2Λ ≤ 4 + 2Λ. ∎

**Corollary B7.** Fix 0 < θ < Λ, Λ ≥ 1. For d ≥ 2Λ(1+Λ):
∫_{θ/d}^{Λ/d} (Φ_d − C_d) ds ≥ G(θ,Λ)/d − c_Λ d^{−3/2}, with c_Λ = (2+Λ)Λ² + 2(Λ+Λ²)(2+Λ)Λ^{3/2}.

*Proof.* Integrate Lemmas B5, B6 over s ∈ (θ/d, Λ/d) and substitute λ = ds. ∎

## 4. The row bound for Latin squares and the proof of Theorem B

**Proposition B4.** Fix θ ∈ (0,1), Λ > 1. For d₀(θ,Λ) ≤ d ≤ n and all large n,

    H(σ_i | σ_1..σ_{i−1}) ≤ n(ln d − 1) + (K₀* − I(θ) − G(θ,Λ)) n/d + ln d + O_{θ,Λ}(1 + n/d^{3/2}).

*Proof.* Proposition B with (P, G, σ) = (σ_{<i}, G_i, σ_i), s₀ = θ/d, s₁ = Λ/d. Main term:
n∫_{s₀}^{s₁} C_d + n∫_{s₁}^1 Φ_d = n∫_{s₀}^1 Φ_d − n∫_{s₀}^{s₁}(Φ_d − C_d). The first is ≤ n(ln d − 1) + (K₀* − I(θ)) n/d + O(n/d²)
(paper, proof of Proposition "rowA": Lemmas K0 and I). The second is ≥ G n/d − c_Λ n d^{−3/2} (Corollary B7).
A_d E Q + A_d⁰ E Q⁰ ≤ ln d + O(1) (paper, Lemmas "exchangeability", "A" and (eq. Q0), which uses Kwan–Sah–Sawhney).
New corrections: E Q ≤ d³ + d² and E Q⁰ ≤ d² + 2d (same lemmas), so
(2 ln2/3)(Λ/d)³(d³+d²) + (Λ²/(2d²) + Λ³/(3d²))(d²+2d) = O_Λ(1).
Alternating cycles: paper's Corollary (alt), ≤ θ²/(1−θ) + 1 + O_θ(n/d²). ∎

*Proof of Theorem B.* Identical to the paper's proof of Theorem "improved upper bound", with Proposition B4 in place of
Proposition "rowA": rows d ≥ ηn by the dense row bound (contribution ((1−η)/2) n ln n + O_η(n)); rows d₀ ≤ d < ηn by
Proposition B4 (ln d sums to ≤ η n ln n; (K₀* − I − G) n/d sums to ≤ (K₀* − I − G) n ln n + O(n), the constant being positive for the values used;
Σ_d O(1 + n/d^{3/2}) = O(n)); O(1) rows d < d₀ by Brégman; Σ_d n(ln d − 1) = n²(ln n − 2) + ½ n ln n + O(n).
Coefficient: ½ + (1−η)/2 + η + K₀* − I(θ) − G(θ,Λ). ∎

## 5. Numerical values (floating point)

Evaluation of C_∞: by ln(1+a) = ∫₀^∞ (1 − e^{−at}) e^{−t} dt/t and E e^{−τ Σ_{i≤K} 1/(1+R_i)} = exp(−λ(1 − ψ(τ))),
ψ(τ) = E e^{−τ/(1+P_λ)},

    C_∞(λ) = Σ_{m≥1} P[P_λ = m] ∫₀^∞ ( 1 − exp(−λ(1 − ψ(m t))) ) e^{−t} dt/t

(trapezoid in x = ln t on [−40, 6], 9201 nodes; Poisson sums truncated at λ + 12√λ + 40).
Monte Carlo check (2·10⁶ samples, s.e. ≤ 5·10⁻⁴): λ = 0.99: 0.33304 vs MC 0.33342; λ = 2: 0.77792 vs 0.77856; λ = 5: 1.61809 vs 1.61772;
λ = 16: 2.77333 vs 2.77337.

| λ | Φ_∞ (paper's rule) | C_∞ (rule F) | ln⁺λ |
|---|---|---|---|
| 0.5 | 0.28534 | 0.11789 | 0 |
| 1 | 0.52115 | 0.33768 | 0 |
| 2 | 0.90054 | 0.77792 | 0.69315 |
| 4 | 1.44208 | 1.40076 | 1.38629 |
| 8 | 2.09168 | 2.08267 | 2.07944 |
| 16 | 2.77541 | 2.77333 | 2.77259 |
| 32 | 3.46641 | 3.46591 | 3.46574 |

∫(Φ_∞ − C_∞) dλ (adaptive quadrature and 40‑panel Simpson agree to 6 digits; integrand positive at all nodes):

| interval | [0.99,1] | [1,2] | [2,4] | [4,8] | [8,16] | [16,32] | [32,64] |
|---|---|---|---|---|---|---|---|
| gain | 0.001836 | 0.155366 | 0.148871 | 0.078545 | 0.034520 | 0.016371 | 0.007997 |

G(0.99,16) = 0.419139, G(0.99,64) = 0.443506. The integrand behaves like 0.5/λ² for large λ, so G(0.99,∞) ≈ 0.4515 (not used).

Size of the loss attacked (check of the heuristic): ∫₀^∞ (Φ_∞ − ln⁺λ) dλ ≈ I(1) + 0.750 = 1.03, as stated in the route notes.
Relative to the benchmark ln⁺λ, the truncation recovers 0.272 and rule F a further 0.4435: 0.716 of 1.03 in total.

A weaker closed form (conditional Jensen in Z' given m, K): C_∞(λ) ≤ E ln(1 + ε(λ) P_λ P'_λ), ε = (1−e^{−λ})/λ; using it
instead of C_∞ gives the gain 0.2626 on [1,∞) (coefficient < 2.50) with only a double Poisson sum to evaluate.

## 6. Checks on small cases (exact enumeration)

For each graph, all perfect matchings σ (or 60 random ones), all columns u, all 2^{n−1} configurations ξ:
(a) Lemma B3: max over (σ, u, s ∈ {0.02,…,0.9}) of E f − [C_d(s) + ln2 s² t_u + s(1+ds)c₀];
(b) exact cost of the combined rule + alternating‑cycle term, averaged over uniform σ, which must be ≥ ln pm(G);
(c) the right side of Proposition B, averaged over uniform σ, which must be ≥ (b).
Shown for (s₀, s₁) = (0.15, 0.6); the cases (0, 1) and (0.3, 0.45) were also run, all inequalities hold.

| graph | n, d | ln pm | (b) exact rule cost | (c) Prop. B | (a) max LHS − RHS |
|---|---|---|---|---|---|
| K₃,₃ | 3, 3 | 1.7918 | 1.7974 | 4.4929 | −0.0164 |
| K₄,₄ | 4, 4 | 3.1781 | 3.2027 | 10.7466 | −0.0276 |
| K₅,₅ | 5, 5 | 4.7875 | 4.8554 | 20.9276 | −0.0408 |
| K₅,₅ − p.m. | 5, 4 | 3.7842 | 3.8207 | 10.4351 | −0.0192 |
| K₆,₆ − p.m. | 6, 5 | 5.5797 | 5.6586 | 20.6531 | −0.0317 |
| 2K₃,₃ | 6, 3 | 3.5835 | 3.5948 | 8.9859 | −0.0164 |
| circulant Z₇ {0,1,3} (Heawood) | 7, 3 | 3.1781 | 3.4143 | 3.4551 | 0.0000 |
| circulant Z₈ {0,1,2} | 8, 3 | 3.8918 | 4.3451 | 7.6399 | −0.0007 |
| circulant Z₈ {0,1,3,4} | 8, 4 | 5.5607 | 5.7702 | 10.6352 | −0.0013 |
| circulant Z₉ {0,1,2,4} | 9, 4 | 6.1048 | 6.4262 | 10.8620 | −0.0007 |

With (s₀,s₁) = (0,1) (rule F alone, no truncation) the exact cost is ln n! on K₃,₃, K₄,₄, K₅,₅ and 2K₃,₃ (equality), 3.7918 on
K₅,₅ − p.m., 5.5915 on K₆,₆ − p.m. On the Heawood graph (girth 6) Lemma B3 is an equality, as predicted. The large values of (c)
on dense small graphs are the 4‑cycle corrections, irrelevant for d ≪ n.

Adversarial re‑reading, points checked: rule F is a probability distribution determined by revealed data (Section 1, Facts);
the switch at s₁ uses only t; in Step 1 of Lemma B3 the independence of ξ_w, ξ_x, ξ_x^{(w)} uses x ≠ π(w); every pair (w,x)
with x ∈ P ∪ A₀ is replaced, so after Step 1 no R'_w shares a variable with m or the ξ_w; Step 2 needs φ concave with m fixed,
true since x ∉ A₀; one‑sided bounds only are used (increase of f), which is what an upper bound needs.

## 7. What remains open, and why

1. **Threshold θ < 1 (option (i)) is not extended.** For s₀ = θ/d with θ > 1 the type‑1 first moment Σ_ℓ θ^ℓ diverges with the
   cycle length; the residual graph is supercritical and pm(H) is exponential in n/d. One needs E ln pm(H), i.e. a
   concentration or exponential‑moment statement for families of disjoint alternating cycles, including families that reuse rows
   (type 2); row exchangeability gives first moments only and Kwan–Sah–Sawhney covers intercalates only. No proof found.
   Rule F is the rigorous substitute: it removes the forced (leaf) part of the residual structure column by column.
2. **Deeper rules (heuristic, not proved, numerics unverified).** Rule F is the depth‑2 member of the cavity family. Iterating
   the tree recursion a ← Σ_{Poisson(λ)} b, b ← 1/(1/a + Σ_{Poisson(λ)} b) (start a = b = 1; cost E ln(1 + a Σ_{Poisson(λ)} b))
   by population dynamics gives depth‑2 values equal to C_∞, and limiting costs ≈ 0.04, 0.25, 0.53, 1.004, 1.333, 1.773, 2.070
   at λ = 1, 1.5, 2, 3, 4, 6, 8. These are **below** ln⁺λ for λ ≥ 1.5, so ln⁺λ is not a lower barrier for the density, and the
   integrated further gain over rule F would be roughly 0.7–0.8, i.e. a per‑row constant near the conjectured 1/2. If
   correct this would mean that most of the remaining excess (including what the notes call Loss A; note the gain density
   0.5/λ² of rule F at large λ) is reachable by local rules at scale λ = O(1). A proof needs the analogue of Lemma B3 at depth
   k ≥ 3. There the cost is no longer a concave function of a sum of non‑increasing terms, so the free direction of Lemma B2
   is not available for short cycles through u without σ‑edges, and their number is not controlled by Q or Q⁰. Already for
   rule F a coupling that pays for the 4‑cycles u w x w' (about d⁴/n per column, weight s³) costs O(λ³ d) per row, which is
   O(n/d) only for d ≤ n^{1/2}; a monotonicity substitute for Lemma B2 at depth ≥ 3 is the missing step.
3. **Certification.** G(0.99,64) is evaluated in floating point without interval enclosure.
4. The remaining proved excess of the n/d constant over the lower bound is ≈ 1.314 − 0.5 = 0.81.
