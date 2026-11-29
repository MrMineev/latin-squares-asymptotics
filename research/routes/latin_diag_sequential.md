# The diagonal probability $p_d$ by sequential exposure: exact relations, tested inequalities, and what they give

Notation. $L_n$ = number of Latin squares of order $n$; $X$ = uniform random Latin square of order $n$ with
symbols $1,\dots,n$; $D=\{1,\dots,d\}$, $1\le d\le n-1$;
$$A_m=\{X_{11},\dots,X_{mm}\in D\},\qquad p_d=\Pr[A_n]=\prod_{m=0}^{n-1}b_m,\qquad b_m=\Pr[X_{m+1,m+1}\in D\mid A_m].$$
For $1\le m\le n-1$ put $a_m=\Pr[X_{1,m+1}\in D\mid A_m]$ (a "mixed" cell: exposed row, unexposed column) and, for
$m\ge2$, $r_m=\Pr[X_{12}\in D\mid A_m]$. $T_m$ = number of distinct symbols among $X_{11},\dots,X_{mm}$, $S_m$ = their set,
$Y_m$ = number of cells $(i,j)$, $i,j\le m$, with $X_{ij}\in S_m$. $(x)_t=x(x-1)\cdots(x-t+1)$.
References to the folder: `[O]` = `research/routes/latin_route_other.md`, `[B]` = `research/routes/latin_route_bethe.md`.

## 0. Outcome

**No coefficient below $3.26$ is proved here. The rigorous upper coefficient stays at $\tfrac32+K_0^*-I(\theta)<3.26$ (Theorem A of `[O]`).**

What this file contains:

* **Proved (Section 2).** (a) The row/column sums give exactly two linear relations among $b_m,a_m,r_m$ (Lemma 1); the
  relation of `[O]` §3 is their combination, and every single-cell conditional probability given $A_m$ is a function of
  one unknown. (b) The natural inequalities collapse to two statements (Lemma 2):
  **(I1)** $b_m\ge d/n$ and **(I2)** $r_m\le\frac{d-1}{n-1}$; $r_m\le a_m$ is *equivalent* to (I2), $a_m\le b_m$ is
  *equivalent* to (I1), and $r_m\le b_m$ follows from both. (c) An exact symbol-exposure formula for $b_m$
  (Proposition 3) and, from it, (I1) for $m\le\sqrt n$ (Corollary 4). (d) (I2) for $d=n-1$ and $d=1$, all $n,m$
  (Proposition 5). (e) **(I2), hence also $r_m\le b_m$, cannot give the coefficient**: used for all $m$ it gives a bound
  that is worse than the target by $e^{(1/16-o(1))n\ln^2n}$ (Proposition 6). (f) A conditional theorem naming what is
  sufficient: if $d/n-a_m\le C\,(n-d)(n-m)/n^3$ for all $m$ and all $d\ge d_0$, then the coefficient is $1+C/2$
  (Proposition 7); this is below $3.26$ iff $C<4.52$, and $C=1$ gives $3/2$.
* **Exact computations (Section 3), all Latin squares of order $\le7$.** (I1), (I2), $r_m\le a_m\le b_m$ hold for every
  $n\le7$, $d$, $m$, and even inside each isotopy class separately. The sharp form "$C=1$" of the sufficient condition
  holds for all $d\ge3$, $n\le7$, and **fails for $d=2$** ($n=4,6,7$). Monotonicity of $b_m$ in $m$ holds for the uniform
  square but **fails inside single isotopy classes**.
* **Open (Section 5).** (I1) and (I2) for general $n$; the sufficient condition of Proposition 7 for any $C$.
  The obstacle is stated precisely: (I2) says the deficit $d/n-a_m$ of a mixed cell does not grow with $m$; what is
  needed is that it *decays like $1-m/n$*.

## 1. The reduction used (for completeness)

**Proposition B of `[O]`.** $L_n\le\prod_{d=1}^n n!\,p_d$; more precisely, if $\sigma_1,\dots,\sigma_n$ are the rows of $X$ and
$G_i$ is the $d$-regular bipartite graph (columns versus symbols, $d=n-i+1$) formed by rows $i,\dots,n$, then
$$\ln L_n=\sum_{i=1}^nH(\sigma_i\mid\sigma_{<i}),\qquad H(\sigma_i\mid\sigma_{<i})\le\mathbb E\ln\mathrm{pm}(G_i)\le\ln\mathbb E\,\mathrm{pm}(G_i)=\ln(n!\,p_d).$$

*Proof.* The first equality is the chain rule for the entropy of the uniform $X$. Given $\sigma_{<i}$, the row $\sigma_i$ is a perfect matching
of $G_i$, so its conditional entropy is at most $\ln\mathrm{pm}(G_i)$; then Jensen. $\mathbb E\,\mathrm{pm}(G_i)=\sum_\pi\Pr[\pi\subseteq G_i]$ over the $n!$
permutations $\pi$ (column $\to$ symbol); the law of $X$ is invariant under permuting symbols, so each term equals the
term of $\pi=\mathrm{id}$: $\Pr[\text{for every column }c,\ \text{symbol }c\text{ lies in column }c\text{ in one of the rows }i,\dots,n]$. Apply the conjugation
(row, column, symbol) $\mapsto$ (symbol, column, row), a bijection of the set of Latin squares: the event becomes "the cell
(row $c$, column $c$) contains one of the $d$ symbols $i,\dots,n$ for every $c$", which has probability $p_d$ after relabelling symbols. $\square$

Only the two inequalities $H(\sigma_i\mid\sigma_{<i})\le\mathbb E\ln\mathrm{pm}(G_i)\le\ln(n!p_d)$ are used below, row by row, so bounds from different sources
may be mixed between rows.

Also $\Pr[A_m\mid X]=(d)_{T_m}/(n)_{T_m}$ if $D$ is replaced by a uniform random $d$-set independent of $X$ (this does not change any of the
probabilities above, by symbol symmetry); so $\Pr[A_m]=\mathbb E[(d)_{T_m}/(n)_{T_m}]$.

## 2. Proved statements

### 2.1 All linear relations from the symmetry group

**Lemma 1.** For $1\le m\le n-1$, conditionally on $A_m$ the probability that a cell $(i,j)$ contains a symbol of $D$ is
$1$ if $i=j\le m$; $r_m$ if $i\ne j$, $i,j\le m$; $a_m$ if exactly one of $i,j$ is $\le m$; $b_m$ if $i,j>m$. Moreover
$$\text{(R1)}\quad m\,a_m+(n-m)\,b_m=d,\qquad\qquad\text{(R2)}\quad 1+(m-1)\,r_m+(n-m)\,a_m=d ,$$
(with the term $(m-1)r_m$ absent for $m=1$), hence $b_m(n-m)^2=d(n-2m)+m+m(m-1)r_m$.

*Proof.* The uniform measure and the event $A_m$ are invariant under: (i) a simultaneous permutation of rows and columns by the same
permutation of $\{1,\dots,m\}$; (ii) any permutation of the rows $m+1,\dots,n$; (iii) any permutation of the columns $m+1,\dots,n$; (iv) transposition.
(i) is transitive on ordered pairs $i\ne j$ in $[m]$; (i)–(iii) are transitive on cells $(i,j)$, $i\le m<j$, and (iv) maps them to the cells
$j\le m<i$; (ii),(iii) are transitive on the cells with $i,j>m$, which include $(m+1,m+1)$. This gives the four classes.
Every row contains exactly $d$ symbols of $D$. Taking the conditional expectation of this count in row $m+1$ gives (R1), in row $1$ gives (R2).
Eliminating $a_m$: $b_m(n-m)^2=d(n-m)-m\,(d-1-(m-1)r_m)$. $\square$

*Remark (no further linear relation of this kind).* Columns give the same two equations by (iv). Counting, for a fixed symbol $s$, its
occurrences in a row gives again (R1), (R2): by symmetry among the symbols of $D$ and among those outside $D$, the probability that a cell of a
given class equals $s$ is the class probability divided by $d$ (for $s\in D$), or its complement divided by $n-d$. So the first moments leave a
one-parameter family; this is the "missing relation" of `[O]` §3. (This remark is a description of what was tried, not a theorem that no other
exact relation exists.)

### 2.2 The natural inequalities are two statements

Put $\delta_m:=\dfrac dn-a_m$ ("deficit" of a mixed cell) and $U_m:=\dfrac{d(n-1-m)+m}{(n-1)(n-m)}=\dfrac dn+\dfrac{m(n-d)}{n(n-1)(n-m)}$.

**Lemma 2.** Let $1\le m\le n-1$.

1. $b_m-\dfrac dn=\dfrac{m}{n-m}\,\delta_m$. Hence $b_m\ge\frac dn\iff a_m\le\frac dn\iff a_m\le b_m$. Call this **(I1)**.
2. For $m\ge2$: $r_m\le\frac{d-1}{n-1}\iff a_m\ge\frac{d-1}{n-1}\iff r_m\le a_m\iff b_m\le U_m\iff\delta_m\le\delta_1$. Call this **(I2)**.
   For $m=1$: $a_1=\frac{d-1}{n-1}$, $b_1=U_1$, $\delta_1=\frac{n-d}{n(n-1)}$ exactly.
3. (I1) and (I2) together imply $r_m\le a_m\le b_m$. If $r_m\le b_m$ and $n^2-2mn+m>0$, then
   $b_m\le\dfrac dn+\dfrac{m(n-d)}{n(n^2-2mn+m)}$; this bound is never better than $U_m$.
4. (I1) $\iff\Pr[A_{m+1}]\ge\Pr[A_m]\Pr[X_{m+1,m+1}\in D]$. (I2) $\iff$ under the measure conditioned on $X_{11}\in D$, the events
   $\{X_{1,m+1}\in D\}$ and $\{X_{22},\dots,X_{mm}\in D\}$ are non-negatively correlated.

*Proof.* 1. (R1) says that $d/n$ is the weighted mean of $a_m,b_m$ with weights $m,n-m>0$. 2. (R2) says that $\frac{d-1}{n-1}$ is the weighted mean
of $r_m,a_m$ with weights $m-1,n-m>0$; this gives the first three equivalences. By (R1), $a_m\ge\frac{d-1}{n-1}$ iff
$b_m\le\big(d-\frac{m(d-1)}{n-1}\big)/(n-m)=U_m$, and $\frac dn-\frac{d-1}{n-1}=\frac{n-d}{n(n-1)}$. For $m=1$, (R2) reads $1+(n-1)a_1=d$. 3. The first claim is
1 and 2. For the second insert $r_m\le b_m$ in the relation of Lemma 1: $b_m(n^2-2mn+m)\le d(n-2m)+m$, and
$\frac{d(n-2m)+m}{n^2-2mn+m}-\frac dn=\frac{m(n-d)}{n(n^2-2mn+m)}$; finally $(n-1)(n-m)-(n^2-2mn+m)=n(m-1)\ge0$. 4. The first is the definition of $b_m$ and
$\Pr[X_{m+1,m+1}\in D]=d/n$. For the second, $\Pr[X_{1,m+1}\in D\mid X_{11}\in D]=\frac{d-1}{n-1}$ (given $X_{11}\in D$, row 1 has $d-1$ symbols of $D$ in the other $n-1$ cells, which
are exchangeable), and $a_m=\Pr[X_{1,m+1}\in D\mid X_{11}\in D,\ X_{22},\dots,X_{mm}\in D]$. $\square$

So the inequality $r_m\le b_m$ suggested in `[O]` §3 is a consequence of the pair (I1), (I2), and its only use for upper bounds is
through (I2), which is stronger (item 3).

### 2.3 Exposing symbols: an exact formula for $b_m$

**Proposition 3.** For $1\le m\le n-1$,
$$b_m-\frac dn=\frac{n-d}{n\,(n-m)^2}\ \mathbb E\Big[\frac{n\,Y_m-m^2\,T_m}{n-T_m}\ \Big|\ A_m\Big].$$

*Proof.* Let $D$ be a uniform random $d$-set independent of $X$ (allowed by symbol symmetry). By Lemma 1, $\Pr[A_m\cap\{X_{ij}\in D\}]$ is the same for all $i,j>m$,
so $\Pr[A_{m+1}]=\mathbb E\big[\mathbf 1_{A_m}\,q_D\big]$, where $q_D$ is the fraction of the $(n-m)^2$ cells of $[m+1,n]^2$ containing a symbol of $D$. Given $X$ and $A_m$
(that is, $S_m\subseteq D$), the set $D\setminus S_m$ is a uniform $(d-T)$-subset of the $n-T$ other symbols ($T=T_m$). If $q$ denotes the fraction of cells of $[m+1,n]^2$
with a symbol in $S_m$, then $\mathbb E[q_D\mid X,A_m]=q+(1-q)\frac{d-T}{n-T}$, and
$$q+(1-q)\frac{d-T}{n-T}-\frac dn=\frac{n-d}{n-T}\Big(q-\frac Tn\Big).$$
A symbol $s$ occurs $n$ times in $X$, $m$ times in the rows $\le m$, $m$ times in the columns $\le m$, and $x_s$ times in $[m]^2$, hence $n-2m+x_s$ times in
$[m+1,n]^2$. So $q=\big(T(n-2m)+Y_m\big)/(n-m)^2$ and $q-\frac Tn=\frac{nY_m-m^2T}{n(n-m)^2}$. Divide $\Pr[A_{m+1}]$ by $\Pr[A_m]$. $\square$

*Check.* Verified with exact rational arithmetic on all $576$ and all $161280$ Latin squares of orders $4$ and $5$, every $d,m$ (independent brute-force
enumeration with fixed cells and fixed $D$). For $m=1$: $Y=T=1$, giving $b_1-\frac dn=\frac{n-d}{n(n-1)^2}$, in agreement with Lemma 2.

**Corollary 4.** (I1) holds, i.e. $b_m\ge d/n$, whenever $m^2\le n$.

*Proof.* $Y_m\ge m$ (the $m$ diagonal cells) and $T_m\le m$, so $nY_m-m^2T_m\ge m(n-m^2)\ge0$ pointwise. $\square$

(For $m^2>n$ the integrand can be negative, e.g. when $T_m=m$ and the diagonal symbols do not occur elsewhere in $[m]^2$, so (I1) is then a genuine
statement about averages.)

### 2.4 The extreme values of $d$

**Proposition 5.** (i) For $d=1$: $b_m=\frac1{n-m}$, $p_1=\frac1{n!}$, $a_m=r_m=0$; (I1) holds and (I2) holds with equality.
(ii) For $d=n-1$ and all $2\le m\le n-1$, (I2) holds. Here $\Pr[A_m]=\sum_{j=0}^m(-1)^j\binom mj\frac1{(n)_j}$ and $p_{n-1}=D_n/n!$ ($D_n$ = number of derangements).

*Proof.* (i) $A_m$ says that symbol 1 occupies $(1,1),\dots,(m,m)$; the positions of symbol 1 form a uniform random permutation matrix (column symmetry),
so $\Pr[A_m]=(n-m)!/n!$. The other cells of rows and columns $\le m$ cannot contain symbol 1.
(ii) Let $\pi(i)$ be the column of symbol $n$ in row $i$; $\pi$ is a uniform random permutation, $A_m=\{\pi(i)\ne i\ \forall i\le m\}$ (inclusion–exclusion gives the formula),
$1-r_m=\Pr[\pi(1)=2\mid A_m]$, $1-a_m=\Pr[\pi(1)=m+1\mid A_m]$. Let $\tau$ be the transposition $(2\ \ m+1)$. The map $\pi\mapsto\tau\circ\pi$ is injective and maps
$\{\pi\in A_m:\pi(1)=m+1\}$ into $\{\pi'\in A_m:\pi'(1)=2\}$: indeed $\pi'(1)=2$; $\pi'(2)=2$ would need $\pi(2)=m+1=\pi(1)$; and for $3\le i\le m$, $\pi'(i)=i$ would need $\pi(i)=i$.
So $1-a_m\le1-r_m$, i.e. $r_m\le a_m$, which is (I2) by Lemma 2. $\square$

The injection in (ii) moves a single symbol between two columns and is not an operation on Latin squares when more than one symbol is constrained;
I found no analogue for $2\le d\le n-2$.

### 2.5 (I2) is true-looking but too weak

**Proposition 6.** Suppose (I2) is used for every $m$, i.e. $p_d\le\prod_{m=0}^{n-1}U_m$ ($U_0=d/n$). Then for $2\le d\le n/2$
$$\ln\prod_{m=0}^{n-1}\frac{U_m}{d/n}\ \ge\ \frac n{8d}\,\ln\frac{2d}3,\qquad\text{so}\qquad\sum_{d=2}^{n/2}\ln\prod_m\frac{U_m}{d/n}\ \ge\ \Big(\frac1{16}-o(1)\Big)n\ln^2n .$$
Consequently the bound $\prod_dn!\prod_mU_m$ exceeds $\prod_dn!(d/n)^n=e^{n^2(\ln n-2)+n\ln n+O(n)}$ by a factor $e^{\Omega(n\ln^2n)}$: (I2) alone, and a fortiori
$r_m\le b_m$ alone, cannot give any coefficient of $n\ln n$.

*Proof.* $U_m/(d/n)=1+x_m$, $x_m=\frac{m(n-d)}{d(n-1)(n-m)}$. For $m\ge n/2$, $d\le n/2$: $x_m\ge\frac{n}{4dj}$ with $j=n-m$. On $[0,1]$, $\ln(1+x)\ge x\ln2\ge x/2$, so
$\ln(1+x_m)\ge\frac12\min(x_m,1)\ge\frac n{8dj}$ for the integers $j$ with $\frac n{4d}\le j\le\frac n2$. Their reciprocals sum to at least
$\ln\frac{\lfloor n/2\rfloor+1}{\lceil n/(4d)\rceil}\ge\ln\frac{n/2}{n/(4d)+1}\ge\ln\frac{2d}3$ (as $4d/n\le2$). Finally $\sum_{d\le n/2}\frac{\ln(2d/3)}{d}=(\frac12-o(1))\ln^2n$. $\square$

(The loss comes from the last steps: $U_m-\frac dn\approx\frac{(n-d)}{n^2}\cdot\frac{m}{n-m}$, while the truth should be $\approx\frac{(n-d)}{n^2}\cdot\frac mn$. For $m\le(1-\varepsilon)n$, (I2) would give
$\Pr[A_m]\le(d/n)^me^{O_\varepsilon(n/d)}$, which is of the right shape, but $p_d\le\Pr[A_{(1-\varepsilon)n}]$ loses $(d/n)^{\varepsilon n}$.)

### 2.6 What would suffice

**Hypothesis $\mathcal D(C,d_0)$.** For all large $n$, all $d_0\le d\le n-1$ and all $1\le m\le n-1$:
$$\delta_m=\frac dn-a_m\ \le\ C\,\frac{(n-d)(n-m)}{n^3}.$$
By Lemma 2 and Proposition 3 this is the same as each of
$$b_m\le\frac dn+C\frac{m(n-d)}{n^3},\qquad
r_m\le\frac{dm/n-1+C(n-d)(n-m)^2/n^3}{m-1},\qquad
\mathbb E\Big[\frac{nY_m-m^2T_m}{n-T_m}\Big|A_m\Big]\le C\,\frac{m(n-m)^2}{n^2}.$$
(The second form is (R2) solved for $r_m$.) The Godsil–McKay extrapolation $p_d\sim(d/n)^ne^{n/(2d)-1/2}$ corresponds to $C=1+o(1)$.

**Proposition 7 (conditional).** If $\mathcal D(C,d_0)$ holds with constants $C$ and $d_0$, then
$$\ln L_n\le n^2(\ln n-2)+\Big(1+\frac C2\Big)n\ln n+O_{C,d_0}(n).$$
In particular $C=1$ gives $\frac32$, and the coefficient is $<3.26$ iff $C<4.52$.

*Proof.* For $d\ge d_0$: $b_0=d/n$ and $b_m\le\frac dn\big(1+\frac{Cm(n-d)}{dn^2}\big)$, so
$p_d\le(d/n)^n\exp\big(\frac{C(n-d)}{dn^2}\binom n2\big)\le(d/n)^ne^{Cn/(2d)}$ and $\ln(n!p_d)\le\ln n!+n\ln\frac dn+\frac{Cn}{2d}$.
For $d<d_0$: by Brègman's theorem (L. M. Brègman, *Some properties of nonnegative matrices and their permanents*, Soviet Math. Dokl. 14 (1973), 945–949:
a $0$–$1$ matrix with row sums $r_1,\dots,r_n$ has permanent at most $\prod_i(r_i!)^{1/r_i}$), $\ln\mathrm{pm}(G_i)\le\frac nd\ln d!\le n\ln d\le\ln n!+n\ln\frac dn+n$, using $n!\ge(n/e)^n$.
By Section 1, $\ln L_n\le\sum_{d=1}^n\big(\ln n!+n\ln\frac dn\big)+d_0n+\frac{Cn}2\sum_{d\le n}\frac1d=2n\ln n!-n^2\ln n+\frac C2n\ln n+O(n)$, and
$\ln n!=n\ln n-n+\frac12\ln n+O(1)$. $\square$

*Variant (uses Theorem A of `[O]`, which is unrefereed).* If the hypothesis is only known for $d\ge n^{a}$, $0<a<1$, use for $d<n^a$ the row bound of `[O]` §2.4,
$H(\sigma_i\mid\sigma_{<i})\le n(\ln d-1)+(K_0^*-I(\theta))\frac nd+\ln d+O_\theta(1+n/d^2)$. The same summation gives the coefficient
$1+a\,(K_0^*-I(\theta))+(1-a)\frac C2$ ($K_0^*-I(1)\approx1.752$); for $C=1$ this is $\frac32+1.26\,a$ (compare $\frac32+1.53\,a$ in `[B]`, which uses the older row bound).

## 3. Exact computations ($n\le7$)

Method. Representatives of all isotopy classes of Latin squares of orders $3,\dots,7$ ($1,2,2,22,564$ classes; B. McKay's lists). For each
representative, all choices of $m$ cells in distinct rows and columns were enumerated, with the number $t$ of distinct symbols on them (and on them plus one
further cell of each class of Lemma 1); a class is weighted by its size $(n!)^3/|\mathrm{Aut}|$. The class sizes add up to
$L_3,\dots,L_7=12,\ 576,\ 161280,\ 812851200,\ 61479419904000$ (the known values). Probabilities are then exact rationals,
$\Pr[A_m]=\mathbb E[(d)_t/(n)_t]$. Orders $4,5$ were also done by direct enumeration of all squares with fixed cells and fixed $D$.

**Checks of the proved statements.** (R1), (R2) and the relation of `[O]` §3 hold exactly for all $n\le7$, $d$, $m$ ($9+16+25+36$ triples for $n=4,\dots,7$);
Proposition 3 exactly for $n=4,5$; $p_1=1/n!$; $p_{n-1}=D_n/n!$ ($3/8,\ 11/30,\ 53/144,\ 103/280$); (I2) for $d=n-1$ and $n\le80$ from the formula of Proposition 5.

**Tested inequalities.**

| statement | uniform square, $n\le7$ | each isotopy class separately, $n\le7$, $d\ge2$ |
|---|---|---|
| (I1) $b_m\ge d/n$ ($\iff a_m\le b_m$) | true in all cases | true in all cases |
| (I2) $r_m\le\frac{d-1}{n-1}$ ($\iff r_m\le a_m\iff b_m\le U_m$) | true in all cases | true in all cases |
| $r_m\le b_m$ | true in all cases | true in all cases |
| $b_m\le b_{m+1}$ | true in all cases | **false** (1 case for $n=5$, 4 for $n=6$, 24 of 16920 for $n=7$) |
| $r_m\le\frac{n(d-1)}{d(n-1)}a_m$ | — | **false** (e.g. $n=6,d=3,m=5$: ratio $1.027$) |
| $\mathcal D$ with $C=\frac{n^2}{(n-1)^2}$, i.e. $\delta_m\le\delta_1\frac{n-m}{n-1}$ | true for $d\ge3$; **false for $d=2$** | not tested |

"Each class separately" means: $X$ = a fixed Latin square with independent uniform permutations of rows, columns and symbols.
The uniform column is exact rational arithmetic; the per-class column is floating point with tolerance $10^{-12}$, over the triples with $\Pr[A_m]>0$.
The scripts are short and were not added to the repository.

**Exact values for $n=7$.** $C'_m:=\dfrac{\delta_m}{\delta_1}\cdot\dfrac{n-1}{n-m}$ ($\mathcal D$ with $C=n^2/(n-1)^2$ says $C'_m\le1$; (I2) says $C'_m\le\frac{n-1}{n-m}$; (I1) says $C'_m\ge0$).
"ratio" $=p_d/\big((d/n)^ne^{n/(2d)-1/2}\big)$.

| $d$ | $p_d$ | ratio | $b_1,\dots,b_6$ | $C'_1,\dots,C'_6$ |
|---|---|---|---|---|
| 1 | $1/5040$ | 8.135 | $\frac16,\frac15,\frac14,\frac13,\frac12,1$ | 1, 1.2, 1.5, 2, 3, 6 |
| 2 | $4061/5559120$ | 1.347 | $\frac{11}{36},\frac{18}{55},\frac{9281}{26472},\frac{31358}{83529},\frac{50913}{125432},\frac{8122}{16971}$ | 1, 1.047, 1.090, 1.130, 1.211, **1.620** |
| 3 | $48649/9265200$ | 1.015 | $\frac49,\frac{23}{50},\frac{96363}{202952},\frac{47075}{96363},\frac{283189}{564900},\frac{145947}{283189}$ | 1, 0.990, 0.971, 0.944, 0.916, 0.911 |
| 4 | $49831/1737225$ | 0.991 | $\frac7{12},\frac{104}{175},\frac{277255}{458848},\frac{34004}{55451},\frac{1267849}{2040240},\frac{797296}{1267849}$ | 1, 0.960, 0.919, 0.878, 0.840, 0.804 |
| 5 | $141959/1235360$ | 0.992 | $\frac{13}{18},\frac{237}{325},\frac{256353}{348548},\frac{1709887}{2307177},\frac{5104221}{6839548},\frac{1277631}{1701407}$ | 1, 0.942, 0.891, 0.845, 0.806, 0.769 |
| 6 | $103/280$ | 0.996 | $\frac{31}{36},\frac{134}{155},\frac{465}{536},\frac{1214}{1395},\frac{2119}{2428},\frac{1854}{2119}$ | 1, 0.929, 0.873, 0.826, 0.786, 0.748 |

Other orders: $p_d$ for $n=6$: $\frac1{720},\frac1{210},\frac{61}{2352},\frac{82}{735},\frac{53}{144}$ (ratios $5.32,1.28,1.007,0.990,0.994$);
$n=5$: $\frac1{120},\frac{19}{840},\frac{59}{560},\frac{11}{30}$ (ratios $3.52,1.043,0.971,0.988$); $n=4$: $\frac1{24},\frac18,\frac38$.
Failures of $C'_m\le1$ for $d=2$: $n=4$, $m=3$ ($C'=1.5$); $n=6$, $m=2,\dots,5$ (up to $1.538$); $n=7$, $m=2,\dots,6$ (up to $1.620$); $n=5$, $m=2$ ($1.016$).

## 4. Sampling for $n=10,12,16$ (NOT rigorous, NOT exact)

Jacobson–Matthews chain, $1.6\cdot10^6$ squares per order, $1500$ random placements of the diagonal per square; $\Pr[A_m]$ estimated as the mean of $(d)_{T_m}/(n)_{T_m}$.
The samples are correlated and the chain is only approximately stationary; these numbers are evidence only.

* (I1) and (I2): no violation beyond noise for $n=10,12$ (all $d\ge2$) and $n=16$ ($d\ge6$; smaller $d$ had too few hits).
* $C'_m$ exceeds $1$ for small $d$ and the excess grows with $n$: $d=3$: $\max_mC'_m\approx1.08$ ($n=10$), $1.16$ ($n=12$); $d=4$: $\approx1.009$ ($n=12$);
  $d=2$: $2.05$, $2.48$. For $d\ge5$ ($n=10,12$) and $d\ge6$ ($n=16$) $C'_m$ decreases from $1$ to about $0.82$–$0.97$.
* $p_d/\big((d/n)^ne^{n/(2d)-1/2}\big)$: within $0.6\%$ of $1$ for $d\ge5$ ($n=10$), $d\ge6$ ($n=12$), $d\ge7$ ($n=16$); for $d=2,3,4$: $1.74,1.08,1.01$ ($n=10$) and $2.20,1.13,1.03$ ($n=12$).

Reading: the constant $\frac12$ in the exponent is not right for bounded $d$ (for $d=1$ it is exactly $1$: $p_1=1/n!$), so a hypothesis of type $\mathcal D$ with $C$ near $1$
can only be expected for $d\ge d_0$ with $d_0$ large (or growing); bounded $d$ cost $O(n)$ each and do not matter (Proposition 7).

## 5. What remains open, and why

1. **(I1) and (I2) for all $n$.** Both are correlation inequalities between cells in different rows and columns (Lemma 2.4). Proved here: (I1) for $m\le\sqrt n$;
   (I2) for $d\in\{1,n-1\}$; both for $n\le7$ (and per isotopy class). They appear to hold for every single Latin square with random relabelling, which makes them
   natural combinatorial conjectures, but I have no proof. (I1) is a lower bound on $p_d$ and is useless for the upper coefficient; (I2) is too weak (Proposition 6).
2. **The needed statement** is $\mathcal D(C,d_0)$: the deficit $\delta_m=\frac dn-\Pr[X_{1,m+1}\in D\mid A_m]$ equals $\frac{n-d}{n(n-1)}$ at $m=1$ and must *decay linearly*,
   $\delta_m\lesssim C\,\delta_1(1-\frac mn)$. Equivalently: given $A_m$, the expected number of $D$-symbols in the first $m$ cells of row 1 is at most $\frac{dm}n+C\frac{(n-d)(n-m)^2}{n^3}$,
   while conditioning on $X_{11}\in D$ alone gives $\frac{dm}n+\frac{(n-d)(n-m)}{n(n-1)}$. So the conditioning on the *other* diagonal cells $X_{22},\dots,X_{mm}$ must remove a factor
   $1-\frac mn$ of the surplus; (I2) only says that it does not increase it.
3. **Why the exact relation does not help near $m=n$.** In $b_m(n-m)^2=d(n-2m)+m+m(m-1)r_m$ an error $\eta$ in $r_m$ changes $b_m$ by $\eta\,m(m-1)/(n-m)^2$.
   To get $b_m$ within $O\big(\frac{m(n-d)}{n^3}\big)$ one needs $r_m$ within $O\big(\frac{(n-d)(n-m)^2}{n^3m}\big)$, i.e. $o(1/n)$ relative precision on an $O(1/n)$ correction once $n-m=o(n)$.
   Symbol exposure (Proposition 3) has the same feature: $Y_m\approx m^2T_m/n$ must be known to additive precision $O(T_m(1-\frac mn)^2)$.
4. **Why no proof was found.** $\delta_m$ measures the dependence between a cell of row 1 and cells of rows $2,\dots,m$. The symmetries give first moments only (Lemma 1 and the Remark);
   switching/injection arguments work when one symbol is constrained (Proposition 5) but not for a set $D$ of symbols; and the known joint information on two rows
   (intercalate counts, `[KSS]` as used in `[O]`) is not of the required precision. This is the obstacle already named in `[O]` §5, now in the quantitative form of item 2.
5. Candidate inequalities that are **false** and should not be attempted: $\delta_m\le\delta_1\frac{n-m}{n-1}$ for all $d\ge2$ (false for $d=2$; sampling suggests false for $d=3,4$ at $n\ge10$);
   monotonicity of $b_m$ per isotopy class; $r_m\le\frac{n(d-1)}{d(n-1)}a_m$.

## 6. Summary

1. No coefficient below $3.26$ is proved by the sequential route; the rigorous value remains $\frac32+K_0^*-I(\theta)<3.26$ (`[O]`, Theorem A).
2. Proved: the first-moment relations are exactly (R1), (R2); all single-cell probabilities given $A_m$ depend on one unknown.
3. Proved: $r_m\le a_m\iff r_m\le\frac{d-1}{n-1}\iff b_m\le U_m$ (I2); $a_m\le b_m\iff b_m\ge\frac dn$ (I1); $r_m\le b_m$ follows from both.
4. Proved: $b_m-\frac dn=\frac{n-d}{n(n-m)^2}\mathbb E[\frac{nY_m-m^2T_m}{n-T_m}\mid A_m]$; hence (I1) for $m\le\sqrt n$.
5. Proved: (I2) for $d=1$ and $d=n-1$.
6. Proved: (I2) for all $m$ gives a bound off by $e^{\Omega(n\ln^2n)}$, so neither (I2) nor $r_m\le b_m$ can improve the coefficient.
7. Proved (conditional): $\delta_m\le C(n-d)(n-m)/n^3$ for $d\ge d_0$ implies coefficient $1+\frac C2$ ($<3.26$ iff $C<4.52$; $\frac32$ for $C=1$).
8. Exact, $n\le7$: (I1), (I2), $r_m\le b_m$ hold always, also per isotopy class; the sharp $C$ fails for $d=2$.
9. Sampling, $n=10,12,16$ (not rigorous): (I1), (I2) hold; $p_d$ matches $(d/n)^ne^{n/(2d)-1/2}$ within $1\%$ for $d\ge5$–$7$, not for $d\le4$.
10. Open: (I1), (I2) in general, and the linear decay of the deficit $\delta_m$ (item 5.2), which is the precise missing estimate.
