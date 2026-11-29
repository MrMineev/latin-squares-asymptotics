# Latin squares with a restricted diagonal: direct counting

Notation. $L_n$ = number of Latin squares of order $n$; $X$ = uniform random Latin square; $(x)_m=x(x-1)\cdots(x-m+1)$;
$\pi_s$ = the permutation with $X_{r,\pi_s(r)}=s$ (position of symbol $s$). $D=\{1,\dots,d\}$,
$p_d=\Pr[X_{11},\dots,X_{nn}\in D]$. For a word $w\in[n]^n$: $F_s=w^{-1}(s)$, $\lambda_s=|F_s|$, and the *type* of $w$
is the multiset of the non-zero $\lambda_s$ (a partition of $n$ with $\ell(w)$ parts). `[P]` = `writeup/latin_squares.tex`,
`[O]` = `research/routes/latin_route_other.md`, `[B]` = `research/routes/latin_route_bethe.md`.
$K_0^*<2.029$, $I(\theta)$ as in `[O]` ($I(0.99)>0.2719$).

## 0. Outcome

**The Diagonal Statement is not proved, and this line of attack gives no unconditional bound on $p_d$.**

| | statement | status |
|---|---|---|
| Thm 1 | $\ln L_n\le n^2(\ln n-2)+\big(1+\tfrac{\ln 2}2+K_0^*-I(\theta)\big)n\ln n+O_\theta(n)$; coefficient $<3.104$ | proved, given Theorem A of `[O]` (whose constant $I(0.99)>0.2719$ is a floating-point Riemann sum; without it the coefficient is $1+\frac{\ln2}2+K_0^*<3.376$); it is a remark (Brégman on the rows $d>n/2$), not a result on the diagonal |
| Prop 2–3 | $n!\,q_d=\mathbb E\,\mathrm{per}(P_1+\dots+P_d)$ for $d$ **independent** uniform permutation matrices, and $q_d\le(d/n)^n\exp\big(\tfrac n{2d}+\tfrac n{d(d-1)}\big)$ | proved |
| Conj Q | $p_d\le q_d$, i.e. the expected permanent of $d$ rows of a random Latin square is at most that of $d$ independent permutations | open; exact check $n\le7$, all $d$ |
| Conj P | $\Pr[\operatorname{diag}X=w]\le\prod_s 1/(n)_{\lambda_s}$ for $n\ge4$ (implies Q) | open; exact check $4\le n\le7$, all types; **false for $n=3$** |
| Thm 4 | Q $\Rightarrow$ $\ln L_n\le n^2(\ln n-2)+\tfrac32n\ln n+O(n)$; with slack $K^{n/d}n^{\gamma}$ on $d\ge n^a$: coefficient $1+\gamma+(1-a)(\tfrac12+\ln K)+a(K_0^*-I(\theta))$ | proved (conditional) |
| Prop 5 | Q for $d\in\{1,n-1,n\}$; P for the cases decided by symmetry | proved |
| §6 | $r_m\le d/n\le b_m$ (stronger than the open $r_m\le b_m$ of `[O]` §3) | exact check $n\le6$; not proved |

## 1. An unconditional remark: Brégman on the dense rows

**Theorem 1.** For every fixed $\theta\in(0,1)$,
$$\ln L_n\le n^2(\ln n-2)+\Big(1+\frac{\ln2}2+K_0^*-I(\theta)\Big)n\ln n+O_\theta(n),\qquad 1+\tfrac{\ln 2}2+K_0^*-I(0.99)<3.104 .$$

*Proof.* $\ln L_n=\sum_iH(\sigma_i\mid\sigma_{<i})$, and with $d=n-i+1$ two bounds hold for each row.
(a) Brégman: $H(\sigma_i\mid\sigma_{<i})\le\mathbb E\ln\mathrm{pm}(G_i)\le\frac nd\ln d!\le n(\ln d-1)+\frac n{2d}\ln(2\pi d)+\frac n{12d^2}$.
(b) `[O]` §2.4 (proof of Theorem A): for $d\ge d_0(\theta)$ and large $n$,
$H(\sigma_i\mid\sigma_{<i})\le n(\ln d-1)+(K_0^*-I(\theta))\frac nd+\ln d+O_\theta(1+\frac n{d^2})$; for $d<d_0(\theta)$ the bound is $n(\ln d-1)+O_\theta(n)$.
Use (a) for $d>n/2$ and (b) for $d\le n/2$. $\sum_{d\le n}n(\ln d-1)=n\ln n!-n^2=n^2(\ln n-2)+\frac12n\ln n+O(n)$.
$\sum_{d\le n/2}\ln d\le\frac n2\ln n$. $\sum_{d\le n/2}(K_0^*-I)\frac nd\le(K_0^*-I)n(\ln n+1)$.
With $m=\lfloor n/2\rfloor\ge\frac{n-1}2$: $\sum_{m<d\le n}\frac1d\le\ln\frac nm\le\ln2+\frac2n$ ($n\ge2$), so
$\sum_{d>n/2}\frac n{2d}\ln(2\pi d)\le\frac n2\ln(2\pi n)(\ln2+\frac2n)=\frac{\ln2}2n\ln n+O(n)$. The remaining terms are $O_\theta(n)$.
Total coefficient: $\frac12+\frac12+\frac{\ln 2}2+K_0^*-I(\theta)$; numerically $1+0.3466+2.029-0.2719=3.1037$. $\square$

The gain over $3.26$ is $\frac12(1-\ln2)=0.153$: for $d=\delta n$ the row bound of `[P]` has the term $\ln d$ and Brégman has $\frac1{2\delta}\ln n$,
which is smaller exactly when $\delta>\frac12$ (the conjectured truth is $\frac12\ln n$ for every $\delta$).

## 2. Exact structure of the diagonal problem (proved)

**Proposition 2.** (i) $\Pr[\operatorname{diag}X=w]$ depends only on the type of $w$.
(ii) Let $Z$ be the conjugate square ($Z_{r,s}=c\iff X_{r,c}=s$; it is uniform). Then
$\Pr[\operatorname{diag}X=w]=\frac1{n!}\Pr[\text{the entries }Z_{r,w_r},\ r=1..n,\text{ are distinct}]$.
(iii) For independent uniform permutations $\pi'_1,\dots,\pi'_d$ with matrices $P'_s$,
$$\mathbb E\,\mathrm{per}(P'_1+\dots+P'_d)=n!\,q_d,\qquad q_d:=\sum_{w\in[d]^n}\prod_{s=1}^d\frac1{(n)_{\lambda_s(w)}},$$
while for the symbol matrices $P_s$ of $X$: $\mathbb E\,\mathrm{per}(P_1+\dots+P_d)=\mathbb E\,\mathrm{pm}(G_D)=n!\,p_d=n!\sum_{w\in[d]^n}\Pr[\forall s:\pi_s|_{F_s}=\mathrm{id}]$.

*Proof.* (i) The law of $X$ is invariant under simultaneous permutation of rows and columns and under permutation of symbols.
(ii) $X_{rr}=w_r\iff Z_{r,w_r}=r$. For a bijection $\tau:[n]\to[n]$ let $B_\tau=\{Z_{r,w_r}=\tau(r)\ \forall r\}$. Relabelling the entries of $Z$ by $\tau^{-1}$
preserves uniformity, so $\Pr[B_\tau]=\Pr[B_{\mathrm{id}}]$; the $B_\tau$ are disjoint with union $\{Z_{r,w_r}\text{ distinct}\}$.
(iii) For any permutations, $\mathrm{per}(\sum_sP_s)=\sum_\tau\prod_c\sum_s\mathbf 1[\pi_s(c)=\tau(c)]=\sum_\tau\sum_{w\in[d]^n}\prod_s\mathbf 1[\pi_s=\tau\text{ on }F_s(w)]$.
For independent uniform permutations the expectation of the product is $\prod_s1/(n)_{\lambda_s}$. For the Latin square, replacing $X$ by its
column relabelling by $\tau^{-1}$ shows that every $\tau$ contributes as $\tau=\mathrm{id}$, and $\pi_s=\mathrm{id}$ on $F_s$ for all $s\le d$ means $\operatorname{diag}X=w$. $\square$

So $1/(n)_{\lambda_s}=\Pr[\pi_s|_{F_s}=\mathrm{id}]$ exactly, and **P says that the events $E_s=\{\pi_s$ fixes $F_s\}$ ($F_s$ disjoint) are negatively
correlated; Q says the same after summing over $w\in[d]^n$**. In the form (ii): the sets $S_s=Z(F_s,s)$ are uniform $\lambda_s$-subsets, and P says that
they are pairwise disjoint with probability at most that for independent uniform subsets, $n!/\prod_s(n)_{\lambda_s}$.

**Proposition 3.** With $a_j=n^j/(n)_j$ and $(\lambda_s)\sim\mathrm{Mult}(n;\frac1d,\dots,\frac1d)$:
$$q_d=\Big(\frac dn\Big)^n\mathbb E\prod_{s=1}^da_{\lambda_s}\ \le\ \Big(\frac dn\Big)^n\Big[(1-\tfrac1d)^n\sum_{j\le n}\frac{(n/(d-1))^j}{j!}\Big]^d\le\Big(\frac dn\Big)^n\exp\Big(\frac n{2d}+\frac n{d(d-1)}\Big)\quad(d\ge2),$$
and $q_1=1/n!$, $q_d\ge(d/n)^n$.

*Proof.* The number of $w$ with given $(\lambda_s)$ is $n!/\prod\lambda_s!=d^n\Pr[\mathrm{Mult}=\lambda]$, and $1/(n)_j=a_jn^{-j}$: this is the identity.
*Product inequality.* Claim: if $(\lambda_1,..,\lambda_k)$ are the first $k$ coordinates of a multinomial vector $\mathrm{Mult}(m;p_1,p_2,\dots)$ and $g\ge0$ is nondecreasing,
then $\mathbb E\prod_{s\le k}g(\lambda_s)\le\prod_{s\le k}\mathbb Eg(\lambda_s)$. Induction on $k$: given $\lambda_1=j$, $(\lambda_2,..,\lambda_k)$ are the first coordinates of
$\mathrm{Mult}(m-j;p_2/(1-p_1),\dots)$; put $\varphi(m')=\mathbb E_{m'}\prod_{2\le s\le k}g(\lambda_s)$ for this family. Adding one ball increases one coordinate, so $\varphi$ is
nondecreasing. Then $\mathbb E\prod_{s\le k}g(\lambda_s)=\mathbb E[g(\lambda_1)\varphi(m-\lambda_1)]\le\mathbb Eg(\lambda_1)\,\mathbb E\varphi(m-\lambda_1)$ (Chebyshev's inequality for a nondecreasing and a
nonincreasing function of one variable), and $\mathbb E\varphi(m-\lambda_1)=\mathbb E\prod_{2\le s\le k}g(\lambda_s)$, to which the induction hypothesis applies.
$a_j$ is nondecreasing. For $J\sim\mathrm{Bin}(n,p)$, $p=\frac1d$: $\mathbb Ea_J=\sum_j\binom njp^j(1-p)^{n-j}\frac{n^j(n-j)!}{n!}=(1-p)^n\sum_{j\le n}\frac{(np/(1-p))^j}{j!}\le(1-p)^ne^{np/(1-p)}$.
Finally $d[\ln(1-x)+\frac x{1-x}]_{x=1/d}=\sum_{k\ge2}(1-\frac1k)d^{1-k}\le\frac1{2d}+\frac1{d(d-1)}$. $\square$

Checks (exact rational arithmetic): (iii) by brute force over all $d$-tuples of permutations for $(n,d)=(3,1),(3,2),(3,3),(4,2)$; the bound of Prop. 3 for
all $2\le d\le n\le40$ and $n=60,100$. Also $\ln q_d-n\ln\frac dn-\frac n{2d}=7.08,\ 0.76,\ 0.18,\ 0.007,\ 0.002$ for $n=100$, $d=2,5,10,50,100$.

## 3. The two conjectures and the exact data

> **Conjecture Q.** $p_d\le q_d$ for all $1\le d\le n$: $\ \mathbb E\,\mathrm{per}\big(\textstyle\sum_{s\le d}P_s\big)\le\mathbb E\,\mathrm{per}\big(\sum_{s\le d}P'_s\big)$ (Latin rows versus independent permutations).
>
> **Conjecture P.** For $n\ge4$ and every $w\in[n]^n$: $\Pr[\operatorname{diag}X=w]\le\prod_s1/(n)_{\lambda_s}$. (P $\Rightarrow$ Q by summing over $w\in[d]^n$.)

Heuristic size (not proved): $p_d\approx(d/n)^ne^{n/(2d)-1/2}$ and $q_d\approx(d/n)^ne^{n/(2d)}$, so Q should hold with a factor about $e^{1/2}$ to spare for $d\gg\sqrt n$.

**Exact computation.** For every reduced Latin square $Z$ of order $n\le7$ ($1,4,56,9408,16\,942\,080$ squares for $n=3..7$) and every column permutation $\alpha$, the
type of the diagonal of $Z\circ\alpha$ was recorded. The count is invariant under row and column permutations, so the average over reduced squares is the average over all squares.
$\rho(\lambda):=\Pr[\operatorname{diag}X=w]\prod_s(n)_{\lambda_s}$ for $w$ of type $\lambda$; P says $\rho\le1$.

| $n$ | $\rho$ by type |
|---|---|
| 3 | $(3)$: 1; $(2,1)$: 0; $(1^3)$: **2.25** |
| 4 | $(4)$: 1; $(3,1)$: 0; $(2,2)$: 1; $(2,1,1)$: 0.667; $(1^4)$: 0.889 |
| 5 | $(5)$: 1; $(4,1)$: 0; $(3,2)$: 0.357; $(3,1,1)$: 0.893; $(2,2,1)$: 0.595; $(2,1^3)$: 0.496; $(1^5)$: 0.930 |
| 6 | $(6)$: 1; $(5,1)$: 0; $(4,2)$: 0.551; $(4,1,1)$: 0.735; $(3,3)$: 0.327; $(3,2,1)$: 0.490; $(3,1^3)$: 0.563; $(2^3)$: 0.765; $(2,2,1,1)$: 0.612; $(2,1^4)$: 0.624; $(1^6)$: 0.617 |
| 7 | $(7)$: 1; $(6,1)$: 0; $(5,2)$: 0.501; $(5,1,1)$: 0.700; $(4,3)$: 0.340; $(4,2,1)$: 0.465; $(4,1^3)$: 0.518; $(3,3,1)$: 0.536; $(3,2,2)$: 0.603; $(3,2,1,1)$: 0.591; $(3,1^4)$: 0.608; $(2^3,1)$: 0.589; $(2,2,1^3)$: 0.606; $(2,1^5)$: 0.625; $(1^7)$: 0.662 |

($e^{-1/2}=0.607$.) $n!\,p_d$ and $q_d/p_d$ (Q says $q_d/p_d\ge1$):

| $n$ | $n!\,p_d$, $d=1..n$ | $q_d/p_d$, $d=1..n$ |
|---|---|---|
| 3 | 1, 2, 6 | 1, 2, 1.722 |
| 4 | 1, 3, 9, 24 | 1, 1.667, 1.833, 1.760 |
| 5 | 1, 2.714, 12.643, 44, 120 | 1, 2.211, 1.993, 1.825, 1.743 |
| 6 | 1, 3.429, 18.673, 80.327, 265, 720 | 1, 2.042, 2.003, 1.854, 1.770, 1.722 |
| 7 | 1, 3.682, 26.464, 144.569, 579.162, 1854, 5040 | 1, 2.173, 2.057, 1.879, 1.789, 1.739, 1.707 |

For $n=7$: $p_d\big/\big((d/n)^ne^{n/(2d)-1/2}\big)=8.14,\ 1.347,\ 1.015,\ 0.991,\ 0.992,\ 0.996,\ 1$. The values for $n\le6$ agree with `[O]`, `[B]`.

**Counterexample.** P is false for $n=3$: all 12 squares are isotopic to $\mathbb Z_3$, $\Pr[\operatorname{diag}=(1,2,3)]=\frac1{12}>\frac1{27}$. In particular the
sequential form "$\Pr[E_s\mid E_1,..,E_{s-1}]\le\Pr[E_s]$" fails ($X_{11}=1,X_{22}=2$ forces $X_{33}=3$), so a proof of P cannot be uniform in $n$: P needs "$n\ge4$" or a constant factor. Q holds for all $n\le7$ in the data.

## 4. What the conjectures give (proved, conditional)

**Theorem 4.** (a) If Q holds, then $p_d\le(d/n)^n\exp\big(\frac n{2d}+\frac n{d(d-1)}\big)$ for $d\ge2$ — the Diagonal Statement with error $\sum_d\frac n{d(d-1)}\le n$ — and
$$\ln L_n\le n^2(\ln n-2)+\tfrac32n\ln n+O(n).$$
(b) Let $0\le a<1$, $K\ge1$, $0\le\gamma\le\frac12$. If $p_d\le K^{n/d}n^{\gamma}q_d$ for $n^a\le d\le n$ and large $n$, then for every $\theta<1$
$$\ln L_n\le n^2(\ln n-2)+\Big(1+\gamma+(1-a)\big(\tfrac12+\ln K\big)+a\big(K_0^*-I(\theta)\big)\Big)n\ln n+O_\theta(n).$$
This is below the $3.104$ of Theorem 1 iff $\gamma+(1-a)(\frac12+\ln K)<\frac{\ln2}2+(1-a)(K_0^*-I)$, e.g. for $K\le e^{1.25}$ with $\gamma=0$, any $a<1$.
Example: Q for $d\ge n^{a}$ gives $\frac32+1.26\,a$; Q up to a factor $n^{\gamma}$ in the dense range $d\ge\varepsilon n$ only gives $2.76+\gamma$.

*Proof.* (a) Proposition 3 and $L_n\le\prod_dn!\,p_d$ (`[O]` Prop. B): $\sum_d\ln\big(n!(d/n)^n\big)=2n\ln n!-n^2\ln n=n^2(\ln n-2)+n\ln n+O(n)$, and
$\sum_{d\ge2}\big(\frac n{2d}+\frac n{d(d-1)}\big)\le\frac12n\ln n+n$; $p_1=1/n!$.
(b) Rows with $d\ge n^a$: $H(\sigma_i\mid\sigma_{<i})\le\ln(n!p_d)\le n(\ln d-1)+\frac12\ln(2\pi n)+\gamma\ln n+(\frac12+\ln K)\frac nd+\frac n{d(d-1)}+O(1)$; their sum contributes
$\big(\frac12+\gamma+(1-a)(\frac12+\ln K)\big)n\ln n+O(n)$ beyond $\sum n(\ln d-1)$. Rows with $d<n^a$: bound (b) in the proof of Theorem 1; they contribute
$a(K_0^*-I(\theta))n\ln n+O_\theta(n)$, since $\sum_{d<n^a}\ln d=O(n^a\ln n)$. Add $\frac12n\ln n$ from $\sum_dn(\ln d-1)$. $\square$

## 5. Cases that are proved

**Proposition 5.** (i) Q holds for $d=1$ (equality), $d=n$ and $d=n-1$.
(ii) $\Pr[E_s]=1/(n)_{\lambda_s}$; P holds with equality for constant $w$, and trivially for type $(n-1,1)$ (probability $0$).
(iii) For $F\not\ni j$, $|F|=\lambda\le n-1$, $t\ne s$: $\Pr[\pi_s|_F=\mathrm{id},\ X_{jj}=t]=\frac1{(n)_\lambda}\cdot\frac{n-\lambda-1}{(n-\lambda)(n-1)}\le\frac1{(n)_\lambda}\cdot\frac1n$.
(iv) $\Pr[X_{11}=1,\ X_{22}=X_{33}=2]=\frac{n-3}{n(n-1)^2(n-2)}\le\frac1n\cdot\frac1{n(n-1)}$ ($n\ge3$).

*Proof.* (i) $p_1=q_1=1/n!$; $p_n=1\le q_n$ because $a_j\ge1$. $d=n-1$, $n\ge3$: $a_j\ge1+\binom j2/n$ (as $\prod(1-x_i)^{-1}\ge1+\sum x_i$) and the $a$'s are $\ge1$, so
$\mathbb E\prod_sa_{\lambda_s}\ge1+\frac1n\mathbb E\sum_s\binom{\lambda_s}2=1+\frac1n\cdot(n-1)\binom n2\frac1{(n-1)^2}=\frac32$; hence $q_{n-1}\ge\frac32(1-\frac1n)^n\ge\frac32\cdot\frac8{27}=\frac49>\frac38\ge p_{n-1}$,
where $p_{n-1}=\#\text{derangements}/n!\le\frac38$ for $n\ge3$ (alternating series). For $n=2$, $d=1$.
(ii) $\pi_s$ is a uniform permutation. (iii) $\Pr[X_{jj}=s\mid\pi_s|_F=\mathrm{id}]=(n)_\lambda/(n)_{\lambda+1}=\frac1{n-\lambda}$, and given $\pi_s|_F=\mathrm{id}$ the other $n-1$ symbols are
exchangeable; the inequality is $n(n-\lambda-1)\le(n-1)(n-\lambda)$. (iv) $\Pr[X_{11}=X_{22}]=\frac1{n-1}$ and $\Pr[X_{11}=X_{22}=X_{33}]=\frac1{(n-1)(n-2)}$, so
$\Pr[X_{22}=X_{33}\ne X_{11}]=\frac{n-3}{(n-1)(n-2)}$; divide by $n(n-1)$ (choices of the two symbols); $n(n-3)\le(n-1)(n-2)$. $\square$

Symmetry decides exactly the patterns in which at most one unordered pair of cells with equal symbols is "free"; the first undecided quantity is
$\Pr[X_{11}=X_{22},\,X_{33}=X_{44}]$ (type $(2,2)$ on four cells), which is the two-pairs correlation named as the obstacle in `[O]`, `[B]`.

## 6. The relation $b_m$, $r_m$ of `[O]` §3: data and a limit

$A_m$ = first $m$ diagonal cells in $D$; $b_m=\Pr[X_{m+1,m+1}\in D\mid A_m]$, $r_m=\Pr[X_{12}\in D\mid A_m]$; proved in `[O]`:
$b_m(n-m)^2=d(n-2m)+m+m(m-1)r_m$.
**Exact data** ($n=4,5,6$, all $1\le d<n$, all $2\le m<n$; from the distribution of the number of distinct symbols on all partial permutation patterns of all reduced
squares): $r_m\le\frac dn\le b_m$ in every case (so the open inequality $r_m\le b_m$ holds there), and $b_m$ is increasing in $m$.
E.g. $n=6,d=3$: $\frac ndb_m=1,\,1.04,\,1.077,\,1.109,\,1.137,\,1.175$ ($m=0..5$) and $\frac ndr_m=0.615,\,0.664,\,0.712,\,0.759$ ($m=2..5$).

**Even $r_m\le d/n$ would not be enough** (proved computation): it gives $b_m\le\frac dn+\frac{m}{(n-m)^2}(1-\frac dn)$, a relative excess $\frac{m(n-d)}{d(n-m)^2}$, whose
sum over $m\le n-J$ is about $\frac{n-d}d\cdot\frac nJ$; with the trivial $b_m\le1$ for the last $J$ cells (a factor $(n/d)^J$) the best choice of $J$ gives
$p_d\le(d/n)^n\exp\big(O(n\sqrt{\ln(n/d)/d})\big)$ for $d\le n/2$, not $e^{O(n/d)}$; summed over $d$ this is of order $n^{3/2}$.
The identity amplifies errors in $r_m$ by $m^2/(n-m)^2$, so this relation needs $r_m$ to relative precision $O(1/d)$ for $m$ close to $n$.

## 7. Why Q is hard; what was tried

1. **Mechanism (heuristic).** Add one row: for a $k$-regular $B$ and a permutation matrix $P$, $\mathrm{per}(B+P)=\sum_{T,U}\mathrm{per}(B[T^c|U^c])\,\mathbf 1[\pi(T)=U]$.
   For an independent uniform $P$, $\Pr[\pi(T)=U]=1/\binom n{|T|}$ and $\mathbb E\,\mathrm{per}(B+P)=\sum_jm_{n-j}(B)/\binom nj$ ($m_k$ = number of $k$-matchings; exact).
   For a Latin row, $\pi$ avoids $B$, so $\Pr[\pi(T)=U]$ decreases with $e_B(T,U)$, while $\mathrm{per}(B[T^c|U^c])$ increases with it ($B[T^c|U^c]$ has $kn-2k|T|+e_B(T,U)$ edges).
   This negative correlation is the content of Q. Making it a proof needs the conditional law of a row given the others on sets $T,U$ of size about $n/d$,
   i.e. the same two-row information as before; the weight (number of completions) is not controlled.
2. **Chain rule over symbols.** $\Pr[\bigcap E_s]=\prod_s\Pr[E_s\mid E_{<s}]$; by exchangeability of the symbols $\ge s$ the needed step for a permutation word is
   $\Pr[X_{ss}<s\mid X_{tt}=t,\ t<s]\ge\frac{s-1}n$: a symbol already on the diagonal is at least as likely as average to appear on it again. True for $s=2$
   ($\frac1{n-1}$), false for $n=3,s=3$; for general $s$ it is again a two-cell statement under a conditioning of small probability.
3. **Reduction to one symbol.** Given $E_s$, column-permuting by $\pi_s$ gives a uniform square $X'$ with $s$ on the diagonal, independent of $\rho=\pi_s|_{F_s^c}$ (uniform), and
   the other events become $X'_{r,\rho^{-1}(r)}=w_r$: a random generalized diagonal inside a sub-array of a *unipotent* square. The class of squares changes, so no induction.
4. **Two-symbol switching.** For $s\le d<t$, given the 2-factor $\pi_s\cup\pi_t$ the orientations of its cycles are independent and uniform (`[B]` Prop. 4.1, applied to the conjugate square), so
   $\Pr[A_d\mid\text{rest}]=2^{-c'}$ or $0$, $c'$ = number of cycles meeting the diagonal. This is exact but only moves the question to the joint law of the
   cycle structure and the diagonal; typically most diagonal cells lie on one long cycle, so nothing like independence of cells follows.
5. **Moments of $Z=n-\ell$.** $\binom nkp_{n-k}=\mathbb E\binom Zk$. Only $p_n$, $p_{n-1}$, $p_1$ are known; I found no inequality between these binomial moments that bounds $p_d$ from above without information on the law of $Z$.
6. **Separate counts** (entropy/Brégman for squares with prescribed diagonal) lose $e^{\Theta(n\ln n)}$ against the needed $e^{O(n/d)}$, as stated in the task.

## 8. Open, in order of usefulness

* Q for $d\ge n^{a}$ (coefficient $\frac32+1.26a$), or Q up to $K^{n/d}$ with $\ln K<1.25$ (any improvement on $3.104$).
* Dense range only: $p_d\le C_\varepsilon n^{\gamma}(d/n)^n$ for $d\ge\varepsilon n$ with $\gamma<\frac{\ln 2}2\approx0.35$ (coefficient $2.76+\gamma$).
* P for $n\ge4$, or with a constant; the first undecided case is $\Pr[X_{11}=X_{22},X_{33}=X_{44}]\le\frac1{n(n-1)}\cdot$(const).
* $r_m\le d/n\le b_m$ (data $n\le6$).
