# A full matrix scan plus near-linear work on the bank

## Statement

Let $m,d\ge1$, $A\in\{-1,1\}^{d\times d}$ supplied entry by entry, $H=A/\sqrt d$, and $x_i\in\mathbb R^d$ for $1\le i\le m$. A deterministic algorithm selects **one** $s\in\{-1,1\}^d$ satisfying
$$
\|H\operatorname{diag}(s)x_i\|_\infty
 \le \|x_i\|_2\sqrt{2\log(4md)/d}\qquad\text{for all }i .
$$
It uses $O((d^2+md)\operatorname{polylog}(4md))$ exact-real operations. It reads $d^2$ signs and $md$ bank entries and pays for all preprocessing. Orthogonality is unnecessary. Given normalized Hadamard entries we take their signs. This meets the [H1 scan milestone](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and gives $\widetilde O(md)$ when $m\ge d$. The scan is too expensive for the full question, which includes $m=1$.

The model charges an operation for each exact scalar $+,-,\times,/$, comparison, square root, exponential and logarithm, with ordinary indexed access. In the [Walsh model](../../../drafts/deterministic-walsh-sign-selection.tex) with a cosh primitive, use $\exp z=\cosh z+\operatorname{sgn}(z)\sqrt{\cosh^2 z-1}$. Integers can be held as exact reals. The construction uses **registers with $md\,\mathrm{polylog}(4md)$ bits** for arithmetic on encoded integers. Indexing uses short indices. Constructing and unpacking these integers is charged. There is no unit-cost floor, bit extraction, table indexed by a large register, or dimension-dependent advice. Integer setup quantities of polynomial size can be rounded by doubling and binary search. This is an arithmetic result with very large constants. It does not give a comparable bit bound, floating-point algorithm, measured speedup, or a fast method to return arbitrary real transforms. It selects the mask. The final potential certifies the peak analytically.

We use the exponential potential of [Sao et al., Theorem 7.1](https://arxiv.org/html/2609.05641v1#S7) and two deterministic gradual walks, motivated by [Ghaffari, Grunau and Rozhoň](https://arxiv.org/abs/2311.13764). The [unpacked construction](walk_all.md) handles long products by blocking, then materializes groups. Here we keep a polynomial function of each block sum. It limits the number of large intermediate blocks. The [power-sum subroutine](powers.md) evaluates the polynomial for **all** bank and output pairs without expanding those pairs against each input coordinate. We state the precise interface next. The proof then needs only this interface and the elementary rough-signing lemma proved in [Section 2](walk_all.md#2-rough-signing-from-subset-sums).

## 1. Common subset queries

Use $M=2md$ and $L=\lceil\log(64M)\rceil\ge5$, with natural logarithms. Label the $M$ constraints by $r=(i,p,\sigma)$ with $p$ a row of $A$ and $\sigma=\pm1$. The working array has the form
$$
a_{rj}=(U_{i\sigma j}+V_{i\sigma j}A_{pj})/S .
$$
The integers $U,V$ and positive integer $S$ are polynomially bounded in $md$. They may change at each outer step. Consider disjoint sets $B$ of positions, a sign $\xi_j$ on each included position and
$$
y_{rB}=\sum_{j\in B}a_{rj}\xi_j .
$$
For a specified common subset $\mathcal B$ and a polynomial $P$ of degree $\mathrm{poly}(L)$ the subroutine computes every
$$
\sum_{B\in\mathcal B}P(y_{rB})
$$
in $O((d^2+md)\operatorname{poly}(L))$ operations. It suffices to get the integer power sums of $S y_{rB}$ for each degree, divide by the respective powers of $S$ and combine by the supplied coefficients. In [the subroutine's notation](powers.md#interface), take $X^0=U$, $X^1=V$, $P^0$ the all-ones matrix and $P^1=A$. The integer bound $J$ can be the maximum of $1$ and all absolute numerator entries, computed in $O(md)$ work. Constant terms use the block count. The words “common subset” matter. The set of blocks and the within-block signs must be the same for all $r$ in a call. Rowwise operations on the resulting $M$ scalars are allowed afterwards. We need only polynomially many calls in $L$.

## 2. An exactly capped polynomial in a merge tree

Given such an $a$ with $\sum_j a_{rj}^2\le1$ for each row and nonnegative weights $w_r$ of sum one, we will choose a sign direction $\xi$ with
$$
\sum_r w_r(a\xi)_r^2\le\sum_r w_r\sum_j a_{rj}^2,\qquad
|(a\xi)_r|\le D\quad\text{for every }r.
$$
The second-moment inequality has no error term. Set
$$
\eta=\frac{1}{10^4 L^4},\quad D=16L/\eta,\quad C_0=4D^2,\quad
N=C_0/\eta,\qquad
f(z)=F(z^2),\qquad F(v)=\eta\big[1-(1-v/C_0)^N\big].
$$
Here $N$ is an integer polynomial in $L$. Compute its polynomial coefficients by the binomial recurrence in $\mathrm{poly}(L)$ arithmetic. On $[0,C_0]$, $F$ is nonnegative, increasing and concave, $F(0)=0$, $F'(0)=1$ and $F\le\eta$. Hence $F(v)\le v$, and $F(v+w)\le F(v)+F(w)$ when the arguments are in range. For $v\ge\eta$ in this interval, $F(v)\ge\eta(1-e^{-1})>\eta/2$.

Pad with zero coordinates to a power of two less than $2d$. Merge consecutive blocks in a balanced binary tree of at most $2L$ levels, starting with singletons with signs $+1$. Maintain two invariants at each level, using the current signed block sums $y_{rB}$.
$$
\Phi_r=\sum_B f(y_{rB})\le2,\qquad
\sum_r w_r E_r\ \text{does not increase},\quad
E_r=\sum_B y_{rB}^2 .
$$
Initially $\Phi_r\le E_r\le1$. The first invariant is rowwise. The second concerns a single weighted sum of the true squares.

**Why the polynomial is always in range.** For a row define its excess to be
$$
B_r=\sum_B e(y_{rB}),\qquad e(x)=\max(0,|x|-1).
$$
It starts at zero. For a sibling pair whose two children are in range and a relative sign $t$,
$$
 e(x+ty)\le e(x)+e(y)+\frac2\eta(f(x)+f(y)).
$$
If both magnitudes are at most $1/2$ the left side vanishes. Otherwise one square exceeds $1/4\ge\eta$, so the last term on the right is at least one. Use $|z|\le1+e(z)$ and the triangle inequality. Summing this estimate before choosing signs shows the excess can rise by at most $4/\eta$ in one level, since $\Phi_r\le2$ at its start. At depth $j\le2L$ every proposed block has magnitude at most $1+4j/\eta\le D$. This proves both signs are safe to evaluate. The argument uses the cap only at already completed children. The next paragraph establishes the required cap invariant for the signs actually chosen.

For one sibling pair with values $x,y$ at row $r$, concavity and subadditivity give
$$
\mu=\frac{f(x+y)+f(x-y)}2\le F(x^2+y^2)\le f(x)+f(y),\qquad
c=\frac{f(x+y)-f(x-y)}2 .
$$
Taking the right child's sign $\tau=\pm1$ gives exactly $\mu+\tau c$. Each row of the matrix of these $c$ values over pairs has $\ell_1$ norm at most $\sum\mu\le\Phi_r\le2$, and $\max |c|\le\eta/2$, hence squared norm at most $\eta$. Any common subset sum of these columns uses two calls in Section 1. In one call keep right-child signs. In the other reverse them. A selected pair forms a single block and pairs are disjoint.

Apply the [rough-signing lemma](walk_all.md#2-rough-signing-from-subset-sums) with these fixed columns at this level. There are fewer than $2d$ of them. It chooses the same relative signs $\tau$ for all rows, with $|(c\tau)_r|\le1/(2L)$, using $\mathrm{poly}(L)$ common subset queries. Choose between $\tau$ and $-\tau$ to make the full weighted change
$$
\sum_r w_r\sum_{\rm pairs}2xy\,\tau_{\rm pair}
$$
nonpositive. For example, compute the two full proposed weighted energies by Section 1 with $P(z)=z^2$. The average is the old energy. A global reversal preserves the absolute bound on $c\tau$. Update the right-child signs. The capped sum rises by at most $1/(2L)$ per level, so it stays at most two. This proves both invariants. Ties throughout may take the first alternative.

At the root the weighted energy inequality and the induction bound are exactly the two direction claims. The initial energies can be read by Section 1 with singleton blocks, and the signed root values by Section 1 with $P(z)=z$. Empty padding can be omitted from these calls. The excess occurs only in the proof. [Lean correspondence](../../../lean/WalshSigns/Research/README.md) checks this direction construction conditional on the rough-signing guarantee.

**Why cap at all?** In the four-row Walsh example with coefficients $A_{pj}/2$, uniform weights and all positive ties when checking **only** the weighted true energy, the row energies go from $(1,1,1,1)$ to $(2,0,2,0)$ to $(4,0,0,0)$, keeping their average at one. The uncapped invariant by itself cannot bound any single energy by two. Conversely a cap alone gives no bound on one large final term. The excess calculation uses the cap at every earlier level to control that term. The four-row example illustrates the weaker rule, without asserting which signs the rough signer returns.

## 3. A sharp peak from rounded directions

Normalize nonzero bank rows by $u_i=x_i/\|x_i\|_2$ and set zero rows to zero. Define
$$
\lambda=\sqrt{2\log(4md)},\quad
t_{ij}=\begin{cases}\tanh(\lambda u_{ij})&|\lambda u_{ij}|<2,\\0&\text{otherwise}.\end{cases}
$$
For either final sign $s_j$,
$$
e^{\lambda\sigma A_{pj}u_{ij}s_j}
 \le e^{\lambda^2 u_{ij}^2/2}(1+\sigma A_{pj}t_{ij}s_j).
$$
For retained entries factor out the cosh and use $\cosh z\le e^{z^2/2}$. For the others use $|\lambda u_{ij}|\le\lambda^2u_{ij}^2/2$, including equality at two. This removes large derivatives from the estimator while keeping the original bank in the conclusion.

Use
$$
C=\lceil\lambda e^4\rceil,\quad B=2CD,\quad K=\lceil10^6 L B^3\rceil,\quad
h=1/K,\quad T=128 L K^2,\quad Q=d K^2 .
$$
Here $K,T$ are polynomial in $L$, $hB\le0.1$ and $\log K\le32L$ for $L\ge5$, using $C\le80\sqrt L$ and $D=16\cdot10^4 L^5$. Start $s=0$ on the grid of spacing $h$ in $[-1,1]^d$, freezing coordinates when they reach either endpoint. Maintain positive real weights $W_r$, initially $1/M$, such that
$$
W_r\ge M^{-1}\prod_j(1+\sigma A_{pj}t_{ij}s_j).
$$
For live coordinates set $c_{rj}=\sigma A_{pj}t_{ij}/(1+\sigma A_{pj}t_{ij}s_j)$, and for frozen ones use zero. Both possible values at $A_{pj}=\pm1$ have magnitude at most $C|u_{ij}|$, since the denominator is at least $1-\tanh 2\ge e^{-4}$. Round each toward zero to a multiple of $1/Q$ by binary search on its magnitude, giving $\hat c$. If $k_+,k_-$ are the two signed numerators for the two choices of $A_{pj}$, take
$$
U=k_++k_-,\qquad V=k_+-k_-,\qquad S=2QC .
$$
Then $a=\hat c/C$ has the representation of Section 1. The coefficients are polynomially bounded and the squared row norms are at most one. No $M$ by $d$ array is formed.

Apply Section 2 with $w_r=W_r/\sum W$. For each row put $Z=\sum_j c_{rj}\xi_j$, $v=\sum_j c_{rj}^2$ and write $\hat Z,\hat v$ for the corresponding rounded values. The direction procedure returns the latter two after scaling by $C,C^2$. Then
$$
|\hat Z|\le B/2,\quad |Z-\hat Z|\le d/Q=h^2,\quad |Z|\le B,\quad
\hat v\le v\le C^2,\quad
\sum_r W_r(\hat Z_r^2-\hat v_r)\le0.
$$
For either orientation $b=\pm1$, move every live coordinate by $bh\xi_j$. The exact multiplier of the product in the $W$ invariant is bounded by
$$
\begin{aligned}
\prod_j(1+bh c_{rj}\xi_j)
&\le1+bh Z+h^2(Z^2-v)/2+10h^3 B^3\\
&\le 1+bh\hat Z+h^2(\hat Z^2-\hat v)/2+12h^3 B^3=:G_r(b).
\end{aligned}
$$
For the first inequality let $g(z)=\prod_j(1+z c_{rj}\xi_j)$ and $f_0=\log g$. On $|z|\le h$ one has
$$
|f_0'|\le |Z|+hv/(1-hB)\le2B,\quad |f_0''|\le2B^2,\quad |f_0'''|\le4B^3.
$$
These follow by differentiation, using $\sum|c_{rj}|^3\le Bv$. Hence $g\le e^{0.2}$ and $|g'''|\le e^{0.2}(8+12+4)B^3$. Taylor's theorem at zero proves the first inequality. For the second use $\hat v\le v$ and the $h^2$ rounding bound. In particular both proposed $G_r(b)$ are positive.

Update $W_r$ by multiplication by $G_r(b)$. Choose $b$ giving the smaller new potential
$$
\sum_r W_r+(1-h^2)^{-\mathrm{step}}\frac1{10d}\sum_j(1-s_j^2).
$$
On average the survival term does not increase since a live coordinate loses $h^2$ of $1-s_j^2$ in expectation. The sum of weights grows on average by a factor at most $1+12h^3 B^3\le1+12\cdot10^{-6}h^2/L$ by the weighted inequality. Thus after $T$ steps the potential is at most $1.1\exp(128\cdot12\cdot10^{-6})<1.5$. A remaining live coordinate would contribute at least $\exp(128L)/(10dK)>1.5$ by the grid and the bound on $\log K$. Every coordinate has therefore become a sign.

For $z_{ip}=\sum_j A_{pj}u_{ij}s_j$, the per-entry estimate, invariant and final potential give
$$
\exp(\lambda\sigma z_{ip})\le\exp(\lambda^2/2)M W_r
< \exp(\lambda^2/2)\,4md=\exp(\lambda^2).
$$
This proves the claimed peak after restoring the norm and dividing by $\sqrt d$. A zero row satisfies the bound directly.

## 4. Accounting

The two grids, the number of levels, the polynomial degree, the number of hashes, the bins per hash, and the number of common subset queries are all polynomial in $L$. No enumeration over masks, large blocks, coefficient magnitudes or rounded bank configurations occurs. Per outer step the two numerator tables take $O(md\operatorname{poly}(L))$ work. Hash assignments, changes to the common signs, all conditional comparisons, the two orientation scores and weight updates take $O((M+d)\operatorname{poly}(L))$ additional work apart from the calls in Section 1. The [power-sum construction](powers.md) pays $O((d^2+md)\operatorname{poly}(L))$ per call including preparation, extraction and access. Multiplication by the number of calls preserves this form. Printing the mask costs $O(d)$. This is a scan-plus-bank bound in exact arithmetic for mask selection, with no inference about low-bit layer error or practical wall time.
