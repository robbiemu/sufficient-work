# Paying for the weighted matching

Use [the notation of the claim](README.md#proof-of-the-support-price), in particular $1\le b_i\le B=1+\epsilon$ with $\epsilon=1/500$. Let $F=VS^\top$ be the polar partial isometry of $N=FH$ and $m=\operatorname{rank}N$. Write $F_j$ for row $j$, $x_j=\|F_j\|$, and
$$
 E=\|N\|_{1,e}-\sum_j\|N_j\|,\quad
 A=H-I,\quad \mu_p=\beta_p-1=A_{pp},\quad
 T=\sum_{j:x_j>0} F_j A F_j^\top/x_j .
$$
Here $0\preceq A\preceq\epsilon I$ and $AF^\top F=A$. Testing each row of $N$ against $F_j/x_j$ gives
$$
             e(N)\ge E+\sum_jx_j-m+T-\operatorname{tr}A .           \tag{8}
$$

## Private standard deviations

We need
$$
                     \Sigma=\sum_p\sigma_p\le1.015 E .              \tag{9}
$$
For the Gram $D=N^\top N$, $H$ is obtained by applying $z\mapsto\sqrt{\max(1,z)}$, which is $1/2$-Lipschitz on the positive half-line. The squared norm of the off-diagonal part of column $p$ of a symmetric matrix is the variance of its eigenvalues with masses the squared overlaps of $e_p$ with its eigenbasis. The independent-copy formula for variance and the width of the spectrum of $H$ give
$$
       2\sigma_p\le\min(\epsilon,\|(I-e_pe_p^\top)D e_p\|).
$$
The triangle inequality and subadditivity of the cap reduce (9) to each row $u$ of $N$. With $l=\|u\|_1$, $a=\|u\|\le B$, $v=\|u\|_\infty$ and $t=l-v$ we need
$$
             \sum_p\min(\epsilon,|u_p|\sqrt{a^2-u_p^2})\le2.03(l-a).
$$
Appending entries in order of decreasing magnitude increases length by at most $\sqrt2-1$ times each appended magnitude, so $t\le1.71(l-a)$.

* If $a\le4/5$, the uncapped sum is at most $(1+\sqrt2)a(l-a)$. Normalize a nonzero row to unit length. For $l\le\sqrt2$ use $l^2-1$ by bounding each tail length by its absolute sum. For $l\ge\sqrt2$ use Cauchy–Schwarz to get $\sqrt{l(l-\sum|u_p|^3)}\le\sqrt{l^2-1}$.
* If $t\ge1/80$, charge the largest entry at most $\epsilon$ and the rest at most $Bt$. Then $(80\epsilon+B)1.71<2.03$ suffices.
* Otherwise $a>4/5$ and $t<1/80$. Since $a+v\ge2a-t>3/2$, we have $l-a\ge t-t^2/(a+v)\ge119t/120$. The uncapped sum is at most $2Bt$, which suffices.

## Comparing to disjoint columns

In each row keep only the selected entry in column $\pi(j)$ to form $N_0$. The row bound gives $\|N-N_0\|_{1,e}\le1.71 E$, and disjoint supports give $\|N_0\|_{\rm op}\le B$. Define
$$
 d_p=\|H^{-1}e_p\|,\qquad Z_0=N_0\operatorname{diag}(d_p),\qquad
 \zeta_j=\|(Z_0)_j\|,\qquad \Delta=\|F-Z_0\|_* .
$$
The $\zeta_j$ are the row lengths of $N_0H^{-1}$, while $F=NH^{-1}$. Thus
$$
 \sum_j|x_j-\zeta_j|\le1.71 E,\qquad
             \Delta\le1.71E+1.02\Sigma\le2.75E.                    \tag{10}
$$
Indeed the discarded part times $H^{-1}$ costs at most $1.71E$ in summed row lengths and nuclear norm. Also
$$
 \|(H^{-1}-d_p I)e_p\|^2
 =\frac{2d_p}{d_p+(H^{-1})_{pp}}\big(d_p^2-(H^{-1})_{pp}^2\big)
 \le\frac{2B}{B+1}\sigma_p^2 .
$$
Use $d_p\le1$, $(H^{-1})_{pp}\ge1/B$, and the Lipschitz constant one of the reciprocal on $[1,B]$. Sum column lengths and multiply by $B$ to obtain (10).

For a coordinate cut $K$ define
$$
 \Gamma(X,K)=\|KX\|_*+\|(I-K)X\|_*-\|X\|_* .
$$
For the full pivot cut $J$ put $J_1=J$, $J_2=I-J$, $s_{lp}=\|J_l Z_0 e_p\|$, and $\ell_p=\|Z_0e_p\|$. By the row bounds on nuclear norms and disjointness of the columns of $Z_0$, we have two nonnegative gaps
$$
 G_F=\sum_j x_j-\sum_{l=1}^2\|J_lF\|_*,
 \qquad G_0=\sum_j \zeta_j-\sum_p(s_{1p}+s_{2p}).
$$
The sum of the two cut nuclear norms of a matrix is at most $\sqrt2$ times its nuclear norm, by stacking dual contractions on opposite sides. Hence
$$
                  G_0\le G_F+1.71 E+\sqrt2\Delta .                \tag{11}
$$

## The baseline at the chosen prices

For any subset of pivots with row projector $K$ the [matching bound](../../../reviews/dual-price/matching.md#a-dual-bound-for-one-projection) gives
$$
                 \sum_{j\in K}(g-1)\le\Gamma(F,K).
$$
Indeed the signed mask of the subset has left Gram $K$. The two parts of the fixed dual $G$ on $\operatorname{im}V$ and its complement are contractions. The two pairings with the projected masks are bounded above by the respective nuclear norms of those masks. Subtract the number of pivots and use the equality of nonzero compression spectra to obtain the display.

Start with weight one on the full set $J$. For $0<t<\epsilon$ use the subset $K_t$ of pivot rows with $\mu_{\pi(j)}>t$. At each such cut
$$
 \Gamma(F,K_t)
 \le (1+\sqrt2)\Delta+\Gamma(Z_0,K_t)
 =(1+\sqrt2)\Delta+\sum_{p:\mu_p>t}(s_{1p}+s_{2p}-\ell_p).
$$
For a selected column the cut on its support is exactly $J$, and for an unselected one it is empty. Integrate to obtain
$$
 \sum_{j\ {\rm pivot}}\beta_{\pi(j)}(g-1)
 \le\sum_j x_j-m-G_F
 +\sum_p\mu_p(s_{1p}+s_{2p}-\ell_p)+(1+\sqrt2)\epsilon\Delta .
$$

The row test for $T$ gives
$$
 T\ge \sum_p\mu_p(s_{1p}+s_{2p})-\epsilon(2\sqrt2\Delta+1.71 E).
$$
In a nonzero row of $Z_0$ on side $l$ with signed entry $z$ in column $p$, multiply
$$
 F_j A F_j^\top/x_j\ge2\operatorname{sgn}(z)(F_j A)_p-\mu_p x_j
$$
by $|z|/s_{lp}\le1$. This follows by a square in the seminorm of $A$. The positive terms on the left permit dropping zero rows of $Z_0$. The first terms on the right sum to twice the pairing of $FA$ with the sum of the two matrices of normalized columns of $J_l Z_0$, using zeros for missing columns. This sum has operator norm at most $\sqrt2$. Replacing $F$ by $Z_0$ costs at most $2\sqrt2\epsilon\Delta$ and replacing $x_j$ by $|z|$ costs at most $1.71\epsilon E$. The resulting expression is the stated weighted sum.

With $K$ selecting the columns where $\ell_p<1$,
$$
 \sum_p\mu_p(1-\ell_p)
 \le\operatorname{tr}KA(F^\top F-Z_0^\top Z_0)
 \le\epsilon(1+B)\Delta .
$$
Indeed $AF^\top F=A$, $Z_0^\top Z_0$ is diagonal and $\|KA\|_{\rm op}\le\epsilon$. Combining these estimates with (8) and (10) gives
$$
 \sum_{j\ {\rm pivot}}\beta_{\pi(j)}(g-1)
 \le e(N)-E-G_F+22\epsilon E .                                     \tag{12}
$$
The coefficient uses $(2+3\sqrt2+B)2.75+1.71<22$.

## One representative per occupied column

For each private column $p$ selected by a pivot row keep one such row $j$ with largest $\zeta_j$. The representative need not be active. For an active pivot,
$$
 |C_j|\le\|\kappa\alpha\|\cdot\|(H-\beta_p I)F^\top f\|
          \le\epsilon x_j,\qquad p=\pi(j).
$$
Indeed $F^\top f=S\xi$ and the positive-part coefficient in $C_j$ is at most $|b_i-\beta_p|$ in absolute value. Put $d_j'=\|F_j-(Z_0)_j\|$. Since $(Z_0)_j$ is supported in column $p$, a second bound is
$$
 |C_j|\le\|\kappa\alpha\| x_j\sigma_p+(\sigma_p+\epsilon)d_j'.
$$
Thus for each representative, including inactive ones,
$$
             C_j-h_j\le .86\sigma_p+2\epsilon d_j'.
$$
Each column occurs at most once. The discarded row lengths cost at most $1.71E$ in total after applying $H^{-1}$. The retained rows contribute at most $2B\Sigma$ by the column estimate in (10), using $\sqrt{2B/(B+1)}\le2$. This yields $\sum_{\rm representatives}d_j'\le3.75E$.

In the remaining pivot rows use $|C_j|\le\epsilon x_j$. By the absolute-sum bound outside a largest entry, applied down each column of $J Z_0$,
$$
 \sum_{\rm remaining} x_j
 \le 1.71 E+1.71 G_0\le 2G_F+12E
$$
by (10) and (11). Thus the sum of all corrections less reserves is at most $.86\Sigma+20\epsilon E+2\epsilon G_F$. Together with (9) and (12) this proves
$$
 \sum_{j\ {\rm pivot}}\big[\beta_{\pi(j)}(g-1)+C_j-h_j\big]
 \le e(N)-\big(1-.86\cdot1.015-42\epsilon\big)E-(1-2\epsilon)G_F
 \le e(N).
$$
Both savings have positive coefficients. Equality forces $E=G_F=0$ and equality in the full weight-one matching bound. Thus $N$ has disjoint columns and their nonzero normalizations are the nonzero columns of $F$. On each side of $J$ these stay disjoint. Equality of the summed row lengths with the two cut nuclear norms forces at most one entry per column on each side.
