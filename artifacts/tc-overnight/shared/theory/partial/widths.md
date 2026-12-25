# All widths for the seven draws

Keep the fixed seven-draw table, unnormalized Frobenius losses and per-word operator norm cap $A\ge1$ of [the square-block note](block.md). Vary the decoder width $k$. For literal source factors of that same width when $k>d$, use $X_i=[d_i I_d\ 0]$ with distinct positive $d_i$. Give $Y_\ell$ first $d$ rows $C_\ell I_d/d_i$, next row $c_{\ell,J_\ell}e_1^\top$ carrying the numerical column tag, and zeros thereafter. Separate deterministic encoders read the labels. At $k=d$ a fixed **joint** encoder suffices. Give each draw a distinct positive number $a$, take $X=aI_d$, $Y_\ell=C_\ell I_d/a$ and read the whole index triple from $X$. The $k=d$ result makes no assertion of separate deterministic routing.

Write $F_{d,k}(A)=\min\{L_1:L_2=0\}$ under the cap. Compactness gives a minimum whenever feasible. With $b=2d-k$ below twice the side length and $s=k-2d$ above it, the answer as $A\to\infty$ is

| Width | First loss under the exact second budget |
|---|---|
| $k<d$ | infeasible |
| $d\le k<2d$ | $b/10+(2b/5)A^{-4}+o(A^{-4})$ |
| $2d\le k<2d+\lceil d/2\rceil$ | $(d-2s)A^{-8}/30+o(A^{-8})$ |
| $k\ge2d+\lceil d/2\rceil$ | zero already at $A=1$ |

Thus the unrestricted infimum fails to be attained throughout the two middle ranges. An exact finite solution at the limiting value would remain feasible at every sufficiently large cap, contradicting the positive correction. The result concerns this one fixed table.

## The extra coordinates at and above width $2d$

Let $r=\min(d,2s)$. Fit $r$ output coordinates exactly using width $2r+\lceil r/2\rceil$. Skip this part for $r=0$. Put $(p,q)=(a,a)$ when $r=2a$ and $(p,q)=(a+1,a)$ when $r=2a+1$. Choose mutually perpendicular coordinate subspaces $U_1,U_2,V_1,V_2,H$ of dimensions $p,q,p,q,p$, and let $H_2\subseteq H$ have dimension $q$. Take orthonormal row frames at vertices $0,1,2,3,4,5$ respectively on
$$
 U_1\oplus U_2,\quad V_2\oplus H,\quad V_1\oplus U_2,\quad
 U_1\oplus H_2,\quad V_1\oplus V_2,\quad U_1\oplus U_2.
$$
Use the same frame at the two ends. Consecutive spaces are perpendicular, including for $r=1$ where $U_2,V_2,H_2$ are zero. Copy frames $1,2,3,4$ to $s,g,t,f$ respectively, using $s$ here as the row label in the draw table. Give $h,j$ zero frames. All labels are exact. On the remaining $d-r$ coordinates use the width-two construction of [the scalar note](closedness.md) independently. A block diagonal sum has operator norm the maximum of the summands' norms, and squared Frobenius losses add. Total width $2d+\lceil r/2\rceil$ fits. This proves the upper half of both rows at and above $2d$.

For the matching bound assume $2s<d$. Use $Z_i,S_i,Q_i,P_i,E_i$ as in the loss proof in [the square-block note](block.md), with $E_i=Z_i Z_{i+1}^\top$ denoting the edge product. That proof through the interior singular-value estimate applies unchanged, with $\eta=\sqrt{10F_{d,k}(A)}\to0$. Put $C_i=I-P_i$. Since $E_4=0$, $P_4 P_5=0$. Inserting complementary pairs of projections gives the exact identity
$$
 C_1P_5=C_1 C_2 P_5+C_1 P_2 P_3 P_5+C_1 P_2 C_3 C_4 P_5.
$$
For $(i,j)=(1,2),(3,4)$ the ranges of $C_i,C_j$ have intersection of dimension at least $s$. Choose a rank-$s$ orthogonal projection $R$ there. Then
$$
 \|C_i C_j-R\|_F^2=\operatorname{tr}(C_i C_j)-s
 =\operatorname{tr}(P_iP_j)=\|P_iP_j\|_F^2.
$$
Replacing both complementary products by their respective projections and omitting the middle term approximates $C_1P_5$ by rank at most $2s$ with error at most $\sum_{i=1}^3\|P_iP_{i+1}\|_F$. Multiplication by orthogonal projections cannot increase Frobenius norm.

In $I_d=Z_0 P_1 Z_5^\top+ Z_0 C_1 P_5 Z_5^\top$ substitute that approximation in the second term. Every matrix of rank at most $2s$ differs from $I_d$ by Frobenius norm at least $\sqrt{d-2s}$, by restricting to its kernel. As in the square-block proof,
$$
 \sqrt{d-2s}\le\frac{A^2\|E_0\|_F}{1-\eta}
 +\frac{A^4}{(1-\eta)^2}\sum_{i=1}^3\|E_i\|_F
 \le\sqrt{F_{d,k}(A)}\left(\frac{5A^4}{(1-\eta)^2}
 +\frac{30A^8}{(1-\eta)^4}\right)^{1/2}.
$$
This proves the leading coefficient.

## Widths below $2d$

The exact marked edge forces $k\ge d$ and full row rank of $Z_5$. Since $Z_4Z_5^\top=0$, $Z_4$ has rank at most $k-d$. The target $I_d$ at $4f$ costs at least $b/10$. On each of $b$ output coordinates use one latent coordinate with path factors $(A^{-1},A^{-1},A^{-1},A^{-1},0,A)$. Give $s,g,t$ factor $A$ and $f,h,j$ zero. Its losses are $1/10+(2/5)A^{-4}$ and zero. Use the width-two approximation on each remaining coordinate, for total width $b+2(d-b)=k$.

At a minimizer put $\delta=\sqrt{10(F_{d,k}(A)-b/10)}\to0$. Each of $Z_0,Z_1,Z_2,Z_3$ meets an identity target distinct from $4f$ with error at most $\delta$, so each has least singular value at least $(1-\delta)/A$ for large $A$. Two consecutive row spaces among these four have intersection dimension at least $b$. Their row-orthonormalized product has squared Frobenius norm at least $b$, by tracing the product of their projections on the common subspace. Undoing normalization gives $\|E_i\|_F^2\ge b(1-\delta)^4/A^4$ for $i=0,1,2$. Their task-one masses sum to $2/5$, proving the lower coefficient.

## Checks

Run `OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B widths.py` in this directory and compare with `widths.txt`. The finite checks verify the odd and even exact frames, the width-one channel and projection identities over rational inputs. They do not establish the asymptotic bounds independently.
