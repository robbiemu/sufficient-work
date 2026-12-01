# Signed residuals and the information needed for fixed-order rounding

For fixed-order damped weight rounding, the signed inner product between a calibration column and the error from previously frozen codes can decide a code that covariance eigenvalue bounds leave ambiguous. We derive the exact scalar interval obtainable from this inner product, the two vector lengths and a future trace. On a full-row-rank family it certifies every code in linear work relative to the size of the input for a fixed number of output rows. A second family has constant sample Gram and column lengths. A bank of $m$ fixed weight rows can still distinguish $2^{m(2n-m-1)/2}$ calibration instances with $n$ samples. Each missed sign incurs an explicit increase in the squared error of the matrix product when the common prefix is preserved.

## The sequential decision

Let $X=[x_1,\ldots,x_d]\in\mathbb R^{n\times d}$, let $\lambda>0$, and take one weight row in units of a fixed scalar grid. Freeze coordinates in their original order. At step $j$, minimize $\|X(q-w)\|_2^2+\lambda\|q-w\|_2^2$ over the continuous free suffix, given the frozen prefix. Apply the same monotone rounding and clipping map to the current coordinate. All examples use integers from $-3$ through $3$ with ties to even. The choice of $\lambda$ can be deterministic from activation energy if both paths use the same value.

Write $f_i=q_i-w_i$, $p_j=\sum_{i<j}x_i f_i$ and $M_j=\lambda I+\sum_{k\ge j}x_kx_k^\top$. The exact pre-round scalar is

$$
v_j=w_j-x_j^\top M_j^{-1}p_j. \tag{1}
$$

Indeed the free residual minimizes $\|p_j+X_{\ge j}z\|^2+\lambda\|z\|^2$. The normal equations and $(\lambda I+X^\top X)^{-1}X^\top=X^\top(\lambda I+XX^\top)^{-1}$ give (1). The state advances by $p_{j+1}=p_j+x_jf_j$. A reverse sweep can store $M_j^{-1}x_j$ from exact rank-one updates before the forward code sweep. Standard dense arithmetic takes $O(d n^2+d m n)$ for $m$ rows. Blocked Woodbury updates share these solves across rows and use matrix multiplication. The feature-space comparator uses one reverse Cholesky factor and shared updates. Exact sample-space updates become particularly attractive when $n\ll d$.

GPTQ gives the fixed-order common inverse-Hessian update. QuIP identifies OPTQ with LDLQ and derives its triangular linear feedback. Qronos expresses past-error correction for the undamped objective as a projection onto future columns. Chen et al. give the corresponding Babai geometry and a worst-case bound under a no-clipping hypothesis. These are exact-path and loss results. The question here concerns the information needed to certify the next individual code. [GPTQ, §4](https://arxiv.org/html/2210.17323v2#S4) · [QuIP, Theorem 6 and Appendix F](https://proceedings.neurips.cc/paper_files/paper/2023/file/0df38cd13520747e1e64e5b123a78ef8-Paper-Conference.pdf) · [Qronos, Corollary 3.4](https://arxiv.org/html/2505.11695v3#S3.SS2) · [Chen et al., §§4.3–4.4](https://arxiv.org/html/2507.18553v4)

## A sharp signed interval from one future trace

**Theorem 1.** In dimension $k\ge2$, fix $t,b\in\mathbb R^k$, $\lambda>0$, and a future block whose column lengths are given and whose directions are free. Set $\beta$ to the sum of their squared lengths, $D$ to the sum of their outer products, $H=\lambda I+t t^\top$, $U=H^{-1}$, $L=(H+\beta I)^{-1}$, $K=U-L$. Then the possible values of $t^\top(H+D)^{-1}b$ fill the closed interval

$$
\frac{t^\top(U+L)b}{2}\ \mathbin{\pm}\
\frac{\sqrt{(t^\top Kt)(b^\top Kb)}}{2}. \tag{2}
$$

Each endpoint has a realization with all nonzero future columns on one line. When $k=1$, the trace fixes $D=\beta$ and the answer is the singleton $t b/(\lambda+t^2+\beta)$. When $k=0$ the correction is zero. When $\beta=0$ it is $t^\top U b$.

*Proof.* For $\beta>0$, $0\preceq D\preceq\beta I$ implies $L\preceq(H+D)^{-1}\preceq U$. Write $U-(H+D)^{-1}=K^{1/2} P K^{1/2}$ with $0\preceq P\preceq I$. Put $a=K^{1/2}t$, $c=K^{1/2}b$. Since $2P-I$ is a symmetric contraction, $a^\top P c$ lies in $(a^\top c\pm\|a\|\|c\|)/2$. This gives the asserted enclosure.

For a unit vector $e$, Sherman–Morrison gives

$$
U-(H+\beta e e^\top)^{-1}
=\frac{\beta\,Ue e^\top U}{1+\beta e^\top Ue}.
$$

Since $UK^{-1}U=U+\beta^{-1}I$, the corresponding $P$ is the unit-line projector in direction $K^{-1/2}Ue$. These directions exhaust all lines. The extreme Rayleigh quotients of $(ac^\top+ca^\top)/2$ are $(a^\top c\pm\|a\|\|c\|)/2$, with zero included as an eigenvalue when the vectors are collinear in dimension at least two. Rank-one projectors therefore attain both endpoints. The continuous Rayleigh quotient ranges between them. Each such $D$ is realized by putting every prescribed-length column along $e$. Vanishing $t$ or $b$ makes the interval a singleton. $\square$

At retained rank zero take $t=x_j,b=p_j$ and $\beta=\sum_{k>j}\|x_k\|^2$. A genuine second-step rounding problem realizes the sharpness construction with $w_1=1/4$, $x_1=-4b$ and $x_2=t$. Its first code is zero independently of every future orientation. Its activation energy, all column lengths and an energy-based damping are common to the endpoint instances.

The interval is cheap to evaluate from three scalar products. Let $a=\|t\|^2$, $z=t^\top b$, $h=\lambda+a$, $\delta_\parallel=\beta/[h(h+\beta)]$, $\delta_\perp=\beta/[\lambda(\lambda+\beta)]$. For $a>0$ and $k\ge2$ the midpoint and squared radius are

$$
c=\tfrac12\!\left(\frac1h+\frac1{h+\beta}\right)z,\qquad
r^2=\tfrac14\left[\delta_\parallel^2 z^2+
 a\,\delta_\parallel\delta_\perp\left\|b-\frac za\,t\right\|^2\right]. \tag{3}
$$

If $a=0$, both values vanish. For $t=(1,0)$, $b=(1,1)$, $\beta=\lambda=1$, the endpoints are $1/4$ and $7/12$. The corresponding future lines are spanned by $(2,1)$ and $(2,-3)$.

## Retaining several sample directions

Choose an orthogonal splitting $x_j=(y_j,e_j)$ with $y_j\in\mathbb R^r$, $e_j\in\mathbb R^{n-r}$. The retained directions can be fixed sample coordinates or an orthonormal pilot basis. Write

$$
A_j=\lambda I+\sum_{k\ge j}y_k y_k^\top,\quad
C_j=\sum_{k\ge j}e_k y_k^\top,\quad
S_j=\lambda I+\sum_{k\ge j}e_k e_k^\top-C_j A_j^{-1} C_j^\top.
$$

In a reverse sweep compute

$$
g_j=A_{j+1}^{-1}y_j,\quad d_j=1+y_j^\top g_j,\quad
u_j=e_j-C_{j+1}g_j,\quad t_j=u_j/\sqrt{d_j}.
$$

**Proposition 2.** The discarded-space Schur complement equals $S_j=\lambda I+\sum_{k\ge j}t_k t_k^\top$. Split $p_j=(p_y,p_e)$, and initialize $h=b=0$ before the first decision. At step $j$, $h=A_j^{-1}p_y$, $b=p_e-C_j h$, and

$$
v_j=w_j-y_j^\top h-\frac{t_j^\top S_j^{-1}b}{\sqrt{d_j}}. \tag{4}
$$

Once the code is known, put $z=f_j+y_j^\top h$ and update $h\leftarrow h+g_jz,\ b\leftarrow b+u_jz$.

*Proof.* Write $A=A_{j+1}$, $C=C_{j+1}$, $y=y_j$, $e=e_j$. Substituting $(A+yy^\top)^{-1}=A^{-1}-g_j g_j^\top/d_j$ and $C_j=C+e y^\top$ in the two Schur complements gives $S_j-S_{j+1}=u_ju_j^\top/d_j$. The terminal complement is $\lambda I$. Moreover $e-C_j A_j^{-1}y=u_j/d_j$. Block elimination of $M_j^{-1}p_j$ in (1) gives (4). On freezing $f_j$, $A_{j+1}^{-1}(p_y+y_j f_j)=h+g_j(f_j+y_j^\top h)$. Insert this into $p_e+e_j f_j-C_{j+1}h_{\rm new}$ to obtain $b+u_j(f_j+y_j^\top h)$. $\square$

Use Theorem 1 with $t_j,b,\beta_j=\sum_{k>j}\|t_k\|^2$, then divide the correction interval by $\sqrt{d_j}$ in (4). If both closed endpoints map to the same code under the specified tie rule, every admissible value yields that code. Induction establishes the prefix. Strict containment in a cell is a sufficient test. Additional information about the orientations of future innovations or a constrained earlier path can narrow this local interval. A shared exact suffix beginning at the shortest unresolved prefix completes the original path.

Counting dense arithmetic, scalar reverse updates for $A^{-1}$ and $C$ cost $O(d[r^2+(n-r)r+n])$, and the forward sweep costs $O(dmn)$. A rank-$r$ column pilot adds $O(ndr+nr^2)$ preprocessing. The implementation batches $B$ reverse columns to use matrix multiplication and triangular solves. These solves add $O(d[nB+B^2])$ operations for general $r>0$. A coordinate-basis plan can retain $rd$ entries each for $y$ and $g$, $(n-r)d$ for $t$, and three length-$d$ scalar tables. A projected ambient implementation can keep $n$ entries per innovation. Rank zero shares the input $X$ as the innovation table and needs only length-$d$ scalar tables and $O(mn)$ forward state. Its tail-energy and forward passes are linear in $nd$ for fixed $m$. A failed screen pays the stated setup plus exact suffix work. On large $m$, the $dmn$ forward term is common to a direct sample-space implementation. This comparison concerns the usual dense arithmetic algorithms.

## Five scalars per column and two per weight row

For an input with many weight rows or restricted calibration access, store information about successive column pairs. Set $x_0=0$. Given $\|x_{j-1}\|^2$, $\|x_j\|^2$, their inner product, and the tail trace, compute

$$
\theta_j=\langle x_{j-1},x_j\rangle/\|x_j\|^2,\qquad
\omega_j=\|x_{j-1}-\theta_jx_j\|
$$

with $\theta_j=0$ at a zero column. Let $[c_j-r_j,c_j+r_j]$ be (2) for $t=x_j,b=x_{j-1}$, including the one-dimensional exception. Define $a_j=\|x_j\|^2$, $\beta_j=\sum_{k>j}\|x_k\|^2$. Project $1/2$ onto the interval $[a_j/(\lambda+a_j+\beta_j),a_j/(\lambda+a_j)]$, calling the result $\ell_*$, and set $\kappa_j=\sqrt{\ell_*(1-\ell_*)/\lambda}$.

**Proposition 3.** Maintain two scalars $\gamma,\rho$ for each row, initially zero, such that $\|p_j-\gamma x_{j-1}\|\le\rho$. An interval for the next pre-round value has center $w_j-\gamma c_j$ and radius $|\gamma|r_j+\kappa_j\rho$. After freezing the certified code, update

$$
\rho\leftarrow\rho+|\gamma|\omega_j,\qquad
\gamma\leftarrow f_j+\gamma\theta_j, \tag{5}
$$

using the old $\gamma$ in both expressions.

*Proof.* Write $p_j=\gamma x_{j-1}+e$, $\|e\|\le\rho$. The contribution of its first term in (1) is enclosed by (2). For the second term let $v=M_j^{-1}x_j$ and $\ell=x_j^\top v$. Since $M_j\succeq\lambda I+x_jx_j^\top$,
$\lambda\|v\|^2\le v^\top M_jv-(x_j^\top v)^2=\ell(1-\ell)$.
The order bounds on $M_j^{-1}$ place $\ell$ in the interval used above. Consequently $|v^\top e|\le\kappa_j\rho$. Finally decompose $p_j+f_jx_j=(f_j+\gamma\theta_j)x_j+e+\gamma(x_{j-1}-\theta_jx_j)$ and apply the triangle inequality. When $x_j=0$, this simply transfers $|\gamma|\|x_{j-1}\|$ into the remainder allowance. $\square$

The five length-$d$ tables $(\theta,\omega,c,r,\kappa)$ and two scalars per row suffice for all subsequent screen queries. The mathematical summary needs one column-stream pass with the previous column buffered, and a reverse scan of the scalar norm table for tail traces. Setup takes $O(nd)$ and the entire online sweep takes $O(md)$, excluding any exact fallback. The PyTorch implementation forms several full-size temporaries during vectorized setup, computes $\omega$ using a direct difference to avoid subtracting nearly equal squared norms, and retains only the five tables afterward. Screened codes require no additional activation reads. For a failed row, the shared exact suffix implementation rereads the active suffix and prefix activation columns needed for conditioning. Its reads and elapsed fallback time still count. In arithmetic with rounding the carry and squared norms need outward enclosures for a formal certificate. The FP64 replay applies a local empirical margin and checks against the dense path.

## A full-rank family with a certificate for every code

**Proposition 4.** Choose any independent unit vectors $u_1,\ldots,u_n$ and signs $s_i\in\{-1,+1\}$. Give pair $i$ calibration columns $(2u_i,s_iu_i)$ and weights $(1/4,1/2)$. A final zero column of weight 3 pins the rowwise grid scale. Every first code is zero, every second code is $(1+s_i)/2$, and both the full directional screen and the five-scalar summary certify all $2n+1$ decisions.

*Proof.* The prefix error $p$ is zero at the start of a pair. After the zero first code it is $-u_i/2$. The second scalar equals $1/2+(s_i/2)u_i^\top M^{-1}u_i$. At this step $M=\lambda I+u_i u_i^\top+D$ with $\operatorname{tr}(D)=5(n-i)$. When $t$ and $b$ are collinear, (2) places $u_i^\top M^{-1}u_i$ between $1/(\lambda+1+5(n-i))$ and $1/(\lambda+1)$. Both endpoints are positive and the upper one is below one. The second code follows and its residual cancels $p$ exactly. In (5), the odd step starts at $(\gamma,\rho)=(0,0)$. At the even step $\omega=0$ and $\theta=2s_i$, so the row state returns to $(0,0)$. Induct over the pairs. $\square$

The signs leave $XX^\top=5\sum_i u_i u_i^\top$ and every column norm unchanged. The $u_i$ may be a dense, well-conditioned basis, so the examples include full row rank with bounded spectral condition number. The decision intervals are strictly inside their cells, even though the input second weights equal raw grid boundaries. For an interior-input version, choose all signs $+1$ and replace each pair's weights by $((1/2+\delta)/2,1/2-\delta)$ with $0<\delta<\min\{1/2,1/[2(\lambda+5(n-1))]\}$. The trace lower endpoint now exceeds the second boundary exactly when $\delta(\lambda+5(n-i))<1/2$. The outcome and cancellation persist. In this version independent nearest rounding misses every second code. Dense calibrated directions can be chosen arbitrarily subject to the displayed pairing. Its repeated cancellations explain the linear-work case.

The existing same-FD witness has first two activation columns $u,\pm u$ with $\|u\|=1$, first weights $1/4,1/2$, and further columns orthogonal to $u$. The signed screen already distinguishes its second codes at rank zero. The absolute correction lies in $[1/(4(\lambda+1+\beta)),1/(4(\lambda+1))]$, with sign determined by $t^\top b$. This adds an orientation-sensitive read absent from the matching stored FD factors and shrink budgets. [Existing same-summary construction](../records/cd4f9a4e-82f4-42ea-9785-054ea99ac6bc.md)

## An information and conditional product-loss lower bound

**Theorem 5.** Fix $n\ge2$, $1\le m\le n$, and $\lambda>0$. There exists a fixed bank of $m$ rows and a finite family $X\in\mathbb R^{n\times(2n+1)}$, all with the same $XX^\top=2I$ and the same coordinate energies, whose fixed-order code banks distinguish at least $2^L$ instances, where $L=m(2n-m-1)/2$. Each of these $L$ sign-reading decisions is at distance at least $\eta/[3n(1+\lambda)]$ from its nearest boundary, with $\eta=\min\{1/4,\lambda/4\}$. A deterministic decoder receiving a fixed-width $B$-bit calibration summary, the common statistics and these weights, with no additional data access, requires $B\ge L$ for exact recovery.

*Proof.* Let $A$ be skew-symmetric, with independently chosen entries $\pm1$ above the diagonal, and put $\epsilon=1/(4n)$. The rational Cayley transform

$$
Q=(I+\epsilon A)(I-\epsilon A)^{-1}
=I+2\epsilon A+2\sum_{k\ge2}\epsilon^k A^k
$$

is orthogonal. Since $|(A^k)_{ij}|\le n^{k-1}$, the last sum including its factor 2 has entrywise magnitude at most $2\epsilon^2 n/(1-\epsilon n)=2\epsilon/3$. Each off-diagonal $Q_{ji}$ has the sign of $A_{ji}$ and magnitude at least $4\epsilon/3=1/(3n)$.

Take $X=[Q,\ I_n,\ 0]$. Row $i\le m$ has $\eta$ at first-block coordinate $i$, zero at the other first-block coordinates, $1/2$ at every identity-block coordinate, and 3 at the zero-column anchor. The first block rounds entirely to zero. Before coordinate $i$ its prefix error vanishes. After that coordinate the error is $-\eta Q_{:,i}$ as long as subsequent first-block codes are zero. Their correction magnitude is at most $\eta/\lambda\le1/4$, which proves the assertion by induction.

In the identity block, frozen identity columns are orthogonal to each next coordinate, and its own inverse-suffix eigenvalue is $1/(1+\lambda)$. Its scalar at coordinate $j$ is exactly $1/2+\eta Q_{ji}/(1+\lambda)$. This lies strictly between 0 and 1 and exposes the sign of $A_{ji}$ whenever $j>i$. There are $\sum_{i=1}^m(n-i)=L$ such independent signs. Fix all remaining signs and use the pigeonhole principle. The activation energy is $2n$ throughout, so choosing $\lambda$ as the same fraction of average diagonal energy also works. $\square$

The complete five-scalar table can also be held fixed. Move the zero-column anchor between $Q$ and $I_n$ and give it weight 3 as before. Then every adjacent inner product is zero, and all column lengths, the damping, and the sample Gram are constant across the family. These data determine every entry of the adjacent table. The anchor has no effect on the conditional values on either side. The same $L$ independent signs therefore distinguish the code banks even when the complete adjacent table is free to the decoder.

There is also a construction with every column of unit norm. Embed $Q$ and $I_n$ in the first $n$ coordinates of $\mathbb R^{n+1}$. Insert two copies of $e_{n+1}$ between them, with weights 3 and 0, respectively. Their exact codes are 3 and 0 because the prefix residual has zero component on the new axis. The sample Gram is $2I_{n+1}$. The only nonzero adjacent product is the shared bridge product 1. The old coordinates give the same tail decisions and sign count.

The repository's exact chunked Frequent Directions summaries can coincide as well. Take a width $\ell\ge2$ dividing the sample count $N$, with $N\ge2\ell$. The first two full chunks have $2\ell$ mutually orthogonal sample rows of squared norm 2. The first shrink subtracts 2 and retains $\ell-1$ zero rows. Every later chunk again gives exactly $\ell$ nonzero squared singular values, all equal to 2, and therefore the same zero retained rows. The final shrink budget is $2(N/\ell-1)$. The retained factor, the budget, and the deterministic coarse views are common under this exact chunk and shrink convention.

**Corollary 6.** Suppose the decoder preserves the forced zero prefix, and measure the sum over rows of the excess squared product error relative to the best grid suffix given that prefix. If the decoder guarantees excess at most $\Delta$ on every instance of Theorem 5, its state must satisfy

$$
2^B\sum_{h=0}^{\min\{L,\lfloor 3n\Delta/(2\eta)\rfloor\}}\binom{L}{h}\ \ge\ 2^L.
$$

Indeed the unregularized product loss on row $i$ is $\sum_j(q_{n+j}-1/2-\eta Q_{ji})^2$. The exact conditional optimum selects the side of $1/2$ determined by $Q_{ji}$. Choosing the other side costs at least $2\eta |Q_{ji}|$ in excess squared loss. More distant grid codes on the wrong side only increase this cost. The damping term assigns equal penalties to codes zero and one. Threshold the decoder's $L$ outputs into signs. A given decoded vector can cover at most a binary Hamming ball of the displayed radius, yielding the claim.

Here $B$ counts bits of calibration information forwarded to the decoder. Theorem 5 holds the sample Gram and column norms fixed and allows the exact product to vary. Corollary 6 compares against the best suffix on the given grid with the prefix fixed. For $n=2,\lambda=1,A_{12}=1$, the exact path gives $(0,0,1,0,3)$ for row 1 and product loss $269/1040$. Allowing a different prefix makes $(1,0,0,1,3)$ feasible with lower product loss $157/1040$.

These bounds address the calibration information needed for [the project's fixed-order rounding question](../investigation/e43f7303-397c-41ae-b761-b8ff66e7d86e.md). Sao et al.'s Open Problem 4 asks which invariants govern the best attainable finite-rate product error under a specified quantization model. A distortion converse for that question would need to account for optimization over the choices allowed by that model. The separate C4 result treats the scalar case with fixed codebooks and an optimized inner transform. [Sao et al., §10, Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) · [C4 manuscript](fixed-grid-scalar-contractions.tex)

## Exact sample-space comparator

In (1) the correction uses $M_j^{-1}x_j$. Compute these columns in blocks from right to left. Let $J$ be the inverse immediately after a block and $V$ its columns in reverse order. Factor $I+V^\top JV=LL^\top$ with $L$ lower triangular and set $T=JVL^{-\top}$. For a column in reverse-block position $k$, its inclusive suffix uses the leading $k$-column part $V_k$. The Woodbury identity gives

$$
M_j^{-1}x_j=JV_k(I+V_k^\top JV_k)^{-1}e_k=T_{:k}/L_{kk}.
$$

The final equality uses the leading $k$-by-$k$ part of $L$, whose last inverse column is $e_k/L_{kk}$. Update $J$ to $J-TT^\top$ before moving to the previous block. With block width $B$, setup takes $O(dn^2+dnB+dB^2)$ dense work. In addition to the stored $nd$ coefficients, setup uses $O(n^2+nB+B^2)$ workspace for the inverse, transformed columns, and block factorization. This is $O(n^2)$ when $B\le n$. The online sweep takes $O(dmn)$ work. The blocked feature-space reference keeps a $d^2$ factor and updates its suffix using matrix multiplication. The sample-space implementation checks against two independently written feature-space paths.

## Spark replay

The tests use PyTorch FP64, 16 weight rows, the seven-level grid scaled once per weight row, and damping $0.02\|X\|_F^2/d$. Timings are medians of three repetitions after a warm-up. The following single-thread CPU runs compare the adjacent summary with both blocked exact paths on the same pinned interior paired family. Each timing covers summary or factor setup and code generation. The adjacent benchmark includes the activation-energy pass that sets the damping. The blocked exact benchmark computes that pass before timing either solver. Fixture generation, input loading, and weight scaling precede all three timers.

| Samples | Columns | Certified codes | Adjacent summary | Adjacent time | Feature-space exact | Sample-space exact |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 513 | 8,208 | 20,520 B | 23.0 ms | 10.3 ms | 10.9 ms |
| 1,024 | 2,049 | 32,784 | 81,960 B | 98.9 ms | 183.1 ms | 189.4 ms |
| 2,560 | 5,121 | 81,936 | 204,840 B | 299.9 ms | 2,416.6 ms | 2,477.0 ms |

There were zero code mismatches and no fallback on these controls. Rank-16 Frequent Directions certified one common column on the small paired control. On the $256\times513$ GPU control the adjacent path took 99.8 ms and the faster exact path took 23.8 ms. The isotropic control certified only one common column. The full-vector rank-zero implementation used a more conservative global FP64 pad. It exhausted the strict margin before the second decision on the two larger paired controls. The exact-arithmetic interval places those decisions in the correct cells.

The Qwen2.5-0.5B trace replays cover two layer-12 projections and four calibration panels. The adjacent screen was evaluated on six traces. Every row needed a fallback and the shortest certified prefix stayed at one column. The four traces with matched rank-16 Frequent Directions likewise had a shortest prefix of one column. The exact sample-space solver matched every feature-space code across all eight traces on both hardware paths. At width 4,864 with 248 samples, it took about 107 ms on CPU and 234 ms on CUDA, versus about 818 ms and 344 ms for the matched blocked feature-space path. At width 896 with 1,152 samples the feature-space path was faster on both devices. These results give a domain and a measured crossover for the compact screen and a separate dense baseline for the held-out traces.

An exact-input audit obtains the same prefix counts on all six Qwen traces and certifies every analytic code on both larger paired controls. It treats the input floats as binary rationals, computes exact signed column statistics and grid scales, and rounds all square-root bounds outward. The early fallbacks arise from the enclosures used by this method even in that audit. They leave open whether another use of the same observations can certify those particular prefixes.

## Reproduction

The dependency-free rational replay uses direct feature-space suffix linear systems as its reference. It checks all retained ranks, exact noncollinear interval endpoints, 16,887 Schur enclosures, and 3,840 adjacent carry enclosures including consecutive zero columns. It enumerates 1,024 distinct Cayley code banks and 10,240 individual product-loss penalties. The additional collision replay checks all 1,024 banks with each bridge and checks the common exact Frequent Directions factors at widths two and three for the all-unit construction. An independent replay verifies 3,700 trace completions and the conditional loss and prefix counterexample. The PyTorch replays compare every final code with reverse feature-space Cholesky. The FP64 pads are empirical. The proofs use exact arithmetic.

~~~sh
python scripts/exact_tc_c2_schur.py --dimension 5 --trials 256
python scripts/exact_tc_c2_independent.py
python scripts/exact_tc_c2_adjacent_collision.py --dimension 5
python scripts/make_tc_c2_schur_fixture.py /tmp/c2-paired.npz --regime paired-interior --rows 2560
python scripts/exact_tc_c2_adjacent_trace.py --trace /tmp/c2-paired.npz
python scripts/replay_tc_c2_schur.py --summary adjacent --trace /tmp/c2-paired.npz
python scripts/replay_tc_c2_sample_space.py --blocks 128 --trace /tmp/c2-paired.npz
~~~

The [artifact bundle](../artifacts/tc_next_questions_spark.json.gz) contains per-case prefix lengths, all timing repetitions, fixture parameters, and exact replay outputs. The [original trace manifest](../artifacts/tc_spark_trace_manifest.json) and [public trace manifest](../artifacts/tc_spark_public_trace_manifest.json) pin the model revision and NPZ digests.
