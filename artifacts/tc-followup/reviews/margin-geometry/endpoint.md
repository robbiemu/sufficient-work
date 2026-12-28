# A strict loss at fixed public scores

This extension concerns the supremum in [margin.md](../../information/margin.md). Fix $0<\rho<1$ and $r\ge3$ distinct size-$k$ subsets of $n$ candidates, $0<k<n$. Write $Q$ for the matrix of full query columns. Keep $Q^\top Q$, each $Q^\top g_a$ and a common candidate length $\|g_a\|=b>0$ fixed over all realizations. Each subset must occur as the full top $k$ with a strict cutoff for some defined mixture. Define
$$
u_i=\sum_a (\mathbf1_{a\in S_i}-k/n) g_a,\qquad p_i=Q^\top u_i .
$$
If every high and low labeling of the update pairs is realizable with margin $\delta\ge0$, then for some $x$ determined by the public data,
$$
\delta \le \delta_*-\frac r{r-1}\nu^2,\qquad
\nu=\frac{\min_i |x^\top p_i|}{\|Qx\|\,2bk(1-k/n)}>0 .
$$
Here $\delta_*$ is the unrestricted root in (2). The realizations can have different hidden dimensions.

## Proof

At a strict full witness for $S_i$, its mixture weights give a linear functional uniquely maximized on the $p_j$ at $p_i$, with positive value. Equal candidate lengths reduce the ordering to dots, and the winners average strictly above the pool. Thus each $p_i$ is nonzero and no pair are positive multiples.

Choose $x$ so the signs of $x^\top p_i$ split as evenly as possible, with no zeros. To see existence, start with any $x_0$ avoiding the finitely many zero hyperplanes. Rotate along $x_0\cos t+y\sin t$ for $0\le t\le\pi$. Choose $y$ so $y^\top p_i/(x_0^\top p_i)$ differ for every nonparallel pair, excluding only finitely many proper hyperplanes. Each dot crosses zero once. Simultaneous crossings of opposite pairs leave the positive count unchanged. Other crossings change it by one. The ending count complements the starting count, so an open interval gives a balanced split. The separator need not be an allowed request.

Label within each part low and across parts high. In any realization let $v_i$ be the signed component of $u_i/\|u_i\|$ along $Qx/\|Qx\|$. Its sign is fixed, and $|v_i|\ge\nu$ by the triangle inequality. Remove that component and append $v_i t_i$ in fresh dimensions, where the $t_i$ are the $r$ unit vertices of a centered regular simplex. The new vectors remain unit. Since $t_i^\top t_j=-1/(r-1)$ for $i\ne j$, each pairwise dot changes by $-r v_i v_j/(r-1)$. This improves every required inequality by at least $r\nu^2/(r-1)$. The unrestricted balanced obstruction applies to these new vectors and gives the bound.

## Concrete separator

In the [64-row construction](../../information/three-queries.md) take $x=(-16,0,1)$, indexing the queries from zero. In increasing order of the scalar score argument, the first 31 centered dots $x^\top p_i$ are at most $-2875\epsilon/(8C)$, and the last 32 are at least $2925\epsilon/(8C)$. Both bounds are attained. The [exact check](check.py) evaluates these projections. With $b=1$, $\|Qx\|^2=514$ and $C=4096$, this gives $\nu=2875\epsilon/(8C\cdot24\sqrt{514})$. A common scaling of all gradients cancels. Varying $\epsilon$ across instances lets this loss tend to zero, consistent with the unrestricted supremum.
