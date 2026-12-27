# Price reducing planes by a symmetric charge

For any orthogonal projection $P$ define
$$
 H(P)=\tfrac12\sum_j(\sqrt{P_{jj}}+\sqrt{1-P_{jj}}-1).
$$
For any real rectangular $M$ write $P_t=1_{(t,\infty)}(\sqrt{MM^\top})$. Try to prove or disprove
$$
 \int_0^\infty H(P_t)\,dt\ \le\ \|M\|_{1,e}-\|M\|_* . \tag{C}
$$
This is a possible path to the [whole weighted support problem](weighted-planes.md). The [row integral counterexample](../axes/superlevels/README.md#example-and-boundary) uses a different, one-sided charge. No angle, scale or width restriction is built into (C). Test near-diagonal perturbations, repeated rows, diffuse Laplacian projectors and very different spectral scales. If needed inspect a smaller charge with the same two-dimensional costs.

**Why it would work.** For any pair $P,Q$ in ambient dimension $n$, twice the principal fold charge $F$ is $\|P-Q\|_*+\|P+Q-I\|_*-n$ by the two-by-two decomposition. Bound each norm by its sum of column lengths. In column $j$ the two lengths are the sine and cosine of half the angle between $(2P-I)e_j$ and $(2Q-I)e_j$. Folding that half-angle toward the nearer endpoint of $[0,\pi/2]$ gives no more than the sum of the folded half-angles to $e_j$ by the projective triangle inequality. The function $\cos x+\sin x-1$ is nondecreasing and subadditive on the folded domain, extending it by its maximum. This proves $F\le H(P)+H(Q)$. Integrate at all spectral levels of the two priced products to get (P) if (C) holds.
