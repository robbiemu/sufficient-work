# Transporting a spectral endpoint bound to positive budgets

**Proposed result awaiting independent review.** Use the fixed in-range ternary model with squared product losses, and write $E_t=D_t-N_t$, $s_t=\|C_t\|_{\rm op}$, $H_2=C_2C_2^\top$. Assume $H_2$ has at least two distinct eigenvalues, and let $g>0$ be the smallest difference between distinct eigenvalues on the full output space. Let $L_0$ be any certificate satisfying

$$
\|L C_1 R^\top\|_{1,e}-\|C_1\|_F^2\ge L_0
\quad\text{for all orthogonal }L,R\text{ with }LH_2L^\top\text{ diagonal}. \tag{1}
$$

The sum of block nuclear norms less the squared Frobenius norm gives one such certificate. The finite calculation in the [rank-two endpoint note](rank-two-endpoint.md) proposes the exact endpoint as $L_0$ when $\operatorname{rank}C_1\le2$. The bounds below only assume (1). Let $m$ be the common output dimension. Take $k=n_1$ for any first product, or $k=\operatorname{rank}C_1$ if its rank is at most two. If $C_1=0$ its loss floor is attained throughout. Define $\kappa=1+\sqrt2$ and $\eta=\kappa s_2 E_2$.

* For deterministic axes, whenever $\eta<g/2$,

  $$
  D_1\ge L_0-\sqrt{2mk}\,s_1\frac{\eta}{g-\eta}. \tag{2}
  $$

* For all budgets, including conditional randomization of axes,

  $$
  D_1\ge L_0-K E_2,\qquad
  K=\frac{\kappa s_2}{g}\max\{2\sqrt{2mk}\,s_1,\;2(L_0-N_1)_+\}. \tag{3}
  $$

If $H_2$ is scalar, its commutation with $H_1$ gives simultaneous floors. The prior [stability proof](../../axes/stability.md#a-sharp-cost-certificate) bounds the off-diagonal part of the Gram in the actual axes. The estimate here uses that bound and a spectral gap to compare the first loss with a supplied certificate at the second floor. The earlier work also gave an upper construction by aligning a gapped Gram exactly. [Independent stability review](../stability/review.md)

## Moving the actual axes

In a fixed configuration let $H=LH_2L^\top$, $D=\operatorname{diag}(H)$ and $A_0=H-D$. The earlier single-task inequality gives $\|A_0\|_*\le\kappa s_2 E_2=\eta$. The min-max characterization bounds the difference of corresponding ordered eigenvalues of $H$ and $D$ by $\|A_0\|_{\rm op}\le\eta$. When $\eta<g/2$, ordering them gives coordinate clusters of the correct multiplicities. Every $D_{jj}$ belongs to exactly one interval $[\lambda_s-\eta,\lambda_s+\eta]$ about a distinct eigenvalue of $H$. Let $P_s$ be its true spectral projector and $J_s$ the indices of the corresponding cluster. For $j\in J_s$ the distance from $D_{jj}$ to every other eigenvalue is at least $g-\eta$, giving

$$
(g-\eta)^2\|(I-P_s)e_j\|_2^2
\le\|(H-D_{jj}I)e_j\|_2^2=\|A_0e_j\|_2^2 .
$$

Choose in each cluster the principal frame isometry from its coordinate subspace to $\operatorname{im}P_s$. Together these form an orthogonal $W$ on all of $\mathbb R^m$. Its contribution from that cluster to $\|W-I\|_F^2$ is $2\sum_l(1-\cos\delta_l)$, where $\delta_l$ are the ordinary principal angles of that pair of equal-dimensional subspaces. This is at most $2\sum_l\sin^2\delta_l=2\sum_{j\in J_s}\|(I-P_s)e_j\|_2^2$. Sum over clusters and use $\|A_0\|_F\le\|A_0\|_*$ to obtain

$$
W^\top H W\text{ diagonal},\qquad
\|W-I\|_F\le\sqrt2\,\eta/(g-\eta).
$$

Take $M=LC_1R^\top$ for the actual first private basis. At first rank two, the [plane compression lemma](../../../tc-overnight/shared/theory/nuclear-axes.md#a-plane-can-be-put-on-two-axes-without-increasing-any-entrywise-norm) yields a possibly different first private basis with only two active columns and entrywise norm no larger. At rank one, align the single private direction. Use this narrower $M$ when taking $k$ equal to the first rank. In all cases the integer product-mean bound gives $D_1+\|C_1\|_F^2\ge\|M\|_{1,e}$, and the nuclear estimates for task 2 still use its actual configuration.

Now (1) applies to $W^\top M$ since $W^\top L$ diagonalizes $H_2$. Cauchy–Schwarz over the $mk$ active entries and the first operator norm give

$$
\|W^\top M-M\|_{1,e}\le\sqrt{mk}\,\|(W^\top-I)M\|_F
\le\sqrt{mk}\,s_1\|W-I\|_F .
$$

This proves (2). For $\eta<g/2$ replace $g-\eta$ by $g/2$ to get a linear bound. At $\eta\ge g/2$ use $D_1\ge N_1$ to bound any decrease below $L_0$. Taking the larger of the two slopes gives (3) at every fixed configuration. Averaging (3) is valid under the conditional product-mean and range assumptions, while (2) was established for one fixed configuration.

## A joint-rank-six budget

For the six-dimensional matrices in the [endpoint example](rank-two-endpoint.md#a-strict-gap-example-with-unequal-nonzero-angles), the following direct certificate uses the earlier two-vector lemma. At the second floor the common axes can rotate separately in the three displayed coordinate pairs. After private plane compression the exact minimum within each pair is its increasing concave two-vector cost at the angular distance to its private eigenbasis. One pair is scalar. The two anisotropic eigenbases divide the private angle circle into two gaps. In each gap each angular distance is a minimum of two affine functions, so their composed costs have a concave sum. A minimum is at one of the two eigenbases. Their unscaled block-cost squares are $(25,169/5,4)$ and $(11881/265,25,4)$, and $169/5<11881/265$. Hence (1) holds with $L_0=(15+13\sqrt5)/40>11/10$.

Here $N_2=1/2$, $g=1/4$, $m=6$, $k=2$, $s_2=1$, and $s_1=\sqrt{16+2\sqrt{13}}/8<5/8$. In (2), $E_2\le1/400$ implies $\eta<1/160$, so $D_1>11/10-25/312>61/60$. Thus a deterministic budget of **$D_2\le201/400$** still forces the first loss above $61/60$.

For conditional mixtures, $L_0<3/2$ and $N_1\ge0$. Using $\sqrt6<5/2$ and $\kappa<5/2$ gives $K<125/2$ in (3). At **$D_2\le401/800$**, (3) gives $D_1>11/10-5/64=327/320$. Both statements keep the first loss strictly above the value $1$ obtained by giving each spectral block separate first private axes at the floor. The estimates are lower bounds at these positive budgets. The exact positive-budget frontier for this example remains undetermined here. [Arithmetic replay](check_new.py) · [Expected output](check_new.txt)

An explicit rotation also gives a strict improvement over $L_0$ at positive budgets. Begin with the minimizing private basis and the minimizing axes inside the three blocks. Keep the coordinate axes in the first and last blocks. Before multiplication by $1/8$, rows one and five of the first product are $(4,0)$ and $(1,0)$. Rotate just these two rows to $(4c+s,0),(c-4s,0)$ for $c=\cos t$, $s=\sin t$, $0<t<\arctan(1/4)$. Their first cost drops by $[5(1-c)+3s]/8$. The second product has only one active entry among these rows before the rotation, of size one. Keeping its private basis gives $D_2=1/2+c+s-1$. With $\tan(t/2)=1/1000$, the exact attainable pair is

$$
D_2=\tfrac12+\tfrac{1998}{1000001},\qquad
D_1=L_0-\tfrac{3005}{4000004}.
$$

The shared partial-identity lift attains both costs. In particular the deterministic optimum lies strictly between $61/60$ and $L_0$ at this specified budget. Along this family the ratio of the improvement in $D_1$ to the second excess tends to $3/8$ as $t\downarrow0$. [Arithmetic replay](check_new.py)
