# A sorted diagonal gives one bound for all budgets

This is a new deduction for independent review. Keep the assumptions, endpoint certificate $L_0$ in (1), and notation of [the near-floor note](../all-ranks/near-floor.md). In particular $s_i=\|C_i\|_{\rm op}$, $E_i=D_i-N_i$ and $g$ is the least distinct spectral spacing of $H_2$ on the **full** output space. When $H_2$ is nonscalar, deterministic policies and conditionally valid mixtures satisfy

$$
 D_1\ge \max\left\{N_1,\ L_0-(1+\sqrt2)\sqrt{2mk}\,s_1s_2 E_2/g\right\}.
$$

**Proof.** In the actual axes sort $D=\operatorname{diag}H$ decreasingly, $H=LH_2L^\top$, and put the decreasing eigenvalues of $H$ in $\Lambda$. The first $j$ entries of $D$ sum to at most the first $j$ eigenvalues. Indeed they sum the eigenvalues with weights in $[0,1]$ of total $j$, by orthogonality. Total traces agree. Summation by parts against the decreasing diagonal of $D$ gives $\operatorname{tr}(\Lambda D)\ge\operatorname{tr}(D^2)$. Therefore

$$
 \|H-\Lambda\|_F^2\le2\|H-D\|_F^2\le\|H-D\|_*^2.
$$

The last inequality follows since the positive and negative eigenvalues of $H-D$ have equal total magnitudes. Let $P_j$ project onto the full eigenspace of $\Lambda_{jj}$ in $H$. Even at ties,

$$
 g^2\sum_j\|(I-P_j)e_j\|^2\le\sum_j\|(H-\Lambda)e_j\|^2.
$$

Pair each coordinate cluster with its assigned eigenspace using principal frames. The resulting orthogonal $W$ satisfies $W^\top H W=\Lambda$ and $\|W-I\|_F^2\le2\sum_j\|(I-P_j)e_j\|^2$, since $1-\cos x\le\sin^2 x$ for principal angles. For a first orientation $M$ with at most $k$ active columns and entrywise cost no greater than the actual one, the cost increase under $W^\top$ is at most $\sqrt{mk}\,s_1\|W-I\|_F$. Apply the endpoint certificate there, use [the column estimate](../../axes/stability.md#a-sharp-cost-certificate) $\|H-D\|_*\le(1+\sqrt2)s_2 E_2$ and average the linear inequality over modes.

**Private width.** One can use $k=\min\{n_1,q(q+1)/2\}$ for $q=\operatorname{rank}C_1$, or $k=q$ through rank three by [coordinate elimination](../../axes/compression.md#eliminate-one-coordinate-by-a-reflection). Write the nonzero columns as $\sqrt{w_j}v_j$ with unit $v_j$. More than $q(q+1)/2$ outer products $v_jv_j^\top$ are linearly dependent on the common $q$-space. A dependence has both signs by its trace. Move the weights along it until a weight vanishes in either direction. The left Gram stays fixed, and concavity of $\sum_j\sqrt{w_j}\|v_j\|_1$ gives a no-worse endpoint. Iterate. Equal left Grams ensure the modified matrix is a private orthogonal rotation by extending the isometry between their row families. Only the entrywise converse uses this rotation.

**Gap dependence.** Take $A=I_2$, $C_1$ a left rotation of $\operatorname{diag}(1,1/2)$ by $\pi/4$ and $C_2=\operatorname{diag}(1,b)$, $0<b<1$. Aligning first axes instead of second saves $6/\sqrt{10}-3/2$ by the [exact plane law](../../../tc-overnight/shared/theory/nuclear-axes.md#exact-budget-law-when-the-products-together-have-rank-at-most-two). With $g=1-b^2$ and $c=\sqrt{1-g/2}$ the required second excess is $(1+b)(1/c-1)=g(1+b)/(2c(1+c))$, asymptotic to $g/2$. Thus a uniform slope must grow at least as $1/g$ as $b\uparrow1$, even with both spectra bounded away from zero.

In [the six-axis example](../all-ranks/rank-two-endpoint.md#a-strict-gap-example-with-unequal-nonzero-angles) the slope is below $(5/2)\cdot5\cdot(5/8)\cdot4=125/4$. Hence $D_2\le201/400$ forces $D_1>11/10-125/1600=327/320$ even for mixtures. The coefficient is an upper bound on the rate of improvement. Is there a sharp slope for this example as $E_2\downarrow0$? [Rational checks](check.py)
