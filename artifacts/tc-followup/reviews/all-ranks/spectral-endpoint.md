# The second floor at arbitrary spectra

**New result proposed for independent review.** In the [fixed shared-factor model](../../../tc-overnight/shared/theory/nuclear-axes.md#model) let both products $C_i=AB_i$ have operator norm at most one, with arbitrary ranks, singular amplitudes and private widths. Write $H_2=C_2C_2^\top$. Let $E_s$ run through the orthogonal spectral projectors for its distinct eigenvalues, including the zero eigenspace when it is present. At $D_2=N_2$ one has

$$
D_1\ge L=\sum_s\|E_sC_1\|_*-\|C_1\|_F^2 . \tag{1}
$$

**Equality in (1) is attainable exactly when the private Grams $M_s=C_1^\top E_s C_1$ commute pairwise.** Failure of commutation gives a strictly positive gap between $L$ and the attainable infimum. This criterion is invariant under a private basis change.

The earlier [nonflat result](../../../tc-overnight/shared/theory/nonflat-spectra.md) and [its review](../../../tc-overnight/reviews/spectra/review.md) characterize equality in the principal-angle bound normalized by the least amplitudes. The sum in (1) retains every spectral block and every first singular amplitude. The earlier two-plane example computes these same block costs for orthogonal projected columns. The [weighted result](../../../tc-overnight/shared/theory/weighted-planes.md#two-bounds-from-a-coordinate-subspace) explicitly uses projected row-block nuclear norms, and the [weighted equality argument](../../../tc-overnight/shared/theory/weighted-equality.md) uses their matching-support equality condition. The criterion here applies that condition simultaneously to every eigenspace of $H_2$. When the first rank is at most two, the [finite endpoint solver](rank-two-endpoint.md) computes the value also in the strict-gap case.

At its nuclear floor the oriented second product has at most one nonzero in each row and column. Its output Gram is diagonal, so the common axes consist of orthonormal bases in the eigenspaces of $H_2$. Conversely every such choice allows a private basis attaining the second product's entrywise nuclear minimum. In the selected output axes the first product splits into the coordinate row blocks $E_s C_1$. Their entrywise norms dominate their nuclear norms. The integer-output product-mean bound gives (1).

Equality requires equality of the nuclear and entrywise norms in every first row block. The characterization by a nuclear dual maximizer gives at most one nonzero per row and column of that block. Each block's private Gram is then diagonal in the same first private basis. Simultaneous orthogonal diagonalization of the real symmetric $M_s$ is equivalent to pairwise commutation.

For sufficiency choose such a common private eigenbasis. In every block the nonzero projected first columns are orthogonal. Take their normalized directions as the corresponding output axes. They can use different output coordinates in different blocks even when they belong to the same first private column. Every positive eigenspace lies in $\operatorname{im}C_2\subseteq\operatorname{im}A$. Thus each corresponding projector preserves $\operatorname{im}A$, as does the zero projector obtained by subtracting their sum from the identity. Thus one can finish the output basis in each block inside $\operatorname{im}A$ first and then outside, ordering all axes in $\operatorname{im}A$ first. The second product still has orthogonal nonzero rows and admits its own private matching rotation. The common partial-identity lift and adjacent input rounding attain both costs at once. If the private Grams fail to commute, every set of common axes diagonalizing $H_2$ and every choice of first private axes has entrywise cost strictly above the summed nuclear bound. These axes form a compact set and the cost is continuous, so the gap is positive even allowing a limiting sequence of inner maps.

## Flat first and second products at arbitrary angles

If the second product is flat, its eigenspaces are $Q=\operatorname{im}C_2$ and its orthogonal complement, omitting empty blocks. In a first thin singular frame $C_1=U\Lambda Z^\top$ the commutation condition reduces to

$$
[U^\top P_Q U,\Lambda^2]=0 .
$$

Indeed $M_Q$ commutes with its complement exactly when it commutes with $C_1^\top C_1$. In the thin private frame this is $[\Lambda (U^\top P_Q U)\Lambda,\Lambda^2]=0$, equivalent to the displayed expression by invertibility on the active space. When both products are flat it holds automatically, and the exact first excess at the second floor is $d_1\sum_i(\cos\theta_i+\sin\theta_i-1)$, for any principal angles and ranks. When the condition holds for a nonflat first product, simultaneous diagonalization on its image pairs singular amplitudes $a_i$ with the eigenvalues $\cos^2\theta_i$ of the compression. The exact first loss is then

$$
N_1+\sum_i a_i(\cos\theta_i+\sin\theta_i-1),
$$

padding with angles $\pi/2$ for surplus first directions. This recovers the sharper second-floor example with unequal singular amplitudes in the [width review](review.md#examples-and-reproduction).

## Small examples

Take $A=I_3$, $C_2=\operatorname{diag}(1,1/2,1/4)$. With $C_1$ rows $(1/4,0),(0,1/4),(-1/4,0)$ the three private Grams commute, even though the first output Gram has a nonzero $(1,3)$ entry and does not commute with $H_2$. The identity axes attain the sum of the three nuclear terms. Thus equality in (1) can put the first product strictly above its own nuclear floor.

For a failure set the three rows of $C_1$ to $(1,0)/4,(1,1)/4,(1,0)/4$. The first two private Grams have a nonzero commutator. At the second floor, the common output axes are fixed up to signs and order. Between successive private rotations aligning a row to a coordinate, the total entrywise sum is $a\cos t+b\sin t$, positive and strictly concave on that interval. A minimizing rotation therefore aligns one row. Aligning $(1,0)$ gives entrywise sum $1$, and aligning $(1,1)$ gives $3\sqrt2/4>1$. Thus the exact first loss is $1-4/16=3/4$, whereas (1) gives $(2+\sqrt2)/4-1/4$. Their positive difference is $(2-\sqrt2)/4$. The product is in range since its Frobenius norm is $1/2$. These two examples use the same simple second spectrum. [Exact replay](check_new.py) · [Expected output](check_new.txt)

The criterion decides sharpness of the block nuclear lower bound at the second floor. When it fails, the joint minimization over the first private basis remains. At positive second excess, output bases can mix eigenspaces of $H_2$ and (1) no longer follows from the second-floor equality condition.
