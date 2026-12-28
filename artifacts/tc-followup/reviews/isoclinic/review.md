# Independent audit of the shared-factor isoclinic frontier

The deterministic frontier and its conditional two-mode chord hold for two equal-rank flat products under the stated width condition. Both the ambient output rotation and the private rotations may mix the principal planes. The unequal-rank note gives a lower bound for the stated class and attains it when the projected smaller space lies in the least positive left singular subspace. The repeated-plane supplement's equality classification, rate examples and diagonal-truncation estimate also hold. The recognition paragraph in the equal-rank note should include the width test when implementing that revision. Rank, spectra and scalar compression alone omit it. [Equal ranks](../../axes/isoclinic.md) · [Unequal ranks](../../axes/unequal.md) · [Supplement](../stability/supplement.md)

The audit uses the shared product-unbiased ternary model at revision **8e0069e1566e73d77940a5c363b619a09b0ceaa7**. The source files and criterion are pinned in the input manifest. A separate note develops new sufficient conditions for removing both width restrictions, including all budgets at ranks up to four. That deduction can be reviewed independently. [Model](../../../tc-overnight/shared/theory/nuclear-axes.md#model) · [Input digests](inputs.sha256) · [Additional width results](wide.md)

## Arbitrary common and private axes

Let \(N_i=p(d_i-d_i^2)\) and \(e_i=(D_i-N_i)/d_i\), where \(D_i\) is expected squared Frobenius error. Conditional on fixed axes, any integer decoded matrix of mean \(T_i\) has expected squared norm at least its entrywise absolute sum \(\|T_i\|_{1,e}\), by \(z^2\ge |z|\) and Jensen's inequality. After division by \(d_i\), the normalized target is a partial isometry. Thus \(e_i\) is at least its entrywise sum minus \(p\). This reasoning allows arbitrary coupling between the shared weight and both input draws satisfying the product means.

Suppose the second width is exactly \(p\). Its normalized columns \(v_i\) are orthonormal in the entire output space, also after a private basis change. Set \(h_i=\|v_i\|_1-1\), so \(\sum h_i\le e_2\). Write \(c=\cos\phi,\ s=\sin\phi,\ \beta=c+s-1\), with \(0<\phi\le\pi/4\). If \(h_i<\beta\), then \(\|v_i\|_\infty\ge 1/\|v_i\|_1>1/\sqrt2\). Bessel's inequality prevents any two retained columns from using the same dominant coordinate. Give these \(g\) coordinates the signs of their dominant components and call the coordinate frame \(S\). Let \(R\) be the corresponding frame of retained columns. Its column angles \(\alpha_i\) to the matched signed coordinates obey \(0\le\alpha_i<\phi\), since \(\cos\alpha_i+\sin\alpha_i\le\|v_i\|_1\) and \(\alpha_i<\pi/4\).

Let \(P\) project onto the first image. Splitting the first target into the chosen coordinate rows and the complementary rows lower bounds its entrywise sum by the sum of the two nuclear norms. If \(\lambda_j\) are the \(g\) eigenvalues of \(S^\top P S\), these norms sum to

\[
p-g+\sum_{j=1}^g(\sqrt{\lambda_j}+\sqrt{1-\lambda_j}).
\]

Indeed, with first image frame \(U\), the right Gram of the complementary row restriction on its active singular space is \(I_p-U^\top SS^\top U\). This gives the \(p-g\) additional ones including when some \(\lambda_j\) vanish. The output dimension and the first private width do not enter the expression.

Use \(W=P\) for \(\theta\le\pi/4\) and \(W=I-P\) for \(\theta>\pi/4\). Then \(R^\top W R=c^2I_g\). With \(X=\|WS\|_*\) and \(Y=\|(I-W)S\|_*\), the row split gives \(e_1\ge X+Y-g\). Trace duality gives \(\sum\cos\alpha_i=\operatorname{tr}(S^\top R)\le cX+sY\). Each signed axis has projection on \(\operatorname{im}W\) of length at most \(\cos(\phi-\alpha_i)\) by the angle triangle inequality. Summing these lengths bounds \(X\). Substitution, using \(c\ge s\), gives

\[
X+Y\ \ge\ \sum_i\frac{\cos\alpha_i-(c-s)\cos(\phi-\alpha_i)}{s}
=\sum_i\big[\cos(\phi-\alpha_i)+\sin(\phi-\alpha_i)\big].
\]

All terms involve only the retained columns. When \(g=0\), the conclusion is \(e_1\ge0\). For the remaining cases set \(f(x)=\cos x+\sin x-1\) and \(G(u)=f(\phi-f^{-1}(u))\). The last inequality gives \(e_1\ge\sum_{i=1}^p G(\min\{h_i,\beta\})\). Switching to \(I-P\) exchanges the two nuclear terms and is valid in any larger ambient space.

## Budget, attainment and an exact example

Eliminating the angle gives the single-radical expression

\[
G(u)=s(1+u)+c\sqrt{2-(1+u)^2}-1.
\]

Its interior second derivative is \(-2c[2-(1+u)^2]^{-3/2}<0\). It decreases strictly from \(\beta\) to zero and is an involution, including at \(\phi=\pi/4\) by continuity. For a fixed sum of capped costs, moving mass between two interior entries to an endpoint weakly reduces the sum of their \(G\) values. The minimum uses the full available sum up to \(p\beta\). Consequently at \(b=j\beta+u<p\beta,\ 0\le u<\beta\), the minimum normalized first excess is \(F_p(b)=(p-j-1)\beta+G(u)\). This piecewise curve is its own inverse on \([0,p\beta]\), so the argument also applies when only the first width is \(p\). For \(b\ge p\beta\) the minimum is zero. Negative budgets are infeasible. For \(\phi=0\) the two images coincide or are perpendicular and both floors are attained for every feasible budget.

For positive \(\phi\), pair the principal vectors so the cross Gram is \(\cos\theta I_p\). Their residuals after projection supply \(p\) mutually perpendicular planes. Separate right rotations permit a single scaled vector in one column per plane with all other columns zero. Align \(j\) planes to the first task, one at angular distance \(f^{-1}(u)\) from the second line class on the shorter arc, and the others to the second. Extend these axes through \(\operatorname{im}A\) first, lift its basis through \(A\), and enlarge a shared kernel basis until both transformed input kernel blocks are in range. The transformed weight is a rectangular partial identity. Adjacent input rounding then attains the two entrywise moment bounds together. Compactness of the general linear group is unnecessary for this construction.

For example, take \(p=2,\ d_1=d_2=1,\ (c,s)=(4/5,3/5)\). At \(b=1/5\) the first deterministic loss is \((3+4\sqrt{14})/25\), whereas the two endpoint configurations with mixing probability \(1/4\) attain \(3/5\). Concavity gives \(e_1+e_2\ge p\beta\) in each fixed configuration, so taking expectations proves sharpness of the chord when the means and rounding hypotheses hold conditional on the mode. At \(b=0\), zero excess forces a signed partial matching and hence an aligned second image. If instead the two principal angles are \(0,\pi/2\), both floors can be zero even for these identical singular lists.

## Unequal ranks and the repeated-plane supplement

For the first product \(U\Lambda Z^\top\) of rank \(q\ge p\), let \(M=U^\top SS^\top U\). The two row nuclear norms are \(\|M^{1/2}\Lambda\|_*\) and \(\|(I-M)^{1/2}\Lambda\|_*\). Their excess over \(\operatorname{tr}\Lambda\) is at least \(\operatorname{tr}(K\Lambda)\), where \(K=M^{1/2}+(I-M)^{1/2}-I\succeq0\). Thus it is at least \(d_1\operatorname{tr}K=d_1(X+Y-g)\), with \(d_1\) the smallest positive singular value. The previous reasoning delivers a lower bound. If \(PV\) lies in the \(d_1\) eigenspace of the first left singular operator, its normalized columns for \(0<\theta<\pi/2\) can be chosen among the first singular vectors. Every remaining singular vector is orthogonal to the entire second image. Its private column can therefore be placed on an independent common axis at exactly its individual floor. Coincident nested eigenspaces at \(\theta=0\) and orthogonal images at \(\pi/2\) give the two endpoint constructions.

In the source's two-dimensional exception \(P=I\), the second line is at \(45^\circ\) to both first singular vectors, although its angle to the first image is zero. The Grams fail to commute. At the second floor the two first row lengths are \(\sqrt{5/8}\), their inner product has absolute value \(3/8\), and their parallelogram area is \(1/2\). Aligning one row gives entrywise cost \(6/\sqrt{10}\), hence loss \(6/\sqrt{10}-5/4>1/4\), as claimed. [Unequal-rank example](../../axes/unequal.md#why-the-eigenspace-hypothesis-matters) · [Original plane formula](../../../tc-overnight/shared/theory/nuclear-axes.md#private-right-rotations-and-the-common-axis-tradeoff)

For \(k\) paired \(45^\circ\) lines, put \(\beta_0=\sqrt2-1\). The commutator has \(2k\) singular values \(d_1^2d_2^2/2\). Substitution into the trace-norm stability bound gives \(E_1/d_1+E_2/d_2\ge k\beta_0\), where \(E_i=D_i-N_i\). Only the \(k+1\) grid points attain equality deterministically. This also follows directly from the strict \(G\)-arc inequality above. In the supplement's column proof, at entrywise norm \(\sqrt2\) matching the entrywise and nuclear bounds on the off-diagonal outer product forces precisely two equal magnitudes. A single axis gives the other equality case.

The supplied scaling constants follow from \(\epsilon^2=k d_1^4d_2^4/2\) for these Frobenius commutators. In particular the optimal mixed maximum at \(d_1=d_2=d\) is \(k\beta_0d/2\), giving the lower coefficient \(2^{-7/8}\beta_0 k^{7/8}\) for \(\epsilon^{1/4}\). At \(k=1,\ d_1=a,\ d_2=\sqrt g,\ E_2=0\), the first excess is \(\beta_0a=(2-\sqrt2)\epsilon/(ag)\). Letting \(a\) vary gives the stated \(2^{1/4}\beta_0\sqrt{\epsilon/g}\) expression. With the shifted Grams in full dimension \(2k\), the spectral widths are both \(\delta\) and the product norms are at most \(\sqrt2a\). Their nuclear commutator is \(k\delta^2\) and \(\epsilon=\sqrt{k/2}\,\delta^2\). This gives the asserted \(k^{3/4}\) growth at the square-root scale, including the factor \(2^{-1/4}\beta_0\) for the sum at \(k=1\). At smaller common angles the two flat lines instead give \(\epsilon=\sqrt{2k}\,a^2g\sin\theta\cos\theta\), yielding the supplement's linear lower bound in \(\epsilon/(ag)\).

For the discarded diagonal of a rank-\(q\) positive matrix, sorted spectral and diagonal entries give \(\|\mathcal O(P)\|_F^2\ge\sum_j(\lambda_j-d_j)^2\) by trace rearrangement. The leading \(q\) differences sum to the discarded trace, so Cauchy–Schwarz yields the claimed ratio \(q/(q+1)\). For \(I-\mathbf1\mathbf1^\top/(q+1)\) the squared tail is \(q^2/(q+1)^2\) and the squared off-diagonal norm is \(q/(q+1)\). Substitution into the earlier Procrustes estimate gives the new coefficient. At full rank the tail vanishes. The general distortion coefficient has no matching sharpness proof here. [Stability certificate and construction](../../axes/stability.md) · [Reviewed supplement](../stability/supplement.md)

## Reproduction and scope

From the repository root run **python3.11 -B artifacts/tc-followup/reviews/isoclinic/check.py**. The standalone replay uses rational rotations, independent cross-plane and private perturbations, both orders of the acute angle, varied widths and ranks, nonaligned singular directions, a shared gauge with a nontrivial kernel, and conditional two-mode expectations. The frontier comparisons use squared inequalities in rational arithmetic. Finite tests accompany the proof and do not certify unsampled configurations. [Independent script](check.py) · [Expected output](check.txt) · [Directory hashes](SHA256SUMS)

The distortion laws use free exact real axes, an unrestricted common invertible inner transform, the fixed in-range scalar format and product unbiasedness. The encompassing finite-rate criterion also asks about overload, paid transforms, vector codebooks and nested-lattice quantization. These calculations settle the stated subfamilies of the ternary problem. [Versioned criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
