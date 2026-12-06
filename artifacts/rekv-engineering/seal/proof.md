# Outward bounds for the K10/V6 tile seal

The seal supplies the headers, code planes, and ten page geometry fields to the [integer reader](../../rekv-solve/spark/integer/proof.md). It admits finite BF16 keys and values of magnitude at most \(2^{16}\) on the \(2^{-55}\) lattice. The header selector rounds to BF16, snaps to the \(2^{-34}\) lattice, and checks the magnitude and slope caps. Snapping a BF16 value coarsens it only below \(2^{-27}\), where the snapped nonzero multiples still fit in eight significant bits. The selected signed codes always fit their ten-bit or six-bit ranges. The proof uses whichever values these steps actually store.

We use ordinary round-to-nearest binary32 and binary64, with unit roundoffs \(u=2^{-24}\) and \(u_{64}=2^{-53}\). Gram products may use fused multiply-add and any ordinary reduction order at the specified precision. The surrounding additions, products, and square roots use their declared precision. The native build disables contraction and fast math outside BLAS.

## Residual reconstruction

Let \(x\) be an input and \(\mu,\sigma,c\) its header words and code. The product \(p=\sigma c\) is exact in binary32. At most eight significant BF16 bits and ten code bits enter the product, which lies on the \(2^{-34}\) grid and has magnitude at most \(2^{17}\). Form

\[
Z=\operatorname{RN}_{32}(x-\mu),\qquad R=\operatorname{RN}_{32}(Z-p).
\]

Each nonzero difference is normal because both differences are on the \(2^{-55}\) grid. All magnitudes are at most \(2^{18}\). Since \(u/(1-u)<2^{-23}\), the entrywise error to the mathematical residual is bounded by

\[
|x-(\mu+p)-R|\le 2^{-23}(|Z|+|R|).
\]

For a page let \(m_Z,m_R\) bound the maximum row norms of \(Z,R\). The stored \(e=\operatorname{RN}_{32}(2^{-22}\operatorname{RN}_{32}(m_Z+m_R))\) bounds the maximum error row norm. The extra factor of two covers the rounded addition, and the power-of-two scaling is exact. The operator error is at most \(\sqrt{32}e\le8e\). The seal adds \(e\) to the row bound and \(8e\) to the operator bound, then multiplies by \(1+2^{-22}\) to cover both remaining roundings. Taking the translated difference first is important on the development captures, where the keys can have a large common offset.

The separately reconstructed proxy \(\widehat P=\operatorname{RN}_{32}(\mu+p)\) supplies its own row bound. Multiply the upper bound on \(M(\widehat P)\) by \(1+2^{-22}\) to cover the inverse rounding factor \((1-u)^{-1}\) and one final multiplication. The key proxy field also covers the intercept norm. The value-affine endpoint uses the upper norm bounds of the intercept and slope, adds the latter with the exact factor 32, and applies the same outward factor.

## Row norms and Frobenius

The matrices whose norms we measure have entries on the \(2^{-55}\) grid and absolute values at most \(2^{18}\). Nonzero binary32 squares and ordinary sums of these squares are normal. Their magnitudes stay below \(2^{50}\). A 128-coordinate sum of squares has at most 128 roundings per term. Summing the 32 row squares adds at most 31 more. The square root and multiplication by \(1+2^{-15}\) give upper Euclidean and page Frobenius endpoints. The same relative margin with a minus sign gives lower Euclidean endpoints. Even 162 factors of \(1-u\) or \(1+u\) fit the respective margins. Exact zero stays zero.

Every operator certificate can use the page Frobenius bound. It can also use eight times the maximum row norm, including after residual inflation. The exact bound \(\sqrt{32}M(X)\) is smaller than that cap.

## Gram bounds

For a page \(X\), compute \(G=\operatorname{RN}_{32}(XX^\mathsf T)\). The native `syrk` mirrors the computed triangle since the exact Gram is symmetric. The NumPy path computes the whole Gram. With \(r_i=\|X_i\|_2\) and \(\gamma_n=nu/(1-nu)\), ordinary sum-of-products error and Cauchy–Schwarz give

\[
|G_{ij}-(XX^\mathsf T)_{ij}|\le\gamma_{129}r_i r_j,\qquad
\|G-XX^\mathsf T\|_2\le \gamma_{129}\|X\|_F^2 .
\]

For the second inequality, test the entrywise error against two unit vectors, then bound each absolute-vector dot with \(r\) by \(\|r\|_2\). All products and sums are on the \(2^{-110}\) grid, so there is no nonzero underflow. For the radius use \(2^{-16}\) times the computed sum of squares of \(X\). Its relative loss is at most \(1-(1-u)^{159}\), leaving the radius above \(\gamma_{129}\|X\|_F^2\).

Bound \(\|G\|_2\) by the larger of the absolute row and column sums, via \(\|G\|_2\le\sqrt{\|G\|_1\|G\|_\infty}\). The symmetric native Gram needs only the row sum. The one-Gram NumPy variant can also use the smaller of this bound and \(\|G\|_F\). It computes the latter by summing squares with a \(2^{-120}\) pad before the square root. At most 1,056 subnormal product or sum roundings could enter this calculation, each at most \(2^{-149}\) in absolute value, so the pad dominates their total loss. Each path incurs fewer than 96 binary32 rounding factors beyond the first Gram radius. The final square root and \(1+2^{-15}\) margin cover those factors after adding the radius, including when a minimum chooses the lower rounded branch.

The powered variant begins with the same \(G\), exactly converts its entries to binary64, and computes up to three more Gram products. At each step \(H=\operatorname{RN}_{64}(GG^\mathsf T)\) use the same entrywise argument with \(\gamma_{33}^{(64)}\) to get

\[
\|G\|_2\le \sqrt{\|H\|_2+\rho},\qquad
\rho = 2^{-46}\widehat{\|G\|_F^2} .
\]

NumPy obtains the squared Frobenius estimate directly. The native path uses the computed trace of \(H\), which estimates the same sum of squares because its diagonal sums only nonnegative products. In either path there are at most 63 rounding factors in this estimate and \(2^{-46}(1-u_{64})^{63}>\gamma_{33}^{(64)}\). The nonzero lattice spacings through the first Gram and three further Grams are \(2^{-110},2^{-220},2^{-440},2^{-880}\). The largest entry is below \(2^{44}\) after the first Gram and \(2^{394}\) after the last. Thus none of the Gram products or sums overflows or underflows. For the final Frobenius sum, \(2^{-990}\) bounds the absolute loss of any underflow in 1,024 squares and their sums. The largest possible sum stays below \(2^{799}\).

Start with the final Frobenius estimate and walk backward through the radii and square roots. Its unpadded arithmetic has fewer than 1,100 binary64 rounding factors including the worst sequential final sum. All radius estimates already dominate their respective Gram errors. Rounding the resulting nonzero bound on \(\|G\|_2\) to binary32 is normal, since it is at least the magnitude of the largest nonzero entry of \(G\) up to the accounted rounding. The final binary32 factor \(1+2^{-15}\), after the first Gram radius and square root, absorbs these rounding factors, the conversion, and the subsequent positive arithmetic. This proves the operator output even if the wider Gram products use a different accumulation order from the first.

## Installing a seal

The scale endpoints bound the original rows from below and both original and proxy rows from above. Merge them with bounds for the rest of the same KV group. Maxima maintain both inequalities. Check the reader's magnitude limits and each value-affine endpoint against \(128U\). One binary32 successor above the rounded division by 20 covers division rounding, including a possible binary64 rounding before narrowing. Use zero for the all-zero case. The raw rows remain available to the existing restoration and dense paths.

## Optional slope-scaled metadata

The [packed slope guard](../device/packed-guard-proof.md) uses two more fields on each sealed page. They bound the maximum row norm and operator norm of \(E_w=(K-K')\operatorname{diag}(1/w)\), where \(w_j=\max(\sigma_{K,j},2^{-34})\). This path uses the actual stored headers and codes. The proxy \(\mu+\sigma c\) is exact in binary64 because it lies on the \(2^{-34}\) grid at magnitude below \(2^{18}\). Form a binary64 residual and multiply by the binary64 rounded reciprocal of the corresponding \(w_j\), then narrow the result to binary32. There are three binary64 roundings and one binary32 rounding. A nonzero exact residual has magnitude at least \(2^{-55}\); since \(2^{-34}\le w_j\le2^8\), the exact nonzero normalized entries have magnitude between \(2^{-63}\) and \(2^{52}\). The intermediates are normal. The stored binary32 matrix \(X\) has no nonzero magnitude below \(2^{-64}\) or at or above \(2^{53}\) and satisfies

\[
|(E_w)_{ij}-X_{ij}|\le 2^{-23}|X_{ij}|,
\qquad (1-u)^{-1}(1-u_{64})^{-3}-1<2^{-23}.
\]

An all-zero page stays zero. Otherwise take \(e\) so the peak of \(2^{-e}X\) lies in \([1/2,1)\). Here \(-63\le e\le53\), and binary32 scaling by \(2^{-e}\) is exact because nonzero scaled magnitudes are at least \(2^{-117}\). Set entries with magnitude less than \(2^{-32}\) to zero, giving a matrix \(Y\). Every retained binary32 entry lies on the \(2^{-55}\) lattice and has magnitude below one, so the original geometry routine and all its Gram exponent and rounding bounds apply to \(Y\). The discarded entries change its maximum row norm by at most \(\sqrt{128}2^{-32}<2^{-28}\) and its operator norm by at most \(64\cdot2^{-32}=2^{-26}\). Add these two respective bounds before undoing the scale.

The rounding error from \(E_w\) to \(X\) inflates the row bound by at most \(1+2^{-23}\). Its spectral perturbation is at most \(2^{-23}\|X\|_F\le\sqrt{32}2^{-23}\|X\|_2\), so \(1+2^{-20}\) covers the operator inflation. Apply the common factor \(1+2^{-19}\) after the discarded-entry term. It covers the required inflation with room for the binary32 addition and multiplication, since \((1-u)^2(1+2^{-19})>1+2^{-20}\). The final power-of-two rescale is exact on the nonzero bounds. The row limit as before caps the stored operator bound by eight times its outward row bound.

The first ten fields retain their \(2^{26}\) limits. The extra fields are below \(2^{60}\) because the normalized-page Frobenius bound is at most \(64\) up to the displayed margins and its scale is at most \(2^{53}\). The projected query factor is below \(2^{25}\) on the admitted domain. Both scaled products in the device guard are finite, and the minimum with the original products maintains the bound on the key-error term. The wider logit polynomial uses its own coefficient limits from the device proof.
