# Optional packed-guard bounds

The [mixed-reader arithmetic proof](../../rekv-solve/spark/integer/proof.md) covers the packed scores, local weights, numerators, final reduction and BF16 return. The optional producer changes the projected query code selection and the bound on each page's key error. It uses the same score reconstruction and output proof.

## Projected query codes

The reciprocal variant chooses the query codes by multiplying the projected query by a single round-to-nearest FP32 reciprocal of the query step for that head and tile. It clips to the original signed range before integer rounding and measures the actual residual with the same FMA. The proof needs an in-range integer and the measured residual. Either code-selection rule satisfies these conditions.

## Slope-scaled key error

Let \(E=K-K'\) on a page and let \(w_j=\max(\sigma_{K,j},2^{-34})\) for each coordinate. Set \(E_w=E\,\operatorname{diag}(1/w)\). The score error contributed by the stored key proxy is

\[
 s E q = s E_w (q\odot w).
\]

The BF16 query and \(w\) have an exact product in FP32 on the admitted grids. Applying the existing inflated scaled-norm routine to \(q\odot w\) gives an upper bound \(P\ge (1+2^{-20})s\|q\odot w\|_2\). The replacement key terms in the infinity and Euclidean logit radii are

\[
 \min\{Q M(E),P M(E_w)\},\qquad
 \min\{Q S(E),P S(E_w)\}.
\]

Each choice is a valid upper bound by the relevant matrix norm. The existing outer inflation covers product rounding, including either result of the minimum. The key code residual and arithmetic terms are computed as before.

At sealing, the computed normalized residual uses the exact FP64 proxy, a binary64 subtraction and a binary64 division. Every nonzero result is normal. Its entrywise perturbation from the exact matrix is bounded by \(2^{-50}\) times the magnitude of the computed entry. For row norms this gives a relative norm perturbation of at most \(2^{-50}\). For the operator norm the perturbation is at most \(\sqrt{32}\,2^{-50}\) times the computed matrix's operator norm, using its Frobenius norm. The seal's factor \(1+2^{-46}\) and upward FP32 narrowing cover these losses. Clamping the operator bound by eight times its outward row bound preserves validity on a 32-row page. [Seal calculation](../bounds/slope_scaled.py)

## Radius up to two

The wider guard uses the original polynomial for \(0\le d\le1\). For \(1<d\le2\), take \(f(d)=1+d/2+d^2/3\). For \(0\le |x|\le d\), the exponential series gives

\[
 |\exp(x)-1|\le |x| f(d),\qquad
 \sum_{n\ge3}\frac{2^{n-3}}{n!}=\frac{e^2-5}{8}<\frac13.
\]

The stored FP32 coefficient for \(1/3\) is rounded up. The existing relative and absolute padding covers the same operation counts. Since the row and operator alternatives are paired and each operator field is clamped, a valid tile has \(D<32\). The wider guard has \(f\le10/3\) and \(F\le20/3\). With \(m_b<2^{20}\), \(\sum|e-b|\le16\) and \(M(V),M(V-V')\le2^{26}\), these inequalities give \(E<2^{11}\), \(B_t<2^{25}\) and \(A_t<2^{52}\) including the existing pads. The larger scalar factors still leave absolute amplification below \(2^{55}\) in the local coefficients. These are within the ranges used by the subsequent merge and return proof. The device rejects a packed head with any \(d>2\) in this variant.
