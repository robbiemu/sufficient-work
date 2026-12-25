# Review of the positive vector obstruction

**Verdict.** I support the [proof](../../shared/theory/positive-vectors.md) on the revision in [inputs.sha256](inputs.sha256), based on project commit 40977a929f31b931c4372f2c9e1d462c6d3c5b1b. The [supplied replay](../../shared/theory/positive_vectors.py) matched its [transcript](../../shared/theory/positive_vectors.txt) byte for byte. My [independent checks](check.py) also [passed](check.txt). The general results depend on the argument below and in the proof.

The result concerns the specified finite source for each fixed triple of book sizes, two real coordinates, and fixed public books of unrestricted precision. Only encoder randomization is allowed. For both encoder classes all nonnegative second budgets are feasible, the first infimum is zero and the stated cutoffs decide attainment. In particular a request for an attaining code at every feasible budget is impossible even for strictly positive data and nonsingular source matrices. This is a partial result for [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). General source laws, additional decoder rules and the broader rate and transform regimes remain open here. The cap formula is asymptotic. It gives no finite-cap optimizer for arbitrary caps.

I read “below the cutoff” and the claim about $2h-1$ words with $B\ge0$, as in the budget law. Negative budgets are infeasible regardless of book sizes.

## Why randomization and singular words do not remove the obstruction

The low and high input types are distinguishable locally where needed. Multiplying the displayed factors cancels $E$. The least possible entry in a private source is $1/20$. In a weight row $(x,y)E^{-1}$ the two numerators are $x-y/20$ and $y-x/20$ over $399/400$, with $1\le x<1.01$ and $1\le y\le6$. The output determinant is at least one and the paired Frobenius norm is at most 40, giving the stated singular value bound.

For fixed rates the $ph$ first labels have positive minimum separation $\delta$. The high slopes at zero shift have gaps at least $3/(8L)$ across different private indices. Their displacement is at most $10t_i$ and the slope decreases strictly in the shift. The same separation argument applies to the high second coordinates in the $g,z$ basis. With $D_1\to0$ each label needs a cell within $\delta/3$. This exhausts the table. Every other cell on that draw costs at least $4\delta^2/9$, so the probability of missing the designated cell is at most $9ND_1/(4\delta^2)$. A nearest second choice at its row has mean loss at most $D_2/(1-O(D_1))$. This lower-bound comparison can use a joint choice. For local rules the identical low $X$ forces a common row marginal even with shared coins. Thus all low labels occupy one row.

For a mixed assignment each row has rank two. Closedness of rank at most two for the stacked first table gives a common two-dimensional row space. Projection onto any independent reference column pair is injective on this space. Consequently those columns remain a basis in every row through the limit. In this basis used second words stay bounded because at least one incident row has bounded output and bounded inverse. Unused words can be zero. No inverse of a limiting singular low row is used in this argument.

Two rows containing both types would each have to realize all $q$ second outputs for zero error. Their relative map fixes $z$ since the largest multiplier must be preserved. Positive first-label coordinates and minimum slope zero in both rows force the map to preserve the second coordinate in the $g,z$ basis. This would duplicate a high label. Finitely many attained least-squares minima therefore give a strictly positive mixed cutoff whenever mixed tables exist.

## The exclusion for all $h\ge3$

Two low labels in one mixed row would require the same ordered amplitude ratio in every row. In the cross product of two lower ratios the constant terms differ by less than $L$. Equality forces the same offset sum and product. Ratios involving amplitude 2 lie outside the entire range of lower-only ratios. The resulting repetition contradicts the bijection of labels to cells.

With one low label per occupied low row, take the rows containing amplitudes 1 and 2. Their physical second-coordinate vectors are independent. Proportionality requires a factor of two by their minima, and the high values in $[7,7.4]$ or $\{20\}$ admit no such pair. At least one row has a shifted high entry since $2(h-1)>h$. Both anchor vectors have denominator dividing $L$, and the unshifted coordinate difference has denominator dividing $2L$. Each unshifted minor is a multiple of $1/(2L^3)$. The perturbation bound is $0.096/L^3$, too small to cancel a nonzero multiple. In a common row space the unshifted and perturbation vectors must then both vanish on the low slot and be proportional, since the coordinate functional there is nonzero. The ratios $t_i a_j/b_j$ cannot all agree. Positive shifts have relative spread at most $1+1/(100L)$, smaller than the separation factor $1+1/(12L)$ for distinct $b_j/a_j$.

For example take $p=h=3$. Put the two low anchors in the first slot and fill the remaining two slots of the first row with the two shifts of high index $j=1$, and of the second row with those of $j=2$, zero shift first. The anchors are $(1,7,7)$ and $(2,7+4/90,7+4/90)$. The unshifted difference $(0,-3,-3)$ gives a zero determinant. Restoring the last shift gives $(7+4/90-14)t_2\ne0$. The checker found 12 such cases requiring the shift in its selected row out of 540 anchor pairs at size three and 72 out of 443520 at size four, up to a common slot permutation.

## Pure rows and the sharp cap

If a 20 leaves the final slot, the two-coordinate distance exceeds 7, while $6\|r\|\le6\sqrt{401/400}$. Otherwise the rearrangement inequality applies across the entire multiset of lower slots with each coefficient repeated $p-1$ times. This gives a row with $\langle r,x\rangle\ge6\|r\|^2$ and hence the required distance. Independently, for each row multiset the checker sorted entries to minimize distance and combined all strictly cheaper multisets subject to their multiplicities. None cover the table in the three tested sizes.

Independence of $a'$ and $x'$ forces full row rank of $V$ eventually, including when the low matrix is singular. Continuity of the two coefficients gives $\alpha,\beta\to0$. At exact first predictions $n^\top U_0=0$, so projecting each low second target onto $g$ costs $\ell^2/2$. For capped minimizers, the low first errors give the factor $(q-1)/(2N)$ times $\beta^2$ times the squared distance. The unobserved component is bounded by $2A^2$ and the term multiplied by $\alpha$ stays bounded before multiplication. Every subsequential limit of $2A^2|\beta|$ must therefore be at least $\theta_B$. Squaring the distance factor 6 and dividing by $2^2$ recovers the factor 9. The real construction reaches it since $A/(A-4)\to1$. At $\theta=0$ the low word may be singular. The strictly positive construction provides a separate feasible sequence with $D_2=0$.

Below $B_0$, exact first output with local coins requires a deterministic table with exact first output and second loss below $B_0$ in the mixture. Its low word must be invertible, requiring $h$ collinear words. A high row needs $h$ pairwise nonparallel words. They share at most one. The displayed $2h-1$ construction shares exactly the word $(1,1)$.

## The four-draw transition

I minimized the second loss by ratios of Gram determinants for all 256 labeled mixed table and second-index combinations. Eight winners are equivalent under the three index swaps. The minimum is $C=1565/7252$ and the next distinct value is $1625/7252$. Differentiating the numerator and denominator separately by exact quartic interpolation gives $H^2=4455805000/5959274797$. Along the proposed direction with step $u=(\tau+1/A)/A^2$ and the displayed words fixed, direct multiplication yields

$$
D_1=u^2/H^2,\qquad
D_2=C-u+\frac{679558907730493}{571800908103120}u^2.
$$

The extra $A^{-3}$ slack dominates the quadratic cost for every fixed $\tau$. Conversely, the cell error bound makes the nearest-choice penalty $O(A^{-4})$. The positive assignment gap selects a winning table on mixed subsequences. Smoothness follows from invertibility of each used normal matrix. Cauchy–Schwarz with $\|\Delta\|_F\le(2+o(1))\sqrt{D_1}$ gives the stated mixed lower limit. Comparing it with the pure bound proves the minimum law, including $\tau=0$.

## Boundaries and replay

With a single weight word the used support forms one complete bipartite component. At width one and strictly positive targets the scalar argument applies to individual entries because each product entry is a single scalar product of two numbers. With a singleton private book at width two, keep only events of positive limiting probability. Independence of the paired targets makes both column matrices on each shared-slot transition eventually invertible with invertible limits. Products along a path give the same normalized row limit because the finite products telescope. Each connected component can send its root singleton output to the same basis vector while transforming its own remaining private words. This establishes the simultaneous-zero boundary under compact book-independent kernel constraints. Whether a singleton private book suffices for attainment at positive optimal loss remains open here.

Run from the project root with Python 3.11 and the standard library. The review used Python 3.11.15.

~~~sh
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/positive-vectors
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
python3.11 -B "$theory/positive_vectors.py" | cmp - "$theory/positive_vectors.txt"
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
~~~
