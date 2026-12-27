# Audit of pricing by private column mixtures

**Supported after correction.** This independent internal Codex AI review checks the [column-price argument](../../axes/column-price/README.md) at SHA-256 38f4286d8bf6544807f2f162502836856b9a852414777caf2dfc415d9d5cc774 and manifest 54537197193d99514cb4bef6396aa339a3c824506f82b7e5b93e1b7f52f59fc7. The [inputs](inputs.sha256) pin the evidence. Nonnegative (7) at every switch gives the conditional polygon. Strict positivity on each open interval gives all deterministic contacts on its declining part.

## Two corrections checked

The [first version](../../axes/column-price/first.md) dropped a denominator after (7). Take physical lists $(2/3,1/3,2/15)$ and $(1/3,1/3,1)$ with charges $(2/5,6/25,2/5)$. They satisfy the relaxed quick hypotheses. At price one use normalized levels $a=2,b=2/5$ and upper mass $209/384$, giving $L=3/2$. Then $w_b b(a+L)=14/25>6(\sqrt2-1)/5$. The corrected quotient is $28/55$. In general $(a+L)/(L-b)$ decreases in $L$. Bounding it at one works since $(a-b)/(a+1)\ge(1-b)/2$ and $(1-b)^2\ge 2(\sqrt2-1)b$ for $0\le b\le\sqrt2-1$.

With $A=[I_2\ 0]$, $B_1=[e_1\ e_3]$, $B_2=(3,4,0)^\top/5$, scaling the kernel by two leaves an input column $e_3/2$ whose product vanishes. The revised absolute sums apply to the oriented products. The [lift](../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) works because the entire active span lies in the weight image and one finite scaling covers both input blocks.

## Support and scalar scope

Integer outputs with the prescribed conditional means give $E_t\ge e(T_t)$. Positive homogeneity applies to $e$ while the physical ternary grid stays fixed. Take the larger priced minimum as the scale unit of $N$. Each $h_i>1$ then forces $d_i\le1$ by the minimum hypothesis. Consequently the normalized target is $\sum_i\min(d_i,1)w_i$. The support gap for a fixed policy is affine between switches and nondecreasing past the last one. Whole-plane endpoints and one supplied mode bit attain the resulting polygon under the expected budget. The scalar packet still costs $2k(m+n_1+n_2)$ bits and transforms are free.

The [matching bound](../dual-price/matching.md#a-dual-bound-for-one-projection) applies since both projected parts of $G$ are contractions and every row and column has squared length at most two. Strict overshoots form a matching. The signed mask compressed to its rows and the split of $V$ have the same nonzero compression spectrum. Summing $\sqrt{x}+\sqrt{1-x}-1$ ignores zero padding, giving (4) by the row norm bound. For $L>1$, multiplying the slack in the normalized-column estimate by $L$ gives (6). For $L\le1$ a positive mass above unit scale gives strict slack.

Fixing the mass and second moment leaves extreme mixtures on at most two indices. Every mixture on two positive levels is an actual private row by completing a unit row to an orthogonal basis. Padding with zero always passes, even if the private frame is square and padding is unavailable. Thus (7) tests precisely the uniform scalar step. It is only sufficient for the matrix inequality. For (1), $(a+L)/(b+L)\le(a+b)/(2b)$ and the multiplier in the negative term is at most one. When both original lists vary, imposing (1) on all levels would demand opposite strict charge orderings on two planes above their respective minima. With no common minimum, each switch normalizes by an above-minimum level and the corrected gap bound handles the omitted pairs.

## Contact

Equality forces $e(N)=D(P)$, equality in (4) and equality columnwise in (5). The row equalities give disjoint nonzero columns of $N$, with unit scale whenever a row has $0<P_{jj}<1$. Splitting their normalized frame on $J$ and its complement preserves orthogonality in each block. Equality of row sums with nuclear norms then gives at most one coordinate per column per block.

For $L>1$, strict (7) excludes any mixture of distinct levels, since some extreme point in its decomposition would straddle $L$. Equality also forces $\|x\|_1=L$. Thus the right axis is a singular vector and the left axis has a strict overshoot. For $L\le1$ an overshoot at equality requires $L=1$ and only unit scales. Every direction above unit scale is exhausted since its squared private coordinates sum to one.

Each exceptional row consequently has $0<P_{jj}<1$ and picks exactly one end of a two-entry column. The Jensen bounds in the argument sum to equality, so each selected singular vector uses a single ordinary cosine, even for complementary angles. Its partner in $N$ has unit scale. Orthogonality bounds the selected count by each joint multiplicity, giving exactly the subset costs after any exchange. At a positive supporting price, approaching contact forces both entrywise slacks and the budget slack to vanish. Compactness of the outer rotations alone gives a limiting contact. Thus the deterministic infimum is strictly higher at each intervening budget.

## Independent controls and limits

The [controls](check.py) start with (6). Divide by $a-L$ and additionally by $L-b$ for $b\ge1$, cancelling polynomial roots. Set $L=(\max(1,b)+ta)/(1+t)$ and multiply by $(1+t)^2$. The resulting quadratic $pt^2+qt+r$ is nonnegative for $t>0$ exactly when $p,r\ge0$ and either $q\ge0$ or $q^2\le4pr$. The script recovers the coefficients from interior values and checks interior zeros separately.

Integrating adjacent rounding with a common uniform threshold across both inputs gives both floors $26/25$, all seven vertices and nine distinct contact costs among 256 assignments. All six switches pass strictly. The first face spends $0,2/25,4/25$ deterministically. The quarter mixture gives $(1/25,2047/1625)$ with 1,024 scalar bits and a mode bit.

The [transcript](check.txt) confirms the sign change at the **middle** switch near $61/39$. At the lowest price $1/4$, the printed equal-minimum convention gives $d=(4r,4,1)$ where the pair $(4,1)$ already fails at the lower endpoint. Exchanging the equal minima gives $d=(1,1,1)$ and passes vacuously. Failing the scalar test supplies no cheaper policy.

The [arbitrary weighted problem](../../plans/weighted-planes.md), deterministic prices between contacts and the [full finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here. Separate proposals concerning [contact at an interior zero](contact.md) and [the separation constant](gap.md) await independent review.

## Replay

Python 3.11.15 with assertions reproduced both transcripts exactly. Run from the repository root.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/column-price
r=artifacts/tc-followup/reviews/price-polynomial
for d in "$p" "$r"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
done
python3.11 -B "$p/certificate.py" | cmp - "$p/check.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
