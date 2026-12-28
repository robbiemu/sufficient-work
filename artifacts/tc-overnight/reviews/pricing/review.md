# Independent review of fixed-rank pricing

**Verdict.** I support [the per-budget result](../../shared/theory/pricing.md) for explicit finite rational data at fixed cross-difference rank, including arbitrary signs in the pricing oracle, construction of an optimal law on at most $h+2$ tuples and output-sensitive enumeration within one mode. The [pinned](inputs.sha256) replay matched byte for byte. I take exact rational LP optimization and feasibility from strong separation for well-described polyhedra as given. I checked the reductions to that theorem, including lower-dimensional faces. I did not assess priority.

## What the oracle optimizes

For each pair the discarded part of the cross difference is $c(u,v^0)+c(u^0,v)-c(u^0,v^0)$. Multiplying by the column's task price and summing therefore gives only unary terms and a constant. Recentring at new bases applies blockwise difference maps on the left and right. Reversing roles establishes rank invariance. Any representation by a dot product plus unary terms factors the cross differences in the same dimension. A rational rank factorization from independent columns and an invertible minor has polynomial bit length by determinant bounds.

For matrix blocks the mixed inner product is $\operatorname{tr}(A_i^\top u v B_j^\top)$. This gives exactly the second pair of factors in the note, with coefficient $-2$. The quadratic term uses symmetric Gram matrices with doubled off-diagonal contributions on one side. The width bound can be tight. At $k=2$ take two coordinate axes as source rows and as private columns. Use $\{0,\pm e_1,\pm e_2,e_1+e_2\}$ in every list. Sums and differences at opposite words separate the two diagonal squares from the four linear coordinates indexed by source axis and word axis. The last word supplies the missing off-diagonal coordinate. Both factors span seven dimensions. [check.py](check.py) finds rank seven from raw costs with unary perturbations at two choices of bases.

All comparisons within a column are affine, including with negative prices. Constant ties can use a fixed representative. A full-dimensional cell approaches any optimal statistic, even if every attainable statistic is on a wall. Each selected input minimizes at the limit. Optimizing the other side freely cannot worsen the value, and every resulting tuple is allowed. This step relies on a Cartesian support before averaging. At rank zero the minimization separates. The common slack LP has positive optimum exactly for a nonempty strict sign region. Duplicate and parallel planes preserve the given cell bound. The number of extensions tested is at most twice the sum of the prefix cell counts, polynomial at fixed rank.

## Certificates and actual laws

Feasible local tables can be multiplied to meet all additive expectations, even pooled ones. Once that precheck passes, the minimum of $D_2$ under the moment equations decides budget feasibility. In (2) averaging gives $D_1\ge\eta+y\cdot b-\lambda D_2\ge\eta+y\cdot b-\lambda B$. The oracle subtracts the feature prices and returns a violated tuple inequality if its minimum is below $\eta$. Redundancy can leave prices unbounded, but a finite attained primal optimum gives a matching dual optimum.

Clearing the pair denominators takes polynomially many bits. All indicators, integer costs and individual tuple inequalities have polynomial bit bounds. Projecting the affine hull injectively onto independent coordinates preserves relative facets, whose lifted inequalities have polynomial bit bounds by minors. The same holds for the affine hull equations. For membership in the tuple hull $P$, a strict separator can be rescaled to the unit infinity box. For any candidate normal, its support value is one signed pricing call, including arbitrary indicator prices. Thus the inner separation LP uses pricing directly. The outer LP can also check moment and budget constraints on the point. These reductions have fixed nesting depth.

During decomposition the auxiliary optimization uses faces of $P$ alone. Fixing successive optimal coordinates gives subfaces with integral optimal coordinates and ends at a readable tuple. On a nonconstant ray from that vertex the last point has a tight inequality slack at the vertex. Otherwise the finite description would permit a further step. The normal LP finds an equality excluding that vertex, including when $s=1$. Intersecting with it strictly lowers face dimension. Earlier face equalities persist along the line.

For bit growth let $d_0$ be the current common denominator and $R$ a coordinate bound on $P$. The vector $g=d_0(w-v)$ is integral with $\|g\|_\infty\le 2Rd_0$. A blocking integral normal $a$ from the bounded description gives a common denominator at most $2DR\|a\|_\infty d_0$ for the next point. This adds polynomially many bits per step. The newly exposed normal can be computed from $P,w',v$ alone. There are at most $D$ steps, so the products of mixture coefficients also have polynomial length. Reoptimizing on these columns preserves the optimum. A basic solution has at most $h+2$ positive entries by the constraint rank.

**Sharp example.** Use one weight $u\in\{0,1,2,3\}$, fixed private words both equal to one, and targets two and one. Require $\Pr(u=3)=1/3$ and $D_2\le5/3$. The identity
$$
 (u-2)^2+(u-1)^2=1+4\mathbf 1_{u=3}+4\mathbf 1_{u=0}
$$
gives $D_1\ge2/3$. Equality forces zero mass at zero and a tight budget. The unique optimum puts $1/3$ on each of $1,2,3$, requiring $h+2$ atoms even at rank zero. In this simplex choosing vertices $0,1,2$ in order gives $s=1,3/2,2$. The first step removes a vertex without moving the point.

## Budget curves and scope

For distinct efficient endpoints the chord slope is strictly negative. Convexity forces the efficient boundary outside their interval to lie on or above the extended chord, by monotonicity of secant slopes. A strict improvement must therefore be interior in second loss. Taking the leftmost exposed minimizer gives a vertex even on a tied edge. Each split adds a vertex and each terminal query certifies an edge, with a singleton handled immediately. All projected vertices are images of vertices of the original moment slice, so their bit sizes and the chord prices are uniformly polynomial. The time bound counts all vertices emitted per mode. It gives no polynomial bound on the number of vertices or on work per surviving vertex of a menu envelope. The randomized menu statement assumes the laws hold conditionally within each selected mode and every realization pays its decoder costs.

Against the [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md), this gives a sharp converse and construction for prescribed finite lists, predeclared transforms, a shared realized weight, a joint encoder and expected losses. Rank controls pricing complexity. The actual pair tables and moment constraints determine distortion. The argument leaves unrestricted transform and codebook design, general overload and nuclear-norm laws, unseen inputs and per-realization distortion caps open.

## Exact checks

The supplied code samples each planar slab after cutting at vertical lines and all finite crossings. Within a slab the order of distinct line heights is constant. It handles coincident comparisons, recomputes the score from squared errors and checks signed cases against direct enumeration. The independent [checker](check.py) uses no supplied code. It reconstructs the five-bit laws in twentieths, solves for tight affine bounds by elimination and checks every inequality on all 32 messages. The [output](check.txt) recovers both floors, all three vertices and the two supporting prices $11/4$ and $1$. The coefficients are the intercept followed by the five bit prices.

For the large example the priced excess over the constant is a sum of $t_j(2a_i b_j-1)(1-u_i)v_j$, nonnegative term by term and zero under a shared threshold. Translating by $(64,\sum_i a_i)$ turns each input comparison into a positive multiple of $X-2b_jY$. The 24 distinct concurrent lines yield 48 sectors with distinct prefix or suffix choices. The supplied 50 samples include duplicates. The count concerns one price. Neither replay implements general LP separation or measures its speed.

From the repository root, using Python 3.11.15 and its standard library, the four hashes should verify and both diffs should be silent.

```sh
set -e -o pipefail
r=artifacts/tc-overnight/reviews/pricing
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$t/check_pricing.py" | diff -u "$t/check_pricing.txt" -
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
```
