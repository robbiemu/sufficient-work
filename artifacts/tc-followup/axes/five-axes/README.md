# The exact error program through joint rank four

For [two products sharing a ternary factor](../../../tc-overnight/shared/theory/nuclear-axes.md#model), suppose the joint output rank is at most four. The optimal first distortion for **every** second-loss ceiling is a compact minimum over three frames of at most five rows each. The original inner width suffices, even at the joint rank. The lower bound and the rounding law match. There is no need to assume either original factor has full rank. The optimization need not be easy.

This follows by putting together two facts. A [six-row reflection](reflection.md) gets every four-dimensional image down to five coordinates, decreasing all column costs weakly. A [common draw for one extra row](../hyperplane/cuts.md) realizes the resulting costs on the finite grid. Neither step alone supplies the conclusion.

## Precise statement and computation

Use the [conditional model](../hyperplane/README.md#contract-and-conclusion). Both product operator norms are at most one. Fix one common real output rotation, separate real private rotations and one invertible inner change before rounding. Keep every center in $[-1,1]$. Adjacent, mean-preserving rounding to $\{-1,0,1\}$ uses a common weight draw with arbitrary allowed dependencies and **both** conditional product means correct. The sender sees both inputs. Real transforms are free. Every scalar field including zeros costs two bits. With $m$ output rows, inner width $k$ and $n_i$ private columns the charge is $2k(m+n_1+n_2)$. Use expected squared Frobenius error and no clipping.

Let $C_i=AB_i$, $r=\operatorname{rank}[C_1\ C_2]\le4$, $q_i=\operatorname{rank}C_i$. In one orthonormal basis of the joint image, let $Z_i$ be $r\times q_i$ thin factors of $C_i C_i^\top$. Set
$$
     d(j)=\begin{cases}j&j\le3,\\5&j=4,\end{cases}
     \qquad p=\min(m,d(r)),\qquad w_i=\min(n_i,d(q_i)).
$$
Use matrices $U,V_i$ with orthonormal columns of sizes $p\times r,w_i\times q_i$ respectively. Empty frames are allowed. Define
$$
 F_i=\|UZ_i V_i^\top\|_{1,e}-\|C_i\|_F^2,\qquad
 N_i=\|C_i\|_*-\|C_i\|_F^2,
$$
where $\|\cdot\|_{1,e}$ sums absolute entries. Then
$$
 \boxed{\quad b<N_2\ \Longrightarrow\ \text{infeasible},\qquad
          D_1^*(b)=\min_{U,V_1,V_2}\{F_1:F_2\le b\}\quad(b\ge N_2).\quad}
$$

The earlier [width theorem](../finite-width.md) gave the frame minimum under three tests, always satisfied up to joint rank three. Here a rank-four joint image may require a five-row frame in the geometric reduction, but no extra inner slot is required. The two output Grams and the three outer dimensions suffice to specify the value under the stated rank condition. The supplied factors are still needed for the gauge and the rate.

**Converse.** An integer output of mean $x$ has second moment at least $|x|$. Summing yields the entrywise lower bound, which dominates $N_i$ by the triangle inequality for the nuclear norm. Arbitrary outer orientations yield the displayed frame products at ambient sizes before truncation, by choosing private row bases. In either direction an isometry on the joint image and the two separate embeddings of the private row spaces extend to the allowed orthogonal transforms. For each private row space, transpose and apply the [rank-three reduction](../compression.md#eliminate-one-coordinate-by-a-reflection) or [rank-four reduction](reflection.md) to all its rows at once. Then compress the common joint output space with one transformation for both products. The product Grams in coordinates on the joint image are preserved and neither entrywise cost increases. Thus every feasible policy dominates a feasible frame pair in the formula.

**Attainment.** The compact feasible set is nonempty at $b=N_2$ by singular axes for task two. For a minimizer extend the frames, padding the products by zeros on the unused coordinates. If $p=r$ use the identity on the active output and the product rows on the input. Otherwise $p=r+1$. Omit a row at a largest normal component in these five coordinates. In the other four rows keep identity pivots and in the omitted row use the negative normal ratios. Each full column of either task still has length at most one. Apply the [coupling lemma](../hyperplane/cuts.md#statement) to every column with a single shared weight draw. This gives the correct scalar laws and adjacent outputs, hence exact costs $F_i$. Restore the exterior image and concatenated row spaces by the [inactive complements](../hyperplane/README.md#why-a-single-extra-row-suffices) and obtain the common gauge. This proves the lower bound is attained. Arbitrary original orientations with many more than five active rows need not be realized by this argument.

**Work.** For algebraic data the minimum can be specified by polynomial constraints and absence of a cheaper feasible tuple. Elimination is finite, with at most 60 real frame entries, plus absolute-value variables or sign cases. Dense products, rank computation, basis extraction and gauge lifting still depend on the original dimensions. In rank four each deletion can operate on six rows of a thin basis with four columns. Lower ranks use fewer rows. No more than $m-p$ common and $n_i-w_i$ private deletions are needed separately. Within an optimizing five-row core, at most sixteen states of the extra row and at most ten active private columns suffice for the flow construction. Padded coefficients and inactive complements are still charged. This is an arithmetic and information statement. Timing on trained projections and a finite code for the real axes are separate matters.

## A six-row example

Put $a=(1,2,3,7)$, $A=[-a;-\mathbf1^\top; I_4]$ where the first two rows are displayed as row vectors. Let $B_1,B_2$ be the first and last two columns of $I_4/16$. Total squared product norm $71/256$ certifies both range tests. There are 80 bits of scalar fields.

The dependencies include $(1,0,1,2,3,7)$ and $(0,1,1,1,1,1)$. The second, normalized, fails test (2) of [the proof](reflection.md). The first divided by eight passes with largest component $7/8$. Reflect and delete the sixth coordinate. The second of the five remaining rows now depends on the other four with coefficients $(7,-33,-26,-19)/40$. Thus this is a genuine use of a nonintegral extra row. The [replay](check.py) returns a common 30-atom law with the following losses.

| Axes | First | Second |
|---|---:|---:|
| Original entrywise bounds | $103/256$ | $81/128$ |
| After reflection, attained | $103/256$ | $1151/1920$ |

These values illustrate a single deletion. They do not assert global optimality of those axes.

## Boundaries and checks

The universal five-coordinate theorem concerns simultaneous contraction for every vector. The [four-axis failure](../compression.md#a-four-dimensional-obstruction) uses ten edge vectors, and allowing separate private turns for only two products changes the optimization. The result here leaves open whether some pair of joint rank four forces the fifth axis at its best price. The [rank-14 case](../hyperplane/README.md#the-width-14-instance) does force an extra axis. The [seven-coordinate example](reflection.md#equality-and-a-limit-of-the-construction) prevents unmodified use of the same sufficient reflection test in rank five.

The [checks](check.txt) cover the 185 rank-two generating row multisets among the 210 ternary types up to signing and reordering rows. Among 8,008 subsets of six different primitive integer directions from 16 bounded lines, all have a passing choice. In 714 there is just one passing opposite-index check in the chosen alternating triple. The test also checks 11,375 integer triangles and all scalar means, product means and losses in the example. A nonorthogonal pair of generating columns can be used for the perpendicular tests because whitening multiplies every two-row determinant by one common positive factor.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/five-axes
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
~~~
