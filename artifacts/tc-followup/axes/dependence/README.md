# Independence changes the optimal price even after choosing the axes

Keep the two target matrices, factor shapes, ternary grid, scalar means, product means and bit budget fixed. Give the encoder every real orthogonal change of the outer axes and every invertible change of inner basis. **Even then, the optimal loss can depend on whether scalar rounding is independent.** On a family with no clipping, three-wise independence already forces the higher price. Under that restriction the original ranks of the two factors can decide which price is possible even when the target products themselves are identical.

[Question and plan](../../plans/dependence-price.md) · [Model](../../papers/shared.md#1-what-is-shared) · [Simplex inequality](../simplex-price.md) · [Independent geometry check](../../reviews/simplex-price/review.md) · [Exact examples](check.txt)

## The 980-bit case

Let $D$ have the ten columns $e_i-e_j$, $1\le i<j\le5$, in lexicographic order. Set
$$
 C_1=\binom{I_{10}/2}{D/128},\qquad
 C_2=\binom{\operatorname{diag}(1,\ldots,10)/16}{0}.
$$
Factor $C=[C_1\ C_2]=AB$ with $B=[B_1\ B_2]$ and inner width $k=14$. Consider a shared weight $A$ and two private inputs, the [conditional product-unbiased model](../../../tc-overnight/shared/theory/nuclear-axes.md#model) and the second budget $D_2\le N_2=495/256$. Correlated draws achieve the first minimum $P=10875/4096$ with a deterministic weight and one common seven-bit random draw at the encoder. The receiver still gets all $2k(15+20)=980$ scalar bits.

With independent scalar rounding **the infimum exceeds $P$**. The same strict separation holds if we require only mutual independence in every set of at most three distinct scalar fields. It holds on a nonzero interval of budgets starting at $N_2$. The proof below gives the exact rank criterion for matching $P$ at that endpoint. It does not compute the size of the independent gap.

| Same target matrices | Width | Bits | $\operatorname{rank} A$ | $\operatorname{rank} B$ | Can independent draws match $P$? |
|---|---:|---:|---:|---:|---|
| Minimal width | 14 | 980 | 14 | 14 | No |
| Add one zero channel | 15 | 1,050 | 14 | 14 | No |
| Supply $A=I$ | 15 | 1,050 | 15 | 14 | Yes |
| All but one input direction | 20 | 1,400 | 14 | 19 | No |
| Supply $B=I$ | 20 | 1,400 | 14 | 20 | Yes |

The first change from no to yes at fixed width changes just the available weight image. The last changes just the available input row space. This excludes a price formula depending only on the products, shapes and logical rate under independent rounding.

## Family and theorem

Let $n\ge5$, $s=\binom n2$, $m=s+n$, and $H=2^{\lfloor\log_2s\rfloor}$. Index the $s$ edges once, with one orientation each, and let $D$ be their $n\times s$ incidence matrix. Put $a=1/2$, $c_j=j/(2H)$, $J=\operatorname{diag}(c_j)$ and $b=1/2^p$ for an integer $p$ with $2^p>2n$. Use
$$
                 C_1=\binom{aI_s}{bD},\qquad C_2=\binom{J}{0}.
$$
Both products have operator norm below one since $DD^\top=nI-\mathbf1\mathbf1^\top$. Joint rank is $r=s+n-1=m-1$. The source factorization of these products can be arbitrary at any supplied width $k$.

Allow a single orthogonal output change, separate orthogonal input changes and one common invertible inner change, all fixed before the draw. For each transformed scalar in $[-1,1]$ use adjacent rounding in $\{-1,0,1\}$ with its given mean. Reuse the rounded weight in both products. Require the mean of each product to be its oriented target. Each task's error $D_i$ is expected squared Frobenius distortion. Both private widths are $s$. Charge $2k(m+2s)$ bits, including all deterministic entries. The encoder knows both products and the receiver is supplied the outer changes for free.

**Theorem.** At all $D_2$ ceilings below $N_2=\sum_j c_j(1-c_j)$ the problem is infeasible. At ceiling $N_2$, with unrestricted dependence the first optimum is
$$
                  P=sa+2sb-s(a^2+2b^2).
$$
With three-wise independent fields, and also with fully independent fields, the infimum equals $P$ if and only if
$$
             \operatorname{rank}A=m\quad\text{or}\quad
             \operatorname{rank}B=2s.                                      \tag{1}
$$
Whenever equality holds it is attained. Otherwise for each fixed instance some $\epsilon>0$ forces $D_1\ge P+\epsilon$ for every such design with $D_2\le N_2+\epsilon$. Test the ranks by elimination before trying any gauges. Rank here concerns the concatenated inputs, including relations between the requests.

## Geometry at the endpoint

Write $T_i$ for the oriented products, $X,Y=[Y_1\ Y_2]$ for the two transformed factors and $U,V$ for the rounded draws. For an integer entry $Z$ with mean $z$, $\mathbb E Z^2\ge|z|$. Thus
$$
           D_i\ge\|T_i\|_{1,e}-\|C_i\|_F^2\ge\|C_i\|_*-\|C_i\|_F^2 .
$$
The first norm is entrywise absolute sum. As in the [matching proof](../../papers/shared.md#2-an-exact-test-for-zero-price), equality at the nuclear floor forces a signed partial matching of the nonzero entries. The distinct nonzero singular values of $C_2$ therefore fix the top $s$ axes up to signed permutations and fix its private axes similarly.

After those permutations the first product has blocks $aR,bWDR$ with $R$ orthogonal and $W$ an isometry on the centered $n$-space $\mathbf1^\perp$ into the remaining $n$ rows. For $Z=WD$, each column of $ZR$ has absolute sum at most $n$ by its Euclidean length and row count. Expanding $Z=(ZR)R^\top$ gives
$$
 \|Z\|_{1,e}\le\|ZR\|_{1,e}+n(\|R\|_{1,e}-s).
$$
The [simplex proof, (33)](../simplex-price.md#a-length-minimum-in-arbitrary-dimension) gives $\|Z\|_{1,e}\ge n(n-1)=2s$, with equality only at signed coordinate inclusion. Since $a>nb$, reaching $P$ forces $R$ to be a signed permutation, $W$ to be signed inclusion on the centered space, and equality in every scalar integer bound. We may therefore restore exactly $T_i=C_i$ by relabeling and signing coordinates. These operations preserve the rounding conditions and the independence requirement. Most importantly, **every zero entry in either target now decodes to zero almost surely**.

## Constructions

Use the deterministic weight with $I_s$ at the top and $[e_1-e_n,\ldots,e_{n-1}-e_n]$ at the bottom, in separate columns. Take the first $r$ rows of $C$ as the private side. Round a scalar of magnitude $z$ to its signed unit when a common uniform number lies below $z$, and zero otherwise. Each edge with both ends among the first $n-1$ vertices has two opposite signs rounded together. The last output row then has the correct adjacent rounding as well. Every magnitude is a multiple of $1/\max(2H,2^p)$. Thus a single uniform integer with that many values suffices. This extends the [width-14 law](../../reviews/frame-width/review.md#a-sharper-boundary-for-the-example).

The rank-$r$ construction has weight image $\operatorname{im}C$ and private row space $\operatorname{row}C$. Append missing basis directions of the source weight image paired with zero private rows and missing directions of the source private row space paired with zero weight columns. Use unit or scaled basis vectors, rounding their entries normally. They contribute zero. There are enough slots since $\operatorname{rank} A+\operatorname{rank} B-r\le k$. By the [rectangular orbit argument](../network-width/README.md#contract-and-orbit), equality of product, image and row space realizes this by an invertible inner change. The common finite draw above suffices for the rank-$r$ core. Extra entries may use private randomness.

Under (1) take a deterministic identity on the full side and the whole target on the other. Complete any missing exterior directions as above. Each output copies a single rounded scalar, so full independence works. For any remaining instance the second floor alone is still feasible independently. Keep the top $s$ axes fixed and rotate the bottom centered space into $n-1$ coordinates. Use the resulting coordinate basis for the weight core. Both products stay in range. This can cost more on task one.

## Why three-wise independence is enough for the obstruction

At any zero of $XY$, let $Z=\sum_\ell U_{i\ell}V_{\ell j}=0$ almost surely. Taking covariance with $U_{i\ell}$ or $V_{\ell j}$ gives
$$
  0=Y_{\ell j}\operatorname{Var}(U_{i\ell}),\qquad
  0=X_{i\ell}\operatorname{Var}(V_{\ell j}).                               \tag{2}
$$
For the same channel use pair independence. Every other term uses only three distinct letters. Thus a nonzero product of centers at a zero target can only multiply **two deterministic letters**. In particular, a fractional weight there forces zero private center, and a fractional private center forces zero weight. No such conclusion about other channels follows just from scalar unbiasedness.

Assume that the weight rank is below $m$. Its image is then exactly $\operatorname{im} C$. Every weight column has bottom entries summing to zero. Consider the linear image of the row space of $Y$ under
$$
                 (u,v)\longmapsto u-v\operatorname{diag}(a/c_j),
                 \qquad a/c_j=H/j.
$$
Call this space $\mathcal W$. The kernel has dimension $s$ and is spanned by the top rows of $C$, which belong to the row space of $Y$. Hence
$$
                   \dim\mathcal W=\operatorname{rank}Y-s.                 \tag{3}
$$

Fix edge $j$ and its positive endpoint $i$ in the bottom rows. We construct in $\mathcal W$ a vector $b e_j$ plus a vector with **odd denominators**.

* If some weight column with a fractional bottom entry has nonzero $Y_{1,\ell j}$, it has at least two fractional bottom entries because the bottom sum is zero. By (2) both must be endpoints of $j$. No other edge contains them both. Equation (2) kills every other private entry of that row, including task two. Its image spans $e_j$.
* Otherwise all weight columns with nonzero $Y_{1,\ell j}$ have integer bottom entries. In the sum giving $b$ at $(i,j)$ keep just channels with $X_{i\ell}\ne0$ and $Y_{1,\ell j}$ fractional. Discarded terms are integers. Each retained column is supported on the two endpoints in the bottom block by (2). Both endpoints are nonzero because their sum is zero. Hence all other private entries on that row are integers, since an edge different from $j$ misses an endpoint and task two misses both. Sum those private rows with coefficients $X_{i\ell}=\pm1$. The first half is $b e_j$ plus an integer vector and the second half is integral. Applying the displayed map introduces only odd denominators because every power of two dividing $j\le s$ divides $H$.

Let $M$ be the least common multiple of the reduced denominators of the $H/j$. The $s$ constructed rows multiplied by $2^p M$ are integer vectors congruent to $e_j$ modulo two, since $M$ is odd. Their determinant is odd and in particular nonzero. By (3), $\operatorname{rank}Y=2s$. This proves necessity. For the 980-bit pair, $M=315$ and the required rank would be 20.

**Limits of gauges.** Suppose there were designs with $D_2\to N_2$ and $D_1\le P+o(1)$. Pass to a subsequence of the outer rotations, bounded centers and probability tables on the finite joint alphabet. The limit has the same oriented products, correct scalar and product means, adjacent support and three-wise independence. For a ternary scalar of mean $x$ the masses are $x_+,(-x)_+,1-|x|$, continuous at zero and the endpoints. Independence gives closed polynomial constraints. The ranks of the limiting factors may decrease but cannot exceed the two original ranks. At the price limit the geometry and zero arguments still apply, which contradicts the rank conclusion if both ranks in (1) are deficient. This proves the positive separation even for a noncompact set of inner changes. It also survives mixing policies if every mode must satisfy the model. At the second floor each mode must attain that floor, and near it the probability of leaving the proved neighborhood tends to zero.

## What this excludes

The conclusion concerns optimizing a **specified rounding law** after allowing arbitrary real axes. The correlated optimum here already has a deterministic shared weight. Merely imposing independence **between** the weight and input streams does not exclude the construction. Correlation within the private inputs suffices. Conversely (2) uses more than pairwise independence. The threshold between pairwise and three-wise conditions and the exact larger price are further questions. These claims do not supply the maps at finite rate or price every clipped or lattice encoder in [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

Setup includes verifying the products, ranks and structural hypothesis, orienting the simplex, lifting the gauge and checking the budget. The structured construction needs $O(k(m+2s))$ scalar preparations once the factors are given in the stated axes. Dense gauge conversion, application and decoded products still cost work. No multiplication speed advantage follows.

## Reproduction

[Exact controls](check.py) use rational arithmetic for the four smallest examples here, including every shared draw, the two same-shape comparisons, seven ranks for the projected row spaces and parity checks. They supplement the proof. From the repository root, run

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/dependence
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
