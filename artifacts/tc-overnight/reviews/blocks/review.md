# Review of square blocks and the seven-draw width law

**Verdict.** I support the [block classification](../../shared/theory/partial/block.md) through $k=2d$ and the [width law](../../shared/theory/partial/widths.md) for the specified fixed table. I found no mathematical error under the stated hypotheses. Both supplied replays matched their saved outputs byte for byte. This is an independent Codex proof review with additional finite checks.

The checkout base was `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. Use the working files identified by [inputs.sha256](inputs.sha256). The base commit alone lacks the [source model](../../shared/theory/source-rank.md). I checked the parts of the [scalar argument](../../shared/theory/partial/closedness.md) used by the two notes.

## The graph criterion

The setting is a finite simple bipartite graph, full observed real blocks and freely chosen factors with no norm cap. Connected complete components contribute closed rank sets. They must be excluded from the marked cycle test. For example, $K_{3,3}$ has marked cycles, yet its width-$2d$ prediction set is closed. The $3d$-dimensional identity shows why closedness alone cannot imply universal interpolation there.

Below $2d$ the first three edges of the shortest missing-pair path have a missing fourth corner. The observed products approach $0,I_h,I_h$ on $h=\min(k,d)$ coordinates. Orthogonality at the zero corner would require two subspaces of dimension $h$ in disjoint directions, with $2h>k$. All diverging entries are unobserved. The mixed-size version works by selecting $\lfloor k/2\rfloor+1$ coordinates at each of the four vertices when available.

At $2d$ I checked the orientation needed for the obstructing limit. A chord gives a shorter qualifying cycle. A low endpoint can be chosen first since none of its neighbors leave the cycle. In an all-high cycle of length at least six, a shared external neighbor on a shorter arc would give a shorter marked cycle. On a four-cycle with unequal neighborhoods on one side, choose the interior vertex there to have an extra neighbor. If all qualifying four-cycles have equal neighborhoods on both sides, replacing one vertex by any neighbor of an opposite vertex propagates those equalities to a complete component. The resulting orientation supplies an outside unit edge at every interior vertex. Tensoring forces rank $d$ there and at the marked endpoints. Each zero edge forces the next row space to be precisely the orthogonal complement. An odd number of these steps contradicts the marked identity even for entirely general matrix factors.

For sufficiency I checked the following potential degeneracies.

- With a full-rank parent, a basis of its kernel gives a child perturbation with a nonzero leading minor, including when the prescribed label is zero. Invertible changes of basis on a tree preserve its labels by using the inverse transpose on the opposite side. Each individual cross-tree determinant can be made nonzero by transitivity on full frames. A finite product of their cleared numerators and the change-of-basis determinant is a nonzero real polynomial.
- A two-edge solve can return rank zero. That vertex has no remaining constraints. On three edges the endpoint product being invertible puts the far endpoint transverse to the first kernel. A perturbation therefore makes the second solve invertible even when its initial stack is singular. Four edges allow a middle frame transverse to both endpoints, including coincident endpoints. Longer chains reduce to four by full-rank extension. Traversing a reverse edge transposes its label.
- Splitting complete blocks into $d$-sized groups preserves all products and permits unrestricted concatenation. At $d=1,k=2$ a three-edge path passes, while duplicating every vertex into two scalar vertices gives a marked obstruction. Thus the graph after splitting matters. Padding smaller groups proves sufficiency on passing components at $k\ge 2d$. Restricting larger groups to $d$ coordinates preserves the obstruction at $k=2d$ on tested components. Neither operation justifies treating a per-word cap as a cap on each group independently.

## The cap and constants

I used unnormalized squared Frobenius loss, a separate operator norm cap $A$ on every decoded word, fixed integers $d,k$, and exact second loss zero. The seven draws induce path masses $(2,1,1,1,2)/10$. The last edge is exact. The marked edge $05$ is an identity of mass $2/10$. The identity branches at $1,2,3,4$ have masses $(2,2,2,1)/10$. The second task fixes the branch at $2$ exactly.

For $d\le k<2d$, put $b=2d-k$. The exact products force $Z_5$ to have row rank $d$ and $Z_4$ to have rank at most $k-d$. The $4f$ error alone costs at least $b/10$ by restricting the difference from identity to the product's kernel. Subtract this contribution before bounding every other error by $\delta=\sqrt{10(F-b/10)}$. The direct sum construction gives $\delta\to0$. Each of $Z_0$ through $Z_3$ therefore has least singular value at least $(1-\delta)/A$. Each adjacent pair among those four has at least $b$ common row directions, forcing squared product norm at least $b(1-\delta)^4/A^4$. Their masses add to $2/5$. The width-one channels attain the leading correction $2b/(5A^4)$, with the width-two channels contributing $O(A^{-8})$. At $k=d$ the entire factor $Z_4$ vanishes and this same argument uses $b=d$.

For $k=2d+s$ with $2s<d$, the exact last edge gives $C_4P_5=P_5$. Expand at $P_2+C_2$ and then $P_3+C_3$. The rank allowance comes from the matrix
$$
R_{12}P_5+C_1P_2R_{34}P_5.
$$
For each selected rank-$s$ projection $R$ in the common complement, $C_iR=C_jR=R$. This yields $\|C_iC_j-R\|_F^2=\operatorname{tr}(C_iC_j)-s=\operatorname{tr}(P_iP_j)$ even if the intersection is larger than $s$. The omitted middle term has norm at most $\|P_2P_3\|_F$. No commutativity is needed. After multiplication by the endpoint factors, rank stays at most $2s$, forcing Frobenius distance at least $\sqrt{d-2s}$ from identity.

Writing $\eta=\sqrt{10F}$, the first path product costs a factor $A^2/(1-\eta)$ and the next three cost $A^4/(1-\eta)^2$ each. Weighted Cauchy–Schwarz contributes reciprocal masses $5$ and $10+10+10$. Dividing the squared inequality by the dominant scale gives $\liminf A^8 F\ge(d-2s)/30$. This also recovers $d/30$ at $s=0$. The equal-angle construction has $\sin(\arcsin(A^{-2})/3)\sim A^{-2}/3$ and matches the bound. Moving all the angle to the last edge instead gives $L_1=0$ and $L_2=d/(5A^4)$ at width $2d$.

Two exact coordinates fit in five latent coordinates. With coordinate indices starting at zero the six successive frames can select $(0,1),(3,4),(2,1),(0,4),(2,3),(0,1)$. Consecutive supports are disjoint and the ends agree. A singleton uses $0,2,1,0,1,0$ in width three. Copying the interior frames to their branches and setting the two remaining words to zero gives exact labels. These pieces cost $2r+\lceil r/2\rceil$ for $r=\min(d,2s)$ exact coordinates. For instance $d=3,k=7$ leaves one approximate coordinate and coefficient $1/30$. At $k=8$ the singleton replaces it and both losses vanish at cap one. Direct sums preserve the largest operator norm and add squared errors. Both positive asymptotic corrections rule out attainment at the limiting value since any finite realization would remain feasible under every sufficiently large cap.

## What is fixed

The seven draws fix target products, masses and routing, with five, three and four available indices in the three fields. The literal factor arrays may change with width. For $k<d$ the prescribed identity is impossible for a width-$k$ decoder and for a literal same-width source. At $k>d$ one extra row suffices to store a private tag. At $k=d$ the proposed joint encoder can read the draw from $X$. A separate deterministic encoder could not implement those labels. In draws one through three, $C_2=I_d$ forces $X$ invertible and $C_1=0$ forces identical $Y_1=0$, despite required labels $1$ and $3$.

Free rerouting removes the obstruction on these literal sources for every $k\ge d$. Choose one padded identity weight word. Each private encoder can test whether the first $d$ rows of its input vanish and send the index of either zero or a padded identity. Both errors are zero at cap one within the available fields. This explains why the lower bounds need the fixed routing rule.

The two results address the shared-factor and vector-word part of the [GF criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). General supports above $2d$, optimized index rules, other codebook restrictions and a general finite-rate distortion law remain open from this evidence. The [C criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) also requires a calibration comparison and sketch cost accounting. This review establishes no such comparison.

## Reproduction

I used Python 3.11.15 with assertions enabled. Both input manifests verified. The independent [check.py](check.py) reads the Markdown draw table and imports only the standard library. It compares the two graph tests on 4,608 supports, checks longer cycles and splitting, solves 117 singular-label chains, and verifies 36 three-corner examples. The complementary projection examples use both rank allowances. All 90 exact loss and cap cases passed, including odd dimensions, mixed channel widths and the positive second-budget construction. The check scales factors by $1/A$ for rational arithmetic and balances the exact channels by reciprocal side scalings. The finite checks support the algebra. The limiting and classification claims rely on the proofs.

From the project root, run the following commands with the review in its intended location.

~~~sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/blocks
shasum -a 256 -c "$review/inputs.sha256"
(
  cd artifacts/tc-overnight/shared/theory/partial
  shasum -a 256 -c BLOCKSUMS
  shasum -a 256 -c WIDTHSUMS
  python3.11 -B block.py | diff -u block.txt -
  python3.11 -B widths.py | diff -u widths.txt -
)
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
(
  cd "$review"
  shasum -a 256 -c SHA256SUMS
)
~~~
