# Independent check of the nearest-weight shear criterion

**Verdict.** The [shear note](../../shared/theory/shear.md) at SHA-256 bb3250dbeaaed95c59815e93c1556a8937de35f3595459582dfedfdaf0e4d544 is supported for its stated model. I checked the proof against the [supplementary plan](../../plans/shear.md) and the [shared-weight solver](../../shared/solver.md). The [input hashes](inputs.sha256) pin those texts and the [project criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The review covers the mathematics and exact small examples. Coverage of the 168 projections, implementation accuracy, resource use and timings require separate evidence.

This is a partial answer to the project criterion. One encoder sees both calibration matrices. Each group has two fixed reconstructed words. The activation rules stay fixed, and the same decoded weights serve both products. An encoder-only shear has no decoder rate because only the selected discrete fields travel. The W4A8 bit count charges both sets of scales and all codes. A public vector book needs its own accounting. Allowing other words, refitting after the shear, adapting to new inputs, or optimizing over a larger family of transforms can change the feasible region. The result leaves the wider finite-rate question open.

## Proof checks

* Since $Z^2=0$ and $ZB=0$, the inverse is $I-Z$ and fixes both activation matrices exactly. Subtracting the two squared distances cancels the quadratic term in $AZ$ and gives $2(d_i-(TZ)_i)$. Thus label 1 requires a strictly positive margin. Even two encodings with equal reconstructed values cannot both be issued under this rule.
* For a nonzero left null vector $w$, the weighted sum of margins is the constant $-w^\top d$. The assignments aligned and anti-aligned with $w$ force opposite weak signs on this sum. Whichever assignment places a 1 on a nonzero coefficient forces strictness there. At least one does. This rules out joint coverage at deficient rank, including one-sided $w$.
* At full rank the shortest preimage of $d+u$ is $T^*K^{-1}(d+u)$, since every other preimage adds an orthogonal kernel vector. Its squared norm expands as in (1). For any larger radius, small equal signed margins work by continuity. The revised text correctly limits rational halving to rational inputs and a rational basis. For example, a prescribed right space spanned by $(1,\sqrt2)$ contains no nonzero rational vector.
* At or below the threshold, request 1 wherever $h_i>0$ and 0 wherever $h_i<0$. Either choice on zero components keeps $h^\top u\ge0$. Positive definiteness permits only $u=0$ at equality, which issues just the zero mask. This loses a required mask if any $h_i\ge0$, including a zero component where one can request 1. If all components are negative, set the margin of one requested 1 to one and the others to sufficiently small signed values. The linear term is then negative and dominates the quadratic term after shrinking. The remaining zero mask uses the bisector itself. For $d=0$ the zero-radius ball only issues zero.
* For a general norm the image of a closed ball is compact and convex. A supporting or separating hyperplane through $d$ excludes an entire strict orthant if $d$ is outside the interior. Surjectivity sends an open ball onto a neighborhood of its image point. Scaling a nonzero interior $d$ slightly outwards then scaling its preimage back proves the converse. For $d=0$ every positive radius suffices at full rank. For a rectangular shear, each singular value $a$ gives a two-dimensional block with determinant one and squared singular values summing to $2+a^2$. The largest $a$ controls both extremes. The stated condition number follows, with an equivalent operator-norm cap $(\kappa-1)/\sqrt{\kappa}$ for $\kappa\ge1$. The Frobenius and operator caps coincide for rank one.

## Linear algebra and cost

The Frobenius pairing with $F$ projects $A_L^\top H_{i,R}$ on the right by $P$. For one row, inner products of projected outer products factor into the two Gram entries in the note. Summing normals and offsets gives the tile comparisons. A linear dependence of disjoint nonempty tile sums would lift to a dependence of the individual rows. Setting all strict row signs in a tile alike also preserves its sign at the same radius.

Coordinates $F=MV^\top$ give the stated rank test by ordinary substitution. Norm calculations in these coordinates need the metric $V^\top V$. A nonzero reduced $g$-row square minor with valid denominators certifies full rank for an actual rational family. A modular null vector found after a rank drop need not lift. The annihilation and basis hypotheses still matter. For 64 columns, the final 65 coordinates have nullity at least one. The counts 831 and 76 follow from $896-65$ and $4864/64$. The necessary count $ns\ge g$ becomes $s(k-r-s)\ge g$ when the right block reserves $r+s$ coordinates. The necessity proof concerns one fixed linear family. Failure for one chosen direction says little about the union over directions.

For a full right block of column rank $q\le\min(\ell,r)$, elimination and the small Gram solve fit $O(\ell r^2)$ field operations. Applying the projector implicitly takes $O(m\ell q)$ more. For a supplied restricted basis the corresponding projection uses $s$ in place of $q$ after constructing its Gram inverse. Row Gram storage beyond the inputs and projected rows is quadratic in $m$. Summing row outer products into tile normals and pairing them costs $O(mn\ell+g^2n\ell)$ operations. Retaining the normals costs $O(gn\ell)$ entries. Dense factorization costs $O(g^3)$, then solving, combining and checking margins costs $O(g^2+gn\ell)$ per trial. Repeated halvings multiply the trial cost. A rank-one update uses one matrix-vector multiplication and one outer product. These bounds exclude bit complexity, actual product evaluation and the frontier search.

## Budgets and failed coverage

The free menu contains every decoded pair allowed by the shear. Full mask coverage gives the reverse inclusion and therefore the same deterministic staircase, including its left endpoints. This argument also works under the special boundary tie condition. The convex hull transfers if the encoder can choose a shear per draw and use that draw jointly on both products. One fixed basis and deterministic ties give a single pair.

For an individual mask the revised LP requires $0\le\delta\le1$ and positive optimum. This is equivalent to satisfying the strict rows, because there are finitely many and any feasible positive margins have a positive minimum. With no strict rows only weak feasibility matters. At the closest point of the closed relaxation, every direction parallel to the active rows' equalities permits small moves of either sign. Hence the closest point is orthogonal to that tangent space. A maximal independent subset of the active rows defines the same affine constraints because they agree at the point. Enumerating independent subsets, including the empty subset, finds it. If the minimum norm is below the cap, a small step toward a point satisfying the required strict signs works. At exact contact uniqueness leaves only the minimizer to check. This justifies the finite fallback on rational data, with up to $2^g$ masks and $2^g$ subsets per mask.

A two-row example explains the risk of partial pruning. Both rows are $(1,0)$, both inputs decode unchanged as $e_1$ and the available shear adds $z$ in the second position. The first book is $((1,-1),(2,0))$ and the second is $((3,0),(1,2))$. Both switch exactly at $z>0$. Under $|z|\le1$, only masks 0 and 3 occur, with losses $(4,4)$ and $(1,1)$. Dropping the locally worse second word of row one destroys the only solution at second budget 1.

## A W4A8 example with a missing Pareto point

Extend the solver's two-row conflict by two coordinates. Use rows $(8,1,1,-1)$ and $(16,4,4,-4)$, with input columns $(127,0,1,1)$ and $(0,127,2,2)$. Each input is exact at unit scale. For row $i=1,2$ the two scales are $585i/512$ and $i$. The last two terms in each dot product cancel in every reconstruction. With a two-by-two upper-right block $F=(x,y)^\top(1,-1)$, both columns are fixed and $\|F\|_F^2=2(x^2+y^2)$. The coefficient matrix on $(x,y)$ has determinant $5329/1024$. The bisectors meet at $(-10773/32768,4029/4096)$, giving $R_*^2=1154959353/536870912$. The signs of $h$ are $(+,-)$, so mask 1 is excluded through equality. Bit zero controls the first row.

| Mask | Strict witness $(x,y)$ | First loss | Second loss |
|---|---|---|---|
| 0 | $(0,0)$ | 5 | 90593 |
| 1 | $(-3/8,5/4)$ | 262148 | 85264 |
| 2 | $(-1/8,0)$ | 1048577 | 5329 |
| 3 | $(-1/4,0)$ | 1310720 | 0 |

Loss units are $127^2/512^2$. At radius 1 the three witnesses other than mask 1 fit. At radius 2 all four fit. The best first loss at second budget 85264 therefore falls from 1048577 to 262148. Mixing masks 0 and 2 with probabilities $15/16$ and $1/16$ attains $(262163/4,85264)$ at either radius. Both minimize $85264D_1+1048572D_2$ over the full table, proving optimality in expectation. This example suggests asking how cheaply a single deterministic optimum can be certified when only some Pareto masks survive.

## Independent replay

[The check](check.py) uses exact rational arithmetic in Python 3.11.15 and imports no solver code. It traces the lines of a planar arrangement, splitting each at intersections and its nearest point to the origin. On each open segment the sign vector is constant. If that segment enters the open disk then both infinitesimal sides are present. The center, vertices and tangencies cover the remaining cases, including a zero radius. A two-dimensional cell meeting the disk either contains the center or can be reached across such an edge, by a path avoiding the finitely many vertices. Constants and coincident lines are allowed.

The [replay output](check.txt) covers 400 deficient and 495 full-rank decisions, including 20 all-negative and 45 zero-component boundary tests. It also checks the note's examples, linked rows and the W4A8 construction by direct distance comparisons. These finite tests supplement the argument above. Run from the project root after placing the bundle at its intended path.

~~~sh
r=artifacts/tc-overnight/reviews/shear
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
~~~
