# Independent review of the one-bit sign law

**Verdict.** I support the [budget table and finite-source arguments](../../shared/theory/binary-source.md) at the [pinned revisions](inputs.sha256). The supplied replay matched byte for byte. An [independent exact check](check.py) reproduced the sign law at 37 feasible budgets and rejected a second gain of $6/5$ at all four tested correlations. It compared all one-split rules with exposed edges on 151 more gain tests for four finite sources. The [output](check.txt) gives the counts. The proofs carry the continuous claims.

For GaugeFloors question `8d2dccc7-231e-44d5-8065-3aa7d1186a84`, the [criterion for Sao et al., Open Problem 4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) is much broader. This gives a sharp reuse converse and codes for a single binary vector description of one row, two fixed coordinate columns, known source and expected squared errors. Source geometry and the decoder's information matter even at equal covariance. This leaves general matrix instances, clipping and overload laws, coupled rounding constraints, nested lattices and charged transforms open. I used the local criterion and made no priority assessment.

## Information and the sign law

Only the one-bit row label is transmitted. An encoder with a private tape can use a uniform variate independent of the draw to realize any conditional probability. Revealing the tape to the decoder permits conditional centroids and weakly lowers each loss. Public time sharing averages the errors over a source-independent schedule. Requiring the budget separately in each scheduled mode would invalidate the chord construction. No independent decoder randomization improves squared loss given its observations. Centroids and range bounds apply to occupied cells.

Unbiased signs and the correlation fix the four masses uniquely. Complementing a nonconstant label leaves both gains unchanged. With $p\le 1/2$, $q\ge r$ the ordered gains and $q>0$, we have $p\ge q/(1+q)$. The largest signed sum of the two moments is at most $t$, by taking the positive part of a signed sum of the signs. Therefore
$$
\sqrt{qr}\le t(1+q)-q=t-uq.
$$
This right side is nonnegative. The singleton covers $q\le h$. On $[h,1]$ the bound on $r$ is attained by filling the agreeing positive atom and taking the required mass from one discordant atom. Here $R'(q)=u^2-t^2/q^2$ is negative in the interior, even at $c=0$ where it vanishes at the right endpoint. The bound runs from $h$ to $c^2$. The inverse follows from $\sqrt{zq}=t-uq$, or $\sqrt q=2t/(\sqrt z+\sqrt{z+4tu})$. The branch requiring the inverse is empty at $c=1$. A constant label gives zero gains, and for $c=1$ the common sign suffices at every feasible budget.

Among deterministic labels, choosing a singleton of mass $w$ gives both gains $w/(1-w)$. Opposite pairs give zero and each adjacent pair reveals a coordinate. This gives the stated three steps, including the favorable values at equality. The public upper bound follows by revealing tapes and comparing each deterministic sum with $1+c^2$. For $c<1$, $q+R(q)$ is strictly convex between $h$ and $1$ with endpoint values $2h<1+c^2$ and $1+c^2$. The interior public chord is therefore strictly higher.

For $c=1/3$, the privately split rule has moments $(7/24,9/24)$ and $p=3/8$. Its gains are $(49/135,3/5)$. Revealing the very same tape mixes the agreeing singleton with the second-sign code in proportions $3/4,1/4$, giving $(29/72,5/8)$. Reoptimizing the public mixture of the **two signs** gets $(23/45,3/5)$. The lower deterministic optimum $1/9$ at this budget shows why a fixed partition cannot replace either use of randomness.

## Equal-covariance Gaussian comparison

In the [Gaussian theorem](../../shared/theory/one-bit-source.md), set $m=1$, both column variances and bit lengths to zero and the column means to $e_i$. The vectors $G e_i$ are unit vectors with dot product $c$. Each baseline is one. The scaled second threshold there is $z/\alpha$ in the sign note's units. At absolute second projection $s$, the largest absolute first projection is $cs+\sqrt{(1-c^2)(1-s^2)}$. Its maximum is one at $s=c$ and it decreases beyond that point. This yields the stated formula including infeasibility for $z>\alpha$. The [earlier Gaussian review](../one-bit/review.md) covers the matching converse with revealed tapes. Positive definiteness here requires $c<1$.

At $z=3/5$ the estimate $5/8<\alpha<2/3$ puts $\sqrt z$ between $3/4$ and $4/5$ and $\sqrt{8(\alpha-z)}$ between $1/4$ and $4/5$. Squaring their sum and dividing by nine puts the gain strictly between $1/9$ and $64/225<49/135$. Exact second reconstruction separates feasibility at zero budget.

## Finite sources and the search

The argument uses two real coordinates, distinct atoms and positive masses after merging duplicates. The only points with $p=0,1$ are vertices. The bounded moment estimate makes the gains continuous there. Elsewhere they are smooth sums of convex quadratic perspectives. On any face of dimension at least two, a direction in its span of differences can preserve the first derivative of gain one at zero and have nonnegative derivative of gain two. The supporting inequalities then give both improvements weakly up to the next face. This proves dominance even when a gradient vanishes or the source is collinear.

For an independent one-split argument, work directly in the cube. At any nonconstant rule, the two gain gradients pull back to two linear forms in the fractional coordinates. If at least two coordinates are fractional, choose a nonzero vector supported there in the kernel of the first form and orient it to make the second nonnegative. Move to the next cube boundary and repeat. This allows an exhaustive search over cube edges for comparison with the faster projected search.

For an exposed face of the projected polytope the free generators are precisely the zero coefficients of the supporting functional. Distinct atoms make two such generators independent, so an edge has exactly one tie. For each tie $j$, there are two angular events per distinct unoriented line from $x_j$ to another atom. Each gap yields a single sign pattern. Simultaneous flips cost linear time in their multiplicity. A half-plane test and cross products suffice for sorting, giving at most $2n(n-1)$ edges in $O(n^2\log n)$ arithmetic and comparisons. This includes a collinear source, with two orientations per tie. The bound concerns moment sums and one optimizing rule. Expanding every label vector would add output cost.

Check constants separately since clearing a denominator can accept $p=0,1$ at an impossible positive threshold. On the rest of an edge the second threshold is a quadratic inequality. Convexity of the first gain leaves endpoints and interior roots, including isolated feasible points. An identically zero polynomial imposes no further restriction. For a public schedule, vertex decomposition uses the same coefficients for both convex gains. The attainable upper boundary is then made of vertices and segments, so at most two deterministic vertex codes suffice.

The checker enumerates every cube edge. It recognizes projected edges by fitting all signed offsets from the tied atom into an open half-plane. At an interior root of the second quadratic it reduces the first inequality modulo the second and compares a rational plus a rational multiple of one square root exactly. The comparison reports infeasibility or the sign of the best first gain minus a test value. For signs, all deterministic rules and all two-rule public mixtures are checked separately. Other tests cover a constant coordinate, a slanted line, simultaneous events and points in general position.

## Deterministic boundary

In the anchor family, summing the anchor moments gives $(-\mu,\mu)$ which cancels the small atoms. The first differing weight dominates its finite tail, and the same holds after squaring. Hence increasing subset mass increases $v$ with every secant slope greater than one. On each connecting segment the two logarithmic numerator derivatives have opposite signs and magnitude greater than $32/9$, while the common logarithmic denominator derivative has magnitude below one. Both gains exceed $49/64$. If the anchors stay together, complement to obtain mass at most $\delta$, and absolute moments at most twice this mass. Both gains are below $4/15$. Thus all $2^{n-2}$ separating subsets are efficient and no others are. With three small atoms, a strict affine threshold cannot isolate the middle one from its two neighbors. Its gain pair wins uniquely at its own second floor. Searching only strict affine thresholds can therefore miss the deterministic optimum. The complexity of one deterministic budget remains unresolved by this example.

## Reproduction

From the repository root with Python 3.11.15 and the standard library, both diffs should be silent.

```sh
set -o pipefail
r=artifacts/tc-overnight/reviews/binary-source
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$t/binary_source.py" | diff -u "$t/binary_source.txt" -
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
```
