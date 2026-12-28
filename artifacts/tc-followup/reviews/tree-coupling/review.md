# Independent check of biased rounding on graphs of treewidth two

**Supported under the stated coupling rules.** This internal Codex AI review checks [the tree note](../../coupling/trees/README.md) at SHA-256
`d7ef4e8ec108751b519f302eb5fa92b0236d2c10784405922fa3053148d8b45a`
and [its manifest](../../coupling/trees/SHA256SUMS) at
`3fe29514063cb0ddc2300127cdac9d7a1307feca4f24a635ea5f9782dd8db0f3`
against [the deterministic column plan](../../plans/deterministic-words.md). The pinned replay matched byte for byte. I checked the construction directly, without assuming the cited graph theorems.

## Simultaneous upper bounds

Writing each label as its integer part plus a bit accounts for negative inputs as well as grid ties. After a possible sign change and integer shift, the output before centering takes values in $\{-1,0,1\}$. Its second moment is the violation probability $q_e$ and its squared mean is $d_e^2$. Thus (1) applies to either column sign and all four endpoint sign choices. Deterministic inputs give zero mass to the impossible bit values.

In (2) the lengths are nonnegative. Transporting the initial mean through the signed isometries bounds the final discrepancy by the path length. This gives one on any negative return to the new zero vertex. Splitting a negative closed walk at repeated vertices leaves a negative part with no larger length. A backtrack on one edge is positive, while distinct parallel edges can form a negative cycle.

Both signed distances are finite via the zero vertex. Their sum is at least one because their concatenation reverses the bit. Thus $z\le L_+$ and $1-z\le L_-$ are consistent with $0\le z\le1$. Each new length respects all earlier caps of its sign. A negative cycle with a single new edge uses an opposite-sign old path, and a simple cycle containing both new edges has length one. The invariant therefore survives any completion order, including when the pair already has edges. Triangles through zero impose precisely the two Fréchet bounds on $z$.

For a triple, subtract the lower candidate $m_{ij}+m_{ik}-p_i$ from the four upper candidates. The differences are $p_i-m_{ik}$, $p_i-m_{ij}$, $(z_{ij}+z_{ik}-z_{jk})/2$ and $1-p_j-p_k+m_{jk}$. All are nonnegative. The last upper candidate itself is $1-\sum z/2\ge0$. This proves existence of the eight cells including boundary zeros. Contracting nested neighbors preserves connected occurrence of every vertex. With an ancestor-first traversal only the parent intersection can have been sampled already, and that intersection has size at most two. Its law is fixed by the completion. Conditioning only at positive mass glues the tables. Each surviving nonroot bag introduces a vertex, giving the claimed bound of eight probabilities per bag and at most $k$ bags for $k\ge1$.

## Pricing and path count

The attainable caps form the upper closure of the violation vectors. A minimal cap is attained and every cap vertex is minimal by the midpoint argument. Arbitrary caps can be slack, for example on identical columns. This distinction is sufficient for (3) since the weights are nonnegative. For a separate minimum, assigning excess one outside the chosen task covers every remaining cycle. Dual packing inside task two gives the exact threshold $H_2+M_2$. In the feasible range the Lagrangian coefficients of $\xi_e$ are $w_e-\sum_{C\ni e}a_C$ or $\lambda w_e-\sum_{C\ni e}a_C$ according to the task, with constant $\sum_C r_Ca_C-\lambda b$. This proves (4) by finite LP duality, including $\lambda=0$ and the first feasible budget.

A zero-weight edge has zero packing capacity. For instance, on a negative triangle at fair means with one free edge, all weighted floors hold by violating just that edge. The individual column floors still conflict. On arbitrary graphs the test for all individual floors on every row follows by trying the fair row and, in the balanced case, propagating signs before common thresholding.

For parallel paths the terminal caps sum to one and therefore fix their common pair law. A path and the opposite pin give the residual $R_J$. Paths of opposite sign together then have total cap at least one. On a path with positive residual the actual violations must sum to at least the prescribed terminal violation, exactly the sum of its proposed caps. All other paths use their floors. Thus even a split between two differently priced edges of a mixed path is attained. A free edge absorbs the whole residual. A path confined to one task uses its cheapest edge. Mixed paths with strictly positive weights can be transferred in decreasing savings per unit of second budget, in any order within a tie.

At any nonnegative pair of prices, including the two axes, the minimized cost at fixed terminal law is affine between successive hinges. There are at most $P+2$ candidate terminal values and at most $P+1$ starts and transfer endpoints combined per value. These points attain the supporting minima of the convex loss set. Mixing adjacent efficient points gives every intermediate budget, and extra budget beyond the last point can be left unused. The count bounds the list before discarding duplicates or dominated points.

## Constants and boundary checks

The field counts $2k(1+n)$ are 48 for the diamond, 80 for the chain and 56 for the clique. They include the fixed columns and all zeros. For the weighted diamond the edge floors in violation probability are $(4/15,1/6,3/20,1/4,1/10)$. They give $(H_2,H_1)=(919/400,27/100)$ and deficits $7/15,1/2$. Paying $z$ on the shared edge saves four per unit up to $7/15$ and one thereafter up to $1/2$, at cost three. This gives the displayed slopes $-3/4$ and $-3$ and agrees with both dual certificates. In the common-mean case each proposed endpoint law has the stated means and puts pair mass $3p-1$ precisely on the designated edges when $p\ge1/3$. Twice that mass gives the excess. Below the tie all adjacent pair masses vanish.

In the chain the only negative cycles are the three consecutive triangles and the outer pentagon. The two outer triangles cover distinct edges. Adding all three counts precisely the shared edges twice. The proposed wing and middle allocations cost $2(r-X/2)_++(r-X)_+=\max(0,2r-X,3r-2X)$ before covering any pentagon shortfall. At $p=9/20$ the pentagon alone requires $Y\ge1/2$. The three vertices follow with $r=7/10$.

In the clique section, “add $23$” refers to the **four-vertex diamond**. The preceding five-vertex chain already has that edge. On the clique $\binom Z2\ge Z-1$ and equality requires $Z\in\{1,2\}$. The proposed law achieves it and moves all excess to either task for $1/4\le p\le1/3$. At $p=251/1000$ this gives a gap of $1/125$. Extending the same budget formula to $p=3/8$ fails. With only $01$ in task one, task two contains a triangle of deficit $1/4$. A law putting masses $3/8,1/8,1/4,1/4$ on $1100,0011,0010,0001$ attains $(Y,X)=(1/4,3/4)$. This is the first feasible budget.

For the uniform criterion, a negative cycle in the four-color construction changes colors an odd number of times, necessarily at least three. At $p=1/3$ the caps pass. Equality inside each branch set and disjoint one-events across the four sets would require total probability $4/3$. Conversely a graph with no separator of size at most two and at least four vertices has minimum degree three. Removing any vertex leaves a cycle. Its outside component containing the removed vertex must attach at least three times, giving the forbidden minor. For a minimal separator, every component sees every separator vertex, so completing the separator by a path through a different component indeed takes a minor. The induced smaller decompositions join along bags containing the separator. This verifies the quantifier over all signings.

## Independent computation and limits

The original enumeration uses five independent equations on four-bit laws and allows degenerate bases. Its reversal reduction on the chain preserves each task's costs because the task partition and weights are invariant. I reproduced the 343 hull comparisons, 1,125 vertex constructions, 343 loose systems, five chain curves and all 62 nontrivial task splits at each of the three clique means.

The [separate check](check.py) imports no project code. For a pentagon with doubled chord $13$ and means $(1,1,2,1,2)/3$, it enumerates six equally likely atoms, fixing the first bit column up to permutations. Every disagreement count is even. A base-four digit per edge indexes caps in thirds. Taking the upward closure of the attained vectors for each signing yields exactly the 677,221 systems passing (2) among 2,097,152 tested. These witnesses and necessity suffice for this finite comparison.

For the path, chain and clique examples the check solves the full word problem with rational pivots starting from nested threshold words. Each price query verifies primal masses and an affine lower bound against every word. Starting with the two axis optima, a strict improvement at a chord's normal splits that chord recursively. This checks complete curves. Six paths with opposite direct signs, three mixed paths and a pure two-edge path give six efficient vertices in the first case. All four weight choices, including ties, free edges and all-zero weights, agree with the ordered lists and with enumeration of every single-edge allocation at each knot. The chain also matches at four means without symmetry reduction. See the [transcript](check.txt).

This settles the cap construction and expected-budget formulas for two-entry columns on graphs of treewidth at most two in the fixed-axis subcase of OP4. A single sender knows both deterministic maps and chooses the joint row law subject to scalar means. The [prescribed row-law model](../../../tc-overnight/shared/theory/shared-correlated.md) would remove that freedom. General finite-rate encoder design, arbitrary maps, a per-draw budget, sampling cost and a polynomial vertex count on all width-two graphs remain outside this result.

Run from the repository root with Python 3.11.15.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/coupling/trees
r=artifacts/tc-followup/reviews/tree-coupling
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
for p in "$d" "$r"
do
  (cd "$p" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
done
~~~
