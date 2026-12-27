# When do pairwise checks price the reuse of a rounded weight?

Two products consume the **same** rounded vector. A column of either private factor probes two coordinates by a sum or a difference. For any second-product ceiling, how low can the first error be? Pairwise scalar checks can miss the cost of a common draw. Adding one inequality per contradictory cycle is enough on a large class. The exact boundary of that test changes when the rounding probabilities may be biased.

* With arbitrary scalar means the obstruction is a signed odd $K_4$ minor.
* With all means halfway between grid points the obstruction is a signed odd $K_5$ minor.
* On the failing side, [a clique and a star](clique.md) have an exact all-budget answer even for unequal means. The four-bit case prices the first obstruction.
* [The same problems arise when both operands are stochastic](#two-random-operands). In this version each nonzero product entry involves two random terms, with no random times random term. No blockwise independence is imposed.

This is a transfer of classical signed graph results to the attainable **upper bounds** in the fixed-grid model of [OP4](https://arxiv.org/html/2609.05641v1#S10). The graph characterization used below is [Guenin's theorem, with a proof by Schrijver, pp. 1–2](https://homepages.cwi.nl/~lex/files/guenin2.pdf). Compare [Weller, Theorems 10 and 14](https://api.repository.cam.ac.uk/server/api/core/bitstreams/d7ebf8f3-5db2-4a82-b18c-b6555447d26b/content), who gives the analogous signed-minor boundary for exact MAP inference with singleton and pairwise potentials. Here singleton means are *prescribed*, and an attaining joint law and the projection to two distortion budgets matter. No priority claim for the graph theory. [Plan](../../plans/signed.md)

## Products and the test

Take the [fixed-grid contract](../words/README.md#model) with one shared row $p\in[0,1]^n$ and $m$ ternary private columns in total. Use no transforms or clipping. Send the adjacent unbiased scalar labels on $\{-1,0,1\}$ with two bits per field, including fixed ones. Total $2n(1+m)$ bits. One sender may correlate every draw. The decoder multiplies the labels with exact accumulation. In task $t$ charge expected squared Frobenius error $D_t$ against the original product. A column with distinct endpoints $i,j$ computes $p_i-p_j$ or $p_i+p_j$, possibly with a global sign. This also covers a row in $[-1,1]^n$ by subtracting its integer parts. Singletons and zeros add fixed costs.

Write $X_i\in\{0,1\}$ for the rounded coordinates. Make a multigraph with one edge per measurement. A difference requests equal bits and has sign bit $s_e=0$. A sum requests different bits and has sign bit $s_e=1$. Write
$$
 v_e=\Pr[X_i\mathbin{\rm xor}X_j\ne s_e],\qquad
 d_e=\begin{cases}
 |p_i-p_j|&s_e=0,\\
 |p_i+p_j-1|&s_e=1 .
 \end{cases}
$$
The loss is $v_e-d_e^2$. Indeed the difference, or the sum minus one, is in $\{-1,0,1\}$ and its square is exactly the violation indicator. Its mean has magnitude $d_e$. In particular the separate scalar floor is $d_e-d_e^2$ by the triangle inequality and the elementary two-bit coupling.

Call a simple cycle odd if the XOR of its sign bits is one, counting a pair of oppositely signed parallel edges as an odd cycle of length two. Test a vector $y$ of upper bounds for $v$ by
$$
        y_e\ge d_e,\qquad \sum_{e\in C}y_e\ge1
             \quad\text{for every odd cycle }C.                 \tag{1}
$$
Both conditions are necessary. In each realization the requested relations on an odd cycle contradict each other. A negative result for (1) is always a valid infeasibility certificate. A positive result can be spurious.

**Sharp scope of (1).** For a fixed signed support and every vector of means, (1) describes all attainable upper bounds exactly if and only if the graph has no odd $K_4$ minor. With every mean fixed to $1/2$, replace $K_4$ by $K_5$. In either exact case, minimize
$$
    \sum_{e\in E_1}(y_e-d_e^2)
       \quad\text{subject to (1) and}\quad
    \sum_{e\in E_2}(y_e-d_e^2)\le b.                               \tag{2}
$$
An empty program certifies infeasibility. Otherwise the optimum is $D_1^*(b)$. One may cap every $y_e$ at one. Each feasible $y$ is witnessed by a law with $v\le y$. Thus an optimum of (2) gives an attaining law, with no claim of equality to every individual cap. This distinction is needed even for two identical columns.

A switch at a vertex complements its bit, sends $p_i$ to $1-p_i$ and toggles its incident signs. A signed minor permits switches, deletions and contraction of sign-zero edges. An odd $K_r$ means a complete graph on $r$ vertices with every edge requesting different bits. Equivalently after switching, there are $r$ disjoint connected branch trees of sign-zero edges with a sign-one link for every pair. Indeed track the contracted vertices, pulling later switches back to all vertices contracted into one, and retain only spanning trees and one link per pair.

## Proof with prescribed means

The classical theorem says that the nonnegative polyhedron with just the odd-cycle cover constraints has integral vertices precisely in the absence of an odd $K_5$ minor. Each integral vertex is a set of edges meeting every odd cycle, recorded by its indicators. This polyhedron is the convex hull of its vertices plus the nonnegative orthant. The recession directions are exactly that orthant. These facts also work for parallel edges. Alternatively, subdivide edges to obtain a simple graph, with the original sign and cap on one part and a zero sign and zero cap on the other. Cycles correspond. A subdivision cannot create an odd $K_5$ minor. A new degree-two vertex cannot be an entire branch set and its incident path in a branch tree or link can be shortened with signs added modulo two. Unused leaves can be pruned.

First take all $p_i=1/2$. For a feasible vector under the minor exclusion, draw a cover from its vertex decomposition, discarding the nonnegative slack. All relations outside the cover are consistent. Fix one root bit per remaining component, propagate along a spanning tree, and use the fundamental cycles to check all other relations. Mix with the global complement equally. This gives fair bits and violates only covered edges. Conversely, for any choice of bits the violated edges form a cover. Every cover allows such a choice violating a subset of it, followed by the same symmetrization. Hence the achievable upper set is exactly the convex hull of covers plus the orthant. Guenin's theorem now gives necessity as well. On an odd $K_5$ itself $y_e=1/3$ passes, but a cut separates at most six of ten pairs. At least four violations are necessary and a balanced split attains four.

Now allow arbitrary $p$. Add a vertex $0$ and two edges to each $i$, one sign zero with cap $p_i$ and the other sign one with cap $1-p_i$. Any odd $K_5$ minor in this graph would leave an odd $K_4$ minor in the original graph on discarding the branch tree containing vertex $0$, or taking any four trees if none contains it.

The extended caps still cover every odd cycle. Traverse a cycle through $0$ starting with value zero. On reaching a vertex $i$, use $p_i$ if the running XOR is zero and $1-p_i$ otherwise. The absolute change across each edge is exactly its $d_e$, including the assigned star caps with $p_0=0$. At the end the value is one. The sum of the caps therefore reaches one. This includes the new two-edge cycles. Apply the integral cover decomposition. In each outcome set the root bit at $0$ to zero and propagate as before, choosing arbitrary root values for disconnected components. The two new violation probabilities at $i$ are $\Pr[X_i=1]$ and $\Pr[X_i=0]$. Since their caps sum to one they must be tight, which enforces all prescribed means. This proves sufficiency.

## Why bias changes the answer

If an odd $K_4$ minor is present, use the branch description above. Within each of the four trees keep the three attachment vertices to its other trees. Their median in the tree, allowing repeats, has three paths to them which are edge-disjoint and internally disjoint. A path may be empty. Keep just those paths and the links. This gives a subdivision with six internally disjoint routes between four centers. Along each route exactly one edge requests different bits.

In these switched coordinates set $p_i=1/3$ everywhere. Put cap zero on the retained tree edges, $1/3$ on the six links and one on all omitted edges. The caps dominate $d_e$. Every odd cycle using only retained edges uses at least three links. Thus (1) passes. However the total violations along each route dominate the event that the two center bits coincide. If $T$ center bits are one, at least $6-T(4-T)$ retained edges are violated. Since $\mathbb ET=4/3$ and $T^2\ge3T-2$ for integral $T$, the expected number is at least $8/3$. The proposed caps sum to two there. This proves necessity and a gap **without weighting any individual measurement**. Copy the center bit down each of its arms, drawing a uniformly placed singleton with probability $2/3$ and a uniformly placed pair otherwise. This attains $8/3$. The same subtraction of $\sum d_e^2$ applies on both sides.

If other edges are present one can assign all of them to task two with a loose budget and the retained edges to task one. If there are no other edges, split by routes into a triangle and a star as in [the explicit curve](clique.md). Thus the obstruction is visible even when only two products are reported and the partition can be selected. This does not assert failure for every preassigned partition or every input. On the four-vertex graph all half means pass the exact-cover test, yet these third means fail.

## Two random operands

For a sign table $M\in\{0,\pm1\}^{n\times m}$ use the [two-diagonal construction](../README.md#contract-and-general-reduction), now with arbitrary $p,q$ in unit cubes,
$$
      A=[\operatorname{diag}(p),-|M|],\qquad
      B=\begin{bmatrix} M\\ \operatorname{diag}(q)\end{bmatrix}.
$$
Use the same grid and encoder rules. Split the columns of $B$ between tasks. Send $2(n+m)^2$ bits. The nonzero-support entries before centering are $M_{ij}X_i-Y_j$, where $\mathbb EY_j=q_j$. Their errors are centered and the products are unbiased for every coupling. When $M_{ij}=1$ use the equality rule and when $M_{ij}=-1$ use the inequality rule on the bipartite graph of row and column bits. The signed-minor tests apply to this support. For this representation each column's incident edges are in one task.

There is a direct way to transfer **every** two-entry-column problem above. For an edge $e=ij$ use a new column of $M$ with entries $1$ at $i$ and $(-1)^{s_e}$ at $j$. Denote $a=p_i$ and $c=p_j$ for sign zero or $c=1-p_j$ for sign one. Write $U=X_i$, $V=X_j$ or $1-X_j$ respectively. The two violations are the mismatches of $Y_e$ with $U,V$. Choose $q_e$ anywhere between $a$ and $c$. For any law on $X$, the mismatches sum to at least $\Pr[U\ne V]=v_e$. Pick $Y_e$ by randomly copying $U$ or $V$ in a fixed proportion giving mean $q_e$. This attains the bound with all column means simultaneously. The task loss is shifted from the original by exactly the sum, on its columns, of
$$
        (a-c)^2-(a-q_e)^2-(c-q_e)^2
        = 2(a-q_e)(q_e-c)\ge0.                                   \tag{3}
$$
Thus add the first shift to the optimum and subtract the second from the available budget. A zero shift is possible with stochastic entries in both operands. The decoder uses no extra signal. Replacing every edge of an odd $K_4$ this way produces a bipartite support that still exhibits the bias obstruction.

For arbitrary $q_e$ the conditional minimum expected mismatch sum for a fixed law on the endpoints is
$$
                  \max\{v_e,\ |a+c-2q_e|\}.
$$
Indeed on disagreements either choice gives one miss. To avoid two misses on agreements the available probability of a one lies between $\Pr[U=V=1]=(a+c-v_e)/2$ and that number plus $v_e$. Excess distance beyond this interval costs two per unit. For $a=c=1/2$ and equal endpoints, $q_e=1/2+\epsilon$ forces $2\epsilon$ mismatches for $0<\epsilon\le1/2$. The plain transfer would miss this. With a prescribed joint law within each input block the copy choices can also be invalid. For example two identical plus-plus columns on the same pair of fair bits have zero achievable loss by copying one common bit to both columns. Requiring independent private bits makes zero impossible, as [in the earlier comparison](../README.md#two-all-budget-laws-with-different-input-assumptions).

## Work and verification

One can enumerate branch trees and switches for a finite recognition test. This reference argument makes no claim of cheap recognition on dense layers. For (1) a separation check uses a two-layer graph with nodes $(i,h)$ for $h=0,1$. Each edge moves the layer by its sign bit at cost $y_e$. Find a least cost path from $(i,0)$ to $(i,1)$ for each $i$. Every odd closed walk contains an odd simple cycle of no greater cost by splitting at repeated vertices. Hence these distances detect precisely the violations below one. Equivalently put one potential on this graph for each source, zero at its start and at least one at its destination, with absolute differences at most the edge costs. Truncated distances supply witnesses, including one on unreachable nodes. This gives a polynomial size LP for a fixed budget under the promise, with $O(n^2)$ potentials and $O(nm+n^2)$ constraints.

For constructive recovery one finite option is to enumerate cover vertices of the original or augmented cover polyhedron, solve for mixture coefficients below the optimal caps, then propagate. A more economical option is to decompose in that polyhedron directly. From the current point go to a vertex of its minimal face, for example by minimizing the coordinate sum and breaking ties lexicographically there. If distinct, continue the ray from that vertex through the point until a new bound binds. Express the point as a convex combination and continue on the smaller face. If the ray is unbounded it contributes only nonnegative slack and the vertex suffices. For an explicit cycle list this uses at most one vertex per dimension plus one. With a separation oracle, find a spanning set of tight normals by testing directions orthogonal to those already found for a positive feasible step in both senses. A blocked direction yields a new tight normal by an LP certificate or an attained minimum ratio over the finite constraints. The explicit finite enumeration already suffices for attainment. The compact value LP does not itself output a sampler.

Check the final finite law by summing its probabilities, marginals and two product losses at the original coordinates. These costs, construction, exact arithmetic and the sent fields are separate from the decoder's two ordinary matrix products. There is no measured speedup or measured model frequency here.

## Small controls

[The exact replay](check.py) reuses just the elementary law and cycle enumeration utilities in [the treewidth companion](../trees/check.py). It tests the 64 signings of a complete four-vertex graph on five mean profiles with the triangle versus star partition. Comparing **full lower boundaries**, all 25 discrepancies among 320 trials lie among the 40 signed odd-$K_4$ cases. There is no discrepancy in the fair case. The cover utility returns excesses, so the comparison adds the local minima back before comparing violation costs. These are fixed small controls. There is no general necessity claim for one specified profile.

The [clique formula](clique.md) agrees with projection of all basic word laws on ten mean profiles including clamped centers. The replay checks infeasibility just below the first knot, 54 decoded laws at and between candidates and on the flat extension, and 12 laws at 23 shared bits. The transfer test multiplies the two stochastic matrices for 24 mixtures including nonzero shifts. Exhaustive endpoint and private-mean checks cover 315 small path problems. [Transcript](check.txt)

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/coupling/signed
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
~~~
