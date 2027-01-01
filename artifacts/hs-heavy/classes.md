# Balancing hidden column groups from integer responses

The [polynomial test](polynomial.md) has many different rates of contraction. The following method acts on all of them together. On the same example, with arbitrary independent signed permutations of the supplied axes and the sets and diagonal transported accordingly, it gives zero energy. No rough starting word, polynomial interpolation or supplied coordinates are needed.

Consider $h$ selected tests $G=A/\sqrt n$ stacked from a fixed number of raw order-$n$ sign Hadamards with fixed column signs per table. Suppose the columns of $G$ are pairwise **parallel or orthogonal**. Let $\rho=h/n$. This assumption can hold with many different multiplicities. In [the example](polynomial.md) $G^\top G/2$ has all-ones blocks divided by $r$.

## One family of groups

Obtain the signs $\alpha_j$ of one anchor row by reading it. With $M=\operatorname{diag}(\alpha)$, the matrix
$$
                   C=M G^\top G M/\rho
$$
is exactly the zero-one matrix of an equivalence relation. Multiplication by $C$ on an indicator counts the selected sites of **each** class and returns its count to every site in that class. It uses bounded products through the physical tables in both orientations, with raw first answers of magnitude at most $n$, followed by a division by $h$ in raw units.

There is no need to find the classes first. Compute all sizes by $C\mathbf1$. For each class seek its element of rank $\lceil \mathrm{size}/2\rceil$ in physical order. All its members start with the same rank and interval. At each iteration query one vector marking at each site whether the site lies in the left half of its current interval. The counts let every member of a class take the same branch and, when going right, subtract the same count. Thus the invariant holds by induction. Within $\lceil\log_2 n\rceil$ iterations every site knows the physical index of its class median. Taking opposite signs before and after the split just past that index and restoring $\alpha$ leaves a subtotal of absolute value zero or one in each class.

The attained energy $\|Gz\|^2$ is $\rho$ times the number of odd classes, the exact minimum by integrality. This is at most $\rho\min(n,h)$ by orthogonality. On the polynomial example all classes are even. This is $O(\log n)$ bounded products and $O(n\log n)$ other work for a fixed number of tables. Ternary product inputs instead cost $O(\log^2 n)$ calls. The median algorithm can be tried on every instance and its final energy checked by forward products. A successful final check does not imply the structural promise.

When $h^2\le n\,\operatorname{polylog}n$, reading one representative per recovered class on the tested rows costs at most $h^2$ additional probes. Summing signed coordinates within each class and applying the representative matrix is then a near-linear circuit for those tests. This gives a [sharp sign for arbitrary real inputs](../kh-sprint-2026-12-19/h1/circuit.md#statement) on those rows when $h\le n$, by repeating a row to pad to a square sign matrix. The original untested rows have no guarantee.

## Unrelated groups in different sets of rows

Partition the tests into $b$ known panels of sizes $h_i$ such that only **within** each panel the parallel-or-orthogonal property holds. Apply the procedure separately for the labels and local orientations $\alpha_{ij}$. Each site is in one class per panel. For two panels create a bipartite multigraph on the classes, one edge per site, with its corresponding $\pm1$ incidence signs. There are at most $h_1+h_2$ vertices.

Pair incidences at each vertex arbitrarily, leaving at most one unpaired. Every edge now participates in a path or a cycle of consecutive paired edges, including isolated edges as paths. On paths choose edge signs to cancel every paired subtotal by propagation. On cycles propagate until the last pair. If this leaves a defect of magnitude two at one vertex, reversing all signs of that cycle changes precisely its sign there. Choose each reversal to reduce the absolute subtotal of that vertex, starting with path contributions of magnitude at most one. The final absolute subtotals are at most two. This takes linear work after label discovery, by sorting edges into incidence lists with the $n$ possible median indices.

For panel $i$ the resulting squared norm is at most $4h_i^2/n$. Thus for two sets each of size $\sqrt n$ the combined cost is at most **eight**, against the target $2(1+10^{-5})\sqrt n$. This does not require the two groupings to coincide. It permits arbitrary $D$ since multiplying columns by signs preserves parallelism and orthogonality.

For any $b$, even without graph balancing, process sites one at a time and choose the sign minimizing the sum of the current squared class subtotals weighted by $h_i/n$. The average over either sign adds $\sum_i h_i/n$ per site, so the total is at most $h$. This also works on prescribed supports and with a common nonnegative weight within each panel by including that factor. Learning the groups costs $O(b\log n)$ bounded products and $O(bn\log n)$ other work when each panel is drawn from a fixed number of tables, and this final selection takes $O(bn)$. In particular the elementary reduction handles polylogarithmically many such panels. It becomes expensive when every single row has to be treated separately.

## Boundary

Even a Gram projector with constant diagonal may have negative entries after the anchor. On columns of order-four Walsh restricted to the constant and the first two coordinate characters, the patterns $(1,1,1)$ and $(1,-1,-1)$ have inner product $-1$. Their columns are neither orthogonal nor parallel and the count of a singleton need not even be an integer in the proposed units. A procedure that uses such entries as counts would require a new argument.
