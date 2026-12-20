# The ramp costs almost every label bit for every Hadamard basis

Let $A$ be **any** known $d\times d$ sign Hadamard, $d=2^K$. Its row and column labels and the matrix itself are free for this statement. A probe at $(t,i)$ returns $A[t,\pi(i)]$ for a hidden column permutation. All queries may be adaptive. On the single bank row $x_i=1+i/d$ for $0\le i<d$, require a deterministic selector to meet the [H1 peak](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) on **every** permutation.

For a uniform permutation it needs at least
$$
 dK-O(d\log_2(K+1))
$$
probes with probability $1-O(d^{-2})$. The constants are independent of the known table. Conversely $dK+O(d)$ probes suffice in the worst case if computation is free. The same bounds apply when one pair $\pi(i_*)=y_*$ is prescribed and the remaining labels are uniformly permuted. This gives leading constant one on every orbit of column permutations. The [Walsh proof](permutations.md) gives the sharper $O(d)$ loss there. The upper bound here allows an expensive search, including the choice of the next row to query.

## Replacing affine cells

Use the intervals $I_i$ of radius $4K^2d^{3/4}$ and let a cell $C$ be the intersection of $q$ row-sign tests on one label, of size $n$. With probability $1-O(d^{-2})$ over $\pi$, simultaneously for all such cells, $0\le q\le d$, and all $i$,
$$
 |\pi(I_i)\cap C|\le 1+\left\lceil 96(q+1)+n d^{-1/8}\right\rceil.       \tag{1}
$$
Drop the possible fixed label at cost one. As in [the sampling estimate](permutations.md#1-a-simultaneous-dispersion-property), $t$ or more hits among the others have probability at most $d^{-t/16}$ for large $d$ if $t\ge n d^{-1/8}$, $t\ge1$. This follows by choosing $t$ labels and bounding the chance of all their preimages falling into a set of size at most $d^{4/5}$. Take $t$ equal to the ceiling in (1). There are at most $(2d)^q$ descriptions and $d$ intervals. Summing $d(2d)^q d^{-6(q+1)}$ suffices. Repeated requests can be ignored in describing a cell.

For a transcript containing a reference permutation satisfying (1), let $C_i$ be its label cells of sizes $n_i\ge1$ and $q_i$ the counts of distinct tests. Replace the fixed cell by its singleton if appropriate. Let $S=\sum_i\log_2 n_i$, and let $N$ count compatible permutations. As in the [assignment and walk argument](permutations.md#2-the-common-mask-gives-potentials-on-allowed-edges), for each row take assignment potentials majorizing the signed contributions on allowed edges and tight at a maximum-weight matching. Define $e_{iy}$ as the average slack over rows. On every matching the sum of these slacks is at most $2T$, where $T=2\sqrt{2d\ln(4d)}$. In place of the Walsh coefficient at $z$, take the average over rows $t$ against $A[t,z]$. Its magnitude on a nonnegative slack is bounded by the mean. Orthogonality sends $A[t,y]$ to the coordinate vector at $y$ under this operation, all the earlier proof needs here.

More explicitly, let $U_i$ be the resulting vector for the site potential, $a_i=s_i x_i$ and $\tau=d^{-1/4}$. On a transition $i\to j$ with $e_{i,\pi(j)},e_{j,\pi(j)}\le\tau$,
$$
 \|U_i-U_j-(a_i-a_j)\mathbf e_{\pi(j)}\|_\infty\le2\tau .
$$
On a walk of at most $K$ such transitions a return to an already visited site contributes at most $2K\tau$ in its target coordinate by telescoping from the last visit. A far transition to $j\notin I_i$ has magnitude $>4K^2\tau$ and therefore leaves the endpoint difference of potentials larger than $2K\tau$ there even after returns. Any other walk to the same endpoint must visit that target. Two different possible first far transitions would contradict the first single edge by stopping the other walk when it first reached that target. Thus at a site with specified endpoint there is at most one possible far next target.

It follows from (1) that the choices at site $i$ for a walker with a specified endpoint and only good transitions lie in a list of size
$$
 b_i\le 3+96(q_i+1)+n_i d^{-1/8}\le 100(q_i+1)n_i^{7/8}.
$$
Encode $K$ successive compatible matchings starting one walker per site. Give every endpoint and a flag for every walker ever using a transition above the slack cutoff, in $d(K+1)$ bits. At most $4KT/\tau$ walkers are flagged. Encode each step of the other walks in $\lceil\log_2 b_i\rceil$ bits, and of flagged walks directly in $K$ bits, using the list bound rounded down if necessary. Each layer visits every site once. Divide by $K$ to obtain
$$
 \log_2 N \le \tfrac78 S + \sum_i\log_2(q_i+1)+O(d).
$$
Here $4K^2T/\tau=o(d)$. For transcripts of length at most $dK$, the sum of logarithms is at most $d\log_2(K+1)$ by concavity.

## Counting the leaves

Unlike a parity test, a general sign query can cut a cell unevenly. There is no lower bound $S\ge dK-\sum q_i$ in this argument. Split the transcripts of length at most $Q=dK-Cd\log_2(K+1)$ with a reference satisfying (1) into two groups.

* For $S\ge 64d\log_2(K+1)$ and sufficiently large $d$, the displayed estimate gives $N\le2^{S-S/16}$. The cell products of distinct leaves are disjoint even on arbitrary assignments, so $\sum 2^S\le d^d$.
* For smaller $S$ simply use $N\le2^S$ and at most $2^Q$ leaves at depth at most $Q$, rounding that depth down. Use $C=80$.

Both sums are exponentially small compared to $(d-1)!$. All remaining short leaves cover only the exceptional permutations of (1). This proves the claimed probability.

## Learning labels with unbounded computation

For a current cell of $n\ge2$ labels, the mean square of the corresponding row sum over $t$ is $n$ by orthogonality. Choose a row with sum of magnitude at most $\sqrt n$. Either answer leaves at most $(n+\sqrt n)/2$ labels. Thus $\sqrt{n'}\le(\sqrt n+1/2)/\sqrt2$. After $K$ queries the square root of the remaining size is at most $1+1/(2(\sqrt2-1))$, so at most four labels remain. Each further test can separate at least one until a singleton remains. Learn the columns separately, then run any correct deterministic full-table selector.

For example, on a Walsh table a cell given by independent parity tests always has a perfect split while it has two or more elements. At order 16, negate the Walsh entries where the last two row bits are 01 and the first two column bits are 10. The all-positive answers on rows 1, 2 and 3 then leave the three labels 0, 4 and 12. Perfect splitting is impossible. The [finite check](flat_check.py) visits all 691 nonempty cells generated by arbitrary sequences of row tests on this switched table. The upper argument only needs a small imbalance. It gives no procedure for identifying an unknown base table cheaply and imposes no lower bound on algorithms allowed to fail on some permutations.
