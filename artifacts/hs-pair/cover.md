# Finding a short affine cover without a partition

Here is a way to turn the existence argument in [the hidden-axis proof](affine.md) into a deterministic algorithm. It also gives fast exact linear transforms in some of the regimes where that proof only gives signing. This is an algorithm for explicit binary points. Obtaining the points from scalar matrix reads is a separate step.

**Claim.** Let $S$ be a list of at most $n$ distinct points of $\mathbb F_2^L$ with $L=\mathrm{polylog}(2n)$. Let $m=2^k\le n$ with $r=n/m=\mathrm{polylog}(2n)$. In $\widetilde O(n)$ deterministic operations find polylogarithmically many ambient affine flats, each of size at most $\widetilde O(n)$, covering **every point in any contained $m$-flat of $S$**. A flat's size counts points. The cover can include extra points. No promise is required on $S$ outside the target flats.

We use [the project's explicit rank dispersers](../kh-sprint-2026-12-19/h1/dispersers.md) over the binary field and ordinary binary elimination. The costs below are asymptotic. In particular a list of length $\exp(O(\log^2(2r)))$ is $n^{o(1)}$ for this use of $r$, but need not be polylogarithmic. We take care not to scan the original list once per such candidate.

## A smaller problem returning exact inclusions

Give each node a capacity $u$ and a target size $m'$ with $u/m'=r$, starting with $n,m$. Ignore the node if its supplied point list has fewer than $m'$ points or the ambient dimension is too small. A **nonroot** call returns a list of at most $\exp(O(\log^2(2r)))$ linear spaces of size at most $2u$. For every target flat $T$ of exactly $m'$ listed points, some returned space contains its direction $U$. No restriction is placed on the part of that space outside $U$.

For $m'=1$ return the zero direction. For $m'=2$ take a line direction for every pair. Otherwise write $l=\log_2 m'$ and $s=\lfloor l/2\rfloor$. Use a polynomial-size list of linear maps to $2s$ bits such that each $2s$-space admits one injective map. Split each map as $(H_1,H_2)$ with $s$ bits apiece. For **each** $H_i$ take any smallest fiber of the given point set among all $2^s$ values, including empty ones. Make a child call on this fiber with capacity $u/2^s$ and target $m'/2^s$.

Fix a target $T$. There is a map of full rank $2s$ on $U$, by applying the disperser to a $2s$-subspace there. For this map both selected fibers, irrespective of ties, meet $T$ in flats of size $m'/2^s$. Their directions are $U_i=U\cap\ker H_i$. Since the constraints are independent on $U$, $U_1+U_2=U$. Thus taking all sums of one direction from each child's list, within each map, produces some $V$ containing $U$ with
$$
               |V|\le (2u/2^s)^2\le 8ru .                       \tag{1}
$$
These lists must be shortened before returning to the parent.

### Shortening the list

For each $V$, partition the node's points by cosets of $V$ using quotient coordinates. Keep cosets containing at least $m'$ points. Traverse these candidates greedily, choosing a coset whenever it adds at least $m'/2$ as yet uncovered points. There are at most $2r$ choices. Each target $T$ was contained in some candidate, hence at least half its points are covered at the end. It has at least $m'/(4r)$ points on some selected coset with direction $V_0$. Thus
$$
       |U\cap V_0|\ge m'/(4r).
$$
Retain these at most $2r$ **directions** as the short list of approximations. Each still satisfies (1). This procedure works with a target that overlaps many others.

To recover exact inclusions for the recursion, group the node's points by coset of each such $V_0$. Keep one representative from each coset containing at least $m'/(4r)$ points. There are at most $4r^2$ representatives. Every coset meeting the indicated target qualifies because all nonempty intersections have the same size. Their images in the quotient cover the image of $T$, an affine flat of size at most $4r$. Adjoin to $V_0$ the span of at most $\lceil\log_2(4r)\rceil$ differences of retained representatives, trying every such tuple, including the empty tuple. One resulting $W$ contains $U$. We have $|W|\le64r^2u$. The list length at this point is $\exp(O(\log^2(2r)))$. Using a representative outside $T$ is harmless since its image is right.

### Shrinking each space before returning

A bound of $64r^2u$ in place of $2u$ at every return would grow upon repeated addition of subspaces. Shrink as follows. For each $W$, process each of its cosets containing at least $m'$ points. Identify that coset with $W$ and let $f$ be the indicator of the listed points there. Compute its normalized Walsh transform. Suppose this coset contains $T=z+U$. Then
$$
     1=\sum_{\xi\in U^\perp}(-1)^{\xi\cdot z}\widehat f(\xi),
       \qquad |\widehat f(\xi)|\le u/|W| .
$$
Keep frequencies of absolute coefficient at least $m'/(2|W|)$. The discarded terms contribute at most $1/2$ on $U^\perp$. At least $|W|/(2u)$ retained frequencies belong to $U^\perp$. By Parseval the total retained count is at most $4u|W|/(m')^2=O(r^4)$. Let
$$
             h=\max(0,\lceil\log_2(|W|/(2u))\rceil).
$$
Try all independent $h$-tuples of retained frequencies. Take their common annihilator within $W$, meaning all directions on which they vanish. These spaces have size at most $2u$ and at least one contains $U$. The tuple size is $O(\log(2r))$, so the returned list length is $\exp(O(\log^2(2r)))$ with an absolute constant independent of the recursion depth. For $h=0$ just keep $W$.

## Do less at the root

Use the same maps and smallest-fiber rule. From each nontrivial child use **only the short approximations** after greedy shortening, without the restoration and shrinking at that child. For $m'\le2$ the child's exact list is already polynomial in $r$. For the good map, choose approximations $V_i$ such that $U_i\cap V_i$ has codimension at most $\log_2(4r)$ in $U_i$. Then
$$
       |V_1+V_2|\le (8rn/2^s)^2\le128r^3n,\qquad
       |U\cap (V_1+V_2)|\ge m/(4r)^2 .
$$
The last inequality follows by taking the image of $U_1\oplus U_2$ in the quotient by the sum. Enumerate the cosets of each such sum with at least $m/(4r)^2$ points from the root list. There are at most $16r^3$ per sum. Every coset meeting the indicated target qualifies, so these cover the target. Root target sizes one or two allow singleton output directly.

The root makes only polynomially many passes in $L,r,1+\log n$ over the points. Elsewhere the depth is $O(1+\log\log(2m))$, with $\mathrm{poly}(L+1)$ children per node. The number of nonroot nodes is $n^{o(1)}$. Each has capacity at most $\sqrt{2nr}$ and costs at most its capacity times $\exp(O(\log^2(2r)))\,\mathrm{poly}(L+1,\log(2n))$ outside recursive calls. This includes the sums of pairs of child spaces, all quotient groupings, transforms and tuple searches. Total nonroot work is at most $n^{1/2+o(1)}$. This proves the claim.

## Consequence for linear circuits

Given $n$ sign columns of length $n$ by supplied binary inner products of polylogarithmic width, read coordinates on a basis of the row labels. This is an injective linear image of the full binary column space. Merge repeated columns. Suppose that apart from polylogarithmically many columns each point so obtained is in a contained flat of size at least $n/r$ with $r=\mathrm{polylog}(2n)$. Apply the algorithm with $m$ the largest power of two at most $n/r$ (at least one). Every regular point lies in such a subflat. Assign each covered column to the first covering ambient flat. Evaluate remaining columns directly. For an ambient flat $b+V$, insert column inputs at the coordinates of the assigned points, summing repetitions and padding all other positions by zero. A Walsh transform of order $|V|$ gives the whole contribution at each row, by restricting the row functional to $V$ and taking the sign at $b$. Extend the row functionals linearly to ambient coordinates if necessary. Total circuit construction, size, and real application time are $\widetilde O(n)$, including the maps. No packed arithmetic is needed here.

For example, a binary plane $T$ and a map whose two one-bit components are independent on it have four images. The smallest fiber of each component meets the plane in two points regardless of noise elsewhere. The two resulting line directions span the plane. Using the same functional twice could miss the second direction entirely. And even one missing point can make a smallest fiber miss its intended target size. The algorithm uses containment, with a separate allowance for points outside all target flats. It does not infer a dense flat from low binary rank alone.
