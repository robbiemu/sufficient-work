# Discovering groups of very different sizes

The hint at the end of [the variable-size test](scale.md) can be dropped for any **fixed number of size ranges**. For example, a table can have groups of orders $n$, $\sqrt n$ and $n^{1/5}$, each up to arbitrary powers of $\log n$. No row labels, group assignments or scales need be given. The number of groups can itself grow as a power of the logarithm.

## A statement on the supplied table

Use the dyadic orders, dephased binary row set $X$, polylogarithmic bound $P\ge2$ and charged work model of [the recovery theorem](intrinsic.md#a-test-on-one-set). Assume $\|1_X\|_{\mathcal A}\le P$. Suppose that at most $P$ affine spaces $W$ cover $X$, each satisfying $|X\cap W|\ge |W|/P$. For each $W$ assume
$$
                      h/P\le |W|\le h
$$
for some $h$ in an unknown list of at most $c$ powers of two at most $Pn$. Here $c$ is a fixed positive integer. One may allow the promises on the transpose instead.

Then an exact linear circuit of size $\widetilde O(n)$ is recoverable from scalar entries in deterministic $\widetilde O(n)$ work. This includes all setup. A sharp shared [HS signing](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and transforms for arbitrary real banks cost $\widetilde O(mn)$ including recovery. The exponents of logarithms can depend on $c$.

At a separating pivot the visible set $I$ has indicator norm at most $P^2$ by [injective observation](intrinsic.md#norm-under-an-injective-observation). The image of $W$ has size at most $h$, and contains at least $h/P^2$ points of $I$. This uses injectivity on $X$ only. Thus it suffices to find a visible cover of the kind used in the [test](scale.md#a-scale-free-test-of-a-prediction). The construction below uses only $I$, $P$ and $c$.

## Looking for a direction despite earlier deletions

Enumerate the $\operatorname{polylog} n$ possible decreasing lists $h_1,\ldots,h_j$ with $j\le c$. Pad the ambient coordinates with zeros so we can extend any image of a true region to an affine space of the corresponding exact size $h_i$. Call these extended spaces targets. Use every data point, including any incidental ones on a target. Write $\delta=1/(2P^2)$, so there are at least $2\delta h_i$ data points on each. Retain a list of directions and a marked coset for each. A direction represents **all** its cosets. Call a point active if it is outside a collection of previously deleted cosets $E_1,\ldots,E_b$. Initially every point is active and $b=0$.

At scale $h=h_i$, assume there are at most $2Ph$ active points. This is true at the first scale for a correct guess. For a target $W=w+U$ at this scale there are two cases.

1. If $\sum_l|I\cap W\cap E_l|\ge\delta h$, one of the deleted cosets meets $W$ in at least $\delta h/b$ points. Its direction $V$ is already listed, with $[U:U\cap V]\le b/\delta$. The **entire** target is therefore covered by that many cosets of a listed direction, including the parts we failed to delete.
2. Otherwise, the signed function on $W$
   $$
                    f=1_{I\cap W}-\sum_l 1_{I\cap W\cap E_l}
   $$
   has mean at least $\delta$, norm at most $(1+b)P^2$ by affine restriction, and $f\le1_{\rm active}$ pointwise. It may be negative. This avoids the cost of inclusion and exclusion in estimating the norm of the remaining points.

Use the [affine search](charts.md#two-smaller-restrictions) on just the active data at this scale, with $A=2P$, density $\delta$, and norm bound $(1+b)P^2$. Stop the root at its direction candidates (2). The second case still gives a direction $V$ of size at most $2Dh$ with
$$
                          [U:U\cap V]\le D,
$$
where $D$ is the root value from that construction, polynomial in $P$ alone. At dimensions zero and one use the zero direction with $D\ge2$.

To verify the change, average $f$ on the target fibers. The function of the fiber label still has norm at most $(1+b)P^2$. When a fraction at most $\delta/16$ of overloaded fibers is dropped, the lost signed sum divided by the original number of fibers is at most $\delta/16$, since the function is bounded above by one. Thus its average on the allowed labels remains at least $15\delta/16$. The same sampling argument finds a fiber with mean at least $\delta/2$. Its restriction satisfies the same pointwise domination and norm bound. At every recursive node the support needed for the counting and Fourier shrinking steps can be taken to be **all active data on the target**. Their density follows from the signed mean. Only the sampling step there needs the norm, and for that use the restricted signed function. This proves the index bound without any norm hypothesis on the active set.

For each new candidate direction retain it only if it has a coset containing at least $\delta h/D$ points of $I$, and mark one such coset. The guarantee in case 2 survives since $W$ meets at most $D$ cosets. Old directions and marks remain available.

## Delete enough for the next search

After this stage every target at scales $1,\ldots,i$ can be covered by at most
$$
                          L=\lceil D+ b/\delta\rceil
$$
cosets of one listed direction. Here the parameters are those **before** deleting more points. $D$ is a common upper bound over scales and $b$ only increases. Hence $PL$ cosets suffice to cover all data except at most $P h_{i+1}$ points. Use $h_{j+1}=0$ at the end.

While more than $2P h_{i+1}$ active points remain, greedily delete a coset of any listed direction containing the most active points. At least a $1/(2PL)$ fraction is removed each time. This costs at most $\lceil 2PL\ln(2n)\rceil+1$ deletions, each using sorting on the public labels. Abort the guessed list if this bound fails, or if the input cap of a stage fails. At the last scale every point has been deleted.

For every deleted coset take its affine span with the corresponding marked coset, then intersect with the original ambient space. The resulting region covers those data and has at least $\delta/(4D^2)$ density since the span has at most twice the direction size and contains the marked data. Use any successful list, checking coverage and density. No guessed association to a hidden target is needed for the projection test.

Since $c$ is fixed, $b$ stays polynomial in $P,\log(2n)$ by the displayed recurrence, including for aborted lists. At every scale all root parameters and the direction count are polylogarithmic. The [nonroot cost](charts.md#cost) is still bounded by $n^{1/2+o(1)}$, using the global $n$ in the estimate even at small scales. Thus the entire search takes $\widetilde O(n)$ work. The numerical caps use only the given bounds and public data. For the case of an unknown orientation use the same two trials and comparison as in [the large-region result](intrinsic.md#extending-just-the-visible-projection).

The [three-group example](scale.md#a-charged-case-with-groups-of-arbitrary-sizes) now requires no hint. With an unbounded number of well-separated scales, the deletion bound can multiply a polylogarithmic loss at every stage. The proof does not establish near-linear cost in that setting.
