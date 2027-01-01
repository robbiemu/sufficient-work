# Reuse exact six-mark marginals

Adopt [the marked prime promise and indexed exact-real model](border.md#statement). Take $k=7$ or $8$, $k\le q$. Assume the full histogram identifies **every** ordered panel of $k$ distinct finite rows up to square-affine symmetry. Adjoin the positive border for $K=k+1$ marks. Branch over the constant number of skew sign guesses, fixing entries out of the border positive. Use [signed square-determinant transport](border.md#changing-which-row-plays-infinity) throughout.

Write $C(r,s)$ for the maximum number of normalized assignments on $r$ specified positions passing the guessed signs and **all restored even moments of size at most $s$**, over guesses and position sets for one input. Each assignment is injective. Normalize any prescribed triple to $\infty,0,1$ in square order, keeping position names and transporting the tests by the guess. This gives a bijection when the normalizing triple changes. Even moments include those containing the marked positive row. Thus $C(r,r)$ tests the full histogram in the normalized frame with the temporary infinity treated as the positive row. For odd $r$ this equals $C(r,r-1)$.

The following work bounds include setup.
$$
 \begin{array}{c|l}
 k&\text{work}\\ \hline
 7&\widetilde O(q+C(6,4))\\
 8&\widetilde O(q+C(6,4)+C(7,6)+C(8,6)).
 \end{array}
$$
At seven rows the new term counts compatible **pairs** of extensions of four marks, retaining only those passing all 15 four-mark tests. It is bounded by the [five-row width through four](../joint-search/width.md) after changing frames. At eight rows $C(8,6)$ uses **all** 28 six-mark tests. Near-linearity is conditional on the sizes of the tables.

## Indexing a larger marginal

Suppose a table of $A$ normalized assignments on a fixed set $U$ of $r\ge4$ positions is available, and one position $z$ in $U$ is to be added to $M$ prefixes containing the other $r-1$ positions. Renormalize on three old positions using the restricted sign guess. The key consists of the normalized labels on all $r-1$ old positions. A value is the normalized label at $z$. Deduplicate any repeats. Each prefix specifies its key and the inverse transport back to its own frame. Reject prefixes inconsistent with the signs. This construction is independent of which mark currently plays infinity.

Use one [Chinese remainder selector](../joint-search/packed.md) $E_i$ per prefix. For each key sum the selectors of prefixes requesting it. Start a zero array on the projective line. For each key add its sum at every listed extension **once per table record**. Modulo its own prime power, each slot now sees precisely its requested indicator. Push by the inverse projectivity of that slot using affine maps and reciprocal as in the packed search. This costs $\widetilde O(q+M+A)$.

Apply a constant number of such restrictions together with sign and nonrepetition masks. Multiply indicators, count output labels by prefix, then rebuild with one slot per requested rank and use packed binary searches. The cost to emit $N$ labels is $\widetilde O(q+M+A+N)$. Before decoding, adding polynomially many terms increases the bit bound by only $O(\log q)$, and each transport uses $O(\log q)$ additions and selector multiplications along a path. The work estimate counts exact-real operations.

## Search

Build the [five-mark tables](border.md) in $\widetilde O(q)$, using at most $L^2$ trials per set with [first-list bound](../decoder.md#a-uniform-bound-on-the-first-lists) $L=\widetilde O(\sqrt q)$. Extend five to six in batches by testing all four-mark restrictions. Every result is counted in $C(6,4)$. Check the **full** six-mark histograms [in a batch](../batch.md) and retain the exact tables. Each comparison uses five finite rows after transporting one mark to infinity, with the restored all-positive column accounted for. Reject an impossible target histogram.

Next extend to seven with these tables, requiring every six-subset. Every result is exact since no larger even subset exists. Extend seven to eight, still using all six-subsets. Test the full histogram of the eight-mark results in a batch. For $k=8$ extend once more, requiring every exact eight-subset by the same indexing. Verify the full original data in physical order, returning the marked border to infinity and the first two physical positions to the square-affine convention. At each stage only constantly many position sets are needed.

For any $k-1$ fixed projective positions at most one extra label matches the full marginal on $k$ positions, even at a wrong prefix. Send a fixed mark to infinity. Two possibilities would give a swap on $k$ finite rows, fixing $k-2$ of them and contradicting full identification. This applies wherever the blank is, for any transported target. At $k=7$ the extensions to seven and then eight therefore emit at most one label per prefix. For the latter take a seven-subset containing the new label. At $k=8$ the last extension emits at most one label by an eight-subset. This proves both bounds. The true sign guess survives every restriction and the last verification rejects false solutions.

## A pair of scalar criteria

Let $B_4$ be the maximum [child-collision count](../joint-search/width.md) through order four on four finite anchors, and $B_5$ the analogous maximum for **full** histories on five anchors. Each maximum is over individual histories. Then
$$
 C(6,4)\le2L^2+B_4,\qquad C(7,6)\le C(6,4)+B_5,\qquad
 C(8,6)\le C(6,4)+3B_5 .
$$
For the first, change infinity, drop the sign guess and apply $M_5\le M_4+B_4$. For the second, each choice after the first at a six-position prefix pays for a collision on five finite anchors. For the third, bound the number of pairs of added positions by the sum of products of their list sizes over exact six-mark prefixes, dropping tests involving both new positions. Each sum of squared list sizes is bounded by $C(6,4)+3B_5$ by $n^2=n+2\binom n2$ and the preceding bound. Apply Cauchy–Schwarz.

Thus $B_4=\widetilde O(q)$ suffices at seven and $B_4+B_5=\widetilde O(q)$ at eight. No $B_3$ bound is needed. One may use $C(6,4)$ directly in place of $B_4$ at eight. For an alternative that keeps the sign guess when counting collisions see [positive levels](ratio-levels.md).

## Ownership on larger subsets

Let $E_5$ be the sum of five-mark table sizes in a single guess. Let $H_6$ have these assignments as vertices, retaining position names. Each six-mark assignment passing the four-mark tests is an edge incident to all six deletions. Similarly $H_7$ has **exact** six-mark assignments as vertices and exact seven-mark assignments as edges with all seven deletions. Use every set of the required size together. Let $b_j(v)$ count the edges at $v$ when it is removed in a minimum-degree ordering of $H_j$ and let $d_j$ be the maximum such load. Give each edge to its first removed vertex. Bounds below may take maxima over the guesses.

The six-mark search emits at most $E_5d_6$ entries. In an eight-mark assignment passing the six-subsets, the earliest six-subset in the $H_7$ order owns both seven-mark extensions. Their labels in the common frame determine the assignment. Consequently there are at most $\sum_v\binom{b_7(v)}2$ such eight-mark results and at most $\sum_v b_7(v)$ seven-mark results. For $k=8$ this gives the work bound
$$
 \widetilde O\left(q+C(6,4)+\sum_v b_7(v)^2\right)
     \ \subseteq\ \widetilde O\left(q+E_5d_6(1+d_7^2)\right).
$$
Likewise the earliest five-subset of each seven- or eight-mark assignment owns the two or three extensions in $H_6$. Another upper bound is $\widetilde O(q+E_5(d_6+d_6^3))$. Seven rows need only $\widetilde O(q+E_5d_6)$. The ordering is used solely to bound the tables.

The [induced incidence estimates](border.md) give $E_5=\widetilde O(q^{1-e})$, where $e=1/12$ using the cited preprint and $e=1/16$ using the older bound. Thus at seven it suffices that $d_6=\widetilde O(q^e)$. At eight it suffices that $d_6=\widetilde O(q^{e/3})$, or that $d_6(1+d_7^2)=\widetilde O(q^e)$. The counts concern six- and seven-mark configurations with **different** prescribed smaller histories at their deletions. High degree on a single five-mark history is allowed.

## Simultaneous separated cycles still apply

For $j=6,7$ use the [rooted witness](rooted.md) within each fixed set of $j$ positions, with all $\binom j2$ pairs of parts and all $j-2$ common marks in the frame. Take the logarithmic walk length $t$ and any earlier-set budget $M\ge j$. Require separation through level $N<q$ on the whole union, with $\Psi=\sum_{m\le N}\psi(m)$. First discard any $j$-edge failing internal separation. Charge it to the vertex deleting one mark in the first bad slot and outside the second. Given this vertex the second slot is fixed and the first varies, costing $O_j(\Psi)$ per vertex by the pole count. This step matters when a vertex itself has several slots.

Repeat rooted cycle deletions to stability. For two parts fix the normalized common $j-2$ positions. This divides the bipartite projection into disjoint graphs, since each part's vertex determines that common restriction. The possible extra labels on each side number at most $L$ by one four-mark test with three common marks. Each pair determines at most one edge. All common marks are in the earlier separated set at the recorded failure. Each bad event still depends on at most eight internal times, with the same $O(\Psi)$ options for a free label as in [the rooted argument](rooted.md). Apply its charging argument within each graph, grouping over all deletion times. Each vertex belongs to one graph for a given pair and position set. Together the discarded edges have an ownership of load $O_j(t^2(M+t)^7\Psi)$ per vertex. Fixed-size separated stars may also be required by the same single-vertex charge.

If the remaining subfamily has degeneracy $g_j$ on each set of $j$ positions, the original $d_j$ is $O_k(g_j+t^2(M+t)^7\Psi)$. Combine the auxiliary owners. In every induced subgraph the minimum degree is at most $j$ times the maximum load by averaging. At seven rows a sufficient six-mark test permits $M$ of order $q^{e/7}$ at level one, or $N$ of order $q^{e/2}$ with polylogarithmic $M$. At eight the $d_6$-only test uses exponents $e/21$ and $e/6$. Each of the 15 pairs of deletions can be required to extend any allowed earlier set in its common frame.

For a direct count, let $F_j$ denote the surviving family in $H_j$ and $A_j=t^2(M_j+t)^7\Psi_j$ for the separate budgets. Then $C(6,4)=O_k(E_5 A_6+|F_6|)$. At eight rows the seven- and eight-mark stages together cost, besides setup and the six-mark stage,
$$
     \widetilde O\left(C(6,4) A_7^2 + \sum_v\deg_{F_7}(v)^2\right).
$$
Indeed give remaining edges to any incident vertex and use [the load comparison](walks.md) with uniformity seven. At the first removal of degree at least $u$ the remaining vertex set $U$ has $u|U|\le7\sum_{v\in U}a_v$ for any auxiliary loads $a_v$. Terms with $a_v<u/14$ contribute less than half after multiplication by seven. Integrating $2u$ times the resulting tail bound gives $\sum b_7^2=O(\sum a_v^2)$. So $A_6=\widetilde O(q^e)$, polylogarithmic $A_7$, $\widetilde O(q)$ total surviving six-mark edges and $\widetilde O(q)$ summed squared seven-mark degrees suffice.

Finally at seven rows one may use the five-mark rooted family directly. The earliest four-subset owns both extensions of each compatible six-mark assignment. Its count is at most the sum of squared five-mark ownership loads. The same comparison now permits a discarded load $\widetilde O(q^{1/4})$, since there are $O_k(L)$ vertices. Thus the logarithmic-length tests of [rooted.md](rooted.md) may use level $\lfloor q^{1/8}\rfloor$ and any polylogarithmic earlier-set budget. After discarding low groups the remaining squared degrees are bounded as in [walks.md](walks.md) by the residual pair count $P_{2\mid h}$. The sufficient pair estimate is now $\widetilde O(q)$. At eight rows this also pays the six-mark stage, leaving the full $B_5$ or seven-mark cost above.

Run [levels.py](levels.py) for packed listing and repeated-key checks. None of these conditions proves uniform identification or the required size bounds. They concern initial label recovery before [deterministic completion](../completion.md).
