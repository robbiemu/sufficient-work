# Deterministic recovery from a labeled panel, even without singleton columns

The [order-128 experiment](rigidity.md) poses two problems. First label a few observed rows. Then turn those labels into the column order without reading a dense table. We solve the second problem under a checkable condition, even when every observed column pattern repeats.

## Exact input and guarantee

Let $T$ be the raw sign template of a Hadamard of order $d$ with marked positive border. The physical matrix has the same border and independent unknown permutations of its $q=d-1$ core rows and columns. A border that becomes positive after [dephasing](../h-circulant/permuted-core.md#the-promise) costs $2d-1$ initial probes. Use the [third draft's exact-real model and circuit theorem](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex). Include all work to construct the template circuit and assume it costs $\widetilde O(d)$. The known Paley word meets this hypothesis by cyclic convolution. There are no edits.

Assume $t=\operatorname{polylog}(d)$ distinct physical rows have been correctly labeled, allowing a common symmetry of the template. Read those rows. The column patterns partition the core into blocks $B$. We know the physical and template copies of each block by the pattern, even when positions **within** a block are unknown. For every unused template row $i$, form its vector of plus counts
$$
       \left(\#\{j\in B:T_{ij}=+1\}\right)_B. \tag{1}
$$
We call distinctness of these vectors **unique extension**. We can check this condition and, if it holds, recover a compatible pair of permutations in the chosen symmetry in deterministic $\widetilde O(d)$ total work and probes in addition to obtaining the initial labels. This gives the [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for an arbitrary bank in $\widetilde O(md)$ when the initial labels also cost $\widetilde O(d)$. Column labels alone suffice for the peak since row permutations preserve the maximum absolute coordinate.

For example, if for a fixed $k\ge4$ every ordered panel of $k$ distinct Paley rows identifies its labels up to square-affine symmetry, **any $k-2$ correctly labeled anchors suffice for (1) to be distinct**. Otherwise two unused rows $x,y$ have equal plus counts in each block. Their $(+,-)$ and $(-,+)$ column counts therefore agree within each block. Swapping the two row labels preserves the $k$-row histogram. The two fixed anchors force a common affine map to be the identity, a contradiction. Consequently a near-linear decoder of an arbitrary polylogarithmic identifying panel suffices without a separate hypothesis about singleton counts.

### A single circuit call labels any newly read row

Order the original blocks and give block $h$ the code $(d+1)^h$ starting at $h=0$. Compute all row codes simultaneously by applying $(T+\mathbf 1\mathbf 1^\top)/2$ to this column vector with zero on the border. These are radix encodings of (1), with no carry since each count is at most $d-1$. Form powers by successive multiplication. Sort the unused row codes by comparison and check for duplicates. Compute the code of any newly read row in physical order using the original blocks. An exact match locates its label. No digit extraction or lookup at a packed address is used. These integers can have $O(d\log d)$ bits.

### If many columns already split rows

A column whose pattern occurs once carries its template label. If this set of identified columns is nonempty and every pair of core rows differs on at least a fraction $\eta>0$ of these columns, the transposed [degree-two greedy split](../h-circulant/permuted-core.md#halving-collisions-without-knowing-the-correspondence) labels all rows with $O(\eta^{-1}\log d)$ whole-column reads. Indeed, over those known columns the average number of surviving row pairs is at most $1-\eta$ times the previous number. Evaluate all split scores on the template, filter to known columns and read one minimizing the score. Once all rows are labeled the one-sided method identifies the columns.

This includes the [finite checks](singletons.md). If there are $s$ singletons at $q=127$ and eight panel rows, the restricted distance is at least $\max(8,s-63)$ since a pair of rows agrees on only 63 core columns. Thus one may take $\eta=8/71$. At $q=31$ the analogous fraction is at least $10/25$. A constant fraction is sufficient. The next method works without it.

## Selecting a useful physical row when no column is labeled

Reading one arbitrary row costs $q$ and reveals its label by (1). We cannot directly request a particular template label. Instead we find **some** physical row that splits a substantial fraction of the outstanding column pairs. We test whole blocks on a short list of candidate rows. Large blocks cost more to read but allow a proportionally shorter list.

Let $P=\sum_B\binom{|B|}{2}$ over the **current** partition, refined after every new row. Stop if $P=0$. Group nonsingleton blocks by $b\le |B|<2b$ for dyadic $b\ge2$. Choose a scale whose blocks contain the largest number $W$ of unresolved pairs. Then $W\ge P/\lceil\log_2 d\rceil$. In what follows all blocks belong to this scale.

Write $n=|B|$, $W_B=\binom n2$, $S_{iB}=\sum_{j\in B}T_{ij}$ and let $f_{iB}$ be the fraction of pairs in this block agreeing at template row $i$. Counting the pairs in the two signs gives
$$
 f_{iB}=\frac12+\frac{S_{iB}^2-n}{2n(n-1)},\qquad
 f_i=\frac1W\sum_B W_B f_{iB}. \tag{2}
$$
Call a core row bad if $f_i\ge3/4$. Our choice must avoid all bad rows. A full read of the selected row then eliminates more than $W/4$ column pairs.

### A small set of tests catches every bad row

Let $L=\lceil\log_2 d\rceil$ and take $N=32L$. If no row is bad we can use any row. Otherwise start with weight one on each bad template row and zero elsewhere. Repeat the following $N$ times, allowing repeated blocks.

1. Find a block $B$ for which $\sum_i w_i f_{iB}\ge(3/4)\sum_iw_i$. This holds on average with probabilities $W_B/W$ by the definition of bad rows.
2. Append this block to the test list. Update $w_i$ to $w_i(1-f_{iB}/4)$.

Total weight at the end is at most $d(13/16)^N$. A bad row whose average on the test list were at most $5/8$ would have weight at least $(3/4)^{5N/8}$, by concavity of $\log(1-u/4)$ on $[0,1]$ and the chord between its endpoints. This is impossible since
$$
 \left(\frac{(13/16)^8}{(3/4)^5}\right)^4<\frac12,\qquad d\le 2^L .
$$

To find each block efficiently, for any subfamily $\mathcal U$ compute
$$
 \sum_{B\in\mathcal U} W_B f_{iB}=
 \tfrac14\sum_{B\in\mathcal U}\bigl(|B|^2-2|B|+S_{iB}^2\bigr)
$$
for all rows at once by a [degree-two block query](../h-circulant/balance.md). It uses the transposed template on Chinese remainder coefficients, sums the squared block totals and decodes the residues by the draft's product tree. Each residue represents an integer in $[0,d^2]$ for the sum of squares, before the explicit size corrections. This costs $\widetilde O(d)$, including encoding and decoding. One such query identifies the bad rows. To choose a block, bisect the family by number of blocks. Compute the weighted test in step 1 summed over each half with weights $W_B$. Keep a half where the inequality holds and repeat to a single block. This takes $O(L)$ queries per test. All row weights use exact rational operations.

### One of a few physical rows passes

Inspect the test blocks on the first $m_0=\min(q,\lceil4d/b\rceil)$ physical core rows. Each block costs less than $2b m_0=O(d)$ scalar reads, because we know its entire physical membership. We do not need to order the columns inside it. Average the measured fractions on each row, counting tests with multiplicity.

If $m_0=q$, the mean of $f_{iB}$ over the inspected rows is at most $1/2$ by orthogonality, since the positive border consumes one agreement per pair. Otherwise, for the set $I$ of inspected template labels, orthogonality of the full columns gives
$$
 \frac1{m_0}\sum_{i\in I} S_{iB}^2\le dn/m_0\le bn/4,\qquad
 \frac1{m_0}\sum_{i\in I} f_{iB}
 \le \frac12+\frac{b/4-1}{2(n-1)}\le\frac58 .
$$
The same mean bound holds on the whole test list. Choose the first inspected row whose measured average is at most $5/8$. The weight argument ensures that its true $f_i$ is below $3/4$. No previously read panel row can be chosen since it agrees everywhere within each current block.

### Finish

Read the chosen row completely and look up its code using the **original** blocks. Split the current physical and template blocks by the two corresponding rows. Each round reduces $P$ by a factor at most $1-1/(4L)$. Since $P<d^2$ initially, $O(L^2)$ rounds suffice. Each has $\widetilde O(d)$ work and $O(dL)$ physical reads, including partial tests. At zero, the matched blocks are singletons, giving the column order. To recover the remaining row order as well, use the transposed greedy split above with all columns available. Alternatively, use the recovered column permutation directly in the sign circuit.

## How many correct labels suffice?

For the [Paley template](rigidity.md), a much smaller search gives **sharp thresholds for (1)**. Suppose two unused labels have the same profile. Normalize the unordered pair to $\{0,1\}$ by a square-affine change on both axes. Let $X$ be the columns positive on row 0 and negative on row 1. Let $Y$ have the opposite signs. The two labels have the same profile exactly when the anchor pattern histograms on $X$ and $Y$ are equal.

As a first filter build a graph on the other row labels. Join $i,j$ when $T(0,i,j)=T(1,i,j)$ in the [triple-count notation](rigidity.md). Possible anchors have to form a clique, since each triple count is a sum of counts from (1). Conversely a clique is enough if using **only triples** with two anchors to label the extra row. Enumerate the cliques in increasing order. For the full test, refine the $X,Y$ patterns at each step and check equal counts in every child block. A mismatch cannot be repaired by further splits.

The [exact replay](profiles.py) counts sets of anchors for which rows 0 and 1 remain indistinguishable. Each list starts at zero anchors. No larger sets work.

| Core | Triple tests only | Full profile | First size guaranteeing full distinction |
| ---: | --- | --- | ---: |
| 7 | 1, 5, 6, 2 | 1, 5, 6, 2 | 4 |
| 11 | 1, 9, 18, 6 | 1, 9, 18, 6 | 4 |
| 31 | 1, 29, 138, 153, 35 | 1, 29, 138, 100, 6 | 5 |
| 127 | 1, 125, 1467, 2036, 327, 5 | 1, 125, 1467, 777 | 4 |

At $127$, the anchors $(2,8,68)$ fail the full test. Every four correct labels suffice. The triple tests need six anchors since $(8,29,73,92,117)$ still fails. This difference between **having four labels** and **finding the first labels** matters. Four unidentified rows are a weaker input.

## Finite checks

Run the following from the checkout root.

~~~sh
python3 -B artifacts/h-paley/profiles.py
python3 -B artifacts/h-paley/completion.py
~~~

In [the second replay](completion.py) the first four physical rows have labels $(0,1,2,3)$ at $q=127$. The other rows and all columns are shuffled independently with the specified pseudorandom generator. There is **no singleton**. All 16 blocks have sizes between 5 and 11. With only the first three anchors, rows 5 and 117 have equal codes. With four, the 123 unused labels have distinct codes.

At seed 0 the first scale is $b=8$, with 376 of the 468 pairs. Inspecting a test block on 64 rows finds physical row 4, which a complete read labels 112. The unresolved pairs fall to 220, then 119, 57, 23, 11, 1 and zero. Seed 1 exercises five distinct tests in one round. The replay caches scalar probes. It counts 2,726 and 4,054 different core entries respectively through column recovery, and 3,770 and 5,089 through both orders out of 16,129. Those counts include 508 initial reads and start with the four labels given. No border probes are needed for this already dephased input. The code checks the labels against the hidden permutations after recovery. Direct finite sums stand in for the block queries and circuit evaluations, so this checks the decisions and probe counts only.
