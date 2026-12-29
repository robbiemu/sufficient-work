# Eight rows identify their labels in the order-128 Paley core

Suppose the border is marked and the dephased core is exactly
$$
 B_{rj}=+1 \quad\Longleftrightarrow\quad j-r\in Q,
 \qquad Q=\{x^2:x\in\mathbb F_p^\times\}.
$$
The word is known. Both core orders are hidden. A panel consists of distinct physical rows in a specified order, read across all $p$ core columns under one common permutation. There are no further sign changes or errors.

**Finite result for $p=127$ and $p=31$.** Any eight observed rows determine their ordered labels up to one map $r\mapsto ar+b$ with $a\in Q$. In fact the 56 integers
$$
 T(i,j,k)=\#\{\text{columns positive on all three rows }i,j,k\}
$$
for the triples of panel positions suffice. Even the full panel can be ambiguous at seven rows. This extends the [order-32 joint histogram check](../h-circulant/permuted-core.md#eight-rows-determine-the-observed-labels-at-order-32) and tests the [order-128 question](../../docs/hadamard-circulant.md#exact-next-step).

The triple counts use intersections between **all** triples of observed rows. One fixed triple and a separate extension histogram for each further row can lose essential information.

## A seven-row ambiguity

At $p=127$ compare
$$
 (0,1,8,19,107,25,94),\qquad (0,1,8,107,19,94,25).
$$
The first two entries force any common affine change to be the identity. Yet the two lists give exactly the same multiset of 127 column patterns. Matching equal patterns gives the required column permutation. The cheapest check is to form these patterns directly, recording $((j-r)\bmod 127\in Q)$ for each row and counting the resulting seven-bit tuples. The routine `fixtures` in [rigidity.py](rigidity.py) does this independently of the bit masks used for the search.

There is a small description of **every** ambiguous seven-row matching at this prime. Let $H=\{1,19,107\}$, the subgroup of order three. In the displayed example the row set is $\{0\}\cup H\cup 8H$. Fix zero and send $ch$ to $ch^{-1}$ for $c\in\{1,8\}$, $h\in H$. This reverses each three-cycle. A second example negates both lists. Negation is a nonsquare multiplier here, so the second histogram equality is checked separately. These two examples exhaust the cases up to independent allowed affine changes of the lists, simultaneous reordering of the matched positions and exchange of sides. The orbit check below establishes this finite classification.

The smaller statistic $T$ need not detect every incompatibility at seven. The lists $(0,1,2,47,77,108,119)$ and $(0,1,64,87,102,54,123)$ agree on all 35 triples. Positions $1,2,4,6$ together have eight common plus columns on the left and seven on the right, counting positions from one. No single column permutation matches the two panels.

## Why the search gives an upper bound

Simultaneously applying $x\mapsto ax+b$ to both axes preserves $B$ for $a\in Q$. Since $Q$ and $-Q$ partition the nonzero residues, each ordered pair of distinct row labels has a unique such normalization to $(0,1)$ or $(0,-1)$. For example, multiply the translated pair by the reciprocal of its difference if that reciprocal is square and by the negative reciprocal otherwise.

Fix the first two positions of two competing labelings and normalize each. If the normalized lists differ, some third position produces **distinct** standardized triples. Move it into third place on both sides. There are $2(p-2)$ standardized triples. Any eight-row ambiguity must extend an unordered pair of distinct standardized triples with equal $T$ by five further matched rows. This argument covers a difference in the normalized second position as well.

Every row is positive on $(p-1)/2$ columns and each pair on $(p-3)/4$, checked directly in the replay. Thus a triple's eight pattern counts follow by inclusion-exclusion from its $T$. For example, a prescribed pattern with two pluses has count $(p-3)/4-T$. No pair counts alone can distinguish labelings.

For each surviving pair of triples the search in `match` maintains a list of candidate pairs $(i,j)$ of unused labels. Each would preserve all triple counts if added to the current matching.

1. Initialize by grouping each side's unused labels by the three counts obtained with the three pairs in its starting triple. Join equal groups.
2. Try the candidate pairs in lexicographic order. After choosing $(i,j)$ retain only later pairs $(s,t)$ with $s\ne i$ and $t\ne j$. For each already matched $(x,y)$ require
   $$
   T(x,i,s)=T(y,j,t).
   $$
   These are exactly the new triple tests involving both additions. Recurse on the survivors. The left labels of the extra pairs increase strictly. Any compatible matching admits this order by simultaneously permuting its extra positions.
3. Along each branch also compare full joint histograms. Store corresponding column classes as bit sets. Adding $(i,j)$ splits each class into two. The two plus counts in corresponding classes must agree, and that suffices because the parent sizes agree. Once a split fails, no later refinement repairs it. The triple-only search still explores that branch.

The traversal has no depth cutoff. A single compatible fifth addition would refute the triple-count upper bound. A fifth addition also passing the joint splits would refute the full-panel upper bound.

## Counts and replay

From the checkout root, run `time python3 artifacts/h-paley/rigidity.py` with Python 3.10 or later. No external packages, input files or random seed are needed. One run took 3.88 seconds with Python 3.15.2 in a single process. This exhaustive finite check precomputes $p^3$ triple counts on $p$-bit masks of the known template. It never queries a hidden table. Reading $8p$ core signs supplies the statistic on eight physical rows. The proof search gives no near-linear bound for decoding as $p$ grows.

At $p=31$ there are 58 standardized triples and 1,653 unordered pairs. At $p=127$ there are 250 triples and 31,125 pairs. Depth counts extra pairs after the starting triple. The entries count matchings in the search order, so one ambiguous panel can appear under several choices of starting positions.

| Core size | Test | 0 | 1 | 2 | 3 | 4 | 5 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | Triples | 581 | 22,766 | 31,731 | 4,084 | 395 | 0 |
| 31 | Joint | 581 | 16,076 | 12,012 | 796 | 86 | 0 |
| 127 | Triples | 5,993 | 701,672 | 400,086 | 21,974 | 1,171 | 0 |
| 127 | Joint | 5,993 | 297,578 | 32,319 | 416 | 64 | 0 |

Before testing the new triples in step 2, the numbers of eligible continuations at depths two through five are $419436,32431,755,1$ at 31 and $40449090,211296,3239,71$ at 127. The zero terminal counts give the upper bound. The witnesses show sharpness. Grouping the starting pairs by their **maximum** attainable depth gives the following check.

| Core size | Test | 1 | 2 | 3 | 4 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 31 | Triples | 0 | 24 | 345 | 212 |
| 31 | Joint | 0 | 357 | 138 | 86 |
| 127 | Triples | 0 | 1,278 | 4,266 | 449 |
| 127 | Joint | 426 | 5,421 | 90 | 56 |

To check the classification, `orbit` chooses all $7\cdot6\cdot5$ ordered starting positions in each seven-row example. It normalizes both lists, omits equal starting triples, orders the two sides by their triples and sorts the extra pairs by left label. These operations remove exactly the stated equivalences for a chosen starting triple. At 127 the two examples yield disjoint sets of 32 matches each. Their union equals the entire set of 64 joint matches, checked as sets. At 31 the [earlier witness](../h-circulant/permuted-core.md#a-failure-with-both-orders-hidden) contributes 54 and a second seed in `fixtures` contributes 32.

## What single extensions miss

Fix a starting triple. For every other row record its plus counts in the eight starting classes. For each unordered pair of distinct standardized triples with identical histograms, sum the minimum multiplicities of each common extension type. This gives the exact number of further rows one can pair while matching each extension separately. Within each type any bijection of the smaller collection to a subset of the larger works. These bijections need not admit a common permutation of the columns.

| Core size | Unique maximizing standardized pair | Common types | Extra rows separately | Joint matches at depths 0 through 4 |
| ---: | --- | ---: | ---: | --- |
| 31 | $(0,1,6)$ and $(0,30,5)$ | 25 | 28 | 1, 34, 27, 4, 1 |
| 127 | $(0,1,20)$ and $(0,126,19)$ | 78 | 85 | 1, 115, 96, 10, 2 |

At 31 even all 28 remaining rows can match separately. The earlier pair $(0,1,3)$ and $(0,1,4)$ has overlap 16 and joint counts $1,30,23,5,1$, both checked as a regression. At 127 one joint witness for the maximizing pair appends $(7,22,38,88)$ and $(6,37,21,87)$ respectively.

The useful distinction is between fixing a triple forever and checking how new rows interact with each other. The latter needs only triple counts for these two primes. Whether small panels continue to suffice at larger orders, and how to label them with setup included, are separate questions. The eight rows do not specify the unseen row order and need not distinguish every column. For example, rows $0,\ldots,7$ at $127$ give the same pattern on columns $0,67$. This leaves [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open.
