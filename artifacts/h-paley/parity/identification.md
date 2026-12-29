# Seven observed rows at order 524288

We use the [marked prime Paley template](../../../docs/hadamard-paley.md#what-we-know-and-what-we-read) with $q=524287$. The order of the rows is part of the input and the column order is hidden. A row is positive at a finite column when the difference column minus row is a nonzero square. The known all-positive column may be dropped throughout. Equivalence on ordered row labels means applying one translation and one nonzero square multiplier to the labels. These transformations permute the columns, so the ambiguity they introduce cannot be resolved by any histogram.

**Finite result.** Seven distinct finite core rows suffice to identify every such ordered list. It is enough to know common-positive counts through order four. Six can fail with all 64 pattern counts. Triple counts alone can fail on seven rows. Counting the marked border as one of the seven would preserve the six-row ambiguity. This extends the [order 131072 computation](../joint-search/seven.md). The enumeration cost here is separate from the search on a single input.

## Smallest obstructions needed

With $A=(42961,279905,288816,470739)$ the panels $(A,0,1)$ and $(A,1,0)$ have identical histograms. Within every cell of $A$ the two extra rows have equal plus counts. Removing their common pluses gives equal counts of $(+,-)$ and $(-,+)$. For triples alone use $A=(95,40310,176195,200135,317024)$ on seven rows. Here it suffices to compare the two extra rows on the ten pairs of anchors. In both examples two fixed positions already force an affine map to be the identity. The [direct replay](certificate.py) checks the full six-row statement on each of the 12 previously recorded four-sets and the seven-row triple obstruction.

## Which cases must be ruled out?

Suppose two inequivalent ordered panels of seven agree through order four. For a quartet we compare its four triple counts $T$ and its fourth signed product sum $G$. This is equivalent to comparing intersections through order four by expansion, since the singleton and pair counts are constant. Call a triple aligned when one square-affine map makes its labels agree in their three designated positions.

### Some triple aligns

Apply the aligning map. With at most two discrepancies there would be a disputed pair that ties on at least five fixed labels. Normalize that disputed pair to $\{0,1\}$. Every four-subset of those five labels is among the [previously enumerated four-sets](../joint-search/ties.md). Any two of the five four-subsets would have three common elements. The largest overlap in the actual list of twelve is one.

Otherwise fix an aligned triple and normalize it to $0,1,a$, taking the least possible third label. Indeed there are three choices of which pair to normalize. In each pair exactly one order has square difference. A move $x\to y$ must tie on all three triples and the quartet with these anchors. Among at least three nonidentity moves at least two are increasing after a possible exchange of the panels. [The aligned search](aligned.cpp) forms these lists with the [shared tables](panel.hpp). It takes every unordered pair of increasing moves on a representative, checks injectivity separately on each side and compares all new triples and quartets. Crossed labels are permitted. It tries a sixth position, either fixed or moving in either direction, with the same tests.

| $q$ | Representatives | Increasing moves | Pairs tried | Five positions | Sixth fixed | Sixth increasing | Sixth decreasing |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 11 | 112 | 657 | 27 | 6 | 3 | 5 |
| 127 | 43 | 809 | 8177 | 46 | 0 | 0 | 4 |
| 8191 | 2731 | 94451 | 1712860 | 262 | 0 | 0 | 0 |
| 131071 | 43691 | 1656551 | 32814267 | 966 | 0 | 0 | 0 |
| 524287 | 174763 | 7094534 | 150124302 | 2109 | 0 | 0 | 0 |

At 127 the moves $19\to107,25\to94$ at $a=8$ admit their two reverses and yield an actual seven-position ambiguity. At 524287 there is no sixth extension of the specified type. The weighted count of moves over **all** $q-2$ normalized third labels is 21,283,398, three times the number of tied triangles in the other normalization. One can normalize any of the three anchor pairs in place of the disputed pair.

### No triple aligns

Choose a triple having the rarest value of $T$ among all 35, breaking ties by smaller value. Rarity means frequency in the $q-2$ values $T(0,1,a)$, with multiplicity. The choice can be made identically on both panels. Normalize these starting triples independently, reorder positions together and exchange panels if needed to have representative indices $i\le j$. Keep each of the six correspondences except those aligned. A correspondence $0,1,a\mapsto x,y,z$ aligns exactly when $y-x$ is a square and $z=x+a(y-x)$. For equal representatives the nonaligned correspondences must still be tried.

For each representative list all candidate fourth labels. Reject a label if any new $T$ precedes the chosen value in rarity order. Join records with equal sorted triples of new counts and equal fourth moment. Keep exactly the root correspondences making the three counts agree **position by position**, including all permutations of equal entries. This gives one list of moves for every retained root correspondence. Within a list, look for four moves whose labels on each side are distinct and which give all remaining triples and quartets. A match in the unaligned case necessarily appears here. Redundant counts are possible, since the initial choice need not be unique.

* [The primary implementation](seven.cpp) uses least representatives and the signed moment. It ranks three sorted zero-based colors $a\le b\le c$ by $a+\binom{b+1}2+\binom{c+2}3$, retaining the sorting permutation separately. On equal representatives it handles self-pairs of extension records too. It recursively chooses a move and filters its successors by all tests involving both moves and the current prefix. Upon adding any position, the tests with only one new move were already done. Thus this checks every required comparison.
* [The second implementation](check.cpp) chooses the greatest representatives. It builds the triple table directly from bit intersections and the signed cubic product, with a separate diagonal correction. It uses multiplicative coordinates, a different fourth-moment formula and the actual fourth common-plus count as part of the key. It retains full triple colors after a preliminary byte comparison. A graph on moves records the five-position matches. Its triangles are checked for every remaining triple and quartet on six positions. Four compatible triangles on the same four moves just need the last quartet of new moves. A zero seven-position count is therefore decisive without evaluating a full histogram at that size.

| $q$ | Records | Admitted moves | Move pairs | Five | Six | Seven | Full seven |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 113 | 1633 | 19323 | 951 | 57 | 3 | 3 |
| 127 | 1882 | 21928 | 436220 | 2523 | 91 | 13 | 13 |
| 8191 | 5803342 | 9911308 | 259060601 | 120478 | 80 | 4 | 0 |
| 131071 | 1444993072 | 657936390 | 30533007425 | 1995277 | 49 | 0 | 0 |
| 524287 | 23011632135 | 5687436668 | 407399863507 | 8457792 | 61 | 0 | 0 |

As a partial match at 524287, the lists $(0,1,164193,143908,6871)$ and $(164193,1,0,6871,143908)$ agree even on the full five-row histogram, with no aligned triple. The [direct test](certificate.py) checks this example from the bucket at 65641.

At 8191 the seven-position candidates illustrate why the two rightmost columns must be distinguished. The zero in the penultimate column at 524287 disposes of the second branch.

## How the runs are checked

Each row of [the large run log](buckets.txt) before the total gives $q$, initial $T$, number of representatives, records, pairs, and cumulative counts of pairs, five, six, seven and full matches. Across 363 values of $T$ the representative counts sum to 174763. The fourth-position total counts admitted moves after the unaligned filter. At the split between logs the [comparison script](certificate.py) differences the five cumulative columns before comparing buckets. It also checks the entire totals including the admitted moves. The saved log is a comparison trace. Certifying completeness by computation requires running the enumeration.

### Counter sizes

For one normalized triple let $h(v)$ count all extensions by their three ordered triple values and $G$. Its number $m$ of increasing moves is $\sum_v\binom{h(v)}2$. The aligned pass gives $\binom m2\le150124302$ so $m\le17328$. The aligned totals are safe in 64 bits since the unweighted sum of $m$ is bounded by $3\cdot7094466$ via the [independent triangle count](../joint-search/ties.md), and there are only 2109 five-position matches to extend.

Thus $\sum_v h(v)^2=q-3+2m\le558940$. For **any** correspondence the number of moves before the rarity test is an inner product of two such vectors, with one set of coordinates permuted. Cauchy–Schwarz bounds it by 558940. Changing representatives preserves the norm. In particular an output pile of the independent implementation holds at most $4096\cdot558940<2^{32}$ records. An input pile holds at most $1292(q-3)$. For any one bucket the pair count is at most $3\cdot1292^2\cdot558940^2<2^{64}$. Its observed maximum over the run is 2652586374.

A primary row of at most $6\cdot1292$ move counts $m_i$ has sum at most $6420684$ by Cauchy–Schwarz on $(m_i-1)_+$, since $\sum_i(m_i-1)_+^2\le2\sum_i\binom{m_i}2$. Thus the chunk sizes and offsets fit signed 32-bit integers. Each individual count is at most 72837 by the same pair bound. The total counts of partial extensions also fit 64 bits. At each level the preceding total times 72837 is an upper bound, starting at the sum of the 363 pair counts. The replay checks these margins. Neither the arithmetic of the search nor its completeness has been formalized in Lean.
