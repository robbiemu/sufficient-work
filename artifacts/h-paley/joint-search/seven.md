# Seven observed rows at order 131072

For the [marked Paley core](../../../docs/hadamard-paley.md) with prime $q=131071$, **any seven observed rows identify their ordered labels up to square-affine symmetry**. All common-plus counts through order four suffice. Six rows can fail even using every pattern. This is an exhaustive finite result. The enumeration below is separate from the decoder's work bound.

| Core | Full histogram | Through four | Triples alone |
|---:|---:|---:|---:|
| 31 | 8 | 8 | 8 |
| 127 | 8 | 8 | 8 |
| 8191 | 7 | 8 | 8 |
| 131071 | 7 | 7 | at least 8 |
| 524287 | at least 7 | at least 7 | at least 8 |

The earlier orders use the [full](../joint.md) and [triple](../triples.md) exhaustions. At 8191 two [seven-row classes](../inversion.md) survive all order-four tests and fail at order five. The [triple-only swap witnesses](../growth.md) for the two largest orders give lower bounds. The upper bound below stops at 131071.

## Why six fail

At $131071$ put $A=(404,24834,25187,90017)$. The two six-row panels $(A,0,1)$ and $(A,1,0)$ give identical full histograms. In each of the 16 cells defined by $A$, the plus counts for 0 and 1 agree. Subtracting their common double-positive count gives equal counts of $(+,-)$ and $(-,+)$. The four fixed labels rule out an affine explanation. See [all such ties](ties.md) and the [direct check](verify_ties.py). At $524287$ use $A=(42961,279905,288816,470739)$.

## Why seven suffice at 131071

Suppose two inequivalent assignments on the same seven positions pass all triple and quartic tests. Call positions aligned if one square-affine map on the right puts its labels equal to the left labels there.

### At least three aligned positions

Apply the aligning map. If at most two positions differ, a disagreement ties on at least five fixed positions. That contradicts $W_5=0$ in the [census](ties.md). This step uses the quartics.

Otherwise choose three aligned positions. Normalize their common set to $0,1,a$ by sending an unordered pair to $\{0,1\}$, choosing the orientation with square difference. Use the least possible third label. This leaves 43,691 representatives. Sort by the three triple counts involving a new label and two of these anchors. A move $x\to y$ must lie within one such fiber. Swapping sides if necessary, among at least three nontrivial moves two are increasing in the normalized numerical order.

The [aligned search](aligned3.cpp) lists all unordered pairs of increasing moves. Require injectivity on each side and check the three new triples using both moves. Try a sixth position, allowing any fixed label and either orientation of every tied pair, and check all new triples. This is necessary for any seven-row match of this kind.

| Core | Pairs tried | Five-position matches | Sixth fixed | Sixth increasing | Sixth decreasing |
|---:|---:|---:|---:|---:|---:|
| 31 | 1417 | 74 | 6 | 3 | 9 |
| 127 | 51457 | 403 | 3 | 3 | 12 |
| 8191 | 384283020 | 6547 | 0 | 0 | 1 |
| 131071 | 110632748796 | 29960 | 0 | 0 | 0 |

At 8191 the sixth position can survive, for example $(0,1,3346,5243,4602,6347)$ against $(0,1,3346,7366,5347,1025)$. The exhaustion therefore uses the size-specific zero in the last row. Only triples were needed for the increasing-move test.

### No three positions align

The [second search](panels.cpp) adapts the [earlier four-position join](../joint.md#joining-on-four-rows). Choose an observed triple whose $T$ has smallest frequency among the $q-2$ normalized third labels, breaking ties by smaller $T$. Both sides agree on all 35 values and hence permit this same choice.

Normalize the two unordered root triples independently to $0,1,a$ and $0,1,b$ with minimal third labels. Interchange sides so $a\le b$. Try every correspondence of the three positions. A correspondence sending $0,1,a$ to $x,y,z$ is aligned precisely when $y-x$ is a square and $(z-x)/(y-x)=a$. Discard those cases. An alternative with no aligned triple must remain among the others.

For each root in the bucket and possible extra label, require that none of the three new counts precedes the chosen root count. Group by the sorted triple of counts opposite the three root positions and by the signed fourth moment. Keep the sorting permutation and allow every correspondence consistent with equal entries. In particular equal roots still require both directions and self-matches for nonidentity correspondences. Within each root correspondence, extend by increasing record index. Check injectivity on both sides. When adding a pair of extra positions test the new triples with one older row and the new quartics with two older rows. The recursion retains an extension only if all its tests with earlier positions have passed. Consequently every seven-row candidate in this branch is covered, though other cases can be counted more than once.

| Core | Records before join | Admitted moves | Pairs tried | Five | Six | Seven | Full seven |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 113 | 1633 | 19323 | 951 | 57 | 3 | 3 |
| 127 | 1882 | 21928 | 436220 | 2523 | 91 | 13 | 13 |
| 8191 | 5803342 | 9911308 | 259060601 | 120478 | 80 | 4 | 0 |
| 131071 | 1444993072 | 657936390 | 30533007425 | 1995277 | 49 | 0 | 0 |

At 131071 no seven survives in either branch. At 8191 one must still compare the full histograms in the second branch. An [independent computation](verification.md) used different representatives and a different fourth-moment formula. It agreed on every one of the 182 large-core bucket subtotals used for comparison.

The present argument gives no upper bound for seven rows at 524287. In particular the [single-panel replay](sign.md) there is not an exhaustion.
