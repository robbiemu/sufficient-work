# Eight rows suffice by triple counts at order 8192

At $q=8191$, the 56 common-plus counts on triples of any eight distinct core rows determine their ordered row labels up to one square-affine map. This is sharp. In the [marked, dephased Paley core](rigidity.md), the template is known and both orders are hidden. Write $T(i,j,k)$ for the number of columns positive at all three specified rows. Each count is taken across all $q$ core columns under the same permutation. There are no errors or extra sign changes.

To see the failure at seven, fix $144,3381,6565,7145,7961$ and exchange $0,1$. Triples with both exchanged rows are unchanged as sets. Triples with just one agree by the [five-anchor tie](local-counts.md#two-sharp-witnesses-at-8191). Fixing even two anchors forces an affine map to be the identity. The [full panel](joint.md) distinguishes the labels at seven, so retaining only triples costs one row in the worst case.

## Start at a disagreement of minimum rank

For rows $i,j,k$ with distinct labels, let $N(i,j,k)$ be the image of $k$ under the unique square-affine map sending $\{i,j\}$ to $\{0,1\}$. With $d=j-i$, put $u=(k-i)/d$. If $d$ is square the image is $u$ and the first two images are $(0,1)$. Otherwise it is $1-u$ and the first two images are $(1,0)$, since $-1$ is nonsquare. The ordered triple is thus specified up to equivalence by $N$ and one orientation bit. In particular $T(i,j,k)=T(0,1,N(i,j,k))$ by simultaneously transforming rows and columns.

For the **unordered** triple use the minimum of $N$ over its three choices of pair. Call this its rank. The choice of order within each pair is immaterial. Write
$$
 R(z)=\min\{z,N(0,z,1),N(1,z,0)\}.
$$
Then the rank of $\{i,j,k\}$ is $R(N(i,j,k))$.

In a matching of two panels, call a triple a disagreement if no square-affine map sends its three labels to the corresponding labels on the other side. Every inequivalent matching has a disagreement. Otherwise the unique map on the first two labels would work for every other position. Among disagreements take the smallest rank **on either side**. Exchange the sides if needed to put this rank $a$ on the left. Order the three positions to attain the minimum there and normalize both pairs. The starting triples must have the form
$$
  (0,1,a)\longleftrightarrow(e,1-e,b),\qquad
  e\in\{0,1\},\quad R(a)=a\le R(b),\quad e=1\text{ or }a\ne b.
$$
Ties are kept. Any later triple of rank below $a$ on either side has to match as an ordered triple, including its orientation bit. Rejecting all smaller ranks outright could lose a valid matching.

## Enumerate extensions

The [C++17 replay](triples.cpp) groups $a,b$ by the common value $T(0,1,a)=T(0,1,b)$. It indexes every $(b,w)$ with $w$ unused by
$$
   (T(0,1,w),T(0,b,w),T(1,b,w)).
$$
For each unused left label $z$ look up the corresponding key with $a,z$ in place of $b,w$, exchanging the last two coordinates for $e=1$. The three counts are shifted by the common minimum and checked to fit six bits each. Check the rank rule on all three new triples before accepting an extra pair $(z,w)$.

Each surviving pair extends the starting triples on its own. Try each pair in list order. Keep only later pairs with both labels still unused, checking every triple formed by the two additions and one previously matched position. Enforce both the count equality and the rank rule. These are exactly the new triples needed to preserve the list invariant. Recurse on the survivors without a depth limit. Any valid set of additions can be taken in list order. With the choice of starting triple above this proves coverage.

| Core $q$ | 3 rows | 4 | 5 | 6 | 7 | 8 | Pair tests |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 133 | 1,622 | 1,526 | 176 | 17 | 0 | 24,669 |
| 127 | 1,107 | 34,597 | 10,356 | 575 | 38 | 0 | 1,264,377 |
| 8191 | 569,167 | 153,748,611 | 2,114,822 | 48,141 | 66 | 0 | 47,433,684,107 |

Entries count search nodes, with repeated representations possible. The rank rule gives fewer nodes than the [earlier search](rigidity.md#counts-and-replay) on the smaller cores. Pair tests include every comparison of two choices in a list at every depth, even those with repeated labels.

## What the seven-row matches look like

For each retained seven-row match at 8191, try both directions of the matching. Normalize each of the 21 unordered left pairs to $\{0,1\}$, sort by the transformed left labels, and keep **all** ways to attain the lexicographically first left list. Normalize the corresponding right pair to $\{0,1\}$ and carry the right labels along with the sorting. Every change producing the canonical left list is included, since the preimage of $\{0,1\}$ determines the map. With those positions fixed, normalizing the right list removes exactly its square-affine freedom.

There are 42 distinct canonical left lists. **Each has exactly one competing ordered list** after these normalizations. Thus a given vector of triples admits at most two labelings up to square-affine change. Any two competitors to the same labeling would both appear with the same canonical left ordering.

| How the lists match | Left lists | Images containing $0,1$ per left set | All four-way counts agree |
| --- | ---: | ---: | :---: |
| One swap | 34 | 21 | No |
| Three disjoint swaps | 4 | 21 | No |
| Three disjoint swaps | 2 | 7 | Yes |
| Inequivalent underlying sets | 2 | 21 | No |

To align the sets, normalize each possible right pair and test equality of the resulting set with the left one. Whenever possible, the induced permutation is an involution with the stated number of swaps. In the last row the two directions count separately. Consequently there are $34+6+1=41$ matching classes up to independent square-affine maps, simultaneous reordering and exchange of sides.

The 34 single swaps are exactly the [five-anchor ties](local-counts.md#enumeration). Normalize the swapped pair to $\{0,1\}$. The five fixed points must form a clique in the tie graph, and conversely each clique gives such a swap. For these sets the 21 pair images are distinct, so there is just one way to align the sets. The swapped pair then has a unique allowed normalization.

## One adaptive count or seven fixed counts

Suppose all triple counts are given on seven rows. A supplemental query returns the number of columns positive at **every** position of one chosen subset of these seven. The cost measures retained statistics. Computing one may read many scalar signs. Counts on singletons and pairs are constant by square-affine transitivity, so only sizes four to seven can help. The replay checks that every competing pair differs on some five-way count. Thus after enumerating the candidates by triple counts alone we can choose one such subset and distinguish them by **one** query. Zero can fail.

Even all four-way counts together can fail. Let
$$
 A=(1,90,8100),\qquad B=(5977,4890,5515).
$$
Compare $(0,A,B)$ and $(0,B,A)$. Multiplication by $90$ rotates $A$ and rotates $B$ in the opposite direction. Here the matching exchanges the cycles. The [earlier reflection test](reflections.md) fixes each cycle as a set. No affine map can fix zero and exchange $1,5977$, since $5977^2\ne 1$ in the field. Every triple and four-way count agrees. On the first five nonzero positions the counts are 262 and 260.

If the subsets must be fixed **before** seeing any counts, seven supplemental queries are necessary and sufficient. Take all seven cyclic intervals of length five in the order of the positions. For each competing pair form the set of subsets on which its counts differ. Try every permutation of the seven positions. The cyclic intervals meet every resulting set. For the converse, even the cases agreeing on all six- and seven-way counts give 1,078 distinct sets of distinguishing subsets. No six queries meet them all. The replay branches on every possible query in the first unmet set and removes every set it meets. A successful list must include such a query and may put it first.

### A short lower bound from three matches

The lower bound of seven fixed queries needs just three witnesses. Number positions 0 through 6. Write each supplementary query by the positions it **omits**. For the pairs below, direct intersections in [the replay](seven.py) give exactly these distinguishing omissions.

1. Compare $(0,3,163,270,1549,6479,7918)$ with $(0,163,3,1549,270,7918,6479)$. Only pairs $\{0,j\}$ distinguish.
2. On $(0,1,3398,4056,4199,5353,7674)$ exchange the first two labels. Omissions must be pairs or triples containing exactly one of positions 0 and 1. For each $i=0,1$, all such sets distinguish except $\{i,3\}$ and $\{i,2,5\}$.
3. On $(0,1,1933,5797,5926,6951,8098)$ make the same exchange. The exceptions are $\{i,5\}$ and $\{i,3,5\}$.

These are inequivalent ordered labelings. The first swap $3\leftrightarrow163$ cannot be a scaling fixing zero, and the last two examples each fix five distinct labels. Every simultaneous permutation of the positions is allowed.

Suppose at most six supplementary queries suffice. Draw a graph on the seven positions using the omitted pairs as edges. Example 1 forces minimum degree one, hence at least four edges. Call two vertices deficient when together they have at most one distinct neighbor outside the pair. **Every deficient pair must be separated by at least two omitted triples**, where separation means containing exactly one vertex of the pair. Otherwise put the two disputed positions of example 2 or 3 there. Map the exceptional neighbor to the sole external neighbor if present, and the exceptional pair of other positions to the two remaining vertices of the sole separating triple if present. The two examples cover both possibilities for whether this neighbor belongs to that pair. All the queries would then fail.

With four edges the graph is a path on three vertices and two isolated edges, by the degree sum. Each pair on the path is deficient. Both remaining triples would each have to separate all three pairs on the path, impossible for one partition into two parts. With five or six edges, a disconnected graph has a component of size two or three and thus a deficient pair. A connected graph has exactly six edges and is a tree. If a leaf has a neighbor of degree at most two, they form a deficient pair. Otherwise two leaves share a neighbor since a tree has more leaves than vertices of degree at least three. Again a deficient pair exists, and at most one triple remains. This proves the lower bound.

## Replay

From the checkout root run the following with C++17 and Python 3.10 or later. The C++ program checks the node counts and pair tests. With no arguments it runs the two smaller cases. The optional seven-row output allows the [Python classification](seven.py) to recompute intersections directly from square membership, using the [normalization helper](six.py) only for equivalences. There is no random input.

~~~sh
out=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -pedantic artifacts/h-paley/triples.cpp -o "$out/triples"
"$out/triples" 8191 seven > "$out/results"
grep '^core ' "$out/results"
python3 -B artifacts/h-paley/seven.py < "$out/results"
~~~

These finite identification and query bounds leave open the cost of finding the first labels uniformly as $q$ grows, and the question of [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
