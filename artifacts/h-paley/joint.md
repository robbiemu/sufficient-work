# At order 8192 the threshold drops to seven

Keep the [same input and equivalence](rigidity.md). The core is dephased and the cyclic word is known. Both core permutations are hidden. At $q=8191$, **any seven observed rows read across the core identify their ordered labels up to square-affine symmetry**. Six rows may fail. Full joint counts are important here. [Seven rows can still be ambiguous by triples alone](local-counts.md#two-sharp-witnesses-at-8191).

## An explanation for a six-row failure

Whenever $5\mid q-1$, choose $h$ of order five. Its powers are squares. Take the rows $0,1,h,h^2,h^3,h^4$ and compare with $0,1,h^4,h^3,h^2,h$. No affine map fixing 0 and 1 can perform this reflection. Yet the same column patterns occur with the same multiplicities.

Indeed multiplying column indices by $h$ rotates the signs on the five nonzero rows and preserves the sign on row zero. Every five-bit word is a rotation of its reflection. To see this, complement if necessary so at most two bits are set. A reflection of the pentagon preserves any specified empty set, vertex or unordered pair. Two reflections compose to a rotation. Thus every pattern and its reflection have equal counts. This argument also works with the five nonzero rows multiplied by $-1$.

At $8191$ take $h=3002$. The five labels in order are $1,3002,1904,6681,4794$. A different obstruction swaps rows 0 and 1 while fixing $355,1761,4007,4772$. The two disputed rows have the same plus count in each of the 16 blocks on the fixed rows. In contrast, the [two three-cycle reflections at 127](reflections.md) fail at 8191.

## Joining on four rows

A candidate with seven or more positions must give a matching on each four-position subset. The [search](joint.cpp) uses this before testing any pair of extra positions. It groups many starting triples together and joins on four integers, avoiding an independent scan for each pair of starting triples.

Normalize the first two matched positions on each side so their unordered labels are $\{0,1\}$. This uses the unique square-affine map on each side with this property since $-1$ is a nonsquare. A nontrivial matching must disagree at one of these positions or at some other position, which we can make third. Simultaneously interchange the first two positions if necessary to put the left pair in increasing order. The start is
$$
   (0,1,a)\quad\longleftrightarrow\quad (e,1-e,b),\qquad e=0,1.
$$
By exchanging sides and, if needed, the first two positions again, take $a\le b$. Equality is allowed only for $e=1$, since identical starting triples have already been excluded. These transformations do not drop any inequivalent matching.

Write $T$ for a three-way plus count and $F$ for the analogous four-way count. Bucket $a,b$ by $T(0,1,a)=T(0,1,b)$. For each $a$ and each possible extra $z$ form
$$
       \big(T(0,1,z),T(0,a,z),T(1,a,z),F(0,1,a,z)\big).
$$
Match equal keys between the two sides, interchanging the middle entries on the right for $e=1$. With the starting bucket fixed, this is equivalent to equality of all sixteen pattern counts by inclusion-exclusion. Counts for subsets of size zero, one or two are fixed. To save work, $F$ is a bit count on just the $(q-3)/4$ columns positive at 0 and 1. The triple lookup uses the [same square normalization](local-counts.md#enumeration) on each indicated pair. The three shifted triple values lie in $[0,63]$ and $F<2048$ at the three sizes. The packed key fits in 29 bits. The code checks the triple ranges.

For one start, the resulting list consists of **all** compatible extra pairs. Use its order, breaking ties arbitrarily but keeping every element. Try each pair, then keep only later pairs with both labels unused. For each such pair check every new triple involving the last two additions. If these pass, compare the entire joint histogram by recursively splitting both column masks on each observed sign and comparing the final sizes. A valid extension must pass every check by projection. Conversely only exact matches recurse. Induction on the ordered sublist proves coverage. There is no depth cutoff.

## Counts and classification

These counts use the [ordered starting positions of the earlier search](rigidity.md#counts-and-replay). The columns give the total size of the matched panel. A root with $a<b$ has weight two. Before quotienting by simultaneous interchange of the first two positions there were two orientations, with different oriented starts even after exchanging sides. If $a=b$ only the crossed orientation is admitted. Interchanging the first two positions merely exchanges the two starting triples, so all associated extra assignments already occur by taking the left side to start at 0. These starts have weight one. Translations convert a start $1,0,b$ to $0,-1,b-1$ in the earlier convention.

| Core $q$ | 3 | 4 | 5 | 6 | 7 | 8 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 581 | 16,076 | 12,012 | 796 | 86 | 0 |
| 127 | 5,993 | 297,578 | 32,319 | 416 | 64 | 0 |
| 8191 | 3,371,681 | 212,355,086 | 2,805,585 | 1,152 | 0 | 0 |

At 8191 there are 694 unweighted six-row matches. The [classification](six.py) partitions these matches into classes under independent square-affine changes, simultaneous reordering of positions and exchange of sides. For each representative, try both sides and all ordered starting triples and normalize as above. Compare the resulting set against the emitted matches, with the three extra pairs sorted. This covers every representation since the first two positions determine each normalizing map.

Every class has a representative permuting a single set by one or two disjoint swaps. The replay checks the full column histograms of these representatives directly. It compares the normalized unordered row sets as well. All 22 classes have different underlying row sets up to the square-affine action. Normalizing all 15 pairs of a set yields each image containing $0,1$ as many times as the size of its stabilizer, by the unique map on each unordered pair.

| Swaps | Stabilizer size | Classes | Weighted matches per class |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 6 | 48 |
| 2 | 1 | 14 | 60 |
| 2 | 5 | 2 | 12 |

The last two classes are the pentagons above. Translate their mean to zero. The five other points are a coset of the fifth roots of unity and the product of a point and its partner is constant. Thus the reflection mechanism explains two classes. It misses the other twenty.

Among six-sets containing $0,1$ there are $20\cdot15+2\cdot3=306$ ambiguous ones out of $\binom{8189}{4}=187238000244751$. Every pair is equivalent, so double counting incidences with pairs gives the same fraction, about $1.63\cdot10^{-12}$, among uniformly chosen six-sets. Randomly sampling panels would be a poor way to test the worst case.

## Replay

Run from the repository root. Temporary file order can vary with the sort implementation. The counts and classes are checked independently of that order.

~~~sh
out=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -pedantic artifacts/h-paley/joint.cpp -o "$out/joint"
"$out/joint" 8191 six > "$out/results"
grep '^core ' "$out/results"
python3 -B artifacts/h-paley/six.py < "$out/results"
~~~

With no arguments the program checks 31 and 127. Use just `8191` to include the largest case without emitting the six-row matches. The computation certifies a finite identifiability result. It does not establish a growth rate, supply a uniform decoder or settle [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
