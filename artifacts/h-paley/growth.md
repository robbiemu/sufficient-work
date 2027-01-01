# Why eight is plausible for triple counts

The full-panel thresholds at orders 32, 128 and 8192 are [8, 8 and 7](joint.md). Retaining only [triple counts](triples.md) gives **8, 8 and 8**. This note looks at a particular source of failure. It gives a dimension-independent count of the constraints and a probabilistic comparison. The probabilities refer to an auxiliary graph with independent edges. The tie graph defined below is deterministic.

## A swap and its ten equalities

Let $q\ge7$ be prime with $q\equiv3\bmod4$. Fix the two labels to be exchanged. Normalize them to $\{0,1\}$ using the [square-affine action](local-counts.md). On the $n=q-2$ other labels, put an edge between $i$ and $j$ when
$$
                         T(0,i,j)=T(1,i,j).
$$
Call this the **tie graph**. If $s\ge2$ other labels are kept fixed, the swap preserves all triple counts exactly when they form a clique. The triples using neither or both exchanged labels automatically agree. There are just $\binom s2$ remaining comparisons. A matching fixing the $s$ anchors and swapping the other two cannot be square-affine. Thus five fixed labels give a seven-row obstruction if ten comparisons hold. Six fixed labels would already give an eight-row obstruction.

We can calculate the density $\pi$ before enumerating any clique. Write $f_v$ for the number of unused $z$ with $T(0,1,z)=v$. Then the exact edge count is
$$
             E=\sum_v\binom{f_v}{2},\qquad \pi=E/\binom n2.
$$
Count ordered pairs of disjoint unordered pairs, the disputed labels and the two anchors, whose two triple counts agree. Fixing the disputed pair gives $E$ anchor pairs. Fixing the anchors gives $\sum_v\binom{f_v}{2}$ disputed pairs. Each number is independent of the fixed pair by the same affine action.

For primes $q\equiv3\bmod4$ the [first-list bound](decoder.md#a-uniform-bound-on-the-first-lists) gives $\pi\le(\max_v f_v-1)/(n-1)=\widetilde O(q^{-1/2})$. The character sum and Hasse bound there put the possible values of $v$ in an interval of length $O(\sqrt q)$. Cauchy–Schwarz gives $\sum f_v^2\ge n^2/O(\sqrt q)$ and hence $\pi=\Omega(q^{-1/2})$ for sufficiently large $q$. This density estimate needs no independence assumption.

## What independence would predict

Take a new random graph on the same vertices, including each edge independently with probability $\pi$. Its expected number of $s$-cliques is
$$
       \mu_s=\binom ns\pi^{\binom s2}
            =q^{s(5-s)/4+o(1)}\qquad(s\text{ fixed}).
$$
Five is the transition. For instance, if $\pi\sqrt q$ tends to a positive constant $c$, then $\mu_5\to c^{10}/120$. The expected count at six tends to zero, so the probability of even one six-clique tends to zero. Four-cliques occur with probability tending to one. To see this, divide the variance of their count by $\mu_4^2$. Two four-sets sharing fewer than two vertices use disjoint edges. For overlap $j=2,3,4$, the contribution is at most $O(n^{-j}\pi^{-\binom j2})=o(1)$. Apply the second moment bound.

Thus in this model the largest clique is four or five with probability tending to one. That gives a concrete reason a **constant** size could arise. The number of anchor sets grows like $q^s$, but each new anchor must pass a growing number of comparisons whose individual success probability is falling. Adding the two disputed labels and then one more row to rule out the swap puts the critical case at eight.

## Exact census versus the comparison

Here $q$ is the core size. Entries for four and five are exact counts followed by $\mu_s$ in parentheses. At the last two sizes we tested only the tie graph. This gives a lower bound on the triple-only threshold, with no claim of an upper bound for arbitrary matchings there.

| $q$ | $E$ | $\pi\sqrt q$ | Four fixed | Five fixed | Six fixed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 138 | 1.892 | 35 (36.63) | 0 (2.44) | 0 |
| 127 | 1,467 | 2.133 | 327 (445.82) | 5 (13.85) | 0 |
| 8191 | 840,873 | 2.270 | 47,344 (46,612.69) | 34 (30.20) | 0 |
| 131071 | 54,913,224 | 2.315 | 855,345 (839,518.94) | 36 (36.76) | 0 |
| 524287 | 447,743,406 | 2.359 | 3,813,935 (3,763,608.70) | 45 (44.45) | 0 |

For example at $131071$, rows $154,42074,50774,58120,95240$ are five fixed labels. Appending $0,1$ or $1,0$ gives identical triple counts. At $524287$ the independent comparison predicted $44.45$ five-cliques and about $1.43\cdot10^{-6}$ six-cliques from the edge count before the full census finished. One of the 45 surviving five-sets is $95,40310,176195,200135,317024$.

There are two distinct limits on this explanation.

* The actual comparisons share the same cyclic word. Its edge count alone cannot control its cliques. At $127$ the model overpredicts the number of five-cliques by nearly a factor of three.
* Even an exact bound on cliques would only exclude swaps of one pair with all other labels fixed. At $31$ no five-clique exists, yet [seven-row ambiguities](rigidity.md) do. At $8191$ [other matchings](triples.md) even preserve every four-way count. Conversely a triple-preserving swap need not preserve full patterns.

## From single swaps to simultaneous changes

There is a stronger consequence at $q=127,8191,131071,524287$. Consider five given anchors whose triple counts leave at least two unused labels tied. Normalize that disputed pair to $\{0,1\}$. The resulting five-set is in the census. Now send **each** of its ten anchor pairs to $\{0,1\}$, transforming the other three anchors with it. These images of the five-set are all different across the entire census. The [check](aligned.py) gives respectively 50, 340, 360 and 450 distinct images.

Consequently no five anchors can leave two different pairs tied. Otherwise normalize one fixed pair of the original anchors in the same way for both ties. Both would produce the same image. A census occurrence and its chosen pair also specify the transformed disputed labels uniquely, so distinct ties give distinct occurrences. In addition, every recorded tie fails a direct four-way plus count using three anchors and one disputed position.

This restricts an arbitrary competing labeling, even if it moves several positions. Undo any common square-affine change on one side. If five labels now agree, the full histogram permits **no** further disagreement. By triples alone, all disagreements must use the same pair, so at most two positions can move. On eight or more rows this leaves at least six positions fixed. No six-clique exists. Therefore any inequivalent match on eight rows by triples has **at most four** aligned labels in every such frame. This leaves open matchings with fewer aligned labels at the larger sizes.

### Four aligned positions at 131071

Here even **four** aligned positions are impossible in an inequivalent eight-row match by triples. Apply the same change of normalization to every four-clique, saving the unordered disputed pair as well. There are $6\cdot855345=5132070$ records. Each now consists of an anchor set containing $\{0,1\}$ and one unordered pair of unused labels tied on all six tests with these anchors. The correspondence is bijective. For the inverse, normalize that tied pair to $\{0,1\}$ and mark the image of the distinguished anchor pair.

The sorted records give at most two ties for any four anchors. In 1,542 normalized cases there are two, always disjoint. If exactly four positions agree, each of the four remaining positions must use a directed version of one of these ties. All four directed versions are therefore used, so the matching exchanges two disjoint pairs $x,y$ and $u,v$. For every fixed label $r$ this requires
$$
       T(r,x,u)=T(r,y,v),\qquad T(r,x,v)=T(r,y,u).
$$
For example, at anchors $0,1,65,12723$ the two ties are $(7461,110016)$ and $(16494,115871)$. At $r=0$ the first comparison gives 16367 versus 16469 and the second gives 16384 versus 16320. Each individual tie passes all six comparisons with pairs of anchors.

The replay tests both equalities at all four fixed labels. **Zero** of the 1,542 candidates survive. The earlier five-anchor argument excludes more than four aligned positions. This limits a possible eight-row failure to matches having at most three aligned positions under every allowed change of frame. It does not exclude these remaining matches.

## Replay

The [enumerator](cliques.cpp) stores the $q-2$ triple counts, scale factors and offsets. With a proposed next vertex $a$, the edge test against $b>a$ takes two lookups by [normalization](local-counts.md#enumeration). At each depth, keep only larger vertices joined to every earlier vertex. Thus every clique is counted exactly once in increasing order. No quadratic adjacency matrix is stored. The additional four-anchor test at 131071 sorts the 5,132,070 records in memory. The program checks the edge identity and each pair of a largest witness by direct intersections. The first three sizes agree with the separate search in [local_counts.cpp](local_counts.cpp).

~~~sh
out=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -pedantic artifacts/h-paley/cliques.cpp -o "$out/cliques"
"$out/cliques" 524287 > "$out/counts"
grep -E '^(core|cliques|witness|four anchors)' "$out/counts"
python3 -B artifacts/h-paley/aligned.py 524287 < "$out/counts"
~~~

With no argument the program stops at 8191. With `131071` it includes the next size. The largest run uses one CPU and can take several minutes. To compute the predictions from the edge counts alone use the following.

~~~python
from math import comb, sqrt
for q, e in [(31, 138), (127, 1467), (8191, 840873),
             (131071, 54913224), (524287, 447743406)]:
    n = q-2
    p = e/comb(n, 2)
    print(q, p*sqrt(q), [comb(n, s)*p**comb(s, 2) for s in (4, 5, 6)])
~~~
