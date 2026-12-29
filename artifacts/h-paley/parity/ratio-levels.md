# A sufficient test on pairs in a single triple list

Use [the marked prime promise](border.md#statement), signed projective frames and full identification of every ordered panel at $k=7$ or $8$. Write $W$ for the restored even moments. For one integer $t$ at a time use
$$
    A_t=\{x\ne0,1:\chi(x)=\chi(x-1)=1,\quad W(\infty,0,1,x)=t\}.
$$
In the existing lookup this is $8I(x)+7-q=t$ with both signs positive. Each list has size at most [the first-list bound](../decoder.md#a-uniform-bound-on-the-first-lists) $L=\widetilde O(\sqrt q)$. On ordered pairs $x,x'\in A_t$ with $\chi(x'-x)=1$ form a tripartite hypergraph with one edge per pair, incident to one vertex in each part,
$$
     \lambda=x'/x,\qquad \mu=(x'-1)/(x-1),\qquad \nu=\mu/\lambda.
$$
Any two coordinates determine the pair. For instance $x=(\mu-1)/(\mu-\lambda)$. Every coordinate $r$ has $\chi(r)=\chi(r-1)=1$. For the third use $\nu-1=(x'-x)/(x'(x-1))$. No other intersection counts enter the definition.

Assign pairs to incident vertices with capacity $D\ge1$ at each vertex. Write $R$ for an upper bound on the unassigned pairs per list. One method repeatedly takes a vertex of degree at most $D$, assigning its remaining pairs to it and deleting them. Any assignment meeting the following bounds suffices for near-linear decoding.
$$
    D=\operatorname{polylog}q,\qquad
    R=\begin{cases}
       \widetilde O(q^{1/2}) & k=7,\\
       \widetilde O(q^{2/5}) & k=8.
    \end{cases}
$$
In particular polylogarithmic degeneracy on these lists alone suffices. One may use only the $t$ values arising from the input's four-mark moments, with both signs. There are constantly many, so building and peeling their graphs costs $\widetilde O(q)$ by the first-list bound. The decoder need not run these tests. No uniform bound on $D$ or $R$ is asserted.

## The collision being counted

Fix a sign guess and a history on $s+1$ finite labels through order four, with $s=4$ or $5$. Add the border as a mark. Normalize two of the $s$ finite anchors to $0,1$ in square order. As in [the width argument](../joint-search/width.md), let $B_s$ count unordered pairs of distinct children $z,w$ of one common prefix on the $s$ anchors, summed over prefixes at this **one** history and sign guess. The same bound applies to stronger tests.

There are $n=s+1$ common marks including the border. With the border at infinity the skew signs satisfy $T_{iz}=T_{iw}$ at every common mark $i$. Order the two children by $T_{zw}=1$. Each collision specifies an ordered projective configuration up to square-determinant transport. Conversely each such configuration determines at most one collision by returning the border and two prescribed anchors to their original normalization. Thus we can count configurations modulo this transport, retaining position names.

The orientation $\epsilon(i,j,h)=T_{ij}T_{ih}T_{jh}$ is invariant under this transport. Orient the tournament on common marks by $i\to j$ when $\epsilon(i,j,z)=1$. This equals $\epsilon(i,j,w)$ and the tournament is fixed by the sign guess. Sending $z$ to infinity makes it the tournament of the finite common marks. Every four of these have a transitive triple since some vertex has at least two outgoing neighbors.

## Why just the positive class suffices

Take $i\to j\to l$ with $i\to l$. Then $\epsilon(i,j,l)=\epsilon(i,j,z)\epsilon(i,l,z)\epsilon(j,l,z)=1$. Send $i,j,l$ to $\infty,0,1$ by the unique projectivity, which has square determinant. The images $x,x'$ of $z,w$ lie in one common $A_t$. Their signs to 0 and 1 are positive by the orientations with $i$, and $T_{xx'}=\epsilon(i,z,w)=1$. Their four-mark product sums agree after transport since $z,w$ had the same prescribed moment and $T_{iz}=T_{iw}$ gives the same switch sign on those positions. The transported $t$ is fixed by the history and guess. We make no demand at a cyclic triple.

Let $F_{abc}$ normalize $a,b,c$ to $\infty,0,1$. In the displayed frame
$$
     \lambda=F_{ijz}(w),\qquad \mu=F_{ilz}(w),\qquad \nu=F_{jlz}(w).
$$
Knowing the two disputed points and the indicated two common marks fixes the ratio independently of the third common mark. Conversely those four points and an assigned edge force the missing mark if it exists. Three labeled point images already specify the transporting projectivity. Thus ownership gives an implication from two common marks to the third with at most $D$ options, keeping $z,w$ fixed. The level and which ratio to use depend only on the guess, history, names and choice of missing mark.

## Count small generating sets first

For a particular collision use all such implications and choose an inclusion-minimal set of $m$ seed marks generating all common marks. There are constantly many choices of seed names and implication schedules since $n\le6$. Every transitive triple internal to the seed uses an unassigned edge. Otherwise remove that implication's target and regenerate it first from the two sources in the smaller seed. There must be at least two seeds.

For $m=2$ there are at most $q+1$ possibilities up to normalization with $z,w$. For $m=3$ there are at most $L^2$. Indeed normalize the three seeds to $\infty,0,1$ in square order, reordering if necessary. The two children have prescribed four-mark moments and signs, so each has at most $L$ choices even when the seed triangle is cyclic. Each later step has at most $D$ options. If no edges remain unassigned this finishes the argument since $m\ge4$ would give an internal transitive triple.

## Count the larger seeds

Fix one seed $a$ and normalize $z,w,a$ in a fixed square order. For any transitive triangle containing $a$, the normalized labels of its other two seeds have at most $R$ joint possibilities. An unassigned edge specifies the entire labeled five-point configuration in its own frame, and $z,w,a$ determine the return to the chosen frame.

* For $m=4$ at least two triangles are transitive. Their number is the sum of $\binom d2$ over the outdegrees $d$ and these degrees sum to six. Choose $a$ in both triangles. Together they cover all seeds, giving at most $R^2$ choices.
* For $m=5$ choose $a$ of even outdegree, possible since the degrees sum to ten. Its incoming and outgoing neighbor sets both have even size. Pair within each, producing two transitive triples with $a$, again at most $R^2$ choices.
* For $m=6$, if some $a$ has outdegree 0, 2, 3 or 5, split its neighbors into a pair and a triple, each entirely among its incoming or entirely among its outgoing neighbors. Every two in a group form a transitive triple with $a$. The pair has at most $R$ choices. For the other three each pair projection has at most $R$ choices, giving at most $R^{3/2}$ triples. Indeed under the uniform distribution on the triples, the sum of the three pair entropies is at least twice the joint entropy by the chain rule and conditioning, and at most $3\log R$. If all degrees are 1 or 4, there are three of each. Choose two degree-four vertices $y\to a$. The only incoming neighbor of $a$ is $y$. Vertex $y$ also beats an outgoing neighbor $b$ of $a$. Pair $y$ with $b$, so $y,a,b$ are transitive, and use the other three outgoing neighbors as the triple. Thus $R^{5/2}$ suffices in every case.

Suppressing logarithmic factors for $L$ gives
$$
  B_4\ll qD^3+R^2D,\qquad
  B_5\ll qD^4+R^2D^2+R^{5/2}.
$$
These include empty graphs and $R=0$. No bound on other signed triple levels or on the number of larger histories was used.

## Decoder consequence

The [packed search through four](../joint-search/packed.md) works for the guessed signs by translated character masks. There are at most $2L^2$ four-row prefixes. For a fixed history on five finite rows the number of children is at most the number of prefixes plus $B_4$ since $d\le1+\binom d2$. The same observation bounds the six-row width using $B_5$.

At seven rows start with four finite positions. Of the three remaining positions, pair the first with each of the other two in turn. Form the two single-position lists of each pair separately. Summed over prefixes, products of their list sizes total at most $2L^2+3B_4$ by Cauchy–Schwarz and $d^2=d+2\binom d2$. This pays for every compatible six-row assignment. At eight start with five finite positions. Build the single-position extension lists for each of the last **three** positions by the packed search. For either choice of the last two, pair its list with the first of the three. Each sum of products costs at most $2L^2+B_4+3B_5$.

In both cases check the two resulting $(k-1)$-row marginals separately in batches after testing all through-four constraints. At each common $(k-2)$-row prefix at most one choice passes for each remaining position by full identification at $k$ and the swap argument. Join the two passing choices if present and check the entire panel in one last batch. This proves the scalar criterion without constructing larger tables.

Equivalently, the test pays for the [six-mark compatible counts](levels.md) and at eight also for the exact seventh-mark collisions used there. The signed counts are taken inside one fixed guess. Unsigned collisions can have different signs on the children, so this does not bound the unsigned $B_s$ by a sum of within-guess pairs.

## A check at the boundary of degree one

At $q=191$ and $t=0$ the positive list has 13 elements with 78 oriented pairs. Peeling at capacity one leaves 26 pairs. At 4091 every positive list peels at one despite a peak degree of nine. See the [assignments and certificates](assignments.md) and [direct check](ratio-levels.py). The [single-ratio moment proof](moments.md) gives an alternative way to control the larger seeds.
