# A label that is cheap in either direction

A four-set can survive the [70-invariant test](whole.md) and still cost almost nothing in a search. For a fixed pair of positions, reverse the roles of the third anchor and the candidate. Many choices in the first direction cause trouble only if enough choices also survive in the **other** direction. This note gives two reductions and an enumeration bound.

## Use both ends of the observed pair

Normalize two initial positions to $0,1$, trying both orders. For each pair $i,j$ of remaining positions make a bipartite graph. A labeling $c,z$ at these positions gives an edge if $(0,1,c,z)$ has the observed four-row histogram. At the left end record $c$ and the three signs of $z$ relative to $0,1,c$. At the right end record $z$ and the three signs of $c$ relative to $0,1,z$. Each side has at most $8L$ vertices. Each legal pair of labels gives just one edge. For polylogarithmic panel length, the tables and testing at most $L^2$ pairs per position pair cost $\widetilde O(q)$.

Fix $h=3$ or 4 and $N$ as in [the whole-mark argument](whole.md). A **star** at an endpoint consists of $h$ incident edges whose other labels are separated on all $\binom{h+4}4$ slots. All other labels have the same root signs by construction. Repeatedly remove any edge which belongs to no star at one of its endpoints, using only the remaining edges. This leaves a unique largest stable set. Indeed any subset with the property survives every removal, and the process terminates. Define $b^{\rm stable}_{h,N}(c,v)$ by counting only stars in this set, summing over the sign classes at the $c$ end. Here $I(c)$ and $v$ specify the graph, with the right-hand history given by interchanging the two positions. This definition is for analysis.

**What the algorithm actually removes.** Take $D=4080\Psi+2$ for triples of candidates or $D=14490\Psi+3$ for four. Repeatedly remove a vertex of degree at most $D$ and direct all its remaining edges away from it. These directed choices are stored, never rejected. Given just the source label and target position, at most $B=8D$ targets are reachable by a directed edge. Keep the other edges undirected. This requires adjacency lists and a queue. One may tabulate $\Psi$ by a sieve. No modular equations are tested.

**Why a nonempty undirected graph forces stable stars.** Within that graph consider the edges for which all five four-point invariants on $\{\infty,0,1,c,z\}$ are separated. This property is identical at both ends. At most $96\Psi$ incident edges fail it. In the original undirected graph each nonisolated vertex has degree greater than $D$. Start with any passing edge and add edges greedily at either of its endpoints. At every step at most $D$ choices are forbidden by the [whole-mark count](whole.md#strengthened-reduction), including every failing five-mark edge. Hence the chosen edge belongs to a star of passing edges at each end. These edges form a stable subset. In particular if the largest stable set is empty the algorithm has directed every edge.

For a vertex of undirected degree $d$, the same count starting with no edges produces at least $(d-D)_+^h$ ordered choices in that stable subset. If $m_j(c)$ counts undirected choices at $c$ for position $j$ summed over sign classes, then
$$
 m_j(c)^h\ll_h D^h+b^{\rm stable}_{h,N}(c,v_j).
$$
Use the largest class and forget order, as before. This argument works with just the original moving slots too if one checks all five slots at the first step for both orientations, then uses the four moving slots of each new label with comparisons to the fixed slot. The exclusion budget for this variant is $(96+97(h-1))\Psi$.

## Charge only stable stars

Suppose $k=h+4$ and every ordered $k$-panel is identified by its full histogram. In a genuine assignment, consider just the directed edges between the $k-2$ remaining positions. Choose an inclusion-minimal set $S$ from which all positions are reachable, allowing paths of length zero. Every edge between its members is undirected. A directed edge would allow removing its destination. Start at one $i\in S$, attach the rest of $S$ by undirected edges from $i$, then add the other positions by directed edges from previously added ones.

Try all such plans at constant overhead. For each possible initial label $c$ of position $i$, each of the $k-3$ subsequent lists has size at most $m_j(c)$ or $B$, according to the plan. Replace zero bounds by one to pay for unsuccessful starts. Try all but the last two positions. Check the penultimate candidates against the full $(k-1)$-marginal in a batch. By [swap uniqueness](residual.md#use-the-last-two-positions-separately) at most one passes per prefix, even if the prefix is wrong. Only then try the last list, which may depend on the successful penultimate choice. Check distinctness and the full histogram. The product of the first $k-5$ bounds times one plus the sum of the last two bounds pays for all trials. The arithmetic-geometric mean inequality bounds this by a constant times $D^h+\sum_j m_j(c)^h$. After summing over $c$ the search costs
$$
 \widetilde O\left(q+LN^{2h}+
       \max_{t,v}\sum_{c\in C_t} b^{\rm stable}_{h,N}(c,v)\right).
$$

This is a smaller counting problem than [all marked configurations](whole.md). A necessary condition for any stable edge is that both $(c,z)$ and $(z,c)$ occur in the set of ordered incidences of signed separated stars. The [quick falsification test](reverse.py) even relaxes separation to just the $4h$ moving slots at level one. Hence a zero here suffices for all the stronger tests on that core.

## Logarithmically many observed positions when every edge is directed

Assume there is a fixed $h\in\{3,4\}$ and constant $N$ with empty stable sets for all four-row histories under consideration. The following algorithm also works whenever the degree procedure simply leaves no undirected edge on the input. The panel length $k$ can now vary independently of $h$. Use a fixed positive proposal bound $B$ and the indexed exact-real model of the batch algorithm. We can list every matching normalized full assignment, **without an identification assumption**, in
$$
                   \widetilde O\big(q+L(2(1+e)B)^k\big)
$$
for $k=O(\log q)$, where $e$ is the base of natural logarithms. Thus full identification at $k\le\log q/(2\log(2(1+e)B))$ would suffice for near-linear setup and [completion](../completion.md). This avoids trying $k!$ possible vertex orders.

Indeed, a matching assignment gives a tournament on the $n=k-2$ positions after normalization. Guess a vertex $x$ of maximum outdegree $d$, its label, and its set $S$ of outgoing neighbors. There are at most $n L2^n$ guesses. Assign the labels on $S$ from the proposals from $x$, at most $B^d$ choices. Let $R$ contain the remaining vertices. For each $y\in R$ let $f_y(w)$ count the vertices of $S$ proposing label $w$ at $y$, each counting at most once. Then $\sum_w f_y(w)\le dB$.

For the correct guess, $y$ beats $x$. It must beat every member of $S$ that did not propose its true label $w_y$. Consequently
$$
       1+d-f_y(w_y)+\deg^+_R(y)\le d.
$$
For any tournament on $t$ vertices the product of one plus the outdegrees is at least $t!$. To see this choose a maximum-outdegree vertex and reverse every edge entering it, one by one. If the current degrees of that vertex and an incoming neighbor are $a\ge b$, the product of their factors changes from $(1+a)(1+b)$ to $(2+a)b$, strictly decreasing. The first vertex remains maximal. Once it beats everyone, its factor is $t$ and induction on the remaining tournament proves the assertion, starting with the empty product.

Apply the bound to **every prefix** of $R$ in a fixed order. Internal outdegrees in that prefix are at most the corresponding degrees in $R$. Hence the true labels survive the test
$$
             \prod_{y\text{ in prefix}} f_y(w_y)\ \ge\ t!
$$
at length $t$. Summing products over all choices at that length gives at most $(dB)^t$, so at most $(dB)^t/t!\le B^t e^d$ prefixes survive. Store only nonzero frequencies and try at most $dB$ next labels per survivor. Products require only polylogarithmically many bits.

For a fixed neighbor set the $B^d$ initial choices and the prefix bounds cost at most $B^{n-1}e^d$ times logarithmic factors since $d+t\le n-1$. Summing $e^d$ over all sets gives $(1+e)^{n-1}$. Include the $nL$ initial vertex and label guesses. Reject repeated labels, deduplicate in original position order and test all full histograms in one [batch](../batch.md), charging $2^k$ per survivor. This proves the bound. A tournament on just one vertex needs only the initial guess.

## A different bound from the four triple projections

Under full eight-row identification, the [second-moment criterion](width.md#measure-a-second-moment-directly-on-the-eight-observed-rows) improves to a search bound of $\widetilde O(q+K_2^{13/8})$ with the preprint incidence bound or $\widetilde O(q+K_2^{18/11})$ using the older incidence theorem. No sign assumption is necessary.

Take all 56 triples of observed positions. For each, make one vertex per normalized labeling giving its triple count. Include both orientations. Each normalized four-position assignment matching its observed history gives one hyperedge incident to its four renormalized triple projections. Construct all edges in $\widetilde O(q)$ by trying at most $2L^2$ assignments per four-position set. For a given triple vertex there are five possible extra positions. For each one the incident count is just the corresponding list length. Thus $T=\sum_v\deg(v)^2=O(K_2)$ by Cauchy and summing over 56 triples and both orientations.

Any subgraph on $s$ vertices has $O(s^{11/6})$ edges. For fixed four positions, normalize the first two labels to $0,1$, trying both orientations. The allowed values of $a,z,z/a,(z-1)/(a-1)$ are restricted by the four triple projections to sets of size $O(s)$, allowing reflected ratios for the two possible orientations. Apply the [two-pencil argument](arithmetic.md#two-pencils-of-lines) with $O(s)$ in place of $L$. The incidence hypotheses hold since $s=O(L)$. The older bound gives $O(s^{15/8})$ edges instead.

Remove a minimum-degree vertex repeatedly, assigning it its incident remaining edges. A heap with incidence lists suffices up to logarithms. Let $\Delta$ be the maximum degree on removal and $s$ the current number of vertices when attained. Then
$$
 \Delta\ll s^{5/6},\qquad s\Delta^2\le T,\qquad
 \Delta\ll T^{5/16}.
$$
With the older theorem the exponents are $7/8$ and $7/22$ instead.

In an actual assignment the earliest removed triple among its 56 projections owns all five of its four-position extensions. Try every vertex as the initial triple, using only the choices on the edges it owns, transported to the vertex's normalized coordinates. The square-affine transport is unique since the three positions are ordered. Use the [separate last positions](residual.md#use-the-last-two-positions-separately). A vertex of removed degree $d_+$ costs $O(1+d_+^4)$ trials. Their total is $O(L+\Delta^2T)$. Thus even $K_2=\widetilde O(q^{8/13})$, or $\widetilde O(q^{11/18})$ with the older theorem, would suffice. This is still a conditional result. The known general second-moment bound of $\widetilde O(q^{4/3})$ falls short.

## Finite tests

The [reverse-incidence replay](reverse.py) tests a necessary condition before imposing the stronger 70-slot rule or iterative deletion. In the [matched sweep](whole.md) 288 signed four-sets at level one on the 16 moving slots gave 1152 distinct ordered incidences within their respective fields. **None occurred in reverse.** Across the seven explicit cores in the [main replay](verification.md) the 552 signed triples gave 1656 incidences, again with no reversed pair.

The analogous statement for two candidates can fail. At 347 the set with $c=8$ and $Z=\{79,189\}$ passes the eight moving slots. At $c=79$ one can take $\{8,313\}$, and at $c=189$ take $\{8,344\}$. This shows both reverse incidences are possible. It does not assert that every edge survives iterated deletion. At 863 each coordinate of $(0,1,46,464)$ separately has an alternative in a signed separated pair. The alternatives in order are 639, 327, 753, 678. Each comparison changes just one coordinate.

At 863 the [whole two-set replay](stable.py) also finds a strict distinction between one reverse check and iteration. Start at 464 with alternatives 46 and 753. The reverse witnesses are 464 and 678 over 46, and 464 and 611 over 753. All 15 slots are distinct in each case. Among 3576 signed two-sets passing this whole test only 18 pass one reverse check, and none passes the second.

## How many proposals are actually needed?

The [degree replay](degrees.py) checks an even simpler sufficient condition without imposing any separation. Omit the sign split and ask if a nonempty subgraph of minimum degree $r$ exists. If none does, deleting vertices below $r$ directs every edge with proposal bound $B=r-1$. This is an upper bound on the optimum over arbitrary orientations. Use only the emitted lists of size at least $r$, since smaller lists cannot contribute. For each $(c,z)$, the left vertex is identified by its fiber. The right vertex is identified by the fiber of $(z,c)$ in the reversed history. Iterate pruning at both ends. This simultaneously processes all histories, including both orders of each pair.

* On the five Mersenne cores, 463 and 131063, the threshold-three test leaves only 72 ordered incidences at 8191. Threshold four leaves none. Hence $B=2$ suffices by this rule at 131071 and 524287, and $B=3$ at 8191. In comparison the largest ordinary four-row list on each of these three cores has size four.
* In the matched sweep of 2580 fields, thresholds $4,5,6,7,8,9$ leave something at $30,7,3,1,1,0$ primes respectively. At 26111 threshold eight still retains 132 ordered incidences. With the sign split no graph survives threshold four, though summing over eight sign classes makes this a weaker numerical bound on $B$.
* Every threshold-four survivor in the sweep has $q\equiv31\bmod32$ and the **single** history $t=v_1=v_2=v_3=(q-7)/8,\ v_4=-1$. Restoring the positive border column adds one to every signed moment. This history makes all nonempty moments through four zero, hence all 16 cells have equal size $(q+1)/16$ by Walsh inversion. Integrality forces $q\equiv15\bmod16$. This argument alone does not explain the additional factor two.

A tight prefix of length three occurs in the tournament modulo seven where each vertex beats its next three neighbors. At root zero the frequencies for $4,5,6$ are $3,2,1$, with product $3!$. The [proposal replay](tournament.py) checks every maximum-degree vertex and every remaining order on all $2^{15}$ six-vertex tournaments. It also compares the listed assignments with exhaustive tuples for 72 seeded proposal systems on up to six positions. This is a check of the discrete rule. No uniform degeneracy bound is known here.

## A smaller experiment at the balanced history

The ordinary sweep sees lists of size at least four only. The [central mode](fibers.cpp) instead tabulates $C_t$ for $t=(q-7)/8$ at each eligible prime and tests every pair of distinct labels in this level for the other two triple counts and $G=-1$. This includes singleton lists. The [reader](central.py) checks each reported edge by direct bit intersections and computes the remaining ordered incidences for each minimum degree, before and after the sign split.

| $q\bmod32$ | Primes below 50000 with $q\equiv15\bmod16$ | At least one balanced assignment | Unsigned minimum degree at least three after pruning | Signed minimum degree at least three after pruning |
|---:|---:|---:|---:|---:|
| 15 | 327 | 0 | 0 | 0 |
| 31 | 314 | 86 | 74 | 0 |

The 86 nonempty graphs have 10164 ordered incidences in total. At 28 primes the sign split still allows a nonempty subgraph of minimum degree two. For example at 26111 there are 552 possible third labels and 312 ordered incidences. At thresholds two through eight the unsigned counts are $312,276,276,276,276,276,132$. The sign split leaves 264 at two and none at three. Thus the absence of a signed subgraph of minimum degree three is sharp for this test in this range. It does not bound degrees at arbitrary inputs.

A separate run restricted to the balanced history at $50000\le q<100000$ gives 277 and 281 eligible primes in the two classes respectively. The first has no nonempty field, the second has 51 with 5220 ordered incidences. At threshold three there are 44 unsigned survivors and zero signed survivors. At threshold two there are 18 signed survivors. This extends only the balanced experiment, without testing all other histories above 50000.

The two-adic question is visible even before asking about degrees. Is a balanced assignment itself impossible for $q\equiv15\bmod32$? The table supplies a target for a proof or a larger counterexample. It provides no exclusion for the Mersenne primes above 7, which lie in the other residue class.
