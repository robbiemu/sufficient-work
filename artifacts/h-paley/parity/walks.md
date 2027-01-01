# Charge only cycles with simultaneous separation

A pair of incident edges can pass the 15-invariant test even though the cycle containing it has repeated invariants. The [six-cycles](searches.md) at 4663 and 31667 illustrate this distinction. We can insist on separation **across a whole cycle**, at all ten pairs of projections, without searching for cycles in the decoder.

## The smaller target

Use the assumptions of the [five-projection decoder](border.md#statement), including full $k$-row identification for $k=7$ or $8$. Put $h=k-4$. At one fixed signed five-mark history, take any two of the five parts. Normalize the three shared positions to $\infty,0,1$ in square order. Each edge is now a pair of remaining labels, one on the left and one on the right. The resulting bipartite graph is simple, with at most $L$ vertices on either side. Each vertex determines its actual label in this common frame.

A **separated cycle** in these two parts is an even cycle of length $\ell$ with all $\ell$ field labels different, even across the two sides. On their union with $\infty,0,1$ require separation through level $N$ on **all** $\binom{\ell+3}4$ slots, with the [usual meaning of separation](../joint-search/whole.md#strengthened-reduction). Changing the common frame does not change this test.

Take the largest subfamily $F$ with these two properties.

* Each edge belongs to a separated $h$-star in each of its five parts.
* Each edge belongs to a separated cycle of an allowed length at each of the ten pairs of parts.

All witnesses must be within the family. Unions preserve these conditions. Use either row of the table, with $\log$ denoting the natural logarithm, $b=\max(1,\lceil\log(2q)\rceil)$ and $J\ge h-1$ a fixed integer.

| Allowed lengths | Modular cutoff $N$ |
|---|---|
| $2\cdot8^j$ for $1\le j\le J$ | $\left\lfloor q^{(J+1-h)/(4hJ)}\right\rfloor$ |
| One even length $\ell=8192b^3$ | $\lfloor q^{1/(4h)}\rfloor$ |

In particular **level one** needs only lengths 16 and 128 for seven rows, and 16, 128 and 1024 for eight. The second row retains the earlier $1/12$ and $1/16$ cutoffs. The explicit logarithmic length is a proof bound. At a finite size where that length is too large, the work bound still contains its logarithmic factors.

Define $P_h^\circ,P_{2\mid h}^\circ$ exactly as in the [five-part bound](border.md#statement), now on $F$. Then the search takes
$$
 \boxed{\quad
   \widetilde O\left(q+\min\{P_h^\circ,
                    (P_{2\mid h}^\circ)^{1+(h-2)\theta}\}\right),
 \qquad \theta=5/16 \ \text{or}\ 7/22 .\quad}                       \tag{1}
$$
In particular if every such family is empty, the bound is near-linear **without any incidence theorem**. Neither emptiness nor the required moment bound is known uniformly. This is a sufficient criterion. The decoder uses no test for modular separation or for the existence of a cycle.

## A walk estimate

Let a simple bipartite subgraph have $n$ nonisolated vertices, minimum degree $d>0$, random walk matrix $P$ and stationary probabilities $\pi(x)$ proportional to degree. Set $T_t=\operatorname{tr}(P^t)$. For even $t$ this is at least one. The operator is self-adjoint on $\ell^2(\pi)$ with eigenvalues in $[-1,1]$. Write $\Psi=\sum_{m\le N}\psi(m)=O(N^2)$ as in the [pole count](../joint-search/residual.md#keep-only-separated-configurations-in-one-sign-class).

Consider weighted closed walks of length $t$, with a specified starting time, weighted by the product of the transition probabilities including the last transition. Their total weight is $T_t$. A failing walk has a witness involving between two and eight of its time positions among $0,\ldots,t-1$.

1. Two labels coincide.
2. With distinct labels, two different four-point slots satisfy some $\Phi_m=0$, $1\le m\le N$. Use just the time positions in their union, allowing any of the three fixed anchors in either slot.

There are $O(t^8)$ choices of the positions and the roles of the anchors and slots. For the second kind define the event to require distinctness only **on the chosen positions**, and combine all $m$ in one event. This enlarges the bad set enough to cover it by local events. For each event, fixing the other chosen positions leaves $O(\Psi)$ possibilities for **any one** remaining position. For a coincidence there is at most one per side. For a modular relation one slot varies and the other is constant or has a different triple of poles. Monicity and degree give at most $12\Psi$ choices, just as in the whole-mark argument. The union condition ensures that the varying label occurs in at least one slot. No one-time-position test is needed since four marks provide only one slot.

Choose a largest cyclic gap $g$ in one event. It has length at least $t/8$ in transitions. Cut out this gap to obtain an open path starting at one specified position and ending at another. Let $H(x,y)$ be the total product weight of open paths from $x$ to $y$ passing this **bad** test. The event depends on no interior time of the removed gap. Every row sum of $H$ is $O(\Psi/d)$. Reveal an open random walk through the penultimate specified position. At the final specified time there are only $O(\Psi)$ acceptable labels for failure, and every positive-length transition has entries at most $1/d$, by its last step. This includes an event involving only the two endpoints. Applying the same argument backwards bounds all row sums of the adjoint $H^*$ by reversibility. Hence
$$
                 \|H\|_{\ell^2(\pi)\to\ell^2(\pi)}\ll\Psi/d
$$
by Cauchy–Schwarz, using $|Hf|^2\le (H1)H(|f|^2)$ and summing against $\pi$.

Reinsert the gap. Cyclically shifting the starting time preserves the weight. If $u$ is even with $0<u\le g$, the weight of this event is
$$
 \operatorname{tr}(HP^g)\le \|H\|\sum_i|\lambda_i(P)|^g
                         \ll (\Psi/d)T_u .
$$
This uses an orthonormal eigenbasis of $P$, with no positivity assumption on the eigenvalues. Summing over the possible witnesses yields
$$
       \text{weight of failing walks}\ \ll t^8(\Psi/d)\,T_u
                \qquad (u\le t/8,\ u>0\text{ even}).                 \tag{2}
$$
A walk with no failure is a separated cycle for $t\ge4$.

### A finite set of lengths

If the projection graph has no allowed separated cycle, apply (2) successively to $t_j=2\cdot8^j$ and $u=t_{j-1}$. Since $T_2=\sum_{x\sim y}1/(\deg x\deg y)\le n/d$, summing over directed edges, we obtain
$$
           1\le T_{t_J}\ll_J (\Psi/d)^J n/d.
$$
This works in every subgraph, so the degeneracy is $O_J((\Psi^J\,2L)^{1/(J+1)})$. The cutoff in the first row gives $\widetilde O(q^{1/(2h)})$ by $L=\widetilde O(\sqrt q)$.

### Keeping the larger cutoff

Here a short expansion argument suffices. Start in any nonempty subgraph, and among vertex sets $S$ maximize $e(S)/|S|^{1+1/b}$, where $e(S)$ counts induced edges. Write $s=|S|$, $E=e(S)$ and restrict to this induced graph. Its minimum degree $d$ is at least $E/s$ by comparing with deletion of one vertex. Since the original graph has at most $2q$ vertices, $E/s$ is at least $1/\exp(1)$ times the starting number of edges per vertex.

For a cut with smaller cardinality fraction $x\le1/2$ the number of crossing edges is
$$
 C\ge E(1-x^{1+1/b}-(1-x)^{1+1/b})\ge Ex/(2b).
$$
Here $1-2^{-1/b}\ge1/(2b)$. The smaller degree volume is at most $2Ex+C$. Hence conductance is at least $1/(4b+1)$. In particular the graph is connected.

For completeness, if $f$ is nonnegative and supported on at most half the degree volume, summing boundary sizes of superlevel sets of $f^2$ gives
$$
 \phi\sum_x\deg(x)f(x)^2
       \le\sum_{\{x,y\}\in E(S)}|f(x)^2-f(y)^2|
       \le\left(2\sum_x\deg(x)f(x)^2
                     \sum_{\{x,y\}\in E(S)}(f(x)-f(y))^2\right)^{1/2}
$$
with $\phi=1/(4b+1)$ and $E(S)$ here the edge set. For a mean-zero function subtract a weighted median and apply the inequality to its positive and negative parts. Their squared norms sum to at least the original squared norm, and their energies sum to at most the original energy. This proves the spectral gap $\phi^2/2$. By bipartiteness the spectrum is symmetric around zero, so apart from $1,-1$ all absolute eigenvalues are at most $1-1/(50b^2)$.

For $t=8192 b^3$ and $u=t/8$ it follows that $T_u\le2+2q\exp(-u/(50b^2))\le3$. In the absence of a separated cycle at this length, (2) gives $d\ll t^8\Psi$. The density comparison bounds the starting average degree by the same order. Thus the degeneracy is $\widetilde O(\Psi)$, again $\widetilde O(q^{1/(2h)})$ at the stated cutoff.

## Why existence is enough for the algorithm

Use the [projective setup](border.md#the-search), working with one sign guess at a time. The following auxiliary ownership of the hyperedges is only used to bound the cost.

Imagine deleting edges that lack a required witness among remaining edges, one at a time, until reaching $F$ for each five-set. Group the removed edges by their five positions and one failed condition, choosing one if several failed. Crucially, take **one group across all deletion times**. If a cycle condition failed, this group has no allowed separated cycle in the indicated projection. The earliest deleted edge of such a cycle would still have that witness. Likewise a group from failure of a star has no separated $h$-star in its indicated part.

* For a cycle group use the degeneracy order just proved on the two-part graph. Give each edge to the earlier endpoint. Both endpoints are vertices of the original five-part hyperedge.
* For a star group give each edge to the indicated part. It has degree $O_h(\Psi)$ there, since [greedy extension](../joint-search/whole.md#strengthened-reduction) would otherwise give a separated star.

There are constantly many groups for fixed $k$. Thus the removed edges admit ownership with load $\widetilde O(q^{1/(2h)})$ per vertex. Over $O_k(L)$ vertices the sum of $h$th powers is $\widetilde O(q)$.

For edges in $F$, take the union over five-sets and give ownership in a minimum-degree order on this residual hypergraph. For the first bound, a group of size $s$ at a vertex and target position gives at least $(s-D)_+^h/h!$ stars, where $D$ is the [whole cutoff](border.md#the-search). Thus the sum of $h$th powers of the residual degrees is $O_k(LD^h+P_h^\circ)$. For the second bound write $R$ for the sum of squared residual degrees. Groups of size $s>D$ contribute $\gg_h s^2$ extendable pairs by the [first two steps of the greedy count](border.md#cost). Smaller groups contribute $O_k(LD^2)$ to the sum of squares. One can first give all edges in groups of size at most $D$ to such a group and repeat until none remain, incurring load at most $O_k(D)$ at each vertex in total. On what remains the same greedy count gives $R\ll_k P_{2\mid h}^\circ$ for the new degrees, since each resulting star lies in the original $F$. Using the [induced incidence estimate](border.md#cost) on this last graph gives the claimed powers of $P_{2\mid h}^\circ$. We may use different auxiliary owners for the two bounds. Since $(x+y)^h\le 2^{h-1}(x^h+y^h)$ on nonnegative loads, the best auxiliary ownership gives the right side of (1) as an upper bound on the sum of load powers, up to logarithms.

### A single computable ownership order

In the actual search, on the **original** hypergraph repeatedly take a minimum-degree vertex and assign it all its remaining incident edges. Let $b_v$ be the resulting load, $a_v$ the load in any auxiliary ownership. For $t>0$ consider the first time a removed degree reaches or exceeds $t$, if ever. For the remaining vertex set $U$ just before this removal,
$$
       t|U|\le5\,e(U)\le5\sum_{v\in U}a_v .
$$
Indeed every remaining edge has all five vertices in $U$. The number of vertices with $b_v\ge t$ is at most $|U|$. Terms with $a_v<t/10$ contribute less than half the left side after multiplication by five. Consequently
$$
     |\{v:b_v\ge t\}|\le\frac{10}{t}\sum_{a_v\ge t/10}a_v,
 \qquad
     \sum_v b_v^h\le\frac{h\,10^h}{h-1}\sum_v a_v^h .
$$
The second inequality follows by integrating $h t^{h-1}$ times the first. A heap with incidence references implements the actual order in near-linear setup time.

Try each vertex as the initial four positions. In a true assignment its earliest removed four-subset owns **every** extension to one more position of that assignment. Try only these owned lists, using [the separate last positions](border.md#the-search). A vertex with load $b_v$ costs $O_k(1+b_v^h)$ candidate trials. All histogram checks, including the final one in the original frame, use the batch test. This proves (1).

The walk estimate uses the number of vertices forbidden by any fixed collection of other labels. In contrast, merely checking distinct invariants separately on each adjacent pair does not see conflicts involving positions further around a cycle. No running time for constructing the auxiliary owners or testing a long cycle is included or required.
