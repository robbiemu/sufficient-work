# Separate all ten cycles in the same configuration

The [walk test](walks.md) can be made simultaneous. Fix one edge of the five-part graph. In any order one may ask for a cycle through that edge in each of the ten projections, with **all the new labels fresh** and with separation on the entire union, even between unrelated cycles. One may continue from the new edges, subject to an explicit size budget. The decoder does not construct the cycles.

## The strengthened residual

Use the [same hypotheses and notation](walks.md#the-smaller-target), including full identification at $k=7$ or $8$, $h=k-4$ and $b=\max(1,\lceil\log(2q)\rceil)$. Choose a budget $M\ge5$. Keep the separated $h$-star condition in every part. Replace the cycle condition by the following requirement on each retained edge $e$ and pair of parts.

In the common frame for the pair, let $S$ be **any** separated set of at most $M$ projective points containing the five marks of $e$. There must be an allowed cycle through $e$ whose remaining labels are distinct and outside $S$, with the entire enlarged set separated. The choice of cycle may depend on $S$.

A round tests all requirements simultaneously using the current family for all witnesses and then removes failing edges. Either row of this table gives the [same cost bound](walks.md#the-smaller-target) with the two moments computed on the remaining family. Here $J\ge h-1$ is fixed, $\Psi=\sum_{m\le N}\psi(m)=O(N^2)$ and $1\le N<q$.

| Allowed lengths | Rounds | Sufficient budget condition |
|---|---|---|
| $t_1,\ldots,t_J$ where $t_0=2,\ t_j=9t_{j-1}-6$ | Any polylogarithmic number | $\Psi M^7=\widetilde O(q^{(J+1-h)/(2hJ)})$ |
| $t=8192 b^3$ | To stability | $\Psi M^7=\widetilde O(q^{1/(2h)})$ |

The first lengths are **12, 102 and 912**. At level one take the first two for seven rows and the first three for eight. At the modular cutoffs in the corresponding rows of the walk test, any fixed power of $\log(2q)$ is available for $M$, with any constant multiplier. In the second row at level one one may even take $M=5+\lfloor q^{1/(14h)}\rfloor$. These are asymptotic sufficient tests, with potentially large constants.

For example, to join the ten cycles take $M=5+9(t_{\max}-2)$ with $t_{\max}$ the largest allowed length. One round suffices. Start with the five marks. Before each request transport the accumulated set to the frame of the desired projection, fixing the identifications of all five marks of the chosen edge. Each step adds at most $t_{\max}-2$ new labels. All other edges in a cycle are represented by five marks of this enlarged set since the three common positions are fixed. All separation tests are invariant under the changes of frame. To continue from newly represented edges, allow one more round for each further generation and respect the size budget throughout. Writing $F_r$ for the family after round $r$, each edge in $F_r$ has witnesses in $F_{r-1}$. At stability there is no generation limit and witnesses stay within the family.

## A bound with two fixed endpoints

Let a nonempty subgraph of one projection have minimum degree $d>0$. Write $d_x$ for the degree of vertex $x$, $P$ for the probability transition matrix and
$$
           K_j(x,y)=P^j(x,y)/d_y,\qquad D_j=\max_x K_j(x,x)
$$
for $j$ even in the definition of $D_j$. Reversibility makes $K_j$ symmetric. If $g\ge u>0$ with $u$ even, then
$$
                  K_g(x,y)\le D_u.                                \tag{1}
$$
Indeed in the space with weights $d_x$ the kernel entry is the inner product of the two unit-mass densities at $x,y$ with $P^g$ between them. Apply $P^{u/2}$ to each density. The remaining operator is a contraction and the two squared norms are $K_u(x,x)$ and $K_u(y,y)$. Also
$$
            D_2\le 1/d^2,\qquad D_u\ge 1/(2E),
$$
where $E$ is the number of edges. The first bound follows from a two-step return. For the second, the trace of the even power is at least one.

Fix an oriented edge $x\to y$, an allowed length $t$ and a separated set $S_{xy}$ as in the condition. Consider walks of length $t-1$ from $y$ to $x$, preceded by $x\to y$. Failure to give a required cycle has a witness involving between one and eight **internal** time positions. A label is reused or two slots fail separation. There is no event supported entirely on $S_{xy}$. The [local witness count](walks.md#a-walk-estimate) gives $O(t(M+t)^7)$ possible events, each permitting $O(\Psi)$ labels at any one of its internal positions once the others are fixed. For modular failures impose distinctness only on the involved labels.

Include both endpoints among the specified positions and cut out the longest gap between consecutive specified times. It has length $g\ge\lceil(t-1)/9\rceil$. The event contribution to $K_{t-1}(y,x)$ can now be written as
$$
     \mathbf E\,[\mathbf1_{\rm event} K_g(A,B)]
$$
for two independent walks starting at $y$ and $x$ and ending at the respective ends $A,B$ of the gap. This follows by reversing the suffix and dividing by $d_x$. A walk of length zero is permitted on one side. At least one walk ends at an internal specified time. Expose the other walk and all but the last step of this one. At most $O(\Psi)$ of at least $d$ last-step choices give the event. Using (1) and summing over events gives, for every even $0<u\le\lceil(t-1)/9\rceil$,
$$
      K_{t-1}^{\rm bad}(y,x)\ll \frac{t(M+t)^7\Psi}{d}\,D_u .        \tag{2}
$$
This use of the maximum diagonal lets us fix the edge *before* reading the forbidden set.

## Charging the failures

Follow the [auxiliary ownership argument](walks.md#why-existence-is-enough-for-the-algorithm). At deletion first check star failures. An edge removed for cycle failure therefore has separated starting marks. Record a witnessing set $S_e$ at that time. Group edges removed for this failure by the five positions and pair of projections.

### Fixed lengths

For the first row of the table split each group further by round. Every walk starting at any edge of this group inside the group fails for that edge's own forbidden set. Thus (2) holds even without the superscript. Average over the first step and maximize over $x$ to obtain the same bound for $D_t$.

Take $u=t_{j-1}$ for $t=t_j$, since $\lceil(t_j-1)/9\rceil=t_{j-1}$. Then
$$
           1/(2E)\le D_{t_J}\ll_J(\Psi M^7/d)^J/d^2.
$$
In any starting subgraph with $n$ vertices and $E_0>0$ edges, first remove vertices with degree strictly below $E_0/n$. A nonempty subgraph remains since otherwise fewer than $E_0$ edges would be removed. Apply the bound with $d\ge E_0/n$ and $E\le E_0$ to get
$$
                 (E_0/n)^{J+1}\ll_J n(\Psi M^7)^J.
$$
Use $n\le2L=\widetilde O(\sqrt q)$ to obtain degeneracy $\widetilde O(q^{1/(2h)})$ under the first budget condition. Summing the ownership loads over polylogarithmically many rounds preserves this order.

### Logarithmic lengths

For the second row combine **all** rounds into one group for each failed test. A particular edge might now have a cycle using previously removed edges. But every closed walk in the group has at least one occurrence of an edge removed earliest among the edges of that walk. At that occurrence it fails for this edge's forbidden set.

Take the [induced expander](walks.md#keeping-the-larger-cutoff) inside an arbitrary nonempty starting subgraph. Its minimum degree is at least $1/\exp(1)$ times the starting number of edges per vertex. The two eigenvalues $1,-1$ contribute $1/E$ to the normalized diagonal at positive even time. The other eigenvalues have absolute value at most $1-1/(50b^2)$, so
$$
     D_u\le 1/E+\exp(-u/(50b^2))/d .
$$
Take $u=800b^3$. This meets the gap condition and the exponential term is at most $1/E$ since $E\le q^2$.

Cyclically shift the starting time to an earliest removed occurrence. The product of the transition probabilities does not change. The contribution when starting with $x\to y$ is bounded by (2) since the first factor $1/d_x$ is already in $K_{t-1}$. Summing over $2E$ oriented edges and $t$ choices of shift yields
$$
   1\le\operatorname{tr}(P^t)
    \le t\sum_{x\to y}K_{t-1}^{\rm bad}(y,x)
    \ll t^2(M+t)^7\Psi/d .
$$
This proves the required degeneracy bound also in this case.

In both cases the [same minimum-degree order](walks.md#a-single-computable-ownership-order) on the original five-part hypergraph pays for the removed edges and the two residual moment bounds. The bounds require no estimates on the frequency of histories sharing several cycles. Getting such an estimate, or proving that no such family exists, is a remaining arithmetic problem.
