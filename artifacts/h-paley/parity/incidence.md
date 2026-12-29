# Count compatible extensions in both normalized frames

This is a conditional refinement of the [five-part search](border.md) and [cycle test](walks.md). It uses the same incidence inputs as [the two-pencil estimate](../joint-search/arithmetic.md#two-pencils-of-lines) and the output-sensitive packing of [the listing algorithm](../joint-search/packed.md). Assume the full identification hypothesis at $k=7$ or $8$ and write $h=k-4$. For either choice of cutoff in [the walk bound](walks.md) put $P=P^\circ_{2\mid h}$. The decoder can achieve
$$
            \widetilde O\big(q+\min\{P_h^\circ,P^{\beta_h}\}\big)
$$
with the following exponents.

| Incidence input | $\beta_3$ | $\beta_4$ |
|---|---:|---:|
| Preprint | $35/27$ | $63/40$ |
| Older theorem | $43/33$ | $207/130$ |

For example the sufficient pair bound at eight becomes $\widetilde O(q^{40/63})$ instead of $\widetilde O(q^{8/13})$ with the preprint. With only the older theorem it becomes $\widetilde O(q^{130/207})$. In particular a pair bound $P=\widetilde O(q^{5/8})$ now suffices at eight with either theorem. The old exponents would have charged $q^{65/64}$ or $q^{45/44}$, and the new ones charge $q^{63/64}$ or $q^{207/208}$. The same argument works for the five-part starred families alone at $N=\lfloor q^{1/(4h)}\rfloor$, using $P^*_{2\mid h}$ instead. The decoder does not evaluate any modular or cycle test. The improvement comes from counting only lists whose proposed labels satisfy all mutual **four-mark** restrictions before testing the full histogram. Neither identification nor any uniform pair estimate follows.

## Late vertices

Use the actual minimum-degree ownership on the whole hypergraph for one sign guess in [the walk bound](walks.md). Put $b_v$ for the number of owned edges. The **auxiliary** ownership argument there gives the following data, sufficient for this proof.

1. The discarded edges have an ownership of load at most $B=\widetilde O(q^{1/(2h)})$ per vertex.
2. The remaining edges have total squared degree $R=O_k(P)$.

For stars alone, repeatedly discard groups with degree at most the usual pole budget, assigning to the corresponding vertex, then use the greedy pair count on the rest. For [the walk bound](walks.md) use the discarded groups of failed witnesses and also the small-group discard described there.

In a dyadic bucket $D\le b_v<2D$, take $U$ to be all vertices still present just before the first removal of degree at least $D$. A true matching whose earliest vertex belongs to this bucket uses only vertices in $U$. At that first step all degrees are at least $D$. For $D>10B$, putting $S=R/D^2$ gives
$$
                   |U|\ll S,\qquad e(U)\ll SD .
$$
Indeed $D|U|\le5e(U)\le5(B|U|+\sqrt{|U|R})$ by auxiliary ownership and Cauchy. Also
$$
                  \sum_{v\in U} b_v^2\ll R
$$
up to logarithms. The loads below $D$ contribute at most $D^2|U|$. For any higher threshold $T$ the same argument bounds the number with load at least $T$ by $O(R/T^2)$.

Small buckets $D\le10B$ and isolated vertices cost at most $\widetilde O(q)$ in total by the original trial bound $O_k(1+b_v^h)$ and $O_k(L)$ vertices. No bucket needs to know $B$ or $R$. Below we bound large buckets. Write $\Delta=\max_v b_v$, which by the existing induced incidence estimate is $O_k(L^{5/6})$ with the preprint and $O_k(L^{7/8})$ with the older theorem.

## The grid estimate in a useful form

Set
$$
    (\gamma,r)=(2/3,3)\text{ or }(3/4,4),\qquad
    r=1/(1-\gamma),\qquad \eta=(2r+1)/(r+1).
$$
A grid with both sides at most $d=O_k(\Delta)$ and $m\le d^4$ distinct lines have
$$
               I\ll d^{2-\gamma}m^\gamma .                         \tag{1}
$$
Use the trivial $dm$ for $m\le d$. With the preprint the condition is $d^2m\le q^3$, true because $d^6\ll L^5=\widetilde O(q^{5/2})$. With the older theorem and $d\le m\le d^3$ pad the grid to $d$ by $d$. The conditions $d^3\le m^3$ and $dm\ll q^2$ hold since $d^4\ll L^{7/2}$. For $d^3\le m\le d^4$, use $I\ll m+d^2\sqrt m$ by counting ordered pairs of different points on each line. These estimates and the corresponding ones below can absorb the finitely many small primes into their constants.

Let $M_j$ be the largest number of normalized assignments for any fixed $j$ positions of the augmented $k+1$ positions, including the marked border in that universe, with the current guessed signs and four-mark moments correct and every four-position vertex in $U$. Positions are ordered. A specified triple in the assignment can always be normalized to $\infty,0,1$ in square-determinant order. Other consistent choices of ordering only change coordinates by fixed invertible maps. Then
$$
                M_5\ll SD,\qquad
                M_6\ll \min\{R,S^2D^\gamma\}                         \tag{2}
$$
up to logarithms. The first bound is the number of edges. For the $R$ bound, the earliest four-mark vertex within a six-mark assignment owns its two extra labels. Sum the squared loads over $U$. For the other bound write a six-mark assignment as $\infty,0,1,x,y,z$. Use the point $(x/y,(x-1)/(z-1))$ on the line
$$
                        y u-(z-1)v=1 .
$$
The point set fits in an $O(S)$ by $O(S)$ grid because the two coordinates are four-mark projections (up to fixed invertible changes). The line is determined by $(y,z)$, a five-mark assignment, giving $O(SD)$ lines. Incidence recovers $x$. Apply the same estimates as (1) with grid side $O(|U|)$ and at most $O(SD)$ lines. Here $|U|=O(L)$ and the line count is at most $O(|U|^2)$ by simplicity, so the preprint product and the older side-times-lines conditions both hold. If there are fewer lines than the padded side length use the trivial bound as before. This yields $O(S^2 D^\gamma)$.

## Separate scales of multiplicative overlap

For a set $Y\subset\mathbb F_q\setminus\{0,1\}$ of size at most $d=2D$, put
$$
 \begin{split}
 n_0(Y,\lambda)&=|\{y\in Y:\lambda y\in Y\}|,\\
 n_1(Y,\mu)&=|\{y\in Y:1+\mu(y-1)\in Y\}|,\\
 E_i(Y)&=\sum_{s\in\mathbb F_q^\times} n_i(Y,s)^r .
 \end{split}
$$
It has a partition into $O(\log(2d))$ pieces $Z$ with
$$
                          E_0(Z)E_1(Z)\ll d^{2r+1}                  \tag{3}
$$
up to logarithms. This is useful even if $Y$ contains two subsets concentrated about different centers.

To prove it let $A$ be the current remainder and $f_{0,\lambda}(y)=\lambda y$, $f_{1,\mu}(y)=1+\mu(y-1)$. Define
$$
  W_i(A;y)=\sum_{s:f_{i,s}(y)\in A} n_i(A,s)^{r-1}
               \quad(y\in A).
$$
Its sum is $E_i(A)$. Keep as a piece $Z$ all $y$ with $W_0(A;y)\ge E_0(A)/(2d)$. Then $E_0(A\setminus Z)\le E_0(A)/2$, since each remaining weight only decreases.

For dyadic classes $\Lambda,M$ of the two multiplicities on $A,Z$ respectively, triples $y\in Z,\ \lambda y\in A,\ 1+\mu(y-1)\in Z$ with $\lambda\in\Lambda,\mu\in M$ inject into incidences on the grid $A\times Z$ with the distinct lines
$$
                       v=(\mu/\lambda)u+1-\mu.
$$
The line determines both multipliers and the first coordinate recovers $y$. Apply (1) and multiply by the weights, using $r-1=r\gamma$. Summing over the logarithmically many dyadic classes gives
$$
 \frac{E_0(A)E_1(Z)}{2d}
 \le\sum_{y\in Z}W_0(A;y)W_1(Z;y)
 \ll d^{2-\gamma}\big(E_0(A)E_1(Z)\big)^\gamma
$$
up to logarithms. Rearrangement proves (3) by monotonicity. The halving takes only logarithmically many steps.

For any set $X\subset\mathbb F_q\setminus\{0,1\}$ of size at most $d$, set $\lambda=x'/x$, $\mu=(x'-1)/(x-1)$. For a piece $Z$ as above and $k'=h-1$ equal to 2 or 3 we obtain
$$
             \sum_{x,x'\in X}
                \big(n_0(Z,\lambda)n_1(Z,\mu)\big)^{k'}
                    \ll d^{\eta h}                                  \tag{4}
$$
up to logarithms. The diagonal costs at most $d^{2k'+1}$, within this bound. In a dyadic bin where the two counts are of sizes $K,J$, the two allowed multiplier sets have product of sizes $m\ll d^{2r+1}/(KJ)^r$ by (3). Off the diagonal, the two multipliers determine $x,x'$ uniquely, so at most $m$ pairs occur.

A second bound on the number of pairs is $O(d^{(3-\gamma)/2}m^{\gamma/2})$. Indeed let $s_x$ count the allowed $x'$. An ordered pair of such neighbors $t,u$ gives a grid point $(t,u-1)$ on the line
$$
          \lambda^{-1}a-\mu^{-1}b=1,\qquad
              \lambda=t/x,\quad \mu=(u-1)/(x-1).
$$
There are at most $m$ lines, and incidence recovers $x$. Apply (1) to bound $\sum s_x^2$, and then Cauchy. When $KJ\le d^\eta$ use this second bound. After multiplying by $(KJ)^{k'}$ it is nondecreasing in $KJ$ since $k'\ge(r-1)/2$. For $KJ\ge d^\eta$ use $m$, and the resulting estimate is nonincreasing since $k'\le r$. Both give $d^{\eta h}$ at the threshold. This proves (4).

## Compatible lists

Fix a bucket and an earliest candidate vertex. Normalize its four marks to $\infty,0,1,t$. Its lists for each extra position have at most $d$ labels. Count compatible choices of $h$ additional labels $x,y_1,\ldots,y_{k'}$. The projections onto $\infty,0,x,y_1,\dots,y_{k'}$ and $\infty,1,x,y_1,\dots,y_{k'}$ put the two vectors
$$
              (y_i/x)_i,\qquad ((y_i-1)/(x-1))_i
$$
in sets of size at most $M_{h+2}$ each. This uses only previously tested four-mark restrictions and membership in $U$. Normalizations of determinant of either sign for displaying these vectors are harmless since any necessary change of frame has fixed orientation.

Partition each $y_i$ list as in (3) and handle a fixed choice of pieces $Z_i$ separately. For each $x\in X$ let $A_x,B_x$ be the two sets of vectors arising from compatible assignments. Both have size $s_x$, the number of these assignments. For $T=\sum s_x$, Cauchy on the common ambient product of size at most $M_{h+2}^2$ gives
$$
 \frac{T^4}{d^2 M_{h+2}^2}
 \le\frac{(\sum s_x^2)^2}{M_{h+2}^2}
 \le\sum_{x,x'} |A_x\cap A_{x'}|\,|B_x\cap B_{x'}|
 \le\sum_{x,x'}\prod_i n_0(Z_i,\lambda)n_1(Z_i,\mu)
 \ll d^{\eta h}.
$$
The intersections are among independent copies of the two vector sets. Equality of first-frame coordinates sends $y_i$ to $\lambda y_i$ in the other copy. Equality in the second sends it to $1+\mu(y_i-1)$. The final step is Hölder and (4). Summing over piece choices costs logarithms only. Thus each starting vertex contributes at most
$$
                   \widetilde O(D^{1/2+\eta h/4} M_{h+2}^{1/2}).
$$

There are $O(S)$ such starting vertices. For $h=3$ use (2) and the trivial estimate to bound the bucket by
$$
                 \min\{ RD,\ R^{3/2}D^{-2+3\eta/4}\}.
$$
The crossover is at $D=R^{2/(12-3\eta)}$, giving the two exponents in the first numerical column. For $h=4$ the bound is
$$
              R^{3/2}D^{\eta-3/2}\min\{1,\ R^{1/2}D^{-2+\gamma/2}\}.
$$
It peaks at $D=R^{1/(4-\gamma)}$, giving $\beta_4=3/2+(\eta-3/2)/(4-\gamma)$ as stated.

## Realizing the saving

In the actual algorithm start from every possible earliest four-mark vertex, using its owned lists only. For each bucket compute $U$ directly from the ownership order. Generate labels one at a time. Require distinctness, the guessed signs, and membership of every new ordered four-subset assignment in its allowed vertices in $U$. This enforces the exact four-mark moments in the current frame. Full matching assignments survive for the reason at the start of the proof. All compatible lists have the restrictions used in (2) and (4). No test involving an unassigned position is needed.

Use [the output-sensitive list bound](../joint-search/packed.md) to pay $\widetilde O(q+M+N)$ per batch of $M$ prefixes returning $N$ labels. For every four-mark test, compose with the projectivity normalizing the three old marks. Its allowed labels are the fixed list of normalized coordinates for the given subset in $U$, in the order dictated by the sign guess. Push this common indicator by the inverse projectivity in the individual slots, using affine maps and reciprocal as in the packed search. Signs themselves are translated character masks. For the owned-list mask, group the prefix selectors by initial vertex. Add each group selector at the locations in its owned list once, costing $O(M+e)$ before decoding, where $e$ is the original edge count. Different original histories and target positions require only a constant number of such batches. The resulting masks and binary searches have the same bit bounds as in the packed argument. Polynomially many ordinary indexed entries suffice.

The stages before the $h$th extra label cost at most the corresponding smaller counts. In large buckets two choices cost at most $O(R)$, one at most $O(R)$, and three for $h=4$ have the already proved bound for compatible triples, using the same $U$ and $R$. At the $h$th stage compare the full penultimate histogram in a batch. At most one label passes per prefix by full $k$-row identification and swap uniqueness. For the final list use the same packed filters. Forgetting the penultimate label injects the emitted lists into the compatible $h$-choice count with the final position in its place, by uniqueness. Test the full histogram and transform back as in [the projective search](border.md#the-search). There are only logarithmically many buckets and a constant number of position plans, so these are the claimed arithmetic costs. The same algorithm also respects the original $P_h^\circ$ estimate, as its emitted counts are bounded by the raw ownership trial counts.

The old unprojected star counts cannot be replaced by counts of compatible lists inside a *single* fixed five-mark history. The projected lists here come from the other designated subsets of the same observed panel and the same sign guess. The late-vertex restriction on all of them and the output-sensitive generation of lists are both essential for this proof.
