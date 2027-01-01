# Identifying a table when sampling leaves two choices per row

Consider a known nonempty family of raw order-$d$ sign Hadamards, possibly the survivors of an adaptive transcript. Count deterministic scalar probes, including all setup, with unrestricted computation between probes. Bounds starting from a transcript are **additional** costs. Put $L=\ln(2d)$.

Here is a way to finish identification from arbitrary row information. Let $V_i$ be a known linear space containing all differences of possible rows at position $i$. Write $l_i=\dim V_i$. For every row $j$ take $0\le h_j\le1$ such that, on **every** candidate $B$,
$$
 h_j\ \ge\ \max_{i\ne j}
        \|\operatorname{proj}_{V_i\cap B_i^\perp} B_j\|_2^2/d .           \tag{1}
$$
Rows are vectors, $B_i$ denotes the actual row, and an empty maximum is zero. Projecting onto $V_i$ without the intersection gives a simpler sufficient upper bound.

**Result.** Deterministic identification costs
$$
 O\!\left(L\left[d+\sum_j l_j\min\{1,L h_j\}\right]\right)              \tag{2}
$$
in $O(L)$ batches. One may instead use columns. In particular it suffices that $\sum_j l_j h_j=\widetilde O(d)$. After identification, enumeration gives a shared mask at the [HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) by the independent-sign union bound. There is no arithmetic bound here.

The proof also applies to a square orthogonal table with known scale
$BB^\top=kI$, entries of magnitude at most one, and a known set $E$ of positions where the value is $\pm1$. Outside $E$ all entries are public. Then $|E|\le dk$. Use $k$ in the denominator of (1), keeping the same $d$ in (2). The raw case has $k=d$. We assume $k>0$ and omit the trivial case $E=\varnothing$.

## When every row has at most two choices

Fix any lists of at most two possible rows per position. Temporarily allow **all** orthogonal solutions from these lists with the stated scale and entries. Fix one such solution $A$. A solution amounts to a set $S$ of rows to change from $A$, each with a unique alternative. Call such a set feasible.

For feasible $S$ the changed rows form an orthogonal basis of the span of the original rows on $S$, since the rows off $S$ are unchanged. For feasible $S,T$ the new rows on $S\cap T$ therefore lie in the intersection of those two spans. They are the **same** rows in the two solutions. By independence and dimension they form a basis there. Taking the orthogonal complement within the span on $S$ shows the same basis property on $S\setminus T$. Thus intersections and differences are feasible. Disjoint feasible sets can also be combined since the corresponding original spans are orthogonal.

Consequently all solutions are independent choices of disjoint minimal nonempty feasible sets. Indeed two such sets cannot overlap, and one can remove minimal sets successively from any nonempty feasible set. There are at most $d$ of them.

Each individual choice changes at least $k$ entries. For distinct solutions $A,B$, put $D=(A-B)/2$. Then
$$
 D=-A D^\top B/k .
$$
A nonzero entry has magnitude one and is bounded above by $|\operatorname{supp}D|/k$. Since the changes on the minimal feasible sets are disjoint, the number of solutions within $u k$ changes of $A$ is at most $(d+1)^{\lfloor u\rfloor}$, by listing choices with padding. Any additional promise can only reduce the count.

For example, with rows $(+,+),(+,-)$ and alternatives $(+,-),(+,+)$ respectively, the only change is to swap **both** rows. With each row's own negative as alternative there are two independent changes. In the first example a single-row change would destroy orthogonality. The basis argument uses exactly the uniqueness of the alternative on each changed row.

## Converting a sampler to a deterministic tree

Suppose a randomized scalar-probe strategy, even an adaptive one, has probability at least $p>0$ on every actual table of leaving at most two possible rows at every position. The event refers to all completions of its observations. For each $e\in E$ let $w_e$ bound the probability of reading $e$ **conditional on success**, uniformly over the actual table. Count an address only once. Write $W=\sum_{e\in E}w_e$.

Then a deterministic identifier needs
$$
 O\big(W L+(|E|/k)(L+\ln(1/p))\big)                                  \tag{3}
$$
probes in $O(L)$ batches. In particular a nonadaptive sampler of expected size $q$ and constant success probability suffices with $W=O(q)$. The common bounds on address probabilities matter for an adaptive sampler. Its worst expected path length alone need not bound their sum.

To see this, put $\alpha=1+\ln(1/p)/L$. Give each address weight
$$
 b_e=\frac{\alpha}{k}\left(1+\left\lceil k w_e/\alpha\right\rceil\right).
$$
These weights dominate both $w_e$ and $\alpha/k$, and sum to $T\le W+2\alpha|E|/k$. Use the sum of weights of differing positions as distance. Fix a ball centered at a member $A$ and of weighted radius $r$. Distinct members have distance at least $\alpha$ by the minimum-distance calculation. Thus take $r\ge\alpha$.

For each actual $B$ in the ball, conditional on success the expected number of distinct sampled discrepancies from $A$ is at most $r$. With probability at least $p/2$ the run succeeds and encounters at most $2r$ such discrepancies. Averaging over the ball fixes **one tape** with this property for at least a $p/2$ fraction of the ball. Use the same tape and center for this counting argument.

Send the at most $2r$ discrepancy addresses on the path. Their signs are opposite to the center. These addresses determine the entire run by replay, even for adaptive probes and repeated addresses. There are $\exp(O(rL))$ such messages. For a message attained by a good run the consistent family has at most two rows per position. Pick any representative in the ball yielding that message. Every other table in the ball with this message is within $2rk/\alpha$ ordinary changes of that representative by the triangle inequality. The preceding row argument bounds their number by $\exp(O(rL/\alpha))$. This use of the lists allows the sample to be different for different balls.

The log count of the whole ball is $O(rL)$, since $\ln(2/p)=O(\alpha L)$. Replace each address by $k b_e/\alpha$ copies. Fractional Hamming distance on these strings is exactly weighted distance divided by $T$. The [local-count tree](../kh-sprint-2026-12-19/h1/local_tree.md) gives $O(TL)$ probes in $O(1+\ln(T/\alpha))$ batches when there are at least two members. One can cap $w_e$ at one, so $T/\alpha=O(d^2)$. Probing a copied address costs at most one physical read. This proves (3).

For raw sign tables, a version allowing at most $2^b$ rows per position on success costs
$$
 O\big(W L+d[(L+b)^2+\ln(1/p)]\big).
$$
Use $\alpha=((L+b)^2+\ln(1/p))/L$ and the [row catalogue count](../kh-sprint-2026-12-19/h1/row-catalogues.md) on each message. Its log multiplicity is $O((r/\alpha)(L+b)^2)$. This includes leaving affine dimension at most $b$ in every row, since projection onto $b$ pivot positions is injective on such an affine space.

## Sampling with affine row information

For (2), choose $l_j$ pivot positions in each row $j$ that determine the row. Projection there is injective on $V_j$ and hence on the allowable rows. Public coordinates need no probes. Put $H=\sum h_j$. If $H\ge1$, independently sample $\lceil 5HL\rceil$ rows with replacement, choosing $j$ with probability $h_j/H$, and read their pivot positions. If $H<1$ take no samples.

Fix the actual table $B$ for this analysis. For target $i$, consider the remaining space
$$
 Z=(V_i\cap B_i^\perp)\ \cap\
                \bigcap_{j\ \mathrm{sampled},\, j\ne i} B_j^\perp .
$$
If $\dim Z=a$, orthogonality gives
$$
 \sum_{j\ne i}\|\operatorname{proj}_Z B_j\|_2^2/k=a.
$$
Every nonzero term belongs to a row whose addition decreases $a$ by one. By (1) these rows have total sampling weight at least $a$. If $H<1$ all the spaces are already zero. Otherwise the conditional expected decrease is at least $a/H$ and the expected sum of remaining dimensions is at most $d^2 e^{-5L}$ by iteration. With probability at least $1/2$ all are zero simultaneously.

On that event the possible differences in row $i$ lie in $V_i$ perpendicular to every sampled row other than $i$. This has dimension at most one since intersecting also with $B_i^\perp$ gives zero. A line intersects the allowed sign values in at most two points, by projection onto any varying coordinate. Thus the sampling event suffices on **all** completions. When $H\ge1$ each pivot of row $j$ is read with probability $O(\min\{1,Lh_j\})$, and conditioning on success costs at most a factor two. Equation (3) proves (2).

There is a useful relaxation when the large projections are concentrated. For each $B,i$ it suffices that some subspace $Z_i\subseteq V_i\cap B_i^\perp$ of codimension at most $b$ **in $V_i$** satisfies (1) with $Z_i$ replacing $V_i\cap B_i^\perp$. Run the proof starting in $Z_i$. The final row dimension is at most $b$, so in the raw case replace the term $dL$ in (2) by $d(L+b)^2$. For instance one can project away at most $b-1$ other rows chosen separately for each target and actual table. The strategy need not know the exceptional indices. It needs a common choice of the weights $h_j$.

## Reapplying the bound after fixing action

Suppose the action on $U$ is fixed by previous observations. Write $V=U^\perp$, $W=(AU)^\perp$, $n=\dim V=\dim W$, with $A$ any surviving table. Every difference has rows in $V$ and columns in $W$. Let $v_j,w_i$ be the diagonal entries of the respective orthogonal projections. For the exact row difference spaces $V_i\subseteq V$, the simpler version of (1) permits $h_j=w_j$ since every completion maps $V$ onto $W$ with scale $\sqrt d$.

In this case there is also a direct bound of $\sum_i w_i l_i$ probes. Take row pivots of $W$ in increasing order of $l_i$, retaining a position when the rank of the restriction to the retained coordinates rises. At each prefix the number retained is at least the sum of its $w_i$, since the coordinate restriction of the projector has eigenvalues at most one and trace that sum. The final totals coincide. Summation by parts gives the bound on the cost of reading $l_i$ deciding entries at every retained row. Their full values determine the table by the column condition. This recovers the [ordinary $n^2$ finish](product-entropy.md#on-hadamards-one-dense-grid-can-suffice) and can improve it when row ambiguity is uneven. The sampling argument additionally permits much smaller weights when the other rows project weakly onto each target's actual difference space.

Here is one test using signs alone. Set
$$
 G=\operatorname{span}\{x\odot y:x,y\in V\},\qquad
 g_j=(P_G)_{jj}.
$$
For any survivor $B$ let $f=(A_i-B_i)/2$. Then $f\in V$ and $A_i\odot f=f\odot f\in G$. Thus $V_i$ can be taken to be $V\cap\operatorname{diag}(A_i)G$. The dimension of an intersection is at most the trace of the product of the orthogonal projectors. Summing over $i$ and using column orthogonality of $A$ gives
$$
 \sum_i l_i\ \le\ \sum_i\operatorname{tr}
 (P_V\operatorname{diag}(A_i)P_G\operatorname{diag}(A_i))
 =d\sum_j v_j g_j .
$$
The direct bound is therefore at most $d(\max_i w_i)(\max_j v_j)\dim G$. For example, if both maximal diagonal entries are $\widetilde O(n/d)$ and $\dim G=\widetilde O(n)$, then $\widetilde O(n^3/d)$ further probes suffice. This is near-linear up to $n=\widetilde O(d^{2/3})$. The test, or (1) on smaller row spaces, can be repeated as new action becomes known. None of these estimates guarantees that an arbitrary cheap transcript has those parameters.

## A raw sign example with a sparse unknown orthogonal matrix

Let $q$ be a power of two, $n=q^3$, $k=q^2$ and $d=q^4$. Use rows $(x,z)$ and columns $(y,w)$ with $x,y\in\mathbb F_q^2$ and $z,w\in\mathbb F_q$. Partition the $n^2$ positions into $q$ sets
$$
 E_s=\{z-w=x\cdot y+s\},\qquad s\in\mathbb F_q .
$$
Each has $k$ positions in every row. Distinct rows of one set have at most $q$ positions in common. At equal $x$ and unequal $z$ they are disjoint. For unequal $x$ the possible $y$ form one affine line.

There are orthogonal signings $C_s$ on each $E_s$, with zero elsewhere and $C_s C_s^\top=kI$. Choose a linear map $T$ on $\mathbb F_q^2$ without an eigenvector over $\mathbb F_q$, for instance multiplication by an element of $\mathbb F_{q^2}\setminus\mathbb F_q$. Use the sign $\chi((Tx)\cdot y)$ for a nontrivial additive character $\chi$ of $\mathbb F_q$ taking values $\pm1$. For unequal $x,x'$ the linear forms given by $x-x'$ and $T(x-x')$ are independent. Thus the sign products on the intersection line sum to zero. At $q=2$ one may take $T(x_1,x_2)=(x_2,x_1+x_2)$ and $\chi(y)=(-1)^y$. Each of eight rows then has four positions, and two intersecting rows cancel on exactly two positions.

Keep $C_s$ public except for $s=0$. Allow **any** orthogonal signing on $E_0$. With the raw order-$q$ Walsh columns $u_s$ indexed by field elements, supply only scalar entries of the raw matrix
$$
                   A=\sum_s C_s\otimes(u_s u_s^\top).
$$
The supports partition the positions, so all entries are signs. Orthogonality of the Walsh columns gives $AA^\top=kq^2 I=dI$. Reading one sign in $C_0$ costs one physical read, and knowing $C_0$ determines the whole table.

Apply (2) to the order-$n$ matrix $C_0$. The coordinate space of each row support has dimension $k$ and the squared projection of any other row onto it is at most $q$. Thus $h_j=q/k$ suffices, giving $O(nq\ln^2(2n))=O(d\ln^2(2d))$ deterministic probes. Reading all $nk=d^{5/4}$ positions of the unknown support would cost more. The support and public pieces are part of the promise. The argument applies regardless of how many orthogonal signings this support admits.

The remaining question for unrestricted tables is whether cheap adaptive probes can create the small off-diagonal projections in (1) or another sampler satisfying (3). With no information at all $V_i=\mathbb R^d$ and (1) requires $h_j=1$ for $d>1$. Nor does a [small number of paths for each fixed table](pooling-tail.md) by itself give common bounds on the address probabilities across tables. The result gives a stopping criterion and a deterministic way to finish in probes when it applies.
