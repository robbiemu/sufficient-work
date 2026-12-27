# Biased rounding on graphs of treewidth two

One rounded row feeds two deterministic ternary maps. Each column touches two coordinates. For every choice of means and nonnegative loss weights, the entire lower boundary on a graph of treewidth at most two follows from **one bound per edge and one bound per negative cycle**. Cycles can share edges. A complete graph on four coordinates already allows a gap. Several paths between the same two terminals admit a short explicit list of frontier points.

This is a fixed-axis case of [OP4](https://arxiv.org/html/2609.05641v1#S10) under the [deterministic column plan](../../plans/deterministic-words.md). The graph foundations are classical. See [Barahona and Mahjoub on cut polytopes](https://www.lamsade.dauphine.fr/~mahjoub/Papers/BM86.pdf) and [Weller, *Characterizing Tightness of LP Relaxations by Forbidding Signed Minors*, Theorem 10](https://api.repository.cam.ac.uk/server/api/core/bitstreams/d7ebf8f3-5db2-4a82-b18c-b6555447d26b/content) for a finer test involving the signing. Below we give a direct construction for small bags and derive the expected losses and budget curves.

## Model and single-column cost

For $x\in[-1,1]^k$, write $p_i=x_i-\lfloor x_i\rfloor$. Round to $\lfloor x_i\rfloor+U_i$ with $U_i$ a bit of mean $p_i$. Grid points are fixed. One encoder knows both maps and may use any joint law of the bits. Use the same realization in both products. There is no clipping, axis change, or prescribed joint row law. Send all fields in two bits each, including fixed entries and zeros. For $n$ columns in total this costs $2k(1+n)$ bits. The split, dimensions and grid are public. Private sampling and choosing the law take additional work. The decoder receives just the labels. The budget caps an expectation.

A column $e$ has signs $\alpha,\beta$ on distinct coordinates $i,j$. Make an undirected edge of sign $s_e=-\alpha\beta$. Keep parallel edges. Put $f_+(u)=u$, $f_-(u)=1-u$, and define
$$
 q_e=\Pr\{U_i\ne f_{s_e}(U_j)\},\qquad
 d_e=|p_i-f_{s_e}(p_j)|,\qquad h_e=d_e(1-d_e).
$$
The product has the correct mean automatically. Up to an overall sign the error is $U_i-f_{s_e}(U_j)$ minus its mean. Its expected square is
$$
                         q_e-d_e^2=h_e+(q_e-d_e).                 \tag{1}
$$
The Fréchet lower bound $q_e\ge d_e$ follows by taking the absolute difference of the means. A common uniform threshold for $U_i$ and $f_{s_e}(U_j)$ attains it on this edge. The floor $h_e$ is exactly the adjacent-integer interpolation loss, since integer shifts and reflections preserve that loss. Sum (1) with weights $w_e\ge0$ over edges $E_t$ of task $t$ to obtain $D_t$. Unit weights give the squared Frobenius losses.

## Which upper bounds on the violations are feasible?

A tree decomposition puts vertices in bags on a tree. Each vertex occurs on a nonempty connected subtree and every edge has both endpoints in some bag. Treewidth at most two means bags of size at most three. A negative cycle has sign product $-1$. Include simple cycles made of two distinct parallel edges.

**Claim.** On such a graph there is a law with $q_e\le y_e$ for every edge exactly when
$$
                y_e\ge d_e,\qquad
                \sum_{e\in C}y_e\ge1\quad(C\text{ negative}).       \tag{2}
$$
Necessity holds on every graph. Each realization violates at least one relation on a negative cycle, since following them all would complement the starting bit. These are conditions on caps. For instance two identical edges always have equal actual $q_e$, even if their caps differ.

### Complete the pair laws

Use $y_e$ as lengths. Adjoin a fixed bit $0$ at a new vertex $\star$, linked to every $i$ by edges of signs $+,-$ and lengths $p_i,1-p_i$ respectively. Along any walk of sign $s$ from $i$ to $j$, its length is at least $|p_i-f_s(p_j)|$ by the triangle inequality and the two isometries $f_\pm$. Hence a negative cycle through $\star$ has length at least one. Every negative closed walk does too, by splitting at repeated vertices and discarding positive backtracks.

For every pair $i,j$ appearing together in a bag, do the following once. Compute the shortest lengths $L_+,L_-$ of walks from $i$ to $j$ of the two signs in the current graph. One can keep two copies of each vertex for the running sign. Concatenating one walk with the reverse of the other gives $L_++L_-\ge1$. Choose
$$
              \max(0,1-L_-)\le z_{ij}\le\min(1,L_+).
$$
Add edges of signs $+,-$ with lengths $z_{ij},1-z_{ij}$, keeping all old edges. Each length is at most every older cap of the same sign on this pair. A negative simple cycle using just one new edge needs an old walk of opposite sign. Using both gives the two-edge cycle of length one. The condition on negative closed walks is thus preserved.

Interpret $z_{ij}$ as $\Pr(U_i\ne U_j)$. The negative triangles with $\star$ give
$$
 |p_i-p_j|\le z_{ij}\le 1-|p_i+p_j-1|.
$$
This specifies a valid pair law with $m_{ij}=\Pr(U_i=U_j=1)=(p_i+p_j-z_{ij})/2$.

### Make each bag and glue

In a triple $i,j,k$, negative triangles give $z_{jk}\le z_{ij}+z_{ik}$ and its permutations, and $\sum z\le2$ over the three pairs. Choose the mass $r$ of $111$ between
$$
 \max\bigl(0,\ \max_i(m_{ij}+m_{ik}-p_i)\bigr)
 \quad\text{and}\quad
 \min\bigl(\min_{ij}m_{ij},\ 1-\sum p+\sum m\bigr),
$$
where $j,k$ in the inner maximum are the other vertices. These bounds express nonnegativity of the eight cells. The masses for exactly the pair $ij$, just $i$, and no ones are respectively $m_{ij}-r$, $p_i-m_{ij}-m_{ik}+r$, and $1-\sum p+\sum m-r$.

The upper endpoint is nonnegative since $1-\sum p+\sum m=1-\sum z/2$. Each lower term $m_{ij}+m_{ik}-p_i$ is at most $m_{ij},m_{ik}$ by the pair laws, at most $m_{jk}$ by the triangle inequality, and at most $1-\sum p+\sum m$ by $m_{jk}\ge p_j+p_k-1$. Thus the interval is nonempty.

Contract adjacent bags when one contains the other, retaining the larger bag. Draw a root bag, then each child conditionally on its intersection with its parent. This intersection contains at most two vertices and includes every vertex of the child previously drawn. Both laws agree there, including on all zero cells, which never need conditioning. This realizes all chosen pair laws and proves the claim.

Each remaining bag introduces a fresh vertex, so there are at most $k$ bags. One can optimize at a single budget with at most eight probabilities per bag, matching overlap tables, normalization and the prescribed means. Read each column cost from any bag containing its edge. This linear program avoids listing the cycles. Alternatively (2) has a shortest-walk separation test by checking the distance between opposite copies of each vertex after checking the edge bounds.

## Every budget by cycle packing

Write $H_t=\sum_{e\in E_t}w_e h_e$, $r_C=(1-\sum_{e\in C}d_e)_+$ for the negative cycles, and $b=B-H_2$. The exact minimum of $D_1$ under $D_2\le B$ is
$$
 H_1+\min_{\xi\ge0}\left\{\sum_{e\in E_1}w_e\xi_e\ \middle|\quad
 \sum_{e\in C}\xi_e\ge r_C\ \text{for every }C,\quad
 \sum_{e\in E_2}w_e\xi_e\le b\right\}.                              \tag{3}
$$
Any law gives $\xi=q-d$. Conversely use caps $d+\xi$ and the construction above. Nonnegative weights ensure both costs are at most the proposed ones. Every coordinatewise minimal feasible cap is attained exactly. In particular a vertex $y$ of (2) is minimal, since a strictly smaller feasible vector $y'\le y$ would make $y$ the midpoint of $y'$ and the feasible $2y-y'$.

For task $t$ alone let $M_t$ be the maximum of $\sum_C r_C a_C$ using only negative cycles contained in $E_t$, with $a_C\ge0$ and $\sum_{C\ni e}a_C\le w_e$. Finite linear programming duality gives its separate minimum $H_t+M_t$. All other cycles can be covered by putting one unit on each edge outside $E_t$. Thus $B<H_2+M_2$ is exactly the infeasible range. For every feasible $B$, the dual of (3) gives
$$
 H_1+\max_{\lambda,a\ge0}
 \left\{\sum_C r_C a_C-\lambda b\ \middle|\quad
 \sum_{C\ni e}a_C\le
 \begin{cases}w_e&e\in E_1,\\ \lambda w_e&e\in E_2.\end{cases}\right\}. \tag{4}
$$
Thus in treewidth at most two all individual column floors are compatible exactly when every $r_C=0$. For fair bits and edge-disjoint cycles the unit-weight formula reduces to the [cactus counts](../README.md#two-all-budget-laws-with-different-input-assumptions). With shared edges, paying one excess can cover several deficits.

On any graph, compatibility of all column floors on **every** row is equivalent to absence of negative cycles. Necessity follows by testing $p_i=1/2$. For sufficiency propagate signs $g_i$ from one root per component so that $g_i g_j=s_e$. All path choices agree by the cycle condition. Draw bits $V_i$ at thresholds $f_{g_i}(p_i)$ on one common uniform variable and set $U_i=f_{g_i}(V_i)$. Now $q_e=\Pr(V_i\ne V_j)=d_e$.

## A list of frontier points for parallel paths

Suppose the graph consists of $P$ internally disjoint paths between $a,b$, including possible direct edges. Use a central bag $\{a,b\}$ and attach each path as a chain of edge bags augmented by $a$, starting at the $b$ end. Pin $q=\Pr(U_a\ne U_b)$ in $[|p_a-p_b|,1-|p_a+p_b-1|]$ by adding two direct caps $q,1-q$ of signs $+,-$. They force equality since the two violation probabilities sum to one.

For path $J$ write $s_J$ for its sign product and $l_J=\sum_{e\in J}d_e$. With $q_+=q$ and $q_-=1-q$, the only excess requirements left are
$$
              \sum_{e\in J}\xi_e\ge R_J(q)=(q_{s_J}-l_J)_+ .
$$
Indeed each follows by using the opposite direct sign. Any negative cycle formed by two original paths is then covered since their required total lengths sum to one.

For each path retain the cheapest weight $u_{Jt}$ in each available task. A zero weight anywhere pays that path's excess for free. For positive weights start by charging each path to task one if available, otherwise to task two. Transfer mixed paths to task two in decreasing order of $u_{J1}/u_{J2}$, saving $u_{J1}R_J$ at cost $u_{J2}R_J$ per full transfer. This is fractional knapsack since the excess can split freely. An exchange from a smaller saving per unit budget to a larger one proves the ordering.

Evaluate only the interval endpoints and the hinge knots $l_J$ for positive paths or $1-l_J$ for negative paths that lie inside. At every fixed nonnegative price pair the optimum for given $q$ is a sum of $R_J(q)$ times the cheapest priced weight on each path, plus the priced floors. This is affine between knots. Consequently the lower convex hull of at most $(P+2)(P+1)$ points, including the start and each full transfer at each knot, gives every budget.

All these points are attainable. On a path with $R_J>0$, the proposed caps sum to $q_{s_J}$, the lower bound on the sum of the actual violations with this terminal law. Hence (2) realizes each cap exactly. On every other path the caps are the edge floors. Mixing neighboring laws gives the segments. This uses the [finite-knot idea](../../../tc-overnight/shared/theory/shared-correlated.md#binary-weight-rows-and-two-levels-of-preference) with the terminal pair law as parameter.

## Two triangles sharing an edge

Take five sum columns on pairs $02,12,03,13,01$. Only $01$ is in task one. This costs 48 bits. With unit weights and common $p\in[0,1/2]$, each negative triangle needs excess $r=(6p-2)_+$. Paying $z\in[0,r]$ on $01$ leaves $r-z$ on each wing. Thus $B<H_2$ is impossible and otherwise
$$
                 D_1^*(B)=H_1+\bigl(r-(B-H_2)/2\bigr)_+ .
$$
At $p=1/3$ both floors hold. At $p=1/3+\epsilon$ with $0<\epsilon\le1/6$, keeping task two at its floor costs task one an extra $6\epsilon$. For $p\le1/3$ put mass $p$ on each of $1000,0100,0011$ and use $0000$ for the remainder. For $1/3\le p\le1/2$ the endpoint laws in vertex order $0123$ are

| Excess paid on | Mass $3p-1$ | Mass $1-2p$ | Mass $1-2p$ | Mass $p$ |
| --- | --- | --- | --- | --- |
| $01$ | $1100$ | $1000$ | $0100$ | $0011$ |
| $02,03$ | $1011$ | $1000$ | $0011$ | $0100$ |

For unequal means take $x=(2/5,-1/2,1/3,-1/4)$ with weights $(3,6,1,4,3)$ in the displayed edge order. Now $(H_2,H_1)=(919/400,27/100)$ and the two deficits are $7/15,1/2$. Paying $z$ on the shared edge costs $3z$ and leaves task two with minimum excess $3(7/15-z)_++(1/2-z)_+$. The vertices in excess coordinates $(D_2-H_2,D_1-H_1)$ are
$$
                    (0,3/2),\quad(1/30,7/5),\quad(19/10,0).
$$
The two slopes are certified in (4) by $(\lambda,a_{012},a_{013})=(3,0,3)$ and $(3/4,9/4,3/4)$.

## Three triangles and a compulsory second-task excess

On vertices $0,\ldots,4$ take the seven sum columns $ij$ with $1\le j-i\le2$. The bags $012,123,234$ form a chain. Put $12,23$ in task one and the other five edges in task two. Use unit weights, 80 bits and a common $p\in[0,1/2]$. The negative cycles are the three triangles of deficit $r=(6p-2)_+$ and the outer pentagon $01342$ of deficit $s=(10p-4)_+\le r$.

Write $X=D_1-H_1$ and $Y=D_2-H_2$. The pentagon, the two outer triangles together and all three triangles together respectively give
$$
                  Y\ge s,\qquad X+Y\ge 2r,\qquad 2X+Y\ge 3r .
$$
For a proposed first excess cap $X\ge0$, allocate $X/2$ on each shared edge, $(r-X/2)_+$ on each of $01,34$ and $(r-X)_+$ on $13$. Increase the last allocation if needed to meet the pentagon bound. These caps cost $\max(s,2r-X,3r-2X)$ on task two. Thus for $b=B-H_2<s$ the budget is impossible, and otherwise
$$
                  D_1^*(B)=H_1+\max(0,2r-b,(3r-b)/2).
$$
At $p=9/20$ the vertices in $(Y,X)$ are $(1/2,9/10),(7/10,7/10),(21/10,0)$. Checking triangles alone would miss the first budget threshold.

## The first graph where the test can fail

Add $23$ to obtain $K_4$. Use all sum columns, unit weights, any split with both tasks present, and common $p\in[1/4,1/3]$. This costs 56 bits. Every $d_e=1-2p\ge1/3$, so (2) permits all floors. In fact, for $Z=\sum U_i$,
$$
 \sum_e(q_e-d_e)=2\sum_{i<j}\Pr(U_i=U_j=1)
                =2\mathbb E\binom Z2\ge 2(4p-1).
$$
Choose any edge and put mass $4p-1$ on its pair of ones, mass $1-3p$ on each of its two endpoint singletons, and mass $p$ on each other singleton. This puts all excess on the chosen edge. Hence for $B\ge H_2$ the exact first loss is $H_1+(2(4p-1)-(B-H_2))_+$, with smaller budgets infeasible. The gap starts continuously at $p=1/4$.

**Uniform graph criterion.** The test works for all signings and means exactly on graphs without a $K_4$ minor. Such a minor consists of four disjoint connected vertex sets joined pairwise by edges. Given these sets, give them four distinct colors and color remaining vertices arbitrarily from the same palette. Request equality within colors and differences across colors. Every negative cycle changes colors at least three times. The preceding means with $1/4<p\le1/3$ again pass (2) at the floors. Attaining them forces identical bits inside each of the four connected sets and forbids simultaneous ones in any two. Their four representative means sum to more than one, a contradiction.

For completeness, a graph without that minor has a decomposition as used above. Ignore edge multiplicities. Proceed by induction, using a single bag up to three vertices. If no set of at most two vertices disconnects a larger graph, every degree is at least three. Delete a vertex $v$ and find a cycle in the remainder, which has minimum degree at least two. The component of $v$ outside that cycle in the original graph has at least three neighbors on it, since fewer would form a separating set. Partition the cycle into three connected arcs containing one selected neighbor each. They and the component give the forbidden minor.

Otherwise choose an inclusion-minimal separating set $S$ of size at most two, possibly empty. Each vertex in $S$ has a neighbor in every component of its complement by minimality. For each component use its induced graph together with $S$, making $S$ a clique. The extra edge when needed comes by contracting a path through another component, so each smaller graph is a minor. Apply induction, then connect the trees at bags containing $S$. This proves the uniform criterion. A particular signing can remain easy on a larger graph.

## Exact replay and scope

From the repository root run

~~~sh
python3.11 -B artifacts/tc-followup/coupling/trees/check.py
~~~

The [script](check.py) projects raw product losses over all basic laws of four bits. The five independent equations for mass and means allow enumeration of the $\binom{16}{5}$ possible bases, including degenerate solutions. A separate calculation enumerates cover vertices by choosing the positive coordinates and equally many independent tight cycle rows. The [transcript](check.txt) compares 343 complete lower hulls against both the cover and the path list, including both signs, duplicate pairs, a missing diagonal, a deterministic coordinate and a zero weight. It reconstructs laws at 1,125 cover vertices and 343 loose cap systems. On $K_4$ it checks all 62 splits using both tasks at each of $p=1/4,5/16,1/3$.

For the five-bit chain, averaging a law with its reversal preserves the common means and both costs. This leaves 20 word orbits, with one mass equation and three means after identifying reflected coordinates. The script projects these laws at five common means, including the ties $p=1/3,2/5,1/2$. All arithmetic is rational.

This treats a free joint law of the shared rounded row. Prescribing that law, imposing streaming, or changing the grid or maps changes the feasible problem. A remaining question is whether an explicit polynomial bound on the number of useful budget vertices extends from parallel paths to arbitrary graphs of treewidth two.
