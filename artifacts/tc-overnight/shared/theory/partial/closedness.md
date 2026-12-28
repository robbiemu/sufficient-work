# When width two suffices on a partial table

Working note for `artifacts/tc-overnight/shared/theory/source-rank.md` at `40977a9`. Independent review pending.

Expand each occupied weight index into its scalar rows and each private index into its scalar columns. A positive block gives every edge between the corresponding two groups. Let $G$ be this finite simple bipartite graph. Write
$$
  P_k(G)=\{(z_x^\top z_y)_{xy\in E(G)} : z_v\in\mathbb R^k\}.
$$
This is the set of real edge tables admitting a completion of rank at most $k$. The words are free real matrices. Stacking the row vectors into the weight words and the column vectors into the private words introduces no further constraint. Closedness below uses the ordinary Euclidean topology. Different components use disjoint vectors, so their sets form a Cartesian product. A complete bipartite component contributes a closed determinantal set. Ignore isolates.

The earlier component test in `source-rank.md` is sharp when all block heights and widths are at least $k$. The first theorem below also covers scalar rows, arbitrary scalar supports, and mixed block widths at $k=2$. The second covers arbitrary $k$ on components with one side of size $k+1$. Both concern fixed supports. If all supports of a compact feasible moment set pass a sufficient closedness test, the limiting argument of `source-rank.md` gives attainment at each feasible budget. A failed test by itself does not determine a given source's optimum.

## Width two

Call a vertex high when its degree is at least three. In every component other than a complete bipartite graph, test for a simple cycle with a marked edge such that **all vertices except possibly the two endpoints of that edge are high**. Degrees are measured in the original graph.

**Theorem 1.** $P_2(G)$ is closed exactly when no tested component contains such a cycle. Every tested component passing the test admits **every** edge table at width two.

There is a linear time test on adjacency lists. On a tested component take the subgraph induced by the high vertices. Reject a cycle there. Label the trees of this forest, including singletons. Reject a path of length two or three whose endpoints belong to the same tree and whose internal vertices are low, meaning degree at most two. Indeed a marked cycle has zero, one or two low vertices, consecutive in the last case. Conversely each rejection gives a marked cycle, closing a short path by the unique tree path when needed. A scan of low vertices and low-low edges suffices, since each has at most two neighbors per low vertex. Complete components are recognizable by edge counts and part sizes.

### Why every table works on a passing component

If there are no high vertices, give the row vertices pairwise independent directions $(1,t_x)$ with distinct $t_x$. Each column solves at most two independent equations. Otherwise assign nonzero vectors on each high tree from a nonzero root outward. For a parent $a\ne0$ and prescribed product $s$, the equation $a^\top x=s$ always permits a nonzero child. Rotate each tree rigidly, one tree at a time, avoiding parallelism and perpendicularity with vectors in preceding trees. Each pair forbids only finitely many angles and the prescribed products within the tree are unchanged.

Deleting the high vertices leaves paths, possibly singletons. A cycle of lows would be a separate component. Each path has at most two edges back to the high vertices. With one such edge extend the nonzero construction from that end. With two, include the endpoint high vertices to form a chain of length $d$ edges, with fixed nonzero endpoint vectors $a,b$. The endpoint vertices can coincide on a longer chain.

* If $d=2$, the endpoints lie in distinct trees, so the single unknown solves two independent equations.
* If $d=3$, the endpoints again lie in distinct trees, so $a^\top b\ne0$. Choose the first internal vector $x$ satisfying the first product with $a$ and independent of $b$. The solution line has direction $a^\perp$, different from $\operatorname{span}(b)$. The remaining vector solves two independent equations with $x,b$.
* If $d=4$, choose the middle vector independent of each endpoint. The other two vectors each solve two independent equations. For $d>4$ extend by nonzero vectors from the first end until four edges remain.

Different chains share only already assigned high vertices. The constructions therefore assemble simultaneously, even when prescribed products vanish.

### Why a marked cycle obstructs closedness

Take a shortest marked cycle in a tested component. It has no chord. A chord splits it into shorter cycles, and at least one still qualifies, since all low vertices, if any, lie on the same marked edge. Orient the marked edge as $ab$, interchanging the parts if helpful. We can arrange that **every interior vertex of the remaining path** has a neighbor outside the cycle, and that for interior vertices on $a$'s side some such neighbor is outside $N(a)$.

Here are the details of that choice. Every interior vertex is high and chordlessness gives the first property. If a low endpoint exists, take it as $a$. It has no outside neighbors. If all cycle vertices are high and the length is at least six, any shared outside neighbor of $a$ and a distinct vertex on its side would close their shorter arc into a strictly shorter qualifying cycle. That outside neighbor is its only possible low vertex.

For length four, label the two sides $\{a,x\},\{b,y\}$ with $x,y$ high. If one side has unequal neighborhoods, put that side first and choose $x$ so $N(x)\setminus N(a)\ne\varnothing$, retaining $x$ high. If a swap is needed, the new $x$ has strictly larger degree than the old one. If every qualifying four-cycle has equal neighborhoods on each side, this component is complete. Indeed all four vertices of the given cycle are then high. Each neighbor of $b$ also meets $y$, so using it in place of $a$ forces its neighborhood to equal $N(x)$. Likewise every neighbor of $x$ has neighborhood $N(y)$. These two sets form an entire complete component, excluded from the test.

Set $z_a=e_1/\epsilon$, $z_b=e_2+\epsilon e_1$. Other cycle vertices on $a$'s side receive $e_1$, those opposite receive $e_2$. Outside the cycle use $e_2$ on $a$'s side. On the opposite side use zero for neighbors of $a$, and $e_1$ elsewhere. As $\epsilon\downarrow0$, all observed products converge. The marked edge has value one, the remaining path has zeros in the limit, and every interior path vertex has an outside edge of value one. Every cycle vector would therefore have to be nonzero in an exact realization. Orthogonality along an odd number of path edges in the plane forces the two endpoint vectors to be perpendicular, contradicting the marked edge. Other components can be set to zero. This proves Theorem 1.

## One more row than the width

**Theorem 2.** Suppose there are $r=k+1$ scalar rows. A column is full when it meets every row. The closure of $P_k(G)$ consists exactly of tables whose full columns together have rank at most $k$. The set $P_k(G)$ fails to be closed precisely when some order $i_1,\ldots,i_r$ of the rows and distinct columns $j_1,\ldots,j_r$ satisfy
$$
   N(j_s)\supseteq\{i_s,\ldots,i_r\}\qquad (1\le s\le r)
$$
with at least one selected column nonfull. The same statements hold after transposing. They apply component by component. A side of size at most $k$ permits all data.

To prove the closure statement, necessity follows from minors. Conversely take a unit left null vector of the full columns. Approximate it by unit vectors with every coordinate nonzero. Project the full columns orthogonally off the approximating vectors. In each partial column retain all observed values and solve for one missing entry to obtain the same orthogonality. These completions have rank at most $k$ and their observed entries converge to the given table.

For the displayed pattern put ones at the selected pivots $(i_s,j_s)$ and zero elsewhere on the support. Any completion contains a triangular submatrix with determinant one in the indicated order. At most $k$ full columns are nonzero, placing the table in the closure.

For the converse there is an exact test on a specified table. Start with the set $T$ of all rows. Consider the span in $\mathbb R^T$ of the restrictions of columns covering $T$. If this span contains a coordinate vector $e_i$, delete $i$ from $T$ and repeat. Indeed every possible common left null vector supported inside $T$ must vanish at $i$. If the procedure stops with nonempty $T$, the orthogonal complement of the span contains a vector nonzero at every coordinate of $T$. A real vector space cannot be covered by finitely many proper coordinate hyperplanes. Extend the vector by zero off $T$. In each column failing to cover $T$, solve at a missing coordinate in $T$ as before. Thus the procedure empties $T$ exactly when completion is impossible.

Suppose it empties $T$ on a table in the closure. At the outset discard redundant full columns, keeping at most $k$ that span the others. At each deletion express $e_i$ in the current covering columns and select one with nonzero coefficient as its pivot. Retire this column. After deletion the relation restricts to zero, so the retired column is redundant on the remaining rows and on every later subset. Inductively this preserves the needed span at every stage, including when new columns become available. The $r$ distinct pivots yield precisely the displayed pattern and at least one must be nonfull.

## Seven draws with a sharp norm cost

Here $m=n_1=n_2=1$, $k=2$, and the encoders are fixed. Use five weight indices $0,2,4,s,t$, three task-one columns $1,3,f$, and four task-two columns $5,g,h,j$. The word fields cost $3+2+2=7$ bits. Draw the following rows of the table with probabilities in tenths. The last two columns are the true scalar products.

| mass × 10 | $I$ | $J_1$ | $J_2$ | $C_1$ | $C_2$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 1 | 5 | 0 | 1 |
| 1 | 2 | 1 | g | 0 | 1 |
| 1 | 2 | 3 | g | 0 | 1 |
| 1 | 4 | 3 | 5 | 0 | 0 |
| 1 | 4 | f | 5 | 1 | 0 |
| 2 | s | 1 | h | 1 | 0 |
| 2 | t | 3 | j | 1 | 0 |

For a literal source take distinct positive numbers $d_i$ and distinct numerical column labels $c_{t,j}$ in each book. Use $X=(d_I,0)$ and $Y_\ell=(C_\ell/d_I,c_{\ell,J_\ell})^\top$ for $\ell=1,2$. Deterministic encoders read the indicated labels. Each observed block has zero conditional variance. The graph has **no four-cycle**. The marked edge $05$ has target one and the path $0,1,2,3,4,5$ has target zero on every edge. Its four interior vertices meet the respective unit leaves or branches $s,g,t,f$. Exact simultaneous prediction is impossible by planar orthogonality.

Let $F(A)$ be the minimum $L_1$ with $L_2=0$ and each individual decoded vector of Euclidean norm at most $A\ge1$. Then
$$
                   \lim_{A\to\infty} A^8 F(A)=1/30.
$$
In particular the unrestricted first infimum at budget zero is zero and is unattained. This is a statement for these fixed routing rules.

For the upper bound give vertices $0,5$ lengths $A$ and $1,2,3,4$ lengths $1/A$. With $\theta=\arcsin(A^{-2})$, set their angles to $i\pi/2-u_i$, where
$$
 (u_0,u_1,u_2,u_3,u_4,u_5)=(0,0,\theta/3,2\theta/3,\theta,\theta).
$$
Give $s,g,t,f$ length $A$ in the respective directions of $1,2,3,4$. Set $h,j$ to zero. Then $L_2=0$, and only the middle three path products err, each by $A^{-2}\sin(\theta/3)$. Thus $F(A)\le(3/10)A^{-4}\sin^2(\theta/3)$. With a positive second budget use $u_0=\cdots=u_4=0$, $u_5=\theta$ instead. This attains $L_1=0$ with $L_2=1/(5A^4)$, showing why the exact budget matters.

For the lower bound take a minimizer, which exists by compactness and the construction. Write $b_i=\|z_i\|$ and $p_i=z_i^\top z_{i+1}$ for the path products. Put $\eta=\sqrt{10F(A)}$, tending to zero by the upper bound. Each interior vertex meets a target one, with edge mass at least $1/10$, so $b_i\ge(1-\eta)/A$. The endpoints are nonzero since $z_0^\top z_5=1$. Rotate each unit direction by $-i\pi/2$. The absolute determinant of the two endpoint directions becomes $1/(b_0 b_5)$, and successive absolute determinants become $|p_i|/(b_i b_{i+1})$. For unit planar directions the absolute determinant obeys the triangle inequality by the sine addition formula. Since $p_4=0$,
$$
 1\le \frac{A^2}{1-\eta}|p_0|+
        \frac{A^4}{(1-\eta)^2}\sum_{i=1}^3 |p_i|
 \le \sqrt{F(A)}\left(\frac{5 A^4}{(1-\eta)^2}+
              \frac{30 A^8}{(1-\eta)^4}\right)^{1/2}.
$$
The last step uses task-one masses $1/5,1/10,1/10,1/10$ and Cauchy–Schwarz. Taking limits gives the claimed constant.

## Strictly positive targets and larger width

Any nonnegative obstruction above lifts to strictly positive observed entries at width $k+h$ for integer $h\ge1$. Add $h$ full rows and $h$ full columns, use $D=I_h+\mathbf1\mathbf1^\top$ at their intersection and ones on both cross rectangles. Add $h/(h+1)$ to every old observed entry. The Schur complement of $D$ subtracts exactly this offset. An exact width-$k+h$ completion would give a width-$k$ completion of the old target. Conversely every approximating completion lifts by the same operation. Thus the positive target remains a limit with no exact realization. This also works at width two by lifting the width-one three-edge pattern with observed corners $0,1,1$ from `source-rank.md`. The lift is a statement about scalar supports and targets, without an assertion that a given block format or encoder class permits every such support.

The width-two argument uses that the perpendicular space to a nonzero planar vector is a line. In dimension three the odd path alone no longer forces perpendicular endpoints. The larger-width row test and the lift leave open a general characterization when both sides exceed $k+1$ and $k\ge3$.
