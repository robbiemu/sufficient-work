# Correlated rounding can separate identical products and identical Grams

Two encodings can have the **same Gram of every source weight row and every source input column together**, the same grid and the same coordinates to randomize, yet different attainable losses. At a second-task ceiling $b\ge0$ the first optimum in our example is zero in one instance and $(2-b)_+$ in the other. The result holds even with independent rounding **within each input block**. It gives an obstruction to a spectral answer to [Sao et al., OP4](https://arxiv.org/html/2609.05641v1#S10) in fixed coordinates. The quantizer must also know how the axes meet the grid.

## Contract and general reduction

Use the identity inner and outer transforms. All coefficients are in $[-1,1]$ on input. Use scalar adjacent unbiased rounding on $\{-1,0,1\}$, with grid points unchanged and no clipping or overload. Send every scalar in two bits, including deterministic entries, at cost $2k(m+n)$ for a shared $m\times k$ matrix and $n$ total input columns. The codebooks, shapes, split, order and multiplication rule are public. One joint sender knows all factors. It may draw correlated labels privately. The decoder gets the labels, never the law or any other instance information. Expected losses are squared Frobenius errors in the two products against their unrounded targets, with the same rounded weight used for both.

Take $M\in\{0,\pm1\}^{m\times n}$. Split its columns between tasks. Set
$$
           A=[I_m/2,\ -|M|],\qquad B=\begin{bmatrix}M\\ I_n/2\end{bmatrix}.
$$
The absolute value is entrywise. In the two stochastic diagonals the errors are $X_i/2,Y_j/2$, with each sign fair. The product error at $(i,j)$ is
$$
              (M_{ij}X_i-|M_{ij}|Y_j)/2 .                         \tag{1}
$$
There is no product of two random entries. The target $(M-|M|)/2$ is attained in expectation for every coupling. The coordinate loss is zero on a nonedge and is the probability of a violation $X_iY_j\ne M_{ij}$ on each edge. Deterministic matched zero columns and rows may be added to the inner dimension without affecting (1). They still cost bits.

With **only scalar marginals** the entire attainable loss set is the convex hull of the task violation counts over sign assignments. To implement a vertex, take one assignment or its simultaneous negative with equal probability. Both have identical counts. For a dense sign table the coordinate losses are the affine image of the convex hull of $xy^\top$ for sign vectors $x,y$. This statement does not give a volume bound on its projection to two costs. A positive semidefinite matrix of proposed correlations can enlarge this hull.

With a **prescribed input law for each task**, require the corresponding projections of the joint law to have those marginals. The [original transport program](../../tc-overnight/shared/theory/shared-correlated.md) applies exactly since there is only one fair choice per weight row. For independent fair signs within each task one can optimize a price $t,1-t$ especially simply. Given the two sign lists $y_1,y_2$, choose each weight sign separately to minimize its weighted disagreement. Its optimal contribution is half its weighted degree minus half the absolute value of its signed weighted sum of neighbors. Couple the two input words to minimize the expectation of the sum of these contributions. Simultaneously negating the words and all weight signs and mixing equally preserves both input laws and makes every row fair. This proves sharpness at every price. With two equally long lists and uniform inputs, the coupling is a doubly stochastic table times the uniform mass. A minimum occurs at a permutation, as follows by alternating a small amount around any positive cycle and iterating on an optimal face until the support is a forest. A doubly stochastic forest is a matching by leaf elimination. The algorithm can be exponential in the number of columns. The special cases below avoid that enumeration.

## Same full source Gram, different answer

Use four rows and four input columns indexed from 0. Assign columns $0,2$ to task one and $1,3$ to task two. Define two sign tables
$$
 P=\begin{pmatrix}
 -1&1&0&0\\ 1&-1&0&0\\ 0&0&1&1\\ 0&0&1&1
 \end{pmatrix},\qquad
 Q=\begin{pmatrix}
 -1&0&0&1\\ 0&-1&1&0\\ 0&1&1&0\\ 1&0&0&1
 \end{pmatrix}.
$$
In the first instance take $(M,N)=(P,Q)$. In the second interchange them. Use $k=16$ and
$$
 A_M=[I_4/2,-|M|,-|N|,0],\qquad
 B_M=\begin{bmatrix}M\\ I_4/2\\0\\N\end{bmatrix}.
$$
The cost is **256 bits** per instance. Both $A_M A_M^\top$ and $B_M^\top B_M$ are unchanged by the swap. The product is always $\operatorname{diag}(-1,-1,0,0)$. These are all four blocks of the Gram of $[A_M^\top,B_M]$. Even the random locations and the eight fair scalar laws coincide. The deterministic labels are part of the message, and their locations and signs in the grid matter.

In $P$, both complete two-by-two components have positive sign product. Give $Y_0,Y_2$ independent fair values, take $Y_1=-Y_0$ and $Y_3=Y_2$, and propagate the row signs from either column in their component. Every relation holds. In $Q$ each component has negative sign product. On any draw, multiplying the four requested equalities in one component gives $1=-1$. At least one violation in each is compulsory. Conversely choose just one edge per component to violate, placed in either desired task. Flipping those two requested signs makes both cycles consistent. Draw one independent root sign per component and propagate the rest. This construction preserves both uniform two-bit input marginals, even when mixing the choices. It attains both endpoints $(0,2),(2,0)$ and their segment. Hence for $b<0$ both problems are infeasible, and otherwise
$$
                  D^*_{1,P}(b)=0,\qquad D^*_{1,Q}(b)=(2-b)_+ .
$$

The example also prevents a uniform multiplicative estimate based on these source Grams even when both optima are positive. Take any number of disjoint copies and append the same one frustrated mixed four-cycle in both instances. At $b=0$ the two first losses become $1$ and $1+2s$ for $s$ copies. Use independent component roots. Every zero in the resulting larger matrices is still charged. Equality of the joint Grams implies the two source tuples are related by an orthogonal change of the inner basis, by extending the isometry of their spans. Allowing the encoder to apply an arbitrary free inner orthogonal transformation would therefore remove this separation. The lower bound is specifically for **fixed grid coordinates**.

## Two all-budget laws with different input assumptions

**Cactus support.** In the row-column graph require each edge to lie on at most one simple cycle. Use only scalar marginals. Count negative-sign-product cycles entirely in task one, entirely in task two or mixed, obtaining $c_1,c_2,r$. Then
$$
 b<c_2\ \Longrightarrow\ \text{infeasible},\qquad
 D_1^*(b)=c_1+(r+c_2-b)_+\quad(b\ge c_2).
$$
Each negative cycle needs a violation, and those requirements use disjoint edges. Choose one edge to violate on every negative cycle, none elsewhere. After flipping those relations the product around each cycle is positive. Assign one sign at a root of each connected component and propagate down a spanning tree. Every off-tree relation holds by its fundamental cycle. Global sign symmetrization gives fairness. Placing all mixed violations in either task and mixing gives every useful budget. The argument tolerates cycles sharing vertices. Recognizing a cactus and finding its cycles by a depth-first traversal takes linear work in its support after reading the factor structure. In general $c_1,c_2,r$ need not suffice when cycles share edges.

**Independent input signs within each task.** Suppose now every row has degree at most two. Each two-edge row requests a relation between two input vertices with sign the product of its two edge signs. A failed relation costs one violation which can be placed at either endpoint. Satisfied relations can be free. Singletons and empty rows need no cost. A same-task relation fails with probability exactly $1/2$ by the prescribed law. Let $a_i$ be half the count of such rows in task $i$.

Form the multigraph of the remaining, cross-task relations. Assume maximum degree at most two in this graph. The **minimum total expected number of failed cross relations** is $R$, the sum of the following costs over components.

| Component | Cost |
| --- | ---: |
| Path of $\ell$ edges | $\lfloor\ell/2\rfloor/2$ |
| Cycle of $\ell\ge4$ edges | $\ell/4$ |
| Parallel pair of equal signs | $0$ |
| Parallel pair of opposite signs | $1$ |

Indeed on each two-edge path the distinct endpoints are independent fair signs in the same task. Half the time their relation is wrong, forcing at least one of the two edges to fail. Pair consecutive edges disjointly along each path or cycle. A cycle is even because cross edges are bipartite. The two-edge parallel case follows by direct inspection. For attainment match alternate edges, choosing a maximum matching on each path. Give each matched pair its required relative sign and one independent fair root. Give unmatched vertices fresh roots. Adjacent vertices left connected by a nonmatching edge outside the parallel case belong to distinct roots. They disagree with the requested relation with probability $1/2$. Each task sees exactly independent fair input signs. Assign row signs to satisfy both incident edges when possible, otherwise put the violation in the chosen task. The law can again be symmetrized. Therefore
$$
 b<a_2\ \Longrightarrow\ \text{infeasible},\qquad
 D_1^*(b)=a_1+(R+a_2-b)_+\quad(b\ge a_2).
$$
These counts and component checks take linear work after the graph is given. On an all-positive alternating four-column cycle, scalar marginals permit zero loss. Independent within-task input signs force total loss at least one. This distinction changes the answer even with no frustrated cycle.

[Why a Gram relaxation misses the curve](relaxation.md) · [Exact product and assignment replay](check.py) · [Transcript](check.txt). Run `python3.11 -B artifacts/tc-followup/coupling/check.py`. The two-cycle matrices and the compact example are enumerated over all sign assignments. The independent-input tests compare 25 price minima on small paths and cycles as well as both stacked-Gram instances. These tests are illustrative checks alongside the proofs. They imply no trained-model runtime savings.
