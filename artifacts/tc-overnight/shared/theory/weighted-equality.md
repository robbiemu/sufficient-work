# When the sorted singular values price every equal-fold budget

This is a converse to Case A of [the weighted plane note](weighted-planes.md). It also tests equality at a single budget. Assume its two-product model with free deterministic axes, adjacent in-range ternary rounding, one shared weight decode, product unbiasedness and operator norms at most one. Let the two images have exactly $h\ge1$ positive folded principal angles, all equal to $p\in(0,\pi/4]$. The ordinary angles may be complementary. We impose no initial assumptions on the two left Grams beyond these image and scale hypotheses.

For each task put $e_t=D_t-N_t$, $N_t=\|C_t\|_*-\|C_t\|_F^2$, and index **all** positive singular values as
$$
 \lambda_{t1}\le\lambda_{t2}\le\cdots\le\lambda_{t r_t}.
$$
Write $f(x)=\cos x+\sin x-1$ on $[0,\pi/4]$, $w=f(p)$ and $I=f^{-1}$. Let $v(z)$ for $0\le z\le hp$ be the decreasing list of $\lfloor z/p\rfloor$ entries $p$, then the residual if positive, then enough zeros to reach length $h$. Define
$$
 L_t(z)=\sum_{i=1}^h \lambda_{ti} f(v_i(z)).
$$
For the constraint $e_2\le B=L_2(z)$, the sorted lower bound is $e_1\ge L_1(hp-z)$. For $B\ge L_2(hp)$ the lower bound is zero.

## Exactness criteria

**One budget.** At $B=L_2(z)$ the infimum equals the bound if and only if the following configuration exists.

* The two left Grams split into the same $h$ mutually orthogonal reducing principal planes and a commuting remainder. On each plane each Gram has rank one, with the two lines meeting at a folded angle $p$.
* For the $h$ planes choose nonnegative shares $x_{1i}+x_{2i}=p$. For task $t$, sort its positive shares in decreasing order. They must be the positive entries of $v(z_t)$, with $z_1=hp-z$ and $z_2=z$. The corresponding singular values on those planes must be its first $\lceil z_t/p\rceil$ positive singular values in increasing order. Ties in the shares may be ordered freely.

Thus at a whole-plane budget each task pays on its cheapest required planes. At an intermediate budget there is one split, and on each task the split scale is the next one after all of its full shares. The criterion includes $z=0,hp$.

**Every budget.** The following are equivalent.

1. Every feasible deterministic budget meets the sorted lower bound as an infimum.
2. The $h+1$ budgets $B=L_2(jp)$, $0\le j\le h$, meet it.
3. In a common reducing decomposition as above the planes carry the $h$ least positive singular values of each task, paired in opposite orders.

For axes randomized under the same conditional hypotheses, the polygon through the $h+1$ points $(L_2(jp),L_1((h-j)p))$ followed by height zero is a lower bound. Sharpness for every randomized budget is also equivalent to condition 3. In all the exact cases there is an attaining construction. These statements concern the specified model in the [finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Equality forces sparse columns

We use (4) and (5) from [the weighted plane note](weighted-planes.md), SHA-256 `6fe142f1d77530aa83c8b721f4559bf3465cfc4f801be980c18ad3e04b87ae9b`. Both inequalities apply to the entrywise excesses
$$
 d_t=\|T_t\|_{1,e}-\|C_t\|_*\le e_t
$$
without any feasibility condition on the axes. In particular, these excesses vary continuously over a compact set of outer axes.

For task $t$ apply (5) with cutoff $p$, obtaining a coordinate space $Q_t$ and a list of numbers at most $p$ whose sum is $H_t$. For $S_t=\operatorname{im}T_t$, the clipped sum $J_p(S_1,S_2)=hp$. Since $J_p(Q_1,Q_2)=0$, applying (5) successively gives $hp\le H_1+H_2$. Concentration of the list as in Case A gives
$$
 d_t\ge L_t(\min(H_t,hp)).
$$
The functions $L_t$ are strictly increasing and continuous. This proves the lower bound at each budget. If the infimum at $B=L_2(z)$ is sharp, take a convergent subsequence of outer axes from a minimizing sequence. The limiting entrywise excesses satisfy $d_t\le L_t(z_t)$. We show what equality requires at these axes.

Apply (5) afresh at the limiting axes. If $z_t<hp$, strict increase implies $H_t\le z_t$. At $z_t=hp$ one still has $H_t\le hp$, since any larger sum could be strictly shortened to $hp$, decreasing its weighted cost to a value still at least $L_t(hp)$. Hence both $H_t=z_t$ and $d_t=L_t(z_t)$. The estimates
$$
 hp\le H_{3-t}+J_p(S_t,Q_{3-t}),\qquad
 J_p(S_t,Q_{3-t})\le H_t
$$
give $J_p(S_t,Q_{3-t})=z_t$.

Apply the row partition (4) to task $t$ using the other task's $Q_{3-t}$. Arrange the folded angles between $S_t$ and $Q_{3-t}$ in decreasing order as $\phi_i$, padded with zeros to length $r_t$. Writing $P=P_{Q_{3-t}}$ gives
$$
 \begin{aligned}
 d_t &\ge \|P T_t\|_*+\|(I-P)T_t\|_*-\|C_t\|_*\\
     &\ge \sum_i\lambda_{ti}f(\phi_i)
      \ge \sum_i\lambda_{ti} f(\min(p,\phi_i))
      \ge L_t(z_t).
 \end{aligned}
$$
Every comparison is equality. Positivity of the scales and strict increase of $f$ give $\phi_i\le p$. Strict concavity of $f$ forces the list $v(z_t)$, padded with zeros. Indeed two interior entries would allow a transfer from the smaller to the larger, strictly lowering the cost even for tied weights.

In each of the two row blocks, the nuclear norm equals the sum of the absolute entries. Thus every row and column of that block has at most one nonzero entry. An operator-norm-one nuclear dual maximizer must have signed unit entries at all nonzeros, which precludes two in a row or column. This is the [nuclear floor equality test](nuclear-axes.md), checked in [the axes review](../../reviews/axes/review.md).

Consequently all nonzero columns of a task are on mutually disjoint supports of size one or two. Each two-coordinate column has one entry in each block, so its line contributes exactly its own angle to the nearer coordinate to the positive folds $\phi_i$. Its norm is its singular value, and it contributes that singular value times $f(\phi_i)$ to $d_t$. Equality in rearrangement forces the scales on positive angles to be the cheapest ones, in increasing order as the angles decrease. Any strict inversion could be swapped to decrease the cost.

## Why a split uses the same plane on both sides

Draw an edge for each two-coordinate column of either task, on its pair of coordinates. The maximum degree is two because the supports are disjoint within each task. Count parallel edges separately. The components reduce both left Grams and both image projections. A connected component with $k\ge1$ edges uses at most $k+1$ coordinates and gives at most $\lfloor(k+1)/2\rfloor$ positive folds, since each needs two dimensions. A single edge gives one fold exactly when the other task occupies just one of the two axes. That fold then equals the label of the edge. Singletons outside the edge components commute.

At a whole-plane budget there are exactly $h$ edges, so all must be isolated and give one fold each. At a split there are $h+1$ edges, including two with labels $x,y\in(0,p)$ summing to $p$, one from each task. The total over components of the number of edges minus the number of positive folds is one. A component of four or more edges already loses at least two. Both small labels must be in the single component losing one, since an isolated edge giving its own smaller label would contradict the common fold $p$. Thus it has two or three edges.

* **Two edges on three coordinates.** After taking a complement within the component whenever a task has dimension two, compare two lines on pairs of coordinates sharing a single axis. Complementing a subspace preserves positive folded angles, by replacing the other space's compressed eigenvalues $\lambda$ with $1-\lambda$. The two labels stay $x,y$. If both lines have their larger entry on the shared axis, the angle is $\arccos(\cos x\cos y)<x+y$. Otherwise the absolute inner product is at most $\sin(\max(x,y))$, so the fold is at most $\max(x,y)<p$. Both are impossible.
* **Three edges.** The component would have to supply two positive folds in four dimensions. It is a path, with the two outer edges from one task and the middle edge from the other. The middle task must have dimension two, so it also has a singleton at a terminal vertex. Compress the outer task's projection to the basis of that singleton and the middle line. The two eigenvalues lie in $[\sin^2 p,\cos^2 p]$. The singleton diagonal equals the squared incident coefficient of the outer edge. If the incident label is below $p$, that diagonal is outside the interval. If the label is $p$, the diagonal is an endpoint, forcing the off-diagonal entry to vanish by the Rayleigh quotient equality case. Yet that entry is a product of the two nonzero incident outer coefficients and the nonzero middle coefficient on their shared axis.

The only possibility is two parallel edges. This gives the required single split plane. Together with all isolated edges this proves the necessity statement for a single budget. Conversely the prescribed shares in each plane attain the costs by the common gauge and private rotations of (3) in the weighted note.

## Joint ordering and randomization

Condition 3 gives condition 1 by Case A, and 1 implies 2. Suppose 2 holds. Each endpoint forces the corresponding charged task to have its cheapest $h$ scales on the active planes. Their direct sum is canonical, namely $\mathcal D=\operatorname{im}(P_1P_2-P_2P_1)$ for the original image projections $P_t$, since the commutator is invertible on each nontrivial plane and vanishes on the remainder. We can transport every decomposition back by the common left rotation. Thus both endpoint conclusions apply on the same original $\mathcal D$.

The pairing of the two spectra on $\mathcal D$ is also canonical as a multiset. The polar isometry of the restriction of $P_1$ from $\mathcal D\cap\operatorname{im}C_2$ to $\mathcal D\cap\operatorname{im}C_1$ identifies corresponding plane lines. Its singular values before polar normalization are the positive cosines of the ordinary angles. Under this identification, the restricted Grams are simultaneously diagonal in any such plane decomposition. The joint eigenvalue multiplicities are dimensions of intersections of eigenspaces, hence independent of the decomposition. Write the paired singular scales as $(a_i,b_i)$ in arbitrary order.

At the $j$th whole-plane budget the task 2 charged subset therefore carries $j$ smallest $b_i$ and $j$ largest $a_i$. If there were a pair with $b_i>b_k$ and $a_i>a_k$, take $j$ to count all $b$ values strictly below $b_i$. The forced subset contains $k$ and omits $i$, contradicting its $j$ largest $a$ values. Sorting by increasing $b$ and then decreasing $a$ now gives opposite orders, proving 3.

The deterministic lower arcs are concave with chord slopes $-\lambda_{1,h-j+1}/\lambda_{2,j}$ for $1\le j\le h$. These slopes are nondecreasing, so conditional mixtures satisfy the polygonal lower bound. Under condition 3 the whole-plane points are attainable and mixing neighbors realizes each chord. Conversely a sharp randomized infimum at a strict corner forces the entrywise excess pair of some fixed outer axes to equal the corner. Indeed all randomized pairs dominate points of the convex hull of the compact set of entrywise excess pairs. That hull is compact in the plane. A limiting hull point dominated by the corner must be the corner itself, by strict decrease up to the final corner and nonnegative excesses. A supporting line of slope strictly between the incident slopes touches only there, so a convex combination giving the corner must use that same point. At the initial endpoint one may use any slope below the first. At the last corner take a slope strictly between the last negative slope and zero. Thus the deterministic equality analysis applies to the endpoints and every strict corner. The index $j$ in the contradiction above has a strict increase in the ordered $b$ values and hence gives a strict corner. This proves the randomized necessity.

## Example and remaining question

In two planes let the first-task lines be $e_1,e_3$ and the second-task lines $(4e_1+3e_2)/5,(4e_3+3e_4)/5$. Use $A=I_4$ and put the scaled lines directly into the two inputs as columns. Both singular lists are $(1,1/2)$ and both floors are $1/4$. In opposite order the budget $e_2=1/5$ attains $e_1=1/5$, one cheap direction per task. In the same order the two smallest scales are on the same plane. They cannot pay for distinct planes, so the infimum at this budget is strictly larger than $1/5$, even with conditional randomization. Both endpoints still attain the sorted bound. Thus knowing the images and the separate singular lists does not suffice, even with exactly the same ordinary angles.

The criterion detects strict gaps from the sorted bound. What is the sharp price in the same-order example, and can mixing different planes improve on every allocation using their actual paired scales? These results do not address biased products, clipping, other codebooks or transform charges.
