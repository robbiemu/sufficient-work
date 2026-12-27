# Any nested lattice, any wrap and two inner matrices

**What changes if the sender uses the whole menu?** Keep every coset, bit, dither, decoder and shared weight in the [nested-lattice contract](frontier.md#contract). Allow the sender to choose any coset given the local dither, instead of mandating the coset nearest a prescribed transformed center. All reductions into the coarse cell are permitted. Even over all measurable rules, **two real $k\times k$ matrices at the encoder suffice to attain every feasible point of the lower frontier**. One is symmetric positive definite. Their entries never go to the receiver. A fixed error ceiling needs no randomization between rules.

This resolves the specified sender model for arbitrary full-rank nested lattices, including rotated, nonrectangular cells, at finite indices. No rank or cell-headroom test on either product is needed. A center fixed before the dither, a gauge with an inverse, and correlated choices across the two factors are different contracts. In particular the hard-boundary pathologies of [wrapping an invertible gauge](wrap.md) do not contradict this result.

## Rules and range

Let $A\in\mathbb R^{m\times k}$, $B_i\in\mathbb R^{k\times n_i}$ and $C_i=AB_i$ with positive dimensions. An offline sender knows both target products and the factors. Each field has fixed full-rank nested lattices $\Lambda_c\subset\Lambda_f$ and origin-centered Voronoi cells $V_c,V_f$. Give sender and receiver independent shared uniform dithers $u$ on the fine cells. Coset $a$ decodes to
$$
       r_a(u)=[a-u]_{\Lambda_c}\in V_c
$$
using a fixed representative of the coset and a fixed boundary convention. Its field costs $\lceil\log_2[\Lambda_f:\Lambda_c]\rceil$ bits, charged in full even for a singleton or unused options. The stream contains exactly one field per row of $A$ and per column of each $B_i$. Add the field costs. Dither is exact public randomness, independent of the supplied instance. Tables and geometry are public before the instance. The decoder multiplies the one decoded weight $W$ into the two decoded inputs $V_i$. Its losses are
$$
                   D_i=\mathbb E\|WV_i-C_i\|_F^2 .
$$

The weight sender can use the weight dithers and private randomness. The input sender can use the input dithers and its own private randomness. All data-dependent preprocessing is allowed. Require **independence of the two streams of randomness**. There is no common random switch between senders. Within each side, choices for different fields can be arbitrarily coupled using that side's randomness. Both senders know the fixed instance. They do not exchange observations of the current dithers. These assumptions make $W$ independent of $(V_1,V_2)$ conditional on the instance. The optimum below uses only each field's own dither after preprocessing.

## A finite-dimensional invariant

For a field $f$ define a response to an inner metric $P\succ0$ and a column $v$ by
$$
        R_f(P,v;u)=\arg\min_{x\in\{r_a(u)\}}
                        (x^\top P x-2v^\top x).
$$
Break any ties in public index order. Only the minimizing index is sent. Use the first and uncentered second moments of $R_f$ for this field. They depend only on the two cells, the arguments and the known dither law. They incorporate wrap.

Take a common bound $R>0$ on the Euclidean radii of all coarse cells, and let $\omega$ be the smallest fine cell volume. Put
$$
 \nu=\frac1{12}\left(\frac{\omega}{(2R)^{k-1}}\right)^2,\quad
 a=\min_i n_i,\quad b=\max_i n_i,\quad
 M=R\max_i\sqrt{n_i}\,\|B_i\|_F
$$
where the maximum in $M$ is over the whole product $\sqrt{n_i}\|B_i\|_F$. Use the compact domain
$$
 \mathcal K=\{(P,L): a\nu I\preceq P\preceq bR^2 I,\quad
                  \|L\|_F\le M,\quad L\in\mathbb R^{k\times k}\}.       \tag{17}
$$

Construct two input losses $F_i(P,L)$ as follows.

1. In weight row $j$ use $R_f(P,(AL)_{j,:}^\top;u)$. Let $U=\mathbb E W$ and $T=\mathbb E(W^\top W)$. Sum the row second moments for $T$. Always $T\succeq m\nu I$.
2. In input column $l$ of task $i$ use $R_f(T,U^\top C_i[:,l];u)$. Equivalently the common input linear map before metric rounding is $T^{-1}U^\top A$ and the common weight map is $LP^{-1}$. Write $Y_i=\mathbb E V_i$, $H_i=\mathbb E(V_iV_i^\top)$ for their moments.
3. Price the construction by
$$
          F_i(P,L)=\|C_i\|_F^2-2\langle C_i,UY_i\rangle_F
                              +\operatorname{tr}(TH_i).                \tag{18}
$$

**All-budget theorem.** Compute $b_0=\min_{\mathcal K}F_2(P,L)$. A ceiling $B<b_0$ is infeasible. At every $B\ge b_0$ the minimum first loss is
$$
       \boxed{\ \min_{(P,L)\in\mathcal K,\ F_2(P,L)\le B} F_1(P,L)\ }.   \tag{19}
$$
The two responses above implement a minimizer. There are only $(3k^2+k)/2$ outer real variables, regardless of the number of fields or the two batch lengths. There is no assumption that the frontier is convex. A weighted sum of the two full losses could miss a requested budget. Formula (19) is a constrained minimum with a matching converse.

## Why this covers every policy

**A decoder cannot concentrate on a hyperplane.** For a given field, each possible output is a fine lattice vector minus $u$. Modulo the fine lattice this equals $-u$. The selected law therefore has density at most $1/\operatorname{vol}V_f$ within $V_c$. Indeed the pieces translated to different fine lattice representatives lie in disjoint fine cells up to boundaries, and on each translate the conditional probability of selecting it is at most one. This argument permits auxiliary randomness and joint choices within the same stream. Any unit projection has density at most $K=(2R)^{k-1}/\omega$, by rotating the radius-$R$ ball and bounding the section by a box. A real variable $Z$ of density at most $K$ satisfies $\Pr(|Z|>t)\ge(1-2Kt)_+$. Integrating $2t$ times this lower bound gives $\mathbb E Z^2\ge1/(12K^2)$. Consequently each field contributes a second moment between $\nu I$ and $R^2 I$.

**Every response is unique almost surely and continuous in moments.** On finitely many polyhedral pieces all candidate words have form $z-u$ with distinct constant $z$ in the fine lattice. Finiteness follows from bounded $V_c+V_f$. Two different words tie only on a hyperplane, since the difference has nonzero linear coefficient $-2P(z-z')$. The dither distribution is absolutely continuous. As $P,v$ vary with positive definite limit, the winner at almost every fixed $u$ is locally constant. Bounded convergence gives continuity of the first and second moments. This also works for a one-coset field.

**First replace the weight.** Fix *any* two input policies, with their moments $Y_i,H_i$. For any weight policy, independence gives (18) using its own moments $U,T$. For a price $\lambda\in[0,1]$ on task one and $1-\lambda$ on task two, define
$$
 P_\lambda=\lambda H_1+(1-\lambda)H_2,\qquad
 L_\lambda=\lambda B_1Y_1^\top+(1-\lambda)B_2Y_2^\top .
$$
They belong to (17) since $\|Y_i\|_F\le R\sqrt{n_i}$. With these inputs fixed, minimizing the weighted loss is just minimizing each row's quadratic at its realized dither. The row response with $(P_\lambda,L_\lambda)$ does this, even against randomized rules that inspect every weight dither. Equality requires the same row decisions almost surely on every field.

Let $b'$ be the second loss of the original policy. At $\lambda=0$ the new second loss is at most $b'$. At $\lambda=1$, if feasible for $b'$, the new first loss is globally least with those inputs. Otherwise continuity gives a price giving exactly $b'$. A positive price there implies the first loss is at most the old one by the weighted inequality. If only price zero works, the original policy already minimized second loss and the almost-sure uniqueness argument gives the same two losses. Thus one response **weakly improves both** losses.

**Then replace both inputs.** For this new weight, the price of each column of each task separates with metric $T$ and linear term $U^\top C_i[:,l]$. Replacing all columns by their responses can only improve each loss. Keep the weight rule fixed during this step. There is no need to show that alternating improvements converge. We have exhibited a point in the image of (17) dominating the original policies. Conversely every point of that image is valid, including pairs $(P,L)$ unrelated to any $P_\lambda,L_\lambda$.

Finally $F_1,F_2$ are continuous on a compact domain. The feasible subset is closed. This proves (19), including exact attainment of the second floor and of the best first value there. For $B=b_0$ the optimizer can therefore be chosen deterministically given the public dithers, unlike the unbounded gauge restriction in the [six-bit example](../reviews/wrap-challenge/six-bits.md).

## Exact construction for algebraic data

For algebraic factors, bases and ceiling there is a finite decision and witness procedure. The following details distinguish (19) from an optimization over arbitrary functions.

* Compute Voronoi cells by finitely many bisectors. A centered fundamental parallelepiped gives a covering-radius bound, for example half the sum of basis column lengths. Lattice vectors beyond twice that bound cannot cut the ball of that radius. To obtain a polyhedral enclosure first intersect the bisectors of the signed basis and use the radius of that bounded parallelepiped if larger. Enumerate the remaining finite ball by the inverse basis. This supplies radii, volumes, primitive representatives and all candidate $z$ for each field. Representatives can also be obtained by enumerating fine points in a half-open coarse parallelepiped.
* Partition the fine dither cell into polytopes where every coset reduces by the same translation. On these polytopes selection compares affine functions of $u$. Their coefficients are polynomial in $(P,v)$. Integrate $1,x,xx^\top$ for $x=z-u$ over each winning polytope. These integrals are **piecewise rational functions of the arguments**. To verify this, enumerate all independent active $k$-tuples. Solve by determinants and test feasibility and equality by signs. Split parameters on the signs needed to compare these vertices, facet incidences and orientations. Subdivide faces by their vertex barycenters and triangulate by flags of faces. Ignore pieces of zero $k$-volume. On a simplex of volume $V$ with decoded vertices $x_0,\ldots,x_k$ and sum $s$, the integrals are $V$, $Vs/(k+1)$ and $V(ss^\top+\sum_j x_jx_j^\top)/[(k+1)(k+2)]$, by elementary barycentric integration. Volumes use absolute determinants. Divide by the fine-cell volume. Degeneracies require the corresponding sign stratum, without division by a vanishing determinant.
* Substitute these graphs into (18) and eliminate quantifiers over the reals in (19). An attaining pair can be specified by feasibility and the absence of a cheaper feasible pair. Algebraic sample points give an encoder. Leaving $B$ variable gives the entire graph, not just its exposed portion. This procedure also works with repeated or deficient product rows, $m<k$ and $n_i<k$.

The real-algebraic search and cell enumeration can be expensive even at small width. They are offline setup. A field with $N$ cosets can use $N$ reductions and $O(Nk^2)$ quadratic comparison arithmetic after applying the linear maps. Decoding uses one reduction per field and $mk(n_1+n_2)$ multiply-adds. Charge lattice searches, table memory, random draws and exact arithmetic separately. A sender given only future unknown activations would have to store or reacquire the maps. None of these operations establishes a runtime improvement over direct multiplication.

## Relation to other models

For one row and scalar fields with the usual aligned intervals, each response simply chooses the available decoded value nearest its target. For example with fine step one and coarse step two the two words at $0<u<1/2$ are $-u$ and $1-u$. Their cut for a target $z$ is $z=1/2-u$. The corresponding column rule has $z=U^\top C_i/T$ in one dimension. In more than one dimension the off-diagonal entries of $T$ can change a Voronoi decision. Independent per-coordinate clipping or ordinary Euclidean rounding at a center can be suboptimal for this broader sender.

The invariant is the response moment map of each decoder applied to the supplied factors. Its appearances of $A,B_i$ can be restricted to a thin factorization of the **joint** target matrix with zero padding to the same inner width. Indeed the encoder only seeks a product reconstruction under fixed field geometry. The converse works for any common factorization of those targets. It does not imply that the split eigenvalues of the products alone suffice. The two-factor independence is substantive. For example, with a shared random sign on either factor, simultaneous sign reversal can keep a scalar product positive despite zero marginal means. Such a correlation invalidates the mean term of (18).
