# Exact pricing at fixed interaction rank

There is a polynomial-time **per-budget** algorithm for [many private columns](many-columns.md) with arbitrary rational precisions when the contraction width is fixed and the local word lists are explicit. It does not enumerate all possible values of the two matrix statistics. Even the width can grow if a directly checkable rank stays bounded. The result concerns expected error with arbitrary coupling. It gives a sparse attaining law or an infeasibility certificate. For a special one-bit family [a much smaller graph](bit-cuts.md) also bounds the length of the entire frontier.

The proof combines a fixed-rank bilinear optimization argument with exact linear programming. Fixed-rank binary bilinear optimization already has polynomial algorithms, for example [Punnen, Sripratak and Karapetyan](https://arxiv.org/abs/1212.3736). The passage from pricing to an optimal sparse coupling is closely related to [Altschuler and Boix-Adserà, §4.1](https://arxiv.org/pdf/2008.03006#page=15). Here the low rank concerns a *matrix of cross differences*, with arbitrary finite local choices. We give the reduction for local moment constraints and a second product budget explicitly.

## What is fixed before rounding

Let $A$ have width $k$ and let $B_1,B_2$ have height $k$. Use one fixed coordinate system, including any predeclared common inner change and common left and private right orthogonal changes. Work against the unrounded products in these coordinates. Split $A$ into row blocks $A_i$ and concatenate the two inputs, partitioning each into column blocks $B_j$ with task $t(j)$. Allow arbitrary shapes within a block. Each weight block can decode to one of finitely many words $u\in\mathcal U_i$ and each input block to $v\in\mathcal V_j$ of the corresponding shape. One realization of the weights is used twice. Write
$$
 c_{ij}(u,v)=\|uv-A_i B_j\|_F^2 .
$$
Let $C_t$ be the sum on a realization over pairs with $t(j)=t$. Set $D_t=\mathbb E C_t$. Clipping changes the possible decodes or their laws, never the reference.

Use the fixed-length accounting of [the finite model](shared-correlated.md). A field of $N$ possible indices costs $\lceil\log_2 N\rceil$ bits, counting all public indices before restricting to the source-specific support. Charge weight fields once. Charge any mode, scale, transform or other decoder information that is not fixed in advance. In each mode the joint encoder sees all source blocks. The decoder gets indices, with no free side channel or sampling seed. Local laws may specify the whole distribution of a word or just local feature means, for example each coordinate's clipped rounding law. Equivalently impose $h$ equations
$$
 \mathbb E \phi=b,\qquad
 \phi=\sum_i f_i(u_i)+\sum_j g_j(v_j),
$$
excluding normalization. Empty lists or infeasible means are errors of the contract and can be detected first. Local or pooled additive constraints can be checked by ordinary linear programming on the separate marginal tables. Any feasible tables admit their independent product. Every joint law meeting the specified constraints is allowed. This includes correlations both within and between the two products. It excludes additional sample-wise restrictions unless already built into the word lists.

The complexity parameter is the explicit rational input length. In particular count the work and storage to form the local lists, means and pair tables. A full Cartesian codebook on an unbounded vector dimension can be exponentially larger than a compact description. This distinction applies even to a single row. Preparation of a fixed public dictionary, sampling, reading and multiplying the decoded matrices are separate costs.

## A precheck and an exact oracle

Pick arbitrary base words $u_i^0,v_j^0$. Form a matrix $M$ indexed by $(i,u)$ and $(j,v)$ with entries
$$
 M_{iu,jv}=c_{ij}(u,v)-c_{ij}(u,v_j^0)-c_{ij}(u_i^0,v)+c_{ij}(u_i^0,v_j^0).
$$
Write $d=\operatorname{rank}M$. Changing bases within each block amounts to subtracting another base row or column. The resulting rank cannot increase, and switching back proves equality. All changes to costs by sums of unary terms disappear. The rank is also the smallest dimension of a dot product representation of the interactions after allowing arbitrary unary terms. Indeed cross differences of such a representation factor in the same dimension, and factoring $M$ restores the costs up to unary terms.

**Width bound.** For unweighted squared error,
$$
 d\le k(k+1)/2+k^2.
$$
Before taking differences, the only cross terms are
$$
 \langle u^\top u,vv^\top\rangle_F-2\langle u^\top A_i,v B_j^\top\rangle_F.
$$
Keep the upper triangle of each symmetric matrix and double off-diagonal contributions on the second side. Centering each factor at its own base word gives a rational factorization of $M$. One may further compress it by exact elimination. The rank test itself uses only local words and the sources. A general rational pair table of bounded cross rank works as well.

**Oracle.** Given arbitrary rational weights $a_1,a_2$ and arbitrary local costs, minimize $a_1 C_1+a_2 C_2$ plus those local costs over a single tuple of words. A rational factorization $M_{iu,jv}=P_i(u)\cdot Q_j(v)$ and collecting the base terms reduce this to
$$
 \min_{u,v}\ \sum_i h_i(u_i)+\sum_j k_j(v_j)
      + \Big(\sum_i P_i(u_i)\Big)\cdot
        \Big(\sum_j a_{t(j)}Q_j(v_j)\Big), \tag{1}
$$
up to a constant. The task prices can have either sign, including zero.

For a variable $x\in\mathbb R^d$, compare the affine functions
$k_j(v)+a_{t(j)}Q_j(v)\cdot x$ **within each input block**. At most
$H=\sum_j\binom{|\mathcal V_j|}{2}$ hyperplanes occur. Drop constant comparisons and settle identical functions by a fixed rule. Enumerate the full-dimensional open cells and take the minimizing input tuple in each. For each tuple optimize every weight block independently by (1), **without** requiring its statistic to lie in that cell. Keep the best resulting complete tuple.

This is exact. Take a global optimum and its statistic $x_*=\sum_i P_i(u_i^*)$. Any open cell whose closure contains $x_*$ supplies input choices minimizing at $x_*$, by continuity. Such a cell exists even when $x_*$ is on many walls. With the original weights those choices already attain the global minimum. Reoptimizing the weights without the cell restriction can only help, and the resulting tuple is allowed. No feasibility check on the statistic is needed. For $d=0$ the problem is purely local.

Inserting one hyperplane splits at most as many cells as the number induced on that plane by previous hyperplanes. Induction bounds the number by $\sum_{\ell=0}^d\binom H\ell$. Maintain all feasible strict sign strings incrementally. Test each extension by maximizing a common slack between zero and one in the signed inequalities, retaining it only for a positive optimum. This uses rational linear programs and finds rational interior points, including in unbounded cells. Constant comparisons, duplicate planes and parallel planes cause no additional cases. Thus (1) takes polynomial time at fixed $d$. One may also transpose the construction to use the smaller arrangement. The exponent grows with $d$.

## Exact feasibility, certification and construction

At fixed $d$, for any rational budget $B$, all of the following take polynomial time.

1. Obtain the minimum second loss under the moment equations. If it exceeds $B$, certify infeasibility.
2. Otherwise minimize the first loss under the same equations and $D_2\le B$. Produce an optimal joint law supported on at most $h+2$ tuples and a matching certificate.

Here are details because an oracle returning a favorable realization by itself would not construct a **coupling**.

**Lower certificates.** With one variable per tuple in the probability simplex, ordinary finite linear programming duality gives the bound
$$
 D_1\ \ge\ \eta+y\cdot b-\lambda B,\qquad
 \eta+y\cdot\phi\le C_1+\lambda C_2\ \text{on every tuple},\qquad \lambda\ge0. \tag{2}
$$
On feasible instances an optimal bound attains the minimum. For the second loss alone use $C_2$ on the right without $\lambda$ or the budget term. Check the entire family of inequalities in one call to (1) using the local features as prices. A violation returns a rational separating inequality, so this is strong separation on polynomially many variables with polynomial bit length per inequality. Exact rational linear programming with strong separation applies, including to lower-dimensional polyhedra. We use the [Grötschel–Lovász–Schrijver theorem, as stated in O'Donnell's notes, Theorem 9.9](https://www.cs.cmu.edu/afs/cs.cmu.edu/academic/class/15859-f11/www/notes/lecture09.pdf#page=9). Free prices or redundant moment constraints do not require vertex attainment in the dual.

**Obtaining a point.** Append to the indicator vector of a tuple's local choices the two costs $C_1,C_2$. Clear both cost denominators by a common integer multiplier, undoing it in any comparisons. The product of the denominators in the polynomial list of pair tables suffices, with polynomial bit length. Call the convex hull of these integer vectors $P$, in dimension $D$. Vertices have polynomial bit length. Affine-hull equations and relative facet inequalities may also be taken with polynomial bit lengths. For instance use affinely independent vertices for the affine hull, project injectively onto independent coordinates, and use the determinant equation of each projected facet. Hadamard's determinant bound suffices. A singleton only needs affine-hull equations.

To separate a rational point $w$ from $P$, maximize $y\cdot w-\eta$ subject to $\|y\|_\infty\le1$ and $y\cdot v\le\eta$ for all tuple vectors $v$. This is another strongly separated rational linear program by (1). A positive maximum gives a strict separating inequality. Otherwise $w\in P$ by separation of a point from a compact convex set. Intersect $P$ with the explicit moment equations on the indicator coordinates and any budget constraint. Strong separation and exact optimization now give an optimal point $w$. This point can be fractional.

**Recovering actual messages.** The following face descent avoids any assumption that a list of visited cuts from an unspecified solver suffices.

* Start on the face $P$. On the current face containing $w$, find a vertex $v$ by exact optimization, for example by lexicographically fixing coordinates. A face vertex is a vertex of $P$, hence an actual tuple with readable indicator entries. Disregard the moment and budget constraints during this descent. They need only hold on average.
* If $w=v$ stop. Otherwise maximize $s$ with $w'=v+s(w-v)\in P$, $s\ge1$, using separation on the line. A finite maximum exists. Write $w=(1-1/s)v+(1/s)w'$. Earlier supporting equalities still hold at $w'$.
* Find a valid supporting equality at $w'$ excluding $v$. Maximize $y\cdot(w'-v)$ over $\|y\|_\infty\le1$ with $y\cdot(x-w')\le0$ on all tuples $x$, using (1). The maximum is positive. At least one defining inequality blocks going farther along the ray, so it is tight at $w'$ and slack at $v$. Impose the resulting equality on the current face, replace $w$ by $w'$ and repeat. This reduces dimension even if $s=1$.

There are at most $D$ reductions. For bit growth let $w$ have common denominator $d_0$. For a blocking inequality $a\cdot x\le b_0$ with integral coefficients of the bounded size just proved, put $g=d_0(w-v)$. Then
$$
 w'=v+\frac{(b_0-a\cdot v)g}{a\cdot g}.
$$
The denominator bit length grows by at most a polynomial additive term each time because $P$ is bounded and $v$ integral. Newly exposed equalities can be computed with polynomial bit length directly from $P,w',v$. Lexicographic coordinate optima on faces are vertex coordinates. This keeps the entire construction polynomial. Combine the resulting at most $D+1$ atoms with the displayed weights. Finally solve the original optimization on just those columns and return a basic solution. Normalization, $h$ equalities and at most one binding budget allow at most $h+2$ positive probabilities. A rational mixture is sampled exactly with a variable number of fair bits at the encoder. No extra message is sent to identify a mixture component.

### Every budget in one mode or a finite menu

For one mode the feasible loss set is a convex polygon, allowing a segment or point. Store its decreasing lower boundary, with the second loss on the horizontal axis. Find the two efficient endpoints by lexicographic minimization. On any chord between candidate vertices use its positive normal to minimize a weighted loss. If the chord is supporting, interpolation attains the entire segment. Otherwise insert the leftmost minimizer below the chord and recurse. The new vertex lies strictly between the endpoints in the second coordinate by convexity and efficiency. Lexicographic tie breaking is another linear constraint on the two appended costs. Thus enumeration takes polynomial time **per output vertex**, without a polynomial assertion about their total count. At budgets above the right endpoint keep the first-loss minimum.

For a finite public menu with deterministic mode choice, test each affordable mode, then take the pointwise minimum among feasible curves. The costs of preparing, checking and signaling modes matter. Even if the lower envelope has jumps, the best feasible mode attains each feasible budget. Randomizing a mode *before* averaging the losses permits the lower convex hull instead, provided the decoder can tell the mode in each realization and the bit cap still holds. Optimizing a continuous inner basis is outside this complexity statement. For such bases see [the separate reachability result](gauge-frontier.md).

If the model also requires a full matrix of product means, the extra dual prices can destroy bounded interaction rank. They are not unary terms. Similarly, implicit books, deterministic joint distortion caps and a lack of access to one of the sources at encoding are genuine changes of model. Nothing here gives a universal polynomial count of deployed kernels or a speedup on neural checkpoints.

## Independent small certificates

For a one-channel pair and scalar alphabets the statistic can be written $(\sum_i u_i^2,\sum_i u_i a_i)$, so pricing needs only a plane. Each affine difference is a line, constant or identically zero. Between consecutive horizontal-coordinate breakpoints from vertical lines and line intersections, the heights of the other lines stay in the same order. Sample that slab at one interior horizontal coordinate, then take a point of every open height interval. Include unbounded intervals. Every full-dimensional cell is represented. This is the implementation in [check_pricing.py](check_pricing.py).

For example fix clipping to $[0,1]$, the binary grid and prescribed Bernoulli means, identity transforms and a five-bit message. The two weights have means $.9,.6$ and the private means are $(.9,.95)$ and $(.6)$. For $t=0,.05,.1$ use one common uniform on $[0,1)$. The events for zero are $[0,.1)$ and $[0,t)\cup[.6+t,1)$ for the weights, $[0,.1)$ and $[0,.05)$ for the first input, and $[t,t+.4)$ for the second input. Direct evaluation gives the vertices in $(D_2,D_1)$ order
$$
 (1073/2500,5517/8000),\quad (1083/2500,5429/8000),\quad
 (1093/2500,5397/8000).
$$
The script verifies each law by integrating over the interval endpoints. It separately checks price certificates of the form (2) on **all** tuples via the oracle. For the two chords it proves
$$
 D_1+\tfrac{11}4 D_2\ge 74797/40000,\qquad
 D_1+D_2\ge 44473/40000.
$$
Single-product certificates give $D_2\ge1073/2500$ and $D_1\ge5397/8000$. These four halfspaces and interpolation recover the exact answer for every budget. This verification is independent of the cut derivation.

There is a less trivial separation in representation size even for binary fields. Take 64 weight means $.9+2^{-8-i}$, $1\le i\le64$, and 24 private means $.66+j/1000$, $0\le j<24$, twelve per task. Still use identity transforms, $[0,1]$ clipping and adjacent rounding. The weight statistic distinguishes $2^{64}$ words by count and fractional subset sum. Every weight mean exceeds every private mean and their products exceed $1/2$. A shared threshold attains maximal overlap in every entry, giving both individual minima. At positive prices 2 and 3 the corresponding summed entrywise lower certificate is checked by testing **48** input tuples over $2^{88}$ possible complete messages. This is an oracle count for this price. It omits neither the cell search nor word optimization from the algorithmic description. It is not an end-to-end timing.

Run `python3.11 -B check_pricing.py` and compare [the output](check_pricing.txt). The test also compares 72 small signed objectives with direct enumeration, including nonbinary words and zero prices, and treats a minimizing statistic on a comparison wall. It implements the planar pricing step, the laws and the matching certificates in these examples. It does not implement a general ellipsoid solver. A useful follow-up is to compare the sizes of sparse certificates found by column generation with the direct flow for small contraction widths and actual quantization tables.
