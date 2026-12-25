# A finite-message invariant when the weight encoder cannot see future inputs

A shared weight may be stored once, before either workload arrives. An encoder allowed to see both requests, as in [the coupled rounding model](shared-correlated.md), has different options. Here the shared encoder sees only the weights, and each request encoder sees only its own input. This note gives an exact budget test, a converse and a construction for arbitrary fixed vector books under that information constraint. With a finite mixture of $h$ workload classes and inner width $k$, the required moment sets have dimension at most
$$
 h\big(k(k+1)/2+k^2\big)
$$
per encoder, regardless of the number of output rows, input columns or words. There is no Gaussian, small-noise, high-rate, product-unbiasedness or independence-of-coordinates assumption.

For independent sources we also give the invariant when **all** finite-message vector quantizers and arbitrary decoders are optimized. A [one-bit law](binary-source.md) shows why public and private randomization give different results in this setting. These are one-draw problems. For asymptotic coding across independent Gaussian blocks see [the long-block theorem](shared-gaussian.md).

The context is [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10). Related formulations include [Ordentlich and Polyanskiy](https://arxiv.org/abs/2410.13780) on separately encoded products and [Fleming and Effros](https://authors.library.caltech.edu/records/w6yxd-pay54) on joint network quantizer design. The claims here concern a specific information model and squared product error. No claim of priority is made.

## Information, rate and distortion

Let $X$ be an $m\times k$ weight matrix and $Y_t$ a $k\times n_t$ input matrix for $t=1,2$. All matrices are real with finite second moments. A finite label $Z$ has probabilities $\pi_z>0$ for $1\le z\le h$. Conditional on each $z$, $X$ and $Y_t$ are independent for each $t$. The two requests may be dependent. The encoders need **not** know $Z$. If some local information reveals it, include that information in the corresponding observation and require the stated conditional independence for the augmented observations. Public laws and coding rules are specified before any draw. Every finitely supported joint source admits such a representation, for instance with $Z=X$. The dimension can then grow.

An encoder of $X$ sends one index decoding to $U$, and encoders of $Y_t$ send indices decoding to $V_t$. The decoder returns $UV_1,UV_2$. Allow finite public lists of whole matrix words. Separate row, tile and column fields are allowed by treating their Cartesian products as lists. Cost is the sum over fields of $\lceil\log_2 N\rceil$ for $N$ possible indices, **one** copy of the weight fields. A scale, clipping flag, residual, overloaded entry, transform or exception reaching the decoder must be public in advance or included in the paid fields. Fixed orthogonal outer changes and one common invertible inner change may be absorbed into the encoding and reconstruction rules. Charge any chosen transforms that the decoder needs to undo. A transformation shared across encoders cannot depend on a privately observed sample unless the model pays for, and permits, communicating it to the other encoders.

At a local source value $x$ give the encoder a nonempty finite menu of probability vectors on its words. Use a bounded number of measurable menu entries, padding by duplicates if necessary. A local rule may choose **any mixture** of them conditional on $x$. Define analogous menus on the two request sides. In the main theorem the three random seeds are independent of the sources and of each other. An individual vector word can have arbitrarily correlated coordinates. A policy may depend on the requested budget but must be fixed before the draw.

* To permit arbitrary vector choices, offer point masses on all indices. To impose clipping, saturation, a nearest-word rule with a specified tie policy, or explicit escape symbols, restrict the menu according to the observation. For prescribed local rounding marginals and free within-block coupling, use vertices of the finite probability polytope on the block. The encoder must obey the entire conditional rule.
* For instance, one finite rectangular scheme clips each coordinate to a declared interval, rounds to the adjacent fine levels, sends the fine integer index modulo $2r+1$, and decodes the central representative times the step. Fine and coarse grids have spacings $a$ and $(2r+1)a$. An $s$-coordinate block needs $\lceil\log_2((2r+1)^s)\rceil$ bits in a packed field. Fold probabilities mapping to the same word before making the menu. Extra overload flags or side information would add fields. General predeclared finite representative lists fit the same formulation. The result supplies no method for designing quotient geometry.
* The expected distortion is $D_t=\mathbb E\|XY_t-UV_t\|_F^2$. Measure against **unclipped** products. A stored realization of $U$ is shared. The expectation averages over source draws, including the draw of $X$. Reusing a realized weight across more requests from the same conditional populations preserves these expectations when averaged over weights. It need not meet a conditional budget at every deployed weight.

## Three sets determine every budget

Put $T_t=\sum_z\pi_z\operatorname{tr}(\mathbb E[X^\top X\mid z]\,\mathbb E[Y_tY_t^\top\mid z])$. For each admissible weight encoder form one tuple $a=(P_z,Q_z)_{z=1}^h$, and for request $t$ form $b_t=(R_{tz},S_{tz})_{z=1}^h$, where
$$
 \begin{array}{ll}
 P_z=\mathbb E[U^\top U\mid z],&Q_z=\mathbb E[U^\top X\mid z],\\
 R_{tz}=\mathbb E[V_t V_t^\top\mid z],&S_{tz}=\mathbb E[Y_t V_t^\top\mid z].
 \end{array}
$$
Denote the three sets by $K,K_1,K_2$. Only the first block on either side is necessarily symmetric. Define
$$
 L_t(a,b_t)=T_t+\sum_z\pi_z\operatorname{tr}(P_zR_{tz}-2Q_zS_{tz}),
 \qquad f_t(a)=\min_{b_t\in K_t}L_t(a,b_t).
$$
The full sets can be determined by **local** support computations below.

**Theorem.** A budget $B$ is infeasible exactly when $B<\min_{a\in K}f_2(a)$. Otherwise the sharp first loss is
$$
 \boxed{\min\{ f_1(a):a\in K,\ f_2(a)\le B\}.} \tag{1}
$$
In each request set one extreme point suffices. In the weight set one extreme point or a segment between two extreme points suffices. Even with a nonatomic source, only finitely many scalar parameters are needed to select these policies by successive local linear maximizations. For explicitly listed finite rational data as specified below and fixed $h,k$ there is a polynomial algorithm in the input length.

**Proof of the loss identity.** The reconstruction norm is given by $\operatorname{tr}(U^\top U V_tV_t^\top)$. The mixed product term is $\operatorname{tr}(U^\top X Y_t V_t^\top)$. Conditional independence gives $D_t=L_t(a,b_t)$. Every tuple in the Cartesian product of the three sets can be used simultaneously, by running the witnessing encoders with their own coins. Conversely every admissible scheme supplies such a tuple. Thus every scheme with $D_2\le B$ has $f_2(a)\le B$ and $D_1\ge f_1(a)$. Using the two minimizing request rules for the same $a$ gives equality. Compactness and attainment are proved next.

### Computing the sets without revealing the workload class

On the weight side write $\ell_z(x)=\Pr(Z=z\mid X=x)/\pi_z$. For word $U_i$ form the vector
$$
 F(x,i)=\big(\ell_z(x)(U_i^\top U_i,\ U_i^\top x)\big)_z .
$$
For a menu entry $p_r(x)$ set $F_r(x)=\sum_i p_{ri}(x)F(x,i)$. Arrange symmetric coordinates only once. For any vector $y$ the support of $K$ is
$$
 H_K(y)=\mathbb E\,\max_r y\cdot F_r(X). \tag{2}
$$
Indeed the conditional moments equal the unconditional averages after multiplying by $\ell_z$. At each input one can choose the first maximizer measurably. The formula uses the **same** local choice across all $z$. Optimizing the classes separately when the encoder does not see them would give an incorrect relaxation. Use the corresponding local conditional probabilities and $(V_jV_j^\top,y_t V_j^\top)$ on each request side.

Each set is compact convex. To see compactness, encode a rule by bounded mixing functions in a finite product of $L^2$ spaces of the corresponding source. A bounded sequence has a weakly convergent subsequence, for instance by taking a diagonal subsequence of coordinates in an orthonormal basis of its closed separable span and using the common norm bound. Nonnegativity and the sum-one equality persist by testing on indicators. All coordinates of $F_r$ are square integrable since the words are finite, $\ell_z\le1/\pi_z$ and the source has a second moment. Thus expectations converge. Convexity follows by local mixing. Consequently (2) specifies the set by its supporting halfspaces, the $f_t$ are continuous and the nonempty minimum (1) exists.

### How to attain an optimum

Take the minimizing shared point in (1) and choose extreme points minimizing the two request forms. Hold those fixed. Minimize the affine first loss over the intersection of $K$ with the second-loss halfspace, at an extreme point of the intersection. This cannot improve on the optimum of (1), so it also attains it.

An extreme point of the intersection which is not extreme in $K$ lies inside a segment in $K$. Extend that segment maximally in its line. Its endpoints are extreme in $K$. Otherwise one endpoint could be expressed as a strict combination of two points off that line. The chosen point would be interior to a triangle in $K$ and could move in two opposite directions keeping the second loss fixed, a contradiction. The two endpoints mix using a single private coin at the shared encoder. Both use the same books, hence no tag is required. The request encoders never see the coin.

Each needed extreme point is obtained by at most $\dim K$ successive supporting directions in its own set (use the corresponding dimension on the request sides). If the desired point is not the only point, take a proper supporting face through it in the current affine hull. Extremality persists and dimension drops. At each stage (2) restricts the remaining menu to the pointwise maximizing entries of that stage among the previous ties. Indeed a strictly positive gap on a set of positive probability would strictly reduce the expected objective. At the last step every remaining choice gives the desired moment vector. Use a deterministic tie order. This argument includes extreme points that are not exposed by any one direction. It requires the local laws and integrations in (2). It does not give a numerical accuracy guarantee for unknown distributions.

**At most one source atom needs to mix menu entries.** There is a stronger implementation of the segment. With the request rules fixed, the attainable loss pairs form a compact convex set. The chosen pair is on its lower boundary, so it minimizes some nonzero nonnegative linear form in the losses. For example separate the pair's open strict southwest quadrant from that set. If the segment uses both policies with positive probability, each minimizes this same form. Almost everywhere in $X$ the policies must therefore give the same weighted conditional loss, since any strict improvement could be taken pointwise. Their conditional loss differences lie along the same line through zero.

Write that difference as $a(x)v$ for a fixed nonzero $v$. Relative to the first policy the desired integral is $\theta\mathbb E[a(X)]v$ for $0\le\theta\le1$. For positive scalar target, select states successively within $\{a>0\}$ until this mass under $a\,d\Pr$ is reached. Use $\{a<0\}$ with sign reversed for a negative target and keep the first policy for zero. One can order real matrix observations by a measurable injection into $[0,1]$, for example by interleaving canonical binary expansions after mapping each coordinate into $(0,1)$. The distribution function reaches the requested mass exactly or jumps across it at a single atom. Only in the latter case must a fraction of one atom use the second policy. In particular ordinary point-mass menus and a nonatomic weight source allow a deterministic weight rule. A menu entry that itself stipulates stochastic rounding can still require randomness.

### Finite tables

Take finite explicit tables with rational class probabilities, conditional source laws, source values, decoded words and local probability lists. For the single-budget complexity statement take a rational budget as well. Then all three bodies are rational polytopes. In dimension $d=h(k(k+1)/2+k^2)$, put $H=\sum_x\binom{m_x}{2}$ on a source with $m_x$ local menu entries at atom $x$. In (2) insert the equality hyperplanes for the local comparisons, ignoring identities. Each open chamber gives one vertex and contains a rational representative. Every vertex is exposed by an open set of directions in the ambient space, even when the polytope has smaller affine dimension. A generic exposing direction therefore recovers it, up to identical local moment contributions. By the [arrangement argument](pricing.md) there are at most $\sum_{i=0}^d\binom Hi$ chambers and they are enumerable in polynomial time for fixed $d$.

Let the vertex counts be $p,p_1,p_2$. Enumerate a pair of weight vertices, permitting repetitions, and one vertex on each request side. On each of the resulting at most $p^2p_1p_2$ segments both losses are affine functions of one mixing fraction. Intersect with the allowed budget and minimize at a remaining endpoint. Empty intersections certify infeasibility only when **all** segments fail. For the entire curve use the pointwise minimum of their feasible piecewise affine budget functions, with closed endpoints and any jumps retained. This takes polynomial work in the list sizes, for example by splitting at the endpoints and pairwise crossings of the pieces. Store each vertex's witnessing local rule. Rational sampling by fair bits can take a variable number of bits, paid locally. Vertex enumeration, any construction of local probability polytopes, evaluating the candidate list, comparing segments, storage and actually encoding each draw are all costs. A bound polynomial in *explicit lists at fixed dimension* can be impractical even on a single projection.

## A three-bit test of the information constraint

Use point sources $X=(1,1)$ and $Y_t=e_t$, identity transforms, clipping to $[0,1]$ and no overflow field. The weight book consists of $e_1^\top,e_2^\top$, and task $t$ has the input words $e_t$ and $(1/5,1/5)^\top$. Each local rule may choose either word. These are public fixed vector books, one bit each. Every unrounded product equals one.

Let $p$ be the probability of the first weight word. With independent seeds the best attainable losses at fixed $p$ are
$$
 f_1(p)=\min(1-p,16/25),\qquad f_2(p)=\min(p,16/25).
$$
Indeed each request chooses its lower of the two expected costs. Negative budgets are infeasible. For $B\ge0$, the exact first loss is
$$
 \begin{cases}
 \min(1-B,16/25)&0\le B<16/25,\\
 0&B\ge16/25.
 \end{cases} \tag{3}
$$
Use $p=B$ on the first branch and $p=1$ on the second. At $B=1/2$ this gives $1/2$, whereas forbidding even the weight coin leaves $16/25$. No single supporting price can recover all the intermediate answers.

Allow a common coin that coordinates **all encoders**, while the menus are still obeyed conditional on each seed. Now the answer is $[16/25-B]_+$ for nonnegative $B$. Every independent strategy has sum loss at least $16/25$, and mixing the two efficient endpoints attains equality between them. No decoder seed is needed with these fixed books. More generally this common randomization gives the convex hull of the independent strategies' pairs by conditioning and mixing. Its efficient boundary needs at most two strategies per budget. An encoder without a common coin can use a predetermined time schedule only if the performance contract averages over the scheduled uses. A fresh hidden draw at the shared encoder in (3) cannot coordinate the request encoders.

This example has no distributional uncertainty. If the books were also freely designed for these point sources, one public reconstruction for each would be enough for zero loss. The fixed books are essential.

## Independent sources with freely designed words

Now take mutually independent $X,Y_1,Y_2$, with any augmented local observations included in this mutual independence. Each local message is constrained just by its field size, or by menus on the **indices** that do not refer to the numerical decoder words. Code design is unrestricted before the draw. There is no communication between encoders and the coins are private. Even allow the decoder to use all messages and return arbitrary matrices. The exact bound below can still be attained with multiplication using one decoded matrix per message.

For the weight source use (2) with local features $(\mathbf 1_{I=i}, X\mathbf 1_{I=i})_i$ at index $I$. Thus the compact convex set consists of possible tuples $(p_i,M_i)_i$ of probabilities and first moments on messages. Form the possibly nonconvex image
$$
 \mathcal A=\left\{\sum_{i:p_i>0} M_i^\top M_i/p_i\right\}.
$$
For request $t$ form $\mathcal B_t$ in exactly the same way with $N_jN_j^\top/q_j$ from its index masses and first moments. These images are compact even for unbounded square-integrable sources. Indeed, for a local probability function $\gamma$ with $\mathbb E\gamma=p$, Cauchy–Schwarz gives
$$
 \|\mathbb E[\gamma X]\|_F^2/p\le\mathbb E[\gamma\|X\|_F^2]
 \le R^2p+\mathbb E[\|X\|_F^2\mathbf1_{\|X\|_F>R}].
$$
This goes to zero uniformly as $p\downarrow0$ by first choosing $R$ large. The zero-mass summand extends continuously by zero.

Put $\psi_t(A)=\max_{B'\in\mathcal B_t}\operatorname{tr}(A B')$. Budget $B$ is feasible exactly when $\max_{A\in\mathcal A}\psi_2(A)\ge T_2-B$. At every feasible budget the sharp loss is
$$
 T_1-\max_{\substack{A\in\mathcal A\\ \psi_2(A)\ge T_2-B}}\psi_1(A). \tag{4}
$$
Conditional on all indices the three sources are independent with their own posterior laws. The conditional product mean, the unique squared-error minimizer up to null events, is the product of the two local means. Thus use $M_i/p_i$ as the weight word and $N_j/q_j$ as a private word. The energy captured by the conditional expectation is exactly the trace gain. The remaining energy is the loss by orthogonality. Both request maxima can be realized at the same $A$, proving (4) and its converse. A receiver that must learn the source law or the codebook from extra messages needs a different bit count.

The first-moment sets give an explicit finite-dimensional invariant. In particular their support functions use only expected maxima of affine scores when every word is allowed. At a solution freeze the posterior-mean books. The fixed-book construction above then supplies local extreme rules and at most one split observation for the shared rule, attaining the same optimum (or improving slack on the second loss). Replacing those books again by conditional means cannot increase either loss. The fixed-book polynomial guarantee does not automatically apply to the optimization over books in (4).

For finite rational sources one can obtain the first-moment polytopes directly from the atoms and local mixing weights. Equations (4) and the constraints on nonnegative masses and signed first moments are semialgebraic after splitting zero-mass cases. They give an exact finite test by real quantifier elimination for rational or real algebraic inputs and budgets. The finite characterization offers no efficient general real-algebraic solver. Conditional dependence can invalidate the posterior factorization. [Rank and support](source-rank.md) gives a different exact test for that case and an example where no optimal factor code exists.

## Check and boundary

Run `python3.11 -B check_source_moments.py` and compare [the result](check_source_moments.txt). The rational replay checks a hidden-class problem using a direct source summation and all local pure policies. It verifies (3), tests a conditional menu with mandatory randomness and checks the posterior gains in (4) on non-Gaussian matrices. The tests are finite examples. The compactness and separation arguments are mathematical proofs.

Under this information constraint neither the singular values of one target nor the marginal second moments determine the answer in general. For example the [one-bit sign source](binary-source.md) and the covariance-matched Gaussian have different optimal losses. The moment sets encode which correlations the bits can actually preserve. They can also distinguish menus with the same size but different overload behavior. Allowing one joint encoder for all three observations or a hard error cap on every draw would require a different converse.
