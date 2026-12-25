# A complete invariant and a budget test with a freely chosen inner basis

This answers a version of [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) where the inner basis is optimized, decoder metadata is finite, and the encoder can correlate its choices across the two products. It gives an exact criterion at every budget. It also exhibits a case where the request for an attaining construction is mathematically impossible. The [finite W4A8 trial](../../plans/shared.md) has no such nonattainment problem.

## Information, rate and optimization order

Take real matrices $A$ of size $m\times k$ and $B_t$ of size $k\times n_t$, $t=1,2$. Write $B=[B_1\ B_2]$ and $C=[C_1\ C_2]=AB$. A fixed public mode provides a common orthogonal left map $L$, private orthogonal right maps $R_t$ and decoder books. Before any randomization the joint encoder sees the three matrices, chooses one of $M$ modes and one **common** $G\in GL(k,\mathbb R)$ and forms
$$
 X=LAG,\qquad Y_t=G^{-1}B_tR_t^\top,\qquad T_t=LC_tR_t^\top .
$$
It can also be required to put $(X,Y_1,Y_2)$ in a specified domain. All overload rules and tests below act on these transformed factors. They cannot inspect the original coordinates of $A,B$ or $G$ separately. The loss is measured against $T_t$ **before** clipping. Only products are requested from the decoder. It returns $L^\top UV_tR_t$, so $G$ need never be transmitted. If the original factors themselves must be recovered or the inner map must be applied to future unknown inputs, the model changes.

Partition all output rows into disjoint consecutive blocks. Each weight block $i$ has a finite list of equally shaped matrix words $u$. Single rows and one whole weight matrix are allowed. A private word $v$ is a complete decoded input matrix for its task. Lists may be given implicitly by factorized indices as specified below. There are no other decoder inputs. With maxima over modes, a fixed-length representation uses
$$
 \lceil\log_2 M\rceil+\sum_i\lceil\log_2 N_i\rceil+
 \sum_t\lceil\log_2 J_t\rceil
$$
bits for mode, weight words and private words respectively. If an input is transmitted as several fields, use the sum of the rounded-up field lengths. A scale, clipping rule, step or transform needed by the decoder must be fixed publicly or encoded by these fields. Public books and modes are fixed before the source. Their preparation, storage and use are separate from communication. A mode cannot secretly transmit a source-specific real codebook.

Prescribe each weight block law $p_i(u)$ and each private law $q_t(v)$ from $(X,Y_1,Y_2)$ and the mode. Deterministic quantizers are point masses. Every coupling of these laws is permitted, with **one realization** $U$ used twice. Randomness is at the joint encoder, with no decoder seed. Real-valued probabilities are idealized. For rational probabilities the encoder may sample by rejection from fair bits. Unknown future inputs, a bound on the random-bit count or separately operating encoders impose extra constraints. The budget is on **expectations conditional on the chosen mode and basis**,
$$
 D_t=\mathbb E\|UV_t-T_t\|_F^2,\qquad D_2\le b.
$$
Minimize $D_1$. Mixing entire modes or bases is a separate model.

For the complexity claim take rational data throughout, including the fixed books, orthogonal modes, domain coefficients and probability rules. Describe domains by polynomial comparisons and give probability tables by finitely many polynomial branches. The selection of transmitted words on each branch is explicit, including ties. Algebraic inputs work with real algebraic arithmetic. With no size restriction a finite collection of semialgebraic relations specifying probabilities and choices works too, by adding witnesses. Examples include the following rules.

* Squared-distance comparisons give deterministic vector nearest rounding in any specified positive definite rational metric. Comparisons can include saturation, rejection of overflow, or a finite, encoded scale. Tests on a word at a time need no equal-spacing assumption.
* Clipping followed by an adjacent unbiased draw on the clipped coefficient is piecewise affine in its **probabilities**. A common uniform threshold over a fixed set of components gives a vector law by sorting the fractional positions within their respective intervals. Fully specified independent choices give products of the probabilities instead. Coupling freedom is only between the specified blocks.
* A public finite nested grid can first clip each input to a bounded interval, round to a fine grid of step $h$, and send its index modulo $2r+1$. Decode the representative from $-r$ through $r$ times $h$. The fine and coarse rectangular spacings are $h$ and $(2r+1)h$. The decoder pays $\lceil l\log_2(2r+1)\rceil$ bits per $l$-vector in a packed field. Multiple fine intervals can yield the same word. Split the bounded input at **every** relevant interval, then combine probabilities of coincident decodes. Clipping or another explicit bound on the number of reached intervals matters. A periodic encoder over an unbounded range need not have finitely many polynomial branches.

## Which source data survive?

A complete invariant of the common inner action at fixed shapes is
$$
 \mathcal I=\big(C,\operatorname{im} A,\ker [B_1\ B_2]\big).
$$
This is an application of the [rectangular orbit lemma](../../../../drafts/gauge-floors.tex), Appendix B, to the horizontally concatenated right factor. Completeness here means classification of the source orbits. One fixed quantizer can identify more sources. In particular the two separate kernels omit the linear relations **between** the requests.

Here is an explicit reduction from this invariant alone. Work before the finite outer rotations. Let $E$ contain a basis of the image as columns, and $F$ contain a basis of the annihilator of the kernel as rows. Write $a=\operatorname{rank}A$, $d=\operatorname{rank}B$. Solve for the unique core $K$ with $C=EKF$. Enumerate by real variables
$$
 P\in\mathbb R^{a\times k},\quad Q\in\mathbb R^{k\times d},\qquad
 \operatorname{rank}P=a,\quad\operatorname{rank}Q=d,\qquad PQ=K . \tag{1}
$$
Use $X=LEP$ and $[Y_1\ Y_2]=QF\operatorname{diag}(R_1^\top,R_2^\top)$. Full ranks can be checked by nonzero Gram determinants. Empty ranks are allowed.

Necessity is immediate by factoring $AG$ through $E$ and $G^{-1}B$ through $F$. For sufficiency put $X'=EP,Y'=QF$. Define an isomorphism on $\operatorname{im}Y'$ by $Y'z\mapsto Bz$, using equality of the kernels. This intertwines $X'$ and $A$ there, so it identifies $\operatorname{im}Y'\cap\ker X'$ with $\operatorname{im}B\cap\ker A$. Extend it on the rest of $\ker X'$ to cover the rest of $\ker A$. To complete the map lift a basis of a complement of $\operatorname{im}C$ in $\operatorname{im}A$ once through $X'$ and once through $A$, and pair the lifts. The domain vectors just specified span the inner space, as is seen by applying $X'$, and likewise for their images. The resulting invertible $G$ satisfies $AG=X'$ and $GY'=B$. This gives a construction even at singular inputs. Any two sources with the same invariant therefore generate precisely the same feasible factor pairs.

The invariant is easy to compute. Row reduction gives both bases, the core and the lifts. If $k$ is small, store the bases and $K$, instead of materializing $C$ or a large nullspace basis. Starting with the supplied factors this takes $O((m+n_1+n_2)k^2+k^3)$ field operations. Forming the distortion coefficients can still require reading all product entries. No near-linear bit bound is implicit in this count.

## Exact all-budget test

Fix (1) and the mode temporarily. Use $z=(v,w)$ from the two private supports and put $r$ equal to the number of such pairs. Test a nonnegative table $\gamma_z$ with margins $q_1,q_2$. For weight block $i$ let
$$
 c_{i1}(u,v)=\|uv-(T_1)_i\|_F^2,\qquad
 c_{i2}(u,w)=\|uw-(T_2)_i\|_F^2 .
$$
Here $(T_t)_i$ is the corresponding row block. For $\lambda\ge0$ write $c_{iuz}=c_{i1}(u,v)+\lambda c_{i2}(u,w)$. On a distinguished node $z_0$ set $s_{z_0}=0$. For each block form a finite list $\mathcal S_i(\lambda)$ as follows.

* Take every spanning tree on the $r$ nodes. On each edge $zz'$ choose a word $u$ of the block. Solve the $r-1$ equations $s_z-s_{z'}=c_{iuz}-c_{iuz'}$. For $r=1$ the list is just the zero potential.
* For each resulting vector $s$ evaluate
$$
 W_i(s)=\sum_z\gamma_zs_z+\sum_u p_i(u)\min_z(c_{iuz}-s_z).
$$

**Theorem.** There exists an encoder with $D_1\le x,D_2\le b$ if and only if some single mode, (1), domain and $\gamma$ as above satisfy
$$
 \boxed{\quad\forall\lambda\ge0,\qquad
 \sum_i\max_{s\in\mathcal S_i(\lambda)} W_i(s)\ \le\ x+\lambda b .\quad} \tag{2}
$$
The same choice must withstand every $\lambda$. In particular it is generally invalid to optimize the basis separately at each slope and take a convex hull. The entire feasible budget set, with open and closed boundaries distinguished, is semialgebraic under the algorithmic assumptions. It yields a matching lower bound, the feasibility of a budget even when the best second error is an unattained infimum, and either an attaining construction or a construction to any positive excess over the infimum.

**Proof.** For a fixed $\gamma$ each weight block can couple to $z$ using its own transportation table with margins $p_i,\gamma$. These simultaneous choices are exact. Draw $z$ once, then draw the blocks independently conditional on $z$, using the normalized tables for each nonzero column. Conversely any allowed joint law gives these tables. This is the [fixed-law argument](shared-correlated.md) with arbitrary blocks of rows.

For one block the minimum expected weighted cost is the maximum of $W_i(s)$ over all potentials. This follows by finite transportation duality after maximizing each row potential at the minimum allowed by its inequalities. Translating all $s_z$ adds zero to $W_i$. Partition the normalized potential space by the hyperplanes of ties in its minima. On the closed cells the function is affine. The arrangement uses all pairs of nodes for each word, and after normalization each cell has zero lineality. Indeed a direction of a complete line in a cell must have every pairwise difference zero. A finite attained maximum on a cell thus occurs at a vertex. Active ties of full rank contain a spanning tree, because edges disconnected into two or more components would leave an undetermined additive shift. The displayed list therefore suffices, including degenerate and zero-mass cases. Every listed potential is allowed in the dual.

The product of the transport polytopes is compact and convex at the fixed data. Its loss image plus the nonnegative quadrant is closed and convex. A point outside can be strictly separated below by a nonnegative normal, since otherwise the infimum of the linear form would be negative infinity. A normal with positive first component scales to $(1,\lambda)$. A purely vertical separation also persists for a sufficiently large finite $\lambda$, since the loss image before adding the quadrant is compact. These are exactly the tests (2). Given a passing point, find transport tables with the two budget inequalities by linear feasibility. The conditional construction and the basis lifts above realize it.

Apply real quantifier elimination to (2), keeping $(x,b)$ free. At a supplied budget the fiber in $x$ is empty, a closed upper ray or an open upper ray. All losses are nonnegative. An empty fiber certifies infeasibility. Otherwise the left endpoint gives the sharp lower bound by the same test. Check the endpoint itself. On acceptance sample a feasible point there. On rejection sample at the endpoint plus any specified positive tolerance. Either sample gives actual tables and an inner basis. For real budgets these statements describe the ordered-real test, with an effective exact comparison procedure for rational or algebraic budgets. This proves all assertions. ∎

### How much enumeration is needed?

For fixed inner width $k$ and a fixed bound $r$ on the **joint active input support**, the number of real variables in (1)–(2) is bounded independently of the number of rows and columns. So is the number of free variables after adjoining $\lambda,x,b,\gamma$. The tree list per weight block has at most $r^{r-2}N_i^{r-1}$ entries for $r\ge2$. No product over the weight blocks is needed. The weight alphabets, template branches and finite modes here are explicit. For implicit input books require polynomially many polynomial tests generating the active list and probabilities in fixed dimension. Assume polynomial degrees, expanded sizes, coefficient bit lengths and all such tests bounded by polynomials in the description length. A fixed number of branch refinements suffices for the following algorithm.

1. Form sign cells for the law and domain tests in the basis variables. For deterministic componentwise or vector nearest rounding one can form all local comparisons at once and read off one entire private word per task on a cell. No enumeration of the product of the private alphabets is needed. Repeated or tied cells retain the specified tie rule. For deterministic weights the same shortcut applies.
2. On each piece, compare the entries in each minimum for all listed trees. After fixing those comparisons, compare the polynomials for each block's maximum. Use sign decomposition in the **same** bounded variable list, retaining lower-dimensional cells at every step. Now the left of (2) is a single polynomial on each piece. Use the pieces together to express a counterexample slope, eliminate that quantifier and then test existence of the common basis and table. The number of realizable sign conditions in each refinement, including sign conditions with zeros, is polynomial at fixed dimension. This avoids expanding a Cartesian product of maximizing tree choices.
3. Compute a sample at the requested point and solve the transport feasibility problem. At fixed basis the latter uses $r\sum_i N_i$ nonnegative entries plus its margin and budget equations or inequalities. For rational/algebraic samples a feasible basic solution can also be recovered by finite linear algebra. For a polynomial-size recovery at fixed $r$ there is a direct alternative. At the sampled basis and table, maximize the left side of (2) minus $\lambda b$ over $\lambda\ge0$. It is a concave piecewise-linear function of the slope with finitely many pieces, bounded above for the feasible budget, so a finite maximizing slope exists. At that slope find minimizing transports for each block, breaking ties first toward the smallest second cost and then toward the largest. These are ordinary transportation programs. For a positive maximizing slope the one-sided derivative conditions put $b$ between the two summed second costs. Interpolate the two solutions to second cost $b$. For a zero maximizing slope take the smallest second cost, at most $b$ by the right derivative. This gives a feasible optimum at the sample. Alternatively use a linear program with both budgets. For fixed degrees and dimensions, the bounded-dimensional sampling step on rational inputs can use one common algebraic field of bounded degree. This observation does not extend to an arbitrary list of unrelated algebraic input numbers. Charge field representation and sign operations separately when counting recovery work.

The first two steps have polynomial complexity at fixed $k,r$ with the indicated explicit polynomial input bounds. This is an application of real sign sampling and quantifier elimination, for example [Basu's survey, §§2.2–2.3](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf). The dependence on $k,r$ can be very large. This is a structural tractability result. It gives no practical speed claim. Without those bounds, an alternative exact test simply includes the finite transport tables as existential variables with both losses imposed. For many separately constrained input columns one can instead use the [moment-state formulation](many-columns.md) on each fixed support, with the local right-hand sides given by the chosen law. The state graph can be exponential. Equivalently enumerate the finite joint outcomes and impose all the required local equalities. Fixed-width tractability does not follow in that generality.

**Attainment.** Deterministic finite books with a finite outer menu give only finitely many loss pairs. Every nonempty budget fiber has a minimum even with strict tie rules and unbounded $G$. A compact feasible factor set and closed graph of the allowed probability laws also suffice, by compactness of the joint tables. A bound on both $\|G\|$ and $\|G^{-1}\|$ gives a compact basis set if imposed with closed inequalities. These bounds restrict the inner action and the orbit invariant alone then need not suffice. This last variant should use the supplied factors and explicit $G,G^{-1}$ as variables. It retains the fixed-dimensional argument.

## The two exterior spaces are sometimes indispensable

The examples use only nearest **vector** books, Euclidean distance on flattened blocks, identity outer maps and arbitrary nearest ties. The baseline unperturbed word is $W$. A book with two matrices $D_\pm$ consists of $W$ and $W\pm t D_+$, $W\pm t D_-$. Its base can win only when $|\langle D_\pm,X-W\rangle|\le t\|D_\pm\|_F^2/2$ for both directions. Five words cost three bits. A singleton costs zero. All rate counts use the same public books across the paired instances.

**Image.** Set $A_0=[e_1,e_2]$, $A_1=[e_1,e_2+e_3]$ in three output coordinates, and $B_1=B_2=e_1$ in two inner coordinates. Both products are $e_1$ for either source. Each private book is the singleton $\{e_1\}$. The common five-word book uses $W=A_0$, $D_\pm=E_{22}-E_{32}\pm E_{11}$ and $t=1/2$, with $E_{ij}$ the matrix units. At $A_0$ the identity gives two exact products. At $A_1$ rows 2 and 3 of $X$ agree in every basis. The two tested inner products are $-1\pm(X_{11}-1)$, so one magnitude is at least one, above $3/4$. Every alternative changes the first product coordinate by $1/2$ in magnitude. Both errors are exactly $1/4$ in every basis. The ranks, targets and joint kernel are identical.

**Joint kernel.** Use $A=e_1^\top$, $B_1=I_2$ and either $B_2=e_1$ or $B_2=e_1+e_2$. The targets are $[1,0]$ and $1$ in both cases. All individual kernels, the joint rank and the image agree. The common book is the singleton $\{e_1^\top\}$. Use five-word private books with $t=1/4$, centered at $I_2,e_1$ respectively. Their directions are $E_{21}+E_{22}\pm E_{11}$ and $e_2\pm e_1$. The first instance attains zero simultaneously with $G=I$. In the second instance $Y_2=Y_1(e_1+e_2)$. If both bases won, the common second coordinate $s=(Y_2)_2$ would obey $|s-1|\le 3/8$ and $|s|\le1/4$, impossible. A nonbase private word costs exactly $1/16$. Taking $G^{-1}=I$ attains $(0,1/16)$ and taking $G^{-1}$ with rows $(1,0),(-1,1)$ attains $(1/16,0)$. Thus the optimum is infeasible below zero, $1/16$ for $0\le b<1/16$ and zero afterwards. At $x=b=1/32$ taking the better basis separately at each slope passes every scalar test, because $\min(1,\lambda)/16\le (1+\lambda)/32$. No one basis works. The source relation between the two inputs alone changes the budget staircase.

## A feasible budget with no minimizing basis

Use scalar $A=1$, $B_1=1/3$, $B_2=1/2$, one common nonzero real $G$, identity outer axes and the public grid $\{-1,0,1\}$. Clip to $[-1,1]$ and use adjacent mean-preserving rounding on the clipped value. Charge two bits per coefficient, six bits in total. Allow any joint coupling. Write $g=|G|$. Each decoded product is zero or one, and the two nonzero indicators for task 1 have probabilities $\min(g,1)$ and $\min(1/(3g),1)$. Their sum exceeds one for every $g>0$. Within the unsaturated region use $g+1/(3g)\ge2/\sqrt3>1$, and outside it one probability is one and the other is positive. Hence the probability $p$ of a nonzero first product is strictly positive in every coupling. The losses are
$$
 D_2=1/4,\qquad D_1=1/9+p/3>1/9.
$$
For $g\ge1$, $p=1/(3g)$. Thus the budget is infeasible below $1/4$, and otherwise the sharp first error **infimum** is $1/9$ with no minimizer. The explicit sequence $g\to\infty$ attains any requested excess. Exchanging the tasks gives a second-error threshold that is itself infeasible at equality. This example precludes an unconditional theorem promising a minimizing encoder at every feasible budget in this class.

## The nuclear component and what remains

For fixed $\lambda\ge0$ write $H=[T_1,\sqrt\lambda T_2]$ and $Z=U[V_1,\sqrt\lambda V_2]$. Let $M_U$ and $M_t$ bound the Frobenius norms over decoded words, using the root sum of squared block maxima for $U$. Then $\|Z\|_*\le M_U\sqrt{M_1^2+\lambda M_2^2}=:R$. This follows by maximizing the trace against a contraction and applying Cauchy–Schwarz. Let $P$ be the Frobenius projection of $H$ onto the nuclear ball of radius $R$. A common singular basis with singular values $(\sigma_i(H)-\tau)_+$ gives this projection, using $\tau=0$ inside the ball, or shrinking until the sum is $R$ outside. This follows from the singular-value trace inequality followed by elementary Euclidean projection onto the nonnegative simplex.

Every realization has the exact decomposition
$$
 \|H-Z\|_F^2=\|H-P\|_F^2+\|P-Z\|_F^2+
 2\langle H-P,P-Z\rangle .
$$
The last term is nonnegative by the projection inequality. Thus the squared spectral excess $\sum_i\min(\tau,\sigma_i(H))^2$ is an unavoidable component of $D_1+\lambda D_2$. Equality requires and suffices that $Z=P$ almost surely. For a scalar overrange instance with $A=2$, $B_1=B_2=1$, maximum decoded magnitude one and endpoint clipping, $G=1$ gives $T_t=2,Z_t=1$ and equality at all slopes. For the preceding same-target vector pairs the spectral data and book radii agree yet the optimized losses differ. The component can also vanish entirely. The attainable remainder is governed by the cells, overload law and shared coupling in (1)–(2). A positive term depending on the output nuclear norm alone cannot apply to all finite-rate models, since nonzero outputs may be exactly represented.

This is a joint, instance-wise finite-product result for stated algebraic encoders. It leaves open a simpler distortion law uniform in growing dimensions and unrestricted transform descriptions, as well as operational questions about unbounded modulo encoders, side information at a separate decoder, unknown future inputs and actual inference work. It does not optimize arbitrary public codebooks over a source distribution.
