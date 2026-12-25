# The rank cost of storing one vector word for both products

Here the decoder must actually multiply decoded factors. The sources can be dependent. Even with three possible draws, finite messages and fixed rate, the infimum can fail to be attained. We give a precheck for attainment, a spectral solution for a class with nontrivial correlation, and an exact formula for the unrestricted finite-table problem.

The rate is for **transmitting a sample**, with real codebooks designed from the public law and fixed before the sample. We charge every data-dependent index. Free real public words and fixed public words lead to different questions. For fixed books and future unseen requests see [the moment formulation](source-moments.md). For a *pointwise* example of nonattainment with fixed decoder books but a noncompact inner transformation see [the gauge formulation](gauge-frontier.md).

## Decoder and information constraint

Let $X$ have shape $m\times k$, and $Y_t$ shape $k\times n_t$, $t=1,2$. Put $C_t=XY_t$ before any clipping and assume $T_t=\mathbb E\|C_t\|_F^2<\infty$. Encode to $I,J_1,J_2$ in finite message fields with $p,q_1,q_2$ indices respectively. The decoder uses real matrices $U_i,V_{tj}$ of the corresponding factor shapes and returns $U_I V_{tJ_t}$. No additional function of the other private field is allowed. Two task fields may have different books. The weight word is identical. Charge
$$
 \lceil\log_2 p\rceil+\lceil\log_2 q_1\rceil+\lceil\log_2 q_2\rceil
$$
bits, or the actual sum for separately packed subfields. There is no extra common selector, scale, sample-specific transform or receiver seed. Identity transforms suffice. Fixed public transforms undone inside the word maps are harmless if they preserve this decoder form. No constraint on word amplitudes is imposed unless stated.

Specify the admissible index rules before word optimization. A basic example is a separate encoder at each source with independent private randomness. The private inputs may arrive after the weight word has been stored, with no access to its index at the private encoders. Deterministic maps, an allowed joint encoder observing all sources and prescribed couplings of index laws are other cases of the general calculation. They yield different feasible moment sets. An encoder may be designed with knowledge of the books. The allowed **set** of rules here cannot change with the numerical words. For instance one can allow every map, or clip observations to a public grid before selecting indices. Requiring Euclidean nearest assignment to the final learned words is an extra constraint.

## Complete invariant for freely designed words

For an allowed encoding put
$$
 w_{itj}=\Pr(I=i,J_t=j),\qquad
 M_{itj}=\mathbb E[C_t\mathbf1_{\{I=i,J_t=j\}}].
$$
Use the joint feasible set $\mathcal H$ of these arrays, retaining which two arrays can occur together. On the positive blocks put $Q_{itj}=M_{itj}/w_{itj}$ and
$$
 R_t=T_t-\sum_{ij:w_{itj}>0} w_{itj}\|Q_{itj}\|_F^2 .
$$
Make a block matrix with row blocks $i$ and column blocks $(t,j)$, with $m$ scalar rows per row block and $n_t$ scalar columns per column block.

**All-budget theorem.** The exact achievable losses consist of the following pairs, with $(w,M)\in\mathcal H$ and **one** block matrix $D$ of rank at most $k$:
$$
 L_t=R_t+\sum_{ij:w_{itj}>0} w_{itj}\|D_{itj}-Q_{itj}\|_F^2. \tag{1}
$$
The sharp first lower bound at budget $B$ is the infimum of $L_1$ in (1) with $L_2\le B$. The budget is infeasible precisely when this set is empty. Missing blocks can be filled arbitrarily subject to the common rank constraint. A minimizing pair of arrays and rank completion gives an attaining **factor** construction. Attainment cannot be assumed.

**Proof.** Conditional squared error splits into the variance about the conditional mean and the squared distance from that mean. Stack all $U_i$ vertically, and concatenate every $V_{tj}$ horizontally. Their product has rank at most $k$. Conversely factor any $D$ of rank at most $k$ into those two rectangular matrices, padding with zeros to width $k$. Its blocks give legal public books. This proves the equality of the entire loss sets. The residual $R_t$ is the best possible loss of a decoder that gets the two stated indices and can return *any* function of them for that task. The second term is the extra cost of multiplication through one shared set of words.

For a **finite source** with probabilities $p_\omega$ and arbitrary separate index kernels $a_i(x),b_{tj}(y)$, the pair block is
$$
 (w_{itj},M_{itj})=\sum_\omega p_\omega a_i(X_\omega)b_{tj}(Y_{t\omega})(1,C_{t\omega}).
$$
Use simplex constraints for stochastic kernels and restrict to vertices for deterministic ones. This accounts for repeated observations and shared choices even when the two private tasks are statistically dependent. A constrained joint kernel can replace the product term by its conditional pair probability. For finite algebraic data and semialgebraic rules one obtains a finite system of polynomial constraints. In particular use the expansion $T_t+\sum(w\|D\|^2-2\langle M,D\rangle)$ to avoid division and use a rank factorization as variables. Real quantifier elimination on this system tests existence at budget $B$ and any requested first threshold. The lower endpoint of the feasible first thresholds and whether the endpoint belongs to the set are determined by the resulting univariate signs. Standard real-algebraic sampling of a nonempty fiber gives a witness for algebraic inputs and threshold. The test with both thresholds as free variables describes all budgets. This is a decidability statement with no practical runtime claim.

### A support precheck for attainment

For fixed $(w,M)$ draw an edge $i\sim(t,j)$ exactly when $w_{itj}>0$. If every component with edges is complete bipartite, the possible predictions on observed blocks form a closed set. Each component is just a matrix of rank at most $k$, characterized by vanishing minors. Factor those matrices separately with the same width. Their row and column indices are disjoint, so the factors assemble without conflict. Isolated vertices can use zeros.

More generally, suppose $\mathcal H$ is compact and **every** support in it passes this check. Then at every feasible budget a minimizer exists. Choose a minimizing sequence with bounded losses. Each positive limiting block must have bounded predictions along a tail of the sequence, since
$$
 \mathbb E\|\widehat C_t\|_F^2\le 2(T_t+L_t).
$$
Pass to a subsequence where the arrays and those predictions converge. The positive limiting blocks admit a common rank completion by the component test. For blocks whose masses disappear, their contributions $w\|D\|^2-2\langle M,D\rangle$ are bounded below by $-\|M\|^2/w$. The sum of these lower bounds tends to zero by uniform integrability of the **fixed** source energies. In detail $\|M\|^2/w\le\mathbb E[\|C_t\|^2\mathbf1_{\text{block}}]\le K w+\mathbb E[\|C_t\|^2\mathbf1_{\|C_t\|^2>K}]$. The limit thus has both losses no larger than the respective lower limits. The second budget survives and optimality follows.

Separate stochastic or deterministic maps on a finite source have compact $\mathcal H$. If every pair of positive-mass observations $(x,y_t)$ has positive joint probability, then for separate independent seeds all positive-marginal indices meet, and the test holds for every policy. Ordinary finite calibration data with zeros in the joint table can fail this precheck. Compact amplitude limits on all books also give existence with compact $\mathcal H$, by direct compactness for the expanded losses.

The graph criterion is exact for closedness of the unrestricted **prediction set** when $1\le k\le\min(m,n_1,n_2)$. A noncomplete connected component contains an induced path of length three, by taking the first three edges on a shortest path between opposite nonadjacent vertices. Its two row and two column blocks have three observed corners. Label them $(1,1),(1,2),(2,1)$ after relabeling. Use the first $k$ rows and columns, with every other entry and every other vertex factor zero. Take the active weight factors $\epsilon I_k,I_k$ and private factors $I_k,\epsilon^{-1}I_k$. At positive $\epsilon\downarrow0$ the observed corners tend to $0,I_k,I_k$ respectively. The two identity products would force their square subfactors to be invertible, contradicting the zero corner. The unobserved fourth corner absorbs the divergence. A failed graph test permits this obstruction. It alone does not prove a particular source's target unattainable.

### Three scalar draws with no attaining code on an open budget interval

Use $m=n_1=n_2=k=1$, identity transforms, no clipping, and the following equally probable states.

| $X$ | $Y_1$ | $Y_2$ | $C_1$ | $C_2$ |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 |
| 1 | 2 | 0 | 2 | 0 |
| 2 | 1 | $1/2$ | 2 | 1 |

Give the weight and first request one bit each and the second request zero bits. Allow all deterministic local encoders. The same answer holds with private randomization or even arbitrary joint stochastic encoding using the same fixed books and decoder. The sharp first infimum is
$$
 \begin{array}{c|c|c}
 B & \inf L_1 & \text{attained}\\\hline
 B<0&\text{infeasible}&\\
 B=0&4/3&\text{yes}\\
 0<B<1/6&0&\text{no}\\
 B\ge1/6&0&\text{yes}
 \end{array} \tag{2}
$$

When $B=0$ the second decoder's unique word must be nonzero. Thus the first two states must have weight zero, costing at least $4/3$ on the first product. Use decoded weights $0,0,1$ in state order, first private word 2 and second word 1 to attain it.

For $\epsilon>0$ use decoded weights $\epsilon,\epsilon,1$ in state order. Let the first input values 1 and 2 decode to 2 and $2/\epsilon$ respectively. Keep the second word equal to one. This gives $(L_1,L_2)=(4\epsilon^2/3,2\epsilon^2/3)$, tending to zero at any fixed positive budget. But $L_1=0$ requires a zero product in the first state, hence a zero word in at least one of its two fields. A zero weight word leaves only one nonzero weight word. A zero first-request word leaves only one nonzero first-request word, so the two equal nonzero first products force the same weight in this case too. Thus both other states must always use the **same** nonzero weight word. This counting argument also covers joint encoding. Their second predictions are identical, say $v$, costing at least $(v^2+(v-1)^2)/3\ge1/6$. This is tight with weights $0,1,1$, a constant first word 2 and second word $1/2$.

The example allows **every** local partition. Diverging word amplitudes, a missing pair of indices and reuse of one word across requests jointly matter. If the decoder could see all indices and return the pair without multiplying through a common word, the weight bit distinguishing the last state and the request bit distinguishing $Y_1=2$ would identify all three states. Both errors could be zero.

## A spectral answer with independent indices

Fix an encoding with $w_{itj}=\alpha_i\beta_{tj}$, the products of the corresponding marginal probabilities. This is a check on the **indices**. It can hold for dependent sources. Independence of sources suffices with separate local encoders and independent coins. It need not suffice under a joint encoder. Omit zero-mass indices. Make $F_t$ from blocks $\sqrt{\alpha_i\beta_{tj}}Q_{itj}$ and put $H_t=F_t F_t^\top$. Let $d$ be the smaller of $k$ and the number of scalar rows in $F_t$, common to both tasks. Write $K_d(H)$ for the sum of the $d$ largest eigenvalues.

Set $r=T_2-B$. Budget $B$ is infeasible exactly for $r>K_d(H_2)$. Otherwise the best first loss is
$$
 \boxed{T_1-\inf_{\lambda\ge0}
       \big\{K_d(H_1+\lambda H_2)-\lambda r\big\}.} \tag{3}
$$
The loss optimum is attained by deterministic public words for this encoding, including at the feasibility threshold. The price infimum there may require a limit.

**Proof.** Scale the row and column blocks of $D$ by the positive square roots of their marginal masses. This preserves rank. For a fixed column space of dimension at most $d$, projecting $F_t$ onto it minimizes each task separately. One can extend the space to dimension $d$ without increasing either loss. Thus for an orthogonal projector $P$ of rank $d$ the gains are $\operatorname{tr}(P H_t)$. The best possible second gain is $K_d(H_2)$ by diagonalizing $H_2$ and filling its leading $d$ directions.

Relax to symmetric $0\preceq P\preceq I$ with $\operatorname{tr}P=d$ and $\operatorname{tr}(P H_2)\ge r$. Maximize the first gain. A maximum occurs at an extreme point of this compact feasible set. A single fractional eigenvalue is impossible by the integer trace. If at least two were fractional, the real symmetric matrices supported on their eigenspace would have dimension at least three. There is a nonzero perturbation with both traces zero, small multiples of which work in both directions, contradicting extremality. Thus some optimum is a projector. This argument uses **one** extra budget.

Each nonnegative multiplier gives the upper bound inside the infimum in (3), again by diagonalization. The optimal relaxed first gain as a function of $r$ is concave, nonincreasing and finite on $(-\infty,K_d(H_2)]$. At each interior $r$ choose a supergradient $-\lambda$. Every gain pair $(g_2,g_1)$ then has $g_1+\lambda g_2\le\mathrm{opt}(r)+\lambda r$, proving equality. At the right endpoint take interior $r$ increasing to it. Compactness gives continuity from the left there by subsequences of maximizers. Evaluating their upper price bounds at the endpoint proves equality there too. Use an extreme optimal projector, form $PF_t$, undo the scalings and factor the concatenation. This is the matching construction. The relaxation certifies a single shared subspace even when a supporting eigenspace has ties.

**Where the nuclear norm enters.** At price $\lambda$ write $F=[F_1\ \sqrt\lambda F_2]$. The minimum weighted loss at this price is
$$
 R_1+\lambda R_2+\sum_{i>d}\sigma_i(F)^2 .
$$
The last term is the cost of forcing both posterior products through the same $k$ channels. If $s=\operatorname{rank}F>d$ it is at least
$$
 \frac{(\|F\|_*-\sum_{i\le d}\sigma_i(F))^2}{s-d}
$$
by Cauchy–Schwarz, with equality exactly for a flat positive tail. The exact invariant uses the spectrum of the **concatenated posterior** at each price, together with the irreducible errors. The individual output nuclear norms omit relative orientation. When $Q_{itj}=A_i B_{tj}$ through width $k$ with the **same** $A_i$ for both tasks, the concatenation already has rank at most $k$ and this rank charge vanishes. Independent local sources with finite second moments and independent local encoding give such a factorization by posterior means.

For nonseparable or partially zero weights a related formula uses one subspace $S$ in the stacked row coordinates, $\dim S\le k$. For private index $(t,j)$ let $E_{tj}$ scale row block $i$ by $\sqrt{w_{itj}}$. Give missing $Q$ blocks any finite values. The least loss for each task at fixed $S$ is
$$
 T_t-\sum_j\left\|\operatorname{Proj}_{E_{tj} S}\big(E_{tj}Q_{\cdot tj}\big)\right\|_F^2 ,
$$
where the projections apply column by column. This is ordinary least squares in the scaled coordinates. Every projected column has a preimage in $S$, so both sums can be attained simultaneously. Optimize over the same $S$ for both tasks. Zero blocks can make these image spaces change dimension discontinuously, as (2) illustrates.

### Two nonparallel products through one scalar

Take two equiprobable draws with $X=1,2$ respectively. Put $Y_1=1,0$ and $Y_2=3/5,2/5$ respectively. Give $X$ one bit and each request zero bits. The weight can identify its row. Even if its rule is optimized with private randomness, the mean decoded weight in each state can replace the random one by Jensen, with one word per state. Thus a deterministic column vector with two entries is unrestricted, and both output columns must lie on its line.

Here the unscaled target columns are $z_1=(1,0)^\top$ and $z_2=(3/5,4/5)^\top$. The price matrices are $H_t=z_tz_t^\top/2$. Negative budgets are infeasible. The first optimum is zero for $B\ge8/25$ and otherwise
$$
 \frac12\left(\frac45\sqrt{1-2B}-\frac35\sqrt{2B}\right)^2. \tag{4}
$$
Indeed an unoriented line must be within $\arcsin\sqrt{2B}$ of the second target, in the angular distance modulo $\pi$. Projecting both targets onto the allowed line closest to the first gives (4) by subtracting this angle from $\arcsin(4/5)$. Send its two unit-vector entries as weight words and the two inner products as the private constants.

For $B=49/1250$ the line through $(4/5,3/5)^\top$ gives $L_1=9/50$. It has zero off-diagonal entry in $H_1+(25/14)H_2$ in its adapted orthonormal basis and gives the larger diagonal entry. This proves the lower bound with a rational multiplier. Replacing $z_2$ by $z_1$ preserves both individual posterior nuclear norms and makes the entire attainable frontier zero for nonnegative budgets. For the original two targets at $B=0$, no finite multiplier makes the second target line an eigenline of $H_1+\lambda H_2$. This explains the limiting price in (3).

**Outside the two-product result.** For three targets, use unit vectors on lines at $0,60,120$ degrees. This is the same source construction with three private constants and $Y_t=z_t/X$ entrywise. Normalize gains by the common energy $1/2$. Require the second and third gains each at least $1/2$. The contraction $I/2$ achieves all three half gains. Their sum is $3/2$ for every trace-one contraction since the three line projectors sum to $3I/2$. The relaxed optimum first gain is therefore $1/2$. A feasible rank-one line has angle between $75$ and $105$ degrees modulo $180$. Its best first gain is $(2-\sqrt3)/4$, strictly smaller. A code restricted to one fixed real set of words cannot use a fractional projector in this example.

### Which question this answers

A practitioner with fixed encoder indices can tabulate joint frequencies, test their marginal factorization, and form the posterior products before any decoder fit. Zero-bit requests always pass this test. Independently routed request codes pass in the population if the weight index is independent of each request index, even when within-cell outputs depend on both observations. Approximate factorization in a sample is insufficient for exactness in the population. For an explicit table, forming moments needs one product per state unless already available. With $a$ occupied scalar rows and $b$ occupied scalar columns in the dense scaled matrix, forming both Grams costs $O(a^2 b)$ arithmetic, and a dense eigenanalysis at one price costs $O(a^3)$ ordinary numerical work. Choosing a multiplier and verifying an exact optimum may require algebraic computations or an endpoint construction. At runtime the receiver looks up the pair and does the ordinary width-$k$ product. This result gives no inference speedup. No frequency on the separately studied fixed W4A8 grid is claimed for the free-book condition.

Equation (1) retains reachable message laws. Equation (3) removes the rank optimization under a check on a **fixed** encoding, and (2) rules out a universal demand for attainment in its specified unrestricted-word model. They do not determine a distribution-free rate formula for all source classes, nearest-code or nested quantizers, additional side information, variable-length codes, or arbitrary block lengths. The [pointwise fixed-grid experiments](../../reports/shared.md) use different constraints.
