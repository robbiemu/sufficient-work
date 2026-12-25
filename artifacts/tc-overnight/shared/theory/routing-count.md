# A sharp slot count for the independent spectral bound

A weight codebook may route to **overlapping** banks of private messages. Cycles are allowed. How much overlap can be guaranteed harmless before knowing the posterior products? Count slots, meaning the individual columns of those private messages. There is a sharp answer for the value above the second loss floor. A spare slot gives a stronger result about attainment.

## Model and precheck

Use the [fixed routing, vector product decoder](forest.md#contract) and locally factored frequencies of the [forest problem](forest.md#precheck). The graph and sign restrictions from that problem are dropped. Index probabilities, private routing and book sizes are fixed. The shared word is $m\times k$, the private words $k\times n_t$ for tasks $t=1,2$. A sample sends the three indices, charging the sum of their separately rounded binary logarithms. The books store $pmk+k(q_1n_1+q_2n_2)$ public real entries for field sizes $p,q_1,q_2$. Optimize the entries before transmission. Use identity transforms and exact multiplication without clipping or nearest constraints. There is no amplitude or precision cap. No changes to routing, side channel or arbitrary output lookup are allowed. As in that problem use mean squared Frobenius errors $D_t$ with finite second moments and a hard bound $D_2\le B$ on that expectation.

Group equal neighborhoods of more than $k$ slots into distinct large classes $S_i$. A smaller neighborhood $T$, including size $k$, is called small and kept separately. A slot includes its task and private word index, so distinct active columns carry separate vectors. Every row sees all columns of each routed word. Locally within a large class let the mass of a shared index $a$ and each column $c$ of the corresponding private index be $w_{ac}=\alpha_a\beta_{ic}>0$. This is checkable in the routing table, and automatic in single-row classes. Let $r_i$ be the number of stacked output coordinates in class $i$. Require **$r_i\ge k$ for each large class**. There is no height condition on small rows.

Put $d_i=|S_i|-k$ and $U_J=\bigcup_{i\in J}S_i$. Test
$$
                 |U_J|\ \ge\ k+\sum_{i\in J}d_i
                 \qquad(\varnothing\ne J).                       \tag{C}
$$
The optional stronger check **(C+)** asks for one more slot in (C) when $|J|\ge2$, and requires $|S_i\cap T|<k$ for each small $T$ and large $S_i$. The singleton version of (C) always holds with equality. Both tests are purely combinatorial. A bank with a few common reference messages and many bank-specific messages is a natural candidate. The exact cost of checking is given below.

## What the tests guarantee

Relax the model by making separate private copies for all large classes and allowing every small row to predict its own conditional means. Write $Q_{ac}$ for the conditional mean target column and $R_t$ for the task's sum of conditional variances with their masses. Centering at these means leaves a weighted least squares problem. Let $A_i$ have columns stacking $\sqrt{\alpha_a}Q_{ac}$ for $a$ in class $i$. Its diagonal matrix $D_{it}$ has $\beta_{ic}$ on task $t$ slots and zeros elsewhere. Put
$$
 H_{it}=A_iD_{it}A_i^\top,\quad C_t=R_t+\sum_i\operatorname{tr}H_{it},
 \qquad b_t=C_t-\sum_i K_k(H_{it}),
$$
where $K_k$ sums the top $k$ eigenvalues. For $B\ge b_2$ the relaxed minimum is
$$
 L(B)=C_1-\inf_{\lambda\ge0}
  \left(\sum_i K_k(H_{i1}+\lambda H_{i2})-\lambda(C_2-B)\right).       \tag{1}
$$

**Theorem.**

1. Below $b_2$ there is no code. Under (C), **every** $B>b_2$ is feasible, and $L(B)$ is the exact infimum there, for arbitrary posterior means, including zeros. At $b_2$ the same formula is the right limit. Feasibility and equality at the floor need a separate test. An approaching sequence for any strict budget consists entirely of feasible codes.
2. If (C) fails, some finite source on that support with the same index law has $R_t=b_t=0$ and $L(B)=0$ at every nonnegative budget, yet the sum of the actual two errors is bounded away from zero. Thus (C) is **necessary** for the first assertion uniformly over sources.
3. Fix the positive masses. Under (C), outside a Lebesgue null set of the large classes' mean matrices, $b_2$ itself is feasible with attained value $L(b_2)$. All but finitely many budgets above it have attained value $L(B)$. Under (C+) the exceptional budgets disappear. For **every** $B\ge b_2$ a maximizing construction attains (1). The same generic set works for all small-row targets.

The last assertion concerns generic real mean tables in their full coordinate space. It can be vacuous for a source distribution restricted to a lower-dimensional family, such as tied or quantized inputs. No frequency claim for such populations follows. A deterministic certificate for an individual proposed solution is supplied below. Even under (C+) one must check the actual data for exceptional coincidences. The [signed forest examples](signed-forest.md#small-exact-examples) include such failures.

### Relaxation

In the weighted coordinates, factor the stacked predictions as $U_i Z_i$, with the positive row scaling included in $U_i$. For a given column space the best prediction of each column is its orthogonal projection. In the relaxation choose rank-$k$ orthogonal projectors $P_i$ independently. The task gain equals $\sum_i\operatorname{tr}(P_i H_{it})$. The [two-trace proof](forest.md#the-all-budget-formula) applies without signs or support conditions to this lower bound. In brief, allow symmetric $0\le P_i\le I$ with trace $k$. At an extreme optimizer with one additional global inequality no block can have fractional eigenvalues. Otherwise two fractional eigenvalues permit a nonzero two-sided symmetric perturbation preserving the block trace and the scalar constraint. The convex value is continuous in the interior, and from the feasible side at the floor by compactness. A scalar supporting price and eigensums give (1). At the floor maximize second gain first and then first gain within that face. Interchanging the roles gives the smallest budget at which the first floor is attainable in the relaxation. Between these two budgets a finite positive supporting price exists, and the chosen projectors maximize each priced trace.

### Linear assembly for given predictions

Choose a $k$-column basis for each relaxed local plane. Express the projected columns in that basis, yielding $k\times |S_i|$ private matrices $Z_i$. These are coordinates **before** multiplying columns by $\sqrt{\beta_{ic}}$. Suppose each $Z_i$ has full row rank. Take each kernel $\ker Z_i$, of dimension $d_i$, extended by zero to all slots. Let $L_0$ be the orthogonal complement of the sum of these kernels. For each large set require that the projection of $L_0$ onto its slots have dimension $k$. For each small $T$ require dimension $|T|$. These tests are linear rank checks.

Choose $k$ rows of $L_0$ whose restrictions have these ranks simultaneously. Indeed each required maximal minor can be chosen nonzero on some tuple of rows, and a finite product of the corresponding nonzero polynomials is nonzero somewhere. The global private columns so obtained restrict on $S_i$ to a left invertible change of $Z_i$, because the two row spaces agree. Apply the inverse on the right of the shared basis and undo the shared row scaling. On each small row solve for the shared word by interpolation on independent private columns. This realizes all the proposed predictions. The large-set tests are also necessary if the proposed stacks have rank $k$. A small set might fit at lower rank for special targets.

A sufficient condition for this rank check is the following. For each target set $T$ in the test, project the extended kernels to the coordinates **outside** $T$, excluding its own kernel if $T$ is large. Require the resulting linear map on their external direct sum to be injective. Then the only vector in the sum supported on $T$ is an own-kernel vector, or zero for a small set. Orthogonal complements give the claimed dimensions. The direct-sum test can reject compatible coincidences, so failing it is inconclusive.

### How many exceptional coordinate tuples?

Consider matrices $Z_i$ as free variables. A failure of the sufficient injectivity test has a nonempty support $J$ among the other classes, with nonzero vectors $\xi_i\in\ker Z_i$ for $i\in J$ summing to zero outside $T$. Before imposing $Z_i\xi_i=0$, the possible tuples of vectors up to a common multiplier have dimension
$$
              \sum_{i\in J}|S_i|-|U_J\setminus T|-1 .
$$
Indeed there is one independent equation per outside slot, and one can normalize any one nonzero coordinate to one. If no such tuple exists, omit that case. For fixed vectors solve $k$ independent equations in each $Z_i$ by eliminating one column at a nonzero coefficient. Thus the failing tuples are covered by finitely many rational parametrizations of codimension at least
$$
              1+|U_J\setminus T|-\sum_{i\in J}d_i.                 \tag{2}
$$
Here and below a parameter count is an upper bound on the size of the image. Free matrices outside $J$ are included in the ambient count.

For a large target apply (C) to $J$ together with that target. For a small target subtract at most $k$ from $|U_J|$. Hence the bound is at least one under (C) and at least two under (C+), including the singleton small-target case by its intersection test. Rank-deficient $Z_i$ are excluded using ordinary minors.

We use two elementary facts about the dimension count. A smooth image of fewer real parameters in an ambient Euclidean space has measure zero. Cover the open domain by countably many compact boxes with bounded derivative, then subdivide into cubes of side $h$. Total covering volume in output dimension $N$ is $O(h^{N-p})$ for $p$ input parameters. Also a rational image with fewer parameters satisfies a nonzero polynomial identity. Monomials through degree $s$ in the $N$ outputs number on the order of $s^N$. Clearing denominators with a common product raised to $s$ gives polynomials of degree $O(s)$ in $p$ variables, in a space of dimension $O(s^p)$. Linear dependence for large $s$ yields the identity. A finite union uses the product identity. A nonzero polynomial has a null zero set by induction and the univariate root bound.

### Arbitrary data above the floor

Consequently full-rank $Z_i$ passing all assembly tests are dense under (C). Given arbitrary relaxed projections, even deficient ones, choose their local bases and coordinates. Perturb the coordinates arbitrarily little to a passing tuple. The large predictions converge and every small target is exact by interpolation. The required entries of the books need not stay bounded. To respect $B>b_2$, first optimize with $B_j<B$ tending up to $B$ and $B_j>b_2$. Perturb so the increase in each loss is smaller than both $B-B_j$ and $1/j$. This proves part 1. Search of nearby rational tuples followed by the rank test suffices for real inputs with an exact arithmetic oracle. For algebraic inputs every acceptance and cost test can be performed algebraically.

### Why a failed count is decisive

Choose $J$ violating (C). A global $k$-row private matrix restricted to $U_J$ has at most $k(|U_J|-k)$ coordinates after normalizing some nonsingular $k$-column minor to identity. If all large restrictions have rank $k$, each of their row spaces has $k d_i$ freely varying coordinates in a chart obtained by fixing its own identity minor. Extracting all these local coordinates from the global chart is rational. Since $k(|U_J|-k)<k\sum_{i\in J}d_i$, the images, even taking all global charts, lie on a proper polynomial zero set in the chosen local charts. Use local coordinates off that zero set. Such tuples exist even with rational entries.

Realize the local targets as products of those private coordinates with arbitrary full-column-rank stacked matrices of height $r_i$. Make the other classes locally exact at rank at most $k$, and set small targets to zero. This gives a finite source. On a draw of the prescribed indices use the corresponding shared row block as $X$ and take the designated local private columns as $Y_t$, with the row scaling removed as needed. Thus the target on each incidence is deterministic. Index and factor observations may be dependent as allowed by the fixed joint law. If necessary distinct labels can be retained in the fixed routing. No claim of a given nearest partition is needed. The relaxed solution has both errors zero.

If predictions could approach all those targets, their large stacks in $J$ would eventually have rank $k$ and nonzero chart minors. Their row spaces would therefore be the restrictions of a common private matrix and would converge to the selected local row spaces. This contradicts the polynomial identity, which is continuous in those charts. Hence the combined error has positive infimum. At any sufficiently small positive $B$ the independent prediction of simultaneous feasibility and zero first infimum must fail.

## One generic set for every budget

Here is the uniformity argument. Put $N=\sum_i r_i |S_i|$. Exclude the null sets where $A_i$ or its individual task submatrices fail to have maximal possible rank. Write $q=|S_i|$ in the next calculation.

### Positive prices

For $\lambda>0$ the priced Gram $H=A_i D A_i^\top$ has $D=D_{i1}+\lambda D_{i2}$ positive diagonal. Represent a maximizing $k$-plane in a coordinate chart by a basis matrix $P$ with some $k$ rows equal to the identity. It costs $k(r_i-k)$ parameters. Use the graph complement $Q$ obtained, in row order, from $P=[I;X]$ by $Q=[-X^\top;I]$. Write
$$
                A_i=P Z_i+Q W_i .
$$
Invariance of the plane requires $Z_i D W_i^\top=0$ since the two basis Gram matrices are invertible. The projected data have rank $k$, as the largest $k$ eigenvalues are positive. For given $Z_i$, solve the $k$ independent equations per row of $W_i$ on any nonsingular minor. The additional number of free parameters beyond $Z_i$ is
$$
        k(r_i-k)+(r_i-k)(q-k)=(r_i-k)q .
$$
In particular each count in (2) transfers without loss from coordinates to data at fixed price, using rational charts. This is an incidence count, with no assumption that the optimal coordinates are sampled independently.

Include the **one scalar** $\lambda$ in this parametrization of bad pairs of data and prices. Under (C+) the bad inputs use at most $N-1$ parameters. Their projection to the data is null, even allowing all prices and all maximizing planes. Under (C) the image in data-price space has at most $N$ parameters and therefore satisfies a nonzero polynomial equation $p(A,\lambda)=0$. Exclude the null set where all coefficients in $\lambda$ vanish. For every remaining data tuple there are only finitely many candidate bad prices.

### Endpoint planes

For either ordering of the tasks take a plane maximizing the priority gain, then the other gain among such maximizers. Denote the priority slots by $a$ and the other slots by $b$. When $|a|\ge k$, the same rational count applies, using only priority weights in $D$. The priority coordinates $Z_a$ have rank $k$. Otherwise the priority columns are independent and fully retained, so $W_a=0$. In the perpendicular complement of their span the plane uses $k-|a|$ top directions of the projected second matrix. Those eigenvalues are positive by maximal combined rank. Consequently $Z=[Z_a,Z_b]$ has rank $k$. With $J_0$ a rational basis of $\ker Z_a^\top$, invariance on the complement implies
$$
                     J_0^\top Z_b D_b W_b^\top=0 ,
$$
where $D_b$ denotes the positive diagonal on the other slots. Indeed the vectors $P(P^\top P)^{-1}J_0$ span the part of the chosen plane perpendicular to the priority columns. These are $k-|a|$ independent equations per complement row. Including $W_a=0$ leaves exactly $q-k$ free parameters per complement row as before. Again there are finitely many rational charts. No scalar price is needed here, so (C) suffices for the null-set exclusion at both endpoints.

### Finitely many prices give finitely many budgets

For generic data and every positive price the positive eigenvalues of the priced Gram are distinct. To verify this, at a repeated positive eigenvalue choose a two-plane inside its eigenspace. At fixed price write $A_i D^{1/2}$ in smooth orthonormal bases of that plane and its complement. The choice of plane costs $2(r_i-2)$ parameters. Its two data rows must have the same nonzero norm and be orthogonal. This costs $q+(q-1)-1=2q-2$ free parameters, by choosing a nonzero first row and a unit direction in its complement. Every other row is orthogonal to both and costs $q-2$. The sum is $r_i q-2$. Finite coordinate charts and smooth local orthonormal bases suffice. When $r_i=1$ there is no such pair. Adding $\lambda$ still gives a null set of data. Repeated zero eigenvalues are irrelevant.

Thus every positive price selects a unique maximizing plane on every large class at generic data. If a budget lies strictly between the two endpoint regimes, the second constraint binds at a positive price and fixes $B=C_2-\sum_i\operatorname{tr}(P_iH_{i2})$ for that price. Each of the finitely many bad prices can therefore affect only one such budget. The larger-budget tail uses the lexicographic first-priority solution. The tight endpoint uses the lexicographic second-priority solution. This proves part 3.

## Checking a routing and using a certificate

Check (C) by minimizing $|U_J|-\sum_{i\in J}d_i$ with one specified class required, once for each possible specified class. Give a directed network a source with an edge of capacity $d_i$ to each class, an edge from each class to each of its slots with capacity larger than the sum of all $d_i$ and the number of slots together, and a unit edge from each slot to the sink. Force the designated class on the source side with another large edge. A minimum cut keeps every slot of the chosen classes on that side, giving exactly the objective plus $\sum_i d_i$. Conversely every candidate set supplies such a cut. Test (C+) by requiring two specified classes in turn for all pairs, plus the separate small-set intersections. Integer capacities permit the usual augmenting-path method. Each augmentation raises the flow by at least one and the all-source-side cut costs only the number of slots. Once no path remains, residual reachability gives a cut with the same capacity as the flow. This bounds the work by the number of singleton and pair tests times the number of slots times a graph scan, apart from the small-set checks.

This cost is before forming the posterior statistics, including the model products if required. Forming the two Grams costs $O(\sum_i r_i^2 |S_i|)$ and a dense price evaluation costs $O(\sum_i r_i^3)$ arithmetic. Find a price and maximizing projectors as in the [spectral proof](forest.md#the-all-budget-formula). For one requested answer, compute the kernels and test the projected dimensions by elimination. This is polynomial work on the actual matrices. Successful assembly may use a grid of private rows, trying values from zero to the total degree bound on the product of chosen minors, in coordinates of $L_0$. This terminates by polynomial interpolation but can require many trials. Charge the assembly, scalings, solves, product checks and any repeated queries. No speed, conditioning or precision bound is inferred from the generic statement.

For exceptional data one may still decide the exact feasibility and value questions at algebraic budgets using the [reachable prediction test](source-rank.md#complete-invariant-for-freely-designed-words), holding its routing fixed. The sharp combinatorial condition concerns the spectral **infimum above the floor** uniformly over data. The spare-slot test is sufficient for generic attainment across all budgets. We do not claim its necessity or any classification of all finite-rate models.


## Three examples

The columns below are the conditional means **multiplied by the square roots of their incidence masses**. Losses below are excesses above $R_t$ and the second allowance is $b=B-R_2$. Use single-column private words. Choose the listed shared indices uniformly, and choose uniformly among their incident messages in each task independently given the shared index. This gives the required local factorization.

Arbitrary such columns have a finite source interpretation even if a table of conditional means has high rank. Given a draw of indices flip a fair coin. On heads let the first column of $X$ be twice the unscaled first target mean, the first private factor the first basis vector and the second private factor zero. On tails interchange the tasks. Other columns of $X$ are zero. The index law is unchanged. Conditional means are as specified, and $R_t$ equals the summed squared lengths of the displayed scaled columns of that task. This construction uses a fixed joint law of indices and factors. Equivalently a joint randomized encoder observing the factors draws indices from their conditional law. If the targets are already jointly realizable on each draw one may instead take deterministic products, reducing the variances.

### A cycle with an exact answer for every budget

Take $k=2,m=3$ and three shared rows with neighborhoods
$$
         (a,b\mid u),\quad(b,c\mid v),\quad(c,a\mid w).
$$
The vertical bar separates tasks. This cycle passes (C+). The sum of individually rounded field lengths is six bits. At each row use scaled means $2e_0,e_1\mid e_1+e_2$ in the given order. For $0\le b\le3$ choose $0\le\theta\le\pi/4$ by $\sin(2\theta)=1-b/3$. The minimum first excess is
$$
                  3\sin^2\theta=\tfrac32\left(1-\sqrt{1-(1-b/3)^2}\right).
$$
Use zero excess for $b\ge3$. Negative $b$ is infeasible. Indeed the top two directions of the priced Gram at every $\lambda\ge0$ include $e_0$ and $z=\cos\theta\, e_1+\sin\theta\, e_2$ with $\tan(2\theta)=2\lambda$ in the interior. The smaller eigenvalue of the last two coordinates is at most $1/2$ by testing $(e_1-e_2)/\sqrt2$. The price bound, or its limit, is reached by projection onto this plane, with second excess $3(\cos\theta-\sin\theta)^2$.

Choose any pairwise independent global vectors for $a,b,c$ in the plane of private words. Each shared word maps its two first vectors in order to $2\sqrt6\,e_0$ and $\sqrt6\cos\theta\,z$. Set that row's unique second vector to $(1+\tan\theta)/\sqrt2$ times the **second** of its two first vectors. This realizes all the projections with the required masses. It is an explicit solution despite the cycle.

### Losing one slot

Take $k=m=2$ and rows $(a,b,c\mid u)$ and $(a,b,c\mid v)$. There are five slots, one short of $k+2+2$. Use first scaled columns $e_1,e_2,0$ and $0,0,e_1$, respectively, and zero second targets. Independent row fits give zero. Stacking the first columns gives an isometry of three columns, while every globally decoded stack has rank at most two. A unit vector in its kernel witnesses first squared error at least one. Keeping the first two columns and setting the common third private vector to zero attains one. One can use deterministic source products conditional on the indices. This gives a strict gap at every feasible budget.

### A tight count can lose attainment on an open set of data

For any $k\ge1$ take $m=k+1$, two large classes, $k-1$ common first anchors and one further common first slot $a$. Add a first slot $c$ and a second slot $b_1$ on the first class only, and a second slot $b_2$ on the second class only. Thus $d_1=2,d_2=1$ and $|U|=k+3$. Condition (C) holds at equality. Use the scaled anchor columns ten times distinct coordinate vectors perpendicular to a final plane with axes $e,f$. On the first class use
$$
                  a=e,\qquad c=e+f,\qquad b_1=-e+3f,
$$
and on the second $a=b_2=e$. At price $1/3$ the first two-dimensional block is $\operatorname{diag}(7/3,4)$ and the second has leading vector $e$. Both maximizing planes are unique. The first class projects $a$ to zero, the second keeps it. Their common restricted first matrices have ranks $k-1$ and $k$ while both joint predicted matrices have rank $k$. The global private restriction cannot have both ranks. At $b=1$ the first infimum is two and is unattained by price equality. The above-floor approximation theorem applies since the independent second excess floor is zero.

This obstruction persists for nearby mean tables, with the price and budget allowed to vary. Use continuous local bases near the given price for each dominant plane. Such bases are obtained by projecting the original basis vectors and orthonormalizing, since the separated spectral projector is continuous. One direct proof takes a converging subsequence of maximizing projectors and uses uniqueness at the limit. For the first class, the determinant of the projected common columns in these coordinates changes sign across price $1/3$. The moving plane direction has positive $f$ component. Its $e$ component changes sign with the off-diagonal entry $1-3\lambda$, by the eigenvector equation. The second determinant stays nonzero. Take a small closed price interval around the crossing on which the spectral gaps persist, the second determinant stays nonzero and the projected second loss exceeds the relaxed second floor. These facts and the opposite endpoint signs persist under small data changes by compactness. At an interior root take the budget equal to the summed second error of the two projections. The same rank contradiction applies. Thus the loss of a simultaneous guarantee under bare (C) need not be confined to a null set, even though for generic data the exceptional budgets are finite.

[Small exact checks](check_routing_count.py) · [Replay output](check_routing_count.txt)
