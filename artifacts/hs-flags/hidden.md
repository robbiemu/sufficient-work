# Adaptive recovery after hiding both axes of the switch construction

[ChatGPT 6.3 Pro's assessment](../../records/60190de5-9f32-4d60-a4ac-0ed3b63da80e.md) proposed testing the public regular sums against a hidden regular center with one minimum switch. Its [round obstruction](rounds.md) uses a path of private children. Here we hide the column order as well. A procedure can learn a set of column coordinates, find the region where they fail and change coordinates there. Two complications are that a region can look only half as large as it is, and a switch under investigation can erase a discrepancy that the procedure uses.

## Results and assumptions

Let $n=2^k$. Each probe reads one sign of the input. In a round all addresses are fixed before the replies of that round. Charge all setup and computation as in the [HS model](../kh-sprint-2026-12-19/h1/scan.md#statement). The results use the [explicit rank disperser](../kh-sprint-2026-12-19/h1/dispersers.md) specified below.

1. For the class defined next, recover the exact physical table as a linear circuit of size $O(n(k+1))$ from raw signs in deterministic $n\,\mathrm{poly}(k+1)$ work and probes in $O((k+1)^2)$ adaptive rounds. The circuit gives both sets of sums and supports [charged sign selection](../kh-sprint-2026-12-19/h1/circuit.md) in $\widetilde O(mn)$ work for a bank of $m$ rows.
2. At powers of four, in the same work, probes and rounds, accept every regular sign Hadamard of order $n$, and reject every table obtained from a regular member of the class by a single **sum-changing** minimum-area rank-one rectangle switch. Rejection supplies a fully read row or column with the wrong sum. The rectangle can cross the hidden regions arbitrarily. The observed table after the switch need not belong to the class.

In the second result regular means that the raw row sums are all $\sqrt n$. Column sums are then also $\sqrt n$, by multiplying the row equation by the transpose. There is no guarantee of rejection for other nonregular inputs. Early detection of one wrong line does not in general identify the two supports or give all sums. Neither result settles [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) or computes general independently centered [coded tests](../hs-actions/code.md).

The first algorithm uses whole rows to label physical columns. A fitted affine basis predicts all the columns except on an unknown region. Scattered probes locate enough of that region to replace the basis there. The second algorithm tries to learn the regular center by the same procedure. A whole line is either clean or immediately detects the switch. The main extra work is to make sure that a few switched cells among the scattered probes cannot hide a necessary update.

### The class

Write $\phi(w)=((-1)^{w_i})_i$ for binary column $w\in\mathbb F_2^n$. An affine set of columns refers to the **bits**. Orthogonality and real span refer to the **signs**. Normalize each physical column $j$ by its entry $\sigma_j$ on physical row zero, retaining the signs for restoration. Every resulting bit column has coordinate zero equal to zero.

Start with an affine injection $F_0:V=\mathbb F_2^k\to\mathbb F_2^n$ whose signs form a Hadamard basis. On a nonempty affine $B_1\subseteq V$ of size at most $n/4$, replace its bit columns by any affine injection on $B_1$ giving an orthogonal sign basis of the same real span. Keep all other columns unchanged. Continue on nested nonempty affine sets
$$
 B_{j+1}\subset B_j,\qquad |B_{j+1}|\le |B_j|/16.
$$
The new indexing on each replacement is any affine bijection to its new column set. Stop at any depth, including zero. The replacements have at most $k$ levels. We use normalized columns throughout. The order of the final columns, the sets, maps and depth are all unknown. Permutations and signings of both physical axes are allowed. In fact changing the normalizing row to $p$ acts on the bits by $w\mapsto w+w_p\mathbf1$, injective on the old normalized hyperplane. Row signs give a common translation after normalization. These operations preserve the model.

A replacement giving the same bit set can be skipped, by pulling back later sets along the affine change of parameters. More generally, whenever a set is learned with another affine indexing, transport the subsequent hidden domains along the corresponding affine bijection inside the current domain. Only the analysis uses these changes. Write $F_j$ for the basis after $j$ retained steps, in the learner's indexing. Thus $F_j$ is affine on $B_j$, though it can be nonlinear elsewhere. Take $B_0=V$.

### Why the single private path qualifies

Use the notation of [the lower bound](rounds.md#the-lower-bound). The ratios of the rows of $R_4$ are signed binary characters of its column index. Hence every row of $R_h$ is a signed character times a common column signing. Filling all children with $R_h$ gives the initial affine set after normalization. Change just the private child to its next all-regular tensor with the child's arbitrary row permutation. On the column block $c=c_*$ every ratio of two parent rows is again a signed character of $(j,e)$, since the child rows there still have the common column signing. This replaces an affine set with another affine set. The signs have the same span because both completions are Hadamard and agree on the other columns. At further levels include all preceding $e$ coordinates in the replaced block. The row ratios there are products of characters in the free coordinates. A final row signing in the leaf can be included in its affine replacement. The successive relative sizes are $1/P_i$, with $P_0\ge4$ and $P_{i+1}=4P_i^2\ge64$. Thus both completions in that argument qualify, even after arbitrary common or separate signed permutations. On the sum-changing pair in its regular orientation, exact recovery and [two products](rounds.md#actually-locating-the-switch) also locate the switch.

The faster round count in [the disclosed layout](rounds.md#charged-upper-bound-with-the-public-column-layout) uses the known positions of the binary digits. The [general tree procedure with a doubly logarithmic round count](../kh-sprint-2026-12-19/h1/tree_sparse.md) also uses a supplied column tree and allows unlimited computation. Here no column grouping is supplied. The argument just given uses the single path with the prescribed other children. It does not include every branching variant of the disclosed-layout upper bound.

## Two tools

**Affine addresses.** The [draft, Theorem 1 and the affine-address corollary](../../drafts/rank-dispersers-and-hadamard-signing.tex) and [prior review](../../records/267be07d-45c6-4506-bbff-863c1dada62d.md) supply the following input. In polynomial bit time in $m+1$ one can list polynomially many $d$-by-$m$ matrices such that each $d$-space has an injective restriction for at least one matrix, over $\mathbb F_2$. If $E$ is a full-row-rank system of $d$ equations, one such matrix $M$ has $ME^\top$ invertible. Listing $M^\top w$ for every $w\in\mathbb F_2^d$ and every listed matrix realizes every right side. Extend an independent smaller set of equations to $d$ for the proof. For $d=0$ use zero. This hits all nonempty affine flats of codimension at most $d$ in $2^d\mathrm{poly}(m+1)$ deterministic work including generation. Here $m=2k$ and $d=\min(2k,k+5)$, or $m=2l,d=l$ on a piece of size $2^l$. Thus the first list costs at most $32n\,\mathrm{poly}(k+1)$ and the second $2^l\mathrm{poly}(l+1)$. The argument assumes the rank disperser theorem, with no extra advice for selecting a successful matrix.

**Row frequencies.** On any affine domain $L=y_*+W$ where $F$ is affine with orthogonal sign columns, the row bits are
$$
 F(y_*+w)_i=c_i+x_i(w),\qquad x_i\in W^* .
$$
Every frequency occurs $n/|L|$ times. Indeed the sum of $(-1)^{x_i(w)}$ over $i$ vanishes for every nonzero $w\in W$ by orthogonality, so Walsh inversion gives uniform multiplicities. We can extend $F|_L$ to a global affine formula, called a chart,
$$
 \Gamma(y)_i=b_i+X(i)\cdot y,\qquad X:\{0,\ldots,n-1\}\longrightarrow V
 \text{ a bijection}.                                                     \tag{1}
$$
Assign all distinct whole-space extensions of each restricted frequency to its occurrences and adjust the constants at $y_*$. This uses only linear algebra in at most $k$ bits and grouping $n$ rows.

Write $W_L=\operatorname{dir}L$ for the direction of a flat. In a chart valid on $L$, a row class for $L$ consists of the rows with a fixed restriction $X(i)|_{W_L}$. On a class, any vector in the real sign span of $F(L)$ divided coordinatewise by $\phi(F(y_*))$ is constant. Conversely, the sign column at $y_*$ times the indicator of any such class belongs to that span. These facts follow by using all the characters indexed by $W_L$ on the restricted frequencies. In particular, a sign column orthogonal to this span has a balanced ratio to $\phi(F(y_*))$ on **each** class.

## Getting the first coordinates

The normalized binary rank of the true table is at most $(k+1)^2$. Its columns lie in the union of at most $k+1$ affine sets of dimension at most $k$, one from each level. Also, every bit column from every intermediate basis belongs to the binary span of the final columns. Each affine set has more than half its members left untouched in the final table. Those members affinely span it.

Use [collision pivots](../kh-sprint-2026-12-19/h1/structured.md#1-recover-a-compact-linear-image-of-the-true-columns). Start by reading the normalizing row. Project the bit columns to a list of designated whole rows, initially empty, calling the projection $P$. If two physical labels coincide, read both columns, find a differing coordinate, and append that whole row to the projection. It is independent of earlier designated rows. Stop when all projected physical labels are distinct. This also gives injectivity on **each** intermediate affine set, since a linear projection identifying two members of a flat could separate at most half its members.

Before using a predicted basis, make its projected labels pairwise distinct too. If two coincide, compute the two full predicted profiles from the description, read a row where they differ and append it to $P$. Discard a trial with identical predicted profiles. On the correct branch, independence follows because their bit difference lies in the true binary span and vanishes on the coordinates in $P$. Thus across all levels the projection grows at most $(k+1)^2$ times. Only these two collision procedures change $P$. We need injectivity within the true final table and within the current predicted basis separately. A predicted and a true column can have the same label while disagreeing elsewhere.

### Recovering an affine set with one missing region

Suppose $b$ is a power of two. We have $b$ distinct observed projected labels and access to the corresponding physical columns. Their full profiles include every member of an unknown affine set $A$ of size $b$ outside one possibly empty affine hole of size at most $\rho b$, $\rho\le1/4$. Other observations may have arbitrary profiles. The projection separates the observations and therefore separates $A$. In $O(1+\log b)$ rounds and $n\,\mathrm{poly}(k+1)$ work one can recover a list of at most 16 affine sets containing the correct answer. For $\rho<1/4$ the list has at most one member.

First find the possibilities for $PA$. The uniform law of the observed labels is within total variation $\rho$ of uniform on $PA$. This remains true on every prefix of the label coordinates, since affine images of a uniform flat are uniform on their image and projection cannot increase total variation. At each prefix keep every flat of size at most $b$ within that distance. Distinct uniform affine-flat laws have distance at least $1/2$. For two survivors of the same dimension at the endpoint, their intersection must have half their size. Equality in the triangle inequality forces the observed prefix law to be zero outside their union, equal to the common mass function on their intersection, and to give mass $1/4$ to the complement of each flat. Thus among survivors of a fixed dimension the complements are pairwise disjoint up to null sets and at most four survive. For $\rho<1/4$ at most one flat of any dimension survives.

Extend each current flat $U$ by one coordinate, either freely or as the graph of one affine bit $g$. The graph's overlap with the observed next-prefix law $p$ is
$$
 \sum_{z\in U}\min\{1/|U|,p(z,g(z))\}.
$$
Compute all graph overlaps by one Walsh transform in coordinates of $U$ of the difference of the two capped weights, together with their total sum. The distance is one minus the overlap. Enumerating the free extension and all $2|U|$ graphs, eliminating duplicates, and retaining the allowed flats costs $b\,\mathrm{poly}(k+1)$ per prefix. Use size exactly $b$ at the end. This gives at most four projected candidates.

Work in one such candidate's affine coordinates. Let $R$ be the affine hull of the missing labels, taking the empty hull to be empty. On a correct branch $R$ lies inside the projected hole. Reject a branch whenever its hull exceeds $\rho b$. Read the physical columns of an affine basis outside $R$ and fit every row by the affine function determined there. Such a basis exists since more than half the labels remain. Test the fits on labels of coordinate weight at most two outside $R$, again using whole columns. The weight-at-most-two list meets any consistent system of at most two affine equations by solving on pivot columns. If a fit differs from the true affine row, its error outside the projected hole contains such a system. Impose the differing bit, and if necessary violate one defining equation of the hole. Thus if all tests pass, keep the fitted set.

On a failure read the offending physical row in full. For each affine fit on the candidate flat, take the hull of $R$ together with all observed disagreements on this flat. Retain fits for which its size is at most $\rho b$. To find them, give missing labels value zero and observed labels the sign on this row. With $e$ missing labels a surviving fit has at most $\rho b-e$ disagreements, hence signed correlation at least $b-e-2(\rho b-e)\ge b/2$. A Walsh transform and Parseval give at most four signed candidates in this range, so their hulls can be checked directly. If $R$ is nonempty, two allowed hulls overlap and their union has size strictly less than $b/2$. Two different affine fits would disagree on at least $b/2$ labels. The same uniqueness holds even for empty $R$ if $\rho<1/4$.

Continue with the new hull for each survivor. Every such hull strictly increases, since a fit agreeing everywhere outside the old hull would agree on the fitting basis and the failed test simultaneously. Thus branching can occur only once per projected candidate. The true fit always keeps the hull inside the projected hole, even when an observed profile on a hole label is spurious. This proves the list and work bounds. For example on the two-bit plane the observed bit $z_1z_2$ has four affine fits with exactly one error each, namely $0,z_1,z_2,1+z_1+z_2$. Assuming unique correction at the quarter endpoint would be unsafe.

Apply the lemma at the root with $b=n,\rho=1/4$. Index each resulting candidate affinely on $V$. In the following induction we track a correct branch. The bounded execution on other branches is described below.

## Finding the next replacement

Write $F$ for the current prediction and $L$ for the last true domain, initially $V$. The algorithm knows $F$ and has a polynomial list of charts (1), at least one of which agrees with $F$ throughout $L$. The next section shows how to maintain the list without knowing $L$.

If there is a next genuine replacement, denote its hidden domain by $B\subseteq L$, its size by $b$, and its new affine map by $G$ on $B$. Thus $G(B)\ne F(B)$. Let $U\subset B$ be the next deeper hole, empty if the path ends. In particular $|U|\le b/16$ even when $B$ is the first replacement. Outside $B$ the predicted columns are final, and on $B\setminus U$ the final columns are $G(z)$. The remaining columns also lie, in signs, in the real span of $F(B)$. We do not need the physical locations corresponding to the hidden parameter $z$.

With projections now injective separately on predictions and observations, form
$$
 H=\{y\in V: PF(y)\text{ has no physical match}\}.
$$
For $y\notin H$, denote its unique physical match by $j(y)$. Let $O$ be the physical columns having no predicted match. Then $|O|=|H|$. We have $H\subseteq B$ and no physical column from the replacement can match a label outside $B$, since such a label already has its true unchanged column.

For each chart enumerate the affine addresses of rank at most $k+5$ in $(x,y)\in V^2$. At $y\notin H$ compare the normalized physical sign at $(X^{-1}(x),j(y))$ with the prediction for that row at $y$. Make these probes in one round. Let
$$
 D=\operatorname{aff}\big(H\cup\{y:\text{a comparison at }y\text{ failed}\}\big).
$$
For exact recovery $D\subseteq B$. If there is no genuine step left, all comparisons agree, $H$ is empty and the algorithm stops. We next prove that an empty $D$ also suffices to stop. The proof permits adding any extra labels in $B$ to the hull.

### What the sparse comparisons force

Suppose $D$ is a proper subset of $B$, possibly empty. Then $|H|\le b/2$. At least $b-|U|-|H|>b/4$ labels of $PG(B)$ belong to $PF(B)$, by counting the columns from $B\setminus U$ and allowing all outliers. These are both affine sets of size $b$. On the overlap, matching identifies an affine parameter map
$$
 Z=\{z\in B:PG(z)\in PF(B)\},\qquad
 y=\lambda(z)=(PF|_B)^{-1}PG(z).
$$
Here $Z$ has codimension at most one in $B$, and $\lambda$ is an affine injection.

We claim that for every $z\in Z\setminus U$ with $\lambda(z)\notin D$,
$$
                      G(z)=F(\lambda(z)).                         \tag{2}
$$
If a row $i$ differs at one such point, take the affine subflat through that point enforcing this difference on row $i$ and avoiding $U$ and $\lambda^{-1}(D)$. Each avoidance uses at most one equation, since one can retain a violated defining equation at the point. Including the possible codimension of $Z$, the image $Y$ under $\lambda$ has dimension at least $\log_2 b-4$. Every $y\in Y$ is matched to a physical column from $G(B\setminus U)$. For a chart agreeing on $L$ all rows in the class of $i$ for $B$ have the same discrepancy throughout $Y$, by the real span observation. This class in $x$ has codimension $\log_2 b$. Its product with $Y$ has codimension at most $k+4$ and is hit by the list, contradicting $Y\cap D=\varnothing$. This proves (2).

Since $G(B)$ and $F(B)$ are distinct affine sets of size $b$, at least $b/2-|U|$ profiles from $G(B\setminus U)$ lie outside $F(B)$. By (2) they must be outliers or matched inside $D$. Together these locations number $|H|+|D\setminus H|=|D|$. Thus $|D|>b/4$. In particular $D$ is nonempty, and either $D=B$ or $D$ is a hyperplane in $B$.

### Updating just the observed domain

If $D$ is a hyperplane, let $E=B\setminus D$. All its labels are matched and at least $b/2-|U|>b/4$ of them match a profile from $G(B\setminus U)$. By (2) these are full agreements. Since $F(E)$ is an affine set of size $b/2$, this forces
$$
 F(E)\subseteq G(B),\qquad F(B)\cap G(B)=F(E).
$$
The remaining set $A'=G(B)\setminus F(E)$ is an affine half parallel to $F(D)$, because both are translates of $F(E)$. For $D=B$ put $A'=G(B)$.

In both cases use the actual physical list
$$
                  O\ \cup\ \{j(y): y\in D\setminus H\}.              \tag{3}
$$
It has size $|D|$ and contains every profile in $A'$ except possibly those in $A'\cap G(U)$. Indeed every leading profile belonging to $A'$ that is matched outside $D$ would contradict (2) and the definition of $A'$. The possible missing region is affine and of size at most $|U|\le |D|/8$. The affine recovery lemma at $\rho=1/8$ gives the unique correct $A'$. The algorithm never has to decide which columns inside (3) came from deeper levels.

If $A'$ and $F(D)$ are not parallel, necessarily $D=B$. Replace $F|_D$ by any affine indexing of $A'$. Otherwise find a bit vector $q$ with $F(D)+q=A'$ by subtracting any two origins. Update the global description by
$$
                      F(y)\ \leftarrow\ F(y)+q\,1_D(y).              \tag{4}
$$
On $B$ the indicator is affine, being either constant one or a hyperplane indicator. In either case the updated prediction is affine on $B$, has image $G(B)$ there and is unchanged outside $B$. It is a genuine intermediate sign Hadamard. This justifies the transport of later parameters, and the induction can proceed without having identified $B$ itself.

## Maintaining the charts

A direct product of lists of possible missing directions could grow exponentially in the number of levels. The following construction keeps at most $1+k^2$ charts at any stage. All indexing statements concern the learner's transported parameters.

Write $D_i$ for the computed update domains through the present step $s$, and $B_i$ for their true domains. A nonparallel step resolves $B_i=D_i$. Also resolve a step if some later $D_j$ is not contained in $D_i$. In that case $B_i$ contains both and
$$
                      B_i=\operatorname{aff}(D_i\cup D_j),
$$
since $D_i$ had codimension at most one there. Let $p$ be the last such resolved step, or zero if there is none. Use the stored prediction just after that step to extend $F_p|_{B_p}$ to a chart $\Gamma_*$ by (1). All steps $i>p$ used (4) and their $D_i$ are nested. If $p=s$ this extension alone suffices.

For $p<s$, include the chart adding all the $q_i$, $p<i\le s$, as constants to $\Gamma_*$. For each possible suffix $a,\ldots,s$ with $a>p$, fix $d_*\in D_s$ and enumerate a basis of $W_{D_a}^{\perp}$. For each basis vector $h$, include
$$
 \Gamma(y)=\Gamma_*(y)+\sum_{p<i<a}q_i+
             (1+h\cdot(y+d_*))\sum_{a\le i\le s}q_i.               \tag{5}
$$
If $B_s=D_s$ the constant choice works throughout $B_s$. Otherwise take any $v\in B_s\setminus D_s$ and the first $a>p$ with $v\notin D_a$. For $p<i<a$, $D_i$ contains the affine hull of $D_s$ and $v$, which is $B_s$. For $i\ge a$, $v\in B_i\setminus D_i$, so $D_i$ is a hyperplane in $B_i$. Some listed $h$ gives $h\cdot(v+d_*)=1$. The bit in (5) is one on each such $D_i$ and zero on the other coset in $B_i$. Therefore (5) agrees with the prediction throughout $B_s$.

It remains to verify the permutation property of the slopes. Write $X_*$ for the row frequencies of $\Gamma_*$. For each $i>p$, the restricted slopes just before step $i$ on $D_i$ equal $X_*|_{W_{D_i}}$, since all intervening changes are constant there. The old and new sign columns on $D_i$ span the same real space, by orthogonality and agreement on their complement. Take a single column of $D_i$ before and after (4). Their ratio $\phi(q_i)$ is constant on each old row class for $D_i$ by the real span observation. Since $h$ in (5) annihilates $W_{D_i}$ for all $i\ge a$, the combined bit $\sum_{i\ge a}q_i$ is constant on row pairs whose $X_*$ labels are $x,x+h$. The new slopes either exchange or preserve each such pair. This proves bijectivity. The algorithm can discard any invalid charts by sorting.

## Cost and choice among candidates

Each prediction has binary rank at most $(k+1)^2$, with explicit factors. Keep the initial affine formula and at each step add the affine difference on $D_i$ times its indicator. This uses at most $k+1$ additional binary rank-one terms per step. Evaluate features at all $n$ rows and all $n$ parameters separately in $n\,\mathrm{poly}(k+1)$ work. These factors give any requested bit, full profile or projected dictionary at the stated costs. To check that a restriction is affine one can interpolate the column features on a basis of the domain and check their differences against a basis of the row factors. No full table is needed.

There is also a real linear circuit for the signs. Telescope the initial affine sign action and the differences of the new and old sign actions on each $D_i$. A sign map on an affine piece of size $b$ uses a Walsh transform of length $b$ followed by $n$ signed lookups at the row frequencies. Thus a piece costs $O(n+b(1+\log b))$ including wires, with the same cost transposed. The sum of update sizes is $O(n)$ by the geometric bound on the true domains. The complete size is $O(n(k+1))$. The circuit acts on the predicted ordering, which suffices for computing all predicted sums over rows even before the physical matching is complete.

At termination, with all labels matched, assign the predicted columns to their physical positions and restore $\sigma_j$. For each pair of distinct terminal candidates, find a column where they differ. Concatenate their binary factors to factor the bit difference, including the physical signs and permutations. Select a basis of the column factors and find a row having nonzero pairing with a basis element. If none exists the candidates are identical. Otherwise read the indicated physical column and discard incompatible candidates. At least the correct candidate survives and one distinct candidate is eliminated per such read.

On every branch cap the number of updates at $k$ and the projection size at $(k+1)^2$, excluding the normalizing row. Abort inconsistent trials, including invalid affine fits, oversize lists, and failure of the recorded domains to support the affine restrictions used for their updates. Cap individual affine recovery loops at $2+\log_2 b$ passes along any branch. There are at most 16 initial branches and no later branching. One can also cap $\sum_i |D_i|$ at $2n$. The proofs ensure the correct branch is never discarded. The cost per operation on the projected labels, linear systems or small feature vectors is polynomial in $k+1$. Grouping, elimination with a polynomial number of features, Walsh transforms, chart generation and address enumeration have total deterministic cost $n\,\mathrm{poly}(k+1)$, including sign reads. The projection uses $O((k+1)^2)$ rounds in all. Each of at most $k$ updates adds one round of comparisons and $O(k+1)$ rounds of affine recovery. The initial list and final elimination fit this bound. This finishes exact identification. At order one a single read suffices.

## A switch outside the replacement path

We now prove the one-sided result. Write $T$ for the regular center in the class. For a rectangular switch on rows $I$, columns $J$, let $u,v$ be the row and column signs of its rank-one restriction, extended by zero. Put $a=|I|$, $c=|J|$, $ac=n$. The observed raw matrix is
$$
                         A=T-2uv^\top .
$$
In fact a legal flip of an entire rectangle at the [minimum area](../kh-sprint-2026-12-19/h1/local.md#exact-identities-and-encoding) automatically has rank one there. Write $Z=T_{I,J}$. The rows of $Z$ are orthogonal to the remaining rows restricted to $J$, by comparing row products before and after the flip. Since $T_{:,J}^\top T_{:,J}=nI_c$, the Gram $Z^\top Z$ acts by $n$ on the row span of $Z$ and vanishes on its orthogonal complement. Its trace is $ac=n$.

By [the switch identities](rounds.md#actually-locating-the-switch), $Tv=cu$, $T^\top u=av$, and $c\sum_i u_i=\sqrt n\sum_j v_j$. Thus on a sum-changing switch **every** row of $I$ and **every** column of $J$ has an abnormal sum. Also
$$
 j\in J\quad\Longleftrightarrow\quad
            T_{:,j}|_I=\pm u|_I .                                   \tag{6}
$$
Indeed outside $J$ the inner product with $u$ vanishes. In particular on any affine set of normalized center columns the condition in (6) is affine, since it prescribes the ratios to any one fixed row of $I$.

### Checking the full lines and selecting the witnesses

Run the recovery algorithm with the following changes. Check the raw sum of every whole line read, beginning with the normalizing row. Read the whole physical row even when an affine fit needs it only over a shorter list. Reject immediately on an abnormal sum. Unless this happens all whole-line observations coincide with $T$. In particular the retained column signs and all labels $P$ used by the algorithm are the center's, even for switched columns. The sparse comparisons alone might see switched signs. They must not be used as clean whole-line data.

At a comparison step add to $H$ **for the hull calculation only** all matched $y$ whose predicted raw column $\sigma_{j(y)}\phi(F(y))$ has sum different from $\sqrt n$. Call these extra labels $H_1$. Compute their sums by the transposed circuit. Keep the original matches, $H$, and $O$ for all other purposes, including (3). Choose at most $k+1$ of the failed sparse comparisons whose labels together with $H\cup H_1$ affinely span the proposed $D$. Read each chosen physical column fully and check its sum. In the absence of rejection, $H_1\subseteq B$ because the predictions outside $B$ are correct, and the chosen failures are true failures against $T$. Hence $D\subseteq B$. The same reasoning when no replacement is left shows that the hull is empty unless a rejection is obtained.

We give one further list of rows to read at each comparison position. It keeps the rank argument for (2) valid despite cancellations by the switch.

### Extra rows in the same round

If the initial prediction is still in force, $L=V$ and no extra rows are needed. Otherwise, after step $s$, we know $D_s\subseteq L=B_s$ with codimension at most one. For each chart separately, group physical rows by $X(i)|_{W_{D_s}}$. Give each row a feature vector consisting of $X(i)$ and its explicit binary row factors for the current $F$. Thus every bit $F(y)_i$ at a fixed $y$ is a linear function of these features.

In each group select rows whose evaluations of the squarefree monomials of degree at most two, including the constant, form a basis of the evaluation vectors. Every feasible conjunction of at most two affine bit equations on the features is attained by a selected row in that group. Its indicator is a polynomial of degree at most two over $\mathbb F_2$ and cannot vanish on the basis while nonzero somewhere in the group. The selected lists have polynomial length in $k+1$, and ordinary elimination over all groups costs $n\,\mathrm{poly}(k+1)$.

For each comparison also compare the same matched column on all selected rows of the sampled row's group. Do this in the same round and use all new failures in the proposed hull before choosing the whole-column witnesses. The algorithm does not know which chart is valid or the extra equation, if any, separating the finer classes for $L$.

### Why the missing discrepancy cannot be cancelled

Prove (2) for the center $T$ with this modified $D$. Suppose $D$ is proper in $B$ and (2) fails. The projected overlap calculation used only the sampled whole rows and $H\subseteq D$. Hence as before there is a flat $Y$ of matched labels, dimension at least $\log_2 b-4$, disjoint from $D$, on which the center differs from the prediction throughout a row class for $B$ in a valid chart. Throughout $Y$ the center's normalized bit columns are $G(\lambda^{-1}(y))$, affine in $y$.

**Some column in $Y$ is unswitched.** By (6), the switched part of $Y$ is an affine subset, possibly empty. Retaining one violated equation if necessary gives a nonempty subflat of codimension at most one in $Y$ avoiding all switched columns. The original row class times this subflat is hit at rank at most $k+5$. A comparison fails outside $D$, a contradiction.

For the remaining cases all physical columns $j(y)$ for $y\in Y$ are switched. In referring to physical columns *in* $B$ or $L$, use the center's true transported indexing, including its later replacements. This indexing is for the proof only.

**All switched columns are in $B$.** Since $u=Tv/c$, the vector $u$ belongs to the real sign span of $F(B)$. The actual switched columns in $Y$ belong there too. Each has an abnormal sum and each predicted physical sum there is regular, since $Y$ avoids $H_1$. At any one $y_0\in Y$ choose a row where the observed and predicted signs differ. Normalizing the switched columns adds the fixed bit vector $1_I$ to their center profiles, since the normalizing row was checked. Hence the discrepancy on this new row persists on a subflat of codimension at most one in $Y$. It repeats on the entire new row class for $B$ by the real span property. Again the product is hit at rank at most $k+5$.

**A switched column is in $L\setminus B$.** Let its unchanged center index be $z$. Fix $y_0\in Y$. On the original row class for $B$, encode the ratio of this external center column to the center column at $j(y_0)$ as a bit. It is a nonconstant affine function of the row frequencies. Indeed the latter column divided by any predicted column at $d\in B$ is constant on this class, while the ratio at $z$ to the one at $d$ has linear part $z+d\notin W_B$ in (1). Fixed physical column signings only change the constant. On $I$ the ratio between the two switched center columns has just one prescribed sign by rank one. Retaining the opposite sign costs one affine row equation and gives only rows outside $I$. This preserves the discrepancy throughout $Y$ and again costs rank at most $k+5$.

**A switched column is outside $L$.** This covers the remaining possibility. Let $z$ be its unchanged index in the prediction and take $d\in D_s$. Consider a hit of the original row class for $B$ times $Y$, say on row $i$. Keep the finer class of $i$ for $L$ so that the center discrepancy still holds. Inside the sampled group for $D_s$, membership in this finer class costs at most one affine equation on $X$, since $W_{D_s}$ has codimension at most one in $W_L$.

The ratio of the switched center column at $j(y_0)$, $y_0\in Y$, to the predicted column at $d$ is constant on that finer class, by real span. The ratio of the center column at $z$ to the predicted column at $d$ is balanced there, by orthogonality to the span of $F(L)$. Consequently the sign ratio between the two switched center columns can be made opposite to the sign required on $I$. In the finer class this amounts to one affine bit condition on $F(z)_{i'}+F(d)_{i'}$ for the representative row $i'$, with constants absorbing the physical signs and the fixed ratio. Both predicted bits are linear in the stored row factors. The extra representative list therefore includes a row in the finer class outside $I$. Its comparison at the sampled column must fail. This case needs no additional rank in the address list.

In all cases we have contradicted the definition of $D$. Thus (2) for $T$ survives. The counting, affine recovery on (3), and chart induction use only this conclusion and clean whole lines. If no abnormal line has been found, one branch recovers $T$. Apply the same whole-column check during terminal elimination, so that $T$ survives whenever no rejection has occurred. It remains possible that the entire switch escaped the comparisons while $T$ was learned.

### Testing every possible final switch

The following useful control applies to any known sign Hadamard whose normalized columns come with a partition into $p$ affine pieces and their row formulas. One batch of $pn\,\mathrm{poly}(k+1)$ charged probes and work suffices to hit every rank-one minimum rectangle, including rectangles crossing the pieces.

Consider one piece of size $b=2^l$, with normalized row bits $c_i+x_i\cdot y$ for $y\in\mathbb F_2^l$. Each row frequency occurs $n/b$ times. Let $K$ be the switched part of this piece. If nonempty, it is an affine flat by (6). Take $y_0\in K$ and put $m(x)=|\{i\in I:x_i=x\}|$. The Walsh coefficient of $m$ at $y+y_0$ is the sum on $I$ of the normalized column ratios at $y$ to those at $y_0$. For $y\notin K$ this vanishes by $T^\top u=av$ and the restriction of column $y_0$ to $I$. Thus the Walsh support of $m$ lies in $W_K$ and $m$ is constant on cosets of $W_K^\perp$. Some entire coset has positive counts.

The product of that row-frequency coset with $K$ has codimension $l$ in $2l$ bits. Generate the affine addresses with this rank and, for every pair, compare the physical column at that parameter on **all** $n/b$ rows with that frequency. This costs $n\,\mathrm{poly}(k+1)$ per piece, and includes a changed cell whenever $K$ is nonempty. The argument works for singleton pieces as well.

The recovered basis has an explicit partition. Put $L_0=V$ and
$$
             L_i=\operatorname{aff}\Big(\bigcup_{j=i}^s D_j\Big)
                  \quad (1\le i\le s),\qquad L_{s+1}=\varnothing .
$$
These sets are nested and $D_i\subseteq L_i\subseteq B_i$. On $L_i\setminus L_{i+1}$ the final prediction agrees with $F_i$, affine on $L_i$. To partition a difference of two nested flats, take independent defining equations of the smaller flat inside the larger one and split according to the first violated equation. For an empty smaller flat keep the whole larger one. There are at most $O((k+1)^2)$ pieces. The physical matching and column signs were retained. Parameterize each piece by elimination and get its row formulas from a basis of its columns. All this fits the charged bound.

If there is a mismatch against the recovered candidate, choose the first, read just that physical column in full and check its sum. In the promised negative case a hit must occur and must certify rejection. On other inputs retain all the time caps. In particular discard invalid proposed partitions or row formulas and check the $n/b$ multiplicities before enumerating the final probes. Accept if the procedure finishes without a certified rejection, even if all candidates were discarded. Every rejection requires a raw abnormal line, so this accepts every regular table, including ones outside the class. The extra lists, spanning witnesses, whole-line checks, and terminal comparisons maintain the stated work and round bounds.

## Small checks and boundaries

* **Four changed columns in an eight-column replacement.** In $R_{64}=R_4^{\otimes3}$, encode the three two-bit coordinate pairs from low to high, reversing the two bits in each pair for the row label $x$ only. The column label is $y$. After normalization the bit formula is $F(x,0)+x\cdot y$. For $q(x)=1[x\bmod4=3]$ add $q(x)1_D(y)$ with $D=\{0,1,2,3\}$. The six unit row labels see no change and still separate every column. Relative to the original prediction the support is a $16$-by-$4$ rectangle. It is rank one in signs since the varying low column pair meets fixed low row bits, while the other column pairs are fixed. The new raw row sums have multiplicities $48,10,6$ at $8,4,12$, respectively. Indeed the original sum on the four switched columns in each affected row is twice the product of two entries of column zero of $R_4$, positive in ten of the sixteen cases. For every $v\notin D$ take a unit $h$ with $h\cdot v=1$ above the low pair. On the eight-point flat $D\cup(v+D)$ the correction is $q(x)(1+h\cdot y)$. The frequency map $x\mapsto x+q(x)h$ exchanges or preserves pairs. An explicit sign check gave both Grams $64I$, 64 distinct projected labels, 64 changed cells and this extension for all 60 choices of $v$.
* **A finer row class.** At order 256 use bits $x\cdot y+q(x)1_{y<8}$ with the same $q$. On $L=\{y:y<16\}$ use $X(x)=x+8q(x)$, writing the unit vector of integer value eight in binary. Group by $X\bmod8$. Taking independent degree-at-most-two evaluation vectors of the bits of $(x,q(x),X(x))$ in increasing row order retained 16 rows per group. For each of the 16 finer labels $X\bmod16$, every $y<16$ and every $z\ge16$, the representatives in the finer class gave both ratio signs at $y,z$. This is $16\cdot16\cdot240=61{,}440$ checks of the last comparison case.
* **Limits.** If the two sums of the restriction signs vanish, neither line test identifies the switch. For example, flipping the two disagreement entries in each of two rows of $R_4$ exchanges those rows and leaves the regular sums unchanged. In a different direction, with a deeper hole of relative size $1/4$ the lower bound $b/2-|U|$ in the hyperplane argument could be exactly $b/4$. The proof uses a strict inequality. The finite checks above concern formulas and row representatives, without running the asymptotic rank disperser.

The result removes the public column layout for this particular obstruction. It still uses a chain of large surviving affine sets. A natural further test is whether a comparable discrepancy search can handle two unrelated regions of replacement when neither contains the other. In that case the affine hull of the detected labels may mix the two regions, and the current chart induction has no reason to apply.
