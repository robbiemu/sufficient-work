# A short certificate for changes close to low rank

Fix any raw sign Hadamard $A$ of order $d$. A probe reads one sign. For another such table $B$ put
$$
 M=1_{A\ne B},\qquad D=(A-B)/2=A\odot M,\qquad
 r=\|M\|_F^2/d,\qquad L=\ln(2d).
$$
Here $M$ indicates changed cells. The sign word selected in [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) plays no part in this definition. We count labelled tables and allow exhaustive computation between probes.

The supplied assessment *A structural decision for unrestricted HS*, §2, proposes hitting all changes from a fixed $A$ that alter $A\mathbf1$. Its §4 suggests charging for one changed line by the absolute sum of its coefficients in the old basis. The [earlier binary rank argument](../kh-sprint-2026-12-19/h1/entropy.md) already encodes an exact rank-$t$ change indicator over $\mathbb F_2$ in $O(t^2rL^2)$ bits, with no restriction on $A$. Here we allow errors in the rank approximation and count paths on which the reference table changes. The argument for real approximation also gives a bound using the singular values alone.

## Bounds

For $B\ne A$ let $t$ be the binary rank of $M$. Use the real singular values $\sigma_1\ge\cdots\ge\sigma_d$ of $M$, and put
$$
 f=\frac{(\sum_i\sigma_i)^2}{d},\qquad
 b_q=\frac1d\sum_{i>q}\sigma_i^2,\qquad
 e_q=\frac1d\min_{\operatorname{rank}_{\mathbb F_2}N\le q}
                 \operatorname{dist}_{\rm Ham}(M,N).
$$
Thus $r\le f\le d r$. The minimization uses all binary matrices, including patterns that do not give legal trades. Define the cost $w(A,B)$ as the minimum of the following quantities, allowing $1\le q\le d$ in the last two.

| Description | Cost |
| --- | --- |
| General local count | $r^2$ |
| Exact binary rank | $t\min\{tr,f\}$ |
| Real approximation | $q\min\{qr,f\}+b_q^2$ |
| Binary approximation | $q^3r+q^2 e_q^2$ |

**Counting.** For $W\ge1$, the log number of alternatives with $w(A,B)\le W$ is $O(WL^2)$. The same bound holds for endpoints of paths of total cost at most $W$ through actual sign Hadamards. Each step uses its own two endpoints to compute the cost.

**Hitting.** For $\lambda\ge1$, a single list of $O(\lambda d L^2)$ addresses meets the support of every change from $A$ admitting such a path of total cost at most $\lambda r$. The list can depend on $A$ and $\lambda$. This covers all nonempty changes satisfying the condition, including those preserving row sums. It gives a certificate at a known reference. The proof supplies no efficient search for the list and no way to assume the path condition for unrestricted inputs.

In particular, polylogarithmic $q$ and either $b_q$ or $e_q$ at most $\sqrt r$ times a polylogarithm suffice for near-linear hits. The approximation error can be spread anywhere. For a fixed upper bound $F\ge1$ on $f$, the log count is also $O(F^{4/3}L^2)$. Indeed $b_q\le f/q$ by bounding each tail singular value by $(\sum_i\sigma_i)/q$. Use $q=\min(d,\lceil F^{1/3}\rceil)$ in the real bound. This last estimate alone still allows superlinear probe costs when $f/r$ is bounded.

## From short descriptions to paths

The [cofactor bound](../kh-sprint-2026-12-19/h1/cofactors.md) ([review](../../records/d44b568e-a4dc-4c99-aba3-54d9a8e61174.md)) gives the following local fact. Around *any* sign table of order $d$, there are at most $\exp(O((1+u^2)L^2))$ sign Hadamards within $ud$ errors. Take all cells available and a radius between $1$ and $d$ in units of $d$, rounding up if needed. This proves the first row of the cost table. We also use it to finish approximate descriptions.

For distinct endpoints,
$$
 D A^\top=-B D^\top,\qquad D=-B D^\top A/d
$$
give $r\ge1$ by bounding a nonzero entry of $D$. Every cost in the table is at least $r$. Suppose the single-step count holds. Charge each step the ceiling of its cost, so a path with distinct consecutive states and total cost at most $W$ spends at most $2W$ integer units. For a fixed sequence of charges, multiply the single-step upper bounds, since each holds at every current table. Summing over compositions of integers up to $\lfloor2W\rfloor$ costs at most $\exp(O(W))$ more. This proves the path count.

For $2^j\le r<2^{j+1}$ the path budget in the hitting statement is at most $\lambda 2^{j+1}$. Each independent uniform address misses a particular endpoint with probability $1-r/d$. With $C\lambda d L^2$ draws rounded up, the sum of miss probabilities over endpoints and shells is below one for a sufficiently large absolute $C$, by summing $\exp(-c\lambda 2^j L^2)$ over $j\ge0$. Removing repetitions preserves every hit.

## Encoding lines

Set $P=D A^\top/d=-B D^\top/d$. Suppose $P=P_0+E$ with $\|(P_0)_{i,:}\|_1\le l$ for all $i$, where $l\ge1$. Each row of $P_0 A$ is the expectation of a random signed row of $lA$, using the absolute coefficients divided by $l$ as probabilities and spare probability on zero. The mean of $\lceil64 l^2\ln(4d)\rceil$ draws approximates it to strictly less than $1/4$ in every coordinate with positive probability. Indeed Hoeffding followed by a union bound gives failure at most $2d\exp(-64\ln(4d)/32)<1$.

For each row separately fix a successful word of indices and signs. Round its decoded mean in cell $(i,j)$ to the nearer of $0,A_{ij}$ with deterministic tie breaking. Each resulting error against $D$ has $|(EA)_{ij}|\ge1/4$. Thus the resulting binary rows, obtained by multiplying back by the known signs, have at most $16d\|E\|_F^2$ total errors against $M$. Each desired row costs $O(l^2L^2)$ bits. Transposition gives an independently chosen array of approximate columns. Only the selected words need to be sent. One can always use an integer ceiling for $l$, whose description here takes $O(L)$ bits.

For a real matrix $Y$ write $P_0=-B(A\odot Y)^\top/d$. Then
$$
 \|E\|_F^2=\|M-Y\|_F^2/d,\qquad
 \|(P_0)_{i,:}\|_1\le\|Y\|_*/\sqrt d ,
$$
where $\|\cdot\|_*$ is the sum of singular values. For a unit singular pair $u,v$, its rank-one factor $uv^\top$ contributes at most
$$
 d^{-1}\sum_j |u_j|\,|\langle A_{j,:},B_{i,:}\odot v\rangle|
 \le d^{-1/2}
$$
before multiplication by its singular value. This follows by Cauchy–Schwarz and $A^\top A=dI$. The error identity uses $B^\top B=dI$.

Taking $Y=M$ gives exact lines at squared price $f$. Alternatively the [binary width bound, equation (4)](../kh-sprint-2026-12-19/h1/entropy.md) gives squared price $tr$. Record $t$ rows and columns of $M$ meeting in a nonsingular binary minor, by their indices and the corresponding exact words. The binary identity $M=M_{:,J}M_{I,J}^{-1}M_{I,:}$ holds because the selected columns are a basis and their restriction to $I$ determines the coordinates. This proves the exact binary row of the table. For the real approximation take $Y$ to be a best rank-$q$ truncation. Its squared price is at most $\min\{qr,f\}$ by Cauchy–Schwarz, and the total errors on each orientation are at most $16 b_q d$.

## Approximating with actual selected lines

Here is the selection fact used for real rank. For a real matrix $X$ there are at most $2q$ rows whose span misses at most twice the best rank-$q$ squared Frobenius error of $X$, measured by projecting every row onto that span. If the rank is at most $2q$, use a basis. Otherwise put $k=2q$ and sample a $k$-set $I$ of rows with probability proportional to $\det(X_I X_I^\top)$. The sum of these weights is the elementary symmetric polynomial $s_k$ of the squared singular values, by expanding $\det(I+zXX^\top)$ in principal minors. For each independent selection the squared distance of an additional row to its span is the ratio of the enlarged Gram determinant to the original one, by orthogonal projection. Dependent selections and their enlargements have zero determinant. Summing over additional rows gives expected total squared error $(k+1)s_{k+1}/s_k$. Each product in $s_{k+1}$ contains at least $k+1-q$ factors with indices greater than $q$. Marking one such factor gives
$$
 (k+1-q)s_{k+1}\le s_k\sum_{i>q}\sigma_i(X)^2 .
$$
The asserted factor two follows.

Apply this to the approximate row array $X$ produced above. It satisfies $\|X-M\|_F^2\le16b_qd$. Its squared distance to a rank-$q$ matrix is $O(b_qd)$ by comparison with the truncation of $M$. Thus the selected rows span a space whose projection misses $O(b_qd)$ squared mass of $M$ itself, by the triangle inequality. Apply the same argument to the separately encoded approximate columns. Write $U,V$ for deterministic orthonormal bases of the column and row spans respectively, formed by Gram–Schmidt in transmitted order with dependent vectors dropped. The approximation $UU^\top M V V^\top$ has squared error $O(b_qd)$, by adding the two projection errors.

Send the selected lines and indices together with each entry of $U^\top M V$ rounded to the nearest multiple of $1/(4d)$. Each entry has magnitude at most $d$ and the total added squared error is at most one since the bases are orthonormal and each has size at most $d$. Rounding the reconstructed matrix at $1/2$ produces a binary approximation to $M$ with $O(1+b_qd)$ Hamming errors, since an error needs squared discrepancy at least $1/4$. Flip that approximation in $A$ and apply the cofactor bound to describe $B$ among the remaining possibilities. The bits required are
$$
 O\big(q\min\{qr,f\}L^2+q^2 L+(1+b_q^2)L^2\big).
$$
If $q\le r$, then $q^2\le q\min\{qr,f\}$. Otherwise the general cost $r^2$ suffices. This proves the real approximation row.

## Allowing arbitrary errors in binary rank

Choose a binary $N$ of rank at most $q$ with $e_qd$ disagreements against $M$. Since the zero matrix is allowed, $e_q\le r$. Group rows of positive width $w_i=|\operatorname{supp} N_{i,:}|$ by $2^{a-1}<w_i\le2^a$ for $a\ge0$ and let $U_a$ be the union of supports of all rows of width at most $2^a$. Then
$$
 \sum_{a\ge0}2^{-a}|U_a|\le2q .
$$
Indeed expose the rows in increasing width. A row first exposing any new columns is independent of earlier rows. A row of width $w$ first exposing at most $w$ columns contributes at most $w\sum_{2^a\ge w}2^{-a}\le2$.

On group $a$ keep the entries of $D$ in $U_a$ and set the rest to zero. On zero-width rows keep nothing. The resulting $D'$ loses at most $e_qd$ nonzeros. For any sign vector $z$, the entries of $D'z$ on group $a$ are given by applying $D$ to $z$ restricted to $U_a$. Since $\|D\|_{\rm op}\le\sqrt d$,
$$
 \sum_{i:w_i>0}\frac{|(D'z)_i|^2}{w_i}
 \le 2d\sum_a 2^{-a}|U_a|\le4dq .
$$
Use $P_0=-B(D')^\top/d$. Taking $z$ to be any row of $B$ and using $\sum w_i\le2rd$, Cauchy–Schwarz gives squared line price at most $8qr$. Also $\|E\|_F^2\le e_q$. The resulting binary row array $X$ and the separately encoded column array $Y$ each differ from $N$ in at most $17e_qd$ cells.

Process the rows of $N$ in increasing error count against $X$, taking a greedy binary basis. Send the corresponding at most $q$ rows of $X$ and let $V$ be their binary span. For each row of $N$ use its expression in basis rows taken by the time it was processed, then substitute the sent rows. The resulting matrix $Z$ has rows in $V$ and at most $17q e_q d$ errors against $N$, since each substitute used on a given row has no more errors than that row. We do not send these expressions.

For any column $j$ occurring in $V$, let $a_j$ be the least positive weight of a word of $V$ containing $j$. Then $T=\sum_j 1/a_j\le q$ by the same first-exposure argument, now over all words of $V$ in order of weight. If $V=0$ use $Z=0$ directly. Otherwise draw $m=\lceil64q^2\rceil$ columns independently with probabilities $p_j=1/(Ta_j)$ on the occurring coordinates. Use the empirical distance
$$
 \delta(x,y)=\frac1m\sum_{\ell=1}^m
  \frac{1_{x_{j_\ell}\ne y_{j_\ell}}}{p_{j_\ell}} .
$$
For each nonzero word $v\in V$ of weight $w$, one summand before averaging for $\delta(v,0)$ has mean $w$ and lies in $[0,Tw]$. Dividing by $Tw$ and using the multiplicative lower tail for independent variables in $[0,1]$ gives probability at most $\exp(-m/(8T))$ of falling below half the mean in the average. This bound also follows from $e^{-x}\le1-(1-e^{-1})x$ on $[0,1]$ and Markov's inequality. Summing over at most $2^q$ words gives failure below $1/4$. On the other hand the expected sum of empirical distances from rows of $Y$ to corresponding rows of $Z$ is at most their total Hamming distance, since omitted coordinates can only decrease it. Markov gives a simultaneous choice with this sum at most four times the total distance.

Send these sampled columns of $Y$ with their indices. Decode each row to a nearest word of $V$ for its empirical distance from $Y$. By the triangle inequality its empirical distance to the corresponding row of $Z$ is at most twice that row's empirical error. The difference of the two words belongs to $V$, so its true Hamming weight is at most twice its empirical weight. Summing and adding the errors against $N,M$ gives $O(qe_qd)$ Hamming errors against $M$. The line words cost $O(q^3rL^2)$ bits and the cofactor completion costs $O((1+q^2e_q^2)L^2)$ more. This proves the binary approximation row.

In each description the type, integer rank parameters, ceiling of the line scale, selected indices and any integer radius needed for the cofactor correction can be given in the stated budget. One may use an index in the list of compatible tables in lexicographic order. A union over the polynomially many integer parameter choices costs $O(L)$ in the logarithm. No singular vectors, unrounded real coefficients or private approximation matrix are part of the message.

## Rectangles and an exact boundary

A [successive legal rectangular switch](../../drafts/rectangular-trades-in-real-hadamard-matrices.tex) has $t=1$ and hence cost $r$, its area divided by $d$. Thus any endpoints reachable by such paths with total area at most $\lambda$ times their final distance have the hitting bound above. The order, overlap and number of switches may depend on the endpoint. This makes no assumption that intermediate tables belong to a common [affine family](../kh-sprint-2026-12-19/h1/pair-cancellation.md).

The area condition can fail by a factor $d/2$ even inside one signed permutation orbit. For a legal rectangular step at a current table $G$ on $S\times T$, all rows from $S$ are orthogonal on $T$ to all rows outside $S$, by subtracting their before and after products. Hence the projection $G_{:,T}G_{:,T}^\top/d$ is block diagonal across $S,S^c$. Its $S$ block is a projection of trace $|S||T|/d$. This equals the real rank of $G_{S,T}$, also the rank of the signed half-difference for that step. Rank subadditivity along a path now gives
$$
 \text{total rectangular area}\ \ge d\operatorname{rank}_{\mathbb R}D .
$$

The [earlier skew example](../kh-sprint-2026-12-19/h1/entropy.md) uses $C+C^\top=2I$ to get a full-rank change. To exhibit a path of optimal area, take any such skew Hadamard $C$ of order $n$ and set $d=2n$,
$$
 A=\begin{pmatrix}C&C\\-C^\top&C^\top\end{pmatrix},\qquad
 B=\begin{pmatrix}-C^\top&-C^\top\\ C&-C\end{pmatrix},\qquad
 D=\begin{pmatrix}I&I\\-I&I\end{pmatrix}.
$$
The two block rows of $A$ have zero cross product and their self products give $2nI$. Also $A+A^\top=2I$, so iteration from $[1]$ supplies all dyadic orders. Swap the row halves of $A$ and negate its second column half to obtain $B$. Each of the $n$ row exchanges flips the two rows on exactly their $d/2$ disagreements by orthogonality. Each of the $n$ column negations flips a full column. All steps cost area $d$ and are legal on the current table. Thus total area $d^2$ is attained. Since $DD^\top=2I$ this is minimal. The final area is $2d$ and the top $n$ row sums of $A$ exceed those of $B$ by four.

For example $C=\left(\begin{smallmatrix}1&1\\-1&1\end{smallmatrix}\right)$ gives row sums $(4,0,0,0)$ and $(0,-4,0,0)$ at order four. Four switches of area four leave eight cells changed after cancellations. The minimum path area is sixteen. The correction to the construction matters. In the first proposed demonstration the main investigation thread flagged an off-diagonal mismatch in conjugating by a half-swap. The displayed path uses a row swap followed by column signs.

For an example of approximation, additionally negate the first $s\le n$ columns of $B$. The new support differs from the corresponding full-column mask on exactly $2d$ cells, so $e_1\le2$ and $b_1\le2$. Its binary rank is at least $n-1$, since the old indicator has rank $n$ and the added mask has rank at most one. Its area in units of $d$ is $s+2-4s/d$, because every column had exactly two changes. Thus the approximation test can apply at growing distances and high exact rank. This particular family also has the [single-orbit bound](../hs-transcripts/templates.md). Large rectangular path cost alone supplies no lower bound on the number of probes.
