# Which products can a transcript certify?

Choosing the argument of a product can make the first step free of any search. Read one raw row $r$ of an order-$d$ sign Hadamard $A$. Then $Ar^\top=d e_i$, and $r$ has the parity of $\mathbf1$. The difficulty is the next bit. If $p$ has the parity of $(\mathbf1-r^\top)/2$, then
$$
                      r^\top+2p\equiv\mathbf1\pmod4 .
$$
The [rounding reduction](../hs-structure/motion-products.md) can use many fractional directions to obtain such a $p$.

Here is an obstruction for two **specified certificate models**. For product reports it uses the same read budget as the [fixed row-sum obstruction](../hs-cube/packed.md). The transfer to the HS peak costs logarithmic factors. It handles adaptively chosen actions, arbitrary reuse of the observations and [sparse errors in each reported output](correction.md).

* For bounded integers, allow several proposed outputs to saturate both Gram identities jointly, require integrality, and check the separate integer witness of the earlier obstruction. Across **all** affordable transcripts at a fixed center, very few input vectors can have their images certified even up to unflagged errors. This rules out assembling the first two bits from polylogarithmically many such actions.
* For the [HS peak itself](#a-peak-certificate-for-freely-chosen-masks-on-the-flat-input), apply the two witnesses to joint candidate responses. Every list of polylogarithmically many freely chosen masks then needs superlinear reads to certify success, even on a single all-ones input. The algorithm need never report any product.
* For arbitrary reals, use a direct degree-four certificate of a necessary inequality for agreement outside an unknown small exceptional set. One common subspace controls all the actions at a transcript. This allows an aggregate error budget across arbitrarily many calls.

Both proofs concern scalar reads with unlimited computation between them. The competing witnesses need not come from any actual sign completion. The results leave [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and the cost of exact row sums open.

## The integral output test

Fix constants $b,k\ge1$. At sufficiently large $d=4^j$ put
$$
       m=2^{\lfloor(\log_2 d)/16\rfloor},\qquad
       Q_* = c d^{25/24}/(\ln d)^{1/6}
$$
for a sufficiently small absolute $c>0$. Work first in coordinates where the center is a symmetric raw sign Hadamard $F$ with $F\mathbf1=\sqrt d\,\mathbf1$. All reads give entries of $F$. For $p\le (\ln d)^k$ let $V$ be a $d\times p$ matrix of integer arguments, $\|V\|_{\max}\le d^b$, with true output $Y=FV$. Test **joint** candidate outputs $Y'$ as follows.

1. They are integral, agree with $Y$ modulo $m$, and have the true column totals and Gram matrix. We can even require $Y'=FV'$ for another allowed integer matrix $V'$ of the same Gram matrix as $V$, allowing $V'=V$.
2. There is a degree-four pseudoexpectation for a matrix $B$ satisfying the observed entries, both raw Gram identities, the sign squares, and
   $$
         BV=Y',\quad B^\top Y'=dV,\quad
         B\mathbf1=B^\top\mathbf1=\sqrt d\,\mathbf1.                \tag{1}
   $$
   This means a normalized linear functional positive on squares of quadratics with the equations valid under every polynomial multiplier within degree four.
3. A separate integer matrix satisfies the observations, (1), and every Gram equation against a row or column with at least half its entries observed. It agrees with $F$ entrywise modulo $m$. In particular it is odd and the sign and Gram equations hold modulo $m$.

We may fix an arbitrary prefix of columns of $V$ and require the corresponding columns of $Y'$ to be **exactly the true ones**. This allows later requests to use previously determined actions as extra equations. We call the other columns new. A report passes when for **every** surviving $Y'$ it agrees with each requested new output column within raw coordinate error $\epsilon$ except on at most $t$ coordinates. The exceptions can depend on the candidate and the column.

This is the [two-witness test](../hs-structure/geometry.md#result-and-limits) for a batch of chosen actions. It gives the referee the true residues and both sums in (1). Supplying residues to a test is a way to strengthen it, with no claim of a cheap oracle returning those residues. On $A=F\operatorname{diag}(\sigma)$ apply the test in the displayed coordinates by absorbing the column signs into the arguments. For a transpose batch absorb them into the outputs. The known pair becomes $A\sigma=\sqrt d\,\mathbf1$, $A^\top\mathbf1=\sqrt d\,\sigma$.

**Claim.** There are such $F$ for which, for **each fixed prefix**, the number of possible new argument matrices admitting a passing report at *some* set of at most $Q_*$ observations, for $0\le 2\epsilon<m$ and $0\le t\le d^{9/10}$, is at most
$$
                         \exp(O_{b,k}(d^{0.93})).                  \tag{2}
$$
This includes arbitrary choices of where to probe depending on the arguments and arbitrary choices of arguments depending on the probes.

We can include auxiliary input columns in the same batch, within the same bound on size and magnitude. These add equations without requiring any report on their images. In this case (2) counts only the input columns on which reports are required. The auxiliary inputs can even depend on these columns and the observations.

The bound extends to adaptive sequences of batches, each taken in either orientation. In the coordinates of $F$ a previous transpose argument $u$ with true answer $F^\top u$ becomes the forward pair $(F^\top u,du)$ by (1), and conversely. Thus one can impose all previous exact pairs in each new batch, increasing the polynomial bound by one power if needed. For any given history of arguments these prefix equations are fixed independently of the address transcript. Even allowing every choice of observations and reports anew, (2) bounds the number of new argument lists. Multiply these counts along the sequence and count the batch sizes and orientations. With at most $(\ln d)^k$ total new reported arguments, the set $\mathcal V$ of all individual reported arguments that can occur in these coordinates has size at most $\exp(O_{b,k}(d^{0.94}))$. Count only previously reported arguments toward the exact prefix. Here a fresh batch uses one orientation. A single simultaneous certificate with *new* arguments in both orientations is a further model.

### Consequences for choosing the action

A fixed half $S$ exists such that every $v\in\mathcal V$ satisfies
$$
   \left|\|v_S\|^2-\|v_{S^c}\|^2\right|
              \le O_{b,k}(d^{0.98})\|v\|_\infty^2. \tag{3}
$$
Use a random half by choosing one member of each fixed pair independently. For each nonzero $v$ the difference divided by $\|v\|_\infty^2$ is a sum of $d/2$ independent signed numbers bounded by one. The exponential tail and (2) give (3) using the sequence count. Thus **no** long signed or partial signed indicator supported on this half, with squared length at least $d/\mathrm{polylog}(d)$, can get such a certificate. The same holds for bounded rational actions with one common denominator per action by applying the test after clearing it, provided the scaled argument and error meet the bounds. Equation (3) also allows leakage of less than a fixed fraction of the selected energy.

Some signing $A=F\operatorname{diag}(\sigma)$ defeats the second bit. In the coordinates of $F$ take any polylogarithmic number of members of
$$
                      \mathcal V\ \cup\ F\mathcal V
$$
and any real linear combination $x$ of them. Uniformly over all such choices, for any fixed polylogarithmic budget,
$$
              \sum_j\operatorname{dist}(x_j,\sigma_j+4\mathbb Z)^2
                                  \ge (1-o(1))d .                  \tag{4}
$$
These vectors include both forward arguments and exact transpose responses in the input coordinates, even if the latter were only reported approximately. To prove (4), choose the signs independently. For any fixed $x_j$ the expected squared distance is at least one. Reduce $x_j$ to $[-1,1]$ modulo two, interchanging the two signs if necessary. For the reduced coordinate $u$ the two squared distances average to $1+u^2$. They are bounded by four. Every generator is integral, so reduce **each coefficient** modulo four. For up to $d^{1/100}$ generators round the coefficients to a grid of mesh $d^{-b-4}$. Every entry of a generator has magnitude at most $d^{b+1}$, giving $o(1)$ perturbation per coordinate. By the sequence bound the log count of all grid points is $O_{b,k}(d^{0.95})=o(d)$. The exponential lower tail for independent bounded summands proves (4), for example with deviation $d^{0.99}$ before rounding. For fixed $b,k$ the same signs work for every fixed polylogarithmic combination budget eventually.

In physical input coordinates this excludes approaching $\mathbf1+4\mathbb Z^d$ even to Euclidean error $o(\sqrt d)$. Deleting $o(d)$ coordinates loses at most four per deletion. This covers the union of the unflagged errors in polylogarithmically many transpose responses. On the remaining coordinates an aggregate Euclidean substitution error $o(\sqrt d)$ is harmless by the triangle inequality. Forward arguments have no such substitution error. Exact first and second parity corrections would have zero distance in (4). Reading a single row demonstrates why the assertion would be false modulo two.

### Proof plan for (2)

For a putative argument matrix $V$, there will be a short description giving a class of argument matrices $V'$ whose images $FV'$ all pass the two tests for $V$. A degree-four witness realizes the pair $V,FV'$ by a partial isometry. An integer witness solves the same two equations by successively correcting the image and its transpose. Both constructions use only a few sets of heavily read lines and a bound on the other loads. We never encode the positions of all the probes. If a class has too many members, its different integral outputs cannot all agree with one report.

## The center and the strips

Take the balanced [partial spread](../hs-structure/geometry.md#choosing-a-spread-with-two-rank-properties) $F$, $H=F/\sqrt d$. For a suitable fixed $c_1>0$ set $N=\lfloor c_1 d^{1/4}/\ln d\rfloor$. We use two properties of that construction and establish a third below.

* $\|H_{D,J}\|_{\rm op}\le2(|D|/d)^{1/4}$ for arbitrary $D$ and $|J|\le N$.
* The number of values of $Fz\bmod m$ on **all integer** $z$ is at most $\exp(O(d^{9/10}\ln d))$. Indeed the expansion of binary parities used in the linked proof gives total degree at most $(9/16)\log_2 d$ modulo $m$. Grouping monomials on the side of degree at most $(9/32)\log_2d$ gives at most $2\sum_{i\le(9/32)\log_2 d}\binom{\log_2d}i\le d^{9/10}$ outer products for large $d$. Each needs just one residue.

### Integer points nearly in a span are in it

We can also ensure the following. For $|J|\le N$ delete any at most $d^{0.92}$ rows of $[F E_J,\mathbf1]$, where $E_J$ includes the indicated coordinates. Every integer vector within Euclidean distance $d^{-4}$ of the remaining column space belongs to it. This holds with no bound on the integer entries.

To prove it, recall that the spread is indexed by the points of the plane over the field of size $q=\sqrt d$. Its entry at $i,j$ is the sign on the direction of $i+j$ if $i\ne j$, and one otherwise. Take the $q+1$ direction signs independent and fair before conditioning their sum to be one. For a fixed $J$, exclude points in $J$ and points on a line through two members of $J$. This excludes at most $N+qN^2=o(d)$ rows. Within each other row the signs used on $J$ are distinct independent variables. Each direction sign occurs in at most $qN$ of these rows.

Fix coefficients $w$ on $J$ and an offset $z$, reduced modulo one. Suppose some $2w_j$ has distance greater than $4d^{-4}$ from the integers. In each remaining row the chance that $(F E_J w)_i+z$ is within $2d^{-4}$ of an integer is at most $1/2$ by changing just that sign. The chance of at least $0.8d$ successes is $\exp(-\Omega(d/(qN)))$. Indeed, for indicators $Z_i$ of success and $a_0=qN$,
$$
 \mathbb E\prod_i\exp(\lambda Z_i/a_0)
             \le \prod_i(\mathbb E\exp(\lambda Z_i))^{1/a_0}.
$$
Integrate one independent sign at a time by Hölder on the at most $a_0$ factors using it, padding with ones. Each updated factor is the $a_0$-th root of the conditional mean of its original $a_0$-th power. Markov with $\lambda=\ln 3$ gives the bound.

Use this estimate on a mesh of spacing $d^{-6}$ for all the coefficients and the offset. The log count including $J$ is $O(N\ln d)=o(d/(qN))$. The failure probability still tends to zero after conditioning on balance, whose cost is at most $q+2$. Thus we may impose this property along with the [high probability fourth moment bound](../kh-sprint-2026-12-19/h1/spread.md#a-sign-table-with-small-four-column-sums). For arbitrary coefficients fitting the retained integer entries to $d^{-4}$, approximation on the mesh forces every $2w_j$ to be within $5d^{-4}$ of an integer. Round to half-integer coefficients. All resulting row sums have the same residue modulo one, so adjust the offset by $O((N+1)d^{-4})$ to make them integral. The retained entries now agree exactly. With $J$ empty one just rounds the offset.

### Read sets

Use a sufficiently small fixed $\delta>0$ and set
$$
 \ell=N^{5/6},\qquad h=\delta d N^{-5/6},\qquad a=\delta d N^{-2/3},
 \qquad \kappa=2(a/d)^{1/4}.
$$
Take the read budget at most $\delta^2 d N^{1/6}$ by choosing $c$ sufficiently small. The rows with more than $\ell$ reads and columns with more than $h$ reads number at most $\delta a,\delta N$. Enlarge these sets to $R,C$ of sizes at most $a,N$ as described next. Write $\Omega$ for the observed cells outside these strips. Its row and column loads are at most $\ell,h$, with $|\Omega|\le\min(a\ell,Nh)$.

Separately, let $R_*$ be the rows at least half read and $C_*$ the columns with more than $d^{0.85}$ reads. Then
$$
 R_*\subset R,\qquad |R_*|=O(d^{1/24}),\qquad |C_*|\le d^{0.20}.
$$
All at least half-read columns belong to $C_*$ for large $d$.

## Preparing the additional directions

Put $e=\mathbf1/\sqrt d$,
$$
 W=\operatorname{span}[E_C,H^\top E_R,e],\qquad
 D_V=(I-\operatorname{proj}_W)\operatorname{ran} V.
$$
We can enlarge the strips within the stated capacities so that every unit vector $u\in D_V$ satisfies
$$
              \|u\|_\infty\le K/\sqrt N,\qquad
              \|Hu\|_\infty\le K/\sqrt a,\qquad
              K=C_b p\sqrt{\ln d}.                                 \tag{3a}
$$
Tiny residuals after projecting an almost dependent list are the issue here. For every integer $x$ outside $W$,
$$
                   \operatorname{dist}_2(x,W)\ge d^{-5}.
$$
Indeed otherwise $Fx$ is within $d^{-4}$ of $HW=\operatorname{span}[F E_C,E_R,e]$. Delete $R$ and apply the new integer property, then restore the unrestricted coordinates to deduce $Fx\in HW$.

Whenever (3a) fails, add the offending coordinate to $C$ or the offending output index to $R$. In a phase of constant rank $r=\dim D_V>0$ choose $r$ columns of $V$ with independent projections off $W$. They remain independent under enlargement until the rank drops, since projection off the enlarged space factors through the old projection. Their Gram determinant is at most $d^{(2b+1)r}$ and at least $(d^{-5}/\sqrt r)^{2r}$. Indeed every nonzero integer combination of the projected columns has length at least $d^{-5}$. Balls of radius $d^{-5}/2$ therefore pack in the lattice they generate in their span. Its fundamental volume is at least the ball volume by reducing the ball modulo the lattice, and the ball contains a cube of side $d^{-5}/\sqrt r$.

On adding a vector to $W$, take its unit residual $z$ off the old $W$. The determinant is multiplied by $1-\|\operatorname{proj}_{D_V}z\|^2$, by a rank-one subtraction from the Gram matrix. The squared projection exceeds the corresponding squared threshold in (3a), since removing the part in $W$ preserves pairings with $D_V$ and normalization can only increase them. Thus in a phase the sum of squared thresholds paid before a rank drop is $O_b(r\ln d)$. Include at most $p$ rank drops. Summing over phases costs $O_b(p^2\ln d)$, so a large enough $C_b$ keeps each added count below half its capacity. This argument applies up to the first attempted excess and so proves termination within the caps.

In addition to the fixed prefix, record
$$
 R,C,R_*,C_*,\qquad V_{C\cup C_*,:},\qquad Y_{R,:},\qquad
 \mathbf1^\top V,\qquad V^\top V .
$$
Another member $V'$ must satisfy the same stopping inequalities with these sets. The projections of corresponding columns onto $W$ agree. The residual column matrices for $V,V'$ therefore have the same Gram matrix. Map the former residuals to $H$ times the latter by their unique isometry $J:D_V\to H D_{V'}$, extended by zero. Equality of Gram matrices makes the map well defined even if the columns are dependent. Put
$$
                       M_0=\sqrt d\,(H\operatorname{proj}_W+J).
$$
This gives (1), agrees with $F$ throughout the strips, and is a scaled isometry on $W+D_V$ with zero action on the orthogonal complement. It uses no bound on output peaks.

## Interpolating the observations at degree four

Here are details for applying the [joint Gram interpolation](../kh-sprint-2026-12-19/h1/joint_gram.md) and [degree-four lift](../kh-sprint-2026-12-19/h1/degree_four.md) to $M_0$. Separate the added subspaces, which can have larger coordinate projections than the ordinary flat columns.

Let $P_0,Q_0$ project onto $HW,W$ respectively, put $P_1=JJ^\top$, $Q_1=J^\top J$, and set $P=I-P_0-P_1$, $Q=I-Q_0-Q_1$. The Gram matrix of $U=[E_C,H^\top E_R,e]$ is $I+O(\kappa)$ in operator norm by the spread bound and $He=e$. The same holds for $HU$. Outside the strips,
$$
 \|P_0 e_i\|=O(\sqrt{N/d}),\qquad
 \|Q_0 e_j\|=O(\sqrt{a/d}).
$$
The restrictions of $P_0$ to any $a$ rows outside $R$, and of $Q_0$ to any $N$ rows outside $C$, have operator norm $O(\kappa)$. Apply the same spread bound to the restricted frames and use the bounded inverse Gram matrix. The two coordinate estimates still hold for $I-P,I-Q$ by (3a), which also bounds $|J_{ij}|$ by $K^2/\sqrt{Na}$. Expanding $H\operatorname{proj}_W=HU(U^\top U)^{-1}U^\top$ using the identity and the $O(\kappa)$ error gives
$$
 |(M_0)_{ij}|
 \le d^{-1/2} + O\big(\kappa\sqrt{Na/d}
                    +K^2\sqrt{d/(Na)}\big)
             =O(\delta^{3/4})+o(1)
$$
off the strips. In the identity term only $ee^\top$ contributes there.

For $X$ supported on $\Omega$, $\|X\|_{\max}\le1$, the load bounds give
$$
 \|X\|_{\rm op}\le\sqrt{\ell h},\qquad
 \|P_0 X\|_{\rm op},\ \|X Q_0\|_{\rm op}
                   \le O(\kappa\sqrt{\ell h}).
$$
For example $\|Xz\|^2\le\ell\sum_j c_j z_j^2$ with column loads $c_j\le h$ of total at most $Nh$. For $z$ in the range of $Q_0$ put the weight on the largest $N$ squares outside $C$. The transposed proof uses total at most $a\ell$.

Consequently $X-PXQ$ has small entries off the strips. For the four unmixed terms the respective bounds are
$$
 O(\kappa\sqrt{Nh/d}),\quad O(\kappa\sqrt{a\ell/d}),\quad
 O(K^2 h/a),\quad O(K^2\ell/N).
$$
For example project a column of $X$ supported on at most $h\le a$ rows before pairing it with $P_0 e_i$. The $P_1$ bound uses $h\max_i\|P_1 e_i\|^2$. All four tend to zero. For $P_0XQ_0$ the bound is $O(\kappa\sqrt{Na\ell h}/d)=O(\delta^{5/4})$. For the two mixed terms with just one new projector use the improved operator estimates on the old side, giving $O(\kappa K\sqrt{\ell h/d})=o(1)$. For $P_1XQ_1$ use $O(K^2\sqrt{\ell h/(Na)})=o(1)$.

The compression $X\mapsto PXQ$ restricted back to $\Omega$ therefore has inverse of maximum-row-sum norm at most two, also operator norm at most two by symmetry. Interpolate $(F-M_0)_\Omega$ this way to get $M=M_0+T$, where $T=PXQ$ for $X$ supported on $\Omega$, $\|X\|_{\max}\le3$. Then $\|T\|_{\rm op}\le3\sqrt{\delta d}$ and $\max_{\rm free}|M_{ij}|=O(\delta^{3/4})+o(1)$.

For completeness, let $\Pi$ project onto the matrices $Z=PZQ$ vanishing on $\Omega$. For any free cell $f$,
$$
 \|(I-\Pi)e_f\|^2=O((a+N)/d),\qquad
 0\preceq dP-\operatorname{Tr}_{\rm col}\Pi\preceq(a+N+1+p+2\ell)P
$$
and the other partial trace uses $Q,h$. Indeed for $\mathcal S Z=PZQ$ and coordinate inclusion $E$ on $\Omega$, the inverse just bounded gives $0\preceq\mathcal S-\Pi\preceq2\mathcal S EE^\top\mathcal S$. Evaluate on free cells using $E^\top e_f=0$ or sum along an axis using its load cap. Thus the [positive covariance correction](../kh-sprint-2026-12-19/h1/joint_gram.md#exact-positive-covariance) applies with target diagonal $1-M_{ij}^2$ and traces $dP-TT^\top,dQ-T^\top T$. Compatibility follows from the scaled partial isometry and the fixed strips. Its initial residual is $O(\delta)+o(1)$ in the cited norm. The resulting covariance is supported on $\Pi$ and within $O(\delta)+o(1)$ of it in operator norm.

These are the [input hypotheses for the degree-four construction](../kh-sprint-2026-12-19/h1/degree_four.md#input-from-the-degree-two-proof) with both ambient sizes $d$, correction $T$ in place of its $N$, and projection error $O(\sqrt{(a+N+h+\ell)/d})$. Here the [projected lifting lemma](../kh-sprint-2026-12-19/h1/symmetric_lift.md#three-contractions-and-two-ways-to-group-indices) takes the fixed cells to be the strips and $\Omega$. On all of them $\Pi e_f=0$. Take $\delta$ sufficiently small. The centered Gram equations have exactly its form since $M_0Z^\top=M_0^\top Z=0$ for $Z=PZQ$. The lift through positivity on quadratic squares supports each centered index on $\Pi$, so the linear equations (1) and the observations hold with every allowed multiplier. This supplies the first witness.

## A common lattice across many omissions

For the separate integer construction we will need different short lists of forbidden positions for different corrections. The following fact replaces a common divisor by a lattice in the $p$ output coordinates.

Let $D=[F E_J,\mathbf1]$ for $|J|\le N$ and let $Z$ be any integer $d\times p$ matrix with entries bounded by $d^{b+1}$. For any omitted positions $S$ put
$$
 \Gamma_S=\{x\in\mathbb Z^d:D^\top x=0,\ x_S=0\},\qquad
 \Lambda_S=\{x^\top Z:x\in\Gamma_S\}\subseteq\mathbb Z^p.
$$
We claim that there is a set $S_*$ of size at most $d^{0.92}$ such that
$$
                \Lambda=\Lambda_{S_*}\subseteq\Lambda_S
                         \qquad(|S|\le d^{0.90}).                 \tag{5}
$$
The lattice may have any rank, including zero. It has a generating list of $O_b(p\ln d)$ integer rows of polynomial magnitude.

### Why the kernels have small generators

Delete any $|S|\le d^{0.92}$ positions, writing $D_0$ for the remaining rows of $D$. In the remaining coordinates $\Gamma_S$ spans $L=\ker D_0^\top$ over the reals by rational elimination. Its dual lattice in $L$ is the orthogonal projection of the integer vectors onto $L$. Indeed every integral linear functional on $\Gamma_S$ extends to the ambient integer lattice because the kernel is a direct summand, its quotient being free. The converse follows by pairing. By the [integer point property](#integer-points-nearly-in-a-span-are-in-it), every nonzero vector in this dual lattice has length at least $d^{-4}$.

For clarity we give the short transference argument used here. If a lattice $\Gamma$ of dimension $r\ge1$ has dual minimum at least $\lambda$, put $s=2\sqrt r/\lambda$. Its periodic Gaussian satisfies
$$
 \sum_{z\in\Gamma}e^{-\pi\|z-x\|^2/s^2}
   =\frac{s^r}{\operatorname{vol}(\Gamma)}
           \sum_{w\in\Gamma^*} e^{-\pi s^2\|w\|^2} e^{2\pi i\langle w,x\rangle}.
$$
This follows by expanding on a fundamental domain. The Fourier coefficient at $w$ is the integral over the whole space of the Gaussian times its character, divided by the fundamental volume. The one-dimensional Gaussian integral in each coordinate gives the displayed coefficient and the series converges absolutely. In the shell $j\lambda\le\|w\|<(j+1)\lambda$, $j\ge1$, disjoint radius-$\lambda/2$ balls bound the count by $(2j+3)^r$. Hence the nonconstant terms have total absolute weight at most $\sum_{j\ge1}(2j+3)^r e^{-4\pi r j^2}<1/4$, also for $\sqrt2s$.

If the distance from $x$ to $\Gamma$ exceeded $2s\sqrt r$, the first sum would be at most $e^{-2\pi r}$ times the sum at $\sqrt2s$, contradicting the two estimates. Thus the covering radius is at most $4r/\lambda$. Vectors of length at most $8r/\lambda+1$ generate the lattice. Follow a segment to any lattice point in steps of length at most one and difference successive nearest lattice points. Apply this in the span of $\Gamma_S$, with the rank-zero case immediate. Consequently each $\Lambda_S$ here is generated by integer vectors of length $d^{O_b(1)}$.

### Stabilizing the image lattice

At any fixed rank the volume of $\Lambda_S$ in its span lies between one and $d^{O_b(p)}$. A nonzero integer minor gives the lower bound, and an independent selection of the short generators gives the upper bound. From empty omissions, adjoin a set of size at most $d^{0.90}$ whenever its union with the current omissions strictly shrinks the image lattice. While rank stays fixed, each strict inclusion at least doubles the volume. With at most $p$ rank drops this takes $O_b(p^2\ln d)$ additions. Their total size stays below $d^{0.92}$, justifying the bounds up to a first possible excess. At termination the final set $S_*$ satisfies (5) by monotonicity. To describe its lattice start with a full independent selection of short generators and add a short generator whenever it enlarges the subgroup. Each enlargement at least halves its index. This proves the asserted list size.

### Recording residue information

For fixed $D$ record $S_*$, a generating matrix $G$ for $\Lambda$ as above and the rows of $Z$ modulo this lattice. These data have log count $O_{b,k}(d^{0.93})$. In fact record the entries of $Z$ on $S_*$, costing $O_b(d^{0.92}p\ln d)$ bits. Outside $S_*$, every integer relation among the rows of $D$ gives a relation among the rows of $Z$ modulo $\Lambda$. The rows of $D$ there are generated over the integers by $O((N+1)\ln d)$ of them. Start with a rational basis of these rows. Its integer span has index at most $d^{O(N+1)}$ in the generated lattice by projecting onto an invertible minor. Each additional generator required at least halves the index. Thus recording the corresponding rows of $Z$ gives all its cosets. This works even when the quotient has a free part.

For a fixed representative of each coset write $Z=Z_0+U G$ where $Z_0$ consists of the representatives and $U$ is any integer coefficient matrix. Record $F U\bmod m$. This costs $O_b(d^{9/10}p\ln^2 d)$ further bits by the residue property of the center. Equality of all these data for $Z,Z'$ ensures that every row of $F(Z'-Z)$ belongs to $m\Lambda$.

Apply this twice, using respectively
$$
       K_0=[F^\top E_{R_*},\mathbf1],\quad Z=V,\qquad
       L_0=[F E_{C_*},\mathbf1],\quad Z=Y .
$$
Here $F^\top=F$. Write the resulting lattices as $\Lambda_V,\Lambda_Y$ and the omission sets as $S_V,S_Y$. If $V'$ has the same class data, put $\Delta=Y'-Y$. We have
$$
   \Delta_{S_Y,:}=0,\qquad
   \text{rows of }\Delta\text{ in }m\Lambda_V,\qquad
   \text{rows of }F^\top\Delta\text{ in }m\Lambda_Y.              \tag{5a}
$$
The logarithm of the total class count including all earlier data is $O_{b,k}(d^{0.93})$. The large fixed prefix is the same in each comparison.

## The integer witness

We need a matrix version of the [sparse kernel decomposition](../hs-structure/geometry.md#one-integer-witness-for-both-axes). Suppose an integer matrix $Z$ has rows in a lattice $\Lambda$ and columns satisfying an integer system of rank $s$ and polynomially bounded entries. It splits as
$$
                   Z=\sum_i w_i l_i
$$
with $l_i$ rows in $\Lambda$ and $w_i$ integer column vectors solving the same homogeneous system, each supported on $O_b(1+s\ln d)$ positions. We can avoid all rows where $Z$ vanishes. Indeed restrict the system to the allowed positions. Choose $O_b(1+s\ln d)$ generating columns of the system by the index argument above. Express each remaining column over them and use that relation to split off the corresponding row of $Z$. The residual on the generators still has rows in $\Lambda$. Express those rows in an integer basis of $\Lambda$. Independence of the basis over the reals makes each column of coefficients a kernel vector, giving the remaining terms.

The matrix $\Delta/m$ vanishes on $R\cup S_Y$ and satisfies $L_0^\top\Delta=0$ since $V,V'$ agree on $C_*$ and have equal totals. Split $\Delta/m=\sum_i w_i l_i$ in this kernel, with $l_i\in\Lambda_V$ and each support outside the union of size $O(d^{0.20}\ln d)$. For each $i$ choose an integer $p_i$ perpendicular to $K_0$ with $p_i^\top V=l_i$ avoiding $C_*$ and all columns observed on the support of $w_i$. The omission count is at most
$$
               |C_*|+O(d^{0.20}\ln d)\ell<d^{0.90},
$$
so (5) gives this choice. Put
$$
                            D_0=m\sum_i w_i p_i^\top .
$$
It vanishes on observations, rows $R$ and columns $C_*$. It satisfies $D_0 V=\Delta$, $D_0 K_0=0$ and $D_0^\top L_0=0$. Also every row of $D_0^\top Y'/m$ lies in $\Lambda_Y$ since $w_i$ avoids the recorded set $S_Y$ and the lattice and omissions are common to $Y,Y'$.

By (5a) the matrix
$$
                 Z_1=\frac{dV-(F+D_0)^\top Y'}m
                     =-\frac{F^\top\Delta+D_0^\top Y'}m
$$
has all rows in $\Lambda_Y$. It vanishes on $C_*$ and satisfies $K_0^\top Z_1=0$ by $\Delta_{R_*,:}=0$ and its zero column totals. Also $V^\top Z_1=0$ by $(Y')^\top Y'=dV^\top V$. Decompose $Z_1=\sum_j z_j l'_j$ in the kernel of $[K_0,V]^\top$ outside $C_*$ with $l'_j\in\Lambda_Y$ and supports of size $O_b((d^{1/24}+p)\ln d)$. For each $j$ choose an integer $q_j$ perpendicular to $L_0$, with $q_j^\top Y'=l'_j$, avoiding $R_*$ and all rows observed on the support of $z_j$. The omission count is at most
$$
                   |R_*|+O_b((d^{1/24}+p)\ln d)d^{0.85}<d^{0.90}.
$$
Now
$$
                       B=F+D_0+m\sum_j q_j z_j^\top
$$
gives (1), preserves every observation and agrees with $F$ modulo $m$. It agrees with $F$ on the lines $R_*,C_*$ and has $B K_0=F K_0$, $B^\top L_0=F^\top L_0$. These are the required Gram identities against those unchanged lines. This finishes the second witness.

### Counting the arguments

Every $V$ at any admissible transcript has a class as above. A class can be defined by the recorded data, prefix and stopping inequalities alone. Its other members need not arise on paths with the same observations. **All** of them produce candidates for the given $V$ at the given observations. In particular if a report passes, every member's $FV'$ agrees with $FV$ off at most $2t$ positions per reported new column. Both agree with the report off their respective exceptions and each nonzero difference has magnitude at least $m>2\epsilon$. With $M=\lceil d^{b+1}\rceil$ the number of choices is at most
$$
      \left(\sum_{j\le2t}\binom dj (2M+1)^j\right)^p
                            \le \exp(O_b(p d^{9/10}\ln d)).
$$
Each determines the reported input columns of $V'$ uniquely. This counts the projection of a class onto those columns, so no enumeration of the auxiliary inputs is needed. Include the choices of reported positions and sum over the possible data to obtain (2). No label for the actual pattern $\Omega$ was used.

### A four-coordinate correction

For the arithmetic alone take $F=\mathbf1\mathbf1^\top-2I$ at order four, $v=(1,-1,0,0)$, $v'=-v$, no reads and modulus two. Then $y=-2v$, $y'=2v$. Omitting no positions and imposing zero total gives divisors $1,2$. Take $p=e_1-e_3$, $q=e_1-e_4$ with one-based indices. The first correction is $D_0=4vp^\top$. The transpose deficit divided by four is $z_0=2v-4p=(-2,-2,4,0)$. Thus
$$
 B=F+D_0+2qz_0^\top=
 \begin{pmatrix}
 -1&-3&5&1\\ -3&-1&5&1\\ 1&1&-1&1\\ 5&5&-7&-1
 \end{pmatrix}.
$$
Its row and column sums are two, $Bv=2v$, $B^\top(2v)=4v$. Here swapping the first two rows of $F$ actually realizes the same proposed image with signs. The large-order proof only constructs the separate witnesses. Large entries in this correction are a reason to test whether a common sign witness exists.

## A peak certificate for freely chosen masks on the flat input

There is a direct application to the [HS criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). Here the input is $\mathbf1$ at every coordinate. The algorithm can supply **any** sign mask or even a short list. It need never return an image. We ask that the observations certify success by the following relaxation.

An [earlier peak obstruction](../kh-sprint-2026-12-19/h1/degree_four.md) uses a violating first moment. Here we impose exact integral outputs as simultaneous equations and require them to admit the separate integer witness as well. For a given raw center $A$ of order $D$ and a list of sign masks write $S$ for the matrix of masks, optionally augmented by auxiliary integer input columns. Test integral candidate responses $Z$. Require the true Gram matrix $Z^\top Z=D S^\top S$, the true column totals, and the true residues $Z\equiv AS\pmod{m_D}$ where $m_D=2^{\lfloor(\log_2 D)/16\rfloor}$. Use the two witnesses of the integral test, now with equations
$$
   BS=Z,\quad B^\top Z=D S,\qquad
   B\mathbf1=A\mathbf1,\quad B^\top\mathbf1=A^\top\mathbf1,
   \quad B^\top A\mathbf1=B A^\top\mathbf1=D\mathbf1 .
$$
As before both satisfy the observations, the degree-four witness also imposes both Grams and sign squares, and the separate integer witness agrees with $A$ modulo $m_D$ and imposes Grams against at least half-read lines. Here we omit the optional preimage restriction in the private test. An actual completion could itself give a $Z$ for which $A^\top Z/D$ is not a sign matrix. The list and the auxiliary inputs may depend on all the observations. They are fixed before testing the possible responses. A list passes if for **each** surviving $Z$ some mask column has peak at most $\sqrt{2D\ln(4D)}$. That column can depend on $Z$.

**Claim.** Fix $f\ge0$ and $g\ge1$. Allow at most $\ln^f(4D)$ columns in all, with at least one mask and the auxiliary entries bounded by $D^g$. At every sufficiently large dyadic $D$ there exists one $A$ for which no such list passes at any transcript of at most
$$
                  c_{f,g} D^{25/24}/(\ln D)^{17/4+f/12}
$$
scalar observations for some $c_{f,g}>0$. In particular this holds for a single freely chosen mask. This is a lower bound on certifying the peak by these tests, with no requirement on how the list was found. The asymptotic argument leaves open whether a sign completion violates the proposed list.

The proof combines two Walsh transforms. One forces at least one mask of any successful list to use only a tiny family of possible vectors on nearly all the private copies of $F$, by [amplifying independent variations](../hs-structure/motion-products.md#amplifying-long-directions-without-their-images). Alone this would still allow a common flat direction on every copy. The other Walsh transform sends the mask into several groups with independently permuted coordinates. We make it impossible to hit the small families in every group while respecting the energy bound.

### The two transforms

Write $L=\ln(4D)$, $r$ for the least power of two at least $16L$, and $T$ for the least power of two at least $L^{25+2f}$ making $d=D/(rT)$ a power of four. Thus $T<4L^{25+2f}$. Put $n=Td$. Use the previous construction at order $d$ with $m_D$ in place of $m$. This only changes the monomial degree cutoff on the smaller side to $(9/32+o(1))\log_2 d$, still giving at most $d^{9/10}$ outer products. Fix $b=g+1$ and $k>f+1$ in the bounds there. In particular $rD^g<d^b$ for large $D$.

Write $W_r,W_T$ for raw Walsh matrices with all-positive first rows indexed by zero. Let $P_\beta$ be an independent uniform permutation matrix on $n$ positions in each group $0\le\beta<r$. Take $\sigma_{\beta j}$ independent fair signs for $\beta>0$, $\sigma_{0j}=1$. The input transform $O$ and permutation $P$ are given by
$$
   (Os)_{\beta j}=\sigma_{\beta j}\sum_{c<r}W_r[\beta,c]s_{cj},
   \qquad P=\bigoplus_{\beta<r}P_\beta .
$$
Write $U=PO$. For any private $d\times d$ matrices $B_{\beta t}$, $0\le t<T$, set
$$
  \mathcal B=
   (I_r\otimes W_T\otimes I_d)
   \left(\bigoplus_{\beta,t} B_{\beta t}\right) U.                  \tag{6}
$$
Take $A$ with every private matrix equal to $F$. An entry of (6) is a single private entry times a known sign. Also $U^\top U=rI$, so $A$ is a sign Hadamard of order $D$. For a proposed mask $s$, write $v=Us$. Its entries are integers bounded by $r$. Each group $v_\beta$ gives a physical response $(W_T\otimes F)v_\beta$. If the mask passes on $A$, each group has
$$
                 \|v_\beta\|^2\le 2 D L = 2rnL                      \tag{7}
$$
by orthogonality within that group.

### Small families in a private copy

Fix a total length $p\le L^f$. Consider the classes in the [counting proof](#counting-the-arguments) for a single joint batch of $p$ columns with empty prefix. For each class and each column let $\mathcal C$ be the family of its possible input words in that column with entries in $[-r,r]$. Ignore empty families. Allow all other columns to range over the full bound $d^b$. Call the family small if for some $v_0\in\mathcal C$ every $w\in\mathcal C$ satisfies
$$
           \|F(w-v_0)\|_1\le \eta d^{3/2},\qquad
           \eta=L^{-6}.
$$
Take the union $\mathcal E$ of all small families over all admissible data, list lengths and columns. It satisfies
$$
                 \ln(1+|\mathcal E|)=O_{f,g}(d L^{-4}\ln L).             \tag{8}
$$

Indeed put $\xi=L^{-2}$, so $\eta=\xi^3$. Round $H(w-v_0)/\xi$ coordinatewise to the nearest integers. The resulting word has absolute sum at most $2\xi^2 d$, using $|\operatorname{round}(u)|\le2|u|$. By distributing at most $2\xi^2 d$ units among $d$ positions and choosing signs on occupied positions, the log count is $O(\xi^2 d\ln L)$. Two inputs with the same rounded word have Euclidean distance at most $\xi\sqrt d$ by orthogonality, so differ on at most $\xi^2d$ positions by integrality. A choice of such positions and their values from $2r+1$ possibilities costs another $O(\xi^2 d\ln L)$ bits. The log number of classes is $O_{f,g}(d^{0.93})$ by the proof of (2). This proves (8).

### Ruling out the small families on almost every copy

One can fix $P$ and $O$ so that **every** sign mask satisfying (7) has more than $T/L^2$ private words $v_{\beta t}$ outside $\mathcal E$. To prove this, enumerate all potential $v$ with at most that many exceptions. Their log count is at most
$$
    rT\ln(2+|\mathcal E|)+(T/L^2)d\ln(2r+1)=o(n).
$$
We claim for every fixed enumerated $v$ satisfying (7) that its chance of being $Us$ for any sign mask is $\exp(-\Omega(n))$.

Let $a_\beta$ count the entries of $v_\beta$ of magnitude $r$. By (7), $a_\beta\le 2nL/r\le n/8$. In $P^{-1}v$, their positions in the $n$ coordinates of each group must be disjoint across groups. Indeed a Walsh transform of a length-$r$ sign word has squared length $r^2$. When $\sum a_\beta\ge n/2$, the chance of disjointness is at most
$$
    \exp\left(-\frac{1}{n}\sum_{\beta<\beta'} a_\beta a_{\beta'}\right)
                            \le e^{-3n/32}.
$$
Expose one group at a time. Every drawn position must avoid all the earlier groups, giving the product bound.

Otherwise at least $n/2$ coordinates $j$ have no entries of magnitude $r$ even after undoing the permutations. At each such coordinate the inverse Walsh transform would require
$$
           \left|\sum_\beta\sigma_{\beta j}(P^{-1}v)_{\beta j}\right|=r .
$$
If only group zero contributes this is impossible. Otherwise fix all but one contributing random sign. The two possible sums have distance strictly between zero and $2r$, so at most one can have absolute value $r$. The coordinates use independent signs, giving probability at most $2^{-n/2}$. The claim and a union bound now fix $P,O$ independently of the observations.

### Amplifying the surviving variations

Allow at most $TQ_*/(10L^2)$ reads. This is of the asserted order since $d=D/(rT)$, $r=\Theta(L)$ and $T=\Theta(L^{25+2f})$. Charge each read to its private copy in (6). For any physical row or column at least half observed, charge **all** corresponding private entries to those copies too. This costs at most four times the original budget in additional charges since there are at most twice the read count divided by $D$ such lines on each axis. Hence at most $T/(2L^2)$ copies have more than $Q_*$ charges. Use the true table on those copies.

For any mask violating (7), each joint candidate constructed below preserves its response norm in every group, so the violation persists. For every mask satisfying (7), more than $T/(2L^2)$ affordable copies have their words outside $\mathcal E$. At each affordable copy form the class for **all columns of $US$ together** at its charged observations. For such an outside word, a different class member changes its response by more than $\eta d^{3/2}$ in absolute sum. The whole joint response of that member passes both private tests for the given arguments. We always retain the option of the true joint response too.

Use the [localization for lists](../hs-transcripts/list.md) on the $T$ Walsh index. Let $h$ be the least power of two at least $4pL^2$. In each group partition the $T$ indices by their first $\log_2 h$ bits into $h$ cells. For each mask satisfying (7), at least $p$ of the $rh$ cells contain at least $T/(4rhL^2)$ of its affordable outside words. Cells below that cutoff account for at most $T/(4L^2)$ words and each remaining cell has capacity $T/h$. Assign a distinct qualifying cell to each such mask.

In the assigned cell take the two options above at each of these copies for the assigned mask. At some inner row the sum of the absolute differences exceeds $\eta\sqrt d\,T/(4rhL^2)$. By choosing the larger entry in every copy there, or the smaller entry in every copy there, make the absolute sum over the cell exceed
$$
                 \frac{\eta\sqrt d\,T}{8rhL^2}>\sqrt{2 D L}.
$$
The second inequality follows from $T>128r^3 h^2 L^{17}$ for large $D$. Choose the **whole** joint response at each copy accordingly. Other cells cannot repair this failure. The cell sum is a signed average of the $h$ physical outputs on this inner row at Walsh frequencies supported on the fixed bits, by character orthogonality. This proves simultaneous failure of every option.

### Checking both witnesses

Write $V=US$ and $G_{\beta t}$ for the selected private responses. The full $Z$ is obtained by applying $I_r\otimes W_T\otimes I_d$ to the stacked responses. Its residues are correct and each group's response Gram matrix agrees with the true one by private Gram equality. Its column totals are correct by the private totals. In (6) each private witness satisfies $B_{\beta t} V_{\beta t}=G_{\beta t}$ and $B_{\beta t}^\top G_{\beta t}=d V_{\beta t}$. Orthogonality of the transforms gives the two required equations involving $S,Z$. The row sums are correct since $U\mathbf1$ is constant on each private copy, equal to $r$ in group zero and zero elsewhere. The left Walsh transform transposed also sends $\mathbf1$ to constants on the copies. The private sum equations therefore give both sums and their reverse equations, by applying the two transforms and their transposes.

Use the product of the private degree-four functionals, evaluating each monomial by multiplying its private evaluations. Its moment matrix through degree two is a principal submatrix of the tensor product of the private moment matrices and so is positive semidefinite. Every required equation follows within degree from private equations. Each sign square and observation uses one private cell. In either Gram product the inner transform cancels and the remaining product uses only private Grams. Multipliers within degree four remain valid by the product construction.

Separately insert the integer witnesses in (6). They preserve all observations and agree with $A$ modulo $m_D$. The physical heavy lines had all their private lines charged. In the physical column Gram the input transform sends such a column index only to fully charged private columns, where the private column Gram acts by $d$. In the row Gram the transposed left transform sends a heavy index only to fully charged private rows. This verifies the other witness and proves the claim.

The auxiliary columns may include the arguments of previous **forward** product reports proved by this same physical test, even with unmarked errors. Include all their auxiliary columns too within the budget. Restricting the final joint candidate to an earlier batch gives a candidate at the earlier observations. The same two witnesses still work and any line heavy then is heavy now. Thus the candidate automatically respects every certified agreement bound. A prefix equation for an **exact** response follows by induction only when the earlier certificate proved exactness. An approximate report alone does not impose its unknown true value as a new equation. For instance at order four, $A=\mathbf1\mathbf1^\top-2I$, no observations and modulus two, the all-positive answer on $e_1$ has one exceptional position in every column of any sign completion with the given sums. Swapping rows preserves these sums and the congruence yet can change that position. This observation uses the physical test without the optional preimage restriction.

### A sufficient condition involving actual tables

There is a way to separate the remaining sign-completion question from the transfer to flat masks. In the preceding parameters, take **any** raw private sign Hadamard $F$ of order $d$. Form $\mathcal E_{\rm sign}$ from all $v\in[-r,r]^d\cap\mathbb Z^d$ for which some set of at most $Q_*$ observations at $F$ ensures
$$
        \|(F'-F)v\|_1\le L^{-6}d^{3/2}
$$
for every actual sign Hadamard $F'$ meeting the observations. If $\ln(1+|\mathcal E_{\rm sign}|)=o(d/L)$ along any infinite sequence of these orders, the same lower bound holds for **unrestricted** flat HS in probes along that sequence, including lists. Indeed this estimate suffices for the enumeration after (8). On every affordable outside word take the corresponding actual alternative. Its action on all columns is automatic. Every group preserves its response norms by orthogonality. The assigned cells can therefore be defeated simultaneously exactly as above, producing one genuine alternative by (6). No totals, residues or other tests are needed for this implication.

The bound on $\mathcal E_{\rm sign}$ remains unproved. In a private copy each genuine change producing the required variation would have to alter more than $L^{-6}d^{3/2}/(2r)$ entries since every edit changes one coordinate by at most $2r$. Even the existence of many large changes would still leave the problem of preserving the observations.

### Two masks at order 256

Take $r=4,T=16,d=4$, identity permutations and all $\sigma_{\beta j}=1$. Use $F$ from the [four-coordinate example](#a-four-coordinate-correction). Write the inner input index as $4t+j$ with $0\le j<4$ and put $\omega_t=(-1)^{t_0t_1+t_2t_3}$ on its four block bits. Take
$$
        s_{c,4t+j}=\omega_t(-1)^j W_4[\lfloor j/2\rfloor,c] .
$$
Form the second mask by negating the entries with $j<2$. After the input transform the private words at $t$ are $\pm4\omega_t v$ in group zero, $4\omega_t(e_3-e_4)$ in group one using one-based inner basis vectors, and zero elsewhere. Since $W_{16}\omega=4\omega$ by two copies of the order-four identity, both actual peaks are 32.

In group zero on just the negative copies swap the first two rows of $F$. This aligns all responses there for both masks at once and gives peaks 128. The required peak is $\sqrt{512\ln(1024)}$, between 59 and 60. Substituting the integer correction $B$ from the example in the same copies gives identical responses, with their reverse equations too. One may observe the entire physical row $(\beta,a,i)=(1,0,0)$ and column $(c,t,j)=(0,0,0)$ using zero-based indices. Both avoid every changed copy, so the Gram equations against them hold for both witnesses. Use modulus two in this small check. This example has a genuine sign alternative on the stated reads. Its special permutations and these two masks illustrate the amplification alone.

The following Python check also verifies both sets of sums and reverse equations, all sign-table Grams, and the two indicated Gram lines of the integer witness.

```python
from itertools import product
from math import log, sqrt

def walsh(i, j):
    return (-1) ** (i & j).bit_count()

def omega(t):
    return (-1) ** (int(t & 3 == 3) + int(t & 12 == 12))

def mv(A, x):
    return [sum(a * b for a, b in zip(row, x)) for row in A]

F = [[1 - 2 * (i == j) for j in range(4)] for i in range(4)]
B = [[-1, -3, 5, 1], [-3, -1, 5, 1], [1, 1, -1, 1], [5, 5, -7, -1]]
idx = list(product(range(4), range(16), range(4)))

def table(change):
    return [[walsh(b, c) * walsh(a, t) * (change if b == 0 and omega(t) < 0 else F)[i][j]
             for c, t, j in idx] for b, a, i in idx]

A = table(F)
X = table([F[1], F[0], F[2], F[3]])
Y = table(B)
assert 32 < 59 < sqrt(512 * log(1024)) < 60 < 128
for M in (A, X, Y):
    for R, i in ((M, 64), (list(zip(*M)), 0)):
        Q = list(zip(*R))
        assert list(R[i]) == (A[64] if i else [row[0] for row in A])
        assert list(map(sum, R)) == list(map(sum, A if i else zip(*A)))
        assert mv(Q, list(map(sum, R))) == [256] * 256
        for j in ([i] if M is Y else range(256)):
            assert mv(R, R[j]) == [256 * (k == j) for k in range(256)]
    for flip in (False, True):
        s = [omega(t) * (-1) ** j * walsh(j // 2, c) * (-1) ** (flip and j < 2)
             for c, t, j in idx]
        y = mv(M, s)
        assert max(map(abs, y)) == (32 if M is A else 128)
        assert mv(zip(*M), y) == [256 * b for b in s]
        if M is Y:
            assert y == mv(X, s)
```

The input mixing is important. With $r=1$ and square Walsh order $T$, take the mask constant in each copy with the paired-bit signs. It gives peak $\sqrt{Td}$ at the center, already fixed by the private sum equations.

### Adding local sign distributions

For any fixed $s>0$ we can also require the degree-four moments to come from consistent sign distributions on every set of at most $(\ln D)^s$ physical cells. This version pays another factor $(\ln D)^{20s}$ in the denominator of the read bound. Here is a short argument retaining only logarithmic set sizes from the [local distributions construction](../kh-sprint-2026-12-19/h1/degree_four.md#consistent-local-sign-distributions-for-these-moments).

Take $\delta=(\ln d)^{-10s}$ in the strip sizes and multiply the private read budget by $(\ln d)^{-20s}$. All terms above that decayed as negative powers of $d$ still do so, since they lose at most logarithmic factors. In the notation of the degree-four proof its small parameter $\eta$ can be taken of order $\sqrt\delta$ by the estimates on the means, interpolation norm divided by $\sqrt d$, and covariance error. On distinct free cells every nonempty product of at most four signs now has pseudoexpectation $O(\sqrt\delta)$. Indeed their means have this bound and the off-diagonal covariances do too by the projection estimate. The centered third moments and the fourth moment correction have operator norm $O(\sqrt\delta)$ by the lift. For four distinct free indices the Wick terms use off-diagonal covariances. The rectangle tensor before projection has entries at most $1/d$ on these indices and bounded operator norm. Projection changes each such entry by a negative power of $d$, by expanding one projected coordinate at a time.

On any allowed set of $u$ free cells give a sign assignment $x$ probability
$$
      2^{-u}\left(1+\sum_{1\le |J|\le4}
         \mathcal E\left[\prod_{j\in J} B_j\right]\prod_{j\in J} x_j\right).
$$
Here $J$ runs over subsets of these cells, and $\mathcal E$ denotes pseudoexpectation. This is nonnegative since $u^4\sqrt\delta=o(1)$. Summing out signs deletes the terms involving them. The moments match by character orthogonality and sign squares handle repetitions. Add the fixed signs deterministically. Across private copies take products of these laws, using the actual signs on copies left unchanged. Each physical cell is one private cell up to sign, so push these laws forward while retaining all repetitions. This proves the stated addition.

## Fractional actions with a direct moment certificate

Now allow arbitrary real arguments and reported images. We give the precise test since there are several ways to relax unknown exceptional sets. At a transcript let $B$ denote a candidate sign Hadamard satisfying the observations, both Gram identities and sign squares. One can give the equations $B\mathbf1=B^\top\mathbf1=\sqrt d\,\mathbf1$ in the coordinates of $F$. With a proposed argument $v$ and report $y$, put $z=Bv-y$. For error at most $\epsilon\ge0$ off $t$ unknown positions, every subset $I$ of output indices must satisfy
$$
            \left(\sum_{i\in I} z_i^2\right)^2
                   \le 2 |I|^2\epsilon^4 + 2t\sum_{i\in I}z_i^4 .   \tag{9}
$$
Indeed the good positions contribute at most $|I|\epsilon^2$ before squaring, and Cauchy applies to the remaining at most $t$ terms. Require (9) to hold in every degree-four pseudoexpectation for the stated equations. Require also the intended agreement outside at most $t$ positions on actual completions. We only use it at the center. This is a direct test of quartic inequalities. It differs from testing individually saturated integral outputs.

**One common space.** Take any final transcript with the same budget as before. Use just its initial heavy sets $R,C$ and the corresponding $W$. For some absolute $c_2>0$, every such certificate with $t\le c_2 d$ satisfies
$$
                   \operatorname{dist}_2(v,W)\le O(\epsilon).       \tag{10}
$$
For a transpose argument the space is $HW$. The report and argument can depend on the observations. A certificate valid earlier is still valid at a refinement, so the **same** pair of spaces works for every call.

Use the preceding interpolation without the extra direction. Thus $M_0=\sqrt d H\operatorname{proj}_W$, $P_1=Q_1=0$. Take its degree-four witness of mean $M=M_0+T$ and denote pseudoexpectation by $\mathcal E$. All centered slots annihilate $W$. Put $x=v-\operatorname{proj}_W v$, $r=\|x\|$. Then
$$
 \|(M-F)v\|\le 2\sqrt d\,r,\qquad
 \sum_i\mathcal E[((B-M)v)_i^2]=d r^2-\|Tx\|^2\ge (3/4)d r^2 .
$$
The equality uses the column Gram identity. For each individual row $i$ the centered second moment is at most $2r^2$ by the covariance norm, and the centered fourth moment is $O(r^4)$. For the latter use the [fourth moment formula (6)](../kh-sprint-2026-12-19/h1/degree_four.md#fourth-moments-and-compatibility). On four copies of $e_i x^\top$ the Wick term is three times the squared variance. The projected rectangle tensor and correction have bounded operator norm in a two-against-two grouping.

Assume $r>0$. Exclude the at most $t$ bad coordinates on the true table and all coordinates with $|((M-F)v)_i|>8r$, at most $d/16$ more. On the remaining set $I$ the residual means are at most $8r+\epsilon$ in magnitude. For $t\le d/16$,
$$
  \sum_{i\in I}\mathcal E[z_i^2]\ge d r^2/2,\qquad
  \sum_{i\in I}\mathcal E[z_i^4]\le C d(r^4+\epsilon^4)
$$
for an absolute $C$. The latter uses $(a+b)^4\le8(a^4+b^4)$, valid here by squaring $(a+b)^2\le2(a^2+b^2)$ with a sum-of-squares difference, then applying Cauchy. Positivity on the square of a centered quadratic bounds the expected left side of (9) from below by $d^2r^4/4$. Taking $c_2\le\min(1/16,1/(16C))$ proves (10). Exchanging the axes of this very witness gives the transpose result. Unknown errors can have arbitrary magnitudes. Keeping all coordinates in (9) without the option to restrict $I$ would let a single enormous error inflate the fourth moment on the right.

### Combining the reports

For $A=F\operatorname{diag}(\sigma)$ the physical input space is $W_\sigma=\operatorname{diag}(\sigma)W$. For any real combination of forward arguments $v_i$ passing the direct test and true normalized transpose images $A^\top u_i/\sqrt d$ of arguments passing the corresponding transpose test, (10) gives
$$
  \operatorname{dist}_2\left(
       \sum_i c_i v_i+\sum_i c'_i A^\top u_i/\sqrt d,W_\sigma\right)
       \le O\left(\sum_i|c_i|\epsilon_i+
                       \sum_i|c'_i|\epsilon'_i\right).               \tag{11}
$$
Here all tolerances refer to raw products. Using the reported normalized transpose images instead costs at most another $\sum_i|c'_i|\epsilon'_i$ in Euclidean norm after excluding the union of their exceptional sets.

For a suitable $\sigma$ every $w\in W_\sigma$ has squared distance at least $(1-o(1))d$ from $\mathbf1+4\mathbb Z^d$, simultaneously over all choices of $R,C$. Repeat the proof of (4) with generators $E_C$, raw rows indexed by $R$, and $\mathbf1$, at most $a+N+1$ integral words bounded by one. The log count including all choices of strips is $O((a+N)\ln d)=o(d)$, so the same signing can satisfy both conclusions. Thus (11) forbids reaching these residues with aggregate weighted error $o(\sqrt d)$ even after $o(d)$ arbitrary coordinate losses and another $o(\sqrt d)$ rounding error. There is **no call count** in (11) for forward arguments. This includes the two rounds of [fractional parity rounding](../hs-cube/leakage.md#move-toward-an-integer-of-the-required-parity) if their images are certified in this model. The first rounded vector plus twice the second must already have the forbidden residues.

### One requested half

For some fixed half $S$ every forward action passing (10) satisfies
$$
                \|v_S\|^2\le O\big(\|v_{S^c}\|^2+
                           N\|v\|_\infty^2+\epsilon^2\big).          \tag{12}
$$
The same holds for the signed columns above. This rules out the first move on this half with inverse-polylogarithmic energy density and sufficiently small leakage. In particular $\|v\|_\infty\le1$ makes the square leakage at most the absolute leakage used in [the sufficient condition](../hs-cube/leakage.md#a-sufficient-condition).

We include a proof of the simultaneous restriction estimate. Choose a random half by pairing coordinates and write $\xi_j=1$ on this half, $-1$ off it. For all $|R|\le a$, let $f$ run over vectors
$$
                f=F^\top E_R u+c\mathbf1,\qquad
                       \|u\|^2+c^2\le1.
$$
They have norm at most $2\sqrt d$ and max norm at most $D=\sqrt{a+1}$. For fixed $f,g$ the centered increment
$\sum_j\xi_j(f_j^2-g_j^2)$ has subgaussian scale at most $6\sqrt d\|f-g\|_\infty$. Indeed pairing costs at most a factor two in squared coefficient norm, and $\|f+g\|\le4\sqrt d$. The exponential bound follows from $\cosh x\le e^{x^2/2}$ on independent pairs.

At scale $s_k=2^{-k}D$ cover this family in max norm by a net of its own members with log size $O(4^k\ln^2 d)$. Each $f/D$ is a convex combination of zero, signed raw rows and the signed constant. An average of $O(4^k\ln d)$ independent draws approximates $f/D$ to max error $2^{-k-1}$ with positive probability by the bounded-variable tail bound on each coordinate. For each possible average keep a represented member, doubling the error at most. Start at scale zero with the single net point zero. Between consecutive scales consider pairs within $3s_{k-1}$ of one another. The increment bound and a union bound over all these pairs and $1\le k\le\lceil2\log_2 d\rceil$ give one half for which each increment is $O(\sqrt d D\ln d)$. The final net error contributes $O(d s_k)$ by Cauchy. Summing along nearest points gives
$$
             \sup_f\left|\sum_j\xi_j f_j^2\right|
                         \le O(\sqrt d D\ln^2 d)=o(d).
$$
For unit coefficient length, $\|f\|^2=(1+o(1))d$ by the frame bound. Thus every $h$ in the span of the chosen rows and constant satisfies $\|h_{S^c}\|^2\ge(1/2-o(1))\|h\|^2$. Removing the at most $N$ columns in $C$ costs $O(\kappa^2)\|h\|^2$ by the spread bound. For $w=\operatorname{proj}_W v$ write $w=h+z$ with $z$ supported on $C$. On $S^c\setminus C$ we have $h=w$, so $\|h\|\le O(\|v_{S^c}\|+\epsilon)$ by (10). On $S\setminus C$ use the same identity and on $S\cap C$ use the input cap. This proves (12). The random half can satisfy (3) as well by the same pair experiment.

### Where the tests leave room

The saturation argument gives joint witnesses for each candidate batch of integral actions. The direct quartic argument has one witness for all real directions at the leaf. Its inequalities do not include the separate search over exact integer candidate outputs. Neither proof permits replacing the witnesses by actual sign completions. A natural next test is a joint batch with fresh arguments $V,U$ in both orientations. To substitute outputs $FV',F^\top U'$ simultaneously one needs $U^\top FV'=(U')^\top FV$. Equal separate Gram matrices and equal totals alone do not imply this cross equation.
