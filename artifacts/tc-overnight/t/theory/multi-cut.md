# When mixing three validation gradients changes the probe cost

For a strict zero dot-product cutoff, compute the rank $h$ of the public validation gradients after the fixed metric. Allow every convex mixture of those gradients. At rank two, a sorted index answers every decision using $\lceil\log_2(n+1)\rceil$ sign probes. **At rank three, even an arbitrarily large finite packet can require all $n$ sign probes.** Opening whole rows changes the guarantee. At each fixed rank all decisions can be recovered with $O_h(\log(n+1))$ row probes and $O_h(n\log(n+1))$ packet bits.

For instance, with 64 arbitrary rows and all mixtures of three or four public endpoints, the following are deterministic worst-case **upper** bounds. Each packet works at every mixture, including equalities.

| Endpoints | Independent weights $d$ | First batch | Second batch at most | Saved at least | Packet bits | Simpler packet bits |
|---|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 21 | 26 | 17 | 839 | 23,800 |
| 4 | 3 | 25 | 34 | 5 | 1,499 | 285,076 |

The smaller packets allow expensive enumeration. The direct ones can exceed the size of a numerical endpoint bank. These are probe savings for a checked, reusable index. Setup can inspect every gradient, and the geometry and output work can dominate a fresh scan of a coefficient bank. No time improvement or measurement on model outputs is asserted. This extends the [segment result](cut-order.md) for [T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md).

## Interface and rank

The input consists of $n\ge1$ fixed rows. A request supplies an exact point in dimension $d\ge1$,
$$
 t\in\Delta_d=\{t\in\mathbb R^d\mid t_j\ge0,\ \textstyle\sum_j t_j\le1\}.
$$
The output gives every bit by ID,
$$
 B_i(t)=[f_i(t)>0],\qquad f_i(t)=a_i^\top t+c_i.
$$
A positive scale $s_i$, a fixed cutoff $\tau_i$ and public endpoints $q_j$ give this form for $s_i g_i^\top W q(t)-\tau_i$ when $q(t)$ interpolates the endpoints with weights $1-\sum t_j,t_1,\ldots,t_d$. For gradients this requires a fixed checkpoint and metric, and weights held fixed when differentiating.

Before any request, setup sees all rows and writes at most $s$ bits, counting **all** observable input-dependent state outside the raw row oracle. Thus at most $2^s$ packets are possible. Public data do not encode the candidates. The weights are visible even before the first probe. A sign probe returns only $B_i(t)$. A full probe returns the affine coefficients or enough data to compute them, such as the gradient and any required row metadata. Both charge one row. In a round all addresses must be chosen before any replies from that round arrive. Include the first request in worst cases. Assume immutable inputs, exact arithmetic and deterministic procedures except where randomness is specified. Lower bounds range over unrestricted reals with a finite bit budget for each size. A finite alphabet can permit caching everything.

At zero cutoff, put $u_j=Wq_j$ and $h=\operatorname{rank}\{u_j\}$. Take arbitrary candidate gradients. The number of endpoints may exceed $h$.

* For $h\le1$, store each row's trit on a basis direction if one exists. Zero probes suffice.
* For $h\ge2$, use basis coordinates $y$ of the current mixture of the $u_j$. A zero vector gives all false. Otherwise divide by a largest absolute coordinate magnitude. One coordinate is now $+1$ or $-1$, and the remaining $h-1$ coordinates are in $[-1,1]$. Each of these $2h$ charts has affine rows and fits in $\Delta_{h-1}$ by sending a free coordinate $z$ to $(z+1)/(2(h-1))$. Preprocess every chart and query just one. Positive rescaling preserves every strict sign.
* Conversely, for $h\ge2$ restrict the weights to any $h$ independent transformed endpoints. Their inner products with a candidate gradient can be assigned arbitrarily by a fixed linear right inverse. With unit scales these are the vertex values of an arbitrary affine row on $\Delta_{h-1}$. The chosen gradient gives no information beyond that row. Such gradients can even arise at zero parameters in binary logistic loss with label zero, by using twice each desired gradient as a feature.

Consequently $h=2$ has the exact segment tradeoff below, even with sign probes. For $h\ge3$ the sign lower bound applies, while the full-row upper bounds use dimension $h-1$. The table uses the original weight simplex directly, with one packet. Its sign-only obstruction needs sufficiently independent endpoints.

The upper construction also handles any fixed finite-dimensional **public** query features paired linearly with each row. A fixed cutoff can use a constant feature. For a nonzero cosine cutoff $\rho_i$ with nonvanishing norms, append the public feature $\|q(t)\|$ to coordinates of $q(t)$, with row coefficient $-\rho_i\|g_i\|$. The chart argument applies to this enlarged vector. The unrestricted lower bounds need their own realizability condition for a constrained feature image.

## One visible request can force every sign probe

For $d\ge2$ use two coordinates and the template
$$
 F_i(x,y)=2i x-y-i^2-\tfrac12,\qquad i=1,\ldots,n.
$$
At $p_0=(0,0)$ every bit is false. At $p_j=(j,j^2-1)$ for $1\le j\le n$, the margins are $1/2-(i-j)^2$, so only bit $j$ is true. All these patterns hold on open neighborhoods. Translations and positive dilations of the template fit the indicated points and neighborhoods into any open disk inside the query domain. In higher dimension take an interior two-dimensional slice.

Use one open disk per copy containing its designated points and small neighborhoods. Color the copy by its packet. Start inside the domain. Each time a color occurs, choose a label $j\in\{1,\ldots,n\}$ not yet used **at that color**, and put the next disk inside the current disk's open region for pattern $j$. When the current color has exhausted its labels, stop. This happens within $n2^s+1$ copies.

Use the current copy's $p_0$ as the actual request. Its packet is also the packet of an earlier copy for each of the $n$ labels. At this **same** request those earlier inputs give all the individual one-bit alternatives. On the all-false path skipping any row would give the same transcript for one of them. Thus $n$ probes are necessary even with full adaptivity. The construction avoids all equalities. It also works for probes giving a three-way sign.

**Bounded error.** With arbitrary randomness, even shared coins, a sure cap $k$ gives worst-case success probability at most $(k+1)/(n+1)$ for the entire output. Build a finite nested tree of depth $L$ using all $n+1$ labels, including zero, at every branch. Draw a uniform random path, choose a uniform level $r$ before the leaf as input, and use a point in the leaf as request. Fix the coins. Along the path the packet $C_r$ is determined before the next independent uniform label $J_r$ is drawn. For each packet $c$ and label $j$,
$$
 X_{cj}=\sum_{r=0}^{L-1} [C_r=c]\big([J_r=j]-1/(n+1)\big)
$$
has second moment at most $L$, since distinct increments have zero cross expectation by conditioning on the past. For the fixed request at the end of a path, the decoder for each packet can succeed on at most $k+1$ labels. Follow the all-negative path, with at most one distinguishable label for each first positive probe and one final guess. For packet $c$ occurring $N_c$ times, these labels account for at most $N_c(k+1)/(n+1)+\sum_j|X_{cj}|$ levels. Hence average success is at most $(k+1)/(n+1)+2^s(n+1)/\sqrt L$, using $\mathbb E|X_{cj}|\le\sqrt L$. Average over coins and let $L$ grow.

## A full-row certificate, including ties

Take any sample $S$ of the remaining rows. Intersect $\Delta_d$ with the two sides of each sampled nonconstant hyperplane to form the closures of the full-dimensional chambers. These cover the simplex by taking limits of generic interior points. Triangulate each chamber as follows. Choose its lexicographically first vertex $v$. Recursively triangulate every facet missing $v$ and cone each of those simplices to $v$. A point is its own triangulation. Rays from $v$ to the far boundary give coverage and disjoint interiors. This is a pulling triangulation.

Store the signs $-,0,+$ of every unopened row at the vertices of the sampled arrangement. With $S$ open, reconstruct those vertices and choose any resulting simplex containing the request. Keep only the vertices whose barycentric coordinates are **strictly positive**. If a row takes both positive and negative signs there, leave it unresolved. Otherwise the answer is true exactly when at least one retained sign is positive, by affine interpolation. In two rounds open all unresolved rows in the second batch. With more rounds one can repeat the construction on them. For counting we can charge every row crossing the entire chosen simplex, meaning it has both strict signs at its vertices. None of the sample crosses it.

For example, the sampled lines $x=1/2$ and $x=y$ bound a chamber with vertices $(0,0),(1/2,0),(1/2,1/2)$. At $(1/4,1/4)$ only the first and third vertices matter. The unopened row $2x-2y$ is positive at the unused vertex and zero at both retained vertices, so it is false. The row $x-1/4$ takes opposite signs at the retained vertices and this rule probes it. Its exact answer here is also false.

### Counting and stability of the simplices

For a sample of $a$ rows the number of full-dimensional simplices is at most
$$
 T_d(a)=2^d d!\binom{a+d+1}{d}.
$$
For $d=2$ we use the sharper $T_2(a)=1+a(a+1)$. The $i$th line splits at most $i$ existing polygons. A split increases the sum of polygon triangulation sizes by at most two, since the two pieces have at most four more vertices in total and a polygon of $v$ vertices uses $v-2$ triangles.

For the general bound, each simplex comes from a flag of faces
$P=F_0\supset F_1\supset\cdots\supset F_d$ of successive codimension one. Choose in order $d$ supporting constraints from the sample and public facets cutting out the successive affine hulls $L_j$ inside $L_{j-1}$, with $L_0=\mathbb R^d$. Record their inward sides. This determines the chamber. A hyperplane missing the terminal vertex has its side fixed there. For a nonconstant constraint vanishing at that vertex, take the first $j$ for which it vanishes on $L_j$. On $L_{j-1}$ its affine form is proportional to the chosen $j$th form, so the side on $F_{j-1}$ is determined as well. Now $F_j=P\cap L_j$, and the flag determines its simplex. Counting ordered constraints and signs gives the bound, also for degenerate arrangements.

Each such simplex has a set of at most
$$
 b=b_d=d(d+3)/2
$$
sample rows whose retention guarantees that **the same geometric simplex persists under any other deletions**. Retain its $d$ flag constraints when sampled. In dimension $q=d-j>0$ on $L_j$, keeping at most $q$ further constraints suffices to keep the lexicographic minimum of $F_j$. To see this, adjoin the convex set of lexicographically smaller points to its defining halfspaces in $L_j$. Their intersection is empty. A minimal empty subfamily has size at most $q+1$ and must include the added set. Indeed, if larger, take a witness for every single deletion. An affine dependence among these witnesses gives two disjoint groups with intersecting convex hulls, by separating positive and negative coefficients and normalizing. A common point lies in every set since at least one group omits its deletion witness, a contradiction.

After deleting other sample rows the chamber expands. The retained supporting equalities still give faces of the same dimensions, since the old faces remain inside the same affine hulls. Their chosen minima persist, so the coning choices along that flag survive. The cost is at most $d+\sum_{q=1}^d q=b$, with public constraints free.

### A finite test for two rounds

With $N$ rows choose integers $b\le a<m\le N$, $0\le u\le N-m$. A first batch of $m$ and second batch of at most $u$ suffice whenever
$$
 T_d(a)\frac{\binom m b}{\binom a b}
 \frac{\binom{N-a-u-1}{m-a}}{\binom{N-a}{m-a}}<1. \tag{1}
$$
Use zero for a binomial coefficient with too few objects. Choose an $m$-subset uniformly, then a uniform $a$-subset of it. If the larger sample has a simplex crossed by more than $u$ rows, fix one. Its support survives in the smaller sample with probability at least $\binom a b/\binom m b$. Equivalently choose the smaller sample first and add $m-a$ rows uniformly. Each of its at most $T_d(a)$ simplices with more than $u$ crossings has probability at most the last ratio in (1) that all additions avoid its crossing rows. Such avoidance is necessary for the witnessed simplex of the larger sample. A union bound proves that (1) makes the probability of any bad larger sample less than one. Setup can search exhaustively for a good sample and check every crossing count.

For the two table rows the tuples $(m,a,u)$ are $(21,8,26)$ and $(25,12,34)$. The left sides are respectively $116928261/122756480$ and $77520/82861$. These give concrete sufficient caps, with no optimality assertion for the table. If setup instead draws independent uniform samples until one verifies, a left side $\xi<1$ bounds the expected number of trials by $1/(1-\xi)$. This is less than 22 and 16 trials respectively. Each trial pays for constructing and checking its arrangement.

### Packet sizes for this test

There are at most $V=\binom{m+d+1}d$ distinct vertices, from $d$ independent active constraints each. Use lexicographic vertex order and ID order for unopened rows. With an $N$-bit sample mask the direct packet costs $N+2V(N-m)$ bits.

Alternatively let $Z(M,p)=\sum_{j=0}^p 2^j\binom Mj$. At most $Z(M,p)$ trit vectors arise from $M$ affine tests in $p$ variables. Adding a test preserves an old sign cell or splits it into three. Every old cell is relatively open and convex in its affine hull, so a zero in it either extends to both strict signs or holds everywhere there. For a nonconstant new test the split cells inject into the old sign vectors on its hyperplane. The upper bound follows by induction from $Z(M,p)=Z(M-1,p)+2Z(M-1,p-1)$ with unit base cases.

The public $d+1$ simplex vertices remain arrangement vertices. Their evaluations are coordinates for an affine row. If the first $i$ evaluations vanish and the next is nonzero, normalize the latter to $+1$ or $-1$ by positive scaling. There are $d-i$ free variables left and at most $V-i-1$ remaining vertex tests. Counting the all-zero row as well gives at most
$$
 F_d(V)=1+2\sum_{i=0}^d Z(V-i-1,d-i)
$$
possible trit vectors per unopened row. In the table $V$ is 276 or 3,654, and $F_d(V)$ is 303,603 or 129,992,341,081.

Given the sample geometry, both sides can enumerate the feasible trit vectors in a fixed order. For example, try trit prefixes and test linear feasibility by eliminating variables, keeping whether bounds are strict. Encode each actual vector's zero-based rank as a digit of base $F_d(V)$. Place the sample's index among the $\binom Nm$ subsets above those $N-m$ digits. The decoder first divides by $F_d(V)^{N-m}$ to find the sample, then opens it to interpret the remaining digits. The total is
$$
 \left\lceil\log_2\!\left(\binom Nm F_d(V)^{N-m}\right)\right\rceil\ \text{bits}.
$$

## Rounds

Write $K_R(v)$ for the minimum total of $R\ge1$ nonnegative integer batch sizes whose sizes plus one have product at least $v+1$. Balanced sizes maximize the product for a given total. On a line this is the exact cap for $v$ rows by [ordered search](cut-order.md). In particular $K_1(v)=v$, and with unlimited rounds the answer is $\lceil\log_2(v+1)\rceil$.

For the upper bound on a line, complement negative-slope rows. Put constant ones first, then finite roots in increasing order with complemented rows before uncomplemented rows at equality, then constant zeros. The oriented answers form a prefix of ones, since complemented rows turn on at their root and the others just after. A packet with this order and the orientations permits $m$ rank probes to partition possible prefix lengths into $m+1$ consecutive bins of desired sizes. At every stage give each bin at most the product of the remaining factors, omitting unnecessary probes.

**Independent directions.** For arbitrary affine rows on $\Delta_d$, even full probes require at least
$$
 \max_{n_1+\cdots+n_d=n}\ \sum_{j=1}^d K_R(n_j). \tag{2}
$$
Use nonnegative integer group sizes $n_j$. For any specified sizes the sum is exact for the restricted family in which each row of group $j$ depends only on $t_j$. More generally, if each group's rows are affine in one public scalar feature, the sum gives a sign-probe upper bound. Store the grouping and run one ordered search per group in parallel. Thus a high-dimensional family with a few known directions can escape the unrestricted sign obstruction. At $d\ge n$ even full probes require $n$ in the unrestricted problem.

To prove (2), use $t_j-x_{ji}$ in each nonempty group, thresholds in $(0,1/(d+1))$ rational and increasing in the within-group ID order. Color the product of the groups' choices of $n_j$-subsets by the packet. There are sets of $2n_j$ thresholds per group for which **every** such joint choice has one packet.

For completeness, first thin an infinite set to one color on all subsets of a fixed size. For singletons use infinite pigeonhole. For larger sizes choose one point and thin the remaining tail by induction on subsets one shorter with that point adjoined. Repeat and keep infinitely many chosen points with the same induced color. The earliest chosen point of any subset determines its color. The finite statement follows since otherwise bad colorings on growing initial segments of a rational enumeration form a finitely branching tree of arbitrarily large depth. Repeatedly choosing a child of unbounded remaining depth gives an infinite bad coloring. For the product, take finite universes for the first groups large enough by induction on group count. Color each last-group choice by the vector of its colors for all choices from those finite universes. Thin the last group for that finite vector coloring, then apply induction on the first groups. Only finite homogeneous subsets are needed here.

In each nonempty group $j$, split the retained numbers into lower and upper lists in order. Fix $t_j$ between the lists, using zero for empty groups. For any prefix length $p_j$ use the lower value at rank $i$ when $i\le p_j$ and the upper value otherwise. These assignments are sorted, and all requests use the same $t$ in the simplex. Each full-row reply at a given address now has just two possibilities. If a round probes $m_j$ rows of this group, it splits its surviving prefix interval into at most $m_j+1$ bins. Keep a largest bin in each group, independently. The remaining Cartesian product is consistent with this history. To finish with a single output, the successive factors must multiply to at least $n_j+1$ in each group, proving (2) even for adaptive batch sizes.

**Deterministic upper bounds.** At a node with $N$ unresolved rows, a sample of size at most $C_d r\log(2r)$ suffices to leave at most $\lfloor N/r\rfloor$ unresolved, for any $r\ge2$ and a dimension-dependent constant. In (1) take $a=\lfloor m/2\rfloor$, $m\ge4b$. The support ratio is at most $4^b$, the avoidance probability at most $\exp(-m/(2r))$ and $T_d(a)=O_d(m^d)$. A sufficiently large constant gives the claim. Read everything if the proposed sample reaches $N$. If $N-m\le\lfloor N/r\rfloor$, any sample already suffices.

Iterate on the actual crossing rows, choosing samples by a finite packet as justified below. Halving gives $O_d(\log(n+1))$ full probes with unrestricted rounds, optimal in order for fixed $d$ by (2). For a general round limit put $R'=\min(R,\lceil\log_2(n+1)\rceil)$, $x=n^{1/R'}$ and $L=1+\log_2 x$. A deterministic cap is
$$
 O_d\!\left(R'x L^{\,1-1/R'}\right). \tag{3}
$$
Use $r=\max(2,x/L^{1/R'})$ for the first $R'-1$ rounds and open the residue in the last. Each sample costs $O_d(xL^{1-1/R'})$, and the residue is at most $n/r^{R'-1}\le xL^{1-1/R'}$. The lower bound already from a single direction is $R((n+1)^{1/R}-1)$ by the arithmetic-geometric mean inequality. A logarithmic factor can remain between our deterministic bounds for intermediate round limits.

**Exact answers with random sampling.** Allow fresh query randomness and only the packet from setup. Choose uniform random subsets of prescribed size, reading all remaining rows if fewer are left. The optimal worst-input expected probe count with $R$ rounds is
$$
 \Theta_d\!\left(R((n+1)^{1/R}-1)\right). \tag{4}
$$
There is no error probability. The worst transcript can cost more than this expectation.

For each fixed actual request choose the simplex containing a symbolic perturbation
$$
 (1-\epsilon)t+\epsilon c+\sum_{j=1}^d \epsilon^{j+1}e_j
$$
for sufficiently small positive $\epsilon$, with $c$ a fixed interior point. It is interior to the domain and avoids every proper affine wall, as the polynomial for such a wall cannot vanish identically. There are finitely many samples and walls. Leading nonzero coefficients suffice to choose this simplex, which contains $t$ in its closure. Use the original $t$ for all decisions. The choice persists when nonsupport rows are deleted, by the stability proof and uniqueness for the perturbed point.

After $m<N$ random probes the expected number crossing the chosen simplex is at most $b(N-m)/(m+1)$. Indeed sample $m+1$, then delete one uniformly. If the deleted row crosses the simplex selected after deletion, it must have belonged to the support before deletion. Otherwise that simplex would have persisted and remained uncut by it. In the reverse order the deleted row is uniform outside the $m$-sample. This proves the expectation bound. Taking $m=\lceil b x\rceil$ for the first $R'-1$ rounds leaves at most $n(b/(m+1))^{R'-1}\le x$ rows in expectation. Thus $O_d(R'x)$ probes suffice on average, of the order in (4) since $R'x$ is comparable to $R((n+1)^{1/R}-1)$.

For necessity use the single-group prefix family with a common packet. For fixed exact decoding coins, each branch with $m_j$ probes in round $j$ has at most $m_j+1$ children. Give the root unit mass and send $1/(m_j+1)$ of the incoming mass to each child. Distinct prefix lengths $p$ end at distinct leaves, so
$$
 \sum_{p=0}^n \prod_{j=1}^R (m_j(p)+1)^{-1}\le1.
$$
Taking geometric means and then bounding them by arithmetic means gives average total at least $R((n+1)^{1/R}-1)$ over uniform prefixes. Average over coins, which are simultaneously exact almost surely on this finite family. This proof permits deterministic packets and fresh decoding randomness. It also permits private setup randomness when only the packet reaches the decoder. Color by the packet probabilities rounded down on a fine mesh instead. For any $\eta>0$ choose mesh at most $\eta/2^s$. After thinning, summing the minimum packet probability across prefixes for each packet gives at least $1-\eta$. Apply the common-packet argument on this shared mass and let $\eta$ decrease to zero. The lower bound in (4) makes no claim for shared random setup tapes outside the packet.

## One finite packet for every adaptive branch

At unrestricted adaptivity let $S_d(n,k)$ be the fewest bits for deterministic full probes with cap $k$. For fixed $d\ge1$, and a sufficiently large dimension-dependent constant $A_d$, we have
$$
 S_d(n,k)=\Theta_d\!\big(n\log_2(n/k)\big)
 \qquad (A_d\log_2(n+1)\le k<n). \tag{5}
$$
At $k=n$ zero bits suffice. Below the unrestricted-round version of (2) no finite packet works. We leave room between the necessary and sufficient constants near the smallest feasible cap.

**Reusable combinatorial data.** We first justify $O_d(n\log(n+1))$ bits for the adaptive construction, including arbitrary sampled subsets in (4). Consider all $d$-subsets of the input and public constraints. Store the signs of their normal determinants, the signs of all input and public forms at their nonsingular intersections, the coordinate comparisons between every two such vertices and the signs of the row coefficients. All are determined by signs of $M=n^{O_d(1)}$ polynomials of bounded degree in $p=(d+1)n$ variables for $n\ge2$. Cramer's rule and multiplication by denominator signs suffice.

For any sample the data determine the vertices feasible for each choice of sides and identify equal vertices. Every nonempty bounded polyhedron is the convex hull of its vertices. In this setting, if the active normals at a point fail to span, move in both directions in their common nullspace to the endpoints of the feasible chord. At each endpoint the active rank increases. Iterating gives the asserted convex combination. A face given by additional equalities is recovered by its surviving vertices. Its dimension is $d$ minus the rank of normals tight throughout it, since averaging its vertices leaves every other constraint slack. Ranks are determined by the stored determinants, using the public coordinate normals to complete independent sets. This gives the full-dimensional chambers, face incidences, pulling choices and crossing lists. Thus the decoder can find a good sample using only the data and the current unresolved IDs. To locate $t$ it needs the actual geometry only of that sample, obtained by its charged probes.

**Why the signs compress.** Here is an elementary real-polynomial sign count. For each polynomial $P$ replace its trit by the strict signs of $P-z,P+z$ for one sufficiently small $z>0$ at the chosen input. Let $q=p+1$ and denote the resulting $2M$ polynomials in $q$ variables by $G_j$, of degrees at most $D\ge1$. Pick one witness for each attainable strict sign vector, and enclose all witnesses in the interior of a ball of radius $H$. The polynomial
$$
 U(X)=(H^2-\|X\|^2)\prod_j G_j(X)^2
$$
has degree at most $l=2+4MD$. It is positive at witnesses and vanishes on the boundary of every strict region clipped to the ball. Add $\alpha\sum_i X_i^{l+1}$ with $\alpha>0$ so small that on the ball the change is less than one third the least witness value. Maximizing on each closed region now gives an interior critical point of the perturbed polynomial in every strict pattern.

At these points $X_i^l=-\partial_i U/(\alpha(l+1))$. Substitution decreases total degree, so monomials with each exponent below $l$ span all polynomial evaluations there. On any finite collection of distinct points one can interpolate arbitrary values by products of affine factors separating pairs. Hence there are at most $l^q$ such points, bounding the number of strict patterns. This gives $O_d(n\log(n+1))$ bits. To see that a numerical codebook is unnecessary, enumerate rational tuples by height and list distinct strict patterns at them. Every strict pattern has an open witness set. Encode and decode by the first occurrence index in this list, allowing extraneous patterns. This is a finite-bit existence argument with potentially prohibitive running time.

**Space at larger caps.** Put $w=n/k$. Choose a fixed block size $B$ so large that a halving sample followed by the residual scan costs at most $B-1$ on $B$ rows. If $n-k\le n/B$, encode $n-k$ disjoint blocks and read the rest directly. This takes $O_d(n-k)$ bits. Otherwise $w$ is bounded away from one. For $k<n^{2/3}$ the reusable sign code already costs $O_d(n\log w)$, and the sequential halving algorithm fits the stated cap. For $k\ge n^{2/3}$ use the two-round construction with $r=2w$. Its $O_d(w\log(2w))$ first probes fit in $k/2$ for all sufficiently large $n$ and at most $k/2$ rows remain. The enumerative vertex packet costs $O_d(n\log w)$ by the formulas for $V,F_d$. Finitely many smaller sizes in range can use the sequential bound.

For the lower bound take $m\ge2$ distinct thresholds in $(0,1)$ and independently choose one $x_{ij}$ for every row and coordinate. Use
$$
 f_i(t)=1-\sum_j t_j/x_{ij}.
$$
On each axis, $m-1$ requests separating adjacent thresholds recover every choice on that axis. Start each request from the same packet. Each full reply has at most $m^d$ possibilities. The packet and all reply strings padded to length $k$ with a fixed reply determine every address and output. Counting the $m^{dn}$ inputs yields
$$
 S_d(n,k)\ge d\big(n-dk(m-1)\big)\log_2 m.
$$
A single axis with two thresholds also gives $n-k$, enough for bounded $w$. For $w\to\infty$ take $m=1+\lfloor w/(d\log_2 w)\rfloor$ to get at least $(d-o(1))n\log_2 w$. This completes (5), with no matching leading constant asserted for $d\ge2$.

## Use and checks

For $d+1$ endpoints and gradient width $D$, forming the affine bank takes $d+1$ endpoint contractions per candidate, $O(n(d+1)D)$ multiply-adds after preparing the endpoints. Pay all gradient acquisition work as well. A verifier can recompute a two-round sample's vertices, trits and all crossing counts, or recompute the global sign code. Trusting a packet after verification requires the same fixed rows. Returning all decisions by ID still costs $O(n)$ writes in a direct implementation. These reductions count opened rows, with no saving guaranteed in total work for the first request. A scalar numerical score without its coefficients is a separate interface.

The geometric ingredients are classical hyperplane arrangements, pulling triangulations, Helly's theorem, random sampling for cuttings, backward analysis and real-polynomial sign counting. The proofs above spell out the finite-advice model and the costs used here. A remaining question is whether the deterministic intermediate-round bound (3) can match (4) without an extra logarithmic factor.

Run the [exact replay](multi_cut.py) with Python 3.11 and its standard library.

~~~sh
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B multi_cut.py
~~~

The [expected output](multi_cut.txt) gives the table's integer checks and an example of the common-packet construction. The replay checks the triangulation bound on all 512 samples of a nine-row planar bank, including the deletion property above size five. It encodes a 65-bit packet with two sample IDs and recovers every decision with at most five probes on 83 representatives of the induced planar subdivision. The planar dictionary enumerates lines via projection orders. Orders can change only when two vertex projections tie. The script includes those normal rays and interior normals between successive rays, with thresholds on and between levels. It checks vertex, edge and chamber representatives after adding the chosen triangle boundaries.

The replay also builds the three-dimensional triangulations on every sample of size at least nine in two eleven-row banks. For each simplex of a larger sample it finds nine rows preserving that simplex under every intermediate deletion. These small checks illustrate the constructions. The general bounds rely on the written arguments.
