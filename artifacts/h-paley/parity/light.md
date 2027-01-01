# Short cycles with a prescribed earlier configuration at each deletion

Let a simple bipartite graph have $n$ vertices labelled in one frame, injectively on each side. The endpoints of every edge have distinct labels. Fix a total order on the edges and a separated set $S_e$ of bounded size for each edge $e$, containing its two labels. These sets need not agree. All labels exclude any fixed anchors that are handled separately. Call a cycle successful if for its first edge $e$ it adds distinct new labels outside $S_e$ and their union with $S_e$ is separated.

Assume failure is witnessed by one of a bounded collection of relations involving at most eight distinct positions in the configuration. With the other positions of that relation fixed, at most a bounded number of labels at each position give a failure. These fixed bounds are allowed to depend on the fixed limit for $|S_e|$. A relation involving eight new labels depends on those alone, independently of the root edge. For the whole $j$ test these requirements follow from the pole count on the chosen positions, and one includes equality of two labels as a separate relation. The tests give a constant $B$ bounding the number of choices that fail to extend any separated set of size at most $\max_e |S_e|+8$, including repeats.

For $h=3,4$, if the number of edges exceeds $C n^{1+1/h}$, then there is a successful cycle of a length in the indicated set.

| $h$ | Lengths |
|---|---|
| 3 | $8,10$ |
| 4 | $8,22$ |

If eight-variable relations among new labels can depend additionally on the root edge, use $8,12$ or $8,26$ respectively. All constants here may depend on the local bounds. No algorithm for finding the cycle is needed.

### Many two-step paths with the same endpoints

First, on any simple graph with distinct vertex labels, no successful four-cycle implies $O(n^{3/2})$ edges. Indeed restrict to a subgraph of minimum degree $d$ at least the original edges per vertex by deleting vertices of lower degree. For random walk $P$ there, fix a first oriented edge $x\to y$. While completing a four-walk, either of its next two steps has probability at most $B/d$ of being the first bad extension of $S_e$. The final transition to $x$ has probability at most $1/d$. Sum the resulting bound $2B/d^2$ with weights $P(x,y)$ over oriented edges and four choices of rotation. The result must cover $\mathrm{tr}(P^4)\ge1$, by reversibility and the eigenvalue one. This proves the assertion. The same argument works for earlier sets of size increased by one, with $B$ as chosen above.

Suppose henceforth that the original graph has no successful eight-cycle. Call a two-step path $a,v,b$ eligible if $a\ne b$ and its third label extends the earlier set belonging to the first of its two edges, without a repeat. This definition is independent of direction. Fix an integer $K>B$. On each side put an auxiliary edge $ab$ when at least $K$ different middle vertices give eligible paths between $a,b$.

The auxiliary graph has $O(|U|^{3/2})$ edges on every vertex subset $U$. To see this, remove original edges in the prescribed order. Order auxiliary edges by the instant their number of surviving eligible paths drops from $K$ to $K-1$, breaking ties arbitrarily. The loss is of one path because $ab$ is fixed. For the auxiliary edge use the earlier set of that lost path's first edge, enlarged by the remaining endpoint label of the path. It is separated by eligibility. A successful auxiliary four-cycle would lift to a successful original eight-cycle. Start with its critical path. At that instant, just before the loss, every other auxiliary edge in the four-cycle still has at least $K$ eligible paths. Choose their middle vertices one by one, avoiding the at most $B$ bad options at each step. The critical original edge is first on the resulting cycle, since all the others survived until that instant. The four-cycle assertion applies on $U$.

At a vertex $v$ forbid ordered neighbor pairs $(a,b)$ if $a=b$, if the two-step path is ineligible, or if $ab$ is an auxiliary edge. For any $U\subseteq N(v)$ at most $C_0 |U|^{3/2}$ ordered pairs in $U^2$ are forbidden. Indeed for the ineligible pairs each first edge incident with $v$ excludes at most $B$ choices for the other neighbor. Call a walk light when it avoids every forbidden turn. There are fewer than $K$ light two-step paths between any two vertices.

### A subgraph and transition estimates

Put $\alpha=1/h$. Maximize $e(S)/|S|^{1+\alpha}$ over nonempty vertex sets, writing $s=|S|$, $M=e(S)$. The vertices of induced degree above $CM/s$ number at most $2s/C$ and meet fewer than half the edges for a large absolute $C$. Otherwise taking those vertices and a uniform sample of $\lceil s/C\rceil$ more spans in expectation at least $M/(2C)$ edges, while maximality bounds this by $(4/C)^{1+\alpha}M$. We have $s\ge C$ when the initial edge constant is sufficiently large. Discard the high vertices and then repeatedly vertices of current degree below $M/(4s)$. More than $M/4$ edges remain. In this subgraph the vertex count $N$ is comparable to $s$ and every degree is comparable to the minimum degree $d\asymp M/s$. Write $\beta=d/N^\alpha$. It is as large a constant as needed by increasing the initial edge constant.

Write $P$ for simple random walk here, $\pi$ for its stationary distribution and $L_g(x,y)$ for the transition weight of light walks of length $g$ from $x$ to $y$. Lightness is invariant under reversal. Thus $L_g$ is reversible, each $\pi(x)\asymp1/N$, and
$$
  L_{a+b}\le L_a L_b,\quad
  \max_{x,y} L_1(x,y)\le 1/d,\quad
  \max_{x,y} L_g(x,y)\le K/d^2\quad(g\ge2).
$$
The last bound uses the last two steps. All row and column sums are bounded by constants. For $h=3$ these are the only transition estimates needed.

For $h=4$ put $\rho=1-\alpha=3/4$. For subsets of stationary masses $a\le b$ one has
$$
       \langle 1_A,P1_D\rangle_\pi
                \lesssim \min(a,a^\alpha b),\qquad
       a=\pi(A),\ b=\pi(D).
$$
Indeed if $|A|\le |D|$, sample $|A|$ vertices from $D$ and apply maximality to the union with $A$. Its induced edges count all sampled directed edges from $A$ up to a factor two. Thus the directed edge count is $O(M (|A|/s)^\alpha |D|/s)$. If $|A|>|D|$ the two cardinalities are comparable, and the union directly gives the bound.

For $f=P1_A$, the set $T=\{f>C'a^\alpha\}$ has mass smaller than $a$ by that estimate for large $C'$. Thus $\int_T f^2\,d\pi\le\int_T f\,d\pi\lesssim a^{1+\alpha}$ and off $T$ the same bound follows from $\int f\,d\pi=a$. It follows that $\|P1_A\|_2\lesssim a^{1-\rho/2}$. For $F\ge0$ with $\int F\,d\pi\le1$, layer cake gives
$$
 \|PF\|_2\lesssim
   \int_0^\infty\min(1/z,\|F\|_2^2/z^2)^{1-\rho/2}\,dz
       \lesssim\|F\|_2^\rho
$$
by splitting at $\|F\|_2^2$. The densities $L_g(x,\cdot)/\pi(\cdot)$ evolve under domination by $P$, by reversibility. At $g=2$ the squared norm is $O(N/d^2)$. Hence for $g\ge2$
$$
 \sup_x\sum_y L_g(x,y)^2\lesssim
 N^{-1}(N/d^2)^{\rho^{g-2}}\le N^{-k(g)},\qquad
 k(g)=1-\tfrac12(3/4)^{g-2}.
$$
Here and below implicit constants absorb $K$ and the fixed lengths. The same bound holds for columns. At $g=1$ the bound is $O(1/d)=O(\beta^{-1}N^{-1/4})$. In particular for $g\ge9$, splitting at $4$ and applying Cauchy–Schwarz gives $\sup L_g\lesssim N^{-(k(4)+k(5))/2}\le N^{-3/4}$.

### Closing two light paths

Let $t=10$ or $22$ as appropriate and $j=t/2$. The sum of transition products over closed $t$-walks light at every turn, including the closing turn, is bounded below by a positive constant. To prove this start in stationarity. At any one internal turn the two neighboring vertices are independent uniform neighbors conditional on the middle vertex. The forbidden pair bound gives probability $O(d^{-1/2})$ of failure. Thus $\sum_{x,z}\pi(x)L_j(x,z)\ge1-O_j(d^{-1/2})$. Retain pairs with $L_j(x,z)\ge 1/(4N)$, losing at most $1/4$ in stationary mass. By Cauchy–Schwarz and comparable stationary probabilities,
$$
      \sum_{\rm retained} L_j(x,z)L_j(z,x)\gtrsim1.
$$

For a retained pair concatenate two independent light paths from $x$ to $z$, reversing the second. Given the endpoints, each first-neighbor atom is at most
$$
  \frac{d^{-1}\sup L_{j-1}}{L_j(x,z)}\lesssim\beta^{-1}.
$$
For $h=3$ this uses $K/d^2$, for $h=4$ it uses $j-1\ge9$. Reversal gives the same for last neighbors. For any probability measure on $N(v)$ of maximum atom $p$, two independent samples make a forbidden pair with probability $O(\sqrt p)$. Indeed include each neighbor independently with probability its mass divided by $p$. The random size $X$ has mean $1/p$ and second moment at most $2/p^2$. The off-diagonal probability is at most $C_0p^2\mathbf E X^{3/2}=O(\sqrt p)$ by the forbidden pair bound. The diagonal contributes at most $p$. Both closing turns therefore succeed with probability at least $1-O(\beta^{-1/2})$. This proves the asserted lower bound.

### Bounding all failures on the closed walks

Rotate a failing walk to a first edge $e=x\to y$. Besides the fixed endpoints, any failure involving at most seven internal positions has a bounded-choice witness on $1$ through $7$ of them. No zero-position test is needed because $S_e$ is separated. Fix such a witness, sum out the unused positions on the length $t-1$ walk back from $y$ to $x$, and ignore lightness across the resulting cuts. This leaves a product of kernels $L_{g_i}$ summed over the witness relation. There are between two and eight positive gaps, summing to $t-1$.

A failure involving eight internal positions uses a relation independent of $e$. Drop the first-edge requirement entirely, sum cyclically over those eight positions and use their eight cyclic gaps summing to $t$. In the estimates below this gives an additional factor $N$ from an unrestricted initial vertex. For the rooted estimates the same factor arises upon summing with edge weights $P(x,y)$. There are boundedly many choices of relation, positions and rotations.

Whenever a gap and a neighboring gap are chosen, bound their two kernels by their suprema. Their shared position has boundedly many options given all the other witness positions. Sum the remaining open paths from the fixed ends, using reversal if necessary. In the cyclic case this is one unrooted open path. This covers even a single internal position, when the remaining paths are empty.

For $h=3$ some gap has length at least two. The product of the two suprema is $O(K/d^3)$, giving total failure weight $O(\beta^{-3})$.

For $h=4$ two adjacent gaps of lengths at least two give $O(K^2/d^4)$, and a gap of length at least nine gives $O(N^{-3/4}/d)$ with any neighbor. Otherwise call a gap of length at least two large. Large gaps have length at most eight and are isolated by unit gaps. With at most three gaps the total length would be at most $17$.

Take any two large gaps of lengths $a,b$. Each can be paired with a neighboring unit gap with the two pairs disjoint. This holds for a path of at least four gaps as well as cyclic gaps. Apply Cauchy–Schwarz over the witness relation. In the first squared factor omit both transitions of the first pair, square both of the second pair, and leave all others once. The vertex between the omitted gaps has boundedly many options. Summing the remaining open paths costs at most $O(N^{-k(b)}/d)$ by the squared row and column estimates, with the extra factor $N$ in the cyclic case. Exchange the pairs for the second squared factor. The resulting bound before that extra factor is
$$
              O\big(N^{-(k(a)+k(b))/2}/d\big).
$$
It suffices to have $k(a)+k(b)\ge3/2$.

If no such pair exists, there are at most four large gaps. When the largest is at most four, the total is at most $8+4\cdot3=20$. When the largest is five or six, all others are at most three since $k(5)+k(4)>3/2$. The total is at most $8+5+3\cdot2=19$. When the largest is seven or eight, all others are at most two since $k(7)+k(3)>3/2$. The total is at most $8+7+3=18$. Each contradicts the required total of at least $21$. All failure weights together are therefore $O(\beta^{-1})$, contradicting the lower bound for large $\beta$.

If necessary one may keep every witness rooted, fixing the test of the first original edge throughout the auxiliary extension, and use $t=12,26$ respectively. At most nine gaps then sum to $11$ or $25$. For $h=3$ some gap again has length at least two. For $h=4$ there are at most five large gaps and the same three cases bound the totals by $24,22,20$. The seam argument is unchanged.

### Why the generic lengths cannot go down to six or eight

In the incidence graph of a projective plane, the degree has order $\sqrt n$ and there are no four-cycles. Declare every six-cycle and eight-cycle forbidden. For each cyclic relation, all positions but one determine that one from its two known neighbors, so the bounded-choice condition holds. This is an obstruction for abstract bounded-choice tests, not specifically for $j$.
