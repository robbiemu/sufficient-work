# An exact direction diagnostic when the pool mean cannot move freely

The [quartic test](direction-general.md) is a quick sufficient check. A negative result can reflect its allowance for an arbitrary common center, even if no gradient in the class would be unsafe. Here is a necessary **and** sufficient test without a free-center assumption. It permits a nonzero validation body, lower as well as upper bounds on individual lengths, and arbitrary head vectors. Three body coordinates suffice to detect **any** failure in dimension three or higher. For repeated score types there is a polynomial procedure at fixed type count and fixed affine head dimension. The exponent can be large.

The final section gives a one-parameter family where changing only the unselected rows reverses the answer at a fixed quality threshold. It also gives the exact answer using two bounds and no candidate side reads.

## Observation and decision

Use $N$ examples, $0<k<N$, $c=k/N$, and ascending ID for ties. The head gradients $H_i$ are known, $n_i=\|H_i\|^2>0$, and the validation gradient is $(q,v)$ with $q\ne0$. The candidate body $b_i$ is unknown in the closed shell $L_i\le\|b_i\|\le U_i$, with $0\le L_i\le U_i<\infty$. Any tuple of shells is allowed at the same fixed query, in disjoint head and body coordinates. A known $v$ enters only through its length $E$. For uncertain validation length, include a scalar $E$ in its permitted set, requiring the same product of shells at each such length for a converse. Any correlations restricting these possibilities preserve the guarantee.

Put $a_i=q^\top H_i$. Let $S$ contain the first $k$ by decreasing $a_i/\sqrt{n_i}$ and $F$ the first $k$ by decreasing
$$
 (a_i+v^\top b_i)/\sqrt{n_i+\|b_i\|^2}.
$$
Query normalizers can be omitted. For a set $D$, put
$$
 X(D)=\sum_i(\mathbf1_{i\in D}-c)(H_i,b_i).
$$
Guarantee that $x=X(S)$ and $y=X(F)$ are nonzero and $x^\top y\ge\rho\|x\|\|y\|$, where $0<\rho<1$. This uses the full gradients of the selected data and the exact pool mean. There is no requirement that the head part of either update be nonzero.

## The exact test

Search for one failure. Enumerate $F$ of size $k$ and an ID boundary $j$ from $0$ to $N$ (IDs are $1,\ldots,N$). Choose a real threshold $t$ and a common $\sigma>0$. For each row require the indicated inequality on its full score, in the convention above.

| Row | ID at most $j$ | Larger ID |
|---|---:|---:|
| Winner | $\ge t$ | $\ge t+\sigma$ |
| Loser | $\le t-\sigma$ | $\le t$ |

These constraints give exactly the prioritized sets. Take $t$ equal to the last winning score and $j$ its ID, then use the smallest positive required gap or any positive slack if none is required. Conversely a tie across the cut can only favor the winner. This treatment of strict comparisons permits closed row tests without relaxing a tie.

Choose an axis along $v$, arbitrary if $E=0$. Write each $b_i$ as an axial scalar $z_i$ and a perpendicular vector of length $w_i\ge0$. Require the shell using $z_i^2+w_i^2$ and the score using numerator $a_i+Ez_i$. For each of the four classes $G$ of joint membership in $S,F$, calculate
$$
 Z_G=\sum_{i\in G}z_i,\qquad W_G=\sum_{i\in G} w_i,\qquad
 l_G=\max\left(0,\max_{i\in G}(2w_i-W_G)\right).
$$
Empty classes contribute zero. Introduce **one planar vector** $u_G$ per class with $l_G\le\|u_G\|\le W_G$. Use $(Z_G,u_G)$ as the sum of bodies in that class. Form the two updates by the indicated class coefficients. Report a failure if there is any choice for which
$$
 \|x\|^2\|y\|^2=0,\quad\text{or}\quad x^\top y<0,\quad\text{or}\quad
 (x^\top y)^2<\rho^2\|x\|^2\|y\|^2 .
$$

All constraints are real algebraic at algebraic input, with a positive variable for each needed square root and sums of squares for lengths. Existence decides failure, with a witness. In dimension one set $w_i=0$. In dimension two choose the individual perpendicular signs and actually sum the signed lengths instead of using the planar interval. The following proof covers every larger dimension.

### Why a plane suffices perpendicular to the query

Lengths $w_i$ in a plane can produce precisely the entire interval $[l_G,W_G]$ of resultant lengths in any orientation. Starting from an interval $[l,W]$ and adding a new length $w$ gives minimum $\max(0,l-w,w-W)$, maximum $W+w$ and everything between by continuity in the old length and the angle. Induction proves the interval formula. Higher dimensions obey the same triangle inequalities. Hence a failure produced by the test is real.

For the converse take any actual failure. Keep the axial data, all perpendicular lengths and the four class resultant **lengths** fixed. Vary the Gram matrix $K$ of the four perpendicular sums among positive semidefinite matrices with that diagonal. Each of $A=\|x\|^2$, $B=\|y\|^2$ and $C=x^\top y$ is affine in $K$ and $A,B\ge0$. If either squared norm vanishes, preserve that equality. Otherwise preserve $B=\lambda A$ for the original positive ratio $\lambda=B/A$. In the latter case failure means $C-\rho\sqrt\lambda\, A<0$.

Whenever $K$ has rank $r\ge3$, write $K=PP^\top$ with $r$ independent columns. A symmetric $r$ by $r$ matrix has at least six free entries. The four diagonal constraints and the one further equality thus leave a nonzero symmetric $H$ for which $P H P^\top$ preserves all five to first order, hence exactly along a line. This $H$ is indefinite. Its quadratic form vanishes on all rows of $P$, which span, so a semidefinite $H$ would have to be zero. Move from $I$ to a singular endpoint of $I+sH$ within the positive semidefinite interval, picking a side on which the failure functional does not increase when applicable. This preserves failure, also if a norm becomes zero. The new Gram matrix $P(I+sH)P^\top$ has smaller rank. Iterate to rank at most two. The planar interval construction now realizes all four sums independently. This proves the claim without increasing a strict gap or taking a closure at a tie.

Consequently the robust decision is identical in every body dimension at least three for this information model. In a known high-dimensional validation gradient one may rotate the constructed axis back to $v$ while embedding the perpendicular plane isometrically.

## Pooling repeated score types

A type is $(a_i,n_i,L_i,U_i)$. Within a type split by membership in $S$, side of $j$, and membership in $F$. Keep even the losing blocks. Each block now has identical shell and score constraints. For a block of $b\ge2$ rows, its possible body sums in three dimensions have the following description.

* Choose the average axial coordinate $z$. Require that a **single** row at that coordinate can have perpendicular length $w$ satisfying its score and shell constraints.
* Allow **any** perpendicular sum of length at most $bw$, and axial sum $bz$. For a singleton require length exactly $w$.

To see why this is exact, negate $a,z$ and the threshold for a losing upper bound. A generic lower constraint is
$$
 a+Ez\ \ge\ T\sqrt{n+z^2+w^2}.
$$
For $T\ge0$ the admissible axial interval is $|z|\le U$ and
$$
 a+Ez\ \ge\ T\sqrt{n+\max(L^2,z^2)} .
$$
The right side is convex as a maximum of a constant and a convex function. On this interval the largest possible perpendicular length $g(z)$ is concave. Indeed, temporarily omit the lower radius. The ball and the displayed lower score region in $(z,w)$ are convex, so taking convex combinations of feasible top points proves concavity. At every admissible $z$ the top point also respects the lower radius. For $T<0$, taking total length $U$ is best for the score constraint. The axial interval is the ball projection intersected with $a+Ez\ge T\sqrt{n+U^2}$, and $g(z)=\sqrt{U^2-z^2}$ is concave. Restoring the sign for losers preserves concavity.

Thus any $b$ feasible rows have average axial coordinate in the interval with summed perpendicular length at most $b g(z)$ by concavity. Conversely $b$ equal axial coordinates and equal perpendicular lengths $g(z)$ can realize the whole disk by the interval proof. This also handles a zero radius, an active inner shell and an exact score tie. Singleton disks in place of circles would be unsound.

### Number of checks

Let $h$ be the number of types and $d$ the affine dimension of the visible heads. For each $j$, use at most $4h$ blocks before deciding $F$. Enumerate winner counts in these blocks, at most $(N+1)^{4h}$ choices. For each choice the body test is the same for all subsets meeting these counts. The head part of $x$ is fixed. Only the head part of $y$ varies, through the sum of winning heads.

It suffices to test the vertices of the convex hull of those sums. For fixed feasible bodies at the block level, $x$ is fixed and $y$ varies affinely. The condition $x^\top y\ge\rho\|x\|\|y\|$ is convex as a condition on $y$ by the triangle inequality. If every vertex passes, $x\ne0$ and all the left sides are strictly positive, so no combination gives zero. The body sums can be reassigned by permuting rows inside each original block. This is why it is essential to split by head membership **and** priority side first.

Each exposed sum selects the required count of largest projections in every block under the same linear functional. A vertex of a finite hull is exposed by strict separation from the other distinct sums. Perturb to avoid ties of distinct heads. Using $D\le d$ independent coordinates of within-block differences, the [signed-basis enumeration](direction-general.md#how-to-avoid-enumerating-the-possible-sets) needs at most $2^D\binom{\binom N2}D$ linear systems, or one order for $D=0$. In detail, scale a strict order to have gaps at least one between distinct projected rows. If the tight difference vectors fail to span, move orthogonally to them until a new one becomes tight, in a direction with a nonzero projection on a remaining difference. Repeat until the tight vectors span. Their signed equations appear in the list. Testing extra realizable sets is harmless.

With rational data, each resulting failure test needs only $O(h+1)$ variables of bounded degree by using block averages and their planar sums. The head products can be computed beforehand. At fixed $h,d$, inputs of polynomial bit length and fixed query length or a rational interval, this is polynomial in the panel and input size by fixed-variable real sign tests ([Basu, §§2.2–2.3](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf)). This claim is for dimensions at least three. The type count itself can grow as $N$, and the polynomial can be forbidding even when it does not. In all regimes charge the head forward, validation data and bounds, reads for type construction, all proposed sets and comparisons, and the exact full scorer on abstention. A universal sign check over these tests is a condition to check before acting. It need not save time on a real checkpoint.

## Exact effect of an unselected group

Use the [binary logistic adapter](direction-general.md#a-sharp-family-with-no-candidate-side-reads) with $4m$ candidates, $k=m$, any positive body dimension, and the same query. In scaled coordinates the heads, in priority order, are
$$
 A=(1,0,3),\quad B=(1,0,-3),\quad C=(1,-24,0)
$$
with counts $m,m,2m$, query $q=(3,1,1/18)$, $E=1/3$, and independent body balls of radii $1,10,R$ respectively, $0\le R\le2$. The head selects all A. The least A score is $T=17/(6\sqrt{11})>E$ and all C scores are negative. An entering B must strictly beat an A, so
$$
 (17/6+\|b_B\|/3)/\sqrt{10+\|b_B\|^2}>T,
 \qquad \|b_B\|<17/5.
$$
The positive root is $17/5$ and the inequality holds from zero up to the root. Every $m$-subset of A and B is possible by giving winners zero, unwanted A body $-e$ and unwanted B body $-10e$, for validation unit axis $e$. These possibilities do not depend on $R$.

Put $s=\min(R,6/5)$, $u=8/5+s/2$ and $w=14/5-s/2$. The exact infimal centered cosine over all bodies, including all sets and priority ties, is
$$
 \boxed{\displaystyle
 \gamma(R)=\frac{135-u w}{\sqrt{(153+u^2)(153+w^2)}}.}                 \tag{1}
$$
Every finite completion is strictly above it. At $R=0$ this is about $0.8251465$. At $R\ge6/5$ it is $1627/1973$, about $0.8246325$. Thus at $0.825$ the desired answer switches even though all individual selection possibilities and exchange bounds are the same. At $0.80$ the test passes for all these radii. The family changes a boundary, not the prespecified live quality target.

### All B selected, $R\le6/5$

Divide both updates by $m$. Their heads are $p=(0,12,3)$ and $r=(0,12,-3)$. Let $a,b,d$ be the average bodies of A, B and C. Their bounds are $1,17/5,R$, with the B bound strict. The two body updates and their center are
$$
 x_b=(3a-b-2d)/4,\quad y_b=(3b-a-2d)/4,\qquad o=(a+b-2d)/4 .
$$
Write $\Delta=b-a$, $\delta=\|\Delta\|<22/5$, $D=\max(0,\delta-2-2R)/4$. Projecting $4o=2a+\Delta-2d$ on $\Delta$ gives $\|o\|\ge D$ and $|o^\top\Delta|\ge\delta D$, including $\delta=0$. The cosine is
$$
 \frac{135+\|o\|^2-\delta^2/4}
 {\sqrt{(153+\|o\|^2+\delta^2/4)^2-(o^\top\Delta)^2}} .
$$
Replacing the absolute dot product by its lower bound decreases or leaves the ratio. Then the expression is increasing in $\|o\|^2$. Indeed the derivative has sign
$$
 (18+\delta^2/2)(153+\|o\|^2+\delta^2/4)-\delta^2D^2>0
$$
since $D\le3/5$. Substitute $D^2$ for the squared center length. Up to $\delta=2+2R$ the bound is $(135-\delta^2/4)/(153+\delta^2/4)$, strictly decreasing. Above this value the bound has the form (1) with $u=(\delta+2+2R)/4$, $w=(3\delta-2-2R)/4$. Both are positive and increasing, so this too strictly decreases. The limit at $22/5$ is (1). On $0\le R\le6/5$ it is largest at $R=0$ by the same derivative argument with $(o^\top\Delta)^2=\delta^2\|o\|^2$ varying as well, which adds a positive term. In particular $\gamma(R)<826/1000$.

### Partial exchanges, $R\le6/5$

Let $h$ be the fraction of A replaced. At $h=0$ the cosine is one. Otherwise use $a,b$ for the averages of departing and entering rows, and $a',b'$ for those staying in A and out of B. When $h<1$ write the actual gradients as
$$
 x=h x_1+(1-h)z,\qquad y=h y_1+(1-h)z,
$$
where $x_1,y_1$ are as for the full exchange using $a,b,d$ and
$z=(p,(3a'-b'-2d)/4)$. The proof for $x_1,y_1$ needed only their length bounds. Use $\rho=\gamma(R)$. Both endpoint margins are positive. In the lower bound for $x^\top y-\rho\|x\|\|y\|$ obtained by expanding the dot product and bounding both norms by the triangle inequality, the remaining coefficient of $h(1-h)$ is
$$
 z^\top(x_1+y_1)-\rho\|z\|(\|x_1\|+\|y_1\|)
 \ \ge\ 288-3.85\cdot3.4-0.826\cdot13\cdot25.4>0 .
$$
Indeed the body bounds for $z,x_1,y_1$ are $3.85,2.2,3.4$, with $3.4$ also bounding the sum of the last two body vectors by their center formula. Thus $\|z\|<13$, $\|x_1\|<12.57$, $\|y_1\|<12.83$. This proves strictness even for a single swap.

### Larger radii and sharpness

For $R\ge6/5$ put $\rho=1627/1973$. The head difference has length $6h$, and the body difference has length $d_b\le(22/5)h$, strictly for $h>0$. The average squared norm $J$ is at least $153-18h+18h^2+d_b^2/4$ from the heads and the body difference. Thus
$$
 x^\top y-\rho\|x\|\|y\|\ \ge\
 (1-\rho)J-(36h^2+d_b^2)/2 .
$$
After substituting the lower bound on $J$, the worst bound uses $d_b=(22/5)h$. This gives a concave quadratic in $h$, positive at zero and zero at one. The strict body inequality proves positive margin also at one.

For every $R$ give A the body $-e$, B the body $\lambda e$ with $\lambda$ increasing to $17/5$ from below, and C the body $s e$. All B win, and the centered body components tend to $-u e,w e$. At equality A wins the tie. This proves sharpness and the endpoint statement.

The condition checks only the visible pattern, validation and certified radii, followed by a constant number of scalar comparisons (square (1) after checking signs). This takes $O(N)$ at fixed visible size and no candidate side reads if the norm limits come from construction. The user must pay for any input scan establishing those limits. The [individual flip argument](direction-general.md#what-the-information-saves) still forces $2m$ candidate reads on a panel for exact selection. Computing a gradient or an update can require further reads even after certifying its direction. Repeated frozen head features and unread adapter features motivate this information model. No claim is made about its prevalence in the Qwen workload.

## Check

Run `python3.11 -B direction_shells.py` here and compare [the transcript](direction_shells.txt). The rational checks cover score slices of both signs, priority, a singleton hole, the four-class rank reduction, the family bounds and a threshold crossing. The proof handles arbitrary real completions. The practical question that follows is whether one can certify a small conservative type list on a real adapter while charging for its construction.
