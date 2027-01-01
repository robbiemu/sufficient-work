# Signing from bounded products by minimizing a smooth maximum

Here is a deterministic bound for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) without a loose selector, a supplied circuit or any condition on the singular values of submatrices. It uses a count assumption on the initial promise. Computation between probes is unrestricted.

Let $A$ be an unknown raw order-$d$ sign Hadamard in a known nonempty family. Use $1\le m\le\mathrm{polylog}(2d)$ real inputs, with $u_i$ the normalized inputs or zero. Write
$$
 T_{(i,p),j}=A_{pj}u_{ij},\qquad
 \lambda=\sqrt{2\ln(4md)},\qquad \max_{ij}|u_{ij}|\le K/\sqrt d
$$
for a known $1\le K\le\mathrm{polylog}(2d)$. This includes one flat input. Suppose the log number $E$ of different systems $T$ up to signed permutations of the tests is at most $d^{1+o(1)}$. This counts whole systems, with no bound on a catalogue of individual rows. A stronger sufficient hypothesis is zero-error randomized identification of the supplied table in worst-case expectation $q=d^{1+o(1)}$ probes. Indeed, averaging over uniform tables, some tape identifies at least half of them within $\lceil 2q\rceil$ probes by Markov. The number identified on that tape is at most $2^{\lceil 2q\rceil}$.

**Result.** Deterministic selection of $s\in\{\pm1\}^d$ with $\|Ts\|_\infty\le\lambda$ takes at most
$$
                        d^{9/19+o(1)}
$$
adaptive products through $A$ or $A^\top$ on polynomially bounded integer vectors. There are no other matrix reads. If such products each have deterministic scalar depth $d^{1+o(1)}$ including setup, the total depth is at most $d^{28/19+o(1)}$. Any reads to establish the initial promise are extra. The transfer itself works for sign tables without orthogonality.

For comparison, a log count of $d^{1+o(1)}$ for the labelled Hadamards gives the general [identification bound](templates.md#consequences-for-the-mask-and-the-number-of-templates) $d^{3/2+o(1)}$ without products. The new exponent saves $1/38$ at this scale given the product hypothesis. This compares two upper bounds. It does not separate the actual depths. Neither hypothesis has been established here for arbitrary supplied Hadamards, and even the conditional bound misses the near-linear HS target.

## Plan and earlier methods

As in [the fractional approach](fractional.md#a-nearby-point-in-both-boxes), a short list contains a sign vector close to a good fractional point for each possible system. We use a smooth maximum to find such a point. [Dyadic rounding](clip.md#fast-rounding-from-a-loose-selector) then calls the same procedure recursively, reducing the required accuracy or the number of positions. The last calls use ordinary products of disjoint groups. Each new call may follow its own product trees.

The optimization argument uses Nesterov's estimate sequences, accelerated proximal steps in the style of Monteiro and Svaiter, and the idea of accelerating local minimization on balls as in Carmon et al., *Acceleration with a Ball Optimization Oracle*. We give the estimates needed here below. A key cost in this application is solving a **constrained** quadratic with an unknown positive matrix of small trace. A failed curvature test supplies a rank-one correction. All earlier lower models can be improved with that correction, so the acceleration need not restart on failure.

## The optimization bound used by the selector

Consider a known closed convex domain $C$ contained in a ball of radius $R\ge1$ about a known $x_0\in C$, where $R\le d$ and every point has norm at most $d^3$. We only need intersections of a box and balls. For unknown rows $a_i$ of norm at most one, at most $2md$ of them, put
$$
              f(x)=\ln\sum_i\exp(a_i^\top x).
$$
We can attain $\min_C f+1$ or better using
$$
             O\big(R^{8/9}\mathrm{polylog}(2d)\big)                  \tag{1}
$$
gradient and Hessian-vector evaluations. The particular precision and access requirements are specified in the proof. Minimizing a **known** strongly convex quadratic over a known domain is free here. No operation on a hidden matrix is included in that convention.

### A quadratic of small trace

First consider
$$
       Q(x)=b^\top x+\tfrac12 x^\top(B+\tau I)x,\qquad
       0\preceq B,\quad \operatorname{tr}B\le2,\quad
       d^{-1}\le\tau\le32.
$$
The vector $b$ is known and of norm at most $d^{10}$. Assume exact applications of $B$ to vectors rounded to a fixed inverse-polynomial grid. On a nonempty known closed convex subset of $C$, an additive $d^{-100}$ solve takes $O((1+\tau^{-1/3})\ln(2d))$ such applications.

Set $r=\tau^{1/3}$ and maintain a known $0\preceq K_0\preceq B$, initially zero. At any queried grid point $y$ the model
$$
  l(x;y)=Q(y)+\nabla Q(y)^\top(x-y)
                       +\tfrac12(x-y)^\top(K_0+\tau I)(x-y)
$$
is a global lower bound. Each use of a new $y$ needs one product. Write $W=B-K_0$.

Start a phase from a feasible $c$, with $x=c$, $A_0=0$. Within this proof use $A_0$ for a running weight, unrelated to the table. Keep
$$
          \Psi(u)=\tfrac12\|u-c\|^2+\sum_j a_j l(u;y_j),
          \qquad A_0=\sum_j a_j
$$
over accepted steps, using the **current** $K_0$ in all terms. Here the $a_j$ are positive scalar weights. Minimize $\Psi$ on the domain to get $v$. Take $a>0$ solving $ra^2=A_0+a=A_1$. Round $t=(A_0 x+a v)/A_1$ to a grid point $y$ within Euclidean error $d^{-300}$. Let $v'$ minimize $\Psi+a l(\cdot;y)$ and put $x'=(A_0 x+a v')/A_1$. Round $x'-y$ to a vector $w$ within $d^{-300}$ too.

If $w^\top Ww>r\|w\|^2$, put $g=Ww$ and update
$$
                 K_0\ \longleftarrow\ K_0+gg^\top/(w^\top g).
$$
Repeat the trial without changing the accepted history, $x$ or $A_0$. The residual stays positive semidefinite by Cauchy–Schwarz for $W$. The trace added is at least $w^\top Ww/\|w\|^2>r$, again by Cauchy–Schwarz. There are at most $2/r$ failures. The minimum of $\Psi$ can only rise because all its models increase, with their base values and gradients already known.

Otherwise accept $x'$, append the new term and set the running weight to $A_1$. In this case
$$
             Q(x')-l(x';y)\le \tfrac r2\|x'-t\|^2+d^{-200}
$$
by the rounding tolerances, $\|W\|_{\rm op}\le2$ and the domain bound. If $\min\Psi\ge A_0Q(x)-e$ before the trial, then
$$
\begin{aligned}
 \Psi(v')+a l(v';y)
 &\ge A_0 Q(x)-e+\tfrac12\|v'-v\|^2+a l(v';y)\\
 &\ge A_1 l(x';y)-e+\tfrac12\|v'-v\|^2\\
 &\ge A_1 Q(x')-e-A_1 d^{-200}.
\end{aligned}
$$
The first inequality uses strong convexity at a constrained minimizer, the second convexity of the model. The last uses $A_1r\|x'-t\|^2=\|v'-v\|^2$.

Each acceptance raises the square root of the weight by at least $1/(2\sqrt r)$, by subtracting the two square roots. After $N=\lceil 4\sqrt{r/\tau}\rceil$ acceptances the weight is at least $4/\tau$. Evaluate $\Psi$ at a true minimizer $x_*$ and use the lower models. With $e$ initially zero this gives
$$
 Q(x)-Q(x_*)\le\frac{\|c-x_*\|^2}{2A_0}+N d^{-200}
             \le\frac{Q(c)-Q(x_*)}{4}+N d^{-200}.
$$
Restarting phases from their returned points $O(\ln(2d))$ times proves the quadratic bound, since the initial gap is polynomially bounded. One may keep $K_0$ across phases.

### A proximal step on a ball

The gradient of $f$ is the mean of the rows at their exponential probabilities. Its Hessian is their covariance, with trace at most one. Moving by Euclidean distance at most one changes each probability by a factor between $e^{-2}$ and $e^2$. The same comparison holds for the two Hessians in positive semidefinite order. For each direction use the variance as the minimum mean squared deviation from a scalar.

Given $y\in C$ and $d^{-1}\le\tau\le32$, minimize
$$
              F_y(u)=f(u)+\tfrac{\tau}{2}\|u-y\|^2
              \quad\text{on }C\cap\{\|u-y\|\le1\}.                 \tag{2}
$$
Take a single positive semidefinite matrix $B$ of trace at most two approximating $\nabla^2 f(y)$ in operator norm to $d^{-150}$. Use this same matrix throughout (2). For $M=B+\tau I$ the Hessian of $F_y$ lies between $M/20$ and $20M$ on the ball for large $d$.

Start at $u=y$. Repeatedly minimize over the same domain the model
$$
          g^\top(v-u)+10(v-u)^\top M(v-u),
          \qquad \|g-\nabla F_y(u)\|\le d^{-150}.
$$
After division by 20 this is the preceding quadratic, with known linear term. To compute that term round $u$ as in the quadratic proof before applying $B$, incurring $O(d^{-300})$ vector error. The resulting model values, ignoring a common constant, have error below $d^{-140}$. Use the preceding solve and replace $u$ by its answer.

The quadratic upper bound on $F_y$ controls the next objective. To bound the chosen model from above, test the point a fraction $1/400$ of the way to a minimizer. The lower bound from $M/20$ then gives a gap contraction by $1-1/400$, up to $O(d^{-100})$ additive error. In detail, the exact model on an increment $t v$ toward that minimizer is at most
$$
       t(\min F_y-F_y(u))+(10t^2-t/40)v^\top Mv .
$$
Thus $O(\ln(2d))$ updates suffice for gap $d^{-70}$, hence distance at most $d^{-30}$ to the restricted minimizer by strong convexity. The cost is $O((1+\tau^{-1/3})\mathrm{polylog}(2d))$ evaluations.

### Choosing the radii and counting steps

Use running weight $A_0=0$ again, $x=x_0$, and
$$
     \Psi(u)=\tfrac12\|u-x_0\|^2+
       \sum_j a_j [f(q_j)+g_j^\top(u-q_j)],\qquad A_0=\sum_j a_j .
$$
Here $\|g_j-\nabla f(q_j)\|\le d^{-150}$ and the constant terms need never be evaluated. Minimize over $C$ to obtain $v$. For a trial $\tau\in[\tau_0,32]$, $\tau_0=R^{-2/3}$, choose $a>0$ with $\tau a^2=A_0+a=A_1$. Put $y=(A_0 x+a v)/A_1$ and let $q$ be the answer to (2).

Use $\tau_0$ if its measured distance $\|q-y\|$ is at most $2/3$. Otherwise find a $\tau$ with distance in $[1/3,2/3]$. At 32 the exact unrestricted minimizer on $C$ has displacement at most $2/32$, by comparison to $y$ and the unit Lipschitz bound. For the search, let $u_\tau$ minimize $F_y$ on $C$ without the extra ball. The exact restricted distance is $\min(1,\|u_\tau-y\|)$. Indeed an interior solution relative to the ball is a minimizer on $C$ by convexity.

Bisect between a high and a low measured distance until in the stated interval. No monotonicity is needed. The coefficient $a/A_1=2/(1+\sqrt{1+4A_0\tau})$ has derivative bounded in magnitude by $1/\tau_0$. For two parameters $\tau,\sigma$ with centers $y_\tau,y_\sigma$, the two first-order inequalities at the unrestricted minimizers, added using monotonicity of $\nabla f$, give
$$
 \|u_\tau-u_\sigma\|\le
        \|y_\tau-y_\sigma\|+2R|\tau-\sigma|/\tau_0 .
$$
Thus the exact restricted distance is Lipschitz with constant at most $6R/\tau_0$. Errors $d^{-30}$ still permit $O(\ln(2d))$ bisections. For the accepted step, the exact minimizer on the ball lies strictly inside it. Consequently for the chosen approximate gradient $g$ at $q$,
$$
          \langle g+\tau(q-y),z-q\rangle\ge-d^{-20}
                              \qquad(z\in C),                         \tag{3}
$$
by first-order optimality on $C$, the distance error and $\|\nabla^2 F_y\|\le33$.

Append this linear model, set $x'=q$ and advance the weight to $A_1$. Write $v'$ for the new minimizer of $\Psi$ and $z=(A_0 x+a v')/A_1$. Strong convexity of the old $\Psi$ supplies $\|v'-v\|^2/2$ beyond its old minimum. Combining the old $A_0 f(x)$ with the new linear model gives at least
$$
          A_1[f(q)+\langle g,z-q\rangle]-A_1 d^{-100}
$$
by convexity of $f$. By (3) the inner product is at least $\tau\langle q-y,q-z\rangle-d^{-20}$. Since $\tau A_1\|z-y\|^2=\|v'-v\|^2$, completing the square yields an additional $\tau A_1\|q-y\|^2/2$ in the lower estimate of the new minimum. Iterating and testing $\Psi$ at a minimizer of $f$ gives, with $A_j$ now denoting successive cumulative weights,
$$
 A_t(f(x_t)-\min_C f)+\tfrac12\sum_{j\le t} A_j\tau_j\|q_j-y_j\|^2
          \le R^2/2+3d^{-20}\sum_{j\le t} A_j .                      \tag{4}
$$

Stop at $A_t\ge4R^2$. Each square-root increment lies between $1/(2\sqrt{\tau_j})$ and $1/\sqrt{\tau_j}$, so even the crude bounds give $O(R)$ steps and final weight $O(R^2)$. The errors in (4) are negligible and the requested gap follows. Steps at $\tau_0$ number $O(R\sqrt{\tau_0})=O(R^{2/3})$. All other steps have displacement at least $1/3$, hence $\sum A_j\tau_j=O(R^2)$ over them. Also
$$
 \sum_j (A_j\tau_j)^{-1/2}=\sum_j a_j/A_j\le1+\ln(A_t/A_1)=O(\ln(2d)).
$$
Here $A_1$ in the ratio denotes the first accepted weight, at least $1/32$. Hölder bounds the number of other steps by $O(R^{2/3}\ln^{2/3}(2d))$ using the two sums. Each step, including bisection, costs $O(R^{2/9}\mathrm{polylog}(2d))$ by the local solve. This proves (1).

### Evaluating all the oracles with bounded integers

We use rows of the form $a_{ip\sigma}=\sigma A[p,:]\odot v_i$ on a given subset, with the vectors $v_i$ known and of norm at most one. Zero-pad the queries. For each gradient evaluation and each new fixed $B$, round $v_i$ and the evaluation point to denominator $d^{1000}$. All the row scores are then available exactly with $O(m)$ raw products on the integer numerators. Form the exponential probabilities with these scores and approximate by a nonnegative distribution on the same grid, for instance by rounding down and distributing the omitted units. This only uses known scalars.

The score errors are $O(d^{-995})$ from the norm bound on the evaluation point. A uniform score error $e$ changes each probability by a factor in $[\exp(-2e),\exp(2e)]$. Rounding the distribution costs at most $4md/d^{1000}$ in total variation in the $\ell_1$ convention. Thus the approximate mean and covariance using the rounded rows meet the stated $d^{-150}$ tolerances by the triangle inequality on first and second moments. The covariance is positive semidefinite of trace at most two. Use **this exact rational covariance** as $B$. Its mean is obtained by transpose products, summing with the known coefficient vectors and signs. For a grid argument compute all rounded row dot products, weight by the fixed probabilities, apply the transpose in the same way and subtract the mean outer product applied to the argument. This takes $O(m)$ products. Every denominator before clearing is a product of a constant number of polynomial denominators. The grid for quadratic queries can use $d^{1000}$ too. In particular no large denominator from an accumulated rank-one correction enters a raw product. Those corrections act on known data only.

The bounds concern decision trees. The known optimization, arithmetic with the accumulated models and comparisons can use unrestricted computation. Equivalently one can use algebraic data for the known quadratic solves, approximating the public scalings and probabilities to excess precision within the tolerances. Rounding to a grid needs only a nearby grid point, without exact tie decisions.

## From fractional points to a sharp sign mask

Set
$$
 L=\lceil\ln(64md)\rceil,\quad l=\lceil\log_2(64d^2)\rceil,\quad
 \rho=2^{-\lceil\sqrt L\rceil}.
$$
At a call on a nonempty subset $S$ of size $n$, ask for signs there with $\|T_{:,S}s\|_\infty\le b$. At the root $S=[d]$, $b=\lambda$. Write $h=b/(1000L)$. If $b\ge\sqrt n$, return any signs. We describe the large calls first, then check the recursion and the small calls. All estimates are for sufficiently large $d$.

### Finding one nearby point

For $n>d^{14/19}$, use
$$
       \mathcal K=\{x\in[-1,1]^S:\|T_{:,S}x\|_\infty\le b-4h\}.
$$
Fair signs lie in $\mathcal K$ with probability at least $0.4$ for each fixed table. At the root this follows from the tail $2md\exp(-(b-4h)^2/2)$ by the unit row norms. The estimate at later calls is checked below.

For fixed $T$, let $D(z)$ be the Hamming distance of a fair sign word $z$ to the nearest sign word in $\mathcal K$. Changing one bit changes $D$ by at most one. Revealing bits in order, the conditional mean increments are centered two-point variables with range at most one, so their conditional exponential moments are at most $\exp(t^2/8)$ by the cosh bound. This gives either tail $\exp(-2u^2/n)$ at distance $u$ from the mean. Since $\Pr(D=0)\ge0.4$, the mean is $O(\sqrt n)$. Therefore
$$
          \Pr[D>\rho^2 n/4]\le \exp(-c\rho^4 n)
$$
for some absolute $c>0$. Hamming distance at most $\rho^2 n/4$ gives Euclidean distance at most $\rho\sqrt n$. Some list of
$$
                   O(1+(E+1)/(\rho^4 n))                            \tag{5}
$$
words has a close word for every system, by independent sampling and a union bound. Test permutations and sign changes preserve the entire feasible set. Find a list by enumeration under the known promise before using any further products. All that is required of the list is that each system admit a point of $\mathcal K$ in at least one of those balls. This last condition can also replace the count assumption if lists of size $d^{1+o(1)}/n$ are available at all large calls.

For each listed $z$ use the domain $[-1,1]^S\cap\{\|x-z\|\le\rho\sqrt n\}$. Minimize
$$
               \mu\ln\sum_{i,p}\sum_{\sigma=\pm1}
                      \exp(\sigma(T_{:,S}x)_{ip}/\mu),
                 \qquad\mu=h/(10L)
$$
where $i,p$ range over inputs and physical rows and only $\sigma$ ranges over two signs. This function lies between the peak and the peak plus $h/10$. To apply (1), put $G=K\sqrt{n/d}$, use rows $\pm T_{(i,p),S}/G$ and scale all points by $G/\mu$. Take $R=\max(1,\sqrt n\,G/\mu)$. The bounds below give $R\le d$ and scaled point norms at most $d^3$. The gap of one in (1) now costs $\mu$. On a close word the answer has peak at most $b-3h$. Check the peak to additive precision $h/10$ with rounded forward products, accepting at measured peak at most $b-2h$. Stop at the first acceptance. We have a point $x$ with
$$
          \|T_{:,S}x\|_\infty\le b-h,\quad |x_j|\le1,\quad
                        \|x-z\|\le\rho\sqrt n .                       \tag{6}
$$
The final check applies on every completion giving the same replies, regardless of which center was close for it.

### Recursive rounding

Set $p_j=(1-z_jx_j)/2$. Then $0\le p_j\le1$ and $\sum p_j\le\rho n$ by Cauchy–Schwarz. Round down to multiples of $2^{-l}$. This changes the peak by at most $2^{1-l}\sqrt d$ by the row norms. For $a=2^{-l},2^{1-l},\ldots,1/2$, let $J$ be the positions with $p_j/a$ odd. Skip an empty $J$. On $J$ recursively obtain signs $\xi$ at threshold
$$
                            b'=h/(8l a).
$$
Move each $p_j$ on $J$ by $a z_j\xi_j$ or take the common opposite orientation, choosing one for which $\sum p_j$ does not increase. Both choices stay in $[0,1]$. The induced change of $z_j(1-2p_j)$ on $J$ is a common orientation of $2a\xi$, costing at most $h/(4l)$ in the peak. At the end the $p_j$ are zero or one. The sum of the rounding costs is below $h$, as required by (6).

To check the recursion, a child has $n'=|J|\le\rho n/a$ since every odd position costs at least $a$. Thus
$$
             \frac{n'}{(b')^2}\le
                  \rho(8000Ll)^2 a\,\frac n{b^2}.                    \tag{7}
$$
The factor is at most $\exp(-c_0\sqrt L)$ for some $c_0>0$ at large widths. The root ratio is at most $d$, and at ratio at most one the call stops. So depth is $O(\sqrt L)$ and the total number of calls is $\exp(O(\sqrt L\ln L))=d^{o(1)}$. Only a successful fractional point spawns children. Each child loses at most a factor $4000Ll$ in threshold. Thus $b,h,\mu\ge d^{-o(1)}$, which also justifies the grid allowance and the preceding bounds on scaled points. After the first decrease in (7), $b/(K\sqrt{n/d})$ exceeds $10\sqrt L$ for all descendants. The restricted test norms are at most $K\sqrt{n/d}$, proving the fair-sign claim above.

### Finishing small sets and the cost

For $n\le d^{14/19}$ partition $S$ into groups of size at most
$$
             t=\min\left(n,\left\lfloor
                           \frac{b^2d}{100 L K^2 n}\right\rfloor\right),
$$
using $\lceil n/t\rceil$ groups. The floor is at least one at large widths by the threshold bound. For each group compute its all-positive test sums by products. The sum of their squares for any test is at most $K^2 nt/d\le b^2/(100L)$ by Cauchy–Schwarz in each group. Fair signs on groups therefore meet peak $b/2$ with positive probability by the exponential tail and union bound. Compute each sum to error $d^{-10}$ by rounding the product inputs, then enumerate group signs accepting at measured peak $3b/4$. The total error is below $b/4$. This uses
$$
       O\big(m(1+L K^2 n^2/(d b^2))\big)\le d^{9/19+o(1)}
$$
products. This argument also illustrates a boundary. On the order-four Walsh table with a flat input, grouping the first two and last two positions gives row sums $(1,1)$ at the all-positive row and $(1,-1)$ at the row with opposite halves. Any pair of group signs has peak at least two in these rows. Individual signs $(1,1,1,-1)$ achieve one. The grouping bound needs small enough groups for the requested accuracy.

At a large call $R\le d^{o(1)}n/\sqrt d$. Equations (1) and (5) give a cost in raw products at most
$$
       d^{o(1)}\frac d n\left(\frac n{\sqrt d}\right)^{8/9}
               =d^{5/9+o(1)}n^{-1/9}\le d^{9/19+o(1)}.
$$
This balances the two estimates at $n=d^{14/19}$. The $d^{o(1)}$ calls preserve the exponent. For bounded widths a full read by products of coordinate vectors and enumeration suffices.

The use of a trace bound is important. With $O(\tau^{-1/2})$ applications per quadratic solve the same accounting would yield $R$ instead of $R^{8/9}$, losing the power saving over the identification estimate. A remaining question is whether the observed product trees can themselves supply the lists of nearby points in (5) on large supports, even when the full family count is too high.
