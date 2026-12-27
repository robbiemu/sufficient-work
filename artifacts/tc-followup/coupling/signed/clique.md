# Four scalars for every budget, even beyond the cycle test

Use the [fixed-coordinate model](README.md#products-and-the-test) on $n+1$ shared bits. The first product reads **every sum of two different leaves**. The second reads **every leaf plus the center**. One ternary column per sum, two bits per entry, no clipping. This costs $2(n+1)(1+\binom{n+1}2)$ bits. Let the leaf means be $p_i\in[0,1]$ with $n\ge2$, and the center mean $q\in[0,1]$. For $n\ge3$ the graph contains an odd $K_4$.

Four scalars beyond the dimension determine the complete efficient loss curve,
$$
                q,\qquad s=\sum_i p_i,\qquad r=\sum_i p_i^2,\qquad
                L=\sum_i(p_i+q-1)_+ .
$$
The last one is needed to decide feasibility. The optimal first loss on the common feasible range depends only on the first three. These are exact real statistics for evaluating **values**. Constructing a policy also uses the individual means. There is no claim of a four-field finite encoding of arbitrary real numbers.

## Formula

Let $g$ be the linear interpolant of $\binom{k}{2}$ on the nonnegative integers. Write
$$
\begin{aligned}
 C_1&=(n-1)s-(n-2)r-s^2,&
 C_2&=s+nq-r-2qs-nq^2,\\
 H(v)&=qg(v/q)+(1-q)g((s-v)/(1-q)).
\end{aligned}
$$
Drop terms of zero mass for $q=0,1$. Then
$$
\boxed{\quad
 b<C_2+2L \ \Longrightarrow\ \text{infeasible},\qquad
 D_1^*(b)=C_1+2H\big(\min\{qs,(b-C_2)/2\}\big)
 \quad\text{otherwise}.\quad}                                      \tag{4}
$$
The formula also applies after switching bits and signs consistently. Via [the two-random-operand transfer](README.md#two-random-operands), with the indicated shifts, it covers a second model that charges every entry of both stochastic operands.

**Lower bound.** Write $T=\sum_i X_i$ for the count of selected leaves, $Y$ for the center bit and $v=\mathbb E[YT]$. Expanding the squared error of each sum gives
$$
              D_1=C_1+2\mathbb E\binom{T}{2},\qquad D_2=C_2+2v .
$$
Each $z_i=\Pr(X_i=Y=1)$ lies between $(p_i+q-1)_+$ and $\min(p_i,q)$. Thus $v=\sum_i z_i\ge L$. Conditional on the center, the two nonempty groups have count means $v/q$ and $(s-v)/(1-q)$, with unused terms dropped. Convexity of $g$ bounds the expected pair count below by $H(v)$. The convex function $H$ has a minimum at $v=qs$ by Jensen, so it is nonincreasing on $[L,qs]$. The independent choice $z_i=p_iq$ shows that $qs$ lies in the interval of possible sums. These facts give (4).

**Common draw.** Take the argument of $H$ in (4) as $v$. Choose $z_i$ in their intervals summing to $v$, for example by filling from their lower ends in index order. Draw $Y$ at its prescribed mean. The conditional leaf probabilities are $z_i/q$ when it is one and $(p_i-z_i)/(1-q)$ when it is zero, using only positive-probability branches. For either branch write $s_i$ for the prefix sums of the conditional probabilities starting at $s_0=0$. With one common uniform $U\in[0,1)$, set
$$
             X_i=\lfloor s_i+U\rfloor-\lfloor s_{i-1}+U\rfloor.
$$
The means hold because the expected rounded prefix equals the prefix. The total count telescopes to one of the two nearest bounding integers. Therefore the lower bound is attained simultaneously for all leaves at this budget. Neither independent leaf rounding nor a changed quantizer is needed.

**Costs.** Computing the statistics takes one pass. At a supplied ceiling the value uses constant arithmetic including floors. For the entire curve take the endpoints $L,qs$ and interior values $v=kq$ or $v=s-k(1-q)$ with integer $0\le k\le n$. Map these to budgets $C_2+2v$, and continue horizontally at the last value. The two knot lists can be merged in linear time. Constructing one draw takes linear work after the means are available. Integrating over both lists of prefix breakpoints gives at most $2(n+1)$ explicit words for a given budget. [The implementation](clique.py) sorts candidate knots and materializes these words for exact checks. Storage for that table is quadratic and direct product verification can be cubic. Screening the columns, reading dense descriptions, arithmetic precision, sampling, transmitting and decoding remain separate costs. No runtime claim follows for a trained layer.

## First obstruction

For $n=3$, $q=p_i=1/3$, every scalar floor is $2/9$. The six local caps $1/3$ cover every odd cycle. Both tasks have separate floor $2/3$, but (4) gives
$$
 b<2/3\ \Longrightarrow\ \text{infeasible},\qquad
 D_1^*(b)=2/3+(4/3-b)_+\quad (b\ge2/3).
$$
For the left endpoint put mass $1/3$ on the center alone, $1/3$ on a random leaf and $1/3$ on a random pair of leaves, uniform within each size. For the other endpoint always choose one random leaf, drawing the center independently. Mix to reach the segment. For instance $b=1$ gives $D_1^*=1$. These laws require **56 bits** for one random operand, or **200 bits** when each of the six columns gets a private stochastic bit copying the first endpoint, so the shifts vanish. The extra cost over the cycle prediction is $2/3$ at the left endpoint, even in the latter bipartite construction.

## Which statistic is missing?

Set $q=1/2$ and compare
$$
        p=(1/4,1/2,1/2),\qquad p'=(1/3,1/3,7/12).
$$
Both have $s=5/4$ and $r=9/16$. Pair each leaf's star output with the sum of the other two leaves. Then the two original output vectors have coordinates $s-p_i$ and $q+p_i$. Their entire two-by-two Gram, the norm of the shared row and the fixed private maps coincide across the two instances. But $L=0$ and $1/12$. The second minima are $3/16$ and $17/48$. A ceiling of $1/4$ is feasible only in the first. Swapping the tasks turns this into a difference of optimal values even at a common loose budget.

In fact for any integer $d\ge2$, retaining all leaf power sums through degree $d$ still misses feasibility on some $n=d+1$ leaves. Fix $q=1/2$. Take a monic real polynomial with distinct roots in $(0,1)$, exactly one above $1/2$ and none at $1/2$. Perturb just the constant coefficient by a sufficiently small nonzero amount. To see that all roots remain in their prescribed intervals, take disjoint closed subintervals on the correct sides with opposite polynomial signs at their ends. Small constant changes preserve these signs. There is one root in each by continuity and the degree bound. The root above $1/2$ moves, so $L$ changes. The power sums of orders $1$ through $d$ do not change by Newton's identities since all preceding coefficients agree. For $n\le d$ those same identities recover the full multiset and therefore $L$. Thus this size threshold is sharp for that particular choice of statistics. It concerns equal-weight finite coordinate lists at a fixed budgeted quantizer. The [one-bit distributional question](../../moments/separation.md) has different encoder and observation rules.
