# Arbitrarily many input columns with coefficient-only rounding constraints

This extends the [two-product model](shared-correlated.md) to arbitrary dependence within each input block, without listing whole input matrices as words. It also handles ordinary scalar clipping with only coefficient marginals prescribed. The key sufficient statistic of the reused weight matrix is a pair of small matrices.

## Encoder

Write $A$ and $B_t$ for the weight matrix and two input blocks in fixed transformed coordinates, with the exact reference $AB_t$ taken before clipping. Any fixed common inner change and orthogonal outer changes from the companion note can be absorbed here. One decoded weight matrix $U$ serves all columns of both blocks. Each decoded row $u_i$ lies in a given finite set $\mathcal U_i$. Each decoded input column $v_j$ lies in a given finite set $\mathcal V_j$. Index the columns of both blocks together, with true column $b_j$ and task index $t(j)$. The only constraints on their joint law are the local equalities

$$
 \mathbb E f_i(u_i)=p_i,\qquad \mathbb E g_j(v_j)=q_j .
$$

For prescribed vector laws use indicator functions. For clipped adjacent rounding, restrict each coordinate to its adjacent pair after clipping, then prescribe its mean. The latter requires no assumption on the dependence of coordinates within a word. Finite residue encoders can prescribe the decoded level probabilities instead. All local laws must be feasible, which is checked separately by membership in the convex hull of the feature vectors. With feasible local laws their product law guarantees a nonempty model. The encoder knows all source blocks, can randomize jointly, and transmits fixed-length row and column indices using the declared decoder alphabets. Known transforms and scale information follow the accounting of the companion note.

Let $D_t$ denote the expected sum of squared column errors in task $t$. The same proof applies to task averages by weighting columns. The objective is to minimize $D_1$ subject to $D_2\le B$.

## Exact reduction by two moments of a realized matrix

Let $a_i$ denote source row $i$. Define the state of a realized matrix and the increment for a row by

$$
 Z(U)=(G,H)=(U^\top U,U^\top A),\qquad
 \Delta_i(u)=(u^\top u,u^\top a_i).
$$

Then $Z(U)=\sum_i\Delta_i(u_i)$, and

$$
 c_j(Z,v)=\|Uv-Ab_j\|_2^2
         =v^\top Gv-2v^\top Hb_j+\|Ab_j\|_2^2.
$$

There is a finite exact formulation using the following variables.

1. Send unit probability flow from state zero through $m$ layers. At layer $i$ the edge from $z$ labeled $u\in\mathcal U_i$ goes to $z+\Delta_i(u)$. Conserve flow, retaining separate edges for different labels. The sum of edge flow times $f_i(u)$ over that layer must equal $p_i$. Write $\mu_z$ for terminal flow.
2. For each input column take its own table $P_j(z,v)\ge0$ with $\sum_v P_j(z,v)=\mu_z$ and $\sum_{z,v}P_j(z,v)g_j(v)=q_j$.
3. Sum $P_j(z,v)c_j(z,v)$ over table entries and columns of task $t$ to obtain $D_t$.

These feasible flows and tables give exactly the attainable pairs. From any law take the prefix state flows and the joint tables of each input column with the terminal state. Conversely, sample a path by choosing each outgoing edge proportionally to its flow. Induction recovers all edge flows, even when many paths lead to the same state. Given the final state, draw each column from its conditional table independently. The cost identity proves exactness. The original law need not itself have this conditional independence.

Minimizing $D_2$ in the formulation gives the precise feasibility threshold. Above or at it one obtains an attaining construction by minimizing $D_1$ with the budget inequality, since all variables lie in a compact polytope. The entire lower boundary is polygonal, and adjacent policies can be mixed to attain its segments.

### A lower certificate evaluated by a backward recurrence

For $\lambda\ge0$, let $w_j$ be $1$ or $\lambda$ according to the task. Choose arbitrary vector prices $\alpha_i,\beta_j$ for the row and column equalities. On terminal states define

$$
 T_m(z)=\sum_j\min_{v\in\mathcal V_j}
             [w_jc_j(z,v)-\beta_j\cdot g_j(v)].
$$

Then go backwards by

$$
 T_{i-1}(z)=\min_{u\in\mathcal U_i}
    [T_i(z+\Delta_i(u))-\alpha_i\cdot f_i(u)] .
$$

Every feasible error pair satisfies

$$
 D_1\ge T_0(0)+\sum_i\alpha_i\cdot p_i+
               \sum_j\beta_j\cdot q_j-\lambda B .
$$

Indeed, the recurrence computes the minimum adjusted weighted loss on a single realization, and expectation gives the bound. Maximizing this expression over the prices and $\lambda\ge0$ is exact for each feasible budget by finite linear programming duality on the original joint law. The same certificate for the feasibility threshold uses task-2 weights alone and drops the budget term. Thus lower bounds need no enumeration of weight words.

### Size and practical limits

A state needs $k(k+1)/2+k^2$ coordinates for inner dimension $k$. If the row entries of $U$ are integer multiples of $1/d_U$ with numerators bounded by $M_U$ and those of $A$ use $1/d_A$ with bound $M_A$, the possible states per layer number at most

$$
 (2mM_U^2+1)^{k(k+1)/2}(2mM_U M_A+1)^{k^2}.
$$

This follows after multiplying the two blocks by $d_U^2$ and $d_Ud_A$ respectively. With fixed $k$, fixed numerator bounds and fixed per-coordinate alphabets the formulation size is polynomial in row count and linear in the total number of columns at fixed row count. The exponent can be large. For general real rows the reachable state count can be exponential. For example a single channel with source coefficients $2^{-i}$ and possible decoded bits gives distinct cross terms for all finite binary strings of length $m$. No practical speedup of matrix multiplication or of high-dimensional calibration follows from this count.

## A one-channel frontier with many columns

Take $g\ge1$ high rows of $A$ equal to $3/4$ and $l\ge1$ low rows equal to $1/4$. Use $n_1\ge1$ columns of $1/4$ in task 1 and $n_2\ge1$ columns of $3/4$ in task 2. Use identity transforms and the two-level grid $\{0,1\}$, with clipping to $[0,1]$ and adjacent mean-preserving rounding. No clipping occurs. The message length is $g+l+n_1+n_2$ bits, including the reused weight only once. All rounding events may be coupled. Write $R_t=D_t/n_t$. Define

$$
 b_1=(9g+l)/256,\quad b_2=(57g+9l)/256,\quad
 a=\min(5g,7l)/32,\quad b=\min(g,5l)/32 .
$$

Then $B<n_2 b_2$ is infeasible. Otherwise the exact minimum of $D_1$ is

$$
 n_1\left(b_1+a\left[1-\frac{B/n_2-b_2}{b}\right]_+\right).
$$

**Proof.** Uniformly choose one column from each task, independently of all draws. Its expected error is the task average. Conversely a feasible pair of input bits can be copied to all columns of the respective tasks. Thus it suffices to work with one bit $Y_t$ per task. Let $X_i$ be the weight bit. For a true coefficient $p_i$ and true input $r_t$ the cost is $(p_i r_t)^2+(1-2p_i r_t)X_iY_t$. Task 1 prefers $Y_1=0$ whenever $X_i=1$, with penalty $5/8$ for high and $7/8$ for low rows. Task 2 prefers $Y_2=1$ on high rows and $Y_2=0$ on low, with penalties $1/8$ and $5/8$ respectively. The separate minima are $b_1,b_2$.

Put $\lambda=a/b$, $H=4a$, $h_i=H/g$ on high and $H/l$ on low rows. Each $h_i$ is bounded by both its task-1 penalty and its task-2 penalty times $\lambda$. Let $E_i$ be the task-2 preferred event. The weighted row penalty on an atom is at least $h_i(X_i-\mathbf1_{\{Y_1=0\}\cap E_i})$. After summing, the subtracted quantity is $H(1-Y_1)$ because the two row groups have equal total weight $H$. Consequently

$$
 (R_1-b_1)+\lambda(R_2-b_2)\ge H(3/4+1/4)-3H/4=a .
$$

For the endpoint with $R_2=b_2$ choose all high bits equal to $Y_2$ and all low bits equal to $1-Y_2$. Place the $1/4$ mass of $Y_1=1$ inside $Y_2=1$ if $5g\le7l$, and inside $Y_2=0$ otherwise. This gives $R_1=b_1+a$.

For the endpoint with $R_1=b_1$, when $g\le5l$ place $Y_1=1$ inside $Y_2=1$, set all high bits to $1-Y_1$ and all low bits to $1-Y_2$. Otherwise set $Y_1=1-Y_2$, set all high bits to $Y_2$, and place the common low bit's mass $1/4$ inside $Y_2=1$. In both cases $R_2=b_2+b$. Mixing the endpoints proves the formula.

### Why both state blocks matter

At $R_2=b_2$ every high bit must equal the selected $Y_2$, and every low bit must equal $1-Y_2$, because the relevant penalties are strictly positive and the marginal masses match. With $g=l=1$, $U^\top U=1$ is constant but $U^\top A$ distinguishes the two required outcomes. With $g=1,l=3$, $U^\top A=3/4$ is constant but $U^\top U$ distinguishes them. Conditioning the input on only the constant block would lose this minimum in either example.

### Check

Run `python3 -B check_columns.py`. For seven pairs $(g,l)$ with $n_1=3,n_2=5$ it evaluates both endpoint laws on four equally likely outcomes. It also evaluates the backward certificate with weights $1/n_1$ and $\lambda/n_2$, scalar feature functions equal to the decoded bits, row prices $h_i-\lambda/8$ for high rows and $h_i$ for low rows, and column prices $H/n_1$ for task 1 and zero for task 2. The resulting weighted lower bound is $b_1+\lambda b_2+a$. All computations are rational. For $g=l=32$ the recurrence uses 1,089 terminal states for $2^{64}$ possible weight words. This is a count of states, with no timing or hardware claim.

The explicit example exploits repeated columns, while the flow theorem permits distinct input columns. A follow-up is to identify families where the two matrix statistics admit a smaller exact representation at larger inner dimensions.
