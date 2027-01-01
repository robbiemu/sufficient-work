# Exact products from coarse flags with an inverse-log fraction of errors

The [power-saving argument](lift.md) needs a small enclosing box even after refinement. When the requested output is already determined, that cost can be dropped. A longer sequence of smaller explicit graphs then works. This gives a charged **search** reduction for all the row sums, distinct from the [two-source decision test](comparison.md).

## Result

Fix $c\ge1$. There are fixed integers $C_{\rm err},C_\tau>0$ for which the following suffices to compute every raw dyadic row sum, hence every [polynomially bounded integer product](../hs-actions/threshold.md#charged-comparisons), in deterministic near-linear work. The call is the [large-kernel problem](lift.md#what-would-suffice) with

* at most $N/(\ln(4N))^{C_{\rm err}}$ arbitrary additional bit errors per call,
* dyadic threshold $\tau$ with $1/\tau\le(\ln(4N))^{C_\tau}$,
* known kernel dimension at least $N/\operatorname{polylog}(N)$, $N/S$ polylogarithmic and an inverse-polynomial positive singular gap.

Require deterministic near-linear cost including all setup, on order-$2N$ supplied sign Hadamards. We need only the promised inputs below. On the **interactive experiment** below the converse holds as well, in charged work or in probes. A solver for individual promised calls suffices for the experiment. The flag solver may be told the construction, including public operations, sizes and centers. It gets scalar access to the constructed table. Each such entry uses at most one original sign. Its output refers to a single long exact vector per call, with no persistence.

The error allowance is asymptotically larger than $N^{1-\epsilon}$ for each fixed $\epsilon>0$. The log exponents are large. No reverse implication for arbitrary kernels with this error fraction follows here. In particular this does not give an algorithm for raw products or a reduction from the whole of HS with this allowance.

## A graph step with polylogarithmic ratio and loss

All logs in parameter choices in the proof are binary. Put $n$ equal to the original order, $l=\operatorname{pow2ceil}(\log_2 n)$ and choose a fixed integer $a\ge2$ with $a>c+1$. Write
$$
 T=l^a,\quad \tau=T^{-6},\quad \delta=1/(128T),\quad
 k=8/\delta,\quad Q=l^{200(a+1)},\quad B=Q^2,\quad K=Q^{3/2}.
$$
All these sizes (as opposed to reciprocals) are powers of two. We use sufficiently large orders. For any dyadic $B\le m\le n$, construct a graph from $m$ positions to $m/l$ positions with left degree a power of two bounded by $\operatorname{polylog}(n)$, loss $\delta$ and expansion up to size $m/(4B)$. Thus every set of $s\le m/(4B)$ left positions has at least $(1-\delta)$ times its edge count in distinct neighbors.

We use [Golowich's local graph and heavy-neighborhood argument](https://arxiv.org/pdf/2306.07551#page=6), implementing the outer mixing for these sizes by the [binary shift idea](../hs-actions/flags.md#first-call-fix-a-signed-subtotal). This avoids invoking an infinite-family assertion with growing degrees or searching over all graphs.

Write $m=2^u B$. Index left positions by $(x,\alpha,\beta)\in\mathbb F_2^u\times\mathbb F_Q^2$. Take $k$ distinct $j$ in the field. Each left position visits these $k$ buckets, one per part,
$$
 \left(j,\ x+f_j(\alpha,\beta)\right),\qquad
 f_j(\alpha,\beta)=(\ell_0(j\beta\alpha^i))_{0\le i<u}
$$
for a fixed nonzero binary linear functional $\ell_0$. Each bucket has exactly $B$ preimages indexed by $(\alpha,\beta)$. For $j\ne j'$, the distribution of $f_j+f_{j'}$ on uniform preimage indices has every nonconstant Walsh bias at most $u/Q$. Indeed, averaging in $\beta$ gives zero except possibly at the roots of a nonzero polynomial in $\alpha$ of degree below $u$. The case $u=0$ is vacuous. A representation of the binary field is found by polynomial trial division at polylogarithmic cost in $n$.

At each bucket put the same inner graph on those $B$ preimages. Use [Guruswami, Umans and Vadhan, Theorem 3.5](https://salil.seas.harvard.edu/sites/g/files/omnuum4266/files/salil/files/acm2009.pdf#page=11), exponent $1/8$, loss $\delta/2$, maximum set size $K$. The exponent is in range eventually. The left degree $D$ is at most $O(((\log B)(\log K)/\delta)^9)$ and the right size at most
$$
 D^2 K^{9/8}=D^2 Q^{27/16}\le B/(kl).
$$
Indeed $D^2kl=O_a(l^{19a+1}(\log l)^{36})=o(Q^{5/16})$. Pad each right set with isolated positions to $B/(kl)$, using disjoint sets. Thus the total size on the right is $m/l$, and the degree on the left is $kD$. Every slot on the right has at most $BD$ requests counting multiplicity. Graph generation and all neighbor lists cost $O(m\operatorname{polylog}(n))$ using the global $n$.

### Counting heavy visits

For a fixed left set of size $s\le m/(4B)$, let $H_j$ be the bucket labels in part $j$ with more than $K$ visits from this set. Write $h=\sum_j|H_j|\le ks/K$. For distinct parts $j,j'$, the number of left positions in the **entire graph** visiting both heavy sets is at most
$$
 B\left(\frac{|H_j||H_{j'}|}{2^u}+
             \frac uQ\sqrt{|H_j||H_{j'}|}\right).
$$
This is the Walsh mixing bound for the shift difference acting on the two indicators. Sum over ordered pairs of distinct parts. Since $h/2^u\le k/(4K)$, this gives at most
$$
 B(h^2/2^u+kuh/Q)
       \le s\,\frac{Bk^2}{K}\left(\frac1{4K}+\frac uQ\right)=o(s).
$$
The estimate is uniform since $u\le l$. A position with $r$ heavy visits has $r\le1+r(r-1)$. Hence there are at most $2s$ heavy visits within the set. Ignore them entirely, losing at most $2/k$ of the edges, then lose at most another $\delta/2$ at the light buckets. This proves the claim.

## An adaptive row-sum experiment

Write $v=A\mathbf1/n$ for the fixed hidden vector. It has peak at most one. Take $n_0=n$, $n_{j+1}=n_j/l$ until first $n_p<B$, and the averaging maps $B_j$ of the graphs above. Use
$$
   L=16T,\qquad \Psi(u)=u_0+LB_0(u_1+LB_1(\ldots+LB_{p-1}u_p)),
   \qquad G=\sum_{j=0}^p L^j .
$$
There are $O(\log n/\log\log n)$ levels. The supported region $\mathcal B=\Psi(\prod_j[-1,1]^{n_j})$ contains the unit box and has peak at most $G$. Now $G$ is **polynomial**, since $p\le\log_l n$ and $L\le l^{a+4}$. For instance $G\le n^{a+5}$ eventually.

Start with $b=0,r=1$, maintaining $v\in b+r\mathcal B$. In each call impose
$$
                     t A\mathbf1/n=tb+r\Psi(u).                    \tag{1}
$$
Use exactly the [refinement registers and repetitions](lift.md#a-changing-witness-at-a-shrinking-radius), including one free length-$n$ vector and the measurements $(u_{j,i}-\lambda t)/(2T)$, $-T\le\lambda\le T$, $\lambda\in\tau\mathbb Z$. To fix the decoder choose a clear grid point of smallest absolute value, breaking ties toward the smaller grid point, after majority vote, or zero if absent. Break majority ties toward clear. This gives a coefficient array $\lambda_*$. The next call uses $b+r\Psi(\lambda_*)$ and $r/2$.

Use the copy count $P=\lceil128(300\lceil\ln(4n)\rceil)^{\lceil c\rceil}(1+D_1)\rceil$ of the constant register with $D_1$ counting all other main registers, and $S=Pn$. The invariant permits $t=1$. The same energy bound forces $|t|\ge1/T$ for every permissible witness, since the compiled width $N$ is at most $n^3$ eventually. The number of flags and the number of registers per position are at most $n\,\mathrm{polylog}(n)$ and $\mathrm{polylog}(n)$ respectively, independently of $C_{\rm err}$. Choose $C_{\rm err}$ large enough that total corruptions at any step are at most $n/(32B)$. Likewise take $C_\tau>6a$. All powers are fixed in advance.

At level $j$ at most $h_j=\lfloor n_j/(16B)\rfloor$ positions can lose a forced majority at any one or more grid values. Each such position costs at least $n/(2n_j)$ corruptions. There are none at the last level. The graph step suffices for the [sparse correction lemma](lift.md#the-sparse-correction-lemma) up to $2h_j$. If $h_j=0$ use zero correction. Therefore, just as in that proof, each good coefficient error is below $1/4$ and each bad one at most $2T$. The bad part can be sent up one level at coefficient cost $1/8$, leaving a residual at most $1/16$. The sum in every level is at most $7/16$. This proves the invariant at the next step, since division of (1) by $t$ always gives the **same** $v$.

Stop at the first $r$ with $rG<1/(4n)$. There have been $O(\log n)$ calls. Round $nb$ to the nearest integers. This recovers every raw sum. There is no final division by $G$ in the answer. At order four, the regular raw matrix with diagonal $-1$ and all other signs positive gives $v=\mathbf1/2$. Negating the first row gives $(-1,1,1,1)/2$. Centers accurate to $1/16$ already give the correct integers on both examples, independently of the chosen coefficient vectors.

## Costs and converse

Compute $\Psi$ from the last level to the first. For each neighbor index the maximum fanout is at most $BD$, so the [disjoint doubling construction](lift.md#accounting-and-a-replay) has depth $O(\log l)$ per level. Sums, dyadic averages and scaling by $L$ have the same bound. All levels together have depth $O(\log n)$. Packing the grid repetitions separately costs $O(\log n)$ depth in parallel. Each register count is polylogarithmic and each table entry still uses at most one sign. The only private gate in (1) applies the raw supplied table to a constant register. The centers have $O(\log n)$ bits per coordinate. Each new increment uses one chain of $p$ dyadic averages at $O(\log l)$ bits per level, the grid and the radius. The centers are **added**, never passed through those averages again.

Apply the [compiler](../hs-actions/dense.md#compiling-linear-constraints) including common scaling to the internal calculations. The constant register, its copies, coefficient data, repetitions, free register and grid outputs are main registers. All other registers after the scaling chains can have negligible total squared length. The gains from the calculation above are polynomial, including $1/r$ and $\|b\|_\infty\le 2TG$. Keep $t,u_1,\ldots,u_p$ and the free register. These determine $u_0$ uniquely since its coefficient in (1) is $rI$. This gives exact dimension $1+n+\sum_{j>0}n_j$. Correcting an approximate assignment by restoring the constant and ties, recomputing $u_0$ and propagating all measured data and internal variables costs a polynomial times the equation residual. Undoing scaling also has only polynomial gain. As in the [gap argument](lift.md#accounting-and-a-replay), this gives an inverse-polynomial positive gap through doubling and the full leverage condition follows from dimension. Generating the tables implicitly, processing the replies and updating centers cost $\widetilde O(n)$ altogether.

Here are precise converse statements.

1. **Charged interactive experiment.** Start at the specified initial center. The responder produces each legal flag string with fresh access to the current constructed table, retaining its own state, until the stated stopping radius. It need only follow the history it produces. The decoder above works against every such responder. Conversely a responder with cheap exact sums can ensure $t=1$, $u_0=(v-b)/r$ and all higher coefficients and free entries zero at every call. The copy of the original table is addressable, as its block in (1) is known and all outer signs are public. Compute every register of this assignment, including the internal ones, using the known $v$. Report the true flags, for example clear on the entire gray band. For all higher coefficients the grid point zero is forced clear, hence selected. On level zero every selected value has error at most $4T\tau$. Thus at the next step the new $u_0$ is still boxed. This proves the charged converse on the complete experiment.
2. **Individual calls in probes.** Given the row sums the remaining synthesis equations with their centers and the box are public. Unlimited computation suffices to choose a representation whenever the invariant holds. This gives a converse on each such call in probes even for externally supplied centers. We do not use a fast general box-feasibility algorithm for that statement.

## More than products

The forward argument also gives one useful extension. Use an oracle on **all** promised flag instances. Suppose $v$ is the unique solution of $Dv=f$, with $D$ square nonsingular, $\|D\|,\|D^{-1}\|,\|f\|$ bounded by known fixed powers of $n$. Suppose $D$ has a [compiler-compatible circuit](../hs-actions/dense.md#compiling-linear-constraints) on length-$O(n)$ registers. Require polylogarithmically many registers and equations, $O(\log n)$ arithmetic depth with a bounded number of raw transforms on a path, polynomial gains, and near-linear charged construction. Allow public dyadic constants with $O(\log n)$ bits, including $f$. Use known dyadic scaling to make $v$ boxed. Replace (1) by
$$
                          D(tb+r\Psi(u))=tf
$$
for the scaled data. The same degrees of freedom work. The gain to correct $u_0$ now includes $\|D^{-1}\|$, still polynomial. The stopping radius can give any fixed inverse-polynomial Euclidean accuracy after undoing the scaling. The error exponent may depend on fixed circuit bounds. This covers, for example, regularized normal equations with compiler-compatible forward and transpose circuits and polynomially bounded nonnegative diagonal weights and positive ridge regularization, its reciprocal also polynomially bounded. There is no assumption of cheap raw products in this implication.

A fixed linear action and a long boxed solution have different output requirements. When the equation leaves choices, the last center can have peak comparable to $G$ times a log power. Dividing by this can destroy nearly all useful length. The [coefficient bound](budget.md) explains why a different argument would be needed to retain the small peak using uniform sparse correction at this error fraction. This is the remaining obstacle to applying this proof to the scored motion step.

## Finite controls

Run `python3 -B artifacts/hs-flags/fixed_check.py`. It uses the graph helper in [the power-saving replay](lift_check.py).

* The toy outer mixer uses $Q=4$ and three output bits per shift. Maximum nontrivial bias is $8/16$. Of 341,376 left triples, 17,056 visit a heavy bucket for the two-point inner guarantee. In fact a triple at the same $x$ and $\beta=0$ can share **all four** buckets. An initial expectation that the maximum would be strictly below four failed here. The heavy-visit estimate needs the large parameter inequalities, and the toy three-evaluation inner graph tests the light-bucket contribution without any compression claim.
* For fixed raw Walsh sums before and after column sign changes, use two explicit small polynomial graphs and the grid rule, alternating the global sign of the witness. Flip one forced measurement per round, sometimes breaking a two-copy vote. The peak post-update residual divided by the current radius reaches $11.5$ and $6.3125$ respectively. The corresponding uncorrupted post-update peaks are both $1/16$. All four runs of twenty rounds recover all 512 signed sums. The extra coefficients are used only to construct the next witness in the test. The public update receives the grid choices.
* The mixer and the decoder tests are separate. Neither implements the large-parameter graph, the full sign embedding, or acquisition of the flags from the raw table.
