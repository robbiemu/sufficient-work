# Learning a direction from each failed quadratic test

Here is a direct way to use the current [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) transcript. A failed step gives a vector computable by products. Project the next proposal off the span of these vectors. Every failure then adds a dimension on which the **same quadratic form is positive definite**. This gives a bound on retries with no initial row approximation, no estimate of the number of possible tables and no eigenspace supplied to the algorithm.

## A sufficient condition in charged time

Use a supplied raw sign Hadamard $A$, arbitrary normalized bank rows $u_i$ or zero, $m\le d$, and the [relative walk](converse.md#spending-the-products). Larger banks can pay for a scan. Use its $C,L,\lambda$, current state $s$ and tests $a_r=c_r/C$, indexed by $r=(i,p,\sigma)$ with $\sigma=\pm1$. In particular
$$
 a_r=U_i+\sigma A[p,:]\odot V_i,\qquad
                |U_{ij}|+|V_{ij}|\le |u_{ij}|.
$$
Write $w_r$ for the normalized current positive weights $W_r/\sum W_r$ and set
$$
   G=\sum_r w_r a_r a_r^\top,\qquad
   Q=G-\operatorname{diag}G,\qquad
   \epsilon=10^{-16}/\lceil\ln(128d^2)\rceil^2,\qquad
   \theta=\epsilon/(4d).
$$
Here $\operatorname{diag}G$ denotes a diagonal matrix. Define $b(Q)$ to be the number of eigenvalues of $Q$ strictly greater than $\theta$. This is the positive index of $Q-\theta I$. It is a property of the actual table and the current state.

Suppose the following operations are available with all access and setup charged.

* Forward and transpose products with polynomially bounded integer arguments cost $\widetilde O(d)$ each.
* For any requested bank of $n$ unit or shorter vectors $f$ a deterministic routine gets signs $z$ with $|A[p,:]^\top(f\odot z)|\le B$ for all these vectors and all $p$, in $\widetilde O(nd)$ time. Take a known polylogarithmic $B\ge1$. The first result uses only $n\le 2m+R$. The hybrid uses a larger bank.

**Result.** If $b(Q)\le R$ at every step visited, for a known polylogarithmic cap $R$, there is a deterministic algorithm taking $\widetilde O(md)$ total work at the original sharp peak. It needs no discovery of the positive eigenspaces. If the routines are cheap only in probes, the same conclusion holds in probes with unrestricted computation. In the universal dyadic probe version the loose routine itself implies the product bound by [the list reduction](list.md). The eigenvalue condition is sufficient. In its absence the algorithm can still try the procedure, and either complete the signing or exhibit a particular reached state with $b(Q)>R$.

The distinction from [learning row errors](learned-errors.md) is that the directions learned here can be combinations of **all** the physical rows. They are specific to a single step. There is no fast template in the assumptions. The [filtered response](linear-response.md) is another sufficient primitive. Here the sign routine is used only on ordinary bank vectors with the original supplied table.

## A failed proposal buys positive index

Read one row $r_0$ in full. Start each step with the zero subspace $L_0$. At trial $j$ let $e_1,\ldots,e_j$ be an orthonormal basis of the learned space $L_j$. Use the loose routine on
$$
        V_i,\quad r_0\odot U_i,\quad r_0\odot e_l .
$$
With the resulting signs $z$, set $v=z-\operatorname{proj}_{L_j}z$. The tests at $r_0$ show
$$
 \|v-z\|\le B\sqrt j,\qquad \|v\|\le\sqrt d,\qquad
        |a_r^\top v|,\ |v_p|\le B(2+\sqrt j) .
$$
Use products to compute $g$ within Euclidean error $d^{-6}$ of $Qv$. Accept if $v^\top g\le\epsilon$. Otherwise insert $g-\theta v$ into the learned space, keeping the walk, the weights and $Q$ unchanged.

For the failed vectors $v_1,\ldots,v_l$ in chronological order, the matrix
$$
             [\,v_i^\top (Q-\theta I)v_j\,]_{i,j\le l}
$$
has diagonal greater than $\epsilon/2$ at large $d$. Indeed the norm deduction costs at most $\epsilon/4$ and the product error at most $d^{-11/2}$. Each off-diagonal has absolute value at most $d^{-11/2}$ by orthogonality to the earlier computed vector. This matrix is positive definite for $l\le R+1$ by diagonal dominance. Insertion is always independent as its inner product with the current $v$ is positive. Hence each failure increases the dimension of a subspace on which $Q-\theta I$ is strictly positive. The spectral theorem gives $l\le b(Q)$. The tested vectors and product replies witness the obstruction if the cap is exceeded.

## Computing the vector and spending a success

Compute each normalized weight to small relative error using the [paired-score argument](converse.md#spending-the-products), keeping both exponentials separately. Their common factor per input is $\prod_j\sqrt{1-t_{ij}^2s_j^2}$, with paired exponents $\pm\sum_j A_{pj}\operatorname{atanh}(t_{ij}s_j)$. For each label $(i,\sigma)$ compute
$$
 \alpha_p=U_i^\top v+\sigma(A(V_i\odot v))_p,\qquad
 \omega_p=w_{ip\sigma}.
$$
The contributions to $Gv$ and to the vector of diagonal entries of $G$, respectively, are
$$
 U_i\sum_p \omega_p\alpha_p
       +\sigma V_i\odot A^\top(\omega\odot\alpha),\qquad
 (U_i^2+V_i^2)\sum_p\omega_p
       +2\sigma U_i\odot V_i\odot A^\top\omega .
$$
Squares of vectors here are entrywise. Subtract the diagonal times $v$. For example round arguments of each raw product to denominator $d^{24}$, using exact arithmetic elsewhere. Each rounding costs at most $d^{-23}$ per output. The normalized weights change by a factor between $e^{-2d^{-23}}$ and $e^{2d^{-23}}$. With $|\alpha_p|\le\sqrt d$ and weights of total mass one, the displayed sums over all labels have coordinate errors $O(d^{-21})$, including rounding at the transpose calls. Multiplication by $v$ and passage to Euclidean norm still give error below $d^{-6}$. All grid numerators are polynomially bounded. This is $\widetilde O(md)$ work per trial under the hypotheses, including projection using the small learned basis in exact-real arithmetic.

On acceptance $v^\top Qv\le2\epsilon$. At most $4B^2R$ coordinates have $|v_j|<1/2$. As in [the filter argument](filtered.md#turning-a-response-into-directions), take $2v$ and one unit vector per exception, rescaling all by the square root of their count $g_*$. Each coordinate has mean square at least one. Each unit vector contributes zero to $Q$, so the mean weighted excess is at most $8\epsilon$. All coordinates and all projections against $a_r$ are bounded by $2\sqrt{g_*}B(2+\sqrt R)$. The [averaged multiplier and survival argument](partial-energy.md#spending-one-response-in-the-walk) therefore applies with a uniform upper bound on $2 C\sqrt{g_*}B(2+\sqrt R)$ for $D$. Its term $3C^2\epsilon$ becomes $4C^2\epsilon$, still within the same final allowance. The proposal comparisons and final rounding certify all surviving completions, irrespective of their own positive indices.

**Reading the index.** At the first state $Q=0$ for every bank by column orthogonality and cancellation of the two orientations. More generally, for each label suppose the weights are constant across physical rows except at $k_{i\sigma}$ positions. The constant part of the $V$ Gram contributes only a diagonal. For that label the offset and cross terms have column space in the span of $U_i$ and $V_i\odot A^\top\omega$, and the individual exceptions contribute rank at most $k_{i\sigma}$. Subtracting the diagonal of these latter terms needs care. A negative diagonal can turn positive after subtraction, so low rank of an uncentered perturbation alone is insufficient.

A clean sufficient example uses per-input lower baselines $b_i$ independent of both $p$ and $\sigma$. Suppose $w_{ip\sigma}=b_i+e_{ip\sigma}$ with $b_i,e_{ip\sigma}\ge0$ and $e$ supported on $k$ tests in total. The baseline contributes $2d b_i(\operatorname{diag}(V_i^2)+U_i U_i^\top)$ to $G$. Thus $Q$ is a positive matrix of rank at most $m+k$ minus a nonnegative diagonal, so $b(Q)\le m+k$. For a single flat test family $a_p=A[p,:]/\sqrt d$ with weights $w_p$ summing to one the eigenvalues of $Q$ are exactly $w_p-1/d$. Weights $(1/2,1/6,1/6,1/6)$ at $d=4$ give a single positive direction. In contrast, weights uniform on half the rows give $d/2$ eigenvalues $1/d$. This last example is about the scalar test in isolation. It does not establish reachability in the relative walk.

**Boundary.** The failure span certifies an obstruction to this particular test procedure. It gives no obstruction to one common mask. The spectral condition acts on the current walk and can change after a single accepted move. An [explicit second state](retry.md) violates a universal index bound. Neither a universally inexpensive loose selector nor cheap unrestricted products have been established.

## Combining learning with a diffuse part

There is a second route with the **same products and ordinary loose selector**. It gives a probe bound with unrestricted computation. It can handle a positive index of order $d$. Fix one reached state. For each possible actual Gram $G$, suppose it admits a matrix $T$ with
$$
 0\preceq T\preceq G,\quad \|T\|_{\rm op}\le K/d,\quad
 \operatorname{tr}\big(G^{\dagger/2}(G-T)G^{\dagger/2}\big)\le r .
                                                                    \tag{1}
$$
Here $G^{\dagger/2}$ is inverse square root on the range of $G$ and zero on its kernel. Take $K,r\ge1$ polylogarithmic, and suppose the choices of $T$ can be made among at most $\exp(\widetilde O(d))$ matrices. It is enough to have this count **only for $T$** even when the full family is much larger. For example truncating to the small eigenvalues works when the number above $K/d$ is at most $r$ and the resulting matrices meet the count bound. An internal operator norm net with radii $\epsilon/(100d)$ works by using positive semidefinite representatives among the possible choices and the tolerances below.

Also assume the bank is diffuse, $\max_{ij}|u_{ij}|\le K_0/\sqrt d$ with $K_0$ polylogarithmic. A [local version](#localizing-the-request) handles arbitrary banks. Keep a fixed choice for each remaining completion throughout the retries at this state. None of the choices of $T$ for the **actual** table need be identified.

**Algorithm.** Maintain a learned subspace with complementary projector $P$. At one trial choose a polylogarithmic list of diagonal signs $D_l$ such that for every $z\in\{\pm1\}^d$ and every possible $T$,
$$
              \operatorname{avg}_l (P D_l z)^\top T (P D_l z)
                       \le \operatorname{tr} T+\epsilon/16 .           \tag{2}
$$

Indeed, write $E$ for the log count. Take $g=\lceil2^{18}K(E+d+2)/(d\epsilon^2)\rceil$ independent diagonal sign matrices. For fixed $T,z$ use [the Gaussian calculation](filtered.md#failure-probability) on $P T P$. Its trace is at most $\operatorname{tr}T$ and operator norm at most $K/d$. At $u=\epsilon d/(64K)$ the log moment centered at $\operatorname{tr}T$ per sample is at most $2u^2 K/d$. The failure probability is at most $\exp(-g\epsilon^2d/(2048K))$. Union over $2^d\exp E$ possibilities. For the net variant, first require the tighter additive bound $\epsilon/32$ instead, halving $u$ also. The two errors from replacing the quadratic and the trace are each at most $\epsilon/100$. Deterministic enumeration can find a list with no probes. Repeat after any change of $P$, keeping a fixed choice per completion through all trials at this state. For the abstract existence version one can enumerate the sign tables and solve the finite feasibility questions for their decompositions by real algebraic tests.

Give the ordinary loose routine the modulations by all $D_l$ of the bank used above, including the current learned basis tests. Thus each
$$
         v_l=P D_l z,\qquad \|v_l-D_l z\|\le B\sqrt{\dim\ker P}
$$
has the same loose bounds as before. There are $g(2m+\dim\ker P)$ bank entries. Stop at any accepted proposal as above. If all fail, insert **all computed $Gv_l$** into the learned space, discarding dependencies. Here we use no diagonal shift on the inserted vectors.

**Counting failures.** Fix the actual decomposition. Each failed batch has at least one witness $v$ with $v^\top T v\le\operatorname{tr}T+\epsilon/16$. The algorithm need not know which. Put $j=\dim\ker P$. For $j$ polylogarithmic, using $G_{aa}\le K_0^2/d$,
$$
  \sum_a G_{aa}v_a^2\ge\operatorname{tr}G-2K_0 B\sqrt{j/d}
      \ge\operatorname{tr}G-\epsilon/16 .
$$
This follows by expanding about the modulated signs and using Cauchy–Schwarz. Hence $h=v^\top Gv\ge\operatorname{tr}G+3\epsilon/4$. With $x=G^{1/2}v/\sqrt h$ and $H=G^{\dagger/2}(G-T)G^{\dagger/2}$,
$$
      x^\top Hx=1-\frac{v^\top T v}{h}
       \ \ge\ 1-\frac{\operatorname{tr}G+\epsilon/16}
                        {\operatorname{tr}G+3\epsilon/4}
       \ \ge\ \epsilon/4 .
$$
Each witness has unit norm in the $x$ coordinates. The inner product between witnesses of distinct batches is at most $2d^{-11/2}/\epsilon$ in magnitude since the later proposal is orthogonal to the earlier computed product. Up to $\lceil10r/\epsilon\rceil$ batches, the Gram of these $x$ has operator norm at most two, by row sums. Therefore $\sum x^\top Hx\le 2\operatorname{tr}H$ and at most $8r/\epsilon$ batches fail. This also justifies the cap $j\le g\lceil10r/\epsilon\rceil$ throughout. Spend the success as before. The resulting deterministic probe guarantee is $\widetilde O(md)$ if (1) with the stated count holds at every reached state. Charged work follows if lists (2) are available as cheaply, including their acquisition and all other hypotheses.

**Diffuse example.** Take $W_i=\sum_{p,\sigma}w_{ip\sigma}$ and cap each weight at $K'W_i/d$ to form $T$ with the same tests. If at most $r$ terms were capped the normalized residual in (1) has rank at most $r$ and eigenvalues at most one. For diffuse inputs, $\|U_i\|\le \lambda K_0/\sqrt d$ by the relative score formula. By $(a+b)^2\le 2(a^2+b^2)$ and column orthogonality, $\|T\|_{\rm op}\le 2(\lambda^2+2K')K_0^2/d$. A table family of log size $\widetilde O(d)$ automatically meets the count condition here. At the level of the scalar test, weights uniform on half the rows of the flat example above give $T=G$ with $K=2$ even though $b(Q)=d/2$.

## Localizing the request

Here is an alternative hypothesis for arbitrary banks. In a fixed state set $R_0=\lceil10\ln(2d)\rceil$, $\eta=\epsilon/(1000R_0)$. Among $N$ coordinates still to serve, keep the set $S$ whose computed $G_{aa}$ is at most $5/(2N)$. At least half pass because $\operatorname{tr}G\le1$ and there is negligible estimation error. Let $k=|S|$, so $G_{aa}\le3/k$ there. Request (1) for $G_{SS}$ in dimension $k$, with $\eta$ in place of $\epsilon$ and log count $\widetilde O(k)$, only when $k$ exceeds a polylogarithmic cutoff. Nets use radius $\eta/(100k)$. Restrict all bank vectors and products by zero extension. The trace is still at most one. In the diagonal estimate use $\sqrt 3$ in place of $K_0$ and $k$ in place of $d$. No diffuseness hypothesis on the separate vectors is needed.

Let $J$ bound $g\lceil10r/\eta\rceil$ over the requests using known polylogarithmic envelopes. Choose the cutoff so that above it $2B\sqrt{3J/k}\le\eta/16$ and $4B^2J\le k/2$. Each success serves the coordinates of $S$ with $|v_a|\ge1/2$, at least $N/4$. Repeat on those still unserved with a fresh learned space. After at most $R_0$ successes or upon hitting the cutoff, at most polylogarithmically many remain. Append one unit vector per such coordinate. Multiply each successful direction by two, then the entire list by the square root of its length. Mean coordinate squares are at least one and the mean excess is at most $8R_0\eta$. The same final argument applies. For small ambient widths where the estimates do not hold use a scan.

In particular the critical count in this method is local to each still relevant coordinate set and concerns just the diffuse **quadratic action**. No uniformity of the full hidden table across different steps is required. Whether the requests have an efficient source on unrestricted transcripts remains open.
