# Charge one column at a time

The [two-sided repair](repair.md) can be made cheaper. One full column both evaluates a prediction **and checks the transposed estimate**. Verifying a bad column therefore needs no additional queries. The remaining issue is how often the search for a useful column fails. We retain a logarithmic number of past weight vectors and bound the cost of these failures over the entire path.

**Theorem.** In the repair problem with known $1\le K$, $4K^2\le d$, recover every row sum using $\widetilde O(dK)$ deterministic **charged work**. The estimates may both have arbitrary errors on unmarked sets of size at most $K$. In particular the overhead is near the price of scanning $K$ named rows. At larger $K$ this proof does not replace the earlier bound.

Write $y$ for the initial estimate in $[-d,d]^d$ with integer entries, $v$ for the second estimate of $A^\top y$, $x=A\mathbf1-y$, $g=d\mathbf1-v=A^\top x+e$. As in the [first algorithm](repair.md#one-stage), subtract the contribution to $g$ of each corrected row and set the corresponding unknown in $x$ to zero. Keep $y,v$ **unchanged** for checking whether a column is corrupted. Use the same trimmed norm $R(g)$, same stages, and same initial comparison distribution. In particular
$$
                 \|x\|^2/2\le R(g)^2\le\|x\|^2
$$
by (1) there. Write $L=\lceil\log_2(16d)\rceil$. The proof is for sufficiently large $d$ with absolute constants. A full scan handles the bounded exceptions.

## Select one verified column

Within a stage number the updates starting at $t=0$. Write $p_t$ for the normalized distribution on the two signs of each row and one dummy, $z_t=\sqrt{p_t}$ coordinatewise. Start uniformly. At time $t$ read and correct every remaining row whose total probability exceeds $\tau=1/(K L^{14})$. Mark every read row as known, even when it needed no correction. Test for the end of the stage, namely $R(g)\le R/2$ where $R$ is its starting norm. In continuing steps, $U_t$ is the set of both signs of the remaining unknown rows. It decreases throughout the stage.

Keep $a=2\sqrt K R$. Select a dyadic level $1/(16\sqrt K)\le\beta\le1$ with at least
$$
                     d/(128 K L\beta^2)                               \tag{1}
$$
columns satisfying $\beta\le|g_j|/a<2\beta$, $|g_j|\le a$. Omit any columns previously found corrupted. The counting proof of [level selection](repair.md#one-stage) works even on the clean columns alone. Their total normalized square is at least $dR(g)^2/a^2>d/(16K)$ since omitting the largest $K$ squares gives no greater sum than omitting the errors. Each clean magnitude is at most one in these units. Discarded low levels lose at most $d/(64K)$. We can find a level by counting the observed eligible columns without knowing which of the remaining ones are clean.

Use a dyadic time horizon $N$ the least power of two at least $2^{14}KL$. For each length $2^r$ from one through $N$ put $b_r(t)=2^r\lfloor t/2^r\rfloor$. The column $j$ we use for an update must pass the following tests, where $\sigma_e$ and $i(e)$ are the sign and row of expert $e$:
$$
 \left|\sum_{e\in U_t} z_{t,e}z_{b_r(t),e}\,\sigma_e A_{i(e),j}\right|
                       \le\beta/2\quad\text{for all }r.               \tag{2}
$$
The actual search imposes stronger tests on individual ranges of weights below. Length one tests the current prediction.

Once a column passes the stronger tests, read it all. If $(A^\top y)_j\ne v_j$, mark it corrupted and **reselect the level** by (1) at the unchanged state, omitting all known corruptions. The old level might have consisted entirely of errors. Retain every rejection list. These additional scans of the indices cost $\widetilde O(dK)$ since this can happen at most $K$ times. Otherwise use the single payoff
$$
 G_{t,e}=\operatorname{sign}(g_j)\sigma_e A_{i(e),j}\quad(e\in U_t),
 \qquad G_{t,e}=0\quad(e\notin U_t)
$$
and multiply the weights by $\exp(\eta_t G_t)$, $\eta_t=\beta/4$. A successful column may be reused. The comparison distribution gives payoff $|g_j|/a\ge\beta$, since all corrected terms were subtracted. The current distribution earns at most $\beta/2$. The log-weight bound from [the basic proof](repair.md#why-there-are-few-iterations) gives for **every successful prefix**
$$
                     \sum_t\beta_t^2\le16\ln(2d+1)\le16L.             \tag{3}
$$
In particular at most $4096KL<N$ updates are possible.

## Movement of the weights

Apply all estimates to the path so far, including when looking for the next column. For any aligned dyadic interval starting at $b$ and any prefix ending at $c$,
$$
                   \|z_c-z_b\|_2^2\le C\sum_{t=b}^{c-1}\beta_t^2.     \tag{4}
$$
Indeed $Z_t=\sum_e p_{t,e}\exp(\eta_t G_{t,e})\le1+\eta_t\beta_t/2+\eta_t^2$. The overlap with $z_b$ at time $t+1$ is
$$
             Z_t^{-1/2}\sum_e z_{b,e}z_{t,e}\exp(\eta_t G_{t,e}/2).
$$
By $e^x\ge1+x$ and (2) for this interval the numerator is at least the preceding overlap minus $\eta_t\beta_t/4$. It is nonnegative. The overlap is at most one and loses at most $O(\beta_t^2)$ per step. Both vectors have norm one, giving (4).

For any collection of time intervals with disjoint interiors the sum of squared changes between endpoints is $O(L^2)$. Split each interval into $O(L)$ aligned dyadic intervals, apply Cauchy–Schwarz and use (3) and (4). This holds also for the lagged sequence $z_{b_r(t)}$ at any fixed $r$, since $b_r$ is nondecreasing.

We use the elementary maximal estimate for vector sequences $v_t$ at integer times up through the current search,
$$
 \sum_i\max_t |v_{t,i}|^2\le
 O(L)\left(\|v_0\|_2^2+
       \sum_{[b,c]}\|v_c-v_b\|_2^2\right),                            \tag{5}
$$
where the sum runs over all complete aligned dyadic intervals within the prefix. For each coordinate telescope from zero to its own maximizing time using $O(L)$ intervals, then apply Cauchy–Schwarz and sum. There are $O(L)$ scales. Applying (5) to $z$ gives
$$
                        \sum_e\max_t p_{t,e}=O(L^4).
$$
This pays for the full heavy rows. Their count is $O(L^4/\tau)$ including a final stopping check.

Let $u_t=1_{U_t}z_t$, zero on the dummy and known rows. Over disjoint time intervals its summed squared changes are $O(L^4)$. For retained coordinates use the earlier variation bound. Each removed coordinate costs at most its maximum square, once, since the sets decrease.

## The stronger tests

For each lag $r$ and expert $e$ take two nonnegative numbers
$$
        u=u_{t,e},\qquad v=\min(\sqrt\tau,z_{b_r(t),e}).
$$
Their product is the required weight in (2), and zero off $U_t$. Clipping changes nothing on $U_t$ because any row still unknown now was unknown and light at the earlier time. Set $m=\max(u,v)$. For positive dyadic $s\le1$ let $\phi_s(m)$ be the piecewise linear hat equal to one at $s$ and zero outside $[s/2,2s]$, interpolated on the two intervals. These hats add to one on $(0,1]$.

Use bands with $1/(128d)\le s\le2\sqrt\tau$ and $s\le1$. The omitted small hats contribute at most $(2d+1)(2/(128d))^2$ to any test. There are at most $2L$ bands. Form
$$
                    w_{t,e}^{r,s}=uv\phi_s(m).
$$
Test the absolute signed column sum of this vector against $\beta/(8L)$ for **every** lag and band. Passing implies (2). Test larger bands first. Upon any failure, reject that column permanently **at this level $\beta$ for this stage**. A changed distribution need not retry previously rejected columns.

Each vector $w_t=w_t^{r,s}$ is supported on $O(1/s^2)$ entries since either $u$ or $v$ has magnitude at least $s/2$ there and each of these vectors has norm at most one. Its squared norm is $O(s^2)$ as $v\le2s$ on the support. The function $(u,v)\mapsto uv\phi_s(\max(u,v))$ is $O(s)$-Lipschitz on the nonnegative quadrant. On active pieces both coordinates are at most $2s$ and the hat has slope at most $2/s$. It is continuous across all boundaries. Thus over any disjoint time intervals the summed squared changes of $w$ are $O(s^2 L^4)$ by the two path bounds and nonexpansiveness of clipping.

## Full charge, including the rejected columns

Let $T$ map expert weights to their signed column sums, i.e. take the difference of the two signs at each row and multiply by $A^\top$. We have $\|T\|^2\le2d$ by orthogonality. Apply (5) to $Tw_t$, separately for each lag and band. We obtain
$$
                \sum_j \max_t |(Tw_t)_j|^2=O(d s^2 L^6).             \tag{6}
$$
At a fixed level $\beta$ there are therefore at most $O(d s^2 L^8/\beta^2)$ distinct rejections caused by that lag and band. Summing over the $O(L)$ lags and over $s$ costs only
$$
                       O(d\tau L^9/\beta^2)
                       =o(d/(K L\beta^2)).
$$
This is smaller than the number in (1), even if a search fails on many new columns before the next update. Thus a full column can always be tested at a selected level. After a corrupted column, (1) still holds at **some** level by the clean count, and after at most $K$ such restarts a passing column must be clean. The maximal estimate uses only the successful updates so far, not the existence of a future one. It proves a successful next choice whenever the stage has not ended.

At the start of each search form all the test lists with their nonzero weights in $\widetilde O(d)$ work. A trial ending at band $s$ costs $O(L/s^2)$ by summing the support bounds from larger bands through this one. Multiply by the number of such rejections from (6), then sum over bands, lags and levels. The total cost is $\widetilde O(dK)$ since $\sum_\beta\beta^{-2}=O(K)$. The same bound covers sorting for trimming, finding levels, updating weights, retaining the lagged vectors, full rows and all successful or corrupted column reads. For the search, scan the eligible column indices once per update, skipping those rejected at this level and those known corrupted. A trial need not copy the entire list of tests.

As in [the basic repair](repair.md), there are $O(\log d)$ stages. The guarantee thus counts all reads and arithmetic, with exponentials, square roots and comparisons in the project's exact-real model.

**Boundary.** If $v$ is just an approximate image of an unknown vector, there may be no way to test a corrupted column by looking at it. Here $v$ purports to give the action on the **known** $y$. In the order-16 toy example of the basic proof, a full read of column zero checks the exceptional value 300 against $d-(A^\top y)_0=2$. The argument does not rely on large error size. A discrepancy of one would also be rejected.

**Implementation thresholds.** The estimates are asymptotic, with absolute constants. Equivalently, attempt the algorithm with the displayed horizon, permit $O(\log d)$ stages by (1) of the basic proof, and fall back to a full scan upon a failed search or if any required test fails to exist. This fallback can occur at only bounded orders under the hypotheses. The access to $y$ and $v$ remains an assumption.
