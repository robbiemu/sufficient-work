# What one more Walsh row reveals

Consider [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) with a single vector. Suppose a selector tries to solve a panel of rows using only entries in that panel, under a promise that the rows extend to a square sign Hadamard. Even with known row labels and unrestricted computation, this can take superlinear deterministic adaptive probes in the width. For the same family, access outside the panel gives a near-linear **time** algorithm for the entire square. This is a restriction on a proposed use of partial Hadamards. It leaves the original HS access model open.

The question comes from [Eriksson's row-by-row count](https://airr.science/papers/ARR-2026-79SY4NJKH18HF8DW/versions/v1/). We use no counting conjecture here. The proof combines the [one-row transcript argument](../kh-sprint-2026-12-19/h1/scope.md#why-a-raw-list-of-signs-is-different) and the [Walsh coset switch](../kh-sprint-2026-12-19/h1/robust.md) with a different choice of targets and a common set of active columns. The earlier [adaptive panel game](../kh-sprint-2026-12-19/h1/panels.md) lets a verifier demand rows after seeing a proposed violation and can omit some earlier probes. Here the visible set is fixed in advance and **every allowed probe** must agree.

## The family

Use subsets of $[n]$ as labels, $d=2^n$, $1\le k<n$ and $W_{R,y}=(-1)^{|R\cap y|}$. Let $B$ be a public full-rank binary $k\times n$ matrix. Let $\mathcal T$ be any nonempty list of distinct $k$-sets $T$ for which $B_T$ is invertible, and write $r=|\mathcal T|$. Use
$$
Y=\ker B,\quad x=1_Y,\quad N=|Y|=2^{n-k},\quad b=\sqrt{2N\ln(4d)}.
$$
By [Sao et al., Theorem 7.1](https://arxiv.org/html/2609.05641v1#S7), the unnormalized target is absolute signed sum at most $b$ on each row. Any $T$ gives a bijection from $Y$ to the subsets of $T^c$ by deleting coordinates in $T$. Given the other bits, the equation $By=0$ determines the missing bits uniquely.

Allow Walsh itself or one choice of $T\in\mathcal T$ and arbitrary signs $f(z)$ on subsets of $T^c$, with $f(\varnothing)=1$. Change $W$ only on rows $R\supseteq T$, multiplying the entry in column $y$ by $f(y\setminus T)$. Both anchors stay positive. Products of two rows on the same side are unchanged. For a crossing pair, some bit of $T$ lies in exactly one of the two rows. Toggling that bit cancels the product inside each fiber of $y\mapsto y\setminus T$. Thus every allowed table is an exact square sign Hadamard.

## The cost of seeing only the panel

Expose all rows in $\mathcal T$, optionally adding **any** other rows that contain no member of $\mathcal T$. Only the row $T$ can change in this panel. Require a deterministic algorithm to pass on the panel for every allowed input. Allow unlimited computation. Put $a=N-2\lfloor b/2\rfloor$. The minimum number of sign probes on the Walsh input is
$$
r\max\{0,a-1\}
$$
Indeed, if it probes $q_T$ cells on row $T$, at least $N-1-q_T$ nonanchor fibers are untouched. After seeing its mask, choose their signs independently so that the unique active summand in each aligns with the total on all fixed fibers (either direction on a tie). Keep every other multiplier positive. The transcript is unchanged, including probes at inactive columns, and the absolute sum is at least the number of free fibers. It is even because $N$ is even, so the number of free fibers cannot exceed $2\lfloor b/2\rfloor$. This applies to each possible target separately on the very same run.

For the matching panel-only upper bound, if $a\le0$ every mask passes. Otherwise start with a valid mask for Walsh. In every target row each product sign occurs at least $a/2$ times on $Y$ by the peak bound and parity. Choose $a/2$ of each, including the anchor among them. Query the $a-1$ other entries. On exact agreement these fixed products cancel, leaving at most $N-a\le b$ absolute sum regardless of the unobserved signs. Nontarget panel rows are unchanged. On the first disagreement, read all target rows on $Y$ and solve the now known table. This proves optimality **on Walsh** for algorithms required to pass only the panel. The full read uses at most $r(N-1)$ distinct nonanchor entries even on a different transcript.

Three choices illustrate the range.

* **Short panel.** Use $n=5k$ and $B$ consisting of five identity blocks. Take one coordinate per basis direction, giving $5^k$ targets. Then $N=16^k$ and the lower bound is $(1-o(1))80^k$, or order $d^{\log_2(80)/5}$. Even $d/4\ge1024r^2\ln r$ eventually holds since $(32/25)^k/k$ diverges. This is within the dimension range of Eriksson's Theorem 1.1.
* **Many targets.** A uniform binary $B$ makes each fixed minor invertible with probability $\prod_{j=1}^k(1-2^{-j})\ge1/4$ by exposing the columns in order and bounding the product from $j=2$ below by $1-\sum_{j=2}^k2^{-j}$. Some full-rank $B$ thus has at least $\binom nk/4$ targets. At $k=n/3$ for multiples of three, Stirling's bounds give $\Omega(3^n/\sqrt n)$ probes.
* **Almost all rows visible.** Take the same averaging argument at $k=2n/3$. Show all rows of size at most $k$, including the non-targets there. Only $o(d)$ rows are hidden by the binomial tail. The lower bound is $\Omega((3/2^{1/3})^n/\sqrt n)$, still superlinear in $d$.

## Where the obstruction ends

If all rows are accessible, read row $[n]$ on $Y\setminus\{0\}$, dividing out the known Walsh signs. Every possible target uses this row, and the observations cover its multipliers. If none is negative the table is Walsh. Otherwise at one negative representative read the $n$ rows $[n]\setminus\{j\}$. The sign differs from Walsh exactly when $j\notin T$. This identifies $T$ and lets us index all the saved values by $y\setminus T$. So $N-1+n$ probes suffice. The one-target argument still costs at least $a-1$ probes with unrestricted rows, since each query can inspect at most one fiber for that target.

There is no need to enumerate $\mathcal T$ or find a good $B$ for this upper bound. With the supplied $B$, enumerate the kernel and tabulate the multipliers in $O(d\,\mathrm{poly}(n))$ work. Use two Walsh circuits, on the input and on the input multiplied by the recovered column signs. Take the second output on rows containing $T$ and the first elsewhere. The [supplied-circuit selector](../../records/1bf3c7a8-fc85-4273-9b8c-4fd926918005.md) now gives the HS target for every bank with setup charged, under its exact-real model. This argument needs the stated family promise. Agreement on the sampled cells does not authenticate that promise.

## A small replay

Run `python3 -B artifacts/h-followup/prefix_check.py`. At $n=10,k=2$ the short panel has 25 rows, 256 active columns and $65<b<66$. Each target needs 191 probes on Walsh for panel selection, hence 4,775 in total. An exterior reader needs at most 265. The fixture leaves 66 nonanchor fibers free at one target, including a case where the fixed sum is zero. The baseline mask is bent on the eight free bits of $Y$, so its full Walsh peak is 16. The switched square preserves every visible query and reaches 66. One more observed fiber can still leave a violation, since the 191 fixed terms then have odd sum. Observing 191 appropriately chosen nonanchor fibers instead leaves at most 64 after cancellation.
